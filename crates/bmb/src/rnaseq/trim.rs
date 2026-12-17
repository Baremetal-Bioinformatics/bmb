use std::fs::{self, File};
use std::io::{self, BufReader, BufWriter, Cursor, Read, Seek, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, PoisonError};
use std::thread;
use std::time::Instant;

use bmb_io::gzip::GzReader;
use bmb_prep::trimgalore::fastq::{is_gzipped, paired_end_output_names, strip_fastq_extensions};
use bmb_prep::trimgalore::{Config, PairBatchSink, TrimmedBatch, run_paired_streaming};
use bmb_star::fastq::{RawReadPair, ReadBatchSource};
use bmb_star::params::StarParams;
use bmb_star::seed::EncodedRead;

use super::basename;
use super::samplesheet::SampleInput;

/// Trim one sample into `output`, which STAR can read from meanwhile.
pub(super) fn run(
    sample: &SampleInput,
    outdir: &Path,
    skip_qc: bool,
    threads: usize,
    scratch: &Path,
    output: TrimmedWriter,
) -> io::Result<()> {
    let start = Instant::now();
    let (r1_input, r2_input) = if sample.r1.len() == 1 && sample.r2.len() == 1 {
        (
            MateInput::Single(&sample.r1[0]),
            MateInput::Single(&sample.r2[0]),
        )
    } else {
        thread::scope(|scope| -> io::Result<_> {
            let h1 = scope.spawn(|| prepare_mate_input(&sample.name, 1, &sample.r1, scratch));
            let h2 = scope.spawn(|| prepare_mate_input(&sample.name, 2, &sample.r2, scratch));
            let r1 = h1
                .join()
                .unwrap_or_else(|_| Err(io::Error::other("R1 lane merge worker panicked")))?;
            let r2 = h2
                .join()
                .unwrap_or_else(|_| Err(io::Error::other("R2 lane merge worker panicked")))?;
            Ok((r1, r2))
        })?
    };
    let r1 = r1_input.path();
    let r2 = r2_input.path();

    let r1_display = trim_input_name(&sample.name, 1, r1);
    let r2_display = trim_input_name(&sample.name, 2, r2);
    let mut config = Config {
        cores: threads,
        parallel_accounting_override: Some(true),
        report_input_names: Some((r1_display.clone(), r2_display.clone())),
        ..Config::default()
    };
    let fastqc_args = if skip_qc { "" } else { "--fastqc_args -t 8 " };
    let gzip_arg = if is_gzipped(r1) { "--gzip " } else { "" };
    config.command_line =
        format!("trim_galore {fastqc_args}--cores 4 --paired {gzip_arg}{r1_display} {r2_display}");

    let [trim1, trim2] = trim_names(&r1_display, &r2_display, r1)?;
    let mut sink = ReadSink { output, fastqc: None };
    let trimmed = thread::scope(|scope| {
        let qc_workers = if skip_qc {
            None
        } else {
            let raw_dir = outdir.join("fastqc/raw");
            let trim_dir = outdir.join("fastqc/trim");
            let raw = [(r1, 1), (r2, 2)].map(|(path, mate)| {
                let raw_prefix = format!("{}_raw_{mate}", sample.name);
                let dest = raw_dir.join(format!("{raw_prefix}_fastqc"));
                let raw_name = match path.extension() {
                    Some(ext) => format!("{raw_prefix}.{}", ext.to_string_lossy()),
                    None => raw_prefix,
                };
                scope.spawn(move || bmb_qc::fastqc::fastqc(path, &dest, Some(&raw_name)))
            });
            let post_trim = [trim1, trim2].map(|name| {
                let (tx, rx) = sync_channel(2);
                let dest = fastqc_dir(&trim_dir, &name);
                let worker = scope.spawn(move || write_trimmed_fastqc(rx, &name, &dest));
                (tx, worker)
            });
            let [(tx1, worker1), (tx2, worker2)] = post_trim;
            sink.fastqc = Some([tx1, tx2]);
            Some((raw, [worker1, worker2]))
        };

        let trimmed = run_paired_streaming(r1, r2, &config, &mut sink);
        drop(sink.fastqc.take());
        if let Some((raw, post_trim)) = qc_workers {
            let qc = raw
                .into_iter()
                .chain(post_trim)
                .map(|worker| {
                    worker
                        .join()
                        .unwrap_or_else(|_| Err(io::Error::other("FastQC worker panicked")))
                })
                .collect::<Vec<_>>();
            // Keep the worker's real error when the trim producer sees a closed channel.
            if trimmed.is_ok()
                || trimmed
                    .as_ref()
                    .is_err_and(|e| e.kind() == io::ErrorKind::BrokenPipe)
            {
                for result in qc {
                    result?;
                }
            }
        }
        trimmed
    })?;
    trimmed.write_reports(r1, r2, Some(&outdir.join("trimgalore")))?;
    eprintln!(
        "Trim Galore + FastQC {:.3}s, retained {} read pairs",
        start.elapsed().as_secs_f64(),
        sink.output.feed.lock().pairs
    );
    Ok(())
}

enum MateInput<'a> {
    Single(&'a Path),
    Merged(TempFile),
}

impl MateInput<'_> {
    fn path(&self) -> &Path {
        match self {
            Self::Single(path) => path,
            Self::Merged(file) => &file.0,
        }
    }
}

struct TempFile(PathBuf);

impl Drop for TempFile {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.0);
    }
}

fn has_gzip_magic(path: &Path) -> io::Result<bool> {
    let mut file = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = file.read(&mut magic)?;
    Ok(n == 2 && magic == [0x1f, 0x8b])
}

/// Concatenate multiple lane FASTQs for one mate in CSV row order, matching `nf-core/rnaseq`'s
/// `CAT_FASTQ`. When all lanes are gzipped, raw byte concatenation produces a valid multi-member
/// RFC 1952 `.fastq.gz` without recompression; plain or mixed lanes are written uncompressed.
fn prepare_mate_input<'a>(
    sample: &str,
    mate: u8,
    lanes: &'a [PathBuf],
    scratch: &Path,
) -> io::Result<MateInput<'a>> {
    if lanes.len() == 1 {
        return Ok(MateInput::Single(&lanes[0]));
    }
    let gz_flags: Vec<bool> = lanes
        .iter()
        .map(|lane| has_gzip_magic(lane))
        .collect::<io::Result<_>>()?;
    if gz_flags.iter().all(|&gz| gz) {
        let tmp = TempFile(scratch.join(format!("{sample}_merged_{mate}.fastq.gz")));
        let mut out = BufWriter::with_capacity(1 << 20, File::create(&tmp.0)?);
        for lane in lanes {
            let mut src = File::open(lane)?;
            io::copy(&mut src, &mut out)?;
        }
        out.flush()?;
        return Ok(MateInput::Merged(tmp));
    }

    let tmp = TempFile(scratch.join(format!("{sample}_merged_{mate}.fastq")));
    let mut out = BufWriter::with_capacity(1 << 20, File::create(&tmp.0)?);
    let mut buf = vec![0u8; 1 << 20];
    let mut last_byte: Option<u8> = None;
    for (lane, &is_gz) in lanes.iter().zip(&gz_flags) {
        let mut reader: Box<dyn Read> = if is_gz {
            Box::new(GzReader::open(lane)?)
        } else {
            Box::new(File::open(lane)?)
        };
        let mut started_lane = false;
        loop {
            let n = reader.read(&mut buf)?;
            if n == 0 {
                break;
            }
            if !started_lane {
                if let Some(prev) = last_byte
                    && prev != b'\n'
                {
                    out.write_all(b"\n")?;
                }
                started_lane = true;
            }
            out.write_all(&buf[..n])?;
            last_byte = Some(buf[n - 1]);
        }
    }
    out.flush()?;
    Ok(MateInput::Merged(tmp))
}

fn trim_input_name(sample: &str, mate: u8, path: &Path) -> String {
    let gz = if is_gzipped(path) { ".gz" } else { "" };
    format!("{sample}_trimmed_{mate}.fastq{gz}")
}

fn trim_names(r1: &str, r2: &str, input: &Path) -> io::Result<[String; 2]> {
    let (r1, r2) =
        paired_end_output_names(Path::new(r1), Path::new(r2), None, None, is_gzipped(input));
    Ok([basename(&r1)?.to_owned(), basename(&r2)?.to_owned()])
}

fn fastqc_dir(root: &Path, name: &str) -> std::path::PathBuf {
    root.join(format!(
        "{}_fastqc",
        strip_fastq_extensions(Path::new(name))
    ))
}

struct ReadSink {
    output: TrimmedWriter,
    fastqc: Option<[SyncSender<Vec<u8>>; 2]>,
}

impl PairBatchSink for ReadSink {
    fn on_batch(&mut self, batch: TrimmedBatch) -> io::Result<()> {
        if let Some(fastqc) = &self.fastqc {
            for (tx, records) in fastqc.iter().zip([&batch.r1, &batch.r2]) {
                let mut bytes = Vec::new();
                records.format_fastq(&mut bytes);
                tx.send(bytes).map_err(|_| {
                    io::Error::new(io::ErrorKind::BrokenPipe, "trimmed FastQC worker stopped")
                })?;
            }
        }
        self.output.push(batch)
    }

    fn finish(&mut self) -> io::Result<()> {
        self.output.feed.update(|state| state.end = Some(End::Complete));
        Ok(())
    }
}

/// Connect the trimmer to STAR. Read pairs wait in memory, or in the file at `spill`.
pub(super) fn channel(spill: Option<PathBuf>) -> io::Result<(TrimmedWriter, TrimmedReads)> {
    let feed = Arc::new(Feed::default());
    let (spill, store) = match spill.map(TempFile) {
        Some(path) => {
            let writer = BufWriter::with_capacity(1 << 20, File::create(&path.0)?);
            let reader = BufReader::with_capacity(1 << 20, File::open(&path.0)?);
            (Some(writer), Store::Spill { reader, _path: path })
        }
        None => (None, Store::Memory { batch: 0, pair: 0 }),
    };
    Ok((
        TrimmedWriter { feed: feed.clone(), spill },
        TrimmedReads { feed, taken: 0, store },
    ))
}

#[derive(Default)]
struct Feed {
    state: Mutex<FeedState>,
    changed: Condvar,
}

#[derive(Default)]
struct FeedState {
    /// Empty when the pairs go to a file.
    batches: Vec<Arc<TrimmedBatch>>,
    /// Pairs that STAR can read now.
    pairs: usize,
    end: Option<End>,
    /// STAR needs no more pairs.
    abandoned: bool,
}

#[derive(Clone, Copy, PartialEq)]
enum End {
    Complete,
    Failed,
}

impl Feed {
    fn lock(&self) -> MutexGuard<'_, FeedState> {
        self.state.lock().unwrap_or_else(PoisonError::into_inner)
    }

    fn update(&self, change: impl FnOnce(&mut FeedState)) {
        change(&mut self.lock());
        self.changed.notify_all();
    }
}

pub(super) struct TrimmedWriter {
    feed: Arc<Feed>,
    spill: Option<BufWriter<File>>,
}

impl TrimmedWriter {
    fn push(&mut self, batch: TrimmedBatch) -> io::Result<()> {
        if self.feed.lock().abandoned {
            return Err(io::Error::new(io::ErrorKind::BrokenPipe, "STAR stopped reading"));
        }
        let pairs = batch.r1.len();
        if let Some(writer) = &mut self.spill {
            for ((name, seq1, qual1), (_, seq2, qual2)) in batch.r1.iter().zip(batch.r2.iter()) {
                for len in [name.len(), seq1.len(), seq2.len()] {
                    let len = u32::try_from(len).map_err(io::Error::other)?;
                    writer.write_all(&len.to_le_bytes())?;
                }
                for field in [name, seq1, qual1, seq2, qual2] {
                    writer.write_all(field)?;
                }
            }
            // STAR only reads pairs that have reached the file.
            writer.flush()?;
            self.feed.update(|state| state.pairs += pairs);
        } else {
            let batch = Arc::new(batch);
            self.feed.update(|state| {
                state.batches.push(batch);
                state.pairs += pairs;
            });
        }
        Ok(())
    }
}

impl Drop for TrimmedWriter {
    fn drop(&mut self) {
        // An unfinished writer must not look like the end of the reads.
        self.feed.update(|state| {
            state.end.get_or_insert(End::Failed);
        });
    }
}

/// Trimmed read pairs for both STAR passes. The first pass can run while trimming does.
pub(super) struct TrimmedReads {
    feed: Arc<Feed>,
    /// Pairs read since the last rewind.
    taken: usize,
    store: Store,
}

enum Store {
    /// The next pair's batch and its place there.
    Memory { batch: usize, pair: usize },
    Spill { reader: BufReader<File>, _path: TempFile },
}

impl TrimmedReads {
    /// Wait for `wanted` unread pairs or the end of trimming. Returns how many are ready.
    fn wait(&self, wanted: usize) -> io::Result<usize> {
        let state = self
            .feed
            .changed
            .wait_while(self.feed.lock(), |state| {
                state.end.is_none() && state.pairs - self.taken < wanted
            })
            .unwrap_or_else(PoisonError::into_inner);
        if state.end == Some(End::Failed) {
            return Err(io::Error::new(io::ErrorKind::BrokenPipe, "trimming stopped early"));
        }
        Ok(wanted.min(state.pairs - self.taken))
    }
}

impl Drop for TrimmedReads {
    fn drop(&mut self) {
        self.feed.update(|state| state.abandoned = true);
    }
}

impl ReadBatchSource for TrimmedReads {
    fn as_sendable(&mut self) -> Option<&mut (dyn ReadBatchSource + Send)> {
        Some(self)
    }

    fn rewind(&mut self) -> io::Result<()> {
        self.taken = 0;
        match &mut self.store {
            Store::Memory { batch, pair } => (*batch, *pair) = (0, 0),
            Store::Spill { reader, .. } => reader.rewind()?,
        }
        Ok(())
    }

    fn next_batch(
        &mut self,
        max_reads: usize,
        params: &StarParams,
        out: &mut Vec<EncodedRead>,
    ) -> io::Result<usize> {
        out.clear();
        let ready = self.wait(max_reads)?;
        match &mut self.store {
            Store::Memory { batch, pair } => {
                while out.len() < ready {
                    let reads = self.feed.lock().batches[*batch].clone();
                    let end = reads.r1.len().min(*pair + ready - out.len());
                    out.extend((*pair..end).map(|i| {
                        let (name, seq1, qual1) = reads.r1.get(i);
                        let (_, seq2, qual2) = reads.r2.get(i);
                        RawReadPair {
                            header: name.to_vec(),
                            seq1: seq1.to_vec(),
                            qual1: qual1.to_vec(),
                            mate2: Some((seq2.to_vec(), qual2.to_vec())),
                            is_fastq: true,
                        }
                        .encode(params)
                    }));
                    *pair = end;
                    if end == reads.r1.len() {
                        (*batch, *pair) = (*batch + 1, 0);
                    }
                }
            }
            Store::Spill { reader, .. } => {
                for _ in 0..ready {
                    let mut len = || {
                        let mut bytes = [0; 4];
                        reader.read_exact(&mut bytes)?;
                        Ok::<_, io::Error>(u32::from_le_bytes(bytes) as usize)
                    };
                    let (name, r1, r2) = (len()?, len()?, len()?);
                    let mut field = |size| {
                        let mut bytes = vec![0; size];
                        reader.read_exact(&mut bytes)?;
                        Ok::<_, io::Error>(bytes)
                    };
                    out.push(
                        RawReadPair {
                            header: field(name)?,
                            seq1: field(r1)?,
                            qual1: field(r1)?,
                            mate2: Some((field(r2)?, field(r2)?)),
                            is_fastq: true,
                        }
                        .encode(params),
                    );
                }
            }
        }
        self.taken += ready;
        Ok(ready)
    }
}

struct BatchReader {
    current: Cursor<Vec<u8>>,
    rx: Receiver<Vec<u8>>,
}

impl Read for BatchReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        loop {
            let n = self.current.read(buf)?;
            if n != 0 || buf.is_empty() {
                return Ok(n);
            }
            let Ok(next) = self.rx.recv() else {
                return Ok(0);
            };
            self.current = Cursor::new(next);
        }
    }
}

fn write_trimmed_fastqc(rx: Receiver<Vec<u8>>, name: &str, dir: &Path) -> io::Result<()> {
    let stream = BatchReader {
        current: Cursor::default(),
        rx,
    };
    let [data, summary] = bmb_qc::fastqc::reports(BufReader::new(stream), name)?;
    fs::create_dir_all(dir)?;
    fs::write(dir.join("fastqc_data.txt"), data)?;
    fs::write(dir.join("summary.txt"), summary)
}

#[cfg(test)]
mod tests {
    use super::*;
    use bmb_io::deflate::FastDeflater;
    use bmb_prep::trimgalore::fastq::{RecordSlab, compress_gzip_member};

    fn gzip_bytes(data: &[u8]) -> Vec<u8> {
        let mut deflater = FastDeflater::new();
        let mut out = Vec::new();
        compress_gzip_member(&mut deflater, data, &mut out);
        out
    }

    #[test]
    fn prepare_mate_input_single_and_multi_lane_modes() {
        let scratch = super::super::ScratchDir::new().unwrap();
        let fq1 = b"@r1\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n";
        let fq2 = b"@r2\nTGCATGCATGCATGCATGCA\n+\nIIIIIIIIIIIIIIIIIIII\n";

        let l1_gz = scratch.0.join("l1.fastq.gz");
        let l2_gz = scratch.0.join("l2.fastq.gz");
        fs::write(&l1_gz, gzip_bytes(fq1)).unwrap();
        fs::write(&l2_gz, gzip_bytes(fq2)).unwrap();

        // Single lane: direct path, no copy.
        let single = prepare_mate_input("S1", 1, std::slice::from_ref(&l1_gz), &scratch.0).unwrap();
        assert_eq!(single.path(), l1_gz.as_path());

        // Multi-lane all gzipped: raw multi-member `.fastq.gz` readable via GzReader.
        let gz_lanes = [l1_gz.clone(), l2_gz];
        let merged_path = {
            let merged = prepare_mate_input("S1", 1, &gz_lanes, &scratch.0).unwrap();
            assert!(is_gzipped(merged.path()));
            let mut decoded = Vec::new();
            GzReader::open(merged.path())
                .unwrap()
                .read_to_end(&mut decoded)
                .unwrap();
            let mut expected = fq1.to_vec();
            expected.extend_from_slice(fq2);
            assert_eq!(decoded, expected);
            merged.path().to_path_buf()
        };
        assert!(
            !merged_path.exists(),
            "temp merged lane file should be dropped"
        );

        // Multi-lane plain with missing trailing newline on lane 1.
        let l1_plain = scratch.0.join("l1.fastq");
        let l2_plain = scratch.0.join("l2.fastq");
        fs::write(&l1_plain, &fq1[..fq1.len() - 1]).unwrap();
        fs::write(&l2_plain, fq2).unwrap();
        let plain_lanes = [l1_plain.clone(), l2_plain];
        let merged_plain = prepare_mate_input("S2", 1, &plain_lanes, &scratch.0).unwrap();
        assert!(!is_gzipped(merged_plain.path()));
        let mut expected = fq1.to_vec();
        expected.extend_from_slice(fq2);
        assert_eq!(fs::read(merged_plain.path()).unwrap(), expected);

        // Mixed gzip + plain lanes: decoded into uncompressed merged FASTQ.
        let mixed_lanes = [l1_gz, l1_plain];
        let merged_mixed = prepare_mate_input("S3", 1, &mixed_lanes, &scratch.0).unwrap();
        assert!(!is_gzipped(merged_mixed.path()));
        let mut expected_mixed = fq1.to_vec();
        expected_mixed.extend_from_slice(&fq1[..fq1.len() - 1]);
        assert_eq!(fs::read(merged_mixed.path()).unwrap(), expected_mixed);
    }

    fn batch(names: &[&str]) -> TrimmedBatch {
        let mut slabs = [RecordSlab::new(), RecordSlab::new()];
        for name in names {
            slabs[0].push(name.as_bytes(), b"ACGT", b"IIII");
            slabs[1].push(name.as_bytes(), b"TTG", b"III");
        }
        let [r1, r2] = slabs;
        TrimmedBatch { seq: 0, r1, r2, unpaired_r1: None, unpaired_r2: None }
    }

    fn names(reads: &mut TrimmedReads, max_reads: usize) -> io::Result<Vec<String>> {
        let mut out = Vec::new();
        reads.next_batch(max_reads, &StarParams::rnaseq_preset(), &mut out)?;
        Ok(out.into_iter().map(|read| String::from_utf8(read.name).unwrap()).collect())
    }

    #[test]
    fn star_reads_pairs_while_trimming_runs() {
        let scratch = super::super::ScratchDir::new().unwrap();
        for spill in [None, Some(scratch.0.join("trimmed.bin"))] {
            let (output, mut reads) = channel(spill).unwrap();
            let mut sink = ReadSink { output, fastqc: None };
            sink.on_batch(batch(&["@a", "@b", "@c"])).unwrap();
            assert_eq!(names(&mut reads, 2).unwrap(), ["a", "b"]);
            // This batch needs pairs that arrive later, some of them in an empty batch.
            thread::scope(|scope| {
                let read = scope.spawn(|| names(&mut reads, 3).unwrap());
                sink.on_batch(batch(&[])).unwrap();
                sink.on_batch(batch(&["@d", "@e", "@f"])).unwrap();
                assert_eq!(read.join().unwrap(), ["c", "d", "e"]);
            });
            sink.finish().unwrap();
            drop(sink);
            assert_eq!(names(&mut reads, 3).unwrap(), ["f"]);
            assert!(names(&mut reads, 3).unwrap().is_empty());
            reads.rewind().unwrap();
            assert_eq!(names(&mut reads, 9).unwrap(), ["a", "b", "c", "d", "e", "f"]);
        }
    }

    #[test]
    fn unfinished_trimming_is_an_error_for_star() {
        let (mut output, mut reads) = channel(None).unwrap();
        output.push(batch(&["@a"])).unwrap();
        drop(output);
        assert_eq!(names(&mut reads, 1).unwrap_err().kind(), io::ErrorKind::BrokenPipe);

        let (mut output, reads) = channel(None).unwrap();
        drop(reads);
        assert_eq!(output.push(batch(&["@a"])).unwrap_err().kind(), io::ErrorKind::BrokenPipe);
    }
}
