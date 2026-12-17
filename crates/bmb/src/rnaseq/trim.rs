use std::fs::{self, File};
use std::io::{self, BufWriter, Read, Seek, Write};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, sync_channel};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, PoisonError};
use std::thread;
use std::time::Instant;

use bmb_io::gzip::GzReader;
use bmb_prep::trimgalore::fastq::{
    RecordSlab, RecordSpan, is_gzipped, paired_end_output_names, strip_fastq_extensions,
};
use bmb_prep::trimgalore::{Config, run_paired_prepared};
use bmb_qc::fastqc::{Accumulator, Counts};
use bmb_star::fastq::ReadBatchSource;
use bmb_star::params::StarParams;
use bmb_star::seed::EncodedRead;
use rayon::prelude::*;

use super::basename;
use super::samplesheet::SampleInput;

/// Trim one sample into `output`, which STAR can read from meanwhile.
pub(super) fn run(
    sample: &SampleInput,
    outdir: &Path,
    skip_qc: bool,
    threads: usize,
    scratch: &Path,
    mut output: TrimmedWriter,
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
    let raw_report = |path: &Path, mate| {
        let prefix = format!("{}_raw_{mate}", sample.name);
        let dir = outdir.join(format!("fastqc/raw/{prefix}_fastqc"));
        let name = match path.extension() {
            Some(ext) => format!("{prefix}.{}", ext.to_string_lossy()),
            None => prefix,
        };
        (name, dir)
    };
    let trimmed_report = |name: String| {
        let dir = fastqc_dir(&outdir.join("fastqc/trim"), &name);
        (name, dir)
    };
    let reports = if skip_qc {
        Vec::new()
    } else {
        vec![raw_report(r1, 1), raw_report(r2, 2), trimmed_report(trim1), trimmed_report(trim2)]
    };
    let in_memory = output.spill.is_none();
    let trimmed = thread::scope(|scope| {
        let (batches, workers): (Vec<_>, Vec<_>) = reports
            .into_iter()
            .map(|(name, dir)| {
                let (tx, rx) = sync_channel(16);
                (tx, scope.spawn(move || write_fastqc(rx, &name, &dir)))
            })
            .unzip();
        let trimmed = run_paired_prepared(
            r1,
            r2,
            &config,
            |raw, batch| {
                let mut trimmed = [batch.r1, batch.r2];
                if in_memory {
                    // The trimmer sized these for its input. Give back what trimming left empty.
                    for mate in &mut trimmed {
                        if mate.data.len() < mate.data.capacity() / 4 * 3 {
                            mate.data.shrink_to_fit();
                            mate.spans.shrink_to_fit();
                        }
                    }
                }
                let trimmed = Arc::new(trimmed);
                let checks = if skip_qc {
                    Vec::new()
                } else {
                    let raw = Arc::new(raw);
                    [&raw, &trimmed]
                        .into_iter()
                        .flat_map(|pairs| [0, 1].map(|mate| Batch::new(pairs, mate)))
                        .collect()
                };
                (trimmed, checks)
            },
            |(trimmed, checks)| {
                for (tx, batch) in batches.iter().zip(checks) {
                    tx.send(Some(batch)).map_err(|_| {
                        io::Error::new(io::ErrorKind::BrokenPipe, "FastQC worker stopped")
                    })?;
                }
                output.push(trimmed)
            },
        );
        if trimmed.is_ok() {
            output.finish();
            for tx in &batches {
                let _ = tx.send(None); // A stopped worker has an error.
            }
        }
        drop(batches);
        if !workers.is_empty() {
            let qc = workers
                .into_iter()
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
        output.feed.lock().pairs
    );
    output.feed.update(|state| state.end = Some(End::Complete));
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

/// One mate of a batch of pairs, for one FastQC report.
struct Batch {
    pairs: Arc<Pairs>,
    mate: usize,
    counts: io::Result<Counts>,
}

impl Batch {
    fn new(pairs: &Arc<Pairs>, mate: usize) -> Self {
        Self { pairs: pairs.clone(), mate, counts: Counts::of(pairs[mate].iter()) }
    }
}

/// Write a report once `None` says that every batch has arrived. nf-core's MultiQC
/// settings only find FastQC reports in ZIP files, so write one beside the folder.
fn write_fastqc(batches: Receiver<Option<Batch>>, name: &str, dir: &Path) -> io::Result<()> {
    let mut report = Accumulator::default();
    for batch in batches {
        let Some(Batch { pairs, mate, counts }) = batch else {
            report.write(name, dir)?;
            return zip_report(dir);
        };
        report.add(pairs[mate].iter(), counts?)?;
    }
    Ok(()) // Trimming stopped early, and has the error.
}

fn zip_report(dir: &Path) -> io::Result<()> {
    let folder = dir.file_name().and_then(|n| n.to_str()).expect("a UTF-8 report name");
    // As in FastQC's own ZIP files, the folder comes first: MultiQC takes its name from there.
    let mut files = vec![(format!("{folder}/"), Vec::new())];
    for name in ["summary.txt", "fastqc_data.txt"] {
        files.push((format!("{folder}/{name}"), std::fs::read(dir.join(name))?));
    }
    let files: Vec<_> = files.iter().map(|(name, data)| (name.as_str(), &data[..])).collect();
    std::fs::write(dir.with_file_name(format!("{folder}.zip")), bmb_io::zip::archive(&files)?)
}

/// Connect the trimmer to STAR. Read pairs wait in memory, or in the file at `spill`.
/// STAR's reads are encoded on `pool`.
pub(super) fn channel(
    spill: Option<PathBuf>,
    pool: Arc<rayon::ThreadPool>,
) -> io::Result<(TrimmedWriter, TrimmedReads)> {
    let feed = Arc::new(Feed::default());
    let (writer, spill) = match spill.map(TempFile) {
        Some(path) => {
            (Some(File::create(&path.0)?), Some(Spill { reader: File::open(&path.0)?, _path: path }))
        }
        None => (None, None),
    };
    Ok((
        TrimmedWriter { feed: feed.clone(), spill: writer },
        TrimmedReads { feed, spill, pool, rewound: false, taken: 0, next: 0, current: None },
    ))
}

#[derive(Default)]
struct Feed {
    state: Mutex<FeedState>,
    changed: Condvar,
}

#[derive(Default)]
struct FeedState {
    batches: Vec<Stored>,
    /// Pairs that STAR can read now.
    pairs: usize,
    end: Option<End>,
    /// STAR needs no more pairs.
    abandoned: bool,
}

/// The pairs of one batch, in memory or next in the spill file.
#[derive(Clone)]
enum Stored {
    Memory(Arc<Pairs>),
    /// Number of pairs, and the size of both slabs.
    Spill(usize, [usize; 2]),
}

type Pairs = [RecordSlab; 2];

#[derive(Clone, Copy, PartialEq)]
enum End {
    /// STAR can read every pair. FastQC and the reports are still running.
    Reads,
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
    spill: Option<File>,
}

impl TrimmedWriter {
    fn push(&mut self, mates: Arc<Pairs>) -> io::Result<()> {
        if self.feed.lock().abandoned {
            return Err(io::Error::new(io::ErrorKind::BrokenPipe, "STAR stopped reading"));
        }
        let pairs = mates[0].len();
        if pairs == 0 {
            return Ok(());
        }
        let stored = if let Some(file) = &mut self.spill {
            write_pairs(file, &mates)?;
            Stored::Spill(pairs, [0, 1].map(|mate| mates[mate].data.len()))
        } else {
            Stored::Memory(mates)
        };
        // STAR only reads pairs that have reached the file.
        self.feed.update(|state| {
            state.batches.push(stored);
            state.pairs += pairs;
        });
        Ok(())
    }

    /// STAR has every pair now.
    fn finish(&self) {
        self.feed.update(|state| state.end = Some(End::Reads));
    }
}

/// Write the field lengths of every record, then both slabs.
fn write_pairs(file: &mut File, mates: &Pairs) -> io::Result<()> {
    let mut lens = Vec::with_capacity(mates[0].len() * 2 * SPAN_BYTES);
    for (id, seq, _) in mates.iter().flat_map(RecordSlab::iter) {
        for len in [id.len(), seq.len()] {
            lens.extend(u32::try_from(len).map_err(io::Error::other)?.to_le_bytes());
        }
    }
    file.write_all(&lens)?;
    mates.iter().try_for_each(|mate| file.write_all(&mate.data))
}

const SPAN_BYTES: usize = 2 * size_of::<u32>();

fn read_pairs(file: &mut File, pairs: usize, sizes: [usize; 2]) -> io::Result<Pairs> {
    let mut lens = vec![0; pairs * 2 * SPAN_BYTES];
    file.read_exact(&mut lens)?;
    let mut lens = lens.as_chunks::<4>().0.iter().map(|&len| u32::from_le_bytes(len) as usize);
    let mut mates = Pairs::default();
    for (mate, size) in mates.iter_mut().zip(sizes) {
        let mut at = 0;
        let mut field = |len| {
            let start = at;
            at += len;
            (start, at)
        };
        mate.spans.extend((0..pairs).map(|_| {
            let (id, seq) = (lens.next().unwrap(), lens.next().unwrap());
            let (id_start, id_end) = field(id);
            let (seq_start, seq_end) = field(seq);
            let (qual_start, qual_end) = field(seq);
            RecordSpan { id_start, id_end, seq_start, seq_end, qual_start, qual_end }
        }));
        mate.data.reserve_exact(size);
        let read = file.take(size as u64).read_to_end(&mut mate.data)?;
        if read != size || at != size {
            return Err(io::Error::new(io::ErrorKind::UnexpectedEof, "trimmed read file is damaged"));
        }
    }
    Ok(mates)
}

impl Drop for TrimmedWriter {
    fn drop(&mut self) {
        // An unfinished writer must not look like the end of the reads.
        self.feed.update(|state| {
            if state.end != Some(End::Complete) {
                state.end = Some(End::Failed);
            }
        });
    }
}

/// Trimmed read pairs for both STAR passes. The first pass can run while trimming does.
pub(super) struct TrimmedReads {
    feed: Arc<Feed>,
    spill: Option<Spill>,
    pool: Arc<rayon::ThreadPool>,
    rewound: bool,
    /// Pairs read since the last rewind.
    taken: usize,
    /// The next batch to fetch.
    next: usize,
    /// The last batch fetched, and how many of its pairs were read.
    current: Option<(Arc<Pairs>, usize)>,
}

struct Spill {
    reader: File,
    _path: TempFile,
}

impl TrimmedReads {
    /// Wait for `wanted` unread pairs or the last one. Returns how many are ready.
    /// The second pass only ends when all of trimming has succeeded.
    fn wait(&self, wanted: usize) -> io::Result<usize> {
        let state = self
            .feed
            .changed
            .wait_while(self.feed.lock(), |state| {
                state.end.is_none() && state.pairs - self.taken < wanted
            })
            .unwrap_or_else(PoisonError::into_inner);
        Self::check(&state)?;
        let ready = wanted.min(state.pairs - self.taken);
        if ready == 0 && self.rewound {
            // STAR publishes its results after this pass, so trimming must have worked.
            let state = self
                .feed
                .changed
                .wait_while(state, |state| state.end == Some(End::Reads))
                .unwrap_or_else(PoisonError::into_inner);
            return Self::check(&state).map(|()| 0);
        }
        Ok(ready)
    }

    fn check(state: &FeedState) -> io::Result<()> {
        if state.end == Some(End::Failed) {
            return Err(io::Error::new(io::ErrorKind::BrokenPipe, "trimming stopped early"));
        }
        Ok(())
    }

    /// Take at most `wanted` pairs, all from one batch. They must be ready.
    fn take(&mut self, wanted: usize) -> io::Result<(Arc<Pairs>, Range<usize>)> {
        let (pairs, start) = match self.current.take() {
            Some((pairs, start)) if start < pairs[0].len() => (pairs, start),
            _ => {
                let stored = self.feed.lock().batches[self.next].clone();
                self.next += 1;
                let pairs = match (stored, &mut self.spill) {
                    (Stored::Memory(pairs), _) => pairs,
                    (Stored::Spill(pairs, sizes), Some(spill)) => {
                        Arc::new(read_pairs(&mut spill.reader, pairs, sizes)?)
                    }
                    (Stored::Spill(..), None) => unreachable!("only a spill file holds these"),
                };
                (pairs, 0)
            }
        };
        let end = pairs[0].len().min(start + wanted);
        self.current = Some((pairs.clone(), end));
        self.taken += end - start;
        Ok((pairs, start..end))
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
        self.rewound = true;
        (self.taken, self.next, self.current) = (0, 0, None);
        match &mut self.spill {
            Some(spill) => spill.reader.rewind(),
            None => Ok(()),
        }
    }

    fn next_batch(
        &mut self,
        max_reads: usize,
        params: &StarParams,
        out: &mut Vec<EncodedRead>,
    ) -> io::Result<usize> {
        let ready = self.wait(max_reads)?;
        let mut taken = Vec::new();
        let mut left = ready;
        while left > 0 {
            let (pairs, range) = self.take(left)?;
            left -= range.len();
            taken.push((pairs, range));
        }
        out.resize_with(ready, EncodedRead::default);
        let mut rest = &mut out[..];
        let shares: Vec<_> = taken
            .iter()
            .map(|(pairs, range)| {
                let (reads, after) = std::mem::take(&mut rest).split_at_mut(range.len());
                rest = after;
                (pairs, range.start, reads)
            })
            .collect();
        self.pool.install(|| {
            shares.into_par_iter().for_each(|(pairs, start, reads)| {
                reads.par_iter_mut().with_min_len(256).enumerate().for_each(|(i, read)| {
                    let (header, seq1, qual1) = pairs[0].get(start + i);
                    let (_, seq2, qual2) = pairs[1].get(start + i);
                    read.set_fastq_pair(header, (seq1, qual1), (seq2, qual2), params);
                });
            });
        });
        Ok(ready)
    }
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

    fn batch(names: &[&str]) -> Arc<Pairs> {
        let mut slabs = [RecordSlab::new(), RecordSlab::new()];
        for name in names {
            slabs[0].push(name.as_bytes(), b"ACGT", b"IIII");
            slabs[1].push(name.as_bytes(), b"TTG", b"III");
        }
        Arc::new(slabs)
    }

    fn pool() -> Arc<rayon::ThreadPool> {
        Arc::new(rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap())
    }

    fn names(reads: &mut TrimmedReads, max_reads: usize) -> io::Result<Vec<String>> {
        let mut out = Vec::new();
        reads.next_batch(max_reads, &StarParams::rnaseq_preset(), &mut out)?;
        Ok(out.into_iter().map(|read| String::from_utf8(read.name).unwrap()).collect())
    }

    #[test]
    fn star_reads_pairs_while_trimming_runs() {
        let scratch = super::super::ScratchDir::new().unwrap();
        let pool = pool();
        for spill in [None, Some(scratch.0.join("trimmed.bin"))] {
            let (mut output, mut reads) = channel(spill, pool.clone()).unwrap();
            output.push(batch(&["@a", "@b", "@c"])).unwrap();
            assert_eq!(names(&mut reads, 2).unwrap(), ["a", "b"]);
            // This batch needs pairs that arrive later, some of them in an empty batch.
            thread::scope(|scope| {
                let read = scope.spawn(|| names(&mut reads, 3).unwrap());
                output.push(batch(&[])).unwrap();
                output.push(batch(&["@d", "@e", "@f"])).unwrap();
                assert_eq!(read.join().unwrap(), ["c", "d", "e"]);
            });
            output.finish();
            assert_eq!(names(&mut reads, 3).unwrap(), ["f"]);
            assert!(names(&mut reads, 3).unwrap().is_empty());
            reads.rewind().unwrap();
            assert_eq!(names(&mut reads, 9).unwrap(), ["a", "b", "c", "d", "e", "f"]);
            // The second pass waits for the reports, and fails without them.
            thread::scope(|scope| {
                let end = scope.spawn(|| names(&mut reads, 9));
                drop(output);
                assert_eq!(end.join().unwrap().unwrap_err().kind(), io::ErrorKind::BrokenPipe);
            });
        }
    }

    #[test]
    fn a_report_needs_every_batch() {
        let scratch = super::super::ScratchDir::new().unwrap();
        let pairs = batch(&["@a", "@b"]);
        for (complete, dir) in [(false, "partial"), (true, "complete")] {
            let (tx, rx) = sync_channel(2);
            tx.send(Some(Batch::new(&pairs, 0))).unwrap();
            if complete {
                tx.send(None).unwrap();
            }
            drop(tx);
            let dir = scratch.0.join(dir);
            write_fastqc(rx, "a.fastq", &dir).unwrap();
            assert_eq!(dir.join("fastqc_data.txt").exists(), complete);
            let zip = fs::read(dir.with_extension("zip"));
            assert_eq!(zip.is_ok(), complete);
            if let Ok(zip) = zip {
                // The first entry is the empty folder, so the next header follows its name.
                assert_eq!(&zip[30..43], b"complete/PK\x03\x04");
            }
        }
    }

    #[test]
    fn unfinished_trimming_is_an_error_for_star() {
        let (mut output, mut reads) = channel(None, pool()).unwrap();
        output.push(batch(&["@a"])).unwrap();
        drop(output);
        assert_eq!(names(&mut reads, 1).unwrap_err().kind(), io::ErrorKind::BrokenPipe);

        let (mut output, reads) = channel(None, pool()).unwrap();
        drop(reads);
        assert_eq!(output.push(batch(&["@a"])).unwrap_err().kind(), io::ErrorKind::BrokenPipe);
    }
}
