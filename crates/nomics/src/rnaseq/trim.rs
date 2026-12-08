use std::fs::{self, File};
use std::io::{self, BufReader, BufWriter, Cursor, Read, Seek, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};
use std::thread;

use nomics_io::gzip::GzReader;
use nomics_prep::trimgalore::fastq::{is_gzipped, paired_end_output_names, strip_fastq_extensions};
use nomics_prep::trimgalore::{Config, PairBatchSink, TrimmedBatch, run_paired_streaming};
use nomics_star::fastq::{InMemoryReadPairSource, RawReadPair, ReadBatchSource};

use nomics_star::params::StarParams;
use nomics_star::seed::EncodedRead;

use super::basename;
use super::samplesheet::SampleInput;

pub(super) fn run(
    sample: &SampleInput,
    outdir: &Path,
    skip_qc: bool,
    threads: usize,
    scratch: &Path,
    spill: bool,
) -> io::Result<ReadPairSourceKind> {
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
    let mut sink = ReadSink::default();
    let spill_path = spill.then(|| TempFile(scratch.join(format!("trimmed.{}.bin", sample.name))));
    if let Some(path) = &spill_path {
        sink.spill = Some(BufWriter::with_capacity(1 << 20, File::create(&path.0)?));
    }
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
                scope.spawn(move || nomics_qc::fastqc::fastqc(path, &dest, Some(&raw_name)))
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
    eprintln!("Trim Galore retained {} read pairs", sink.count);
    if let Some(path) = spill_path {
        sink.spill.take().unwrap().flush()?;
        let reader = BufReader::with_capacity(1 << 20, File::open(&path.0)?);
        Ok(ReadPairSourceKind::Spill(SpilledReadPairSource {
            reader,
            _path: path,
        }))
    } else {
        Ok(ReadPairSourceKind::Memory(InMemoryReadPairSource::new(
            sink.pairs,
        )))
    }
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

#[derive(Default)]
struct ReadSink {
    pairs: Vec<RawReadPair>,
    spill: Option<BufWriter<File>>,
    count: usize,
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
        for ((name, seq1, qual1), (_, seq2, qual2)) in batch.r1.iter().zip(batch.r2.iter()) {
            if let Some(writer) = &mut self.spill {
                for len in [name.len(), seq1.len(), seq2.len()] {
                    let len = u32::try_from(len).map_err(io::Error::other)?;
                    writer.write_all(&len.to_le_bytes())?;
                }
                for field in [name, seq1, qual1, seq2, qual2] {
                    writer.write_all(field)?;
                }
            } else {
                self.pairs.push(RawReadPair {
                    header: name.to_vec(),
                    seq1: seq1.to_vec(),
                    qual1: qual1.to_vec(),
                    mate2: Some((seq2.to_vec(), qual2.to_vec())),
                    is_fastq: true,
                });
            }
            self.count += 1;
        }
        Ok(())
    }
}

pub(super) enum ReadPairSourceKind {
    Memory(InMemoryReadPairSource),
    Spill(SpilledReadPairSource),
}

impl ReadBatchSource for ReadPairSourceKind {
    fn as_sendable(&mut self) -> Option<&mut (dyn ReadBatchSource + Send)> {
        Some(self)
    }

    fn rewind(&mut self) -> io::Result<()> {
        match self {
            Self::Memory(source) => source.rewind(),
            Self::Spill(source) => source.rewind(),
        }
    }

    fn next_batch(
        &mut self,
        max_reads: usize,
        params: &StarParams,
        out: &mut Vec<EncodedRead>,
    ) -> io::Result<usize> {
        match self {
            Self::Memory(source) => source.next_batch(max_reads, params, out),
            Self::Spill(source) => source.next_batch(max_reads, params, out),
        }
    }
}

pub(super) struct SpilledReadPairSource {
    reader: BufReader<File>,
    _path: TempFile,
}

impl ReadBatchSource for SpilledReadPairSource {
    fn as_sendable(&mut self) -> Option<&mut (dyn ReadBatchSource + Send)> {
        Some(self)
    }

    fn rewind(&mut self) -> io::Result<()> {
        self.reader.rewind()
    }

    fn next_batch(
        &mut self,
        max_reads: usize,
        params: &StarParams,
        out: &mut Vec<EncodedRead>,
    ) -> io::Result<usize> {
        use std::io::BufRead;

        out.clear();
        while out.len() < max_reads && !self.reader.fill_buf()?.is_empty() {
            let mut len = || {
                let mut bytes = [0; 4];
                self.reader.read_exact(&mut bytes)?;
                Ok::<_, io::Error>(u32::from_le_bytes(bytes) as usize)
            };
            let (name, r1, r2) = (len()?, len()?, len()?);
            let mut field = |size| {
                let mut bytes = vec![0; size];
                self.reader.read_exact(&mut bytes)?;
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
        Ok(out.len())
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
    let [data, summary] = nomics_qc::fastqc::reports(BufReader::new(stream), name)?;
    fs::create_dir_all(dir)?;
    fs::write(dir.join("fastqc_data.txt"), data)?;
    fs::write(dir.join("summary.txt"), summary)
}

#[cfg(test)]
mod tests {
    use super::*;
    use nomics_io::deflate::FastDeflater;
    use nomics_prep::trimgalore::fastq::compress_gzip_member;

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
}
