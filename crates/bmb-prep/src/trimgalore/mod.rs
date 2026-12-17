//! Trim Galore 2.3.0 exact paired-end trimming, auto-detection, reports, and
//! in-memory `PairBatchSink` streaming.
//!
//! Specification: `docs/spec/trimgalore.md`.

pub mod align;
pub mod detect;
pub mod fastq;
pub mod quality;
pub mod report;
pub mod trim;

#[cfg(test)]
mod tests;

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use bmb_io::deflate::FastDeflater;

use align::CompiledAdapter;
use detect::{
    AdapterPreset, DetectionResult, autodetect_adapter, detect_poly_g, should_enable_poly_g,
};
use fastq::{
    EMPTY_GZIP_MEMBER, RecordSlab, append_fastq_record, compress_gzip_member, is_gzipped,
    json_report_name, open_fastq_reader, paired_end_output_names, report_name,
    unpaired_output_names,
};
use report::{JsonReportParams, ReportConfig, write_paired_report_files};
use trim::{
    MaxNFilter, PairOutcome, PairValidationStats, TrimParams, TrimStats, UnpairedLengths,
    WorkerScratch, classify_paired,
};

/// Emulated upstream Trim Galore version.
pub const VERSION: &str = "2.3.0";

/// Number of read pairs per parallel work batch (matches Trim Galore 2.3.0).
pub const BATCH_SIZE: usize = 4096;

/// High-level Trim Galore 2.3.0 configuration.
#[derive(Debug, Clone)]
pub struct Config {
    /// Quality Phred score cutoff (`-q` / `--quality`, default `20`).
    pub quality_cutoff: u8,
    /// ASCII Phred offset (`33` for `--phred33`, `64` for `--phred64`).
    pub phred_offset: u8,
    /// Maximum adapter error rate (`-e`, default `0.1`).
    pub error_rate: f64,
    /// Minimum adapter overlap (`--stringency`, default `1`).
    pub stringency: usize,
    /// Minimum read length after trimming (`--length`). `None` uses `20` (or `18` for smallRNA).
    pub length_cutoff: Option<usize>,
    /// Optional maximum read length (`--max_length`).
    pub max_length: Option<usize>,
    /// Optional N-content filter (`--max_n`: `>= 1.0` = count, `< 1.0` = fraction).
    pub max_n: Option<f64>,
    /// Adapter trimming rounds per read (`-n` / `--times`, default `1`).
    pub times: usize,
    /// Explicit R1 adapters `(name, sequence)`. Empty triggers auto-detection (unless `preset` is set).
    pub adapters: Vec<(String, String)>,
    /// Explicit R2 adapters `(name, sequence)`. Empty falls back to R1 adapters.
    pub adapters_r2: Vec<(String, String)>,
    /// Optional built-in preset (`--illumina`, `--nextera`, `--small_rna`, `--stranded_illumina`, `--bgiseq`).
    pub preset: Option<AdapterPreset>,
    /// Suppress adapter trimming if auto-detected winner count `<= threshold` (`--consider_already_trimmed`).
    pub consider_already_trimmed: Option<usize>,
    /// Trim leading and trailing Ns (`--trim-n`).
    pub trim_n: bool,
    /// NextSeq 2-colour quality trimming (`--nextseq`).
    pub nextseq: bool,
    /// MspI RRBS mode (`--rrbs`).
    pub rrbs: bool,
    /// Non-directional RRBS mode (`--non_directional`).
    pub non_directional: bool,
    /// Poly-A / poly-T trimming (`--poly_a`).
    pub poly_a: bool,
    /// Poly-G trimming override: `None` = auto-detect, `Some(true)` = `--poly_g`, `Some(false)` = `--no_poly_g`.
    pub poly_g: Option<bool>,
    /// Fixed 5' clip on R1 (`--clip_R1`).
    pub clip_r1: Option<usize>,
    /// Fixed 5' clip on R2 (`--clip_R2`).
    pub clip_r2: Option<usize>,
    /// Fixed 3' clip on R1 (`--three_prime_clip_R1`).
    pub three_prime_clip_r1: Option<usize>,
    /// Fixed 3' clip on R2 (`--three_prime_clip_R2`).
    pub three_prime_clip_r2: Option<usize>,
    /// Append clipped bases to read ID (`--rename`).
    pub rename: bool,
    /// Discard pairs where neither mate had an adapter (`--discard_untrimmed`).
    pub discard_untrimmed: bool,
    /// Retain unpaired reads when one mate fails length (`--retain_unpaired`).
    pub retain_unpaired: bool,
    /// Minimum length for unpaired rescue (`--length_1` / `--length_2`, default `35` / `35`).
    pub unpaired: UnpairedLengths,
    /// Worker thread count (`--cores`, default `4`). `cores > 1` also enables parallel-mode
    /// unpaired-counter accounting matching Trim Galore 2.3.0.
    pub cores: usize,
    /// Output gzip compression (`None` = mirror R1 `.gz` extension; `Some(false)` = `--dont_gzip`).
    pub gzip: Option<bool>,
    /// Command line string emitted in `*_trimming_report.json`.
    pub command_line: String,
    /// Optional output directory (`-o` / `--output_dir`).
    pub output_dir: Option<PathBuf>,
    /// Optional output stem override (`--basename`).
    pub basename: Option<String>,
    /// Optional display filenames `(r1_name, r2_name)` used in reports and output naming
    /// (defaults to `input_r1.file_name()` / `input_r2.file_name()`).
    pub report_input_names: Option<(String, String)>,
    /// Override parallel unpaired-counter parity independently of worker count (defaults to `cores > 1`).
    pub parallel_accounting_override: Option<bool>,
}

impl Default for Config {
    fn default() -> Self {
        Self {
            quality_cutoff: 20,
            phred_offset: 33,
            error_rate: 0.1,
            stringency: 1,
            length_cutoff: None,
            max_length: None,
            max_n: None,
            times: 1,
            adapters: Vec::new(),
            adapters_r2: Vec::new(),
            preset: None,
            consider_already_trimmed: None,
            trim_n: false,
            nextseq: false,
            rrbs: false,
            non_directional: false,
            poly_a: false,
            poly_g: None,
            clip_r1: None,
            clip_r2: None,
            three_prime_clip_r1: None,
            three_prime_clip_r2: None,
            rename: false,
            discard_untrimmed: false,
            retain_unpaired: false,
            unpaired: UnpairedLengths::default(),
            cores: 4,
            gzip: None,
            command_line: String::new(),
            output_dir: None,
            basename: None,
            report_input_names: None,
            parallel_accounting_override: None,
        }
    }
}

/// Resolved configuration after adapter/poly-G auto-detection and derived defaults.
#[derive(Debug, Clone)]
pub struct ResolvedConfig {
    pub adapters_r1: Vec<(String, String)>,
    pub adapters_r2: Vec<(String, String)>,
    pub length_cutoff: usize,
    pub poly_g: bool,
    pub poly_g_count: Option<usize>,
    pub poly_g_reads_scanned: Option<usize>,
    pub clip_r2: Option<usize>,
    pub gzip: bool,
    pub cores: usize,
    pub params: TrimParams,
    pub report_config: ReportConfig,
    pub json_extra: JsonReportParams,
}

/// Resolve adapters, poly-G auto-detection, smallRNA length adjustment, and RRBS clip_r2.
pub fn resolve_config(
    r1_path: &Path,
    r2_path: &Path,
    config: &Config,
) -> io::Result<(ResolvedConfig, Option<DetectionResult>)> {
    let (adapters_r1, adapters_r2, detection, poly_g_from_detect) = if !config.adapters.is_empty() {
        (
            config.adapters.clone(),
            config.adapters_r2.clone(),
            None,
            None,
        )
    } else if let Some(preset) = config.preset {
        (preset.to_adapter_vec(), preset.to_r2_vec(), None, None)
    } else {
        let det = autodetect_adapter(r1_path, config.consider_already_trimmed)?;
        let pg = Some((det.poly_g_count, det.reads_scanned));
        let r1_vec = det.adapter.to_adapter_vec();
        let r2_vec = det.adapter.to_r2_vec();
        (r1_vec, r2_vec, Some(det), pg)
    };

    let first_adapter_seq = adapters_r1.first().map(|(_, s)| s.as_str()).unwrap_or("");
    let length_cutoff = config.length_cutoff.unwrap_or_else(|| {
        if first_adapter_seq == detect::SMALL_RNA.seq {
            18
        } else {
            20
        }
    });

    let clip_r2 = if config.rrbs && !config.non_directional && config.clip_r2.is_none() {
        Some(2)
    } else {
        config.clip_r2
    };

    let (poly_g, poly_g_count, poly_g_reads_scanned) = match config.poly_g {
        Some(v) => (v, None, None),
        None => {
            let (count, scanned) = match poly_g_from_detect {
                Some(pair) => pair,
                None => detect_poly_g(r1_path)?,
            };
            (
                should_enable_poly_g(count, scanned),
                Some(count),
                Some(scanned),
            )
        }
    };

    let gzip = config.gzip.unwrap_or_else(|| is_gzipped(r1_path));
    let cores = config.cores.max(1);
    let parallel_accounting = config.parallel_accounting_override.unwrap_or(cores > 1);

    let compiled_r1: Vec<CompiledAdapter> = adapters_r1
        .iter()
        .map(|(n, s)| CompiledAdapter::new(n.clone(), s.as_bytes().to_vec(), config.error_rate))
        .collect();
    let compiled_r2: Vec<CompiledAdapter> = adapters_r2
        .iter()
        .map(|(n, s)| CompiledAdapter::new(n.clone(), s.as_bytes().to_vec(), config.error_rate))
        .collect();

    let params = TrimParams {
        adapters: compiled_r1,
        adapters_r2: compiled_r2,
        times: config.times.max(1),
        quality_cutoff: config.quality_cutoff,
        phred_offset: config.phred_offset,
        min_overlap: config.stringency,
        length_cutoff,
        max_length: config.max_length,
        max_n: config.max_n.map(MaxNFilter::from_cli),
        trim_n: config.trim_n,
        clip_r1: config.clip_r1,
        clip_r2,
        three_prime_clip_r1: config.three_prime_clip_r1,
        three_prime_clip_r2: config.three_prime_clip_r2,
        rename: config.rename,
        nextseq: config.nextseq,
        rrbs: config.rrbs,
        non_directional: config.non_directional,
        is_paired: true,
        poly_a: config.poly_a,
        poly_g,
        discard_untrimmed: config.discard_untrimmed,
        retain_unpaired: config.retain_unpaired,
        unpaired: config.unpaired,
        parallel_accounting,
    };

    let (r1_name, r2_name) = match &config.report_input_names {
        Some((a, b)) => (a.clone(), b.clone()),
        None => (
            r1_path
                .file_name()
                .unwrap_or_default()
                .to_string_lossy()
                .to_string(),
            r2_path
                .file_name()
                .unwrap_or_default()
                .to_string_lossy()
                .to_string(),
        ),
    };

    let report_config = ReportConfig {
        version: VERSION.to_string(),
        quality_cutoff: config.quality_cutoff,
        adapters: adapters_r1.clone(),
        adapters_r2: adapters_r2.clone(),
        times: config.times.max(1),
        error_rate: config.error_rate,
        stringency: config.stringency,
        length_cutoff,
        max_length: config.max_length,
        paired: true,
        gzip,
        trim_n: config.trim_n,
        nextseq: config.nextseq,
        rrbs: config.rrbs,
        non_directional: config.non_directional,
        phred_encoding: config.phred_offset,
        poly_a: config.poly_a,
        poly_g,
        command_line: config.command_line.clone(),
        input_filename: r1_name.clone(),
        input_filenames: vec![r1_name, r2_name],
    };

    let json_extra = JsonReportParams {
        clip_r1: config.clip_r1,
        clip_r2,
        three_prime_clip_r1: config.three_prime_clip_r1,
        three_prime_clip_r2: config.three_prime_clip_r2,
        max_n: config.max_n,
        discard_untrimmed: config.discard_untrimmed,
        consider_already_trimmed: config.consider_already_trimmed,
    };

    Ok((
        ResolvedConfig {
            adapters_r1,
            adapters_r2,
            length_cutoff,
            poly_g,
            poly_g_count,
            poly_g_reads_scanned,
            clip_r2,
            gzip,
            cores,
            params,
            report_config,
            json_extra,
        },
        detection,
    ))
}

// ── Streaming PairBatchSink API ─────────────────────────────────────────────

/// One ordered batch of surviving trimmed paired-end records.
#[derive(Debug, Clone)]
pub struct TrimmedBatch {
    pub seq: u64,
    /// Surviving R1 records in exact input order.
    pub r1: RecordSlab,
    /// Surviving R2 records in exact input order (1:1 lockstep with `r1`).
    pub r2: RecordSlab,
    /// Optional rescued unpaired R1 records (populated when `retain_unpaired` is true).
    pub unpaired_r1: Option<RecordSlab>,
    /// Optional rescued unpaired R2 records (populated when `retain_unpaired` is true).
    pub unpaired_r2: Option<RecordSlab>,
}

/// Consumer trait for streaming trimmed paired-end batches in strict input order.
///
/// Fused `bmb rnaseq` implements this to fan surviving slabs directly into
/// FastQC accumulators and the STAR aligner queue with zero trimmed `.fq.gz` I/O.
pub trait PairBatchSink {
    fn on_batch(&mut self, batch: TrimmedBatch) -> io::Result<()>;
    fn finish(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// Sink that collects all surviving R1 and R2 records into in-memory [`RecordSlab`]s.
#[derive(Debug, Default)]
pub struct VecSink {
    pub r1: RecordSlab,
    pub r2: RecordSlab,
    pub unpaired_r1: RecordSlab,
    pub unpaired_r2: RecordSlab,
    pub batches_seen: u64,
}

impl VecSink {
    pub fn new() -> Self {
        Self::default()
    }
}

impl PairBatchSink for VecSink {
    fn on_batch(&mut self, batch: TrimmedBatch) -> io::Result<()> {
        for (id, seq, qual) in batch.r1.iter() {
            self.r1.push(id, seq, qual);
        }
        for (id, seq, qual) in batch.r2.iter() {
            self.r2.push(id, seq, qual);
        }
        if let Some(u1) = &batch.unpaired_r1 {
            for (id, seq, qual) in u1.iter() {
                self.unpaired_r1.push(id, seq, qual);
            }
        }
        if let Some(u2) = &batch.unpaired_r2 {
            for (id, seq, qual) in u2.iter() {
                self.unpaired_r2.push(id, seq, qual);
            }
        }
        self.batches_seen += 1;
        Ok(())
    }
}

/// Sink wrapping an arbitrary `FnMut(TrimmedBatch) -> io::Result<()>` callback.
pub struct CallbackSink<F> {
    f: F,
}

impl<F: FnMut(TrimmedBatch) -> io::Result<()>> CallbackSink<F> {
    pub fn new(f: F) -> Self {
        Self { f }
    }
}

impl<F: FnMut(TrimmedBatch) -> io::Result<()>> PairBatchSink for CallbackSink<F> {
    fn on_batch(&mut self, batch: TrimmedBatch) -> io::Result<()> {
        (self.f)(batch)
    }
}

/// Sink that counts surviving pairs and discards records (for pure trimming benchmarks).
#[derive(Debug, Default)]
pub struct NullSink {
    pub batches_seen: u64,
    pub pairs_seen: u64,
}

impl PairBatchSink for NullSink {
    fn on_batch(&mut self, batch: TrimmedBatch) -> io::Result<()> {
        self.batches_seen += 1;
        self.pairs_seen += batch.r1.len() as u64;
        Ok(())
    }
}

/// Sink that writes trimmed batches directly to FASTQ or `.fq.gz` files on disk.
///
/// Note: For maximum multi-core gzip write throughput, [`run_paired_files`]
/// compresses batches inside the worker threads directly; `DiskFastqSink` is
/// provided for callers driving [`run_paired_streaming`] directly (e.g. a tee
/// sink for `--keep-trimmed` alongside in-memory consumers).
pub struct DiskFastqSink {
    out_r1: BufWriter<File>,
    out_r2: BufWriter<File>,
    out_up_r1: Option<BufWriter<File>>,
    out_up_r2: Option<BufWriter<File>>,
    gzip: bool,
    deflater: FastDeflater,
    raw_buf: Vec<u8>,
    gz_buf: Vec<u8>,
    wrote_r1: bool,
    wrote_r2: bool,
    wrote_up_r1: bool,
    wrote_up_r2: bool,
}

impl DiskFastqSink {
    pub fn create(
        r1_path: &Path,
        r2_path: &Path,
        unpaired_r1_path: Option<&Path>,
        unpaired_r2_path: Option<&Path>,
        gzip: bool,
    ) -> io::Result<Self> {
        let out_r1 = BufWriter::with_capacity(1 << 20, File::create(r1_path)?);
        let out_r2 = BufWriter::with_capacity(1 << 20, File::create(r2_path)?);
        let out_up_r1 = unpaired_r1_path
            .map(|p| File::create(p).map(|f| BufWriter::with_capacity(1 << 18, f)))
            .transpose()?;
        let out_up_r2 = unpaired_r2_path
            .map(|p| File::create(p).map(|f| BufWriter::with_capacity(1 << 18, f)))
            .transpose()?;
        Ok(Self {
            out_r1,
            out_r2,
            out_up_r1,
            out_up_r2,
            gzip,
            deflater: FastDeflater::new(),
            raw_buf: Vec::with_capacity(1 << 20),
            gz_buf: Vec::with_capacity(1 << 20),
            wrote_r1: false,
            wrote_r2: false,
            wrote_up_r1: false,
            wrote_up_r2: false,
        })
    }

    fn write_slab(
        w: &mut BufWriter<File>,
        slab: &RecordSlab,
        gzip: bool,
        deflater: &mut FastDeflater,
        raw_buf: &mut Vec<u8>,
        gz_buf: &mut Vec<u8>,
        wrote_flag: &mut bool,
    ) -> io::Result<()> {
        if slab.is_empty() {
            return Ok(());
        }
        raw_buf.clear();
        slab.format_fastq(raw_buf);
        if gzip {
            gz_buf.clear();
            compress_gzip_member(deflater, raw_buf, gz_buf);
            w.write_all(gz_buf)?;
        } else {
            w.write_all(raw_buf)?;
        }
        *wrote_flag = true;
        Ok(())
    }
}

impl PairBatchSink for DiskFastqSink {
    fn on_batch(&mut self, batch: TrimmedBatch) -> io::Result<()> {
        Self::write_slab(
            &mut self.out_r1,
            &batch.r1,
            self.gzip,
            &mut self.deflater,
            &mut self.raw_buf,
            &mut self.gz_buf,
            &mut self.wrote_r1,
        )?;
        Self::write_slab(
            &mut self.out_r2,
            &batch.r2,
            self.gzip,
            &mut self.deflater,
            &mut self.raw_buf,
            &mut self.gz_buf,
            &mut self.wrote_r2,
        )?;
        if let (Some(w), Some(u1)) = (self.out_up_r1.as_mut(), &batch.unpaired_r1) {
            Self::write_slab(
                w,
                u1,
                self.gzip,
                &mut self.deflater,
                &mut self.raw_buf,
                &mut self.gz_buf,
                &mut self.wrote_up_r1,
            )?;
        }
        if let (Some(w), Some(u2)) = (self.out_up_r2.as_mut(), &batch.unpaired_r2) {
            Self::write_slab(
                w,
                u2,
                self.gzip,
                &mut self.deflater,
                &mut self.raw_buf,
                &mut self.gz_buf,
                &mut self.wrote_up_r2,
            )?;
        }
        Ok(())
    }

    fn finish(&mut self) -> io::Result<()> {
        if self.gzip {
            if !self.wrote_r1 {
                self.out_r1.write_all(&EMPTY_GZIP_MEMBER)?;
            }
            if !self.wrote_r2 {
                self.out_r2.write_all(&EMPTY_GZIP_MEMBER)?;
            }
            if let Some(w) = self.out_up_r1.as_mut()
                && !self.wrote_up_r1
            {
                w.write_all(&EMPTY_GZIP_MEMBER)?;
            }
            if let Some(w) = self.out_up_r2.as_mut()
                && !self.wrote_up_r2
            {
                w.write_all(&EMPTY_GZIP_MEMBER)?;
            }
        }
        self.out_r1.flush()?;
        self.out_r2.flush()?;
        if let Some(w) = self.out_up_r1.as_mut() {
            w.flush()?;
        }
        if let Some(w) = self.out_up_r2.as_mut() {
            w.flush()?;
        }
        Ok(())
    }
}

/// Output file paths written by [`run_paired_files`].
#[derive(Debug, Clone)]
pub struct PairedOutputs {
    pub val_1: PathBuf,
    pub val_2: PathBuf,
    pub unpaired_1: Option<PathBuf>,
    pub unpaired_2: Option<PathBuf>,
    pub report_r1_txt: PathBuf,
    pub report_r1_json: PathBuf,
    pub report_r2_txt: PathBuf,
    pub report_r2_json: PathBuf,
}

/// Complete result of a paired-end Trim Galore run.
#[derive(Debug, Clone)]
pub struct RunResult {
    pub resolved: ResolvedConfig,
    pub detection: Option<DetectionResult>,
    pub stats_r1: TrimStats,
    pub stats_r2: TrimStats,
    pub pair_stats: PairValidationStats,
    pub outputs: Option<PairedOutputs>,
}

impl RunResult {
    /// Write R1 and R2 text and JSON trimming reports to `output_dir` (or alongside inputs).
    pub fn write_reports(
        &self,
        r1_path: &Path,
        r2_path: &Path,
        output_dir: Option<&Path>,
    ) -> io::Result<(PathBuf, PathBuf, PathBuf, PathBuf)> {
        if let Some(dir) = output_dir {
            std::fs::create_dir_all(dir)?;
        }
        let r1_display = self
            .resolved
            .report_config
            .input_filenames
            .first()
            .cloned()
            .unwrap_or_default();
        let r2_display = self
            .resolved
            .report_config
            .input_filenames
            .get(1)
            .cloned()
            .unwrap_or_default();

        let r1_name_path = Path::new(&r1_display);
        let r2_name_path = Path::new(&r2_display);
        let dir = output_dir.or_else(|| r1_path.parent());

        let r1_txt = report_name(r1_name_path, dir);
        let r1_json = json_report_name(r1_name_path, dir);
        let r2_txt = report_name(r2_name_path, dir.or_else(|| r2_path.parent()));
        let r2_json = json_report_name(r2_name_path, dir.or_else(|| r2_path.parent()));

        write_paired_report_files(
            &r1_txt,
            &r1_json,
            &r2_txt,
            &r2_json,
            &self.resolved.report_config,
            &r1_display,
            &r2_display,
            &self.stats_r1,
            &self.stats_r2,
            &self.pair_stats,
            &self.resolved.json_extra,
        )?;
        Ok((r1_txt, r1_json, r2_txt, r2_json))
    }
}

// ── Parallel Pipeline Core ──────────────────────────────────────────────────

type RawWork = Option<(u64, RecordSlab, RecordSlab)>;

struct StreamBatchResult {
    batch: TrimmedBatch,
    stats_r1: TrimStats,
    stats_r2: TrimStats,
    pair_stats: PairValidationStats,
}

struct StreamBatchStats {
    seq: u64,
    r1: TrimStats,
    r2: TrimStats,
    pair: PairValidationStats,
}

struct DiskBatchResult {
    seq: u64,
    bytes_r1: Vec<u8>,
    bytes_r2: Vec<u8>,
    bytes_up_r1: Vec<u8>,
    bytes_up_r2: Vec<u8>,
    stats_r1: TrimStats,
    stats_r2: TrimStats,
    pair_stats: PairValidationStats,
}

fn read_pair_batches(
    r1_path: &Path,
    r2_path: &Path,
    txs: &[mpsc::SyncSender<RawWork>],
) -> io::Result<()> {
    let mut reader_r1 = open_fastq_reader(r1_path)?;
    let mut reader_r2 = open_fastq_reader(r2_path)?;
    let num_workers = txs.len();
    let mut seq: u64 = 0;

    loop {
        let mut slab_r1 = RecordSlab::with_capacity(BATCH_SIZE, BATCH_SIZE * 240);
        let mut slab_r2 = RecordSlab::with_capacity(BATCH_SIZE, BATCH_SIZE * 240);

        for _ in 0..BATCH_SIZE {
            let got1 = reader_r1.read_next_into_slab(&mut slab_r1)?;
            let got2 = reader_r2.read_next_into_slab(&mut slab_r2)?;
            match (got1, got2) {
                (true, true) => {}
                (false, false) => break,
                (true, false) => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "Read 2 file is truncated — R1 has more reads than R2",
                    ));
                }
                (false, true) => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "Read 1 file is truncated — R2 has more reads than R1",
                    ));
                }
            }
        }

        if slab_r1.is_empty() {
            break;
        }

        let worker_idx = (seq as usize) % num_workers;
        if txs[worker_idx].send(Some((seq, slab_r1, slab_r2))).is_err() {
            // Downstream errored or closed; stop cleanly.
            return Ok(());
        }
        seq += 1;
    }

    for tx in txs {
        let _ = tx.send(None);
    }
    Ok(())
}

fn process_streaming_batch(
    seq: u64,
    raw_r1: &RecordSlab,
    raw_r2: &RecordSlab,
    params: &TrimParams,
    scratch: &mut WorkerScratch,
) -> StreamBatchResult {
    let count = raw_r1.len();
    let mut out_r1 = RecordSlab::with_capacity(count, raw_r1.data.len());
    let mut out_r2 = RecordSlab::with_capacity(count, raw_r2.data.len());
    let mut out_up_r1 = params.retain_unpaired.then(RecordSlab::new);
    let mut out_up_r2 = params.retain_unpaired.then(RecordSlab::new);

    let mut stats_r1 = TrimStats::with_adapter_count(params.adapters.len());
    let mut stats_r2 = TrimStats::with_adapter_count(params.r2_adapter_count());
    let mut pair_stats = PairValidationStats::default();

    for i in 0..count {
        let (id1, seq1, qual1) = raw_r1.get(i);
        let (id2, seq2, qual2) = raw_r2.get(i);
        scratch.rec1.set_from(id1, seq1, qual1);
        scratch.rec2.set_from(id2, seq2, qual2);

        match classify_paired(
            &mut scratch.rec1,
            &mut scratch.rec2,
            params,
            &mut stats_r1,
            &mut stats_r2,
            &mut pair_stats,
            &mut scratch.dp,
            &mut scratch.matches_r1,
            &mut scratch.matches_r2,
            &mut scratch.clipped_buf,
        ) {
            PairOutcome::Pass => {
                out_r1.push(&scratch.rec1.id, &scratch.rec1.seq, &scratch.rec1.qual);
                out_r2.push(&scratch.rec2.id, &scratch.rec2.seq, &scratch.rec2.qual);
            }
            PairOutcome::Discarded => {}
            PairOutcome::Unpaired { r1_ok, r2_ok } => {
                if let Some(u1) = out_up_r1.as_mut()
                    && r1_ok
                {
                    u1.push(&scratch.rec1.id, &scratch.rec1.seq, &scratch.rec1.qual);
                }
                if let Some(u2) = out_up_r2.as_mut()
                    && r2_ok
                {
                    u2.push(&scratch.rec2.id, &scratch.rec2.seq, &scratch.rec2.qual);
                }
            }
        }
    }

    StreamBatchResult {
        batch: TrimmedBatch {
            seq,
            r1: out_r1,
            r2: out_r2,
            unpaired_r1: out_up_r1,
            unpaired_r2: out_up_r2,
        },
        stats_r1,
        stats_r2,
        pair_stats,
    }
}

#[allow(clippy::too_many_arguments)]
fn process_disk_batch(
    seq: u64,
    raw_r1: &RecordSlab,
    raw_r2: &RecordSlab,
    params: &TrimParams,
    gzip: bool,
    scratch: &mut WorkerScratch,
    deflater: &mut FastDeflater,
    raw_buf_r1: &mut Vec<u8>,
    raw_buf_r2: &mut Vec<u8>,
    raw_buf_up_r1: &mut Vec<u8>,
    raw_buf_up_r2: &mut Vec<u8>,
) -> DiskBatchResult {
    let count = raw_r1.len();
    raw_buf_r1.clear();
    raw_buf_r2.clear();
    raw_buf_up_r1.clear();
    raw_buf_up_r2.clear();

    let mut stats_r1 = TrimStats::with_adapter_count(params.adapters.len());
    let mut stats_r2 = TrimStats::with_adapter_count(params.r2_adapter_count());
    let mut pair_stats = PairValidationStats::default();

    for i in 0..count {
        let (id1, seq1, qual1) = raw_r1.get(i);
        let (id2, seq2, qual2) = raw_r2.get(i);
        scratch.rec1.set_from(id1, seq1, qual1);
        scratch.rec2.set_from(id2, seq2, qual2);

        match classify_paired(
            &mut scratch.rec1,
            &mut scratch.rec2,
            params,
            &mut stats_r1,
            &mut stats_r2,
            &mut pair_stats,
            &mut scratch.dp,
            &mut scratch.matches_r1,
            &mut scratch.matches_r2,
            &mut scratch.clipped_buf,
        ) {
            PairOutcome::Pass => {
                append_fastq_record(
                    raw_buf_r1,
                    &scratch.rec1.id,
                    &scratch.rec1.seq,
                    &scratch.rec1.qual,
                );
                append_fastq_record(
                    raw_buf_r2,
                    &scratch.rec2.id,
                    &scratch.rec2.seq,
                    &scratch.rec2.qual,
                );
            }
            PairOutcome::Discarded => {}
            PairOutcome::Unpaired { r1_ok, r2_ok } => {
                if params.retain_unpaired {
                    if r1_ok {
                        append_fastq_record(
                            raw_buf_up_r1,
                            &scratch.rec1.id,
                            &scratch.rec1.seq,
                            &scratch.rec1.qual,
                        );
                    }
                    if r2_ok {
                        append_fastq_record(
                            raw_buf_up_r2,
                            &scratch.rec2.id,
                            &scratch.rec2.seq,
                            &scratch.rec2.qual,
                        );
                    }
                }
            }
        }
    }

    let (bytes_r1, bytes_r2, bytes_up_r1, bytes_up_r2) = if gzip {
        let mut gz1 = Vec::new();
        let mut gz2 = Vec::new();
        let mut gzu1 = Vec::new();
        let mut gzu2 = Vec::new();
        if !raw_buf_r1.is_empty() {
            compress_gzip_member(deflater, raw_buf_r1, &mut gz1);
        }
        if !raw_buf_r2.is_empty() {
            compress_gzip_member(deflater, raw_buf_r2, &mut gz2);
        }
        if !raw_buf_up_r1.is_empty() {
            compress_gzip_member(deflater, raw_buf_up_r1, &mut gzu1);
        }
        if !raw_buf_up_r2.is_empty() {
            compress_gzip_member(deflater, raw_buf_up_r2, &mut gzu2);
        }
        (gz1, gz2, gzu1, gzu2)
    } else {
        (
            raw_buf_r1.clone(),
            raw_buf_r2.clone(),
            raw_buf_up_r1.clone(),
            raw_buf_up_r2.clone(),
        )
    };

    DiskBatchResult {
        seq,
        bytes_r1,
        bytes_r2,
        bytes_up_r1,
        bytes_up_r2,
        stats_r1,
        stats_r2,
        pair_stats,
    }
}

/// Run paired-end Trim Galore 2.3.0 streaming trimmed batches into `sink` in exact input order.
///
/// Does not write `.fq.gz` or report files on its own — callers can invoke
/// [`RunResult::write_reports`] after completion if reports are desired.
pub fn run_paired_streaming<S: PairBatchSink>(
    r1_path: &Path,
    r2_path: &Path,
    config: &Config,
    sink: &mut S,
) -> io::Result<RunResult> {
    let result =
        run_paired_prepared(r1_path, r2_path, config, |_, batch| batch, |batch| sink.on_batch(batch))?;
    sink.finish()?;
    Ok(result)
}

/// Like [`run_paired_streaming`], with part of the caller's work done on the trimming threads.
/// `prepare` gets each batch with the reads it was trimmed from, in any order. `on_batch` gets
/// what it returns, in input order.
pub fn run_paired_prepared<T: Send>(
    r1_path: &Path,
    r2_path: &Path,
    config: &Config,
    prepare: impl Fn([RecordSlab; 2], TrimmedBatch) -> T + Sync,
    on_batch: impl FnMut(T) -> io::Result<()>,
) -> io::Result<RunResult> {
    let (resolved, detection) = resolve_config(r1_path, r2_path, config)?;
    let (stats_r1, stats_r2, pair_stats) =
        run_paired_prepared_resolved(r1_path, r2_path, &resolved, prepare, on_batch)?;
    Ok(RunResult {
        resolved,
        detection,
        stats_r1,
        stats_r2,
        pair_stats,
        outputs: None,
    })
}

fn run_paired_prepared_resolved<T: Send>(
    r1_path: &Path,
    r2_path: &Path,
    resolved: &ResolvedConfig,
    prepare: impl Fn([RecordSlab; 2], TrimmedBatch) -> T + Sync,
    mut on_batch: impl FnMut(T) -> io::Result<()>,
) -> io::Result<(TrimStats, TrimStats, PairValidationStats)> {
    let params = &resolved.params;
    let cores = resolved.cores;

    if cores == 1 {
        let mut reader_r1 = open_fastq_reader(r1_path)?;
        let mut reader_r2 = open_fastq_reader(r2_path)?;
        let mut scratch = WorkerScratch::new();
        let mut total_r1 = TrimStats::with_adapter_count(params.adapters.len());
        let mut total_r2 = TrimStats::with_adapter_count(params.r2_adapter_count());
        let mut total_pair = PairValidationStats::default();
        let mut seq: u64 = 0;

        loop {
            let mut slab_r1 = RecordSlab::with_capacity(BATCH_SIZE, BATCH_SIZE * 240);
            let mut slab_r2 = RecordSlab::with_capacity(BATCH_SIZE, BATCH_SIZE * 240);
            for _ in 0..BATCH_SIZE {
                let g1 = reader_r1.read_next_into_slab(&mut slab_r1)?;
                let g2 = reader_r2.read_next_into_slab(&mut slab_r2)?;
                match (g1, g2) {
                    (true, true) => {}
                    (false, false) => break,
                    (true, false) => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "Read 2 file is truncated — R1 has more reads than R2",
                        ));
                    }
                    (false, true) => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "Read 1 file is truncated — R2 has more reads than R1",
                        ));
                    }
                }
            }
            if slab_r1.is_empty() {
                break;
            }
            let res = process_streaming_batch(seq, &slab_r1, &slab_r2, params, &mut scratch);
            total_r1.merge(&res.stats_r1);
            total_r2.merge(&res.stats_r2);
            total_pair.merge(&res.pair_stats);
            on_batch(prepare([slab_r1, slab_r2], res.batch))?;
            seq += 1;
        }
        return Ok((total_r1, total_r2, total_pair));
    }

    let mut work_txs = Vec::with_capacity(cores);
    let mut work_rxs = Vec::with_capacity(cores);
    for _ in 0..cores {
        let (tx, rx) = mpsc::sync_channel::<RawWork>(2);
        work_txs.push(tx);
        work_rxs.push(rx);
    }
    let (res_tx, res_rx) = mpsc::sync_channel::<(StreamBatchStats, T)>(cores * 2);

    std::thread::scope(|s| -> io::Result<(TrimStats, TrimStats, PairValidationStats)> {
        for rx in work_rxs {
            let rtx = res_tx.clone();
            let prepare = &prepare;
            s.spawn(move || {
                let mut scratch = WorkerScratch::new();
                while let Ok(Some((seq, slab_r1, slab_r2))) = rx.recv() {
                    let res = process_streaming_batch(seq, &slab_r1, &slab_r2, params, &mut scratch);
                    let stats = StreamBatchStats {
                        seq,
                        r1: res.stats_r1,
                        r2: res.stats_r2,
                        pair: res.pair_stats,
                    };
                    if rtx.send((stats, prepare([slab_r1, slab_r2], res.batch))).is_err() {
                        break;
                    }
                }
            });
        }
        drop(res_tx);

        let reader_handle = s.spawn(move || read_pair_batches(r1_path, r2_path, &work_txs));

        let mut expected: u64 = 0;
        let mut pending: BTreeMap<u64, (StreamBatchStats, T)> = BTreeMap::new();
        let mut total_r1 = TrimStats::with_adapter_count(params.adapters.len());
        let mut total_r2 = TrimStats::with_adapter_count(params.r2_adapter_count());
        let mut total_pair = PairValidationStats::default();
        let mut sink_err: Option<io::Error> = None;

        'collect: while let Ok(res) = res_rx.recv() {
            pending.insert(res.0.seq, res);
            while let Some((stats, prepared)) = pending.remove(&expected) {
                total_r1.merge(&stats.r1);
                total_r2.merge(&stats.r2);
                total_pair.merge(&stats.pair);
                if let Err(e) = on_batch(prepared) {
                    sink_err = Some(e);
                    break 'collect;
                }
                expected += 1;
            }
        }
        drop(res_rx);

        let reader_err = match reader_handle.join() {
            Ok(Ok(())) => None,
            Ok(Err(e)) => Some(e),
            Err(_) => Some(io::Error::other("Trim Galore reader thread panicked")),
        };

        if let Some(e) = reader_err.or(sink_err) {
            return Err(e);
        }
        Ok((total_r1, total_r2, total_pair))
    })
}

/// Run paired-end Trim Galore 2.3.0 writing validated FASTQ (`.fq.gz` / `.fq`),
/// optional unpaired FASTQ, and byte-exact `.txt` + `.json` trimming reports to disk.
///
/// Uses worker-parallel RFC 1952 gzip compression (`FastDeflater` + hardware CRC32)
/// so compression scales linearly across all `cores`.
pub fn run_paired_files(
    r1_path: &Path,
    r2_path: &Path,
    config: &Config,
) -> io::Result<RunResult> {
    if let Some(dir) = &config.output_dir {
        std::fs::create_dir_all(dir)?;
    }

    let (resolved, detection) = resolve_config(r1_path, r2_path, config)?;
    let r1_name_path = config
        .report_input_names
        .as_ref()
        .map(|(a, _)| PathBuf::from(a))
        .unwrap_or_else(|| r1_path.to_path_buf());
    let r2_name_path = config
        .report_input_names
        .as_ref()
        .map(|(_, b)| PathBuf::from(b))
        .unwrap_or_else(|| r2_path.to_path_buf());

    let out_dir = config
        .output_dir
        .as_deref()
        .or_else(|| r1_path.parent());

    let (val_1, val_2) = paired_end_output_names(
        &r1_name_path,
        &r2_name_path,
        out_dir,
        config.basename.as_deref(),
        resolved.gzip,
    );
    let (unpaired_1, unpaired_2) = if config.retain_unpaired {
        let (u1, u2) = unpaired_output_names(
            &r1_name_path,
            &r2_name_path,
            out_dir,
            config.basename.as_deref(),
            resolved.gzip,
        );
        (Some(u1), Some(u2))
    } else {
        (None, None)
    };

    let (stats_r1, stats_r2, pair_stats) = run_paired_disk_resolved(
        r1_path,
        r2_path,
        &val_1,
        &val_2,
        unpaired_1.as_deref(),
        unpaired_2.as_deref(),
        &resolved,
    )?;

    let mut result = RunResult {
        resolved,
        detection,
        stats_r1,
        stats_r2,
        pair_stats,
        outputs: None,
    };

    let (report_r1_txt, report_r1_json, report_r2_txt, report_r2_json) =
        result.write_reports(r1_path, r2_path, out_dir)?;

    result.outputs = Some(PairedOutputs {
        val_1,
        val_2,
        unpaired_1,
        unpaired_2,
        report_r1_txt,
        report_r1_json,
        report_r2_txt,
        report_r2_json,
    });

    Ok(result)
}

fn run_paired_disk_resolved(
    r1_path: &Path,
    r2_path: &Path,
    val_1: &Path,
    val_2: &Path,
    unpaired_1: Option<&Path>,
    unpaired_2: Option<&Path>,
    resolved: &ResolvedConfig,
) -> io::Result<(TrimStats, TrimStats, PairValidationStats)> {
    let params = &resolved.params;
    let gzip = resolved.gzip;
    let cores = resolved.cores;

    let mut out_r1 = BufWriter::with_capacity(1 << 20, File::create(val_1)?);
    let mut out_r2 = BufWriter::with_capacity(1 << 20, File::create(val_2)?);
    let mut out_up_r1 = unpaired_1
        .map(|p| File::create(p).map(|f| BufWriter::with_capacity(1 << 18, f)))
        .transpose()?;
    let mut out_up_r2 = unpaired_2
        .map(|p| File::create(p).map(|f| BufWriter::with_capacity(1 << 18, f)))
        .transpose()?;

    let mut wrote_r1 = false;
    let mut wrote_r2 = false;
    let mut wrote_up_r1 = false;
    let mut wrote_up_r2 = false;

    if cores == 1 {
        let mut reader_r1 = open_fastq_reader(r1_path)?;
        let mut reader_r2 = open_fastq_reader(r2_path)?;
        let mut scratch = WorkerScratch::new();
        let mut deflater = FastDeflater::new();
        let mut raw_buf_r1 = Vec::with_capacity(BATCH_SIZE * 256);
        let mut raw_buf_r2 = Vec::with_capacity(BATCH_SIZE * 256);
        let mut raw_buf_up_r1 = Vec::new();
        let mut raw_buf_up_r2 = Vec::new();

        let mut total_r1 = TrimStats::with_adapter_count(params.adapters.len());
        let mut total_r2 = TrimStats::with_adapter_count(params.r2_adapter_count());
        let mut total_pair = PairValidationStats::default();
        let mut seq: u64 = 0;

        loop {
            let mut slab_r1 = RecordSlab::with_capacity(BATCH_SIZE, BATCH_SIZE * 240);
            let mut slab_r2 = RecordSlab::with_capacity(BATCH_SIZE, BATCH_SIZE * 240);
            for _ in 0..BATCH_SIZE {
                let g1 = reader_r1.read_next_into_slab(&mut slab_r1)?;
                let g2 = reader_r2.read_next_into_slab(&mut slab_r2)?;
                match (g1, g2) {
                    (true, true) => {}
                    (false, false) => break,
                    (true, false) => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "Read 2 file is truncated — R1 has more reads than R2",
                        ));
                    }
                    (false, true) => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "Read 1 file is truncated — R2 has more reads than R1",
                        ));
                    }
                }
            }
            if slab_r1.is_empty() {
                break;
            }
            let r = process_disk_batch(
                seq,
                &slab_r1,
                &slab_r2,
                params,
                gzip,
                &mut scratch,
                &mut deflater,
                &mut raw_buf_r1,
                &mut raw_buf_r2,
                &mut raw_buf_up_r1,
                &mut raw_buf_up_r2,
            );
            if !r.bytes_r1.is_empty() {
                out_r1.write_all(&r.bytes_r1)?;
                wrote_r1 = true;
            }
            if !r.bytes_r2.is_empty() {
                out_r2.write_all(&r.bytes_r2)?;
                wrote_r2 = true;
            }
            if let Some(w) = out_up_r1.as_mut()
                && !r.bytes_up_r1.is_empty()
            {
                w.write_all(&r.bytes_up_r1)?;
                wrote_up_r1 = true;
            }
            if let Some(w) = out_up_r2.as_mut()
                && !r.bytes_up_r2.is_empty()
            {
                w.write_all(&r.bytes_up_r2)?;
                wrote_up_r2 = true;
            }
            total_r1.merge(&r.stats_r1);
            total_r2.merge(&r.stats_r2);
            total_pair.merge(&r.pair_stats);
            seq += 1;
        }

        if gzip {
            if !wrote_r1 {
                out_r1.write_all(&EMPTY_GZIP_MEMBER)?;
            }
            if !wrote_r2 {
                out_r2.write_all(&EMPTY_GZIP_MEMBER)?;
            }
            if let Some(w) = out_up_r1.as_mut()
                && !wrote_up_r1
            {
                w.write_all(&EMPTY_GZIP_MEMBER)?;
            }
            if let Some(w) = out_up_r2.as_mut()
                && !wrote_up_r2
            {
                w.write_all(&EMPTY_GZIP_MEMBER)?;
            }
        }
        out_r1.flush()?;
        out_r2.flush()?;
        if let Some(w) = out_up_r1.as_mut() {
            w.flush()?;
        }
        if let Some(w) = out_up_r2.as_mut() {
            w.flush()?;
        }
        return Ok((total_r1, total_r2, total_pair));
    }

    let mut work_txs = Vec::with_capacity(cores);
    let mut work_rxs = Vec::with_capacity(cores);
    for _ in 0..cores {
        let (tx, rx) = mpsc::sync_channel::<RawWork>(2);
        work_txs.push(tx);
        work_rxs.push(rx);
    }
    let (res_tx, res_rx) = mpsc::sync_channel::<DiskBatchResult>(cores * 2);

    std::thread::scope(|s| -> io::Result<(TrimStats, TrimStats, PairValidationStats)> {
        for rx in work_rxs {
            let rtx = res_tx.clone();
            s.spawn(move || {
                let mut scratch = WorkerScratch::new();
                let mut deflater = FastDeflater::new();
                let mut raw_buf_r1 = Vec::with_capacity(BATCH_SIZE * 256);
                let mut raw_buf_r2 = Vec::with_capacity(BATCH_SIZE * 256);
                let mut raw_buf_up_r1 = Vec::new();
                let mut raw_buf_up_r2 = Vec::new();

                while let Ok(Some((seq, slab_r1, slab_r2))) = rx.recv() {
                    let res = process_disk_batch(
                        seq,
                        &slab_r1,
                        &slab_r2,
                        params,
                        gzip,
                        &mut scratch,
                        &mut deflater,
                        &mut raw_buf_r1,
                        &mut raw_buf_r2,
                        &mut raw_buf_up_r1,
                        &mut raw_buf_up_r2,
                    );
                    if rtx.send(res).is_err() {
                        break;
                    }
                }
            });
        }
        drop(res_tx);

        let reader_handle = s.spawn(move || read_pair_batches(r1_path, r2_path, &work_txs));

        let mut expected: u64 = 0;
        let mut pending: BTreeMap<u64, DiskBatchResult> = BTreeMap::new();
        let mut total_r1 = TrimStats::with_adapter_count(params.adapters.len());
        let mut total_r2 = TrimStats::with_adapter_count(params.r2_adapter_count());
        let mut total_pair = PairValidationStats::default();
        let mut write_err: Option<io::Error> = None;

        'collect: while let Ok(res) = res_rx.recv() {
            pending.insert(res.seq, res);
            while let Some(r) = pending.remove(&expected) {
                let mut write_one = || -> io::Result<()> {
                    if !r.bytes_r1.is_empty() {
                        out_r1.write_all(&r.bytes_r1)?;
                        wrote_r1 = true;
                    }
                    if !r.bytes_r2.is_empty() {
                        out_r2.write_all(&r.bytes_r2)?;
                        wrote_r2 = true;
                    }
                    if let Some(w) = out_up_r1.as_mut()
                        && !r.bytes_up_r1.is_empty()
                    {
                        w.write_all(&r.bytes_up_r1)?;
                        wrote_up_r1 = true;
                    }
                    if let Some(w) = out_up_r2.as_mut()
                        && !r.bytes_up_r2.is_empty()
                    {
                        w.write_all(&r.bytes_up_r2)?;
                        wrote_up_r2 = true;
                    }
                    Ok(())
                };
                if let Err(e) = write_one() {
                    write_err = Some(e);
                    break 'collect;
                }
                total_r1.merge(&r.stats_r1);
                total_r2.merge(&r.stats_r2);
                total_pair.merge(&r.pair_stats);
                expected += 1;
            }
        }
        drop(res_rx);

        let reader_err = match reader_handle.join() {
            Ok(Ok(())) => None,
            Ok(Err(e)) => Some(e),
            Err(_) => Some(io::Error::other("Trim Galore reader thread panicked")),
        };

        if let Some(e) = reader_err.or(write_err) {
            return Err(e);
        }

        if gzip {
            if !wrote_r1 {
                out_r1.write_all(&EMPTY_GZIP_MEMBER)?;
            }
            if !wrote_r2 {
                out_r2.write_all(&EMPTY_GZIP_MEMBER)?;
            }
            if let Some(w) = out_up_r1.as_mut()
                && !wrote_up_r1
            {
                w.write_all(&EMPTY_GZIP_MEMBER)?;
            }
            if let Some(w) = out_up_r2.as_mut()
                && !wrote_up_r2
            {
                w.write_all(&EMPTY_GZIP_MEMBER)?;
            }
        }
        out_r1.flush()?;
        out_r2.flush()?;
        if let Some(w) = out_up_r1.as_mut() {
            w.flush()?;
        }
        if let Some(w) = out_up_r2.as_mut() {
            w.flush()?;
        }
        Ok((total_r1, total_r2, total_pair))
    })
}
