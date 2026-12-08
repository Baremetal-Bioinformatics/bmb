//! sarek's `reports/` tree for `nomics run --reports`: the QC reports sarek 3.10.0 publishes
//! by default, at sarek's paths and under sarek's names, made from this run's own reads,
//! BAMs and VCF. Gate: `scripts/qc_run_gate.sh` (rules in `docs/GATES.md`).
//!
//! ```text
//! reports/fastp/<sample>/<sample>-<lane>.fastp.{json,html,log}
//! reports/fastqc/<sample>-<lane>/<sample>-<lane>_{1,2}_fastqc/{fastqc_data.txt,summary.txt}
//! reports/markduplicates/<sample>/<sample>.md.{bam,cram}.metrics
//! reports/samtools/<sample>/<sample>.{md,recal}.{bam,cram}.stats
//! reports/mosdepth/<sample>/<sample>.{md,recal}.*
//! reports/vcftools/haplotypecaller/<sample>/<sample>.haplotypecaller.{TsTv.count,TsTv.qual,FILTER.summary}
//! reports/bcftools/haplotypecaller/<sample>/<sample>.haplotypecaller.bcftools_stats.txt
//! ```
//!
//! FastQC's reports are the two text members of its zip, in the directory FastQC itself
//! writes with `--extract`; its images and HTML page are not reproduced. `<sample>` is the
//! run's `--prefix` (sarek's samplesheet `sample`).

use std::io;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::thread::JoinHandle;
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use nomics_io::bam::{Header, RecordSet};
use nomics_io::fasta::Fasta;
use nomics_prep::report::Report;

use crate::pipeline::{Alignments, Args};

fn other(message: impl Into<String>) -> io::Error {
    io::Error::other(message.into())
}

static TEMP_SEQ: AtomicU64 = AtomicU64::new(0);

fn temp_sibling(dest: &Path) -> PathBuf {
    let seq = TEMP_SEQ.fetch_add(1, Ordering::Relaxed);
    let mut s = dest.as_os_str().to_owned();
    s.push(format!(".tmp.{}.{seq}", std::process::id()));
    PathBuf::from(s)
}

fn write_atomically(dest: &Path, data: &[u8]) -> io::Result<()> {
    let tmp = temp_sibling(dest);
    if let Err(e) = std::fs::write(&tmp, data) {
        let _ = std::fs::remove_file(&tmp);
        return Err(e);
    }
    if let Err(e) = std::fs::rename(&tmp, dest) {
        let _ = std::fs::remove_file(&tmp);
        return Err(e);
    }
    Ok(())
}

fn remove_if_exists(path: &Path) -> io::Result<()> {
    match std::fs::remove_file(path) {
        Ok(()) => Ok(()),
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(()),
        Err(e) => Err(e),
    }
}

fn align_ext(alignments: Alignments) -> &'static str {
    if alignments == Alignments::Cram {
        "cram"
    } else {
        "bam"
    }
}

fn other_align_ext(alignments: Alignments) -> &'static str {
    if alignments == Alignments::Cram {
        "bam"
    } else {
        "cram"
    }
}

/// What `--reports` cannot do yet, said before any work is done.
pub fn check(args: &Args) -> io::Result<()> {
    if !args.reports {
        return Ok(());
    }
    if args.resume_from.is_some() {
        return Err(other(
            "--reports needs a whole run: the read reports come from the FASTQ pass, which --resume-from skips",
        ));
    }
    if args.stop_after_bqsr || std::env::var("NOMICS_STOP_AFTER").is_ok_and(|s| s == "bqsr") {
        return Err(other(
            "--reports cannot be combined with NOMICS_STOP_AFTER=bqsr: stopping after BQSR skips HaplotypeCaller and would leave reports incomplete",
        ));
    }
    Ok(())
}

/// sarek's MarkDuplicates metrics path under `<outdir>/reports/`.
pub fn md_metrics_path(outdir: &Path, sample: &str, alignments: Alignments) -> PathBuf {
    outdir
        .join("reports/markduplicates")
        .join(sample)
        .join(format!("{sample}.md.{}.metrics", align_ext(alignments)))
}

/// Remove the alternate alignment format's MarkDuplicates metrics file if left
/// behind by an earlier run in the same output directory.
pub fn remove_stale_md_metrics(outdir: &Path, sample: &str, alignments: Alignments) -> io::Result<()> {
    let stale = outdir
        .join("reports/markduplicates")
        .join(sample)
        .join(format!("{sample}.md.{}.metrics", other_align_ext(alignments)));
    remove_if_exists(&stale)
}

/// Configuration for in-flight `samtools stats` and `mosdepth` reports over
/// one alignment stage (`kind`: `"md"` or `"recal"`).
#[derive(Clone)]
pub struct BamQc {
    kind: &'static str,
    cram: bool,
    stats_out: PathBuf,
    stale_stats_out: PathBuf,
    input_name: String,
    reference_name: String,
    mosdepth_prefix: PathBuf,
    mosdepth_by: String,
    no_per_base: bool,
    fast_mode: bool,
}

fn header_refs<'a>(header: &Header, fasta: &'a Fasta) -> Vec<Option<&'a [u8]>> {
    header
        .refs
        .iter()
        .map(|r| {
            fasta
                .index_of(&String::from_utf8_lossy(&r.name))
                .map(|i| fasta.contig(i))
        })
        .collect()
}

impl BamQc {
    pub fn new(args: &Args, fasta: &Path, kind: &'static str) -> io::Result<Self> {
        let sample = args.prefix.as_str();
        let reference_name = fasta
            .file_name()
            .and_then(|s| s.to_str())
            .ok_or_else(|| other("reference basename is not UTF-8"))?
            .to_owned();
        let reports = args.outdir.join("reports");
        let samtools_dir = reports.join("samtools").join(sample);
        std::fs::create_dir_all(&samtools_dir)?;
        let mosdepth_dir = reports.join("mosdepth").join(sample);
        std::fs::create_dir_all(&mosdepth_dir)?;
        // sarek: exomes `mosdepth --by <targets>` with a per-base file; genomes
        // `mosdepth -n --fast-mode --by 500`.
        let mosdepth_by = if args.wes {
            args.targets.to_string_lossy().into_owned()
        } else {
            "500".to_owned()
        };
        let cram = args.alignments == Alignments::Cram;
        let ext = align_ext(args.alignments);
        let other_ext = other_align_ext(args.alignments);
        let input_name = format!("{sample}.{kind}.{ext}");
        Ok(Self {
            kind,
            cram,
            stats_out: samtools_dir.join(format!("{input_name}.stats")),
            stale_stats_out: samtools_dir.join(format!("{sample}.{kind}.{other_ext}.stats")),
            input_name,
            reference_name,
            mosdepth_prefix: mosdepth_dir.join(format!("{sample}.{kind}")),
            mosdepth_by,
            no_per_base: !args.wes,
            fast_mode: !args.wes,
        })
    }

    pub fn kind(&self) -> &'static str {
        self.kind
    }

    fn ext(&self) -> &'static str {
        if self.cram { "cram" } else { "bam" }
    }

    pub fn run_samtools_on_set(&self, set: &RecordSet, fasta: Option<&Fasta>) -> io::Result<()> {
        timed(&format!("samtools stats, {}.{}", self.kind, self.ext()), || {
            let mut stats = nomics_qc::samtools_stats::Stats::new();
            if self.cram {
                let fasta = fasta.ok_or_else(|| {
                    other("CRAM samtools stats requires the reference FASTA")
                })?;
                let refs = header_refs(&set.header, fasta);
                for i in 0..set.len() {
                    stats.add_raw_bam_as_cram(set.record(i), &refs)?;
                }
            } else {
                for i in 0..set.len() {
                    stats.add_raw_bam(set.record(i))?;
                }
            }
            let text = stats.render(&self.input_name, &self.reference_name)?;
            write_atomically(&self.stats_out, text.as_bytes())?;
            remove_if_exists(&self.stale_stats_out)
        })
    }

    pub fn run_mosdepth_on_set(&self, set: &RecordSet) -> io::Result<()> {
        timed(&format!("mosdepth, {}.{}", self.kind, self.ext()), || {
            let mut acc = nomics_qc::mosdepth::Mosdepth::new(
                &set.header,
                &self.mosdepth_prefix,
                &self.mosdepth_by,
                self.no_per_base,
                self.fast_mode,
            )?;
            for i in 0..set.len() {
                acc.add_raw_bam(set.record(i))?;
            }
            acc.finish()
        })
    }

    pub fn run_samtools_from_reader(
        &self,
        reader: &mut impl io::Read,
        fasta: Option<&Fasta>,
    ) -> io::Result<()> {
        timed(&format!("samtools stats, {}.{}", self.kind, self.ext()), || {
            let header = nomics_io::bam::Header::read(reader)?;
            let mut stats = nomics_qc::samtools_stats::Stats::new();
            let mut raw = Vec::new();
            if self.cram {
                let fasta = fasta.ok_or_else(|| {
                    other("CRAM samtools stats requires the reference FASTA")
                })?;
                let refs = header_refs(&header, fasta);
                while nomics_io::bam::read_raw_record(reader, &mut raw)? {
                    stats.add_raw_bam_as_cram(&raw, &refs)?;
                }
            } else {
                while nomics_io::bam::read_raw_record(reader, &mut raw)? {
                    stats.add_raw_bam(&raw)?;
                }
            }
            let text = stats.render(&self.input_name, &self.reference_name)?;
            write_atomically(&self.stats_out, text.as_bytes())?;
            remove_if_exists(&self.stale_stats_out)
        })
    }

    pub fn run_mosdepth_from_reader(&self, reader: &mut impl io::Read) -> io::Result<()> {
        timed(&format!("mosdepth, {}.{}", self.kind, self.ext()), || {
            let header = nomics_io::bam::Header::read(reader)?;
            let mut acc = nomics_qc::mosdepth::Mosdepth::new(
                &header,
                &self.mosdepth_prefix,
                &self.mosdepth_by,
                self.no_per_base,
                self.fast_mode,
            )?;
            let mut raw = Vec::new();
            while nomics_io::bam::read_raw_record(reader, &mut raw)? {
                acc.add_raw_bam(&raw)?;
            }
            acc.finish()
        })
    }
}

/// The command line fastp records in its reports, as sarek's FASTP task runs it on a lane
/// staged as `<sample>-<lane>_R{1,2}.fastq.gz` (trailing space included). The thread count
/// is sarek's, whatever this run uses: fastp's insert-size sample depends on it.
pub fn fastp_command(p: &str, fastp_threads: usize) -> String {
    format!(
        "fastp --in1 {p}_R1.fastq.gz --in2 {p}_R2.fastq.gz --out1 {p}_R1.fastp.fastq.gz --out2 {p}_R2.fastp.fastq.gz \
         --json {p}.fastp.json --html {p}.fastp.html --thread {fastp_threads} --detect_adapter_for_pe \
         --disable_adapter_trimming --split_by_lines 200000000 --length_required 15 "
    )
}

/// One lane's fastp reports: the statistics are collected by prep's own pass.
pub struct Fastp {
    report: Option<Report>,
    started: u64,
}

fn epoch_seconds() -> u64 {
    SystemTime::now().duration_since(UNIX_EPOCH).unwrap_or_default().as_secs()
}

impl Fastp {
    pub fn start(wanted: bool) -> io::Result<Fastp> {
        Ok(Fastp {
            report: if wanted { Some(Report::new()?) } else { None },
            started: epoch_seconds(),
        })
    }

    pub fn report(&mut self) -> Option<&mut Report> {
        self.report.as_mut()
    }

    /// Write `<p>.fastp.{json,html,log}` under `reports/fastp/<sample>/`.
    pub fn write(
        &self,
        outdir: &Path,
        sample: &str,
        p: &str,
        stats: &nomics_prep::Stats,
        fastp_threads: usize,
    ) -> io::Result<()> {
        let Some(report) = &self.report else { return Ok(()) };
        let dir = outdir.join("reports/fastp").join(sample);
        std::fs::create_dir_all(&dir)?;
        let command = fastp_command(p, fastp_threads);
        // fastp prints the report names as given on its command line: relative.
        let (json, html) = (format!("{p}.fastp.json"), format!("{p}.fastp.html"));
        std::fs::write(dir.join(&json), report.json(stats, &command))?;
        let now = nomics_prep::report::timestamp_now();
        std::fs::write(dir.join(&html), report.html(stats, &command, &now, &now))?;
        let seconds = epoch_seconds().saturating_sub(self.started);
        std::fs::write(
            dir.join(format!("{p}.fastp.log")),
            report.log(stats, &command, &json, &html, seconds),
        )
    }
}

/// FastQC running beside the pipeline, one thread per FASTQ.
pub struct Pending {
    fastqc: Vec<JoinHandle<io::Result<()>>>,
    started: Instant,
}

/// Start FastQC on every lane's two FASTQs. sarek stages them as `<sample>-<lane>_{1,2}.gz`,
/// the name FastQC prints in both files.
pub fn start_fastqc<'a>(outdir: &Path, lanes: impl Iterator<Item = (&'a str, &'a Path, &'a Path)>) -> Pending {
    let mut fastqc = Vec::new();
    for (p, fastq1, fastq2) in lanes {
        for (mate, fastq) in [(1, fastq1), (2, fastq2)] {
            let dir = outdir.join("reports/fastqc").join(p).join(format!("{p}_{mate}_fastqc"));
            let (fastq, name) = (fastq.to_owned(), format!("{p}_{mate}.gz"));
            fastqc.push(std::thread::spawn(move || {
                std::fs::create_dir_all(&dir)?;
                nomics_qc::fastqc::fastqc(&fastq, &dir, Some(&name))
            }));
        }
    }
    Pending { fastqc, started: Instant::now() }
}

fn timed(what: &str, run: impl FnOnce() -> io::Result<()>) -> io::Result<()> {
    let started = Instant::now();
    run().map_err(|e| other(format!("reports: {what}: {e}")))?;
    eprintln!("reports: {what} in {:.1}s", started.elapsed().as_secs_f64());
    Ok(())
}

/// Finish the reports after HaplotypeCaller: publish MarkDuplicates' metrics
/// (when written at `<outdir>/<sample>.md.metrics`), compute VCF statistics,
/// and join FastQC's threads. `samtools stats` and `mosdepth` already ran
/// in-flight during MarkDuplicates and BQSR/HaplotypeCaller.
/// `vcf` is the HaplotypeCaller VCF, or `None` when sarek would publish no VCF reports.
pub fn finish(pending: Pending, args: &Args, vcf: Option<&Path>) -> io::Result<()> {
    let (outdir, sample) = (&args.outdir, args.prefix.as_str());
    let reports = outdir.join("reports");
    let emit_diagnostics = args.alignments != Alignments::None || args.write_intermediates;
    // MarkDuplicates' metrics: in diagnostic/BAM/CRAM modes it was written to
    // `<outdir>/<sample>.md.metrics`, so publish a copy under sarek's reports/
    // path; in fused VCF-only mode MarkDuplicates wrote directly there.
    if emit_diagnostics {
        let dest = md_metrics_path(outdir, sample, args.alignments);
        if let Some(parent) = dest.parent() {
            std::fs::create_dir_all(parent)?;
        }
        let tmp = temp_sibling(&dest);
        if let Err(e) = std::fs::copy(outdir.join(format!("{sample}.md.metrics")), &tmp) {
            let _ = std::fs::remove_file(&tmp);
            return Err(e);
        }
        if let Err(e) = std::fs::rename(&tmp, &dest) {
            let _ = std::fs::remove_file(&tmp);
            return Err(e);
        }
    }
    remove_stale_md_metrics(outdir, sample, args.alignments)?;

    if let Some(vcf) = vcf {
        timed("vcftools and bcftools statistics", || {
            let vt = reports.join("vcftools/haplotypecaller").join(sample);
            let bt = reports.join("bcftools/haplotypecaller").join(sample);
            std::fs::create_dir_all(&bt)?;
            let arch = args.reference_arch.unwrap_or_else(nomics_qc::ReferenceArch::host);
            nomics_qc::vcf_stats(vcf, &vt, None, arch)?;
            // One directory per tool in sarek's tree.
            let name = format!("{sample}.haplotypecaller.bcftools_stats.txt");
            std::fs::rename(vt.join(&name), bt.join(&name))
        })?;
    }

    for handle in pending.fastqc {
        handle
            .join()
            .map_err(|_| other("a FastQC thread panicked"))?
            .map_err(|e| other(format!("reports: FastQC: {e}")))?;
    }
    eprintln!(
        "reports: FastQC finished within {:.1}s of the run's start (it runs beside the pipeline)",
        pending.started.elapsed().as_secs_f64()
    );
    Ok(())
}
