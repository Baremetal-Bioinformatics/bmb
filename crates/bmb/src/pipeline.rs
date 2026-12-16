use std::fs::File;
use std::io::{self, BufRead, BufReader, Cursor, Seek, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::mpsc::{Receiver, Sender, SyncSender};
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

use bmb_align::index::Index;
use bmb_align::follow::FollowReader;
use bmb_align::mem::{align_chunks_bam, align_chunks_bam_files_following, align_stream};
use bmb_align::samsort::{header, sort_sam};
use bmb_hc::caller::{CallTiming, Context, header_meta};
use bmb_hc::dbsnp::Dbsnp;
use bmb_hc::reads::{GroupCollector, Intervals, read_stream_cancellable};
use bmb_hc::vcf::{Header, encode, write_records, write_vcf_gz};
use bmb_io::bam::RecordSet;
use bmb_io::bgzf::ParallelBgzfWriter;
use bmb_io::fasta::Fasta;

/// fastp `--thread 12`: one chunk per worker.
const PREP_CHUNKS: usize = 12;
/// Gzipped FASTQ bytes above which prep spills its chunks to disk (the
/// in-memory chunk text is ~5x the gzipped size).
const SPILL_PREP_ABOVE: u64 = 16 << 30;

/// Published alignment output mode for `bmb run`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
pub enum Alignments {
    /// Default: VCF/GVCF only. Skips writing `md` and `recal` BAM/CRAM files
    /// and fuses `ApplyBQSR` on the fly into HaplotypeCaller's read stream.
    None,
    /// Publish `<prefix>.md.bam` and `<prefix>.recal.bam` in germline mode;
    /// in `--samplesheet` pair mode, publishes `<prefix>.recal.bam` only
    /// (skipping `md.bam` unless `--write-intermediates` is set).
    Bam,
    /// Publish sarek-layout `<prefix>.md.cram` and `<prefix>.recal.cram` (+ `.crai`).
    Cram,
}

#[derive(Clone)]
pub struct Args {
    pub bwa_mismatch_penalty: bmb_align::options::Options,
    /// Internal pair-mode boundary; single-sample runs always set false.
    pub stop_after_bqsr: bool,
    /// One FASTQ pair per lane, in samplesheet order.
    pub fastq1: Vec<PathBuf>,
    pub fastq2: Vec<PathBuf>,
    /// The samplesheet's lane names (default `L1`, `L2`, ...).
    pub lanes: Vec<String>,
    /// An iGenomes `GATK.GRCh38` directory, or a FASTA file (see
    /// [`reference_paths`]).
    pub reference: PathBuf,
    /// BWA index prefix or FASTA path to infer it from (`--bwa-index`);
    /// default: from the reference layout.
    pub bwa_index: Option<PathBuf>,
    pub targets: PathBuf,
    pub outdir: PathBuf,
    pub dbsnp: Option<PathBuf>,
    pub known_sites: Vec<PathBuf>,
    pub known_sites_cache: Option<PathBuf>,
    pub dense_sa_cache: PathBuf,
    pub dense_sa_interval: u64,
    /// The reference run's gather/merge orders (see `scatter::orders`).
    pub scatter_order: Option<PathBuf>,
    /// The read group's `DS:` (sarek writes the FASTA path as passed to it,
    /// so a reference run elsewhere has another path); default: our FASTA.
    pub read_group_ds: Option<String>,
    pub sample: String,
    pub prefix: String,
    pub threads: usize,
    pub write_intermediates: bool,
    pub spill_prep: bool,
    /// Publish the per-chunk sorted BAMs in `<outdir>/mapped` (sarek
    /// `--save_mapped`). Off, whole genomes keep markdup's chunk spill in
    /// the light format (`bmb_io::spill`) and delete it once markdup has
    /// read it, and in-memory runs write no chunk files at all.
    pub save_mapped: bool,
    /// Published alignment output mode (`None`: fused VCF-only hot path;
    /// `Bam`: `md.bam` + `recal.bam` in germline mode, or `recal.bam` only in
    /// pair mode unless `--write-intermediates` or `--keep-bams` is set;
    /// `Cram`: sarek-layout `md.cram` + `recal.cram`).
    pub alignments: Alignments,
    /// With `alignments == Alignments::Cram` (or `None`) on whole genomes:
    /// stream `md.bam` (and `recal.bam` for CRAM) instead of internal `.nspill`
    /// files and keep them for `--resume-from`.
    pub keep_bams: bool,
    pub emit_gvcf: bool,
    /// Write sarek's default QC reports under `<outdir>/reports` ([`crate::reports`]).
    pub reports: bool,
    /// sarek `--wes`: the form of mosdepth's reports.
    pub wes: bool,
    /// The architecture sarek's vcftools ran on, for its reports (`None`: this host).
    pub reference_arch: Option<bmb_qc::ReferenceArch>,
    /// Restart an earlier run in `outdir` at this stage, from its own outputs
    /// (mapped chunk BAMs, md.bam or recal.bam, or their spill files: see
    /// [`find_stream`]), streaming as in whole-genome
    /// mode; for iterating on later stages at whole-genome scale.
    pub resume_from: Option<Resume>,
}

/// Where `--resume-from` restarts a run.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, clap::ValueEnum)]
pub enum Resume {
    /// Re-align chunks of the earlier run's fastp output (`<outdir>/prep`)
    /// into `<outdir>/mapped`, then stop: `BMB_ALIGN_CHUNKS` (comma
    /// list, 1-based) selects chunks, default all. Aligning all of them
    /// writes the chunk BAM manifest that `Markdup` needs.
    Align,
    /// From the chunk BAMs (or spill files) in `<outdir>/mapped`, taken
    /// only as the whole set their manifest describes, in its order.
    Markdup,
    Bqsr,
    Hc,
}

use crate::run_summary::{Device, Run, Stage, Stages, pipeline_command_line, readable_file};

enum MarkdupInput {
    /// md.bam already on disk (resuming at BQSR or later).
    Done,
    /// Whole genomes: the chunk BAMs on disk, in chunk order.
    Files(Vec<PathBuf>),
    Raw(Vec<RecordSet>),
    Prepared(
        bmb_markdup::OverlapPlan,
        Vec<bmb_markdup::PreparedSet>,
    ),
}

fn other(message: impl Into<String>) -> io::Error {
    io::Error::other(message.into())
}

/// Check one run identity value (`--sample`, `--prefix`, `--lane`) before it
/// names a file or goes into a SAM header: non-empty; only ASCII letters,
/// digits, `_`, `-`, `.` and `+`; not starting with `-` (read as an option)
/// or `.` (hidden, `.`/`..`). That rules out path separators, whitespace
/// (a tab splits the `@RG` line), control and non-ASCII characters.
pub fn check_identifier(flag: &str, value: &str) -> io::Result<()> {
    let problem = if value.is_empty() {
        Some("is empty")
    } else if value.starts_with('-') || value.starts_with('.') {
        Some("starts with '-' or '.'")
    } else if !value
        .bytes()
        .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-' | b'.' | b'+'))
    {
        Some("may only hold ASCII letters, digits, '_', '-', '.' and '+'")
    } else {
        None
    };
    match problem {
        Some(why) => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{flag} {value:?} {why}"),
        )),
        None => Ok(()),
    }
}

/// The run identity (sample, prefix, lane names), checked before anything
/// is written.
fn check_identity(args: &Args) -> io::Result<()> {
    check_identifier("--sample", &args.sample)?;
    check_identifier("--prefix", &args.prefix)?;
    lane_names(args).map(drop)
}

fn join<T>(handle: JoinHandle<io::Result<T>>, what: &str) -> io::Result<T> {
    handle
        .join()
        .map_err(|_| other(format!("{what} thread panicked")))?
}

fn join_scoped<T>(
    handle: std::thread::ScopedJoinHandle<'_, io::Result<T>>,
    what: &str,
) -> io::Result<T> {
    handle
        .join()
        .map_err(|_| other(format!("{what} thread panicked")))?
}

/// Whether `--reference` names a FASTA file (flat layout) rather than an
/// iGenomes `GATK.GRCh38` directory.
pub(crate) fn flat_reference(args: &Args) -> bool {
    args.reference.is_file()
}

/// The FASTA, BWA index hint, dbSNP and BQSR known sites. In the iGenomes
/// layout these come from fixed paths under `--reference`; with a flat FASTA
/// file the BWA index defaults to `<fasta>.64.*` then `<fasta>.*`
/// ([`Index::paths`]), and dbSNP and the known sites must be given
/// ([`check_reference_layout`]). `--bwa-index` overrides the index in both.
pub(crate) fn reference_paths(args: &Args) -> (PathBuf, PathBuf, PathBuf, Vec<PathBuf>) {
    let (fasta, bwa) = if flat_reference(args) {
        (args.reference.clone(), args.reference.clone())
    } else {
        (
            args.reference
                .join("Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta"),
            args.reference
                .join("Sequence/BWAIndex/Homo_sapiens_assembly38.fasta.64"),
        )
    };
    let bwa = args.bwa_index.clone().unwrap_or(bwa);
    let bundle = args.reference.join("Annotation/GATKBundle");
    let dbsnp = args
        .dbsnp
        .clone()
        .unwrap_or_else(|| bundle.join("dbsnp_146.hg38.vcf.gz"));
    let known_sites = if args.known_sites.is_empty() {
        vec![
            dbsnp.clone(),
            bundle.join("beta/Homo_sapiens_assembly38.known_indels.vcf.gz"),
            bundle.join("Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"),
        ]
    } else {
        args.known_sites.clone()
    };
    (fasta, bwa, dbsnp, known_sites)
}

/// A flat FASTA has no bundle to default dbSNP and the known sites from, so
/// both must be explicit; its sequence dictionary (`<stem>.dict`, as GATK
/// looks it up) must exist alongside it.
pub(crate) fn check_reference_layout(args: &Args) -> io::Result<()> {
    if !flat_reference(args) {
        return Ok(());
    }
    let mut missing = Vec::new();
    if args.dbsnp.is_none() {
        missing.push("--dbsnp");
    }
    if args.known_sites.is_empty() {
        missing.push("--known-sites");
    }
    if !missing.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "--reference {} is a FASTA file: give {} (there is no iGenomes bundle to default to)",
                args.reference.display(),
                missing.join(" and ")
            ),
        ));
    }
    Ok(())
}

/// A chunk's FASTQ text shared by the aligner and the intermediate writer;
/// it is freed when the last holder drops it.
#[derive(Clone)]
struct SharedText(std::sync::Arc<Vec<u8>>);

impl AsRef<[u8]> for SharedText {
    fn as_ref(&self) -> &[u8] {
        &self.0
    }
}

fn align_all<R: BufRead + Send>(
    idx: &Index,
    streams: Vec<(R, R)>,
    rg_ids: &[Vec<u8>],
    headers: &[bmb_io::bam::Header],
    threads: usize,
    gpu: bool,
    mut completed: impl FnMut(usize, RecordSet) -> io::Result<()> + Send,
) -> io::Result<()> {
    if std::env::var_os("BMB_SAM_TEXT").is_some() {
        for (chunk, (mut r1, mut r2)) in streams.into_iter().enumerate() {
            let mut sam = Vec::new();
            let (pairs, _) = align_stream(
                idx,
                &rg_ids[chunk],
                &mut r1,
                &mut r2,
                threads,
                gpu,
                &mut sam,
            )?;
            let set = sort_sam(headers[chunk].clone(), &sam, threads)?;
            eprintln!(
                "align chunk {:04}: {pairs} pairs, {} records",
                chunk + 1,
                set.len()
            );
            completed(chunk, set)?;
        }
        return Ok(());
    }
    align_chunks_bam(
        idx,
        rg_ids,
        streams,
        headers.to_vec(),
        threads,
        gpu,
        |chunk, pairs, set| {
            eprintln!(
                "align chunk {:04}: {pairs} pairs, {} records",
                chunk + 1,
                set.len()
            );
            completed(chunk, set)
        },
    )?;
    Ok(())
}

/// [`align_all`] for whole genomes: the sorter writes each chunk's mapped BAM
/// itself (`output(chunk)`: its path and BGZF threads) without ever holding
/// the sorted chunk in memory, then `written(chunk, records)` runs. The files
/// are byte-identical to `RecordSet::write` of [`align_all`]'s sets.
#[allow(clippy::too_many_arguments)]
fn align_all_files<R: BufRead + Send>(
    idx: &Index,
    streams: Vec<(R, R)>,
    rg_ids: &[Vec<u8>],
    headers: &[bmb_io::bam::Header],
    threads: usize,
    gpu: bool,
    follow_chunks: usize,
    output: impl Fn(usize) -> (PathBuf, usize) + Send + Sync,
    mut written: impl FnMut(usize, usize) -> io::Result<()> + Send,
) -> io::Result<()> {
    if std::env::var_os("BMB_SAM_TEXT").is_some() {
        return align_all(idx, streams, rg_ids, headers, threads, gpu, |chunk, set| {
            let (path, n) = output(chunk);
            set.write(&path, n)?;
            written(chunk, set.len())
        });
    }
    align_chunks_bam_files_following(
        idx,
        rg_ids,
        streams,
        headers.to_vec(),
        threads,
        gpu,
        &output,
        |chunk, pairs, records| {
            eprintln!("align chunk {:04}: {pairs} pairs, {records} records", chunk + 1);
            written(chunk, records)
        },
        follow_chunks,
    )?;
    Ok(())
}

/// HaplotypeCaller once per interval group, each run with fresh state (its
/// own `java.util.Random`), then MergeVcfs. Groups are contiguous runs of the
/// BED in order, so concatenating their records keeps coordinate order.
/// HaplotypeCaller's input: the recalibrated set in memory, a recalibrated
/// BAM/spill file streamed from disk, or a live [`BamStream`] (such as
/// on-the-fly `ApplyBQSR` feeding HaplotypeCaller directly).
enum HcInput<'a> {
    Set(&'a RecordSet),
    File(&'a Path),
    Stream {
        stream: bmb_io::bamstream::BamStream,
        /// Drain remaining records after the last interval group so a live
        /// stream observer (in-flight `--reports` QC) receives EOF.
        drain_to_eof: bool,
    },
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum CallOutput {
    Vcf,
    Gvcf,
    JointGvcf,
}

/// Call one explicitly supplied interval group, or a list of scatter groups.
pub fn haplotypecaller(
    input: &Path,
    groups: &[PathBuf],
    reference: &Path,
    dbsnp: &Path,
    output: &Path,
    threads: usize,
    emit_gvcf: bool,
) -> io::Result<()> {
    call_variants(
        HcInput::File(input),
        groups,
        reference,
        dbsnp,
        output,
        threads,
        if emit_gvcf { CallOutput::Gvcf } else { CallOutput::Vcf },
    )
    .map(drop)
}

/// Whether a single-group HaplotypeCaller run reads its BAM one contig at a
/// time. `BMB_HC_PER_CONTIG=1` forces it on and `=0` off. Otherwise it is
/// on for hosts with at most 32 GiB of memory, where holding the whole group
/// can exhaust RAM (an HG002 exome peaks at 20.4 GB whole, 7.3 GB per contig).
fn hc_per_contig() -> bool {
    match std::env::var("BMB_HC_PER_CONTIG").as_deref() {
        Ok("1") => true,
        Ok("0") => false,
        _ => bmb_mem::physical_memory_bytes().is_some_and(|b| b <= 32 << 30),
    }
}

/// Spool only compressed bytes. On Unix an unlinked open file is removed
/// even on interruption. Opening the requested output after a successful call
/// also preserves existing symlink, permission and pipe semantics.
fn gvcf_spool() -> io::Result<File> {
    use std::sync::atomic::{AtomicU64, Ordering};
    static NEXT: AtomicU64 = AtomicU64::new(0);
    loop {
        let serial = NEXT.fetch_add(1, Ordering::Relaxed);
        let name = format!(".bmb-hc-{}-{serial}.tmp", std::process::id());
        let path = std::env::temp_dir().join(name);
        match File::options().read(true).write(true).create_new(true).open(&path) {
            Ok(file) => {
                std::fs::remove_file(path)?;
                return Ok(file);
            }
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e),
        }
    }
}

fn call_variants(
    input: HcInput,
    groups: &[PathBuf],
    fasta_path: &Path,
    dbsnp_path: &Path,
    output: &Path,
    threads: usize,
    mode: CallOutput,
) -> io::Result<Option<String>> {
    use std::sync::atomic::AtomicBool;

    let never_cancelled = AtomicBool::new(false);
    let group_threads =
        crate::hc_groups::positive_env_usize("BMB_HC_GROUP_THREADS").unwrap_or(threads);
    let measure = std::env::var_os("BMB_TIMING").is_some();
    let monitor = measure.then(crate::hc_groups::Monitor::start);
    let progress = monitor.as_ref().map(|monitor| monitor.progress.clone());
    let emit_gvcf = mode != CallOutput::Vcf;
    let source = match input {
        HcInput::File(path) => HcInput::Stream {
            stream: bmb_io::bamstream::BamStream::open(path, 1 << 14, 4, 8)?,
            drain_to_eof: false,
        },
        other => other,
    };
    let bam_header = match &source {
        HcInput::Set(bam) => bam.header.clone(),
        HcInput::Stream { stream, .. } => stream.header.clone(),
        HcInput::File(_) => unreachable!(),
    };
    let contigs: Vec<(Vec<u8>, i64)> = bam_header
        .refs
        .iter()
        .map(|r| (r.name.clone(), r.len as i64))
        .collect();
    let lens: Vec<i64> = contigs.iter().map(|c| c.1).collect();
    let names: Vec<String> = contigs
        .iter()
        .map(|c| String::from_utf8_lossy(&c.0).into_owned())
        .collect();
    let sample = String::from_utf8_lossy(&bam_header.text)
        .lines()
        .find(|line| line.starts_with("@RG"))
        .and_then(|line| line.split('\t').find_map(|field| field.strip_prefix("SM:")))
        .ok_or_else(|| other("recalibrated BAM header has no @RG SM"))?
        .to_owned();
    let fasta = Fasta::load(fasta_path, threads)?;
    for (i, name) in names.iter().enumerate() {
        let Some(entry) = fasta.index.get(i).filter(|entry| &entry.name == name) else {
            return Err(other("FASTA and BAM contig order differ"));
        };
        if entry.len != lens[i] as u64 {
            return Err(other(format!(
                "FASTA and BAM contig lengths differ for {name} ({} and {})",
                entry.len, lens[i],
            )));
        }
    }
    let dbsnp = Dbsnp::open(dbsnp_path)?;
    let group_intervals = groups
        .iter()
        .map(|group| Intervals::from_bed(group, &contigs))
        .collect::<io::Result<Vec<_>>>()?;
    let mut records = Vec::new();
    let run = if emit_gvcf {
        bmb_hc::caller::run_gvcf_cancellable
    } else {
        bmb_hc::caller::run_cancellable
    };
    let header_meta = if emit_gvcf {
        bmb_hc::gvcf::header_meta
    } else {
        header_meta
    };
    let vcf_header = Header {
        meta: header_meta(
            r#"GATKCommandLine=<ID=HaplotypeCaller,CommandLine="bmb hc",Version="4.6.2.0",Date="">"#,
        ),
        contigs: names
            .iter()
            .cloned()
            .zip(lens.iter().map(|&len| len as u64))
            .collect(),
        sample,
    };
    let call_intervals = move |bam: &RecordSet,
                               intervals: &Intervals,
                               unpadded: &[Vec<_>],
                               rng: &mut bmb_hc::jrandom::JavaRandom,
                               cancelled: &AtomicBool| {
        let reference = |contig: usize, pos: i64| {
            let base = fasta.contig(contig)[(pos - 1) as usize].to_ascii_uppercase();
            if matches!(base, b'A' | b'C' | b'G' | b'T') {
                base
            } else {
                b'N'
            }
        };
        let contig_bases = |contig: usize| fasta.contig(contig);
        let ctx = Context {
            contig_names: names.clone(),
            contig_lens: lens.clone(),
            reference: &contig_bases,
            dbsnp: Some(&dbsnp),
            dont_use_soft_clipped_bases: false,
            stand_call_conf: bmb_hc::caller::DEFAULT_CALLING_CONFIDENCE,
            disable_gpu: false,
        };
        let stream = read_stream_cancellable(bam, intervals, &lens, cancelled)?;
        run(
            &ctx,
            bam,
            &stream,
            unpadded,
            &reference,
            group_threads,
            rng,
            cancelled,
        )
    };
    let group_count = groups.len();
    let report_group = move |group: &Path,
                        regions: usize,
                        records: usize,
                        timing: bmb_hc::caller::Timing| {
        if group_count == 1 {
            for (name, elapsed) in [
                "finalize",
                "assemble",
                "trim",
                "likelihoods",
                "realign",
                "call",
                "annotate",
                "refconf",
            ]
            .iter()
            .zip(timing)
            {
                eprintln!(
                    "  {name:<12} {:8.1}s (summed over threads)",
                    elapsed.as_secs_f64()
                );
            }
        }
        eprintln!(
            "haplotypecaller {}: {} regions, {} records",
            group.file_name().unwrap_or_default().to_string_lossy(),
            regions,
            records
        );
    };
    match source {
        HcInput::Stream {
            stream,
            drain_to_eof,
        } if groups.len() == 1 && hc_per_contig() => {
            // A BED can cover the entire exome in one HC invocation. Consume
            // its BAM one contig at a time, preserving the invocation's RNG.
            // Output is byte-identical to the whole-group path (tier1 VCF and
            // gVCF on the Spark and the M4 Pro); only peak memory differs.
            let mut streamed = if mode == CallOutput::Gvcf {
                let mut writer = ParallelBgzfWriter::new(io::BufWriter::new(gvcf_spool()?), 8);
                writer.write_all(vcf_header.text().as_bytes())?;
                Some(writer)
            } else {
                None
            };
            let measured = progress.as_ref().map(|p| p.group(0));
            let mut count = 0;
            let mut collected = Duration::ZERO;
            let mut diagnostics = CallTiming::default();
            let mut encode_time = Duration::ZERO;
            let intervals = &group_intervals[0];
            let mut collector = GroupCollector::new(stream, &group_intervals);
            let mut rng = bmb_hc::jrandom::JavaRandom::gatk();
            let mut unpadded = vec![Vec::new(); contigs.len()];
            let mut timing = bmb_hc::caller::Timing::default();
            let mut regions = 0;
            for (c, targets) in intervals.unpadded.iter().enumerate() {
                if targets.is_empty() {
                    continue;
                }
                let started = measure.then(Instant::now);
                let bam = collector.take_contig(c)?;
                if let Some(t) = started {
                    collected += t.elapsed();
                }
                unpadded[c].clone_from(targets);
                let (traversal, called, elapsed, contig_timing) =
                    call_intervals(&bam, intervals, &unpadded, &mut rng, &never_cancelled)?;
                diagnostics.traversal += contig_timing.traversal;
                diagnostics.precompute += contig_timing.precompute;
                diagnostics.drain += contig_timing.drain;
                diagnostics.finisher_busy += contig_timing.finisher_busy;
                regions += traversal.regions.len();
                for (total, t) in timing.iter_mut().zip(elapsed) {
                    *total += t;
                }
                count += called.len();
                if let Some(writer) = &mut streamed {
                    let t = Instant::now();
                    write_records(writer, &vcf_header, &called)?;
                    encode_time += t.elapsed();
                } else {
                    records.extend(called);
                }
                unpadded[c].clear();
            }
            if drain_to_eof {
                collector.drain_cancellable(&never_cancelled)?;
            }
            if let Some(measured) = measured {
                measured.report(collected, &diagnostics, regions);
            }
            report_group(&groups[0], regions, count, timing);
            if let Some(writer) = streamed {
                let t = Instant::now();
                let mut file = writer.finish()?.into_inner().map_err(|e| e.into_error())?;
                file.rewind()?;
                io::copy(&mut file, &mut File::create(output)?)?;
                if std::env::var_os("BMB_TIMING").is_some() {
                    eprintln!("gvcf output: encode and enqueue {:.3}s, BGZF drain and publish {:.3}s",
                              encode_time.as_secs_f64(), t.elapsed().as_secs_f64());
                }
                return Ok(None);
            }
        }
        input => {
            let intervals = &group_intervals;
            let call_group =
                move |g: usize, bam: &RecordSet, collected: Duration, cancelled: &AtomicBool| {
                    let measured = progress.as_ref().map(|p| p.group(g));
                    let intervals = &intervals[g];
                    let (traversal, called, timing, diagnostics) = call_intervals(
                        bam,
                        intervals,
                        &intervals.unpadded,
                        &mut bmb_hc::jrandom::JavaRandom::gatk(),
                        cancelled,
                    )?;
                    let regions = traversal.regions.len();
                    if let Some(measured) = measured {
                        measured.report(collected, &diagnostics, regions);
                    }
                    report_group(&groups[g], regions, called.len(), timing);
                    Ok(called)
                };
            match input {
                HcInput::Set(bam) => {
                    for g in 0..group_count {
                        records.extend(call_group(g, bam, Duration::ZERO, &never_cancelled)?);
                    }
                }
                HcInput::Stream {
                    stream,
                    drain_to_eof,
                } => {
                    let collector = GroupCollector::new(stream, intervals);
                    crate::hc_groups::call_file_groups_with_tail(
                        group_count,
                        crate::hc_groups::depth()?,
                        measure,
                        &mut records,
                        collector,
                        |collector, g, cancelled| collector.take_cancellable(g, cancelled),
                        move |collector, cancelled| {
                            if drain_to_eof {
                                collector.drain_cancellable(cancelled)?;
                            }
                            Ok(())
                        },
                        move |g, bam, collected, cancelled| {
                            call_group(g, &bam, collected, cancelled)
                        },
                    )?;
                }
                HcInput::File(_) => unreachable!("file input opened above"),
            }
        }
    }
    let writer = std::io::BufWriter::new(File::create(output)?);
    if mode != CallOutput::JointGvcf {
        return write_vcf_gz(writer, &vcf_header, &records, 8)?
            .flush()
            .map(|()| None);
    }
    // The gVCF text is kept for joint genotyping. BGZF blocks have a fixed
    // payload, so writing it in one piece gives the same bytes.
    let mut text = vcf_header.text().into_bytes();
    for r in &records {
        encode(r, &vcf_header.contigs, &mut text);
    }
    drop(records);
    let mut w = ParallelBgzfWriter::new(writer, 8);
    w.write_all(&text)?;
    w.finish()?.flush()?;
    String::from_utf8(text)
        .map(Some)
        .map_err(|_| other("gVCF text is not UTF-8"))
}

/// Where sarek 3.10.0 publishes `<prefix>.<kind>.cram` (`kind` md or
/// recal): `preprocessing/markduplicates/<id>/` and
/// `preprocessing/recalibrated/<id>/` (conf/modules/markduplicates.config,
/// recalibrate.config), with the `.crai` beside it.
pub fn sarek_cram_path(outdir: &Path, prefix: &str, kind: &str) -> PathBuf {
    let dir = if kind == "md" {
        "markduplicates"
    } else {
        "recalibrated"
    };
    outdir
        .join("preprocessing")
        .join(dir)
        .join(prefix)
        .join(format!("{prefix}.{kind}.cram"))
}

/// Where [`write_sarek_cram`]'s records go: straight into the CRAM, or for a
/// multi-group recal.cram with RG:Z/PG:Z renamed as sarek's CRAM-mode merge
/// names them ([`bmb_bqsr::CramMerge`]).
struct CramFeed<'a, 's> {
    sink: &'a mut bmb_io::cram::RecordSink<'s>,
    merge: Option<&'a bmb_bqsr::CramMerge>,
    buf: Vec<u8>,
}

impl CramFeed<'_, '_> {
    /// Add one raw BAM record (without its `block_size`).
    fn push(&mut self, raw: &[u8]) -> io::Result<()> {
        match self.merge {
            None => self.sink.push(raw),
            Some(m) => {
                self.buf.clear();
                m.translate(raw, &mut self.buf);
                self.sink.push(&self.buf[4..])
            }
        }
    }
}

/// Write records as the CRAM sarek publishes for `kind` (md or recal), plus
/// its `.crai`. `feed` pushes the records in order. `source`: the
/// generation of the stream the records come from ([`StreamId`]; `-` for
/// records in memory), recorded in the completion marker. `groups`: the
/// interval groups ApplyBQSR ran over; for recal with more than one, the
/// records (and `header`) are BQSR's BAM-mode merge, and the CRAM is
/// written as sarek's CRAM-mode `samtools merge` of the groups' CRAMs
/// would be: its ID suffixes (`CramMerge`), and PG:Z after the other tags.
#[allow(clippy::too_many_arguments)]
fn write_sarek_cram(
    header: &bmb_io::bam::Header,
    fasta: &Fasta,
    fasta_path: &Path,
    outdir: &Path,
    prefix: &str,
    kind: &str,
    threads: usize,
    source: &str,
    groups: usize,
    feed: impl FnOnce(&mut CramFeed) -> io::Result<()>,
) -> io::Result<()> {
    let started = Instant::now();
    let path = sarek_cram_path(outdir, prefix, kind);
    let dir = path.parent().unwrap();
    create_dir_all_synced(dir)?;
    // The completion marker goes first (and durably): from here until it is
    // written again, the pair is not complete, whatever else is on disk.
    remove_if_present(&done_path(&path))?;
    File::open(dir)?.sync_all()?;
    let merge = (kind == "recal" && groups > 1)
        .then(|| {
            let fasta_name = fasta_path.file_name().unwrap_or_default().to_string_lossy();
            let cl = format!("samtools view -Ch -T {fasta_name} -o {prefix}.md.cram {prefix}.md.bam");
            let text = String::from_utf8_lossy(&header.text);
            bmb_bqsr::CramMerge::from_recal_header(&text, groups, &cl).map_err(other)
        })
        .transpose()?;
    let merged_header;
    let header = match &merge {
        Some(m) => {
            merged_header = bmb_io::bam::Header {
                text: m.header_text.clone().into_bytes(),
                refs: header.refs.clone(),
            };
            &merged_header
        }
        None => header,
    };
    let profile = match (kind, &merge) {
        ("md", _) => bmb_io::cram::Profile::SarekMd,
        (_, Some(_)) => bmb_io::cram::Profile::SarekRecalMerged,
        _ => bmb_io::cram::Profile::SarekRecal,
    };
    let name = path.file_name().unwrap().to_string_lossy().into_owned();
    let opts = bmb_io::cram::CramOptions {
        threads,
        ..Default::default()
    }
    .with_file_name(&name);
    let command_line = pipeline_command_line();
    let (header, opts) = profile.prepare(
        header,
        fasta_path,
        Some((env!("CARGO_PKG_VERSION"), &command_line)),
        opts,
    )?;
    // Both files are written under temporary names and synced, renamed into
    // place, the directory synced, and only then the marker (sizes, CRC32s,
    // a generation id) written, synced and renamed: a pair counts as
    // complete only if the marker matches both files (`cram_complete`).
    let crai = crai_path(&path);
    let tmp = with_suffix(&path, ".tmp");
    let crai_tmp = with_suffix(&crai, ".tmp");
    let file = CrcWriter::new(std::io::BufWriter::with_capacity(
        1 << 22,
        File::create(&tmp)?,
    ));
    let (file, summary) = bmb_io::cram::write_cram(file, &header, fasta, &opts, |sink| {
        feed(&mut CramFeed {
            sink,
            merge: merge.as_ref(),
            buf: Vec::new(),
        })
    })?;
    let (cram_len, cram_crc) = (file.len, file.crc.finish());
    file.inner.into_inner().map_err(|e| e.into_error())?.sync_all()?;
    let crai_bytes = bmb_io::cram::crai_bytes(&summary.index);
    let mut f = File::create(&crai_tmp)?;
    f.write_all(&crai_bytes)?;
    f.sync_all()?;
    drop(f);
    std::fs::rename(&tmp, &path)?;
    std::fs::rename(&crai_tmp, &crai)?;
    File::open(dir)?.sync_all()?;
    let generation = format!(
        "{:x}-{}",
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |d| d.as_nanos()),
        std::process::id()
    );
    let marker = DoneMarker {
        generation,
        source: source.to_owned(),
        cram: (cram_len, cram_crc),
        crai: (crai_bytes.len() as u64, bmb_io::crc32::crc32(&crai_bytes)),
    };
    let done = done_path(&path);
    let done_tmp = with_suffix(&done, ".tmp");
    let mut f = File::create(&done_tmp)?;
    f.write_all(marker.text().as_bytes())?;
    f.sync_all()?;
    drop(f);
    std::fs::rename(&done_tmp, &done)?;
    sync_dirs(dir, outdir)?;
    eprintln!(
        "{kind}.cram: {} records, {} bytes in {:.1}s ({})",
        summary.records,
        summary.bytes,
        started.elapsed().as_secs_f64(),
        path.display()
    );
    Ok(())
}

fn crai_path(cram: &Path) -> PathBuf {
    with_suffix(cram, ".crai")
}

fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut p = path.as_os_str().to_owned();
    p.push(suffix);
    PathBuf::from(p)
}

/// fsync `dir` and each parent up to and including `top`, so new entries
/// (and the directories holding them) survive a crash.
fn sync_dirs(dir: &Path, top: &Path) -> io::Result<()> {
    let mut d = Some(dir);
    while let Some(cur) = d {
        File::open(cur)?.sync_all()?;
        if cur == top {
            break;
        }
        d = cur.parent();
    }
    Ok(())
}

/// `<cram>.done`: written last by [`write_sarek_cram`].
fn done_path(cram: &Path) -> PathBuf {
    with_suffix(cram, ".done")
}

fn remove_if_present(path: &Path) -> io::Result<()> {
    match std::fs::remove_file(path) {
        Err(e) if e.kind() != io::ErrorKind::NotFound => Err(e),
        _ => Ok(()),
    }
}

/// `create_dir_all`, then fsync every directory it created and the parent
/// of the topmost one, so the new hierarchy itself survives a crash.
fn create_dir_all_synced(dir: &Path) -> io::Result<()> {
    let mut missing = Vec::new();
    let mut d = Some(dir);
    while let Some(cur) = d {
        if cur.as_os_str().is_empty() || cur.is_dir() {
            break;
        }
        missing.push(cur.to_path_buf());
        d = cur.parent();
    }
    std::fs::create_dir_all(dir)?;
    for m in &missing {
        File::open(m)?.sync_all()?;
    }
    if let Some(top) = missing.last() {
        let parent = top.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(Path::new("."));
        File::open(parent)?.sync_all()?;
    }
    Ok(())
}

/// A `Write` that counts bytes and CRC32s them on the way through.
struct CrcWriter<W> {
    inner: W,
    crc: bmb_io::crc32::Crc32,
    len: u64,
}

impl<W> CrcWriter<W> {
    fn new(inner: W) -> Self {
        CrcWriter {
            inner,
            crc: bmb_io::crc32::Crc32::new(),
            len: 0,
        }
    }
}

impl<W: Write> Write for CrcWriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let n = self.inner.write(buf)?;
        self.crc = self.crc.update(&buf[..n]);
        self.len += n as u64;
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// What `<cram>.done` records about a completed CRAM and `.crai` pair.
#[derive(Debug, PartialEq, Eq)]
struct DoneMarker {
    generation: String,
    /// The generation of the stream the CRAM was made from (`-`: records
    /// held in memory).
    source: String,
    /// (size, CRC32) of each file.
    cram: (u64, u32),
    crai: (u64, u32),
}

impl DoneMarker {
    fn text(&self) -> String {
        format!(
            "bmb-cram-done 2\ngeneration {}\nsource {}\ncram {} {:08x}\ncrai {} {:08x}\n",
            self.generation, self.source, self.cram.0, self.cram.1, self.crai.0, self.crai.1
        )
    }

    fn parse(text: &str) -> Option<DoneMarker> {
        let mut lines = text.lines();
        if lines.next()? != "bmb-cram-done 2" {
            return None;
        }
        let generation = lines.next()?.strip_prefix("generation ")?.to_owned();
        let source = lines.next()?.strip_prefix("source ")?.to_owned();
        let file = |line: Option<&str>, key: &str| -> Option<(u64, u32)> {
            let mut f = line?.strip_prefix(key)?.split(' ');
            let size = f.next()?.parse().ok()?;
            let crc = u32::from_str_radix(f.next()?, 16).ok()?;
            f.next().is_none().then_some((size, crc))
        };
        let cram = file(lines.next(), "cram ")?;
        let crai = file(lines.next(), "crai ")?;
        lines.next().is_none().then_some(DoneMarker {
            generation,
            source,
            cram,
            crai,
        })
    }
}

/// Size and CRC32 of a file's contents.
fn file_crc(path: &Path) -> io::Result<(u64, u32)> {
    let mut f = File::open(path)?;
    let mut buf = vec![0u8; 1 << 22];
    let (mut crc, mut len) = (bmb_io::crc32::Crc32::new(), 0u64);
    loop {
        let n = std::io::Read::read(&mut f, &mut buf)?;
        if n == 0 {
            return Ok((len, crc.finish()));
        }
        crc = crc.update(&buf[..n]);
        len += n as u64;
    }
}

/// The marker of a complete CRAM and `.crai`: `<cram>.done` exists and both
/// files' sizes and CRC32s match it (reads both files).
fn cram_done(outdir: &Path, prefix: &str, kind: &str) -> Option<DoneMarker> {
    let cram = sarek_cram_path(outdir, prefix, kind);
    let marker = std::fs::read_to_string(done_path(&cram))
        .ok()
        .and_then(|t| DoneMarker::parse(&t))?;
    (file_crc(&cram).is_ok_and(|c| c == marker.cram)
        && file_crc(&crai_path(&cram)).is_ok_and(|c| c == marker.crai))
    .then_some(marker)
}

/// Whether the `kind` CRAM is complete ([`cram_done`]) and, with `source`,
/// was made from the stream of that generation.
fn cram_complete(outdir: &Path, prefix: &str, kind: &str, source: Option<&str>) -> bool {
    cram_done(outdir, prefix, kind).is_some_and(|m| source.is_none_or(|s| m.source == s))
}

fn write_set_cram(
    set: &RecordSet,
    fasta: &Fasta,
    fasta_path: &Path,
    args: &Args,
    kind: &str,
    threads: usize,
    groups: usize,
) -> io::Result<()> {
    write_sarek_cram(
        &set.header,
        fasta,
        fasta_path,
        &args.outdir,
        &args.prefix,
        kind,
        threads,
        "-",
        groups,
        |sink| (0..set.len()).try_for_each(|i| sink.push(set.record(i))),
    )
}

/// Whole genomes: re-encode a stream an earlier run's stage wrote (md or
/// recal, as BAM or spill file) as sarek's CRAM, for resumed runs.
#[allow(clippy::too_many_arguments)]
fn write_stream_cram(
    bam: &Path,
    source: &str,
    fasta: &Fasta,
    fasta_path: &Path,
    args: &Args,
    kind: &str,
    threads: usize,
    groups: usize,
) -> io::Result<()> {
    // Our own stream: it must be complete.
    bmb_io::bamstream::check_complete(bam)?;
    let mut stream =
        bmb_io::bamstream::BamStream::open(bam, 10_000, 4 * threads, threads.min(8))?;
    let header = stream.header.clone();
    write_sarek_cram(
        &header,
        fasta,
        fasta_path,
        &args.outdir,
        &args.prefix,
        kind,
        threads,
        source,
        groups,
        |sink| {
            while let Some(batch) = stream.next_batch()? {
                (0..batch.len()).try_for_each(|i| sink.push(batch.record(i)))?;
            }
            Ok(())
        },
    )
}

/// A piece of a BAM's uncompressed stream (header bytes, then
/// `block_size`-prefixed records) handed from the stage writing it to a
/// consumer thread; `None` marks the end of the stream. A channel that
/// closes without `None` (the producing stage failed) is an error to the
/// consumer, so a stream cut short never makes a complete-looking CRAM.
type StreamChunk = Option<Arc<StreamBuffer>>;

#[derive(Default)]
struct StreamBuffer {
    bytes: Vec<u8>,
    /// Present on record batches from markdup when BQSR is a consumer.
    offsets: Vec<usize>,
}

/// A consumer of a stage's output stream, run on its own thread: its
/// chunks, and where to return each buffer once read.
type Consumer<'s> =
    Box<dyn FnOnce(Receiver<StreamChunk>, Sender<Arc<StreamBuffer>>) -> io::Result<()> + Send + 's>;

const CONSUMER_STOPPED: &str = "a consumer of the stage's output stream stopped";
const STREAM_STOPPED_EARLY: &str = "the stage writing this stream stopped before its end";

/// Hands each chunk of a stage's output stream to every consumer (the I-06
/// table builder, a CRAM encoder) over bounded channels, one shared buffer
/// for all. Buffers come back through `spare` once every consumer is done
/// with them, and are reused.
struct Tee {
    txs: Vec<SyncSender<StreamChunk>>,
    spare: Receiver<Arc<StreamBuffer>>,
    /// The consumer whose channel closed first: it stopped, and its error
    /// is the cause of the producer's.
    gone: Option<usize>,
    /// Shared mirror of `gone` for detached [`LiveTee`] consumers.
    shared_gone: Option<Arc<std::sync::atomic::AtomicUsize>>,
}

impl Tee {
    /// Hand over `stream`'s contents (leaving it empty).
    fn send(&mut self, stream: &mut Vec<u8>) -> io::Result<()> {
        self.send_indexed(stream, &mut Vec::new())
    }

    /// Hand over the bytes and their record offsets, reusing both buffers.
    fn send_indexed(&mut self, stream: &mut Vec<u8>, offsets: &mut Vec<usize>) -> io::Result<()> {
        if self.txs.is_empty() {
            return Ok(());
        }
        let mut next = StreamBuffer::default();
        while let Ok(chunk) = self.spare.try_recv() {
            // The last holder of a chunk to return it gets it back whole.
            if let Ok(buf) = Arc::try_unwrap(chunk) {
                next = buf;
                break;
            }
        }
        next.bytes.clear();
        next.offsets.clear();
        std::mem::swap(stream, &mut next.bytes);
        std::mem::swap(offsets, &mut next.offsets);
        self.send_all(Some(Arc::new(next)))
    }

    /// The end of the stream.
    fn finish(&mut self) -> io::Result<()> {
        self.send_all(None)
    }

    fn send_all(&mut self, chunk: StreamChunk) -> io::Result<()> {
        for (i, tx) in self.txs.iter().enumerate() {
            if tx.send(chunk.clone()).is_err() {
                self.gone = Some(i);
                if let Some(shared) = &self.shared_gone {
                    let _ = shared.compare_exchange(
                        usize::MAX,
                        i,
                        std::sync::atomic::Ordering::AcqRel,
                        std::sync::atomic::Ordering::Acquire,
                    );
                }
                return Err(other(CONSUMER_STOPPED));
            }
        }
        Ok(())
    }
}

/// `Read` over a [`StreamChunk`] channel, returning each chunk to `spare`
/// once read.
struct ChunkReader {
    rx: Receiver<StreamChunk>,
    spare: Sender<Arc<StreamBuffer>>,
    cur: Arc<StreamBuffer>,
    at: usize,
    ended: bool,
}

impl ChunkReader {
    fn new(rx: Receiver<StreamChunk>, spare: Sender<Arc<StreamBuffer>>) -> Self {
        ChunkReader {
            rx,
            spare,
            cur: Default::default(),
            at: 0,
            ended: false,
        }
    }
}

impl io::Read for ChunkReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        while self.at == self.cur.bytes.len() {
            if self.ended || buf.is_empty() {
                return Ok(0);
            }
            match self.rx.recv() {
                Ok(Some(chunk)) => {
                    let done = std::mem::replace(&mut self.cur, chunk);
                    let _ = self.spare.send(done);
                    self.at = 0;
                }
                Ok(None) => self.ended = true,
                Err(_) => {
                    return Err(other(STREAM_STOPPED_EARLY));
                }
            }
        }
        let n = buf.len().min(self.cur.bytes.len() - self.at);
        buf[..n].copy_from_slice(&self.cur.bytes[self.at..self.at + n]);
        self.at += n;
        Ok(n)
    }
}

/// Run `produce` (a stage writing a stream, handed a [`Tee`]) with
/// `consumers` reading that stream on their own threads, each named for
/// errors. The producer's own error wins unless it stopped because a
/// consumer had: that consumer's error is then the cause.
fn tee_stage<'s, T>(
    scope: &'s std::thread::Scope<'s, '_>,
    consumers: Vec<(&'static str, Consumer<'s>)>,
    produce: impl FnOnce(&mut Tee) -> io::Result<T>,
) -> io::Result<T> {
    let (spare_tx, spare_rx) = std::sync::mpsc::channel();
    let mut txs = Vec::new();
    let mut handles = Vec::new();
    for (what, consume) in consumers {
        let (tx, rx) = std::sync::mpsc::sync_channel::<StreamChunk>(2);
        let spare = spare_tx.clone();
        txs.push(tx);
        handles.push((what, scope.spawn(move || consume(rx, spare))));
    }
    drop(spare_tx);
    let mut tee = Tee {
        txs,
        spare: spare_rx,
        gone: None,
        shared_gone: None,
    };
    let produced = produce(&mut tee).and_then(|v| tee.finish().map(|()| v));
    let gone = tee.gone;
    // Closes every channel: a consumer not yet at the end now fails.
    drop(tee);
    let mut cause = None;
    let mut first_primary = None;
    let mut first_any = None;
    for (i, (what, handle)) in handles.into_iter().enumerate() {
        if let Err(e) = join_scoped(handle, what) {
            let is_secondary = e.to_string().contains(STREAM_STOPPED_EARLY);
            let e = other(format!("{what}: {e}"));
            if gone == Some(i) {
                cause = Some(e);
            } else if !is_secondary && first_primary.is_none() {
                first_primary = Some(e);
            } else if first_any.is_none() {
                first_any = Some(e);
            }
        }
    }
    let first = first_primary.or(first_any);
    match (produced, cause, first) {
        (Err(_), Some(e), _) => Err(e),
        (Err(e), None, _) => Err(e),
        (Ok(_), Some(e), _) | (Ok(_), None, Some(e)) => Err(e),
        (Ok(v), None, None) => Ok(v),
    }
}

/// The FASTA the CRAM encoders need, loaded on its own thread while the
/// stages start; the first encoder to need it waits for the load.
struct LazyFasta {
    loader: std::sync::Mutex<Option<JoinHandle<io::Result<Fasta>>>>,
    fasta: std::sync::OnceLock<Fasta>,
}

impl LazyFasta {
    fn load(path: &Path, threads: usize) -> LazyFasta {
        let path = path.to_path_buf();
        LazyFasta {
            loader: std::sync::Mutex::new(Some(std::thread::spawn(move || {
                Fasta::load(&path, threads)
            }))),
            fasta: std::sync::OnceLock::new(),
        }
    }

    fn get(&self) -> io::Result<&Fasta> {
        let mut loader = self
            .loader
            .lock()
            .map_err(|_| other("FASTA loader lock poisoned"))?;
        if let Some(fasta) = self.fasta.get() {
            return Ok(fasta);
        }
        let handle = loader
            .take()
            .ok_or_else(|| other("loading the FASTA for the CRAM encoder failed"))?;
        let fasta = join(handle, "FASTA loader")?;
        Ok(self.fasta.get_or_init(|| fasta))
    }
}

/// A [`Consumer`] encoding sarek's `kind` CRAM from the stream a stage is
/// writing, as it writes it: md.cram from markdup's last pass, recal.cram
/// from ApplyBQSR's output, instead of reading md.bam / recal.bam back.
/// `source`: the generation the stage's stream will be recorded with.
fn cram_consumer<'s>(
    fasta: &'s LazyFasta,
    fasta_path: &'s Path,
    args: &'s Args,
    kind: &'static str,
    threads: usize,
    source: &'s str,
    groups: usize,
) -> (&'static str, Consumer<'s>) {
    let what = if kind == "md" {
        "md.cram writer"
    } else {
        "recal.cram writer"
    };
    let consume: Consumer<'s> = Box::new(move |rx, spare| {
        let mut r = ChunkReader::new(rx, spare);
        let header = bmb_io::bam::Header::read(&mut r)?;
        let fasta = fasta.get()?;
        let mut rec = Vec::new();
        write_sarek_cram(
            &header,
            fasta,
            fasta_path,
            &args.outdir,
            &args.prefix,
            kind,
            threads,
            source,
            groups,
            |sink| {
                while bmb_io::bam::read_raw_record(&mut r, &mut rec)? {
                    sink.push(&rec)?;
                }
                Ok(())
            },
        )
    });
    (what, consume)
}

/// Two [`Consumer`]s (`samtools stats` and `mosdepth`) that consume a stage's
/// BAM stream in-flight on their own threads instead of re-reading from disk.
fn bam_qc_consumers<'s>(
    qc: crate::reports::BamQc,
    cram_fasta: Option<&'s LazyFasta>,
) -> Vec<(&'static str, Consumer<'s>)> {
    let (stats_what, mosdepth_what) = if qc.kind() == "md" {
        ("md samtools stats", "md mosdepth")
    } else {
        ("recal samtools stats", "recal mosdepth")
    };
    let stats_qc = qc.clone();
    let stats: Consumer<'s> = Box::new(move |rx, spare| {
        let mut r = ChunkReader::new(rx, spare);
        let fasta = cram_fasta.map(|f| f.get()).transpose()?;
        stats_qc.run_samtools_from_reader(&mut r, fasta)
    });
    let mosdepth: Consumer<'s> = Box::new(move |rx, spare| {
        let mut r = ChunkReader::new(rx, spare);
        qc.run_mosdepth_from_reader(&mut r)
    });
    vec![(stats_what, stats), (mosdepth_what, mosdepth)]
}

/// Owned-thread [`Tee`] consumers for streams whose producer itself lives on a
/// detached thread (fused [`bmb_bqsr::open_recalibrated_stream_with`]).
struct LiveTee {
    handles: Vec<(&'static str, JoinHandle<io::Result<()>>)>,
    first_gone: Arc<std::sync::atomic::AtomicUsize>,
}

impl LiveTee {
    fn start(consumers: Vec<(&'static str, Consumer<'static>)>) -> io::Result<(Tee, Self)> {
        Self::start_with(consumers, |name, f| {
            std::thread::Builder::new().name(name.into()).spawn(f)
        })
    }

    fn start_with(
        consumers: Vec<(&'static str, Consumer<'static>)>,
        mut spawn: impl FnMut(
            &'static str,
            Box<dyn FnOnce() -> io::Result<()> + Send + 'static>,
        ) -> io::Result<JoinHandle<io::Result<()>>>,
    ) -> io::Result<(Tee, Self)> {
        // Declare `live` before `txs` so if setup fails, channels close before
        // `LiveTee::drop` joins already-spawned consumer threads.
        let mut live = Self {
            handles: Vec::new(),
            first_gone: Arc::new(std::sync::atomic::AtomicUsize::new(usize::MAX)),
        };
        let (spare_tx, spare_rx) = std::sync::mpsc::channel();
        let mut txs = Vec::new();
        for (what, consume) in consumers {
            let (tx, rx) = std::sync::mpsc::sync_channel::<StreamChunk>(2);
            let spare = spare_tx.clone();
            let handle = match spawn(what, Box::new(move || consume(rx, spare))) {
                Ok(h) => h,
                Err(e) => {
                    drop(tx);
                    drop(txs);
                    drop(spare_tx);
                    return Err(e);
                }
            };
            txs.push(tx);
            live.handles.push((what, handle));
        }
        drop(spare_tx);
        let shared_gone = Some(live.first_gone.clone());
        Ok((
            Tee {
                txs,
                spare: spare_rx,
                gone: None,
                shared_gone,
            },
            live,
        ))
    }

    fn finish(mut self) -> io::Result<()> {
        let gone = match self.first_gone.load(std::sync::atomic::Ordering::Acquire) {
            usize::MAX => None,
            i => Some(i),
        };
        let mut cause = None;
        let mut first_primary = None;
        let mut first_any = None;
        for (i, (what, handle)) in std::mem::take(&mut self.handles).into_iter().enumerate() {
            if let Err(e) = join(handle, what) {
                let is_secondary = e.to_string().contains(STREAM_STOPPED_EARLY);
                let wrapped = other(format!("{what}: {e}"));
                if gone == Some(i) {
                    cause = Some(wrapped);
                } else if !is_secondary && first_primary.is_none() {
                    first_primary = Some(wrapped);
                } else if first_any.is_none() {
                    first_any = Some(wrapped);
                }
            }
        }
        match cause.or(first_primary).or(first_any) {
            Some(e) => Err(e),
            None => Ok(()),
        }
    }
}

impl Drop for LiveTee {
    fn drop(&mut self) {
        for (_, handle) in std::mem::take(&mut self.handles) {
            let _ = handle.join();
        }
    }
}

fn write_timings(outdir: &Path, stages: &[Stage], total: Duration) -> io::Result<()> {
    let mut text = String::from("stage\twall_s\tpeak_rss_gb\n");
    for row in stages {
        let rss = row
            .peak_rss
            .map(|bytes| format!("{:.3}", bytes as f64 / (1u64 << 30) as f64))
            .unwrap_or_default();
        text.push_str(&format!(
            "{}\t{:.3}\t{}\n",
            row.name,
            row.wall.as_secs_f64(),
            rss
        ));
    }
    let peak = bmb_mem::peak_rss_bytes()
        .map(|bytes| format!("{:.3}", bytes as f64 / (1u64 << 30) as f64))
        .unwrap_or_default();
    text.push_str(&format!("TOTAL\t{:.3}\t{peak}\n", total.as_secs_f64()));
    std::fs::write(outdir.join("stages.tsv"), &text)?;
    eprintln!("stage\twall_s\tpeak_rss_gb");
    for line in text.lines().skip(1) {
        eprintln!("{line}");
    }
    Ok(())
}

/// One sequencing lane (a samplesheet row) and sarek's names for it.
struct Lane {
    name: String,
    fastq1: PathBuf,
    fastq2: PathBuf,
    /// `<flowcell>.<sample>.<lane>`, or `<sample>.<lane>` when the first read
    /// name carries no flowcell (sarek `addReadgroupToMeta`).
    rg_id: String,
    /// fastp's output prefix, `<sample>-<lane>`.
    prep_prefix: String,
}

/// sarek's `flowcellLaneFromFastq`: the first line split on ':' (comment
/// included); five fields give the instrument, seven or more the flowcell.
fn flowcell(fastq: &Path) -> io::Result<Option<String>> {
    if std::fs::metadata(fastq)?.len() == 0 {
        return Ok(None);
    }
    let head = bmb_io::gzip::head(fastq, 1 << 16)?;
    let line = head.split(|&b| b == b'\n').next().unwrap_or_default();
    let line = String::from_utf8_lossy(line);
    let line = line.trim_end_matches('\r');
    // Java's split drops trailing empty strings.
    let mut fields: Vec<&str> = line.split(':').collect();
    while fields.last() == Some(&"") {
        fields.pop();
    }
    Ok(match fields.len() {
        5 => Some(fields[0].strip_prefix('@').unwrap_or(fields[0]).to_owned()),
        n if n >= 7 => Some(fields[2].to_owned()),
        _ => None,
    })
}

/// The first value in `values` seen twice, if any.
fn first_repeat<'a>(values: impl IntoIterator<Item = &'a str>) -> Option<&'a str> {
    let mut seen = std::collections::HashSet::new();
    values.into_iter().find(|v| !seen.insert(*v))
}

/// The lane names (`--lane`, default `L1`, `L2`, ...), checked without
/// reading any file: one per FASTQ pair, each a safe identifier
/// ([`check_identifier`]), no two alike, and no two giving one fastp
/// prefix. They name the spill directories, prep and mapped chunk files and
/// read groups, so a repeat would alias one lane's outputs onto another's.
fn lane_names(args: &Args) -> io::Result<Vec<String>> {
    if args.fastq1.len() != args.fastq2.len() || args.fastq1.is_empty() {
        return Err(other("give one --fastq1 and one --fastq2 per lane"));
    }
    if !args.lanes.is_empty() && args.lanes.len() != args.fastq1.len() {
        return Err(other("give one --lane per FASTQ pair"));
    }
    let names: Vec<String> = (0..args.fastq1.len())
        .map(|i| {
            args.lanes
                .get(i)
                .cloned()
                .unwrap_or_else(|| format!("L{}", i + 1))
        })
        .collect();
    for name in &names {
        check_identifier("--lane", name)?;
    }
    if let Some(name) = first_repeat(names.iter().map(String::as_str)) {
        return Err(other(format!("--lane {name:?} is given twice; lane names must differ")));
    }
    let prep: Vec<String> = names.iter().map(|n| prep_prefix(&args.prefix, n)).collect();
    if let Some(p) = first_repeat(prep.iter().map(String::as_str)) {
        return Err(other(format!("two lanes share the chunk prefix {p:?}")));
    }
    Ok(names)
}

/// fastp's output prefix for a lane, `<sample>-<lane>`.
fn prep_prefix(prefix: &str, lane: &str) -> String {
    format!("{prefix}-{lane}")
}

/// The lanes, with their read groups: [`lane_names`], plus each lane's
/// flowcell from its FASTQs (read, not written). Read-group IDs must differ.
fn lanes(args: &Args) -> io::Result<Vec<Lane>> {
    let names = lane_names(args)?;
    let lanes = names
        .into_iter()
        .enumerate()
        .map(|(i, name)| {
            let (fastq1, fastq2) = (args.fastq1[i].clone(), args.fastq2[i].clone());
            let fc = flowcell(&fastq1)?;
            if fc.is_some() && fc != flowcell(&fastq2)? {
                return Err(other(format!(
                    "flowcell differs between {} and {}",
                    fastq1.display(),
                    fastq2.display()
                )));
            }
            let rg_id = match fc {
                Some(fc) => format!("{fc}.{}.{name}", args.prefix),
                None => format!("{}.{name}", args.prefix),
            };
            let prep_prefix = prep_prefix(&args.prefix, &name);
            Ok(Lane {
                name,
                fastq1,
                fastq2,
                rg_id,
                prep_prefix,
            })
        })
        .collect::<io::Result<Vec<_>>>()?;
    if let Some(id) = first_repeat(lanes.iter().map(|l| l.rg_id.as_str())) {
        return Err(other(format!(
            "two lanes share the read-group ID {id:?}; give lane names that keep them apart"
        )));
    }
    Ok(lanes)
}

/// Deletes each chunk's prep spill (two uncompressed FASTQ files, ~21 GB a
/// chunk at 30x) once nothing reads it any more: the aligner has finished
/// the chunk and, when the gated chunk FASTQs are written, the chunk has been
/// compressed. Without this the whole spill (255 GB at 30x) stays until the
/// last chunk has aligned.
struct SpillReaper {
    files: Vec<[PathBuf; 2]>,
    /// Per chunk: bit 0 set when aligned, bit 1 when compressed.
    done: std::sync::Mutex<Vec<u8>>,
    need: u8,
}

impl SpillReaper {
    const ALIGNED: u8 = 1;
    const COMPRESSED: u8 = 2;

    fn new(files: Vec<[PathBuf; 2]>, compressed_too: bool) -> Self {
        let done = std::sync::Mutex::new(vec![0; files.len()]);
        let need = Self::ALIGNED | if compressed_too { Self::COMPRESSED } else { 0 };
        SpillReaper { files, done, need }
    }

    /// Record that `chunk` has passed `step`; removes its files when every
    /// reader is through. A file that cannot be removed is left for the
    /// directory's removal after alignment.
    fn mark(&self, chunk: usize, step: u8) {
        let ready = {
            let mut done = self.done.lock().unwrap();
            let before = done[chunk];
            done[chunk] |= step;
            before & self.need != self.need && done[chunk] & self.need == self.need
        };
        if ready {
            for path in &self.files[chunk] {
                let _ = std::fs::remove_file(path);
            }
        }
    }
}

/// A mapped chunk BAM's file name: `<sample>.<chunk>.bam`, with the lane
/// (`<sample>-<lane>.<chunk>.bam`) when there are several; with `spill`,
/// the light spill file's extension instead of `bam`.
fn chunk_file_name(prefix: &str, lane_count: usize, lane: &str, chunk: usize, spill: bool) -> String {
    let ext = if spill {
        bmb_io::spill::EXTENSION
    } else {
        "bam"
    };
    if lane_count == 1 {
        format!("{prefix}.{:04}.{ext}", chunk + 1)
    } else {
        format!("{}.{:04}.{ext}", prep_prefix(prefix, lane), chunk + 1)
    }
}

/// [`chunk_file_name`] of chunk `chunk` of lane `lane`.
fn mapped_name(args: &Args, lanes: &[Lane], lane: usize, chunk: usize, spill: bool) -> String {
    chunk_file_name(&args.prefix, lanes.len(), &lanes[lane].name, chunk, spill)
}

/// Every chunk file of a run, in the order a fresh run hands them to
/// markdup: lane by lane in samplesheet order, chunks 1 to [`PREP_CHUNKS`]
/// within each (overall chunk `g` is lane `g / PREP_CHUNKS`).
fn chunk_file_names(prefix: &str, lanes: &[String], spill: bool) -> Vec<String> {
    lanes
        .iter()
        .flat_map(|lane| {
            (0..PREP_CHUNKS).map(move |c| chunk_file_name(prefix, lanes.len(), lane, c, spill))
        })
        .collect()
}

/// The identity a chunk-set manifest records for this run.
fn set_identity(args: &Args, lanes: &[Lane]) -> bmb_io::spill::SetIdentity {
    bmb_io::spill::SetIdentity {
        prefix: args.prefix.clone(),
        sample: args.sample.clone(),
        lanes: lanes.iter().map(|l| l.name.clone()).collect(),
    }
}

/// The manifest that describes a chunk set of BAMs, or of spill files.
fn manifest_name(spill: bool) -> &'static str {
    if spill {
        bmb_io::spill::MANIFEST
    } else {
        bmb_io::spill::BAM_MANIFEST
    }
}

/// [`chunk_file_names`] in `mapped_dir`.
fn chunk_paths(args: &Args, lanes: &[Lane], mapped_dir: &Path, spill: bool) -> Vec<PathBuf> {
    chunk_file_names(&args.prefix, &set_identity(args, lanes).lanes, spill)
        .into_iter()
        .map(|n| mapped_dir.join(n))
        .collect()
}

/// Record a complete chunk set in `mapped_dir`: every chunk file of every
/// lane, in markdup's order, with the run's identity.
fn write_chunk_manifest(
    args: &Args,
    lanes: &[Lane],
    mapped_dir: &Path,
    spill: bool,
) -> io::Result<()> {
    let files = chunk_paths(args, lanes, mapped_dir, spill);
    bmb_io::spill::write_manifest(
        mapped_dir,
        manifest_name(spill),
        &set_identity(args, lanes),
        &files,
    )
}

/// `--resume-from markdup`: the earlier run's chunk files in `mapped_dir`,
/// in the order a fresh run feeds markdup, taken only as the complete set
/// its manifest describes. The manifest ([`write_chunk_manifest`]) must be
/// there and record this run's `--prefix` and `--sample` (and `--lane`
/// names, when given; otherwise its own are used); it must list exactly the
/// chunk files a run with that identity writes, in that order; and the
/// files matching the chunk-name pattern in `mapped_dir` must be exactly
/// those, at their recorded sizes, each complete.
fn markdup_resume_inputs(args: &Args, mapped_dir: &Path) -> io::Result<Vec<PathBuf>> {
    // `<prefix>.<chunk>.bam`, or `<prefix>-<lane>.<chunk>.bam`; or the same
    // names as spill files, left by a run with `--save-mapped false` that
    // stopped before markdup finished.
    let prefix = &args.prefix;
    let spill_ext = format!(".{}", bmb_io::spill::EXTENSION);
    let found: Vec<PathBuf> = std::fs::read_dir(mapped_dir)?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| {
            p.file_name().and_then(|n| n.to_str()).is_some_and(|n| {
                n.strip_prefix(prefix.as_str())
                    .is_some_and(|r| r.starts_with('.') || r.starts_with('-'))
                    && (n.ends_with(".bam") || n.ends_with(&spill_ext))
            })
        })
        .collect();
    if found.is_empty() {
        return Err(other(format!(
            "no {prefix}*.bam chunk BAMs (or {prefix}*{spill_ext} spill files) in {}",
            mapped_dir.display()
        )));
    }
    let spilled = found
        .iter()
        .filter(|p| bmb_io::spill::is_spill_path(p))
        .count();
    if spilled != 0 && spilled != found.len() {
        return Err(other(format!(
            "{} holds both chunk BAMs and spill files; remove one set",
            mapped_dir.display()
        )));
    }
    let spill = spilled != 0;
    let name = manifest_name(spill);
    let manifest = match bmb_io::spill::read_manifest(mapped_dir, name) {
        Err(e) if e.kind() == io::ErrorKind::NotFound => {
            return Err(other(if spill {
                format!(
                    "{e}: spill files are only resumed with the manifest written once every chunk is complete (without it the set may be partial); rerun from the FASTQs"
                )
            } else {
                format!(
                    "{e}: chunk BAMs are only resumed with the manifest a run writes once every chunk is aligned (run directories from before bmb wrote it have none). \
                     Recreate the set with --resume-from align, which re-aligns <outdir>/prep (the chunk FASTQs of a --write-intermediates run) and writes the manifest; \
                     give it the run's original --fastq1/--fastq2/--lane arguments, since read-group IDs carry the FASTQs' flowcell. Then resume from markdup, or rerun from the FASTQs"
                )
            }));
        }
        r => r?,
    };
    let path = mapped_dir.join(name);
    let lanes = match &manifest.identity {
        Some(id) => {
            let mismatch = |what: &str, ours: &str, theirs: &str| {
                other(format!(
                    "{}: the chunk set is {what} {theirs:?}, this run's is {ours:?}",
                    path.display()
                ))
            };
            if id.prefix != args.prefix {
                return Err(mismatch("--prefix", &args.prefix, &id.prefix));
            }
            if id.sample != args.sample {
                return Err(mismatch("--sample", &args.sample, &id.sample));
            }
            if !args.lanes.is_empty() && args.lanes != id.lanes {
                return Err(mismatch("--lane", &args.lanes.join(","), &id.lanes.join(",")));
            }
            for lane in &id.lanes {
                check_identifier("--lane", lane)
                    .map_err(|e| other(format!("{}: {e}", path.display())))?;
            }
            id.lanes.clone()
        }
        None => {
            eprintln!(
                "resume: {} is a version-1 manifest (no run identity); taking --prefix and the lanes of this run",
                path.display()
            );
            lane_names(args)?
        }
    };
    let expected = chunk_file_names(prefix, &lanes, spill);
    if !manifest.files.iter().map(|(n, _)| n).eq(expected.iter()) {
        let listed: Vec<&str> = manifest.files.iter().map(|(n, _)| n.as_str()).collect();
        return Err(other(format!(
            "{} lists [{}], not the {} chunk files of prefix {prefix:?} with lanes [{}] in markdup's order [{}]",
            path.display(),
            listed.join(", "),
            expected.len(),
            lanes.join(", "),
            expected.join(", ")
        )));
    }
    let inputs = bmb_io::spill::check_set(mapped_dir, name, &manifest, &found)?;
    // Our own chunk files end as complete ones do (a chunk BAM cut at a
    // block boundary would otherwise read as a shorter one).
    for input in &inputs {
        bmb_io::bamstream::check_complete(input)?;
    }
    Ok(inputs)
}

/// A lane's `@RG` header line (sarek's read group for bwa mem).
fn read_group_line(args: &Args, lane: &Lane, fasta_path: &Path) -> String {
    format!(
        "@RG\tID:{}\tPU:{}\tSM:{}\tLB:{}\tDS:{}\tPL:ILLUMINA",
        lane.rg_id,
        lane.name,
        args.sample,
        args.prefix,
        args.read_group_ds
            .clone()
            .unwrap_or_else(|| fasta_path.display().to_string())
    )
}

/// A mapped chunk BAM's header: @SQ lines, the lane's read group, bwa's @PG.
fn chunk_header(
    args: &Args,
    lanes: &[Lane],
    lane: usize,
    idx: &Index,
    fasta_path: &Path,
    threads: usize,
    chunk: usize,
) -> bmb_io::bam::Header {
    let lane_flag = if lanes.len() > 1 {
        format!(" --lane {}", lanes[lane].name)
    } else {
        String::new()
    };
    let rg = read_group_line(args, &lanes[lane], fasta_path);
    let penalty_flag = if args.bwa_mismatch_penalty.mismatch_penalty() == 3 {
        " --bwa-mismatch-penalty 3"
    } else {
        ""
    };
    let pg_cl = format!(
        "bmb run{penalty_flag} --reference {}{lane_flag} --chunk {:04} --threads {} --dense-sa-cache {}",
        args.reference.display(),
        chunk + 1,
        threads,
        args.dense_sa_cache.display()
    );
    header(idx, &rg, &pg_cl)
}

/// With GPU seeding on, warm the GPU streams before anything large is
/// mapped ([`bmb_align::mem::gpu_warm_up`]). A failure is reported
/// loudly; alignment then falls back to the CPU per call (same output).
fn warm_gpu(threads: usize, whole_genome: bool) {
    if std::env::var_os("BMB_GPU_SEED").is_none() {
        return;
    }
    let started = Instant::now();
    match bmb_align::mem::gpu_warm_up(threads, whole_genome) {
        Ok(n) => eprintln!(
            "gpu: warmed {n} streams in {:.2}s",
            started.elapsed().as_secs_f64()
        ),
        Err(e) => {
            bmb_gpu::diag_gpu_error("GPU warm-up", &e);
            eprintln!(
                "WARNING: GPU warm-up failed ({e:?}); GPU calls will likely fall back to the CPU (same output, slower). Free or defragment memory and rerun for normal speed."
            )
        }
    }
}

/// The end-of-alignment line for GPU calls that fell back to the CPU.
fn report_gpu_fallbacks() {
    if let Some(line) = bmb_align::mem::gpu_fallback_summary() {
        eprintln!("WARNING: {line}");
    }
    if let Some(line) = bmb_mem::diag::summary() {
        eprintln!("{line}");
    }
}

/// `--resume-from align`: re-align chunks of `<outdir>/prep` into
/// `<outdir>/mapped`, then stop. `BMB_ALIGN_CHUNKS` (comma list,
/// 1-based) selects chunks, default all.
fn align_selection() -> io::Result<Vec<usize>> {
    match std::env::var("BMB_ALIGN_CHUNKS") {
        Ok(list) => list
            .split(',')
            .map(|c| match c.trim().parse::<usize>() {
                Ok(k) if (1..=PREP_CHUNKS).contains(&k) => Ok(k - 1),
                _ => Err(other(format!("BMB_ALIGN_CHUNKS: bad chunk {c:?}"))),
            })
            .collect(),
        Err(_) => Ok((0..PREP_CHUNKS).collect()),
    }
}

/// Whether `chunks` (0-based) names every chunk of a lane.
fn every_chunk(chunks: &[usize]) -> bool {
    (0..PREP_CHUNKS).all(|c| chunks.contains(&c))
}

/// After [`align_chunks`] has rewritten `chunks` (0-based) of every lane:
/// record the BAM set when that was every chunk. A subset is not a set
/// `--resume-from markdup` takes, so it gets no manifest.
fn record_aligned_set(
    args: &Args,
    lanes: &[Lane],
    mapped_dir: &Path,
    chunks: &[usize],
) -> io::Result<()> {
    if every_chunk(chunks) {
        write_chunk_manifest(args, lanes, mapped_dir, false)
    } else {
        eprintln!(
            "align-only: not every chunk was aligned, so no {} is written (--resume-from markdup needs the whole set)",
            bmb_io::spill::BAM_MANIFEST
        );
        Ok(())
    }
}

/// [`align_only`] for the chunks `chunks` (0-based) of every lane. The chunk
/// BAM manifest is removed before the first BAM is rewritten, and written
/// again only when every chunk was aligned ([`record_aligned_set`]).
fn align_chunks(
    args: &Args,
    lanes: &[Lane],
    chunks: &[usize],
    threads: usize,
    bwa_path: &Path,
    fasta_path: &Path,
    stages: &mut Stages,
) -> io::Result<()> {
    let total_started = Instant::now();
    stages.begin("index");
    let mapped_dir = args.outdir.join("mapped");
    // Chunk BAMs are streamed to files as in whole-genome runs.
    warm_gpu(threads, true);
    let started = Instant::now();
    let mut idx = Index::load(bwa_path)?;
    idx.options = args.bwa_mismatch_penalty;
    idx.options.log_routing();
    idx.attach_dense_sa_with_interval(&args.dense_sa_cache, args.dense_sa_interval, threads)?;
    if let Err(e) = idx.lock_memory() {
        eprintln!("index: mlock failed ({e})");
    }
    let (index_bytes, huge) = idx.memory();
    eprintln!(
        "index: {:.1} GB, {} on 2 MiB pages",
        index_bytes as f64 / 1e9,
        huge.map_or("unknown".to_owned(), |h| format!(
            "{:.1} GB",
            h as f64 / 1e9
        ))
    );
    // This mode exists for timing; GPU seeding on 4 KiB pages is several
    // times slower, so a run there would only mislead.
    if let Some(h) = huge
        && (h as f64) < 0.9 * index_bytes as f64
        && std::env::var_os("BMB_ALLOW_SMALL_PAGES").is_none()
    {
        return Err(other(format!(
            "index only {:.0}% on 2 MiB pages (BMB_ALLOW_SMALL_PAGES=1 to run anyway)",
            100.0 * h as f64 / index_bytes as f64
        )));
    }
    stages.record("index", started.elapsed());
    stages.begin("align");
    let started = Instant::now();
    let prep_dir = args.outdir.join("prep");
    let gpu = std::env::var_os("BMB_GPU_SEED").is_some();
    let timing = std::env::var_os("BMB_TIMING").is_some();
    bmb_align::extend::ext_stats::ON.store(timing, std::sync::atomic::Ordering::Relaxed);
    // Records written (reads plus a few supplementary alignments).
    let mut records = 0u64;
    // BAMs are rewritten from here: the set the manifest describes changes.
    bmb_io::spill::remove_manifest(&mapped_dir, bmb_io::spill::BAM_MANIFEST)?;
    // One chunk at a time: each chunk's gzip text is read whole.
    for (l, lane) in lanes.iter().enumerate() {
        for &c in chunks {
            let prep_prefix = &lane.prep_prefix;
            let path =
                |r: u8| prep_dir.join(format!("{:04}.{prep_prefix}_R{r}.fastp.fastq.gz", c + 1));
            let stream = (
                BufReader::with_capacity(4 << 20, bmb_io::gzip::GzReader::open(path(1))?),
                BufReader::with_capacity(4 << 20, bmb_io::gzip::GzReader::open(path(2))?),
            );
            let header = chunk_header(args, lanes, l, &idx, fasta_path, threads, c);
            let chunk_started = Instant::now();
            align_all_files(
                &idx,
                vec![stream],
                &[lane.rg_id.as_bytes().to_vec()],
                &[header],
                threads,
                gpu,
                1,
                |_| (mapped_dir.join(mapped_name(args, lanes, l, c, false)), threads),
                |_, n| {
                    records += n as u64;
                    Ok(())
                },
            )?;
            eprintln!(
                "align-only {} chunk {:04}: {:.1}s",
                lane.name,
                c + 1,
                chunk_started.elapsed().as_secs_f64()
            );
        }
    }
    stages.record("align", started.elapsed());
    report_gpu_fallbacks();
    if timing {
        eprintln!("{}", bmb_align::extend::ext_stats::report(records));
    }
    record_aligned_set(args, lanes, &mapped_dir, chunks)?;
    stages.begin("timings");
    write_timings(&args.outdir, stages.rows(), total_started.elapsed())
}

pub(crate) fn validate_preprocessing(args: &Args) -> io::Result<()> {
    check_identity(args)?;
    lanes(args).map(drop)
}

fn skip_md_bam(args: &Args) -> bool {
    args.stop_after_bqsr
        && args.alignments == Alignments::Bam
        && !args.write_intermediates
        && !args.keep_bams
}

pub(crate) struct Preflight {
    pub stages: Vec<&'static str>,
    pub outputs: Vec<PathBuf>,
    pub device: Device,
    pub fastq_bytes: u64,
    pub reference_bases: Option<u64>,
    pub minimum_index_bytes: u64,
}

/// Check only inputs consumed by the chosen entry point. The BWA files are
/// opened for readability, without loading the index or reading large VCFs.
pub(crate) fn preflight(args: &Args, run: &mut Run, planning: bool) -> io::Result<Preflight> {
    let from = args.resume_from;
    let aligns = from.is_none() || from == Some(Resume::Align);
    let stop = args.stop_after_bqsr || std::env::var("BMB_STOP_AFTER").is_ok_and(|s| s == "bqsr");
    let (fasta, bwa, dbsnp, known_sites) = reference_paths(args);
    let check_targets = from != Some(Resume::Align) || planning;
    let mut inputs = Vec::new();
    if check_targets {
        inputs.extend(args.scatter_order.iter().cloned());
        inputs.push(args.targets.clone());
    }
    if aligns {
        run.inputs(args.fastq1.iter().chain(&args.fastq2));
    }
    if from.is_none() {
        inputs.extend(args.fastq1.iter().chain(&args.fastq2).cloned());
    }
    let fai = with_suffix(&fasta, ".fai");
    let needs_fasta = from != Some(Resume::Align);
    if needs_fasta {
        inputs.extend([fasta.clone(), fai.clone()]);
        inputs.push(fasta.with_extension("dict"));
        if from != Some(Resume::Hc) {
            inputs.extend(known_sites);
            inputs.extend(args.known_sites_cache.iter().filter(|path| path.exists()).cloned());
        }
        if !stop {
            inputs.extend([dbsnp.clone(), with_suffix(&dbsnp, ".tbi")]);
        }
    }
    run.inputs(&inputs);

    check_identity(args)?;
    check_reference_layout(args)?;
    crate::reports::check(args)?;
    if stop && args.alignments == Alignments::None {
        return Err(other("BMB_STOP_AFTER=bqsr requires --alignments bam or cram"));
    }
    let mut ann = None;
    let mut minimum_index_bytes = 0;
    if aligns {
        let paths = Index::paths(&bwa)?;
        ann = Some(paths[2].clone());
        run.inputs(&paths);
        // The BWT loader holds the whole payload in a HostBuf.
        minimum_index_bytes = readable_file(&paths[0])?.saturating_sub(40);
        inputs.extend(paths);
        if !matches!(args.dense_sa_interval, 0 | 1 | 2 | 4) {
            return Err(other("dense SA interval must be 0, 1, 2, or 4"));
        }
        if args.dense_sa_interval != 0 && args.dense_sa_cache.exists() {
            inputs.push(args.dense_sa_cache.clone());
        }
    }
    let mut outputs = vec![args.outdir.join("stages.tsv")];
    let mut stages = Vec::new();
    match from {
        None => stages.extend(["prep", "index", "align", "markdup", "bqsr"]),
        Some(Resume::Align) => {
            stages.extend(["index", "align"]);
            let chunks = align_selection()?;
            let names = lane_names(args)?;
            for lane in names {
                let prefix = prep_prefix(&args.prefix, &lane);
                for &chunk in &chunks {
                    for mate in [1, 2] {
                        inputs.push(args.outdir.join("prep").join(format!(
                            "{:04}.{prefix}_R{mate}.fastp.fastq.gz", chunk + 1
                        )));
                    }
                }
            }
            outputs.push(args.outdir.join("mapped"));
        }
        Some(Resume::Markdup) => {
            stages.extend(["markdup", "bqsr"]);
            inputs.extend(markdup_resume_inputs(args, &args.outdir.join("mapped"))?);
        }
        Some(Resume::Bqsr) => {
            stages.push("bqsr");
            check_not_restarted(&args.outdir, &args.prefix)?;
            let (md, generation) = find_stream(&args.outdir, &args.prefix, "md");
            run.inputs([&md]);
            if generation.is_none() {
                return Err(other(format!("no complete md stream to resume BQSR from ({})", md.display())));
            }
            inputs.push(md);
        }
        Some(Resume::Hc) => {
            check_not_restarted(&args.outdir, &args.prefix)?;
            let (md, md_id) = find_stream(&args.outdir, &args.prefix, "md");
            let (recal, recal_id) = find_stream(&args.outdir, &args.prefix, "recal");
            run.inputs([&recal]);
            let parent =
                check_hc_resume(&md, md_id.as_ref(), &recal, recal_id.as_ref(), &recal_inputs(args)?)?;
            if args.alignments == Alignments::Cram
                && !cram_complete(&args.outdir, &args.prefix, "md", Some(&parent))
            {
                run.inputs([&md]);
                if md_id.is_none() {
                    return Err(other(format!("no complete md stream to regenerate md.cram ({})", md.display())));
                }
                inputs.push(md);
            }
            inputs.push(recal);
        }
    }
    run.inputs(&inputs);
    for path in &inputs {
        readable_file(path)?;
    }
    let mut reference_bases = None;
    if needs_fasta {
        let index = crate::reference_metadata::check(&fasta, &fai, ann.as_deref())?;
        reference_bases = Some(index.iter().fold(0_u64, |sum, entry| sum.saturating_add(entry.len)));
        let contigs: Vec<_> = index.into_iter()
            .map(|entry| (entry.name.into_bytes(), entry.len as i64)).collect();
        bmb_hc::reads::Intervals::from_bed(&args.targets, &contigs)?;
    }
    if check_targets {
        let groups = crate::scatter::split_bed(&std::fs::read_to_string(&args.targets)?, 200000.0)?;
        if groups.is_empty() {
            return Err(other("empty target BED"));
        }
        crate::scatter::orders(&groups, args.scatter_order.as_deref())?;
    }
    let fastq_bytes = if aligns {
        // The real run also establishes read-group identities before starting.
        lanes(args)?;
        args.fastq1.iter().chain(&args.fastq2).try_fold(0_u64, |total, path| {
            Ok::<_, io::Error>(total.saturating_add(std::fs::metadata(path)?.len()))
        })?
    } else {
        0
    };

    if from != Some(Resume::Align) {
        let start = from.unwrap_or(Resume::Markdup);
        let file = |suffix: &str| args.outdir.join(format!("{}.{suffix}", args.prefix));
        if !stop {
            stages.push("haplotypecaller");
            let vcf = file(if args.emit_gvcf { "haplotypecaller.g.vcf.gz" } else { "haplotypecaller.vcf.gz" });
            outputs.push(vcf);
            if args.emit_gvcf {
                stages.push("joint");
                outputs.push(args.outdir.join("joint_variant_calling/joint_germline.vcf.gz"));
            }
        }
        if start <= Resume::Bqsr && (args.alignments != Alignments::None || args.write_intermediates) {
            outputs.extend([file("recal.table"), args.outdir.join("intervals")]);
        }
        if start <= Resume::Markdup && (args.alignments != Alignments::None || args.write_intermediates) {
            outputs.push(file("md.metrics"));
        }
        for (kind, boundary) in [("md", Resume::Markdup), ("recal", Resume::Bqsr)] {
            match args.alignments {
                Alignments::Bam if start <= boundary => {
                    let bam = file(&format!("{kind}.bam"));
                    outputs.push(bam);
                }
                Alignments::Cram => {
                    let cram = sarek_cram_path(&args.outdir, &args.prefix, kind);
                    outputs.push(crai_path(&cram));
                    outputs.push(cram);
                }
                _ => {}
            }
            let streamed = from.is_some() || args.spill_prep || fastq_bytes > SPILL_PREP_ABOVE;
            if start <= boundary && streamed && args.keep_bams && args.alignments != Alignments::Bam
                && (kind == "md" || args.alignments == Alignments::Cram)
            {
                outputs.push(file(&format!("{kind}.bam")));
            }
        }
        if from.is_none() && args.write_intermediates {
            outputs.push(args.outdir.join("prep"));
        }
        if from.is_none() && args.save_mapped {
            outputs.push(args.outdir.join("mapped"));
        }
        if args.reports {
            stages.push("reports");
            outputs.push(args.outdir.join("reports"));
        }
        if !stop && from != Some(Resume::Hc) {
            let stale = stale_outputs(args, from, &outputs);
            if !stale.is_empty() {
                return Err(other(format!(
                    "{} holds an earlier run's outputs that this run would not replace: {}. Use another --outdir, or remove them first",
                    args.outdir.display(),
                    stale.iter().map(|p| p.display().to_string()).collect::<Vec<_>>().join(", ")
                )));
            }
        }
    }
    let gpu_align = aligns
        && (std::env::var_os("BMB_GPU_SEED").is_some()
            || std::env::var("BMB_GPU_RESCUE").as_deref() == Ok("1")
            || (cfg!(feature = "hip") && std::env::var("BMB_GPU_RESCUE").as_deref() != Ok("0")));
    let gpu_hc = !stop && from != Some(Resume::Align) && bmb_hc::caller::gpu_pairhmm_enabled();
    let device = run.execution.select(
        gpu_align || gpu_hc, crate::verify::host::compiled_gpu_backend(), Device::gpu,
    );
    Ok(Preflight { stages, outputs, device, fastq_bytes, reference_bases, minimum_index_bytes })
}

pub fn run(args: Args) -> io::Result<()> {
    run_with_stages(args, &mut Stages::default())
}

pub(crate) fn run_with_stages(args: Args, stages: &mut Stages) -> io::Result<()> {
    let threads = args.threads.max(1);
    let total_started = Instant::now();
    // Names first: they become paths and header fields. Runs that align
    // also check the read groups, which need each lane's flowcell (resumes
    // at markdup or later name no real FASTQs).
    check_identity(&args)?;
    let stop_after_bqsr = args.stop_after_bqsr
        || std::env::var("BMB_STOP_AFTER").is_ok_and(|s| s == "bqsr");
    if stop_after_bqsr && args.alignments == Alignments::None {
        return Err(other(
            "BMB_STOP_AFTER=bqsr cannot be combined with --alignments none (fused mode has no standalone ApplyBQSR output; pass --alignments bam or --alignments cram)",
        ));
    }
    crate::reports::check(&args)?;
    let aligning_lanes = match args.resume_from {
        None | Some(Resume::Align) => Some(lanes(&args)?),
        Some(_) => None,
    };
    if matches!(args.resume_from, Some(Resume::Bqsr | Resume::Hc)) {
        check_not_restarted(&args.outdir, &args.prefix)?;
    }
    stages.begin("output-setup");
    create_dir_all_synced(&args.outdir)?;
    if matches!(args.resume_from, None | Some(Resume::Markdup)) {
        mark_restart(&args.outdir, &args.prefix)?;
    }
    // Resolve (and validate) the BAM compression mode before any work.
    eprintln!(
        "BAM compression: {:?} ({})",
        bmb_io::bgzf::BamCompression::from_env(),
        bmb_io::bgzf::BamCompression::ENV
    );
    eprintln!(
        "BQSR tables built during markdup (whole genomes): {} (BMB_BQSR_IN_MARKDUP)",
        bqsr_in_markdup()
    );
    eprintln!(
        "alignments: {}",
        match args.alignments {
            Alignments::None => {
                "none (fused VCF-only; ApplyBQSR runs on the fly into HaplotypeCaller)"
            }
            Alignments::Bam if skip_md_bam(&args) => {
                "bam: recal.bam only (pair mode skips md.bam)"
            }
            Alignments::Bam => "bam (md.bam + recal.bam)",
            Alignments::Cram => "cram (md.cram + recal.cram)",
        }
    );
    eprintln!(
        "chunk BAMs: {}",
        if args.save_mapped {
            "published in mapped/ (--save-mapped true)"
        } else {
            "not published; whole genomes spill them in the light format (--save-mapped false)"
        }
    );
    let prep_dir = args.outdir.join("prep");
    let mapped_dir = args.outdir.join("mapped");
    if args.save_mapped
        || matches!(args.resume_from, Some(Resume::Align | Resume::Markdup))
    {
        std::fs::create_dir_all(&mapped_dir)?;
    }
    let (fasta_path, bwa_path, dbsnp_path, known_sites) = reference_paths(&args);
    if args.resume_from == Some(Resume::Align) {
        let lanes = aligning_lanes.expect("lanes checked for alignment");
        return align_chunks(&args, &lanes, &align_selection()?, threads, &bwa_path, &fasta_path, stages);
    }
    if let Some(from) = args.resume_from {
        let input = if from == Resume::Markdup {
            // Only a whole chunk set, in a fresh run's order; nothing in
            // mapped/ is written or removed here (it may be another run's,
            // linked in).
            MarkdupInput::Files(markdup_resume_inputs(&args, &mapped_dir)?)
        } else {
            MarkdupInput::Done
        };
        return finish_run(
            &args,
            threads,
            stages,
            total_started,
            input,
            from,
            (&fasta_path, &dbsnp_path, known_sites),
            None,
        );
    }

    // Each lane is its own fastp run, split into PREP_CHUNKS chunks; chunk
    // `g` overall is lane `g / PREP_CHUNKS`, chunk `g % PREP_CHUNKS` of it.
    let lanes = aligning_lanes.expect("lanes checked for alignment");
    let gz_bytes = lanes
        .iter()
        .flat_map(|l| [&l.fastq1, &l.fastq2])
        .map(|p| std::fs::metadata(p).map(|m| m.len()))
        .sum::<io::Result<u64>>()?;
    stages.begin("prep");
    let spill_dir =
        (args.spill_prep || gz_bytes > SPILL_PREP_ABOVE).then(|| args.outdir.join("spill"));
    // FastQC reads the raw FASTQs and nothing else: it runs beside the whole pipeline.
    let pending_reports = args.reports.then(|| {
        crate::reports::start_fastqc(
            &args.outdir,
            lanes.iter().map(|l| (l.prep_prefix.as_str(), l.fastq1.as_path(), l.fastq2.as_path())),
        )
    });
    let fastp_reports = args.reports.then(|| (args.outdir.clone(), args.prefix.clone()));
    // Spilled runs align as whole genomes (chunk BAMs streamed to files),
    // which sets how many batches are in flight and so the engines warmed.
    warm_gpu(threads, spill_dir.is_some());
    // The index (BWT, pac, SA, dense SA) does not depend on prep, so load it
    // while prep runs; loading is mostly page-cache copies on one thread.
    let index_loader = {
        let (bwa_path, cache, interval) = (
            bwa_path.clone(),
            args.dense_sa_cache.clone(),
            args.dense_sa_interval,
        );
        std::thread::spawn(move || -> io::Result<(Index, f64)> {
            let started = Instant::now();
            let mut idx = Index::load(&bwa_path)?;
            idx.options = args.bwa_mismatch_penalty;
            idx.options.log_routing();
            idx.attach_dense_sa_with_interval(&cache, interval, threads)?;
            // Keep the index resident and on 2 MiB pages while prep's spill
            // fills the page cache (the GPU's reads do not mark it in use).
            if let Err(e) = idx.lock_memory() {
                eprintln!("index: mlock failed ({e}); it may be swapped out under memory pressure");
            }
            Ok((idx, started.elapsed().as_secs_f64()))
        })
    };

    let mut index_loader = Some(index_loader);
    let mut early_index = None;
    let started = Instant::now();
    // Whole genomes: prep spills on its own thread while alignment follows
    // the chunk files as they grow (BMB_PREP_OVERLAP=0: prep first).
    let overlap_prep = std::env::var("BMB_PREP_OVERLAP").map_or(true, |v| v != "0");
    let prep_done = std::sync::Arc::new(std::sync::atomic::AtomicBool::new(false));
    let mut prep_thread = None;
    let chunks = match &spill_dir {
        Some(dir) => {
            let jobs: Vec<(String, PathBuf, PathBuf, PathBuf, String)> = lanes
                .iter()
                .map(|l| {
                    (
                        l.name.clone(),
                        l.fastq1.clone(),
                        l.fastq2.clone(),
                        dir.join(&l.name),
                        l.prep_prefix.clone(),
                    )
                })
                .collect();
            // A spill left by an aborted run would be followed before prep
            // truncates it: start clean.
            if dir.exists() {
                std::fs::remove_dir_all(dir)?;
            }
            for (_, _, _, lane_dir, _) in &jobs {
                std::fs::create_dir_all(lane_dir)?;
            }
            if overlap_prep {
                // Load the index before prep's spill churns the page cache, so
                // it lands on 2 MiB pages (GPU seeding is slow on 4 KiB pages).
                let loader = index_loader.take().expect("index loader");
                stages.begin("index");
                early_index = Some(join(loader, "index loader")?);
                stages.begin("prep");
            }
            let done = prep_done.clone();
            let shown = dir.display().to_string();
            let spill = std::thread::spawn(move || -> io::Result<Duration> {
                let t = Instant::now();
                let result = jobs.iter().try_for_each(|(name, fq1, fq2, lane_dir, prep_prefix)| {
                    let mut fastp = crate::reports::Fastp::start(fastp_reports.is_some())?;
                    let stats =
                        bmb_prep::run_to_dir_with_report(fq1, fq2, PREP_CHUNKS, lane_dir, fastp.report())?;
                    eprintln!("prep {name} (spilled to {shown}): {stats:?}");
                    if let Some((outdir, prefix)) = &fastp_reports {
                        fastp.write(outdir, prefix, prep_prefix, &stats, PREP_CHUNKS)?;
                    }
                    Ok(())
                });
                done.store(true, std::sync::atomic::Ordering::Release);
                result.map(|()| t.elapsed())
            });
            if overlap_prep {
                prep_thread = Some(spill);
            } else {
                join(spill, "prep")?;
            }
            None
        }
        None => {
            let mut all = bmb_prep::Chunks {
                r1: Vec::new(),
                r2: Vec::new(),
            };
            for lane in &lanes {
                let mut fastp = crate::reports::Fastp::start(fastp_reports.is_some())?;
                let (chunks, stats) = match fastp.report() {
                    Some(r) => bmb_prep::run_with_report(&lane.fastq1, &lane.fastq2, PREP_CHUNKS, r)?,
                    None => bmb_prep::run(&lane.fastq1, &lane.fastq2, PREP_CHUNKS)?,
                };
                eprintln!("prep {}: {stats:?}", lane.name);
                if let Some((outdir, prefix)) = &fastp_reports {
                    fastp.write(outdir, prefix, &lane.prep_prefix, &stats, PREP_CHUNKS)?;
                }
                all.r1.extend(chunks.r1);
                all.r2.extend(chunks.r2);
            }
            Some(all)
        }
    };
    if prep_thread.is_none() {
        stages.record("prep", started.elapsed());
    }

    let started = Instant::now();
    stages.begin("index");
    let (idx, load_s) = match early_index {
        Some(loaded) => loaded,
        None => join(index_loader.take().expect("index loader"), "index loader")?,
    };
    stages.begin("align");
    // GPU seeding reads the index in place and is only fast on 2 MiB pages;
    // a fragmented page cache can leave it on 4 KiB pages.
    let (index_bytes, huge) = idx.memory();
    eprintln!(
        "index: {:.1} GB, {} on 2 MiB pages",
        index_bytes as f64 / 1e9,
        huge.map_or("unknown".to_owned(), |h| format!(
            "{:.1} GB",
            h as f64 / 1e9
        ))
    );
    if let Some(h) = huge
        && (h as f64) < 0.9 * index_bytes as f64
    {
        eprintln!(
            "WARNING: index only {:.0}% on 2 MiB pages (fragmented memory): GPU seeding will be slower and timings are not comparable",
            100.0 * h as f64 / index_bytes as f64
        );
    }
    eprintln!(
        "align setup: index loaded in {load_s:.1}s alongside prep; waited {:.1}s after prep",
        started.elapsed().as_secs_f64()
    );
    let gpu = std::env::var_os("BMB_GPU_SEED").is_some();
    let count = PREP_CHUNKS * lanes.len();
    let align_headers: Vec<_> = (0..count)
        .map(|g| {
            chunk_header(
                &args,
                &lanes,
                g / PREP_CHUNKS,
                &idx,
                &fasta_path,
                threads,
                g % PREP_CHUNKS,
            )
        })
        .collect();
    let rg_ids: Vec<Vec<u8>> = (0..count)
        .map(|g| lanes[g / PREP_CHUNKS].rg_id.as_bytes().to_vec())
        .collect();
    let md_output = args.outdir.join(format!("{}.md.bam", args.prefix));
    let metrics = args.outdir.join(format!("{}.md.metrics", args.prefix));
    let command_line = pipeline_command_line();
    let md_opts = bmb_markdup::Options {
        inputs: Vec::new(),
        output: md_output.clone(),
        metrics,
        pg_version: format!("Version:{}", env!("CARGO_PKG_VERSION")),
        pg_command_line: command_line.clone(),
        threads,
    };
    let overlap = std::env::var("BMB_MARKDUP_OVERLAP").map_or(true, |v| v != "0");
    // Spilled (whole-genome) runs stream markdup from the chunk BAMs instead
    // of holding every chunk in memory.
    let disk = spill_dir.is_some();
    // Unpublished whole-genome chunks are only markdup's spill.
    let spill_mapped = disk && !args.save_mapped;
    let save_mapped = args.save_mapped;
    if disk || save_mapped {
        std::fs::create_dir_all(&mapped_dir)?;
    }
    // An earlier run's manifests describe an earlier set: this run rewrites
    // the chunk files in mapped/ (BAMs, or the spill), or supersedes them
    // (writing none), so neither set may be resumed as this run's.
    if mapped_dir.exists() {
        for spill in [false, true] {
            bmb_io::spill::remove_manifest(&mapped_dir, manifest_name(spill))?;
        }
    }
    // Whole genomes: each chunk's BAM is compressed while later chunks align
    // (the sorter streams it out, see `align_all_files`), on one thread per
    // batch in flight: 2 threads write a 30x chunk in ~190 s, within the
    // ~230 s a chunk aligns at 2 batches, but not the ~200 s at 3 (fused),
    // where the writer fell further behind each chunk and the chunks waiting
    // for it grew the process by ~1.5 GB per chunk; on 1 thread it took about
    // as long as the alignment at 2. Same CPU work, same bytes either way.
    let overlap_threads = std::env::var("BMB_MARKDUP_OVERLAP_THREADS")
        .ok()
        .and_then(|v| v.parse::<usize>().ok())
        .unwrap_or(if disk {
            bmb_align::mem::batches_in_flight(threads, true).max(2)
        } else {
            1
        })
        .clamp(1, threads);
    let overlap_plan = (overlap && !disk)
        .then(|| bmb_markdup::OverlapPlan::new(align_headers.clone(), &md_opts))
        .transpose()?;
    let (bam_tx, bam_rx) = std::sync::mpsc::channel::<(usize, Option<RecordSet>, PathBuf)>();
    let aligning = std::sync::Arc::new(std::sync::atomic::AtomicBool::new(true));
    let writer_aligning = aligning.clone();
    // Sorted chunks sent to the writer and not yet taken (each a whole
    // chunk in memory, ~21 GB at 30x).
    let queued = std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0));
    let writer_queued = queued.clone();
    let bam_writer = std::thread::spawn(move || -> io::Result<MarkdupInput> {
        let mut raw: Vec<Option<RecordSet>> = (0..count).map(|_| None).collect();
        let mut files: Vec<Option<PathBuf>> = (0..count).map(|_| None).collect();
        let mut prepared: Vec<Option<bmb_markdup::PreparedSet>> =
            (0..count).map(|_| None).collect();
        for (chunk, set, output) in bam_rx {
            let behind = writer_queued
                .fetch_sub(1, std::sync::atomic::Ordering::AcqRel)
                .saturating_sub(1);
            // While alignment saturates the CPU budget, the writer and markdup
            // preparation stay within the overlap budget (one thread by
            // default), widened by one share per chunk already waiting behind
            // this one so a backlog of whole chunks cannot build up; the
            // chunks still queued when alignment ends get all.
            let budget = || {
                if writer_aligning.load(std::sync::atomic::Ordering::Relaxed) {
                    (overlap_threads * (1 + behind)).min(threads)
                } else {
                    threads
                }
            };
            // `None`: the sorter wrote this chunk's BAM itself (whole genomes).
            let Some(set) = set else {
                files[chunk] = Some(output);
                continue;
            };
            // In memory, an unpublished chunk is never written.
            if save_mapped {
                set.write(&output, budget())?;
            }
            if disk {
                files[chunk] = Some(output);
            } else if let Some(plan) = &overlap_plan {
                let started = Instant::now();
                let n = budget();
                prepared[chunk] = Some(plan.prepare_set(chunk, set, n)?);
                eprintln!(
                    "markdup overlap prepare chunk {:04} ({n} threads): {:.1}s",
                    chunk + 1,
                    started.elapsed().as_secs_f64()
                );
            } else {
                raw[chunk] = Some(set);
            }
        }
        if disk {
            Ok(MarkdupInput::Files(
                files
                    .into_iter()
                    .map(|p| p.ok_or_else(|| other("missing alignment chunk BAM")))
                    .collect::<io::Result<_>>()?,
            ))
        } else if let Some(plan) = overlap_plan {
            Ok(MarkdupInput::Prepared(
                plan,
                prepared
                    .into_iter()
                    .map(|p| p.ok_or_else(|| other("missing prepared alignment chunk")))
                    .collect::<io::Result<_>>()?,
            ))
        } else {
            Ok(MarkdupInput::Raw(
                raw.into_iter()
                    .map(|s| s.ok_or_else(|| other("missing alignment chunk")))
                    .collect::<io::Result<_>>()?,
            ))
        }
    });
    let mut completed = 0;
    let mut aligned = |chunk: usize, set: Option<RecordSet>| {
        // The last chunk reaches the writer before alignment returns; widen
        // the writer's budget before it starts on it.
        completed += 1;
        if completed == count {
            aligning.store(false, std::sync::atomic::Ordering::Relaxed);
        }
        let output = mapped_dir.join(mapped_name(
            &args,
            &lanes,
            chunk / PREP_CHUNKS,
            chunk % PREP_CHUNKS,
            spill_mapped,
        ));
        queued.fetch_add(1, std::sync::atomic::Ordering::AcqRel);
        bam_tx
            .send((chunk, set, output))
            .map_err(|_| other("mapped BAM writer stopped"))
    };
    // Chunk FASTQ text comes from memory, or for whole genomes from prep's
    // spill on disk; either way the intermediate writer reads it alongside
    // the aligner.
    // Created outside the scope: the FASTQ writer thread borrows it.
    let reaper = spill_dir.as_ref().map(|dir| {
        SpillReaper::new(
            (0..count)
                .map(|g| {
                    bmb_prep::spill_paths(
                        &dir.join(&lanes[g / PREP_CHUNKS].name),
                        g % PREP_CHUNKS,
                    )
                })
                .collect(),
            args.write_intermediates,
        )
    });
    std::thread::scope(|scope| -> io::Result<()> {
        let (prep_dir, lanes) = (&prep_dir, &lanes);
        match (chunks, &spill_dir) {
            (Some(chunks), _) => {
                let shared: Vec<(SharedText, SharedText)> = chunks
                    .r1
                    .into_iter()
                    .zip(chunks.r2)
                    .map(|(r1, r2)| {
                        (
                            SharedText(std::sync::Arc::new(r1)),
                            SharedText(std::sync::Arc::new(r2)),
                        )
                    })
                    .collect();
                let streams = shared
                    .iter()
                    .map(|(r1, r2)| (Cursor::new(r1.clone()), Cursor::new(r2.clone())))
                    .collect();
                let writer = args.write_intermediates.then(|| {
                    scope.spawn(move || -> io::Result<()> {
                        for (g, (r1, r2)) in shared.into_iter().enumerate() {
                            bmb_prep::write_chunk(
                                r1.as_ref(),
                                r2.as_ref(),
                                prep_dir,
                                &lanes[g / PREP_CHUNKS].prep_prefix,
                                g % PREP_CHUNKS + 1,
                                threads,
                            )?;
                        }
                        Ok(())
                    })
                });
                let aligned = align_all(
                    &idx,
                    streams,
                    &rg_ids,
                    &align_headers,
                    threads,
                    gpu,
                    |chunk, set| aligned(chunk, Some(set)),
                );
                if let Some(writer) = writer {
                    join_scoped(writer, "FASTQ writer")?;
                }
                aligned
            }
            (None, Some(dir)) => {
                let prep_done = &prep_done;
                let reaper = reaper.as_ref().expect("spilled run");
                let streams = (0..count)
                    .map(|g| {
                        let lane_dir = dir.join(&lanes[g / PREP_CHUNKS].name);
                        let [p1, p2] = bmb_prep::spill_paths(&lane_dir, g % PREP_CHUNKS);
                        (
                            BufReader::with_capacity(
                                4 << 20,
                                FollowReader::new(p1, prep_done.clone()),
                            ),
                            BufReader::with_capacity(
                                4 << 20,
                                FollowReader::new(p2, prep_done.clone()),
                            ),
                        )
                    })
                    .collect::<Vec<_>>();
                let writer = args.write_intermediates.then(|| {
                    scope.spawn(move || -> io::Result<()> {
                        // Compress the spill only once prep has written all of it.
                        while !prep_done.load(std::sync::atomic::Ordering::Acquire) {
                            std::thread::sleep(Duration::from_millis(200));
                        }
                        for g in 0..count {
                            let lane = &lanes[g / PREP_CHUNKS];
                            bmb_prep::compress_spill(
                                &dir.join(&lane.name),
                                g % PREP_CHUNKS,
                                prep_dir,
                                &lane.prep_prefix,
                                threads,
                            )?;
                            reaper.mark(g, SpillReaper::COMPRESSED);
                        }
                        Ok(())
                    })
                });
                // The sorter writes each chunk's BAM (2 threads by default
                // while later chunks align, all of them for the last), so a
                // whole sorted chunk (~21 GB at 30x) is never held for the writer.
                let follow_chunks = if overlap_prep {
                    bmb_align::mem::follow_chunks(args.wes)
                } else {
                    1
                };
                eprintln!("align: following up to {follow_chunks} prep chunks");
                let aligned = align_all_files(
                    &idx,
                    streams,
                    &rg_ids,
                    &align_headers,
                    threads,
                    gpu,
                    follow_chunks,
                    |chunk| {
                        let path = mapped_dir.join(mapped_name(
                            &args,
                            lanes,
                            chunk / PREP_CHUNKS,
                            chunk % PREP_CHUNKS,
                            spill_mapped,
                        ));
                        let n = if chunk + 1 == count {
                            threads
                        } else {
                            overlap_threads
                        };
                        (path, n)
                    },
                    |chunk, _| {
                        // The chunk's BAM is written, so the aligner has
                        // read all of its spill.
                        reaper.mark(chunk, SpillReaper::ALIGNED);
                        aligned(chunk, None)
                    },
                );
                if let Some(writer) = writer {
                    join_scoped(writer, "FASTQ writer")?;
                }
                aligned?;
                std::fs::remove_dir_all(dir)
            }
            (None, None) => unreachable!("prep keeps its chunks or spills them"),
        }
    })?;
    if let Some(spill) = prep_thread {
        stages.begin("prep");
        let wall = join(spill, "prep")?;
        stages.record("prep", wall);
        stages.begin("align");
        eprintln!(
            "prep overlapped with alignment ({:.1}s)",
            wall.as_secs_f64()
        );
    }
    aligning.store(false, std::sync::atomic::Ordering::Relaxed);
    report_gpu_fallbacks();
    bmb_align::mem::release_gpu_buffers();
    drop(bam_tx);
    let drain = Instant::now();
    let markdup_input = join(bam_writer, "mapped BAM writer")?;
    // Every chunk's BAM or spill file is written: record the set, in the
    // order markdup takes it (the writer's, by chunk index).
    if spill_mapped || save_mapped {
        // Whole genomes: what markdup is about to read is what is listed.
        if let MarkdupInput::Files(files) = &markdup_input
            && *files != chunk_paths(&args, &lanes, &mapped_dir, spill_mapped)
        {
            return Err(other("chunk files out of the manifest's order"));
        }
        write_chunk_manifest(&args, &lanes, &mapped_dir, spill_mapped)?;
    }
    let (index_bytes, huge) = idx.memory();
    eprintln!(
        "index after alignment: {:.1} GB, {} on 2 MiB pages",
        index_bytes as f64 / 1e9,
        huge.map_or("unknown".to_owned(), |h| format!(
            "{:.1} GB",
            h as f64 / 1e9
        ))
    );
    eprintln!(
        "align tail: mapped BAM writer drained {:.1}s after alignment",
        drain.elapsed().as_secs_f64()
    );
    drop(idx);
    stages.record("align", started.elapsed());
    finish_run(
        &args,
        threads,
        stages,
        total_started,
        markdup_input,
        Resume::Markdup,
        (&fasta_path, &dbsnp_path, known_sites),
        pending_reports,
    )
}

/// Whole-genome runs build BaseRecalibrator's tables from md.bam's records
/// as markdup writes them, so BQSR reads md.bam once (to apply) instead of
/// twice; `BMB_BQSR_IN_MARKDUP=0` restores the two reads.
fn bqsr_in_markdup() -> bool {
    std::env::var("BMB_BQSR_IN_MARKDUP").map_or(true, |v| v != "0")
}

/// [`bmb_markdup::mark_files`], handing md.bam's records, as markdup
/// writes them, to consumers on their own threads: a
/// [`bmb_bqsr::TableBuilder`] (`bqsr_opts`, I-06) and an md.cram encoder
/// (`cram`). Each sees exactly the header and records (duplicate flags set)
/// written to the md stream. The builder loads the reference and known
/// sites while markdup's first pass runs; its table is written, and md.cram
/// completed, only once markdup has written its last record.
fn mark_files_teed<'s>(
    scope: &'s std::thread::Scope<'s, '_>,
    md_opts: &bmb_markdup::Options,
    bqsr_opts: Option<&'s bmb_bqsr::Options>,
    extra_consumers: Vec<(&'static str, Consumer<'s>)>,
) -> io::Result<(
    bmb_markdup::DuplicationMetrics,
    Option<bmb_bqsr::BuiltTables>,
)> {
    let header = bmb_markdup::files_header(md_opts)?;
    let built = Arc::new(std::sync::Mutex::new(None));
    let mut consumers: Vec<(&'static str, Consumer<'s>)> = Vec::new();
    if let Some(bqsr_opts) = bqsr_opts {
        let header = header.clone();
        let out = built.clone();
        consumers.push((
            "BQSR table builder",
            Box::new(
                move |rx: Receiver<StreamChunk>, spare: Sender<Arc<StreamBuffer>>| {
                    let started = Instant::now();
                    let mut b = bmb_bqsr::TableBuilder::new(&header, bqsr_opts)?;
                    eprintln!(
                        "bqsr in markdup: reference and known sites loaded in {:.1}s",
                        started.elapsed().as_secs_f64()
                    );
                    let mut busy = Duration::ZERO;
                    // The md.cram encoder's copy carries the header first.
                    let mut first = true;
                    while let Ok(batch) = rx.recv() {
                        let Some(batch) = batch else {
                            eprintln!(
                                "bqsr in markdup: recalibrator over {} records, busy {:.1}s",
                                b.records(),
                                busy.as_secs_f64()
                            );
                            *out.lock().map_err(|_| other("table lock poisoned"))? =
                                Some(b.finish()?);
                            return Ok(());
                        };
                        if std::mem::take(&mut first) {
                            continue;
                        }
                        let started = Instant::now();
                        b.add_indexed_stream(&batch.bytes, &batch.offsets)?;
                        busy += started.elapsed();
                        let _ = spare.send(batch);
                    }
                    Err(other("markdup stopped before its last record"))
                },
            ),
        ));
    }
    consumers.extend(extra_consumers);
    let metrics = tee_stage(scope, consumers, |tee| {
        // The stream's header bytes, as markdup writes them, go first.
        let mut head = Vec::new();
        header.write(&mut head)?;
        tee.send(&mut head)?;
        if bqsr_opts.is_some() {
            bmb_markdup::mark_files_indexed(md_opts, |stream, offsets| {
                tee.send_indexed(stream, offsets)
            })
        } else {
            bmb_markdup::mark_files_with(md_opts, |stream| tee.send(stream))
        }
    })?;
    let built = built
        .lock()
        .map_err(|_| other("table lock poisoned"))?
        .take();
    if bqsr_opts.is_some() && built.is_none() {
        return Err(other("BQSR table builder finished without tables"));
    }
    Ok((metrics, built))
}

/// Where a whole-genome run streams `<prefix>.<kind>` (md or recal) between
/// its stages: as a BAM, or (`internal`: `--save-output-as-bam false`
/// without `--keep-bams`, where nothing publishes it) as a light spill file,
/// which is cheaper to write and to read back.
fn stream_path(outdir: &Path, prefix: &str, kind: &str, internal: bool) -> PathBuf {
    let ext = if internal {
        bmb_io::spill::EXTENSION
    } else {
        "bam"
    };
    outdir.join(format!("{prefix}.{kind}.{ext}"))
}

/// Which write of a stream a file is: recorded beside it in `<stream>.gen`
/// once it is complete, and in the `.done` marker of every CRAM made from
/// it, so a CRAM counts as complete only for the stream it was made from.
#[derive(Debug, Clone, PartialEq, Eq)]
struct StreamId {
    /// `None`: complete, but with no generation recorded for this file
    /// (written by an older binary, or the run stopped before recording
    /// it). Such a stream is never trusted as a CRAM's source, nor as
    /// HaplotypeCaller's input on resume.
    generation: Option<String>,
    /// Orders generations (when written).
    order: u128,
    /// For a recal stream: the generation of the md stream it was made from.
    parent: Option<String>,
    /// For a recal stream: what else shaped it ([`recal_inputs`]). `None` when an
    /// older binary recorded it.
    inputs: Option<RecalInputs>,
}

/// The inputs other than the md stream that decide a recal stream's records,
/// as recorded in its `.gen`: digests of the target BED, of the reference's
/// `.fai`, and of the known-sites files' names and sizes (hashing those files
/// whole would take longer than some resumes).
#[derive(Debug, Clone, PartialEq, Eq)]
struct RecalInputs {
    targets: String,
    reference: String,
    known_sites: String,
}

fn recal_inputs(args: &Args) -> io::Result<RecalInputs> {
    let digest = |path: &Path| -> io::Result<String> {
        let bytes = std::fs::read(path)
            .map_err(|e| io::Error::new(e.kind(), format!("{}: {e}", path.display())))?;
        Ok(crate::verify::sha256_hex(&bytes))
    };
    let (fasta, _, _, known_sites) = reference_paths(args);
    let mut sites: Vec<String> = known_sites
        .iter()
        .map(|path| {
            let name = path.file_name().unwrap_or_default().to_string_lossy().into_owned();
            let size = std::fs::metadata(path).map_or_else(|_| "missing".to_owned(), |m| m.len().to_string());
            format!("{name}\t{size}\n")
        })
        .collect();
    sites.sort();
    Ok(RecalInputs {
        targets: digest(&args.targets)?,
        reference: digest(&with_suffix(&fasta, ".fai"))?,
        known_sites: crate::verify::sha256_hex(sites.concat().as_bytes()),
    })
}

/// A fresh generation: write time (ns, hex) and process.
fn new_generation() -> String {
    static N: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    // Generations are ordered by this time alone ([`generation_order`]), and a clock with
    // microsecond ticks (macOS) can give two calls the same one: keep it increasing.
    static LAST: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_nanos() as u64);
    let mut last = LAST.load(std::sync::atomic::Ordering::Relaxed);
    let ns = loop {
        let next = now.max(last + 1);
        match LAST.compare_exchange_weak(
            last,
            next,
            std::sync::atomic::Ordering::Relaxed,
            std::sync::atomic::Ordering::Relaxed,
        ) {
            Ok(_) => break next,
            Err(seen) => last = seen,
        }
    };
    let n = N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    format!("{ns:x}-{}-{n}", std::process::id())
}

fn generation_order(generation: &str) -> u128 {
    generation
        .split('-')
        .next()
        .and_then(|h| u128::from_str_radix(h, 16).ok())
        .unwrap_or(0)
}

/// `<stream>.gen`. The stream's writer removes it (durably) just before a
/// new stream takes the name ([`bmb_io::bamstream::RECORD_SUFFIX`]), so
/// it never describes another file; the run writes the new one once the
/// stream is complete.
fn gen_path(stream: &Path) -> PathBuf {
    with_suffix(stream, bmb_io::bamstream::RECORD_SUFFIX)
}

/// The identity of a complete stream at `path`, or `None` if it is missing
/// or incomplete (no BGZF EOF marker / spill footer). A complete stream
/// whose `.gen` is missing or does not match it is unrecorded
/// ([`StreamId::generation`] `None`), ordered by its mtime.
fn stream_id(path: &Path) -> Option<StreamId> {
    let meta = std::fs::metadata(path).ok()?;
    bmb_io::bamstream::check_complete(path).ok()?;
    let recorded = || -> Option<(String, Option<String>, Option<RecalInputs>)> {
        let text = std::fs::read_to_string(gen_path(path)).ok()?;
        let mut lines = text.lines();
        (lines.next()? == "bmb-stream 1").then_some(())?;
        let generation = lines.next()?.strip_prefix("generation ")?.to_owned();
        let size: u64 = lines.next()?.strip_prefix("size ")?.parse().ok()?;
        let parent = lines.next()?.strip_prefix("parent ")?;
        let inputs = match lines.next() {
            None => None,
            Some(line) => {
                let mut fields = line.strip_prefix("inputs ")?.split(' ').map(str::to_owned);
                let inputs = RecalInputs {
                    targets: fields.next()?,
                    reference: fields.next()?,
                    known_sites: fields.next()?,
                };
                fields.next().is_none().then_some(inputs)
            }
        };
        (lines.next().is_none() && size == meta.len()).then_some(())?;
        Some((generation, (parent != "-").then(|| parent.to_owned()), inputs))
    };
    Some(match recorded() {
        Some((generation, parent, inputs)) => StreamId {
            order: generation_order(&generation),
            generation: Some(generation),
            parent,
            inputs,
        },
        None => StreamId {
            generation: None,
            order: meta
                .modified()
                .ok()?
                .duration_since(std::time::UNIX_EPOCH)
                .ok()?
                .as_nanos(),
            parent: None,
            inputs: None,
        },
    })
}

/// A resume at HaplotypeCaller takes only a recal stream with a recorded
/// generation and md parent, beside (if any) the md stream it was made
/// from: a run that rewrote md and stopped before recal leaves the old
/// recal beside the new md, which must not be published together. The stream
/// must also have been made with the targets, reference and known sites this
/// run names: HaplotypeCaller would otherwise call reads filtered and
/// recalibrated for other inputs, and exit 0.
fn check_hc_resume(
    md: &Path,
    md_id: Option<&StreamId>,
    recal: &Path,
    recal_id: Option<&StreamId>,
    now: &RecalInputs,
) -> io::Result<String> {
    let id = recal_id.ok_or_else(|| {
        other(format!("no complete recal stream to resume HaplotypeCaller from ({} or its spill file)", recal.display()))
    })?;
    let (Some(_), Some(parent)) = (&id.generation, &id.parent) else {
        return Err(other(format!(
            "{} has no recorded generation (an older bmb, or a run stopped before recording it); resume from bqsr",
            recal.display()
        )));
    };
    if let Some(m) = md_id
        && m.generation.as_ref() != Some(parent)
    {
        return Err(other(format!(
            "{} was not made from {} (a rewrite stopped part-way?); resume from bqsr",
            recal.display(),
            md.display()
        )));
    }
    let Some(made) = &id.inputs else {
        return Err(other(format!(
            "{} has no record of the targets it was made with (an older bmb); resume from bqsr",
            recal.display()
        )));
    };
    if made.reference != now.reference {
        return Err(other(format!(
            "{} was made with another --reference; rerun from the FASTQs",
            recal.display()
        )));
    }
    for (flag, made, now) in [
        ("--targets", &made.targets, &now.targets),
        ("--known-sites", &made.known_sites, &now.known_sites),
    ] {
        if made != now {
            return Err(other(format!(
                "{} was made with different {flag}; resume from bqsr to use this run's",
                recal.display()
            )));
        }
    }
    Ok(parent.clone())
}

/// Marks an outdir where a run started over beside an earlier run's md or
/// recal stream and has not yet replaced it. Until it does, those streams hold
/// another run's reads, so no resume may take them.
fn restart_path(outdir: &Path, prefix: &str) -> PathBuf {
    outdir.join(format!("{prefix}.restarted"))
}

/// Before a run that will rewrite md: durably mark any earlier streams.
fn mark_restart(outdir: &Path, prefix: &str) -> io::Result<()> {
    let earlier = ["md", "recal"]
        .iter()
        .any(|kind| [false, true].iter().any(|&i| stream_path(outdir, prefix, kind, i).exists()));
    if earlier {
        let marker = restart_path(outdir, prefix);
        File::create(&marker)?.sync_all()?;
        sync_parent(&marker)?;
    }
    Ok(())
}

/// Once this run's own stream is recorded, or the earlier ones are gone.
fn clear_restart(outdir: &Path, prefix: &str) -> io::Result<()> {
    let marker = restart_path(outdir, prefix);
    if marker.exists() {
        remove_if_present(&marker)?;
        sync_parent(&marker)?;
    }
    Ok(())
}

fn check_not_restarted(outdir: &Path, prefix: &str) -> io::Result<()> {
    let marker = restart_path(outdir, prefix);
    if marker.exists() {
        return Err(other(format!(
            "a later run in {} started over and stopped before it replaced the md and recal streams, which are an earlier run's; \
             rerun from the FASTQs, or remove {} to resume the earlier run",
            outdir.display(),
            marker.display()
        )));
    }
    Ok(())
}

/// Published files of an earlier run that a run from `from` on would neither
/// rewrite nor still describe: `outputs` is what it writes. Left in place they
/// read as this run's results (`bmb dev digest` picks a gVCF over a VCF).
fn stale_outputs(args: &Args, from: Option<Resume>, outputs: &[PathBuf]) -> Vec<PathBuf> {
    let (outdir, prefix) = (&args.outdir, &args.prefix);
    let file = |suffix: &str| outdir.join(format!("{prefix}.{suffix}"));
    let gvcf = file("haplotypecaller.g.vcf.gz");
    let mut published = vec![
        file("haplotypecaller.vcf.gz"),
        file("recal.table"),
        sarek_cram_path(outdir, prefix, "recal"),
    ];
    // The joint VCF's name has no prefix: it is this sample's only beside its gVCF.
    if gvcf.exists() {
        published.push(outdir.join("joint_variant_calling/joint_germline.vcf.gz"));
    }
    published.push(gvcf);
    if from.is_none_or(|from| from <= Resume::Markdup) {
        published.extend([file("md.metrics"), sarek_cram_path(outdir, prefix, "md")]);
    }
    published.retain(|path| path.exists() && !outputs.contains(path));
    published
}

/// Record `generation` for the complete stream at `path` (durably: written,
/// synced, renamed, directory synced).
fn write_stream_id(
    path: &Path,
    generation: &str,
    parent: Option<&str>,
    inputs: Option<&RecalInputs>,
) -> io::Result<()> {
    bmb_io::bamstream::check_complete(path)?;
    let size = std::fs::metadata(path)?.len();
    let mut text = format!(
        "bmb-stream 1\ngeneration {generation}\nsize {size}\nparent {}\n",
        parent.unwrap_or("-")
    );
    if let Some(RecalInputs { targets, reference, known_sites }) = inputs {
        text.push_str(&format!("inputs {targets} {reference} {known_sites}\n"));
    }
    let sidecar = gen_path(path);
    let tmp = with_suffix(&sidecar, ".tmp");
    let mut f = File::create(&tmp)?;
    f.write_all(text.as_bytes())?;
    f.sync_all()?;
    drop(f);
    std::fs::rename(&tmp, &sidecar)?;
    sync_parent(path)
}

fn sync_parent(path: &Path) -> io::Result<()> {
    let dir = path.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(Path::new("."));
    File::open(dir)?.sync_all()
}

/// Before a run rewrites the `<prefix>.<kind>` stream: the `.done` of the
/// CRAM made from it goes. The old stream keeps its `.gen` until the new one
/// takes its name (its writer drops it then), and the other format's copy
/// stays until the new stream is recorded ([`retire_alternate`]).
fn begin_stream_rewrite(outdir: &Path, prefix: &str, kind: &str) -> io::Result<()> {
    let cram = sarek_cram_path(outdir, prefix, kind);
    remove_if_present(&done_path(&cram))?;
    if cram.parent().is_some_and(|d| d.is_dir()) {
        sync_parent(&cram)?;
    }
    Ok(())
}

/// When a run supersedes an earlier `<prefix>.<kind>` checkpoint without
/// writing a replacement BAM/spill stream (fused VCF-only or in-memory CRAM),
/// remove its CRAM `.done` marker and every superseded BAM/spill file, index,
/// and `.gen` sidecar so neither `--resume-from bqsr` nor `--resume-from hc`
/// can resurrect stale reads from a previous run in the same directory.
fn invalidate_stream(outdir: &Path, prefix: &str, kind: &str) -> io::Result<()> {
    begin_stream_rewrite(outdir, prefix, kind)?;
    for internal in [false, true] {
        let path = stream_path(outdir, prefix, kind, internal);
        remove_if_present(&gen_path(&path))?;
        remove_if_present(&path)?;
        if !internal {
            remove_if_present(&with_suffix(&path, ".bai"))?;
        }
    }
    if outdir.is_dir() {
        File::open(outdir)?.sync_all()?;
    }
    Ok(())
}

/// Once the stream at `written` is complete and its generation recorded,
/// remove the other format's copy of it (and its `.gen` / `.bai`), if any.
fn retire_alternate(written: &Path, other: &Path) -> io::Result<()> {
    if written == other {
        return Ok(());
    }
    let existed = other.exists();
    let gen_file = gen_path(other);
    let bai = (!bmb_io::spill::is_spill_path(other)).then(|| with_suffix(other, ".bai"));
    let any = existed || gen_file.exists() || bai.as_ref().is_some_and(|p| p.exists());
    if !any {
        return Ok(());
    }
    remove_if_present(&gen_file)?;
    remove_if_present(other)?;
    if let Some(bai) = &bai {
        remove_if_present(bai)?;
    }
    if existed {
        eprintln!(
            "removed {} (replaced by {})",
            other.display(),
            written.display()
        );
    }
    sync_parent(other)
}

/// The `<prefix>.<kind>` stream an earlier run left (resumed runs): its BAM
/// or its spill file, whichever is complete, the later generation if both
/// are; the BAM's path and `None` if neither is.
fn find_stream(outdir: &Path, prefix: &str, kind: &str) -> (PathBuf, Option<StreamId>) {
    let bam = stream_path(outdir, prefix, kind, false);
    let spill = stream_path(outdir, prefix, kind, true);
    match (stream_id(&bam), stream_id(&spill)) {
        (Some(b), Some(s)) => {
            let (path, id) = if s.order > b.order { (spill, s) } else { (bam, b) };
            eprintln!(
                "resume: {prefix}.{kind} is complete as BAM and as spill file; using the later, {}",
                path.display()
            );
            (path, Some(id))
        }
        (None, Some(s)) => (spill, Some(s)),
        (b, None) => {
            if b.is_none() && spill.exists() {
                eprintln!("resume: {} is incomplete; not used", spill.display());
            }
            (bam, b)
        }
    }
}

/// Markdup, BQSR and HaplotypeCaller from `from` on.
#[allow(clippy::too_many_arguments)]
fn finish_run(
    args: &Args,
    threads: usize,
    stages: &mut Stages,
    total_started: Instant,
    markdup_input: MarkdupInput,
    from: Resume,
    (fasta_path, dbsnp_path, known_sites): (&Path, &Path, Vec<PathBuf>),
    pending_reports: Option<crate::reports::Pending>,
) -> io::Result<()> {
    stages.begin(match from {
        Resume::Markdup => "markdup",
        Resume::Bqsr => "bqsr",
        _ => "haplotypecaller",
    });
    // Whole genomes stream md (and recal, when publishing alignments) on disk.
    let streamed = matches!(markdup_input, MarkdupInput::Files(_) | MarkdupInput::Done);
    let vcf_only = args.alignments == Alignments::None;
    let cram_mode = args.alignments == Alignments::Cram;
    let emit_diagnostics = !vcf_only || args.write_intermediates;
    // Without BAM publication (CRAM or VCF-only) and without `--keep-bams`,
    // inter-stage streams use the lighter internal `.nspill` format and are
    // removed once consumed.
    let internal = streamed && args.alignments != Alignments::Bam && !args.keep_bams;
    // In somatic pair mode (`stop_after_bqsr` with BAM output and without
    // `--write-intermediates`), downstream Mutect2 reads only `recal.bam`, so
    // skip writing `md.bam` in memory mode and use a transient internal
    // `.nspill` for `md` in streamed mode.
    let skip_md_bam = skip_md_bam(args);
    let md_internal = internal || (streamed && skip_md_bam);
    let run_inputs = recal_inputs(args)?;
    // The streams this run writes (each with a fresh generation), and the
    // complete ones a resumed run reads ([`find_stream`]).
    let (outdir, prefix) = (&args.outdir, &args.prefix);
    let (md_output, md_id) = if streamed && from > Resume::Markdup {
        find_stream(outdir, prefix, "md")
    } else {
        (stream_path(outdir, prefix, "md", md_internal), None)
    };
    let (recal_bam, recal_id) = if streamed && from > Resume::Bqsr {
        find_stream(outdir, prefix, "recal")
    } else {
        (stream_path(outdir, prefix, "recal", internal), None)
    };
    // A resume at BQSR may take an unrecorded md stream (BQSR rewrites recal
    // from it): it is recorded now, under a new generation no CRAM marker
    // names, so md.cram is regenerated from it.
    let md_id = match md_id {
        Some(id) if id.generation.is_none() && from == Resume::Bqsr => {
            let generation = new_generation();
            eprintln!(
                "resume: {} has no recorded generation; recording {generation} (md.cram is made again from it)",
                md_output.display()
            );
            write_stream_id(&md_output, &generation, None, None)?;
            Some(StreamId {
                generation: Some(generation),
                ..id
            })
        }
        id => id,
    };
    // A resume at HaplotypeCaller: recal's md parent (only needed when CRAM
    // publication may regenerate md.cram alongside HC).
    let recal_parent = if streamed && from == Resume::Hc {
        Some(check_hc_resume(&md_output, md_id.as_ref(), &recal_bam, recal_id.as_ref(), &run_inputs)?)
    } else {
        None
    };
    let md_gen = (from <= Resume::Markdup).then(new_generation);
    let writes_recal_stream = !vcf_only && from <= Resume::Bqsr;
    let recal_gen = writes_recal_stream.then(new_generation);
    // The generation of the md stream BQSR reads (the parent of recal).
    let md_source = md_gen
        .clone()
        .or_else(|| md_id.as_ref().and_then(|i| i.generation.clone()));
    // A rewritten stream loses its recorded generation, and the CRAM made
    // from it its completion marker, before the rewrite starts. A fused run
    // that skips writing `recal` (and on in-memory runs, `md`) also clears
    // any stale `.gen` sidecars from an earlier run in the same outdir so a
    // later `--resume-from hc` fails closed instead of reading old data.
    for (kind, rewritten) in [("md", md_gen.is_some()), ("recal", recal_gen.is_some())] {
        if rewritten {
            begin_stream_rewrite(outdir, prefix, kind)?;
        }
    }
    if (vcf_only || (!streamed && (cram_mode || skip_md_bam)))
        && !streamed
        && from <= Resume::Markdup
    {
        invalidate_stream(outdir, prefix, "md")?;
    }
    if (vcf_only || (!streamed && cram_mode)) && from <= Resume::Bqsr {
        invalidate_stream(outdir, prefix, "recal")?;
        if !streamed {
            // Neither stream is left, and this run records none.
            clear_restart(outdir, prefix)?;
        }
    }
    // Once a rewritten stream is durable: record its generation, then
    // retire the other format's copy (until then, older, it is ignored).
    let record_stream = |kind: &str, path: &Path, generation: &str, parent: Option<&str>| {
        let inputs = (kind == "recal").then_some(&run_inputs);
        write_stream_id(path, generation, parent, inputs)?;
        let other = stream_path(outdir, prefix, kind, !bmb_io::spill::is_spill_path(path));
        retire_alternate(path, &other)?;
        clear_restart(outdir, prefix)
    };
    let recal_table = if emit_diagnostics {
        args.outdir.join(format!("{}.recal.table", args.prefix))
    } else {
        PathBuf::new()
    };
    let vcf = args.outdir.join(format!(
        "{}.haplotypecaller.{}vcf.gz",
        args.prefix,
        if args.emit_gvcf { "g." } else { "" }
    ));
    let command_line = pipeline_command_line();
    let md_qc = args
        .reports
        .then(|| crate::reports::BamQc::new(args, fasta_path, "md"))
        .transpose()?;
    let recal_qc = args
        .reports
        .then(|| crate::reports::BamQc::new(args, fasta_path, "recal"))
        .transpose()?;
    let md_metrics = if emit_diagnostics {
        args.outdir.join(format!("{}.md.metrics", args.prefix))
    } else if args.reports {
        let path = crate::reports::md_metrics_path(&args.outdir, &args.prefix, args.alignments);
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent)?;
        }
        path
    } else {
        PathBuf::new()
    };
    let md_opts = bmb_markdup::Options {
        inputs: Vec::new(),
        output: md_output.clone(),
        metrics: md_metrics,
        pg_version: format!("Version:{}", env!("CARGO_PKG_VERSION")),
        pg_command_line: command_line.clone(),
        threads,
    };
    struct ScratchIntervals(Option<PathBuf>);
    impl ScratchIntervals {
        fn create(outdir: &Path) -> io::Result<Self> {
            use std::sync::atomic::{AtomicU64, Ordering};
            static NEXT: AtomicU64 = AtomicU64::new(0);
            loop {
                let serial = NEXT.fetch_add(1, Ordering::Relaxed);
                let path = outdir.join(format!(
                    ".bmb-intervals-{}-{serial}",
                    std::process::id()
                ));
                match std::fs::DirBuilder::new().create(&path) {
                    Ok(()) => return Ok(Self(Some(path))),
                    Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                    Err(e) => return Err(e),
                }
            }
        }
    }
    impl Drop for ScratchIntervals {
        fn drop(&mut self) {
            if let Some(dir) = self.0.take() {
                let _ = std::fs::remove_dir_all(dir);
            }
        }
    }
    let groups = crate::scatter::split_bed(&std::fs::read_to_string(&args.targets)?, 200000.0)?;
    let n_groups = groups.len();
    let _scratch_intervals = if emit_diagnostics {
        ScratchIntervals(None)
    } else {
        ScratchIntervals::create(&args.outdir)?
    };
    let intervals_dir = _scratch_intervals
        .0
        .clone()
        .unwrap_or_else(|| args.outdir.join("intervals"));
    let group_paths = crate::scatter::write_groups(&groups, &intervals_dir)?;
    let order = crate::scatter::orders(&groups, args.scatter_order.as_deref())?;
    // samtools merge seeds its ID suffixes with the wall clock.
    let merge_seed = order.merge_seed.unwrap_or_else(|| {
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |d| d.as_secs() as i64)
    });
    eprintln!(
        "scatter: {} interval groups, merge seed {merge_seed}",
        groups.len()
    );
    let bqsr_opts = bmb_bqsr::Options {
        input: md_output.clone(),
        reference: fasta_path.to_path_buf(),
        known_sites,
        intervals: args.targets.clone(),
        scatter: (groups.len() > 1).then(|| bmb_bqsr::Scatter {
            groups: group_paths.clone(),
            gather_order: order.gather,
            merge_order: order.merge,
            merge_seed,
        }),
        known_sites_cache: args.known_sites_cache.clone(),
        output_table: recal_table,
        output_bam: (!vcf_only).then(|| recal_bam.clone()),
        pg_command_line: command_line,
        threads,
    };
    if streamed && cram_mode {
        // What this run writes (and, internal, removes) or was handed.
        let role = |writes: bool| match (writes, internal) {
            (false, _) => "read from an earlier run, kept",
            (true, true) => "internal, removed once its CRAM is complete",
            (true, false) => "kept (--keep-bams)",
        };
        eprintln!(
            "CRAM output: md.cram encoded from markdup's last pass, recal.cram from ApplyBQSR's output; md stream {} ({}), recal stream {} ({})",
            md_output.display(),
            role(from <= Resume::Markdup),
            recal_bam.display(),
            role(from <= Resume::Bqsr),
        );
    }
    // `--alignments cram` / `--save-output-as-bam false`: the FASTA for the
    // CRAM encoder, loaded while markdup starts.
    let cram_fasta = cram_mode.then(|| LazyFasta::load(fasta_path, threads.min(8)));
    let cram_fasta = cram_fasta.as_ref();
    let started = Instant::now();
    // Whole genomes: BaseRecalibrator's tables, built from md.bam's records
    // as markdup writes them (`BMB_BQSR_IN_MARKDUP`).
    let mut built_tables = None;
    // `None`: the files path wrote the md stream and later stages read it.
    let (md_set, metrics) = match markdup_input {
        MarkdupInput::Files(inputs) => {
            let opts = bmb_markdup::Options { inputs, ..md_opts };
            let metrics = std::thread::scope(|scope| -> io::Result<_> {
                let source = md_gen.as_deref().unwrap_or("-");
                let mut extra = Vec::new();
                if let Some(fasta) = cram_fasta {
                    extra.push(cram_consumer(fasta, fasta_path, args, "md", threads, source, 1));
                }
                if let Some(qc) = md_qc.clone() {
                    extra.extend(bam_qc_consumers(qc, cram_fasta));
                }
                let tables = bqsr_in_markdup().then_some(&bqsr_opts);
                let (metrics, built) = mark_files_teed(scope, &opts, tables, extra)?;
                built_tables = built;
                Ok(metrics)
            })?;
            record_stream("md", &md_output, md_gen.as_deref().unwrap_or("-"), None)?;
            // A run's own spill (`--save-mapped false`) has been read for
            // the last time; spill files a resumed run was handed are kept.
            // The manifest goes first, so an interrupted cleanup leaves a
            // set no resume accepts.
            let spill: Vec<PathBuf> = opts
                .inputs
                .iter()
                .filter(|p| bmb_io::spill::is_spill_path(p))
                .cloned()
                .collect();
            if args.resume_from.is_none() && !spill.is_empty() {
                let mapped_dir = args.outdir.join("mapped");
                bmb_io::spill::remove_spill(&mapped_dir, &spill)?;
                if !args.save_mapped {
                    let _ = std::fs::remove_dir(&mapped_dir);
                }
            }
            (None, metrics)
        }
        MarkdupInput::Raw(sets) => {
            let (set, metrics) = bmb_markdup::mark_sets(sets, &md_opts)?;
            (Some(set), metrics)
        }
        MarkdupInput::Prepared(plan, sets) => {
            let (set, metrics) = plan.finish(sets, &md_opts)?;
            (Some(set), metrics)
        }
        MarkdupInput::Done => (None, Default::default()),
    };
    if from <= Resume::Markdup {
        eprintln!("markdup: {metrics:?}");
        stages.record("markdup", started.elapsed());
        stages.begin("bqsr");
    }

    let started = Instant::now();
    let fused_streamed = streamed && vcf_only && from < Resume::Hc;
    // `None`: streaming BQSR wrote the recal stream (or fused ApplyBQSR will
    // stream directly from md into HaplotypeCaller).
    // Declared before `fused_recal_stream` so on early exit the stream stops
    // and closes the tee channels before `LiveTee::drop` joins QC threads.
    let mut fused_recal_qc: Option<LiveTee> = None;
    let mut fused_recal_stream = None;
    let recal_set = match &md_set {
        None if from == Resume::Hc => {
            // A resumed run regenerates an md.cram an earlier run left
            // missing, incomplete or made from another md stream than recal's
            // parent ([`check_hc_resume`]: the md stream beside it, if any).
            if let Some(fasta) = cram_fasta {
                let parent = recal_parent.as_deref().unwrap_or("-");
                if !cram_complete(outdir, prefix, "md", Some(parent)) {
                    if md_id.is_none() {
                        return Err(other(format!(
                            "md.cram is not complete for this run's recal stream, and there is no complete md stream ({}) to make it from",
                            md_output.display()
                        )));
                    }
                    let fasta = fasta.get()?;
                    write_stream_cram(&md_output, parent, fasta, fasta_path, args, "md", threads, 1)?;
                }
            }
            None
        }
        None if fused_streamed => {
            if from == Resume::Bqsr && md_id.is_none() {
                return Err(other(format!(
                    "no complete md stream to resume BQSR from ({} or its spill file)",
                    md_output.display()
                )));
            }
            bmb_io::bamstream::check_complete(&md_output)?;
            let recal_threads =
                crate::hc_groups::positive_env_usize("BMB_BQSR_APPLY_THREADS")
                    .unwrap_or_else(|| threads.min(8));
            eprintln!(
                "bqsr: fused on-the-fly into HaplotypeCaller ({recal_threads} apply threads, no recal alignment file)"
            );
            if let Some(qc) = recal_qc.clone() {
                let (mut tee, live) = LiveTee::start(bam_qc_consumers(qc, None))?;
                fused_recal_qc = Some(live);
                let mut buf = Vec::new();
                fused_recal_stream = Some(bmb_bqsr::open_recalibrated_stream_with(
                    &md_output,
                    &bqsr_opts,
                    built_tables,
                    recal_threads,
                    move |event| match event {
                        bmb_bqsr::RecalEvent::Header(header) => {
                            buf.clear();
                            header.write(&mut buf)?;
                            tee.send(&mut buf)
                        }
                        bmb_bqsr::RecalEvent::Batch(batch) => {
                            buf.clear();
                            for i in 0..batch.len() {
                                let rec = batch.record(i);
                                buf.extend_from_slice(&(rec.len() as i32).to_le_bytes());
                                buf.extend_from_slice(rec);
                            }
                            tee.send(&mut buf)
                        }
                        bmb_bqsr::RecalEvent::Eof => tee.finish(),
                    },
                )?);
            } else {
                fused_recal_stream = Some(bmb_bqsr::open_recalibrated_stream(
                    &md_output,
                    &bqsr_opts,
                    built_tables,
                    recal_threads,
                )?);
            }
            None
        }
        None => std::thread::scope(|scope| -> io::Result<_> {
            // A run resumed at BQSR regenerates an incomplete md.cram from
            // the md stream, alongside BQSR (markdup's own pass wrote it
            // otherwise).
            if from == Resume::Bqsr && md_id.is_none() {
                return Err(other(format!(
                    "no complete md stream to resume BQSR from ({} or its spill file)",
                    md_output.display()
                )));
            }
            let md_source = md_source.as_deref().unwrap_or("-");
            let md_cram = cram_fasta
                .filter(|_| {
                    from == Resume::Bqsr && !cram_complete(outdir, prefix, "md", Some(md_source))
                })
                .map(|fasta| {
                    let md_output = &md_output;
                    scope.spawn(move || {
                        let fasta = fasta.get()?;
                        write_stream_cram(md_output, md_source, fasta, fasta_path, args, "md", threads, 1)
                    })
                });
            // recal.cram and recal QC from ApplyBQSR's output as it is written.
            let recal_source = recal_gen.as_deref().unwrap_or("-");
            let mut consumers: Vec<_> = cram_fasta
                .map(|fasta| cram_consumer(fasta, fasta_path, args, "recal", threads, recal_source, n_groups))
                .into_iter()
                .collect();
            if let Some(qc) = recal_qc.clone() {
                consumers.extend(bam_qc_consumers(qc, cram_fasta));
            }
            // BQSR's input is our own md stream: it must be complete.
            bmb_io::bamstream::check_complete(&md_output)?;
            let applied = tee_stage(scope, consumers, |tee| match built_tables {
                Some(built) => {
                    bmb_bqsr::apply_streaming_with(&bqsr_opts, built, |s| tee.send(s))
                }
                None => bmb_bqsr::run_streaming_with(&bqsr_opts, |s| tee.send(s)),
            });
            let md_cram = md_cram.map(|h| join_scoped(h, "md.cram writer"));
            applied?;
            md_cram.transpose()?;
            record_stream("recal", &recal_bam, recal_source, Some(md_source))?;
            Ok(None)
        })?,
        Some(md_set) if vcf_only => Some(if let Some(qc) = &md_qc {
            std::thread::scope(|scope| -> io::Result<RecordSet> {
                let stats = scope.spawn(|| qc.run_samtools_on_set(md_set, None));
                let mosdepth = scope.spawn(|| qc.run_mosdepth_on_set(md_set));
                let recal = bmb_bqsr::run_on_set_fused(md_set, &bqsr_opts);
                let stats_res = join_scoped(stats, "md samtools stats");
                let mosdepth_res = join_scoped(mosdepth, "md mosdepth");
                let recal = recal?;
                stats_res?;
                mosdepth_res?;
                Ok(recal)
            })?
        } else {
            bmb_bqsr::run_on_set_fused(md_set, &bqsr_opts)?
        }),
        Some(md_set) if skip_md_bam => Some(bmb_bqsr::run_on_set(md_set, &bqsr_opts)?),
        Some(md_set) => Some(std::thread::scope(|scope| -> io::Result<RecordSet> {
            let writer = scope.spawn(|| match cram_fasta {
                Some(fasta) => {
                    write_set_cram(md_set, fasta.get()?, fasta_path, args, "md", threads, 1)
                }
                None => bmb_io::bamstream::write_set(md_set, &md_output, threads),
            });
            let md_stats = md_qc.as_ref().map(|qc| {
                scope.spawn(|| {
                    let fasta = cram_fasta.map(|f| f.get()).transpose()?;
                    qc.run_samtools_on_set(md_set, fasta)
                })
            });
            let md_mosdepth = md_qc
                .as_ref()
                .map(|qc| scope.spawn(|| qc.run_mosdepth_on_set(md_set)));
            let recal = bmb_bqsr::run_on_set(md_set, &bqsr_opts);
            let written = writer
                .join()
                .map_err(|_| other("markdup BAM writer thread panicked"))?;
            let stats_res = md_stats
                .map(|h| join_scoped(h, "md samtools stats"))
                .transpose();
            let mosdepth_res = md_mosdepth
                .map(|h| join_scoped(h, "md mosdepth"))
                .transpose();
            written?;
            stats_res?;
            mosdepth_res?;
            if cram_fasta.is_none() {
                record_stream("md", &md_output, md_gen.as_deref().unwrap_or("-"), None)?;
            }
            recal
        })?),
    };
    drop(md_set);
    if from <= Resume::Bqsr {
        stages.record("bqsr", started.elapsed());
    }
    // The md stream has been read for the last time in CRAM mode; an internal
    // one this run wrote goes now (md.cram is complete), halving the streams on
    // disk while HaplotypeCaller runs. In fused VCF-only mode, HaplotypeCaller
    // is still reading `md_output`, so it is removed after HaplotypeCaller.
    if cram_mode
        && let Some(generation) = md_gen.as_deref().filter(|_| internal)
    {
        remove_internal_stream(outdir, prefix, "md", &md_output, generation)?;
    }
    if skip_md_bam && md_internal && md_gen.is_some() {
        remove_if_present(&gen_path(&md_output))?;
        remove_if_present(&md_output)?;
    }
    // For timing experiments on resumed whole-genome runs.
    if args.stop_after_bqsr || std::env::var("BMB_STOP_AFTER").is_ok_and(|s| s == "bqsr") {
        drop(fused_recal_stream);
        drop(fused_recal_qc);
        if !vcf_only
            && let Some(recal_set) = &recal_set
        {
            match cram_fasta {
                Some(fasta) => {
                    write_set_cram(
                        recal_set,
                        fasta.get()?,
                        fasta_path,
                        args,
                        "recal",
                        threads,
                        n_groups,
                    )?;
                }
                None => {
                    bmb_io::bamstream::write_set(recal_set, &recal_bam, threads)?;
                    let generation = recal_gen.as_deref().unwrap_or("-");
                    record_stream("recal", &recal_bam, generation, md_gen.as_deref())?;
                }
            }
        }
        stages.begin("timings");
        return write_timings(&args.outdir, stages.rows(), total_started.elapsed());
    }

    let started = Instant::now();
    stages.begin("haplotypecaller");
    let gvcf_text = match (&recal_set, fused_recal_stream) {
        (None, Some(recal_stream)) => {
            let called = call_variants(
                HcInput::Stream {
                    stream: recal_stream,
                    drain_to_eof: fused_recal_qc.is_some(),
                },
                &group_paths,
                fasta_path,
                dbsnp_path,
                &vcf,
                threads,
                if args.emit_gvcf {
                    CallOutput::JointGvcf
                } else {
                    CallOutput::Vcf
                },
            );
            let qc_res = fused_recal_qc.take().map(LiveTee::finish).transpose();
            match (called, qc_res) {
                (Ok(v), Ok(_)) => v,
                (Ok(_), Err(e)) => return Err(e),
                (Err(e), Ok(_)) => return Err(e),
                (Err(hc_err), Err(qc_err)) => {
                    if hc_err.to_string().contains(CONSUMER_STOPPED) {
                        return Err(qc_err);
                    }
                    return Err(hc_err);
                }
            }
        }
        (None, None) => std::thread::scope(|scope| -> io::Result<Option<String>> {
            // A run resumed at HaplotypeCaller regenerates an incomplete
            // recal.cram from the recal stream, alongside it (ApplyBQSR's
            // own pass wrote it otherwise).
            // Recorded ([`check_hc_resume`]) on a resume at HaplotypeCaller.
            let source = recal_id.as_ref().and_then(|i| i.generation.as_deref()).unwrap_or("-");
            let need = from == Resume::Hc && !cram_complete(outdir, prefix, "recal", Some(source));
            let cram = cram_fasta.filter(|_| need).map(|fasta| {
                let recal_bam = &recal_bam;
                scope.spawn(move || {
                    let fasta = fasta.get()?;
                    write_stream_cram(recal_bam, source, fasta, fasta_path, args, "recal", threads, n_groups)
                })
            });
            // Our own recal stream: it must be complete.
            bmb_io::bamstream::check_complete(&recal_bam)?;
            let called = call_variants(
                HcInput::File(&recal_bam),
                &group_paths,
                fasta_path,
                dbsnp_path,
                &vcf,
                threads,
                if args.emit_gvcf { CallOutput::JointGvcf } else { CallOutput::Vcf },
            );
            if let Some(cram) = cram {
                join_scoped(cram, "recal.cram writer")?;
            }
            called
        })?,
        (Some(recal_set), _) if vcf_only => {
            if let Some(qc) = &recal_qc {
                std::thread::scope(|scope| -> io::Result<Option<String>> {
                    let stats = scope.spawn(|| qc.run_samtools_on_set(recal_set, None));
                    let mosdepth = scope.spawn(|| qc.run_mosdepth_on_set(recal_set));
                    let called = call_variants(
                        HcInput::Set(recal_set),
                        &group_paths,
                        fasta_path,
                        dbsnp_path,
                        &vcf,
                        threads,
                        if args.emit_gvcf {
                            CallOutput::JointGvcf
                        } else {
                            CallOutput::Vcf
                        },
                    );
                    let stats_res = join_scoped(stats, "recal samtools stats");
                    let mosdepth_res = join_scoped(mosdepth, "recal mosdepth");
                    let called = called?;
                    stats_res?;
                    mosdepth_res?;
                    Ok(called)
                })?
            } else {
                call_variants(
                    HcInput::Set(recal_set),
                    &group_paths,
                    fasta_path,
                    dbsnp_path,
                    &vcf,
                    threads,
                    if args.emit_gvcf {
                        CallOutput::JointGvcf
                    } else {
                        CallOutput::Vcf
                    },
                )?
            }
        }
        (Some(recal_set), _) => std::thread::scope(|scope| -> io::Result<Option<String>> {
            let writer = scope.spawn(|| match cram_fasta {
                Some(fasta) => {
                    write_set_cram(recal_set, fasta.get()?, fasta_path, args, "recal", threads, n_groups)
                }
                None => bmb_io::bamstream::write_set(recal_set, &recal_bam, threads),
            });
            let recal_stats = recal_qc.as_ref().map(|qc| {
                scope.spawn(|| {
                    let fasta = cram_fasta.map(|f| f.get()).transpose()?;
                    qc.run_samtools_on_set(recal_set, fasta)
                })
            });
            let recal_mosdepth = recal_qc
                .as_ref()
                .map(|qc| scope.spawn(|| qc.run_mosdepth_on_set(recal_set)));
            let called = call_variants(
                HcInput::Set(recal_set),
                &group_paths,
                fasta_path,
                dbsnp_path,
                &vcf,
                threads,
                if args.emit_gvcf { CallOutput::JointGvcf } else { CallOutput::Vcf },
            );
            let written = writer
                .join()
                .map_err(|_| other("recalibrated BAM writer thread panicked"))?;
            let stats_res = recal_stats
                .map(|h| join_scoped(h, "recal samtools stats"))
                .transpose();
            let mosdepth_res = recal_mosdepth
                .map(|h| join_scoped(h, "recal mosdepth"))
                .transpose();
            written?;
            stats_res?;
            mosdepth_res?;
            if cram_fasta.is_none() {
                let generation = recal_gen.as_deref().unwrap_or("-");
                record_stream("recal", &recal_bam, generation, md_gen.as_deref())?;
            }
            called
        })?,
    };
    drop(recal_set);
    stages.record("haplotypecaller", started.elapsed());

    // In fused VCF-only mode, HaplotypeCaller has finished consuming the
    // internal `md.nspill` stream: remove it now.
    if vcf_only && internal && md_gen.is_some() {
        remove_if_present(&gen_path(&md_output))?;
        remove_if_present(&md_output)?;
    }

    // sarek --joint_germline: GenotypeGVCFs on the one-sample gVCF.
    if let Some(text) = gvcf_text {
        stages.begin("joint");
        let started = Instant::now();
        let dir = args.outdir.join("joint_variant_calling");
        std::fs::create_dir_all(&dir)?;
        let file = File::create(dir.join("joint_germline.vcf.gz"))?;
        let mut w = ParallelBgzfWriter::new(file, threads);
        let n = bmb_joint::genotype_gvcf_text(&text, Some(dbsnp_path), threads, &mut w)?;
        w.finish()?.flush()?;
        eprintln!("joint genotyping: {n} records");
        stages.record("joint", started.elapsed());
    }
    // The recal stream has been read for the last time. Streams a resumed
    // run was handed are kept (as with spill files).
    if cram_mode
        && let Some(generation) = recal_gen.as_deref().filter(|_| internal)
    {
        remove_internal_stream(outdir, prefix, "recal", &recal_bam, generation)?;
    }
    if let Some(pending) = pending_reports {
        stages.begin("reports");
        let started = Instant::now();
        // In GVCF mode sarek publishes no bcftools or vcftools reports for the sample.
        let vcf = (!args.emit_gvcf).then_some(vcf.as_path());
        crate::reports::finish(pending, args, vcf)?;
        stages.record("reports", started.elapsed());
    }
    stages.begin("timings");
    write_timings(&args.outdir, stages.rows(), total_started.elapsed())
}

/// Remove an internal stream (a spill file nothing publishes, of
/// `generation`) and its `.gen` once the `kind` CRAM made from it and its
/// `.crai` are complete and durable; if the CRAM is not complete, or was
/// made from another stream, keep it (to regenerate the CRAM from).
fn remove_internal_stream(
    outdir: &Path,
    prefix: &str,
    kind: &str,
    stream: &Path,
    generation: &str,
) -> io::Result<()> {
    if !cram_complete(outdir, prefix, kind, Some(generation)) {
        eprintln!("keeping {}: {kind}.cram is not complete", stream.display());
        return Ok(());
    }
    // The CRAM, .crai and their directories are durable before the stream goes.
    let cram = sarek_cram_path(outdir, prefix, kind);
    File::open(&cram)?.sync_all()?;
    File::open(crai_path(&cram))?.sync_all()?;
    sync_dirs(cram.parent().unwrap(), outdir)?;
    remove_if_present(&gen_path(stream))?;
    match std::fs::remove_file(stream) {
        Ok(()) => eprintln!(
            "removed {} (internal stream, {kind}.cram complete; --keep-bams keeps BAMs instead)",
            stream.display()
        ),
        Err(e) if e.kind() == io::ErrorKind::NotFound => {}
        Err(e) => return Err(e),
    }
    Ok(())
}

#[cfg(test)]
mod cram_output_tests {
    use super::*;

    #[test]
    fn spill_reaper_waits_for_every_reader() {
        let dir = std::env::temp_dir().join(format!("bmb-reaper-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let files: Vec<[PathBuf; 2]> = (0..2).map(|c| bmb_prep::spill_paths(&dir, c)).collect();
        let touch = || {
            for path in files.iter().flatten() {
                std::fs::write(path, b"@r\nA\n+\nF\n").unwrap();
            }
        };
        let left = |c: usize| files[c].iter().filter(|p| p.exists()).count();

        // With gated chunk FASTQs, a chunk goes only when aligned and
        // compressed, in either order.
        touch();
        let reaper = SpillReaper::new(files.clone(), true);
        reaper.mark(0, SpillReaper::ALIGNED);
        assert_eq!(left(0), 2);
        reaper.mark(0, SpillReaper::COMPRESSED);
        assert_eq!((left(0), left(1)), (0, 2));
        reaper.mark(1, SpillReaper::COMPRESSED);
        assert_eq!(left(1), 2);
        reaper.mark(1, SpillReaper::ALIGNED);
        assert_eq!(left(1), 0);
        // A repeated mark, with the files already gone, is harmless.
        reaper.mark(1, SpillReaper::ALIGNED);

        // Without them, alignment alone releases a chunk.
        touch();
        let reaper = SpillReaper::new(files.clone(), false);
        reaper.mark(1, SpillReaper::ALIGNED);
        assert_eq!((left(0), left(1)), (2, 0));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    fn tiny_fasta(dir: &Path) -> (PathBuf, Fasta, bmb_io::bam::Header) {
        let fa = dir.join("ref.fa");
        std::fs::write(&fa, ">c1\nACGTACGTAC\n").unwrap();
        std::fs::write(dir.join("ref.fa.fai"), "c1\t10\t4\t10\t11\n").unwrap();
        let fasta = Fasta::load(&fa, 1).unwrap();
        let header = bmb_io::bam::Header {
            text: b"@HD\tVN:1.6\n@SQ\tSN:c1\tLN:10\n".to_vec(),
            refs: vec![bmb_io::bam::Reference {
                name: b"c1".to_vec(),
                len: 10,
            }],
        };
        (fa, fasta, header)
    }

    fn scratch(tag: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("bmb-cram-out-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn failed_cram_write_leaves_nothing_complete() {
        let dir = scratch("fail");
        let (fa, fasta, header) = tiny_fasta(&dir);
        // A complete pair from an earlier run, then a failing rewrite.
        write_sarek_cram(&header, &fasta, &fa, &dir, "s", "md", 1, "-", 1, |_| Ok(())).unwrap();
        assert!(cram_complete(&dir, "s", "md", None));
        let err = write_sarek_cram(&header, &fasta, &fa, &dir, "s", "md", 1, "-", 1, |_| {
            Err(io::Error::other("feed failed"))
        });
        assert!(err.is_err());
        assert!(!cram_complete(&dir, "s", "md", None), "a failed rewrite must not look complete");
        // A successful write leaves no temporary files behind.
        write_sarek_cram(&header, &fasta, &fa, &dir, "s", "md", 1, "-", 1, |_| Ok(())).unwrap();
        assert!(cram_complete(&dir, "s", "md", None));
        let cram = sarek_cram_path(&dir, "s", "md");
        assert!(!with_suffix(&cram, ".tmp").exists());
        assert!(!with_suffix(&done_path(&cram), ".tmp").exists());
        assert!(!with_suffix(&crai_path(&cram), ".tmp").exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn completion_marker_must_match_both_files() {
        let dir = scratch("marker");
        let (fa, fasta, header) = tiny_fasta(&dir);
        write_sarek_cram(&header, &fasta, &fa, &dir, "s", "md", 1, "-", 1, |_| Ok(())).unwrap();
        let cram = sarek_cram_path(&dir, "s", "md");
        let crai = crai_path(&cram);
        assert!(cram_complete(&dir, "s", "md", None));
        let text = std::fs::read_to_string(done_path(&cram)).unwrap();
        let m = DoneMarker::parse(&text).unwrap();
        assert_eq!(m.text(), text);
        assert_eq!(m.cram, file_crc(&cram).unwrap());
        // Truncated CRAM.
        let full = std::fs::read(&cram).unwrap();
        std::fs::write(&cram, &full[..full.len() - 1]).unwrap();
        assert!(!cram_complete(&dir, "s", "md", None), "truncated CRAM accepted");
        std::fs::write(&cram, &full).unwrap();
        assert!(cram_complete(&dir, "s", "md", None));
        // A stale .crai of the same size.
        let idx = std::fs::read(&crai).unwrap();
        let mut stale = idx.clone();
        *stale.last_mut().unwrap() ^= 1;
        std::fs::write(&crai, &stale).unwrap();
        assert!(!cram_complete(&dir, "s", "md", None), "stale .crai accepted");
        std::fs::write(&crai, &idx).unwrap();
        // No marker, or a garbled one.
        std::fs::write(done_path(&cram), "bmb-cram-done 1\n").unwrap();
        assert!(!cram_complete(&dir, "s", "md", None));
        std::fs::remove_file(done_path(&cram)).unwrap();
        assert!(!cram_complete(&dir, "s", "md", None));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn create_dir_all_synced_creates_nested_dirs() {
        let dir = scratch("mkdir");
        let deep = dir.join("a/b/c");
        create_dir_all_synced(&deep).unwrap();
        assert!(deep.is_dir());
        create_dir_all_synced(&deep).unwrap(); // already there
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn internal_stream_removed_only_after_its_cram() {
        let dir = scratch("rm");
        let (fa, fasta, header) = tiny_fasta(&dir);
        let md = stream_path(&dir, "s", "md", true);
        let recal = stream_path(&dir, "s", "recal", true);
        assert_eq!(md, dir.join("s.md.nspill"));
        for f in [&md, &recal] {
            write_stream(f, &header);
            write_stream_id(f, "g1", None, None).unwrap();
        }
        write_sarek_cram(&header, &fasta, &fa, &dir, "s", "md", 1, "g1", 1, |_| Ok(())).unwrap();
        remove_internal_stream(&dir, "s", "recal", &recal, "g1").unwrap();
        assert!(recal.exists(), "recal.cram missing: its stream must stay");
        remove_internal_stream(&dir, "s", "md", &md, "g1").unwrap();
        assert!(!md.exists() && !gen_path(&md).exists());
        // An incomplete CRAM (no marker) keeps its stream.
        write_sarek_cram(&header, &fasta, &fa, &dir, "s", "recal", 1, "g1", 1, |_| Ok(())).unwrap();
        std::fs::remove_file(done_path(&sarek_cram_path(&dir, "s", "recal"))).unwrap();
        remove_internal_stream(&dir, "s", "recal", &recal, "g1").unwrap();
        assert!(recal.exists());
        // So does a CRAM made from another stream.
        write_sarek_cram(&header, &fasta, &fa, &dir, "s", "recal", 1, "g0", 1, |_| Ok(())).unwrap();
        remove_internal_stream(&dir, "s", "recal", &recal, "g1").unwrap();
        assert!(recal.exists());
        write_sarek_cram(&header, &fasta, &fa, &dir, "s", "recal", 1, "g1", 1, |_| Ok(())).unwrap();
        remove_internal_stream(&dir, "s", "recal", &recal, "g1").unwrap();
        assert!(!recal.exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// A complete stream (header only) at `path`, BAM or spill by extension.
    fn write_stream(path: &Path, header: &bmb_io::bam::Header) {
        let mut w = bmb_io::bamstream::StreamWriter::create(path, 1).unwrap();
        header.write(&mut w).unwrap();
        w.finish().unwrap();
    }

    /// Resume picks a complete stream, by recorded generation; a BAM cut
    /// at a block boundary (no EOF marker), or one whose `.gen` belongs to
    /// another file, is not complete.
    #[test]
    fn resume_takes_the_latest_complete_stream() {
        let dir = scratch("find");
        let (_, _, header) = tiny_fasta(&dir);
        let bam = stream_path(&dir, "s", "md", false);
        let spill = stream_path(&dir, "s", "md", true);
        let (path, id) = find_stream(&dir, "s", "md");
        assert_eq!((path, id), (bam.clone(), None), "neither: the BAM's path");
        write_stream(&spill, &header);
        write_stream_id(&spill, &new_generation(), None, None).unwrap();
        write_stream(&bam, &header);
        let older = new_generation();
        let newer = new_generation();
        write_stream_id(&bam, &older, None, None).unwrap();
        write_stream_id(&spill, &newer, None, None).unwrap();
        assert_eq!(find_stream(&dir, "s", "md").0, spill, "the later generation");
        write_stream_id(&bam, &new_generation(), None, None).unwrap();
        assert_eq!(find_stream(&dir, "s", "md").0, bam);
        // The BAM cut before its EOF marker: a complete-looking stream
        // that would read cleanly, but is not taken.
        let full = std::fs::read(&bam).unwrap();
        std::fs::write(&bam, &full[..full.len() - 28]).unwrap();
        assert!(stream_id(&bam).is_none());
        assert_eq!(find_stream(&dir, "s", "md").0, spill);
        // A `.gen` for another file (size differs) is not this file's.
        std::fs::write(&bam, &full).unwrap();
        let mut longer = full.clone();
        longer.extend_from_slice(&bmb_io::bgzf::EOF_BLOCK);
        std::fs::write(&bam, &longer).unwrap();
        let id = stream_id(&bam).unwrap();
        assert_eq!(id.generation, None, "a .gen for another file is not this file's");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// The reviewer's case: run A publishes md.cram from its md stream, run
    /// B rewrites the stream; A's CRAM must not count as complete for B's.
    #[test]
    fn cram_marker_is_bound_to_its_source_stream() {
        let dir = scratch("bound");
        let (fa, fasta, header) = tiny_fasta(&dir);
        let md = stream_path(&dir, "s", "md", false);
        write_stream(&md, &header);
        let a = new_generation();
        write_stream_id(&md, &a, None, None).unwrap();
        write_sarek_cram(&header, &fasta, &fa, &dir, "s", "md", 1, &a, 1, |_| Ok(())).unwrap();
        assert!(cram_complete(&dir, "s", "md", Some(&a)));
        // Run B rewrites md (BAM mode: no CRAM written).
        begin_stream_rewrite(&dir, "s", "md").unwrap();
        assert!(!cram_complete(&dir, "s", "md", None), "rewrite drops the marker");
        write_stream(&md, &header);
        let b = new_generation();
        write_stream_id(&md, &b, None, None).unwrap();
        // Even with A's marker back, it names A's stream, not B's.
        write_sarek_cram(&header, &fasta, &fa, &dir, "s", "md", 1, &a, 1, |_| Ok(())).unwrap();
        let (_, id) = find_stream(&dir, "s", "md");
        assert_eq!(id.as_ref().unwrap().generation.as_ref(), Some(&b));
        assert!(!cram_complete(&dir, "s", "md", Some(&b)));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// The reviewer's case: run A leaves md and recal; run B rewrites md and
    /// stops before recal. Resuming at HaplotypeCaller must not publish A's
    /// recal beside B's md, whether B recorded its md or stopped before.
    #[test]
    fn hc_resume_refuses_recal_not_made_from_md() {
        let dir = scratch("parent");
        let (_, _, header) = tiny_fasta(&dir);
        let md = stream_path(&dir, "s", "md", false);
        let recal = stream_path(&dir, "s", "recal", false);
        let digest = |s: &str| crate::verify::sha256_hex(s.as_bytes());
        let inputs = RecalInputs {
            targets: digest("targets"),
            reference: digest("reference"),
            known_sites: digest("known sites"),
        };
        let a = new_generation();
        write_stream(&md, &header);
        write_stream_id(&md, &a, None, None).unwrap();
        write_stream(&recal, &header);
        write_stream_id(&recal, &new_generation(), Some(&a), Some(&inputs)).unwrap();
        let ids = || (find_stream(&dir, "s", "md").1, find_stream(&dir, "s", "recal").1);
        let (m, r) = ids();
        assert_eq!(check_hc_resume(&md, m.as_ref(), &recal, r.as_ref(), &inputs).unwrap(), a);
        // The same streams, for a run with another input of each kind.
        for (other, expected) in [
            (RecalInputs { targets: digest("x"), ..inputs.clone() }, "different --targets"),
            (RecalInputs { reference: digest("x"), ..inputs.clone() }, "another --reference"),
            (RecalInputs { known_sites: digest("x"), ..inputs.clone() }, "different --known-sites"),
        ] {
            let e = check_hc_resume(&md, m.as_ref(), &recal, r.as_ref(), &other).unwrap_err();
            assert!(e.to_string().contains(expected), "{e}");
        }
        // A record from before bmb kept the inputs: refused, not assumed equal.
        let recorded = std::fs::read_to_string(gen_path(&recal)).unwrap();
        let older: String = recorded.lines().take(4).map(|l| format!("{l}\n")).collect();
        std::fs::write(gen_path(&recal), older).unwrap();
        let (m, r) = ids();
        assert!(r.as_ref().unwrap().generation.is_some());
        let e = check_hc_resume(&md, m.as_ref(), &recal, r.as_ref(), &inputs).unwrap_err();
        assert!(e.to_string().contains("older bmb"), "{e}");
        std::fs::write(gen_path(&recal), recorded).unwrap();
        // B's md takes the name: its writer drops A's record first, so
        // until B records it, md is unrecorded (not A's).
        write_stream(&md, &header);
        assert!(!gen_path(&md).exists());
        let (m, r) = ids();
        assert_eq!(m.as_ref().unwrap().generation, None);
        assert!(check_hc_resume(&md, m.as_ref(), &recal, r.as_ref(), &inputs).is_err());
        // B recorded its md: still not recal's parent.
        write_stream_id(&md, &new_generation(), None, None).unwrap();
        let (m, r) = ids();
        assert!(check_hc_resume(&md, m.as_ref(), &recal, r.as_ref(), &inputs).is_err());
        // An unrecorded recal is never an HC input, md or not.
        std::fs::remove_file(gen_path(&recal)).unwrap();
        std::fs::remove_file(&md).unwrap();
        let (m, r) = ids();
        assert!(m.is_none());
        assert!(check_hc_resume(&md, m.as_ref(), &recal, r.as_ref(), &inputs).is_err());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// A rewrite keeps the other format's copy until the new stream is
    /// complete and recorded; until then resume still finds the old one.
    #[test]
    fn alternate_copy_retired_only_after_the_new_stream() {
        let dir = scratch("alt");
        let (_, _, header) = tiny_fasta(&dir);
        let bam = stream_path(&dir, "s", "md", false);
        let spill = stream_path(&dir, "s", "md", true);
        write_stream(&bam, &header);
        let old = new_generation();
        write_stream_id(&bam, &old, None, None).unwrap();
        // The rewrite (as spill) starts, and is cut short: nothing under
        // the spill name, and the BAM is still there and found.
        begin_stream_rewrite(&dir, "s", "md").unwrap();
        {
            let mut w = bmb_io::bamstream::StreamWriter::create(&spill, 1).unwrap();
            header.write(&mut w).unwrap();
            // dropped unfinished
        }
        assert!(!spill.exists());
        assert!(bam.exists());
        assert_eq!(find_stream(&dir, "s", "md").0, bam);
        // Finished and recorded: the BAM goes.
        write_stream(&spill, &header);
        write_stream_id(&spill, &new_generation(), None, None).unwrap();
        retire_alternate(&spill, &bam).unwrap();
        assert!(!bam.exists() && !gen_path(&bam).exists());
        assert_eq!(find_stream(&dir, "s", "md").0, spill);
        std::fs::remove_dir_all(&dir).unwrap();
    }
    #[test]
    fn indexed_markdup_tee_matches_bam() {
        use bmb_io::bam::{BinRule, Record, Reference, Value, write_raw_record};
        use bmb_io::bamstream::StreamWriter;

        // markdup rewrites 65,536 records per batch. Include a short tail
        // and also exercise closing the tee immediately after the header.
        for count in [3 * (1 << 16) + 17, 0] {
            let dir = scratch(&format!("indexed-tee-{count}"));
            let mut args = identity_tests::args(&dir, &[], 0);
            args.outdir = dir.clone();
            let threads = 2;
            let fa = dir.join("ref.fa");
            let len = count + 4;
            std::fs::write(&fa, format!(">c1\n{}\n", "A".repeat(len))).unwrap();
            std::fs::write(
                dir.join("ref.fa.fai"),
                format!("c1\t{len}\t4\t{len}\t{}\n", len + 1),
            )
            .unwrap();
            std::fs::write(&args.targets, format!("c1\t0\t{len}\n")).unwrap();
            let header = bmb_io::bam::Header {
                text: format!(
                    "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:{len}\n@RG\tID:rg1\tSM:s\n"
                )
                .into_bytes(),
                refs: vec![Reference {
                    name: b"c1".to_vec(),
                    len: len as u32,
                }],
            };
            let input = dir.join("input.bam");
            let mut writer = StreamWriter::create(&input, threads).unwrap();
            header.write(&mut writer).unwrap();
            let mut record = Record {
                ref_id: 0,
                pos: 0,
                mapq: 60,
                flag: 0,
                next_ref_id: -1,
                next_pos: -1,
                tlen: 0,
                read_name: Vec::new(),
                cigar: vec![4 << 4],
                seq: b"ACAA".to_vec(),
                qual: vec![30; 4],
                tags: vec![(*b"RG", Value::String(b"rg1".to_vec()))],
            };
            let mut raw = Vec::new();
            for i in 0..count {
                // Each batch has reads eligible for BQSR. The last read
                // duplicates the previous one, exercising flag rewriting.
                record.pos = i.min(count.saturating_sub(2)) as i32;
                record.read_name = format!("read{i}").into_bytes();
                raw.clear();
                record.encode(BinRule::Htsjdk, &mut raw).unwrap();
                write_raw_record(&mut writer, &raw).unwrap();
            }
            writer.finish().unwrap();

            let md = bmb_markdup::Options {
                inputs: vec![input],
                output: stream_path(&dir, &args.prefix, "md", false),
                metrics: dir.join("md.metrics"),
                pg_version: "test".into(),
                pg_command_line: String::new(),
                threads,
            };
            let mut bqsr = bmb_bqsr::Options {
                input: md.output.clone(),
                reference: fa.clone(),
                known_sites: Vec::new(),
                intervals: args.targets.clone(),
                scatter: None,
                known_sites_cache: None,
                output_table: dir.join("indexed.table"),
                output_bam: None,
                pg_command_line: String::new(),
                threads,
            };
            let source = new_generation();
            let fasta = LazyFasta::load(&fa, threads);
            let (metrics, indexed) = std::thread::scope(|scope| {
                let cram = cram_consumer(&fasta, &fa, &args, "md", threads, &source, 1);
                mark_files_teed(scope, &md, Some(&bqsr), vec![cram])
            })
            .unwrap();
            assert!(indexed.is_some());
            assert_eq!(metrics.unpaired_read_duplicates, u64::from(count > 0));
            assert!(cram_complete(&dir, &args.prefix, "md", Some(&source)));

            let mut bam = bmb_io::spill::open_decoded(&md.output, threads).unwrap();
            let header = bmb_io::bam::Header::read(&mut bam).unwrap();
            let mut stream = Vec::new();
            io::Read::read_to_end(&mut bam, &mut stream).unwrap();
            let indexed = std::fs::read(&bqsr.output_table).unwrap();
            bqsr.output_table = dir.join("scanned.table");
            let mut scanned = bmb_bqsr::TableBuilder::new(&header, &bqsr).unwrap();
            scanned.add_stream(&stream).unwrap();
            assert_eq!(scanned.records(), count);
            scanned.finish().unwrap();
            assert_eq!(indexed, std::fs::read(&bqsr.output_table).unwrap());

            // Match the BAM's absent MD and NM tags by disabling their
            // synthesis when decoding CRAM. Compare records in file order.
            let view = |path: &Path| {
                std::process::Command::new("samtools")
                    .args(["view", "--input-fmt-option", "decode_md=0", "-T"])
                    .arg(&fa)
                    .arg(path)
                    .output()
            };
            let cram = sarek_cram_path(&dir, &args.prefix, "md");
            match view(&cram) {
                Ok(cram) => {
                    let bam = view(&md.output).unwrap();
                    for output in [&bam, &cram] {
                        assert!(
                            output.status.success(),
                            "{}",
                            String::from_utf8_lossy(&output.stderr)
                        );
                    }
                    let bam = std::str::from_utf8(&bam.stdout).unwrap();
                    let cram = std::str::from_utf8(&cram.stdout).unwrap();
                    assert_eq!(cram.lines().count(), count);
                    assert_eq!(bam.lines().count(), count);
                    for (i, (actual, expected)) in cram.lines().zip(bam.lines()).enumerate() {
                        assert_eq!(actual, expected, "record {i}");
                    }
                }
                Err(error) if error.kind() == io::ErrorKind::NotFound => {
                    eprintln!("skipping CRAM decode check: samtools unavailable");
                }
                Err(error) => panic!("could not run samtools: {error}"),
            }
            std::fs::remove_dir_all(&dir).unwrap();
        }
    }

    /// A tee'd stream reaches every consumer whole, and the CRAM encoded
    /// from it equals one encoded from the same records directly.
    #[test]
    fn teed_stream_reaches_every_consumer() {
        let dir = scratch("tee");
        let (fa, fasta, header) = tiny_fasta(&dir);
        let mut records = Vec::new();
        // Unmapped, unplaced, no sequence: name `NNNN\0`.
        for i in 0..3000u32 {
            let mut raw = vec![0u8; 32];
            for at in [0, 4, 20, 24] {
                raw[at..at + 4].copy_from_slice(&(-1i32).to_le_bytes());
            }
            raw[8] = 5;
            raw[14..16].copy_from_slice(&4u16.to_le_bytes()); // flag: unmapped
            raw.extend_from_slice(format!("{i:04}\0").as_bytes());
            records.push(raw);
        }
        let rec_len = 4 + records[0].len();
        let mut head = Vec::new();
        header.write(&mut head).unwrap();
        let total: Vec<u8> = records
            .iter()
            .flat_map(|r| {
                (r.len() as i32)
                    .to_le_bytes()
                    .into_iter()
                    .chain(r.iter().copied())
            })
            .collect();
        let seen = std::sync::Mutex::new(Vec::new());
        std::thread::scope(|scope| {
            let echo: Consumer = Box::new(|rx, spare| {
                let mut r = ChunkReader::new(rx, spare);
                let mut all = Vec::new();
                io::Read::read_to_end(&mut r, &mut all)?;
                *seen.lock().unwrap() = all;
                Ok(())
            });
            tee_stage(scope, vec![("echo", echo)], |tee| {
                tee.send(&mut head.clone())?;
                for chunk in total.chunks(1000) {
                    tee.send(&mut chunk.to_vec())?;
                }
                Ok(())
            })
            .unwrap();
        });
        let mut want = head.clone();
        want.extend_from_slice(&total);
        assert_eq!(*seen.lock().unwrap(), want);

        // A producer that fails mid-stream leaves no complete CRAM.
        let r = std::thread::scope(|scope| {
            let consume: Consumer = Box::new(|rx, spare| {
                let mut r = ChunkReader::new(rx, spare);
                let h = bmb_io::bam::Header::read(&mut r)?;
                let mut rec = Vec::new();
                write_sarek_cram(&h, &fasta, &fa, &dir, "s", "md", 1, "-", 1, |sink| {
                    while bmb_io::bam::read_raw_record(&mut r, &mut rec)? {
                        sink.push(&rec)?;
                    }
                    Ok(())
                })
            });
            tee_stage(scope, vec![("md.cram writer", consume)], |tee| {
                tee.send(&mut head.clone())?;
                tee.send(&mut total[..total.len() / 2 / rec_len * rec_len].to_vec())?;
                Err::<(), _>(other("markdup failed"))
            })
        });
        assert_eq!(r.unwrap_err().to_string(), "markdup failed");
        assert!(!cram_complete(&dir, "s", "md", None));
        std::fs::remove_dir_all(&dir).unwrap();
    }
}

#[cfg(test)]
pub(crate) mod identity_tests {
    use super::*;

    pub(super) fn scratch(tag: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("bmb-ident-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    /// Arguments for a run in `<dir>/out` with one empty FASTQ pair per
    /// lane (no flowcell in the read names).
    pub(crate) fn args(dir: &Path, lanes: &[&str], pairs: usize) -> Args {
        let fastq = |i: usize, r: u8| {
            let p = dir.join(format!("in{i}_{r}.fastq.gz"));
            std::fs::write(&p, b"").unwrap();
            p
        };
        Args {
            bwa_mismatch_penalty: Default::default(),
            fastq1: (0..pairs).map(|i| fastq(i, 1)).collect(),
            fastq2: (0..pairs).map(|i| fastq(i, 2)).collect(),
            lanes: lanes.iter().map(|l| l.to_string()).collect(),
            reference: dir.join("ref"),
            bwa_index: None,
            targets: dir.join("targets.bed"),
            stop_after_bqsr: false,
            outdir: dir.join("out"),
            dbsnp: None,
            known_sites: Vec::new(),
            known_sites_cache: None,
            dense_sa_cache: dir.join("sa.nsa"),
            dense_sa_interval: 4,
            scatter_order: None,
            read_group_ds: Some("/ref.fa".to_owned()),
            sample: "PAT_SMP".to_owned(),
            prefix: "SMP".to_owned(),
            threads: 1,
            write_intermediates: false,
            spill_prep: false,
            save_mapped: true,
            alignments: Alignments::Bam,
            keep_bams: false,
            emit_gvcf: false,
            reports: false,
            wes: false,
            reference_arch: None,
            resume_from: None,
        }
    }

    #[test]
    fn identifiers_in_use_are_accepted() {
        for v in [
            "HG002_HG002_WES",
            "HG002_WES",
            "HG002_WGS30S",
            "HCC1395BL_WES",
            "FUZZ_FUZZ_homopolymer",
            "VERIFY_SAMPLE",
            "L1",
            "L001",
            "1",
            "a.b-c+d",
        ] {
            check_identifier("--sample", v).unwrap();
        }
    }

    #[test]
    fn unsafe_identifiers_are_rejected() {
        for v in [
            "", ".", "..", "../x", "a/b", "a\\b", "-x", ".hidden", "a b", "a\tb", "a\nb",
            "a\u{7f}", "\u{e9}", "a:b", "a,b", "a*b",
        ] {
            let e = check_identifier("--prefix", v).unwrap_err();
            assert_eq!(e.kind(), io::ErrorKind::InvalidInput);
            let msg = e.to_string();
            assert!(msg.starts_with("--prefix "), "{msg}");
            assert!(msg.contains(&format!("{v:?}")), "{msg} names the value");
        }
    }

    /// A bad identity fails before the output directory exists.
    #[test]
    fn invalid_identity_is_rejected_before_outdir() {
        let dir = scratch("early");
        for (sample, prefix, flag) in [
            ("PAT_SMP", "a/b", "--prefix"),
            ("PAT\tSMP", "SMP", "--sample"),
            ("PAT_SMP", "", "--prefix"),
        ] {
            let mut a = args(&dir, &[], 1);
            a.sample = sample.to_owned();
            a.prefix = prefix.to_owned();
            let outdir = a.outdir.clone();
            let msg = run(a).unwrap_err().to_string();
            assert!(msg.starts_with(flag), "{msg}");
            assert!(!outdir.exists(), "{} was created", outdir.display());
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// The identity reaches the read group, the fastp chunk prefix and the
    /// mapped chunk names.
    #[test]
    fn identity_reaches_read_group_and_names() {
        let dir = scratch("rg");
        let a = args(&dir, &[], 1);
        let one = lanes(&a).unwrap();
        assert_eq!(one[0].rg_id, "SMP.L1");
        assert_eq!(one[0].prep_prefix, "SMP-L1");
        assert_eq!(
            read_group_line(&a, &one[0], Path::new("/unused.fa")),
            "@RG\tID:SMP.L1\tPU:L1\tSM:PAT_SMP\tLB:SMP\tDS:/ref.fa\tPL:ILLUMINA"
        );
        assert_eq!(mapped_name(&a, &one, 0, 0, false), "SMP.0001.bam");
        let a = args(&dir, &["L1", "L2"], 2);
        let two = lanes(&a).unwrap();
        assert_eq!(mapped_name(&a, &two, 1, 11, false), "SMP-L2.0012.bam");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// The default lane names and samplesheet-style ones are accepted.
    #[test]
    fn valid_lanes_are_accepted() {
        let dir = scratch("lanes-ok");
        let names = |a: &Args| lanes(a).unwrap().into_iter().map(|l| l.name).collect::<Vec<_>>();
        assert_eq!(names(&args(&dir, &[], 1)), ["L1"]);
        assert_eq!(names(&args(&dir, &[], 3)), ["L1", "L2", "L3"]);
        assert_eq!(names(&args(&dir, &["L001", "L002"], 2)), ["L001", "L002"]);
        assert_eq!(names(&args(&dir, &["1", "2", "10"], 3)), ["1", "2", "10"]);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// Repeated or unsafe lane names are refused, before any output exists.
    #[test]
    fn duplicate_or_unsafe_lanes_are_rejected() {
        let dir = scratch("lanes-bad");
        for (lanes, want) in [
            (&["L1", "L1"][..], "given twice"),
            (&["L1", "L2", "L1"][..], "given twice"),
            (&["../x"][..], "--lane \"../x\""),
            (&["a/b"][..], "--lane \"a/b\""),
            (&["a\tb"][..], "--lane \"a\\tb\""),
            (&[""][..], "--lane \"\""),
            (&["L1", ".."][..], "--lane \"..\""),
        ] {
            let a = args(&dir, lanes, lanes.len());
            let msg = lane_names(&a).unwrap_err().to_string();
            assert!(msg.contains(want), "{lanes:?}: {msg}");
            let outdir = a.outdir.clone();
            assert_eq!(run(a).unwrap_err().to_string(), msg);
            assert!(!outdir.exists(), "{lanes:?}: {} was created", outdir.display());
        }
        // Still one --lane per FASTQ pair.
        assert!(lane_names(&args(&dir, &["L1"], 2)).is_err());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// A gzip file holding `text` in one stored deflate block (enough for
    /// `bmb_io::gzip::head`, which does not check the trailer).
    fn gz_stored(path: &Path, text: &[u8]) {
        let mut gz = vec![0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0xff, 1];
        let len = text.len() as u16;
        gz.extend(len.to_le_bytes());
        gz.extend((!len).to_le_bytes());
        gz.extend(text);
        gz.extend([0; 8]);
        std::fs::write(path, gz).unwrap();
    }

    /// Distinct lane names can still give one read-group ID: `X` with
    /// flowcell `A` and `A.X` without, under prefix `A`, are both `A.A.X`.
    #[test]
    fn colliding_read_group_ids_are_rejected() {
        let dir = scratch("lanes-rg");
        let mut a = args(&dir, &["X", "A.X"], 2);
        a.prefix = "A".to_owned();
        let read = b"@M1:7:A:1:1101:1000:2000 1:N:0:1\nACGT\n+\nFFFF\n";
        gz_stored(&a.fastq1[0], read);
        gz_stored(&a.fastq2[0], read);
        assert_eq!(flowcell(&a.fastq1[0]).unwrap().as_deref(), Some("A"));
        lane_names(&a).unwrap();
        let msg = lanes(&a).err().expect("colliding read groups accepted").to_string();
        assert!(msg.contains("\"A.A.X\""), "{msg}");
        let outdir = a.outdir.clone();
        assert!(run(a).is_err());
        assert!(!outdir.exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}

#[cfg(test)]
mod chunk_set_tests {
    use super::identity_tests::{args, scratch};
    use super::*;
    use bmb_io::spill::{BAM_MANIFEST, MANIFEST};

    /// A chunk file `bytes + 1` long whose tail marks it complete.
    fn chunk(path: &Path, bytes: usize) {
        let mut data = vec![b'x'; bytes];
        if bmb_io::spill::is_spill_path(path) {
            data.extend(bmb_io::spill::FOOTER_MAGIC);
        } else {
            data.extend(bmb_io::bgzf::EOF_BLOCK);
        }
        std::fs::write(path, data).unwrap();
    }

    /// A run in `<tag dir>/out` with lanes `L2` and `L10` (filename order
    /// would put L10 first) whose chunk files and manifest are in mapped/.
    fn finished_run(tag: &str, spill: bool) -> (PathBuf, Args, Vec<Lane>, PathBuf) {
        let dir = scratch(tag);
        let a = args(&dir, &["L2", "L10"], 2);
        let lanes = lanes(&a).unwrap();
        let mapped = a.outdir.join("mapped");
        std::fs::create_dir_all(&mapped).unwrap();
        for (i, p) in chunk_paths(&a, &lanes, &mapped, spill).iter().enumerate() {
            chunk(p, 10 + i);
        }
        write_chunk_manifest(&a, &lanes, &mapped, spill).unwrap();
        (dir, a, lanes, mapped)
    }

    fn refused(a: &Args, mapped: &Path, want: &str) {
        let msg = markdup_resume_inputs(a, mapped)
            .err()
            .unwrap_or_else(|| panic!("accepted; wanted {want:?}"))
            .to_string();
        assert!(msg.contains(want), "{msg}\n  does not say {want:?}");
    }

    /// The order a fresh run feeds markdup: samplesheet lane order, then chunk.
    #[test]
    fn chunk_order_follows_the_samplesheet() {
        let lanes = ["L2".to_owned(), "L10".to_owned()];
        let names = chunk_file_names("S", &lanes, false);
        assert_eq!(names.len(), 2 * PREP_CHUNKS);
        assert_eq!(names[0], "S-L2.0001.bam");
        assert_eq!(names[PREP_CHUNKS - 1], "S-L2.0012.bam");
        assert_eq!(names[PREP_CHUNKS], "S-L10.0001.bam");
        let mut sorted = names.clone();
        sorted.sort();
        assert_ne!(names, sorted, "the test needs lanes that sort differently");
        assert_eq!(chunk_file_names("S", &lanes[..1], true)[0], "S.0001.nspill");
    }

    /// A complete set resumes in the manifest's (fresh-run) order, not in
    /// file-name order, for BAMs and for spill files; the manifest itself is
    /// not taken as an input.
    #[test]
    fn resume_returns_files_in_manifest_order() {
        for spill in [false, true] {
            let (dir, a, lanes, mapped) = finished_run(&format!("order-{spill}"), spill);
            assert!(mapped.join(manifest_name(spill)).exists());
            let got = markdup_resume_inputs(&a, &mapped).unwrap();
            assert_eq!(got, chunk_paths(&a, &lanes, &mapped, spill));
            let mut sorted = got.clone();
            sorted.sort();
            assert_ne!(got, sorted);
            // Resume scripts give one /dev/null pair and no --lane: the
            // manifest's lanes are used.
            let mut b = args(&dir, &[], 1);
            b.outdir = a.outdir.clone();
            assert_eq!(markdup_resume_inputs(&b, &mapped).unwrap(), got);
            std::fs::remove_dir_all(&dir).unwrap();
        }
    }

    /// A run directory without a manifest (one from before it was written,
    /// or a set never completed) does not resume, and says how to recover.
    #[test]
    fn missing_manifest_is_refused_with_the_way_out() {
        let (dir, a, _, mapped) = finished_run("no-manifest", false);
        std::fs::remove_file(mapped.join(BAM_MANIFEST)).unwrap();
        refused(&a, &mapped, "--resume-from align");
        refused(&a, &mapped, "--write-intermediates");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn deleted_chunk_is_refused() {
        let (dir, a, lanes, mapped) = finished_run("deleted", false);
        std::fs::remove_file(mapped.join(mapped_name(&a, &lanes, 1, 4, false))).unwrap();
        refused(&a, &mapped, "SMP-L10.0005.bam] are missing");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// `SMP-x.0001.bam` (another run's, prefix `SMP-x`) matches prefix
    /// `SMP`'s pattern: it is refused, never merged in.
    #[test]
    fn extra_chunk_from_a_colliding_prefix_is_refused() {
        let (dir, a, _, mapped) = finished_run("extra", false);
        chunk(&mapped.join("SMP-x.0001.bam"), 5);
        refused(&a, &mapped, "[SMP-x.0001.bam] are there unlisted");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn changed_chunk_is_refused() {
        let (dir, a, lanes, mapped) = finished_run("changed", false);
        chunk(&mapped.join(mapped_name(&a, &lanes, 0, 2, false)), 999);
        refused(&a, &mapped, "changed since it was written");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// A chunk without its end marker, at the size the manifest records.
    #[test]
    fn incomplete_chunk_is_refused() {
        let (dir, a, lanes, mapped) = finished_run("cut", false);
        let p = mapped.join(mapped_name(&a, &lanes, 0, 0, false));
        let len = std::fs::metadata(&p).unwrap().len() as usize;
        std::fs::write(&p, vec![b'x'; len]).unwrap();
        refused(&a, &mapped, "no BGZF EOF marker");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// A manifest listing the right files in another order (here, file-name
    /// order), or one twice, is refused.
    #[test]
    fn reordered_or_repeated_listing_is_refused() {
        let (dir, a, lanes, mapped) = finished_run("reorder", false);
        let id = set_identity(&a, &lanes);
        let mut files = chunk_paths(&a, &lanes, &mapped, false);
        files.sort();
        bmb_io::spill::write_manifest(&mapped, BAM_MANIFEST, &id, &files).unwrap();
        refused(&a, &mapped, "in markdup's order");
        let mut files = chunk_paths(&a, &lanes, &mapped, false);
        files[1] = files[0].clone();
        bmb_io::spill::write_manifest(&mapped, BAM_MANIFEST, &id, &files).unwrap();
        refused(&a, &mapped, "in markdup's order");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn identity_mismatch_is_refused() {
        let (dir, a, lanes, mapped) = finished_run("ident", false);
        let mut b = args(&dir, &["L2", "L10"], 2);
        b.outdir = a.outdir.clone();
        b.sample = "OTHER_SMP".to_owned();
        refused(&b, &mapped, "the chunk set is --sample \"PAT_SMP\"");
        // Explicit --lane names must be the recorded ones.
        let mut b = args(&dir, &["L10", "L2"], 2);
        b.outdir = a.outdir.clone();
        refused(&b, &mapped, "--lane \"L2,L10\"");
        // A set recorded under another prefix, with these file names.
        let mut id = set_identity(&a, &lanes);
        id.prefix = "SMP-x".to_owned();
        let files = chunk_paths(&a, &lanes, &mapped, false);
        bmb_io::spill::write_manifest(&mapped, BAM_MANIFEST, &id, &files).unwrap();
        refused(&a, &mapped, "the chunk set is --prefix \"SMP-x\"");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// A version-1 spill manifest (no identity) is still taken, in its own
    /// order, which must be the fresh-run order for this run's lanes.
    #[test]
    fn version_one_spill_manifest_still_resumes() {
        let (dir, a, lanes, mapped) = finished_run("v1", true);
        let files = chunk_paths(&a, &lanes, &mapped, true);
        let v1 = |files: &[PathBuf]| {
            let mut text = "bmb spill manifest 1\n".to_owned();
            for f in files {
                let n = f.file_name().unwrap().to_str().unwrap();
                text += &format!("{n}\t{}\n", std::fs::metadata(f).unwrap().len());
            }
            std::fs::write(mapped.join(MANIFEST), text).unwrap();
        };
        v1(&files);
        assert_eq!(markdup_resume_inputs(&a, &mapped).unwrap(), files);
        let mut sorted = files.clone();
        sorted.sort();
        v1(&sorted);
        refused(&a, &mapped, "in markdup's order");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn every_chunk_needs_all_twelve() {
        assert!(every_chunk(&(0..PREP_CHUNKS).collect::<Vec<_>>()));
        assert!(every_chunk(&(0..PREP_CHUNKS).rev().chain([3]).collect::<Vec<_>>()));
        assert!(!every_chunk(&[0]));
        assert!(!every_chunk(&(1..PREP_CHUNKS).collect::<Vec<_>>()));
    }

    /// `--resume-from align` that stops before rewriting any BAM (here, no
    /// index) leaves the set and its manifest as they were.
    #[test]
    fn align_only_aborted_before_aligning_keeps_the_manifest() {
        let (dir, a, lanes, mapped) = finished_run("align-abort", false);
        let missing = dir.join("no-such-index");
        assert!(align_chunks(&a, &lanes, &[0], 1, &missing, &dir.join("ref.fa"), &mut Stages::default()).is_err());
        assert!(mapped.join(BAM_MANIFEST).exists());
        markdup_resume_inputs(&a, &mapped).unwrap();
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// After re-aligning (which removed the manifest before the first BAM),
    /// a subset (`BMB_ALIGN_CHUNKS=1,7`) records no set; every chunk
    /// records the whole set, in order, which then resumes.
    #[test]
    fn only_a_complete_realignment_records_the_set() {
        let (dir, a, lanes, mapped) = finished_run("align-set", false);
        bmb_io::spill::remove_manifest(&mapped, BAM_MANIFEST).unwrap();
        record_aligned_set(&a, &lanes, &mapped, &[0, 6]).unwrap();
        assert!(!mapped.join(BAM_MANIFEST).exists());
        refused(&a, &mapped, "--resume-from align");
        let all: Vec<usize> = (0..PREP_CHUNKS).collect();
        record_aligned_set(&a, &lanes, &mapped, &all).unwrap();
        assert_eq!(
            markdup_resume_inputs(&a, &mapped).unwrap(),
            chunk_paths(&a, &lanes, &mapped, false)
        );
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// A flat FASTA `--reference` (renamed, with its `.fai`, `.dict` and BWA
    /// index beside it or under `--bwa-index`) and explicit dbSNP and known
    /// sites call the same VCF bytes as the iGenomes directory layout.
    #[test]
    fn flat_fasta_reference_matches_igenomes_layout() {
        use std::io::Read;

        let dir = std::env::temp_dir().join(format!("bmb-flat-ref-e2e-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fixture = crate::quick_fixture::generate(&dir.join("fixture")).unwrap();
        let tree = &fixture.reference;
        let bundle = tree.join("Annotation/GATKBundle");
        let dbsnp = bundle.join("dbsnp_146.hg38.vcf.gz");
        let known_sites = vec![
            dbsnp.clone(),
            bundle.join("beta/Homo_sapiens_assembly38.known_indels.vcf.gz"),
            bundle.join("Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"),
        ];

        // Flat layout: genome.fa + genome.fa.fai + genome.dict, with the
        // `.64` index beside it, and a plain-prefix copy elsewhere.
        let flat = dir.join("flat");
        let index_dir = dir.join("index");
        std::fs::create_dir_all(&flat).unwrap();
        std::fs::create_dir_all(&index_dir).unwrap();
        let fasta_dir = tree.join("Sequence/WholeGenomeFasta");
        let fa = flat.join("genome.fa");
        std::fs::copy(fasta_dir.join("Homo_sapiens_assembly38.fasta"), &fa).unwrap();
        std::fs::copy(fasta_dir.join("Homo_sapiens_assembly38.fasta.fai"), flat.join("genome.fa.fai")).unwrap();
        std::fs::copy(fasta_dir.join("Homo_sapiens_assembly38.dict"), flat.join("genome.dict")).unwrap();
        for ext in ["bwt", "sa", "ann", "amb", "pac"] {
            let src = tree.join(format!("Sequence/BWAIndex/Homo_sapiens_assembly38.fasta.64.{ext}"));
            std::fs::copy(&src, flat.join(format!("genome.fa.64.{ext}"))).unwrap();
            std::fs::copy(&src, index_dir.join(format!("other.{ext}"))).unwrap();
        }

        let make_args = |outdir: PathBuf, reference: PathBuf, bwa_index: Option<PathBuf>, explicit: bool| Args {
            bwa_mismatch_penalty: Default::default(),
            stop_after_bqsr: false,
            fastq1: vec![fixture.fastq1.clone()],
            fastq2: vec![fixture.fastq2.clone()],
            lanes: vec!["L1".to_owned()],
            reference,
            bwa_index,
            targets: fixture.targets.clone(),
            outdir,
            dbsnp: explicit.then(|| dbsnp.clone()),
            known_sites: if explicit { known_sites.clone() } else { Vec::new() },
            known_sites_cache: None,
            dense_sa_cache: dir.join("sa0.unused"),
            dense_sa_interval: 0,
            scatter_order: None,
            read_group_ds: Some(crate::quick_fixture::READ_GROUP_DS.to_owned()),
            sample: crate::quick_fixture::SAMPLE_NAME.to_owned(),
            prefix: crate::quick_fixture::PREFIX_NAME.to_owned(),
            threads: 2,
            write_intermediates: false,
            spill_prep: false,
            save_mapped: false,
            alignments: Alignments::None,
            keep_bams: false,
            emit_gvcf: false,
            reports: false,
            wes: false,
            reference_arch: None,
            resume_from: None,
        };
        let read_vcf = |outdir: &Path| -> Vec<u8> {
            let path = outdir.join(format!(
                "{}.haplotypecaller.vcf.gz",
                crate::quick_fixture::PREFIX_NAME
            ));
            let mut r = bmb_io::gzip::GzReader::open(&path).unwrap();
            let mut out = Vec::new();
            r.read_to_end(&mut out).unwrap();
            out
        };

        let flat_args = make_args(dir.join("unused"), fa.clone(), None, true);
        let (f, b, d, k) = reference_paths(&flat_args);
        assert_eq!((f, b, d, k), (fa.clone(), fa.clone(), dbsnp.clone(), known_sites.clone()));
        assert_eq!(Index::paths(&fa).unwrap()[0], flat.join("genome.fa.64.bwt"));
        let tree_args = make_args(dir.join("unused"), tree.clone(), None, false);
        assert_eq!(reference_paths(&tree_args).3, known_sites);
        let missing = make_args(dir.join("unused"), fa.clone(), None, false);
        assert_eq!(
            check_reference_layout(&missing).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );

        let runs = [
            ("igenomes-defaults", tree.clone(), None, false),
            ("igenomes-explicit", tree.clone(), None, true),
            ("flat", fa.clone(), None, true),
            ("flat-bwa-index", fa.clone(), Some(index_dir.join("other")), true),
        ];
        let mut vcfs = Vec::new();
        for (label, reference, bwa_index, explicit) in runs {
            let out = dir.join(label);
            run(make_args(out.clone(), reference, bwa_index, explicit)).unwrap();
            vcfs.push((label, read_vcf(&out)));
        }
        let (_, expected) = &vcfs[0];
        assert!(
            expected
                .split(|&b| b == b'\n')
                .any(|l| !l.is_empty() && !l.starts_with(b"#")),
            "expected at least one called variant in quick fixture"
        );
        for (label, vcf) in &vcfs[1..] {
            assert_eq!(vcf, expected, "{label} VCF must match the iGenomes VCF byte for byte");
        }

        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// End-to-end FASTQ → VCF parity across diagnostic BAM mode, default fused
    /// in-memory VCF-only mode, and default fused streamed (`--spill-prep`)
    /// VCF-only mode: identical decompressed VCF bytes, and zero intermediate
    /// alignment/metrics/table/interval files left behind in VCF-only mode.
    #[test]
    fn fused_vcf_only_matches_diagnostic_end_to_end() {
        use std::collections::BTreeSet;
        use std::io::Read;

        let dir = std::env::temp_dir().join(format!("bmb-fused-e2e-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fixture = crate::quick_fixture::generate(&dir.join("fixture")).unwrap();

        let make_args = |outdir: PathBuf, alignments: Alignments, spill_prep: bool, diag: bool| Args {
            bwa_mismatch_penalty: Default::default(),
            stop_after_bqsr: false,
            fastq1: vec![fixture.fastq1.clone()],
            fastq2: vec![fixture.fastq2.clone()],
            lanes: vec!["L1".to_owned()],
            reference: fixture.reference.clone(),
            bwa_index: None,
            targets: fixture.targets.clone(),
            outdir,
            dbsnp: None,
            known_sites: Vec::new(),
            known_sites_cache: None,
            dense_sa_cache: dir.join("sa0.unused"),
            dense_sa_interval: 0,
            scatter_order: None,
            read_group_ds: Some(crate::quick_fixture::READ_GROUP_DS.to_owned()),
            sample: crate::quick_fixture::SAMPLE_NAME.to_owned(),
            prefix: crate::quick_fixture::PREFIX_NAME.to_owned(),
            threads: 2,
            write_intermediates: diag,
            spill_prep,
            save_mapped: diag,
            alignments,
            keep_bams: false,
            emit_gvcf: false,
            reports: false,
            wes: false,
            reference_arch: None,
            resume_from: None,
        };

        let read_vcf = |outdir: &Path| -> Vec<u8> {
            let path = outdir.join(format!(
                "{}.haplotypecaller.vcf.gz",
                crate::quick_fixture::PREFIX_NAME
            ));
            let mut r = bmb_io::gzip::GzReader::open(&path).unwrap();
            let mut out = Vec::new();
            r.read_to_end(&mut out).unwrap();
            out
        };

        let diag_dir = dir.join("diag");
        run(make_args(diag_dir.clone(), Alignments::Bam, false, true)).unwrap();
        let diag_vcf = read_vcf(&diag_dir);
        assert!(
            diag_vcf
                .split(|&b| b == b'\n')
                .any(|l| !l.is_empty() && !l.starts_with(b"#")),
            "expected at least one called variant in quick fixture"
        );

        for (label, spill) in [("mem", false), ("streamed", true)] {
            let out = dir.join(label);
            run(make_args(out.clone(), Alignments::None, spill, false)).unwrap();
            assert_eq!(
                read_vcf(&out),
                diag_vcf,
                "fused {label} VCF must match diagnostic VCF byte for byte"
            );
            let entries: BTreeSet<String> = std::fs::read_dir(&out)
                .unwrap()
                .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
                .collect();
            let expected: BTreeSet<String> = [
                format!(
                    "{}.haplotypecaller.vcf.gz",
                    crate::quick_fixture::PREFIX_NAME
                ),
                "stages.tsv".to_owned(),
            ]
            .into_iter()
            .collect();
            assert_eq!(
                entries, expected,
                "fused {label} mode must leave only VCF and stages.tsv"
            );
        }

        // GVCF + single-sample joint genotyping in fused streamed mode must
        // match diagnostic mode byte for byte on both gVCF and joint VCF.
        let mut diag_gvcf_args = make_args(dir.join("diag-gvcf"), Alignments::Bam, false, true);
        diag_gvcf_args.emit_gvcf = true;
        run(diag_gvcf_args).unwrap();
        let mut fused_gvcf_args = make_args(dir.join("fused-gvcf"), Alignments::None, true, false);
        fused_gvcf_args.emit_gvcf = true;
        run(fused_gvcf_args).unwrap();
        let read_gz = |path: &Path| -> Vec<u8> {
            let mut r = bmb_io::gzip::GzReader::open(path).unwrap();
            let mut out = Vec::new();
            r.read_to_end(&mut out).unwrap();
            out
        };
        assert_eq!(
            read_gz(&dir.join("fused-gvcf").join(format!(
                "{}.haplotypecaller.g.vcf.gz",
                crate::quick_fixture::PREFIX_NAME
            ))),
            read_gz(&dir.join("diag-gvcf").join(format!(
                "{}.haplotypecaller.g.vcf.gz",
                crate::quick_fixture::PREFIX_NAME
            ))),
        );
        assert_eq!(
            read_gz(&dir.join("fused-gvcf/joint_variant_calling/joint_germline.vcf.gz")),
            read_gz(&dir.join("diag-gvcf/joint_variant_calling/joint_germline.vcf.gz")),
        );

        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// Running fused VCF-only mode into an outdir that holds checkpoints from
    /// an earlier diagnostic BAM run must invalidate the old recal generation
    /// so a subsequent `--resume-from hc` refuses stale data (both streamed
    /// and in-memory).
    #[test]
    fn fused_rerun_invalidates_stale_hc_resume_checkpoint() {
        let dir = std::env::temp_dir().join(format!("bmb-fused-stale-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fixture = crate::quick_fixture::generate(&dir.join("fixture")).unwrap();

        let make_args = |outdir: PathBuf, alignments: Alignments, spill_prep: bool, resume: Option<Resume>| Args {
            bwa_mismatch_penalty: Default::default(),
            stop_after_bqsr: false,
            fastq1: vec![fixture.fastq1.clone()],
            fastq2: vec![fixture.fastq2.clone()],
            lanes: vec!["L1".to_owned()],
            reference: fixture.reference.clone(),
            bwa_index: None,
            targets: fixture.targets.clone(),
            outdir,
            dbsnp: None,
            known_sites: Vec::new(),
            known_sites_cache: None,
            dense_sa_cache: dir.join("sa0.unused"),
            dense_sa_interval: 0,
            scatter_order: None,
            read_group_ds: Some(crate::quick_fixture::READ_GROUP_DS.to_owned()),
            sample: crate::quick_fixture::SAMPLE_NAME.to_owned(),
            prefix: crate::quick_fixture::PREFIX_NAME.to_owned(),
            threads: 2,
            write_intermediates: alignments == Alignments::Bam,
            spill_prep,
            save_mapped: alignments == Alignments::Bam,
            alignments,
            keep_bams: false,
            emit_gvcf: false,
            reports: false,
            wes: false,
            reference_arch: None,
            resume_from: resume,
        };

        for (label, spill) in [("mem", false), ("streamed", true)] {
            let out = dir.join(label);
            // 1. Diagnostic BAM run leaves md.bam + md.bam.gen + recal.bam + recal.bam.gen.
            run(make_args(out.clone(), Alignments::Bam, spill, None)).unwrap();
            assert!(out.join("S1.recal.bam.gen").exists());

            // 2. Fused VCF-only rerun into the same outdir must retire stale checkpoints.
            run(make_args(out.clone(), Alignments::None, spill, None)).unwrap();
            assert!(!out.join("S1.md.bam").exists());
            assert!(!out.join("S1.md.bam.gen").exists());
            assert!(!out.join("S1.recal.bam").exists());
            assert!(!out.join("S1.recal.bam.gen").exists());

            // 3. Subsequent `--resume-from hc` and `--resume-from bqsr` must both fail closed.
            let err = run(make_args(out.clone(), Alignments::None, spill, Some(Resume::Hc)))
                .unwrap_err();
            assert!(
                err.to_string().contains("no complete recal stream"),
                "{label} hc resume: unexpected error: {err}"
            );
            let err = run(make_args(out.clone(), Alignments::Bam, spill, Some(Resume::Bqsr)))
                .unwrap_err();
            assert!(
                err.to_string().contains("no complete md stream"),
                "{label} bqsr resume: unexpected error: {err}"
            );
        }

        // Explicit `stop_after_bqsr` + `Alignments::None` must be rejected up front.
        let mut bad = make_args(dir.join("stop-bqsr"), Alignments::None, true, None);
        bad.stop_after_bqsr = true;
        let err = run(bad).unwrap_err();
        assert!(
            err.to_string().contains("BMB_STOP_AFTER=bqsr"),
            "unexpected error: {err}"
        );

        // In-memory `stop_after_bqsr` with `--alignments cram` must publish `recal.cram`,
        // not `recal.bam`.
        let cram_stop_out = dir.join("stop-bqsr-cram");
        let mut cram_stop = make_args(cram_stop_out.clone(), Alignments::Cram, false, None);
        cram_stop.stop_after_bqsr = true;
        run(cram_stop).unwrap();
        assert!(sarek_cram_path(&cram_stop_out, "S1", "md").exists());
        assert!(sarek_cram_path(&cram_stop_out, "S1", "recal").exists());
        assert!(!cram_stop_out.join("S1.recal.bam").exists());

        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// End-to-end parity for fused germline `--reports` across in-memory and
    /// `--spill-prep` streamed modes, all alignment modes (`none`, `bam`,
    /// `cram`), and both genome window (`--wes=false`) and exome BED
    /// (`--wes=true`) layouts: every `samtools stats`, `mosdepth` (including
    /// `.bed.gz` and `.csi`), `vcftools`, `bcftools`, and `fastqc` file under
    /// `reports/` matches standalone file-based `bmb_qc` byte for byte.
    #[test]
    fn fused_reports_match_standalone_qc_byte_for_byte() {
        use std::collections::{BTreeMap, BTreeSet};

        fn collect_files(root: &Path) -> BTreeMap<PathBuf, Vec<u8>> {
            fn walk(base: &Path, dir: &Path, out: &mut BTreeMap<PathBuf, Vec<u8>>) {
                for entry in std::fs::read_dir(dir).unwrap() {
                    let entry = entry.unwrap();
                    let path = entry.path();
                    if path.is_dir() {
                        walk(base, &path, out);
                    } else {
                        let rel = path.strip_prefix(base).unwrap().to_path_buf();
                        out.insert(rel, std::fs::read(&path).unwrap());
                    }
                }
            }
            let mut out = BTreeMap::new();
            walk(root, root, &mut out);
            out
        }

        let dir = std::env::temp_dir().join(format!("bmb-fused-reports-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fixture = crate::quick_fixture::generate(&dir.join("fixture")).unwrap();
        let sample = crate::quick_fixture::PREFIX_NAME;

        let make_args =
            |outdir: PathBuf, alignments: Alignments, spill_prep: bool, reports: bool, wes: bool| Args {
                bwa_mismatch_penalty: Default::default(),
                stop_after_bqsr: false,
                fastq1: vec![fixture.fastq1.clone()],
                fastq2: vec![fixture.fastq2.clone()],
                lanes: vec!["L1".to_owned()],
                reference: fixture.reference.clone(),
            bwa_index: None,
                targets: fixture.targets.clone(),
                outdir,
                dbsnp: None,
                known_sites: Vec::new(),
                known_sites_cache: None,
                dense_sa_cache: dir.join("sa0.unused"),
                dense_sa_interval: 0,
                scatter_order: None,
                read_group_ds: Some(crate::quick_fixture::READ_GROUP_DS.to_owned()),
                sample: crate::quick_fixture::SAMPLE_NAME.to_owned(),
                prefix: sample.to_owned(),
                threads: 2,
                write_intermediates: false,
                spill_prep,
                save_mapped: false,
                alignments,
                keep_bams: false,
                emit_gvcf: false,
                reports,
                wes,
                reference_arch: None,
                resume_from: None,
            };

        // 1. Produce standalone reference BAMs & VCF (without --reports), then run
        //    file-based `bmb_qc` directly on them for both genome and WES modes.
        let bam_ref_dir = dir.join("bam-ref");
        let bam_ref_args = make_args(bam_ref_dir.clone(), Alignments::Bam, false, false, false);
        let (fasta_path, _, _, _) = reference_paths(&bam_ref_args);
        run(bam_ref_args).unwrap();

        let build_standalone =
            |tag: &str, wes: bool, cram: bool| -> (BTreeMap<PathBuf, Vec<u8>>, bool) {
                let root = dir.join(format!("standalone-{tag}"));
                let samtools_dir = root.join("samtools").join(sample);
                let mosdepth_dir = root.join("mosdepth").join(sample);
                let vt_dir = root.join("vcftools/haplotypecaller").join(sample);
                let bt_dir = root.join("bcftools/haplotypecaller").join(sample);
                std::fs::create_dir_all(&samtools_dir).unwrap();
                std::fs::create_dir_all(&mosdepth_dir).unwrap();
                std::fs::create_dir_all(&bt_dir).unwrap();
                let by = if wes {
                    fixture.targets.to_string_lossy().into_owned()
                } else {
                    "500".to_owned()
                };
                let ext = if cram { "cram" } else { "bam" };
                let mut stats_checked = true;
                for kind in ["md", "recal"] {
                    let bam = bam_ref_dir.join(format!("{sample}.{kind}.bam"));
                    let stats_input = format!("{sample}.{kind}.{ext}");
                    let stats_out = samtools_dir.join(format!("{stats_input}.stats"));
                    if cram {
                        // Build CRAM baseline from actual CRAM-decoded records via `samtools view`.
                        // Only skip the external samtools cross-check if `samtools` is absent
                        // (`NotFound`); any nonzero exit or spawn error must fail loudly.
                        let decoded_bam = root.join(format!("{sample}.{kind}.decoded.bam"));
                        let cram_path = sarek_cram_path(&dir.join("cram-stream-wgs"), sample, kind);
                        match std::process::Command::new("samtools")
                            .args([
                                "view",
                                "-b",
                                "-T",
                                fasta_path.to_str().unwrap(),
                                "-o",
                                decoded_bam.to_str().unwrap(),
                                cram_path.to_str().unwrap(),
                            ])
                            .output()
                        {
                            Ok(out) => {
                                assert!(
                                    out.status.success(),
                                    "samtools view failed on {} ({}): {}",
                                    cram_path.display(),
                                    out.status,
                                    String::from_utf8_lossy(&out.stderr)
                                );
                                bmb_qc::samtools_stats::bam_stats(
                                    &decoded_bam,
                                    &fasta_path,
                                    &stats_out,
                                    Some(&stats_input),
                                    None,
                                )
                                .unwrap();
                                bmb_qc::mosdepth::run(
                                    &decoded_bam,
                                    &mosdepth_dir.join(format!("{sample}.{kind}")),
                                    &by,
                                    !wes,
                                    !wes,
                                    2,
                                )
                                .unwrap();
                                let _ = std::fs::remove_file(&decoded_bam);
                            }
                            Err(e) if e.kind() == io::ErrorKind::NotFound => {
                                stats_checked = false;
                                bmb_qc::mosdepth::run(
                                    &bam,
                                    &mosdepth_dir.join(format!("{sample}.{kind}")),
                                    &by,
                                    !wes,
                                    !wes,
                                    2,
                                )
                                .unwrap();
                            }
                            Err(e) => panic!("failed to run samtools: {e}"),
                        }
                    } else {
                        bmb_qc::samtools_stats::bam_stats(
                            &bam,
                            &fasta_path,
                            &stats_out,
                            None,
                            None,
                        )
                        .unwrap();
                        bmb_qc::mosdepth::run(
                            &bam,
                            &mosdepth_dir.join(format!("{sample}.{kind}")),
                            &by,
                            !wes,
                            !wes,
                            2,
                        )
                        .unwrap();
                    }
                }
                let vcf = bam_ref_dir.join(format!("{sample}.haplotypecaller.vcf.gz"));
                bmb_qc::vcf_stats(&vcf, &vt_dir, None, bmb_qc::ReferenceArch::host())
                    .unwrap();
                let bc_name = format!("{sample}.haplotypecaller.bcftools_stats.txt");
                std::fs::rename(vt_dir.join(&bc_name), bt_dir.join(&bc_name)).unwrap();
                for (mate, fastq) in [(1, &fixture.fastq1), (2, &fixture.fastq2)] {
                    let p = format!("{sample}-L1");
                    let fq_dir = root.join("fastqc").join(&p).join(format!("{p}_{mate}_fastqc"));
                    std::fs::create_dir_all(&fq_dir).unwrap();
                    bmb_qc::fastqc::fastqc(fastq, &fq_dir, Some(&format!("{p}_{mate}.gz")))
                        .unwrap();
                }
                (collect_files(&root), stats_checked)
            };

        let (standalone_wgs, _) = build_standalone("wgs", false, false);
        let (standalone_wes, _) = build_standalone("wes", true, false);
        let ref_metrics: Vec<String> = std::fs::read_to_string(bam_ref_dir.join(format!("{sample}.md.metrics")))
            .unwrap()
            .lines()
            .enumerate()
            .filter(|&(i, _)| i != 1 && i != 3)
            .map(|(_, l)| l.to_owned())
            .collect();

        // 2. Reject `stop_after_bqsr` + `--reports` up front before doing work.
        let mut stop_reports = make_args(dir.join("stop-reports"), Alignments::Bam, false, true, false);
        stop_reports.stop_after_bqsr = true;
        let err = run(stop_reports).unwrap_err();
        assert!(
            err.to_string().contains("--reports cannot be combined with BMB_STOP_AFTER=bqsr"),
            "unexpected error for stop_after_bqsr + --reports: {err}"
        );

        // 3. Run CRAM mode first so its published `.cram` files exist for the CRAM-decoded baseline.
        let cram_wgs_out = dir.join("cram-stream-wgs");
        run(make_args(cram_wgs_out.clone(), Alignments::Cram, true, true, false)).unwrap();
        let (standalone_cram_wgs, cram_wgs_stats_checked) = build_standalone("cram-wgs", false, true);
        let (standalone_cram_wes, cram_wes_stats_checked) = build_standalone("cram-wes", true, true);

        // 4. Verify fused reports across in-memory & streamed, none/bam/cram, and wgs/wes.
        for (label, alignments, spill, wes, already_ran) in [
            ("none-mem-wgs", Alignments::None, false, false, false),
            ("none-stream-wgs", Alignments::None, true, false, false),
            ("bam-mem-wes", Alignments::Bam, false, true, false),
            ("bam-stream-wes", Alignments::Bam, true, true, false),
            ("none-stream-wes", Alignments::None, true, true, false),
            ("cram-stream-wgs", Alignments::Cram, true, false, true),
            ("cram-mem-wes", Alignments::Cram, false, true, false),
        ] {
            let out = dir.join(label);
            if !already_ran {
                run(make_args(out.clone(), alignments, spill, true, wes)).unwrap();
            }
            let reports_dir = out.join("reports");
            let got = collect_files(&reports_dir);
            let (standalone, stats_checked) = match (alignments == Alignments::Cram, wes) {
                (true, true) => (&standalone_cram_wes, cram_wes_stats_checked),
                (true, false) => (&standalone_cram_wgs, cram_wgs_stats_checked),
                (false, true) => (&standalone_wes, true),
                (false, false) => (&standalone_wgs, true),
            };

            // Every standalone samtools/mosdepth/vcftools/bcftools/fastqc file must match byte for byte.
            for (rel, want_bytes) in standalone {
                let actual = got
                    .get(rel)
                    .unwrap_or_else(|| panic!("{label}: missing report {}", rel.display()));
                assert_eq!(
                    actual,
                    want_bytes,
                    "{label}: byte mismatch on {}",
                    rel.display()
                );
            }

            // In CRAM mode, confirm `.cram.stats` names the `.cram` input (not `.bam`).
            if alignments == Alignments::Cram {
                for kind in ["md", "recal"] {
                    let cram_stats =
                        PathBuf::from(format!("samtools/{sample}/{sample}.{kind}.cram.stats"));
                    let text = String::from_utf8(got.get(&cram_stats).unwrap().clone()).unwrap();
                    assert!(
                        text.contains(&format!(" {sample}.{kind}.cram\n")),
                        "{label}: expected .cram input in samtools command line"
                    );
                }
            }

            // Verify MarkDuplicates metrics (all lines except command line & timestamp).
            let md_ext = if alignments == Alignments::Cram { "cram" } else { "bam" };
            let md_rel = PathBuf::from(format!("markduplicates/{sample}/{sample}.md.{md_ext}.metrics"));
            let md_text = String::from_utf8(
                got.get(&md_rel)
                    .unwrap_or_else(|| panic!("{label}: missing {}", md_rel.display()))
                    .clone(),
            )
            .unwrap();
            let md_lines: Vec<String> = md_text
                .lines()
                .enumerate()
                .filter(|&(i, _)| i != 1 && i != 3)
                .map(|(_, l)| l.to_owned())
                .collect();
            assert_eq!(md_lines, ref_metrics, "{label}: md.{md_ext}.metrics mismatch");

            // Verify fastp reports exist and no unexpected files appear under reports/.
            let mut expected_keys: BTreeSet<PathBuf> = standalone.keys().cloned().collect();
            if alignments == Alignments::Cram && !stats_checked {
                for kind in ["md", "recal"] {
                    expected_keys.insert(PathBuf::from(format!(
                        "samtools/{sample}/{sample}.{kind}.cram.stats"
                    )));
                }
            }
            expected_keys.insert(md_rel);
            for ext in ["json", "html", "log"] {
                let p = PathBuf::from(format!("fastp/{sample}/{sample}-L1.fastp.{ext}"));
                assert!(
                    !got.get(&p)
                        .unwrap_or_else(|| panic!("{label}: missing {}", p.display()))
                        .is_empty(),
                    "{label}: empty {}",
                    p.display()
                );
                expected_keys.insert(p);
            }
            let got_keys: BTreeSet<PathBuf> = got.keys().cloned().collect();
            assert_eq!(got_keys, expected_keys, "{label}: unexpected report file set");

            // In default VCF-only mode, no alignment/metrics/table files leak into outdir.
            if alignments == Alignments::None {
                let entries: BTreeSet<String> = std::fs::read_dir(&out)
                    .unwrap()
                    .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
                    .collect();
                let expected: BTreeSet<String> = [
                    format!("{sample}.haplotypecaller.vcf.gz"),
                    "reports".to_owned(),
                    "stages.tsv".to_owned(),
                ]
                .into_iter()
                .collect();
                assert_eq!(
                    entries, expected,
                    "{label}: fused VCF-only --reports must leave only VCF, reports/, and stages.tsv"
                );
            }
        }

        // 5. Rerunning WGS BAM/none into a directory with prior WES CRAM reports must
        //    remove stale per-base mosdepth files, `.cram.stats`, and `.md.cram.metrics`.
        let rerun_out = dir.join("cram-mem-wes");
        run(make_args(rerun_out.clone(), Alignments::None, true, true, false)).unwrap();
        let rerun_got = collect_files(&rerun_out.join("reports"));
        let mut expected_wgs_keys: BTreeSet<PathBuf> = standalone_wgs.keys().cloned().collect();
        expected_wgs_keys.insert(PathBuf::from(format!(
            "markduplicates/{sample}/{sample}.md.bam.metrics"
        )));
        for ext in ["json", "html", "log"] {
            expected_wgs_keys.insert(PathBuf::from(format!(
                "fastp/{sample}/{sample}-L1.fastp.{ext}"
            )));
        }
        assert_eq!(
            rerun_got.keys().cloned().collect::<BTreeSet<_>>(),
            expected_wgs_keys,
            "WGS rerun over WES CRAM reports must not leave stale per-base or .cram report files"
        );

        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn live_tee_partial_spawn_failure_does_not_hang() {
        let (done_tx, done_rx) = std::sync::mpsc::channel();
        let worker = std::thread::spawn(move || {
            let c0: Consumer<'static> = Box::new(|rx, spare| {
                let mut r = ChunkReader::new(rx, spare);
                let mut buf = [0u8; 64];
                let _ = io::Read::read(&mut r, &mut buf);
                Ok(())
            });
            let c1: Consumer<'static> = Box::new(|_rx, _spare| Ok(()));
            let mut calls = 0usize;
            let res = LiveTee::start_with(vec![("first", c0), ("second", c1)], |name, f| {
                calls += 1;
                if calls == 2 {
                    return Err(other("simulated thread spawn failure"));
                }
                std::thread::Builder::new().name(name.into()).spawn(f)
            });
            let msg = res.err().expect("second spawn must fail").to_string();
            let _ = done_tx.send(msg);
        });
        let msg = done_rx
            .recv_timeout(Duration::from_secs(5))
            .expect("LiveTee partial spawn failure must not deadlock");
        assert!(msg.contains("simulated thread spawn failure"), "got: {msg}");
        worker.join().unwrap();
    }

    #[test]
    fn live_tee_finish_reports_root_consumer_error_over_secondary_eof() {
        let (mosdepth_failed_tx, mosdepth_failed_rx) = std::sync::mpsc::channel();
        let stats: Consumer<'static> = Box::new(|rx, spare| {
            let mut r = ChunkReader::new(rx, spare);
            let mut buf = [0u8; 64];
            loop {
                let n = io::Read::read(&mut r, &mut buf)?;
                if n == 0 {
                    return Ok(());
                }
            }
        });
        let mosdepth: Consumer<'static> = Box::new(move |rx, spare| {
            let mut r = ChunkReader::new(rx, spare);
            let mut buf = [0u8; 4];
            io::Read::read_exact(&mut r, &mut buf)?;
            let _ = mosdepth_failed_tx.send(());
            Err(other("simulated mosdepth midstream failure"))
        });
        let (mut tee, live) =
            LiveTee::start(vec![("recal samtools stats", stats), ("recal mosdepth", mosdepth)])
                .unwrap();
        let mut chunk = vec![1u8; 8];
        tee.send(&mut chunk).unwrap();
        mosdepth_failed_rx
            .recv_timeout(Duration::from_secs(5))
            .unwrap();
        // Keep feeding until Tee notices mosdepth disconnected (filling the bounded channel).
        let mut send_err = None;
        for _ in 0..8 {
            let mut next = vec![2u8; 8];
            if let Err(e) = tee.send(&mut next) {
                send_err = Some(e);
                break;
            }
            std::thread::sleep(Duration::from_millis(5));
        }
        assert!(
            send_err
                .expect("tee should observe mosdepth disconnect")
                .to_string()
                .contains(CONSUMER_STOPPED)
        );
        drop(tee);
        let err = live.finish().unwrap_err().to_string();
        assert!(
            err.contains("simulated mosdepth midstream failure"),
            "root mosdepth error must not be masked by secondary stats EOF; got: {err}"
        );
        assert!(
            !err.contains(STREAM_STOPPED_EARLY),
            "secondary disconnect error should not win; got: {err}"
        );
    }

    #[test]
    fn call_variants_only_drains_stream_tail_when_observer_needs_eof() {
        use std::sync::atomic::AtomicBool;

        let dir = std::env::temp_dir().join(format!(
            "bmb-hc-no-drain-{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        // Two-contig reference; target BED covers only chr1, while the stream has
        // a chr2 batch followed by a sentinel tail batch that errors if read.
        let fa = dir.join("ref.fa");
        let seq = "ACGT".repeat(250);
        std::fs::write(&fa, format!(">chr1\n{seq}\n>chr2\n{seq}\n")).unwrap();
        let len = seq.len();
        std::fs::write(
            dir.join("ref.fa.fai"),
            format!(
                "chr1\t{len}\t6\t{len}\t{}\nchr2\t{len}\t{}\t{len}\t{}\n",
                len + 1,
                6 + len + 1 + 6,
                len + 1
            ),
        )
        .unwrap();
        let dbsnp = dir.join("empty.vcf.gz");
        {
            let mut w = ParallelBgzfWriter::new(File::create(&dbsnp).unwrap(), 1);
            w.write_all(b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
                .unwrap();
            w.finish().unwrap();
            bmb_io::htsjdk_index::write_tbi_htsjdk_vcf(&dbsnp, &dir.join("empty.vcf.gz.tbi")).unwrap();
        }
        let bed1 = dir.join("g1.bed");
        let bed2 = dir.join("g2.bed");
        std::fs::write(&bed1, "chr1\t10\t200\n").unwrap();
        std::fs::write(&bed2, "chr1\t300\t500\n").unwrap();

        let header = bmb_io::bam::Header {
            text: format!(
                "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{len}\n@SQ\tSN:chr2\tLN:{len}\n@RG\tID:rg1\tSM:S1\n"
            )
            .into_bytes(),
            refs: vec![
                bmb_io::bam::Reference {
                    name: b"chr1".to_vec(),
                    len: len as u32,
                },
                bmb_io::bam::Reference {
                    name: b"chr2".to_vec(),
                    len: len as u32,
                },
            ],
        };

        let make_stream = |tail_reached: Arc<AtomicBool>| -> bmb_io::bamstream::BamStream {
            let (tx, rx) = std::sync::mpsc::sync_channel::<io::Result<bmb_io::bamstream::Batch>>(1);
            let shutdown = Arc::new(AtomicBool::new(false));
            let stop = shutdown.clone();
            let producer = std::thread::spawn(move || {
                // Batch 1: one record on chr2 (past chr1 targets, so GroupCollector finishes chr1).
                let rec = bmb_io::bam::Record {
                    ref_id: 1,
                    pos: 0,
                    mapq: 60,
                    flag: 0,
                    next_ref_id: -1,
                    next_pos: -1,
                    tlen: 0,
                    read_name: b"chr2_rec".to_vec(),
                    cigar: vec![10 << 4],
                    seq: b"ACGTACGTAC".to_vec(),
                    qual: vec![30; 10],
                    tags: vec![(*b"RG", bmb_io::bam::Value::String(b"rg1".to_vec()))],
                };
                let mut raw = Vec::new();
                rec.encode(bmb_io::bam::BinRule::Sam, &mut raw).unwrap();
                let mut b1 = bmb_io::bamstream::Batch::default();
                b1.push(&raw);
                if tx.send(Ok(b1)).is_err() {
                    return;
                }
                // Fill channel buffer (1) with a harmless chr2 batch, then wait to emit
                // the sentinel error batch ONLY if the consumer keeps draining past chr1.
                let mut b2 = bmb_io::bamstream::Batch::default();
                b2.push(&raw);
                if tx.send(Ok(b2)).is_err() {
                    return;
                }
                let mut b3 = bmb_io::bamstream::Batch::default();
                b3.push(&raw);
                if tx.send(Ok(b3)).is_err() {
                    return;
                }
                if !stop.load(std::sync::atomic::Ordering::Relaxed) {
                    tail_reached.store(true, std::sync::atomic::Ordering::SeqCst);
                    let _ = tx.send(Err(other("sentinel tail batch drained")));
                }
            });
            bmb_io::bamstream::BamStream::from_producer(header.clone(), rx, shutdown, producer)
        };

        // Test both single-group (per-contig) and multi-group paths.
        for (label, groups) in [
            ("single-group", vec![bed1.clone()]),
            ("multi-group", vec![bed1.clone(), bed2.clone()]),
        ] {
            // Without an observer (`drain_to_eof = false`), the sentinel tail is never drained.
            let tail_reached = Arc::new(AtomicBool::new(false));
            call_variants(
                HcInput::Stream {
                    stream: make_stream(tail_reached.clone()),
                    drain_to_eof: false,
                },
                &groups,
                &fa,
                &dbsnp,
                &dir.join(format!("{label}-nodrain.vcf.gz")),
                1,
                CallOutput::Vcf,
            )
            .unwrap();
            assert!(
                !tail_reached.load(std::sync::atomic::Ordering::SeqCst),
                "{label}: HC must not drain tail when drain_to_eof is false"
            );

            // With an observer (`drain_to_eof = true`), HC drains through the tail.
            let tail_reached = Arc::new(AtomicBool::new(false));
            let err = call_variants(
                HcInput::Stream {
                    stream: make_stream(tail_reached.clone()),
                    drain_to_eof: true,
                },
                &groups,
                &fa,
                &dbsnp,
                &dir.join(format!("{label}-drain.vcf.gz")),
                1,
                CallOutput::Vcf,
            )
            .unwrap_err();
            assert!(
                tail_reached.load(std::sync::atomic::Ordering::SeqCst)
                    && err.to_string().contains("sentinel tail batch drained"),
                "{label}: expected tail drain error when drain_to_eof is true, got: {err}"
            );
        }

        std::fs::remove_dir_all(&dir).unwrap();
    }
}
