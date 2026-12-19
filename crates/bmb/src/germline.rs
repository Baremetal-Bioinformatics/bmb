use std::path::PathBuf;
use std::process::ExitCode;

use crate::exit_status::Error as CliError;
use crate::{doctor, pipeline, qc_reference_arch, run_plan, run_summary, somatic_run, verify};

#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
enum GermlineCaller {
    /// Exact GATK 4.6.2.0 HaplotypeCaller (record-identical to nf-core/sarek).
    Gatk,
    /// Clean-room GPU minimizer aligner + DeepVariant 1.10.0 (Small Model MLP + FP8 CUDA / FP16 Metal Inception-v3).
    /// Requires a GRCh38 FASTA with an adjacent `.fai` index.
    Deepvariant,
}

#[derive(clap::Args)]
pub(crate) struct Args {
    /// Germline variant caller backend: `gatk` (default, exact sarek reproduction) or `deepvariant` (science-gated native GPU minimizer + DeepVariant 1.10.0, non-exact; see ADR-0001).
    #[arg(long, value_enum, default_value_t = GermlineCaller::Gatk, conflicts_with = "samplesheet")]
    caller: GermlineCaller,
    /// Directory containing DeepVariant 1.10.0 model files (`small_model_wgs_1.10.0.bin`,
    /// `dv110_inception_v3_folded.bin`, `dv110_schedule.txt` for WGS, or
    /// `dv110_wes_inception_v3_folded.bin`, `dv110_wes_schedule.txt` with `--wes`);
    /// defaults to `$BMB_DV_MODEL_DIR` or `~/.cache/bmb/models/{dv110,dv110_wes}/`
    /// (unsupported outside `--caller deepvariant`).
    #[arg(long)]
    model_dir: Option<PathBuf>,
    /// Optional cached minimizer index path for `--caller deepvariant` (defaults to `$XDG_CACHE_HOME/bmb/index/` or `~/.cache/bmb/index/dv_min21_51_m512_<16-hex-sha256-prefix>.bin`; unsupported outside `--caller deepvariant`).
    #[arg(long)]
    dv_index_cache: Option<PathBuf>,
    /// Experimental DeepVariant filter for PCR-amplified WGS. Flag low-QUAL
    /// heterozygous one-base indels in long homopolymers. Leave off for PCR-free reads.
    #[arg(long, conflicts_with = "samplesheet")]
    dv_pcr_filter: bool,
    /// BWA mismatch penalty (3 or 4; default 4, sarek uses 3 for tumour samples; unsupported with `--caller deepvariant`).
    #[arg(long, conflicts_with = "samplesheet")]
    pub(super) bwa_mismatch_penalty: Option<bmb_align::options::Options>,
    /// Sarek CSV: one matched normal/tumour pair. Runs Mutect2, never HaplotypeCaller.
    #[arg(long, requires_all = ["germline_resource", "panel_of_normals", "pileup_resource"], conflicts_with_all = ["fastq1", "fastq2", "lanes", "sample", "prefix", "resume_from", "hc_only", "emit_gvcf", "reports", "keep_bams"])]
    pub(super) samplesheet: Option<PathBuf>,
    #[arg(long, requires = "samplesheet")]
    germline_resource: Option<PathBuf>,
    #[arg(long, requires = "samplesheet")]
    panel_of_normals: Option<PathBuf>,
    /// GetPileupSummaries resource (required with --samplesheet).
    #[arg(long, requires = "samplesheet")]
    pileup_resource: Option<PathBuf>,
    /// BED stems in LearnReadOrientationModel input order; default: scatter order.
    #[arg(long, requires = "samplesheet", value_delimiter = ',')]
    orientation_order: Vec<String>,
    /// Per-sample BQSR gather/merge order; overrides --scatter-order for the normal.
    #[arg(long, requires = "samplesheet")]
    normal_scatter_order: Option<PathBuf>,
    /// Per-sample BQSR gather/merge order; overrides --scatter-order for the tumour.
    #[arg(long, requires = "samplesheet")]
    tumour_scatter_order: Option<PathBuf>,
    /// R1 FASTQ; repeat once per lane, in samplesheet order.
    #[arg(long, required_unless_present = "samplesheet")]
    fastq1: Vec<PathBuf>,
    /// R2 FASTQ; repeat once per lane, in the same order as --fastq1.
    #[arg(long, required_unless_present = "samplesheet")]
    fastq2: Vec<PathBuf>,
    /// Lane names as in the samplesheet, one per FASTQ pair (default L1, L2, ...).
    #[arg(long = "lane")]
    lanes: Vec<String>,
    /// Reference directory laid out like iGenomes GATK.GRCh38, or a FASTA file (with
    /// `.fai` and `.dict` beside it; `--caller gatk` then needs `--dbsnp` and `--known-sites`).
    #[arg(long)]
    reference: PathBuf,
    /// BWA index prefix (default: `<fasta>.64` then `<fasta>` for a FASTA `--reference`,
    /// the iGenomes `BWAIndex` for a directory; unsupported with `--caller deepvariant`).
    #[arg(long)]
    bwa_index: Option<PathBuf>,
    /// Target intervals (BED), as passed to sarek with `--wes --intervals` (required for `--caller gatk`; optional interval filter for `--caller deepvariant`).
    #[arg(long, required_if_eq("caller", "gatk"))]
    targets: Option<PathBuf>,
    #[arg(long)]
    outdir: PathBuf,
    /// dbSNP VCF; derived from the reference directory when omitted (required with a FASTA `--reference`).
    #[arg(long)]
    dbsnp: Option<PathBuf>,
    /// BQSR known-sites VCFs; the iGenomes bundle defaults are used when omitted (required with a FASTA `--reference`).
    #[arg(long = "known-sites")]
    known_sites: Vec<PathBuf>,
    #[arg(long)]
    known_sites_cache: Option<PathBuf>,
    /// Hardware profile (`auto`, a built-in id from `bmb doctor --list-profiles`,
    /// or a `.tsv` file path). Applies recommended env knobs and defaults without
    /// overriding explicit flags or environment variables.
    #[arg(long)]
    pub(super) profile: Option<String>,
    #[arg(long)]
    pub(super) dense_sa_cache: Option<PathBuf>,
    /// Dense-SA sampling interval (1, 2 or 4). Use 0 for the original BWA SA without a dense cache.
    #[arg(long)]
    pub(super) dense_sa_interval: Option<u64>,
    /// The reference run's GatherBQSRReports and samtools-merge group
    /// orders: `gather <group>` / `merge <group>` lines (default: BED order).
    #[arg(long)]
    scatter_order: Option<PathBuf>,
    /// Read-group DS (the reference run's FASTA path); default: our FASTA path.
    #[arg(long)]
    read_group_ds: Option<String>,
    /// Sample name stored in the read group (SM) and VCF: sarek's
    /// `<patient>_<sample>`. Required: there is no default identity.
    /// Letters, digits, `_`, `-`, `.` and `+`; not starting with `-` or `.`.
    #[arg(long, required_unless_present = "samplesheet")]
    pub(super) sample: Option<String>,
    /// Published file prefix and read-group library name (LB): sarek's
    /// samplesheet `sample`. Required; same characters as --sample.
    #[arg(long, required_unless_present = "samplesheet")]
    pub(super) prefix: Option<String>,
    #[arg(long, default_value_t = 20)]
    threads: usize,
    /// Publish diagnostic stage-boundary artifacts (chunk FASTQs, chunk
    /// BAMs, `md.bam`, `recal.bam`, metrics and recalibration table) for
    /// verification and debugging. Without it, `bmb run` runs the fused
    /// FASTQ → VCF hot path with no intermediate alignment files. With
    /// `--caller deepvariant`, retains the Pass 1 per-contig packed spill
    /// directory instead of deleting it after Pass 2.
    #[arg(long)]
    pub(super) write_intermediates: bool,
    /// Write prep's chunks to `<outdir>/spill` and align from disk instead of
    /// memory (automatic when the gzipped FASTQs total over 16 GiB).
    #[arg(long)]
    spill_prep: bool,
    /// Published alignment output mode: `none` (default for germline: fused
    /// FASTQ → VCF, no `md`/`recal` alignment files), `bam` (`md.bam` +
    /// `recal.bam` in germline mode; in `--samplesheet` pair mode, `recal.bam`
    /// only, skipping `md.bam` unless `--write-intermediates` is set), or
    /// `cram` (sarek-layout `md.cram` + `recal.cram` + `.crai`, germline only).
    /// Defaults to `bam` when `--write-intermediates` or `--samplesheet` is
    /// given.
    #[arg(long, value_enum, conflicts_with = "save_output_as_bam")]
    pub(super) alignments: Option<pipeline::Alignments>,
    /// Publish the per-chunk sorted BAMs in <outdir>/mapped, as sarek's
    /// `--save_mapped` does. Defaults to `false` (`true` with
    /// `--write-intermediates`).
    #[arg(long, action = clap::ArgAction::Set)]
    pub(super) save_mapped: Option<bool>,
    /// Legacy sarek alias for `--alignments`: `true` selects `--alignments bam`,
    /// `false` selects `--alignments cram`.
    #[arg(long, action = clap::ArgAction::Set)]
    pub(super) save_output_as_bam: Option<bool>,
    /// With `--alignments cram` (or `none`) on whole genomes (streamed
    /// stages), stream `md.bam` (and `recal.bam` for CRAM) instead of
    /// internal `.nspill` files and keep them for `--resume-from`.
    #[arg(long)]
    keep_bams: bool,
    /// Only run HaplotypeCaller on `<outdir>/<prefix>.recal.bam` from an
    /// earlier run, streamed one interval group at a time.
    /// Restart an earlier run in --outdir at this stage from its own outputs
    /// (mapped chunk BAMs, md.bam or recal.bam, or their spill files;
    /// the newer if both are there), streaming them.
    #[arg(long, value_enum)]
    resume_from: Option<pipeline::Resume>,
    /// Same as `--resume-from hc`.
    #[arg(long)]
    hc_only: bool,
    /// Emit reference-confidence gVCF blocks (`<prefix>.haplotypecaller.g.vcf.gz` for GATK,
    /// `<prefix>.deepvariant.g.vcf.gz` alongside `<prefix>.deepvariant.vcf.gz` for DeepVariant)
    /// for subsequent joint genotyping.
    #[arg(long)]
    emit_gvcf: bool,
    /// Also write sarek's default QC reports under <outdir>/reports, in sarek's
    /// layout: fastp, FastQC (the two text files of each report), MarkDuplicates
    /// metrics, samtools stats, mosdepth, and bcftools and vcftools statistics.
    /// Works in all alignment modes (including default `--alignments none`) and
    /// needs a whole run (not --resume-from).
    #[arg(long)]
    reports: bool,
    /// Whole-exome mode: for `--caller gatk` with `--reports`, mosdepth reports coverage over
    /// the target BED and per base as sarek does; for `--caller deepvariant`, selects the
    /// DeepVariant 1.10.0 WES model (`~/.cache/bmb/models/dv110_wes/`, `multiallelic_mode = min`).
    #[arg(long)]
    wes: bool,
    /// With --reports: the architecture sarek ran on, x86_64 or aarch64 (default: this
    /// host). vcftools prints 0/0 as `-nan` on x86 and `nan` on arm64.
    #[arg(long)]
    reference_arch: Option<String>,
    #[command(flatten)]
    plan_options: run_plan::Options,
    /// Disable the run.json summary.
    #[arg(long = run_summary::NO_SUMMARY_FLAG)]
    no_run_json: bool,
}

impl Args {
    pub fn run(self) -> ExitCode {
        let Self {
            caller,
            model_dir,
            dv_index_cache,
            dv_pcr_filter,
            bwa_mismatch_penalty,
            samplesheet,
            germline_resource,
            panel_of_normals,
            pileup_resource,
            orientation_order,
            normal_scatter_order,
            tumour_scatter_order,
            fastq1,
            fastq2,
            lanes,
            reference,
            bwa_index,
            targets,
            outdir,
            dbsnp,
            known_sites,
            known_sites_cache,
            profile,
            dense_sa_cache,
            dense_sa_interval,
            scatter_order,
            read_group_ds,
            sample,
            prefix,
            threads,
            write_intermediates,
            spill_prep,
            alignments,
            save_mapped,
            save_output_as_bam,
            keep_bams,
            resume_from,
            hc_only,
            emit_gvcf,
            reports,
            wes,
            reference_arch,
            plan_options,
            no_run_json,
        } = self;
        let pair = samplesheet.is_some();
        let (pipeline, caller_name, track) = match (caller, pair) {
            (GermlineCaller::Deepvariant, _) => ("germline", "deepvariant", "science-gated"),
            (_, true) => ("somatic", "mutect2", "reference-parity"),
            _ => ("germline", "gatk", "reference-parity"),
        };
        let mut run = run_summary::Run::new(
            &outdir,
            !plan_options.plan && !no_run_json && !pair,
            pipeline,
            Some(caller_name),
            Some(track),
            Some(&reference),
        );
        run.execution.requested = if caller == GermlineCaller::Deepvariant {
            "gpu"
        } else if profile.as_deref() == Some("auto") {
            "auto"
        } else if profile.as_deref().or(run.profile.as_deref()) == Some("cpu-workstation") {
            "cpu"
        } else if std::env::var_os("BMB_GPU_SEED").is_some()
            || std::env::var("BMB_GPU_RESCUE").as_deref() == Ok("1")
            || std::env::var("BMB_GPU").as_deref() == Ok("1")
        {
            "gpu"
        } else if std::env::var("BMB_GPU").as_deref() == Ok("0") {
            "cpu"
        } else {
            "auto"
        }.into();
        if profile.is_none() && run.profile.is_some() && caller == GermlineCaller::Gatk
            && let Ok(requested) = std::env::var("BMB_BENCH_REQUESTED_BACKEND")
        {
            run.execution.requested = requested;
        }
        let result = (|| -> Result<Option<ExitCode>, CliError> {
            if dv_pcr_filter && caller != GermlineCaller::Deepvariant {
                return Err(CliError::input(
                    "--dv-pcr-filter requires --caller deepvariant",
                ));
            }
            if dv_pcr_filter && wes {
                return Err(CliError::input(
                    "--dv-pcr-filter is WGS-only and cannot be combined with --wes",
                ));
            }
            if caller == GermlineCaller::Deepvariant {
                let mut unsupported: Vec<&str> = Vec::new();
                if matches!(
                    alignments,
                    Some(pipeline::Alignments::Bam | pipeline::Alignments::Cram)
                ) {
                    unsupported.push("--alignments bam|cram");
                }
                if save_mapped.is_some() {
                    unsupported.push("--save-mapped");
                }
                if save_output_as_bam.is_some() {
                    unsupported.push("--save-output-as-bam");
                }
                if keep_bams {
                    unsupported.push("--keep-bams");
                }
                if resume_from.is_some() {
                    unsupported.push("--resume-from");
                }
                if hc_only {
                    unsupported.push("--hc-only");
                }
                if reports {
                    unsupported.push("--reports");
                }
                if bwa_index.is_some() {
                    unsupported.push("--bwa-index");
                }
                if dbsnp.is_some() {
                    unsupported.push("--dbsnp");
                }
                if !known_sites.is_empty() {
                    unsupported.push("--known-sites");
                }
                if known_sites_cache.is_some() {
                    unsupported.push("--known-sites-cache");
                }
                if profile.is_some() {
                    unsupported.push("--profile");
                }
                if dense_sa_cache.is_some() {
                    unsupported.push("--dense-sa-cache");
                }
                if dense_sa_interval.is_some() {
                    unsupported.push("--dense-sa-interval");
                }
                if scatter_order.is_some() {
                    unsupported.push("--scatter-order");
                }
                if read_group_ds.is_some() {
                    unsupported.push("--read-group-ds");
                }
                if spill_prep {
                    unsupported.push("--spill-prep");
                }
                if !lanes.is_empty() {
                    unsupported.push("--lane");
                }
                if reference_arch.is_some() {
                    unsupported.push("--reference-arch");
                }
                if bwa_mismatch_penalty.is_some() {
                    unsupported.push("--bwa-mismatch-penalty");
                }
                if !unsupported.is_empty() {
                    return Err(CliError::input(format!(
                        "unsupported option(s) for --caller deepvariant: {}",
                        unsupported.join(", ")
                    )));
                }
                let sample_name = sample.unwrap_or_default();
                let file_prefix = prefix.unwrap_or_default();
                let cfg = bmb_dv::DvConfig {
                    fastq1,
                    fastq2,
                    ref_fasta: if reference.is_file() {
                        reference.clone()
                    } else {
                        reference.join("Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta")
                    },
                    index_cache: dv_index_cache,
                    model_dir,
                    out_vcf: outdir.join(format!("{file_prefix}.deepvariant.vcf.gz")),
                    out_gvcf: emit_gvcf
                        .then(|| outdir.join(format!("{file_prefix}.deepvariant.g.vcf.gz"))),
                    targets,
                    wes,
                    spill_dir: outdir.join(format!(
                        ".bmb_dv_spill.{file_prefix}.{}",
                        std::process::id()
                    )),
                    keep_spill: write_intermediates,
                    sample: sample_name,
                    threads,
                    batch_size: 256,
                    pcr_filter: dv_pcr_filter,
                };
                return run_plan::deepvariant(
                    &plan_options,
                    &mut run,
                    &cfg,
                    &file_prefix,
                    &outdir,
                    no_run_json,
                );
            }

            let mut unsupported: Vec<&str> = Vec::new();
            if model_dir.is_some() {
                unsupported.push("--model-dir");
            }
            if dv_index_cache.is_some() {
                unsupported.push("--dv-index-cache");
            }
            if !unsupported.is_empty() {
                let mode = if pair {
                    "--samplesheet"
                } else {
                    "--caller gatk"
                };
                return Err(CliError::input(format!(
                    "unsupported option(s) for {mode}: {} (only supported with --caller deepvariant)",
                    unsupported.join(", ")
                )));
            }

            if write_intermediates && alignments == Some(pipeline::Alignments::None) {
                return Err(CliError::input(
                    "--write-intermediates publishes md.bam and recal.bam, so it cannot be combined with --alignments none; drop one of them",
                ));
            }
            let targets = targets
                .ok_or_else(|| CliError::input("--targets is required for --caller gatk"))?;
            run.inputs(fastq1.iter().chain(&fastq2).chain([&targets]));
            run.inputs(dbsnp.iter().chain(&known_sites).chain(&scatter_order));
            if reference.is_file() && (dbsnp.is_none() || known_sites.is_empty()) {
                return Err(CliError::input(format!(
                    "--reference {} is a FASTA file: --caller gatk needs explicit --dbsnp and --known-sites",
                    reference.display()
                )));
            }
            let resolved_profile = profile
                .as_deref()
                .map(|spec| {
                    if spec.ends_with(".tsv") {
                        run.inputs([std::path::Path::new(spec)]);
                    }
                    let host = verify::host::probe();
                    if spec == "auto" && host.gpu_backend == "none"
                        && verify::host::compiled_gpu_backend() != "none"
                    {
                        run.execution.fallback = Some("gpu-unavailable");
                    }
                    doctor::resolve_profile(spec, &host).map_err(CliError::input)
                })
                .transpose()?;
            if let Some(p) = &resolved_profile {
                if profile.as_deref() != Some("auto") {
                    run.execution.requested = if p.backend == "none" { "cpu".into() } else { p.backend.clone() };
                }
                if let Some(status) = run_plan::apply_profile(p)? {
                    return Ok(Some(status));
                }
                run.profile = Some(p.id.clone());
                eprintln!("profile: {} ({})", p.id, p.title);
            }

            let dense_sa_interval = dense_sa_interval
                .or_else(|| {
                    resolved_profile
                        .as_ref()
                        .and_then(|p| p.flag_value("--dense-sa-interval"))
                        .and_then(|v| v.parse::<u64>().ok())
                })
                .unwrap_or(4);
            let spill_prep = spill_prep
                || resolved_profile
                    .as_ref()
                    .is_some_and(|p| p.flag_value("--spill-prep") == Some("true"));
            let dense_sa_cache = match dense_sa_cache {
                Some(p) => p,
                None if dense_sa_interval == 0 => outdir.join("sa0.unused"),
                None if resolved_profile.is_some() => {
                    outdir.join(format!("sa{dense_sa_interval}.nsa"))
                }
                None => {
                    return Err(CliError::input(format!(
                        "--dense-sa-cache is required when --dense-sa-interval is {dense_sa_interval} (or pass --dense-sa-interval 0 or --profile auto)"
                    )));
                }
            };

            let stop_after_bqsr = std::env::var("BMB_STOP_AFTER").is_ok_and(|s| s == "bqsr");
            let resolved_alignments = resolve_run_alignments(
                alignments,
                save_output_as_bam,
                write_intermediates,
                samplesheet.is_some(),
                stop_after_bqsr,
            );
            let resolved_save_mapped = save_mapped.unwrap_or(write_intermediates);

            let reference_arch = reference_arch
                .as_deref()
                .map(|n| qc_reference_arch(Some(n)))
                .transpose()
                .map_err(CliError::input)?;
            let args = pipeline::Args {
                bwa_mismatch_penalty: bwa_mismatch_penalty.unwrap_or_default(),
                stop_after_bqsr: false,
                emit_gvcf,
                reports,
                wes,
                reference_arch,
                fastq1,
                fastq2,
                lanes,
                reference,
                bwa_index,
                targets,
                outdir,
                dbsnp,
                known_sites,
                known_sites_cache,
                dense_sa_cache,
                dense_sa_interval,
                scatter_order,
                read_group_ds,
                sample: sample.unwrap_or_default(),
                prefix: prefix.unwrap_or_default(),
                threads,
                write_intermediates,
                spill_prep,
                save_mapped: resolved_save_mapped,
                alignments: resolved_alignments,
                keep_bams,
                resume_from: if hc_only {
                    Some(pipeline::Resume::Hc)
                } else {
                    resume_from
                },
            };
            if let Some(sheet) = samplesheet {
                somatic_run::run(
                    args,
                    &sheet,
                    germline_resource.unwrap(),
                    panel_of_normals.unwrap(),
                    pileup_resource.unwrap(),
                    orientation_order,
                    [normal_scatter_order, tumour_scatter_order],
                )?;
                return Ok(None);
            }

            run_plan::gatk(
                &plan_options,
                &mut run,
                args,
                resolved_profile.as_ref(),
                no_run_json,
            )
        })();
        match result {
            Ok(Some(status)) => status,
            Err(error) if plan_options.plan => plan_options.fail(&run, error),
            result => run.finish("run", result.map(|_| ())),
        }
    }
}

pub(super) fn resolve_run_alignments(
    alignments: Option<pipeline::Alignments>,
    save_output_as_bam: Option<bool>,
    write_intermediates: bool,
    pair_mode: bool,
    stop_after_bqsr: bool,
) -> pipeline::Alignments {
    match (alignments, save_output_as_bam) {
        (Some(mode), _) => mode,
        (None, Some(true)) => pipeline::Alignments::Bam,
        (None, Some(false)) => pipeline::Alignments::Cram,
        (None, None) if write_intermediates || pair_mode || stop_after_bqsr => {
            pipeline::Alignments::Bam
        }
        (None, None) => pipeline::Alignments::None,
    }
}
