//! Development CLI for gating `nomics-star` on DGX Spark.

#![forbid(unsafe_code)]

use std::num::NonZeroUsize;
use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use clap::{Args, Parser, Subcommand};

use nomics_star::fastq::DiskFastxSource;
use nomics_star::gtf::{parse_gtf, write_gtf_tables};
use nomics_star::index::StarIndex;
use nomics_star::params::{OutSamStrandField, QuantTrSamOutput, StarParams, TwoPassMode};
use nomics_star::runner::{
    DEFAULT_BATCH_SIZE, DEFAULT_GPU_BATCH_SIZE, MappingOptions, MappingPassTiming,
    run_alignment_with_options, run_star_to_disk_with_options,
};
use nomics_star::seed::{GpuSeedBatcher, VerifyingGpuSeedBatcher, WaveSeedBatcher};
use nomics_star::sink::NoopSink;

#[derive(Parser, Debug)]
#[command(name = "nomics-star-dev", about = "STAR 2.7.11b dev/gate driver")]
struct Cli {
    #[command(subcommand)]
    cmd: Command,
}

#[derive(Args, Debug)]
struct AlignArgs {
    #[arg(long)]
    genome_dir: PathBuf,
    #[arg(long, num_args = 1..=2, required = true)]
    read_files_in: Vec<PathBuf>,
    #[arg(long, default_value = "./")]
    out_prefix: String,
    #[arg(long, default_value_t = 1)]
    threads: usize,
    /// Use CUDA wavefront seeding.
    #[arg(long)]
    gpu: bool,
    /// Use CUDA wavefront seeding and compare every hit with the CPU.
    #[arg(long)]
    verify_gpu: bool,
    /// Reads or pairs per batch (defaults to 8192 on CPU and 16384 on GPU).
    #[arg(long)]
    batch_size: Option<NonZeroUsize>,
    #[arg(long)]
    sjdb_gtf_file: Option<PathBuf>,
    #[arg(long, default_value = "None")]
    twopass_mode: String,
    #[arg(long)]
    quant_mode: Option<String>,
    #[arg(long, default_value = "BanSingleEnd")]
    quant_transcriptome_sam_output: String,
    #[arg(long, default_value_t = 0)]
    run_rng_seed: u32,
    #[arg(long, default_value_t = 20)]
    out_filter_multimap_nmax: usize,
    #[arg(long, default_value_t = 1)]
    align_sjdb_overhang_min: usize,
    #[arg(long, default_value = "intronMotif")]
    out_sam_strand_field: String,
    #[arg(long, num_args = 1.., default_values = ["NH", "HI", "AS", "NM", "MD"])]
    out_sam_attributes: Vec<String>,
    #[arg(long, num_args = 1..)]
    out_sam_attr_rg_line: Option<Vec<String>>,
    /// Optional path to write Pass-1 `SJ.out.tab` (for gating against `<prefix>_STARpass1/SJ.out.tab`).
    #[arg(long)]
    write_pass1_sj: Option<PathBuf>,
    /// Optional directory to write GTF tables + post-insert `sjdbInfo.txt` & `sjdbList.out.tab`.
    #[arg(long)]
    write_sjdb_dir: Option<PathBuf>,
    /// Skip both genomic and transcriptome BAM output.
    #[arg(long, default_value_t = false)]
    no_bam: bool,
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Phase 0 gate: load index, parse GTF, write `_STARgenome/*.tab` tables.
    Gtf {
        #[arg(long)]
        genome_dir: PathBuf,
        #[arg(long)]
        gtf: PathBuf,
        #[arg(long)]
        out_dir: PathBuf,
    },
    /// Single-pass or two-pass alignment with optional `TranscriptomeSAM`.
    Align(Box<AlignArgs>),
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    match run(cli) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}

fn run(cli: Cli) -> Result<(), Box<dyn std::error::Error>> {
    match cli.cmd {
        Command::Gtf {
            genome_dir,
            gtf,
            out_dir,
        } => {
            let mut params = StarParams {
                genome_dir: genome_dir.clone(),
                ..StarParams::default()
            };
            let index = StarIndex::load(&genome_dir, &mut params)?;
            eprintln!(
                "Loaded index: n_chr={}, n_genome={}, n_sa={}, sjdb_n={}, sjdb_overhang={}",
                index.n_chr_real, index.n_genome, index.n_sa, index.sjdb_n, index.sjdb_overhang
            );
            let tables = parse_gtf(&gtf, &index, &params)?;
            write_gtf_tables(&tables, &out_dir)?;
            eprintln!(
                "Wrote GTF tables to {}: {} genes, {} transcripts, {} exons, {} junctions",
                out_dir.display(),
                tables.genes.len(),
                tables.transcripts.len(),
                tables.exons.len(),
                tables.junctions.len(),
            );
        }
        Command::Align(args) => {
            let AlignArgs {
                genome_dir,
                read_files_in,
                out_prefix,
                threads,
                gpu,
                verify_gpu,
                batch_size,
                sjdb_gtf_file,
                twopass_mode,
                quant_mode,
                quant_transcriptome_sam_output,
                run_rng_seed,
                out_filter_multimap_nmax,
                align_sjdb_overhang_min,
                out_sam_strand_field,
                out_sam_attributes,
                out_sam_attr_rg_line,
                write_pass1_sj,
                write_sjdb_dir,
                no_bam,
            } = *args;
            let strand_field = match out_sam_strand_field.as_str() {
                "None" => OutSamStrandField::None,
                "intronMotif" => OutSamStrandField::IntronMotif,
                other => return Err(format!("invalid --out-sam-strand-field: {other}").into()),
            };
            let twopass = match twopass_mode.as_str() {
                "None" => TwoPassMode::None,
                "Basic" => TwoPassMode::Basic,
                other => return Err(format!("invalid --twopass-mode: {other}").into()),
            };
            let quant_tr_sam = match quant_mode.as_deref() {
                None | Some("-") | Some("None") => false,
                Some("TranscriptomeSAM") => true,
                Some(other) => return Err(format!("invalid --quant-mode: {other}").into()),
            };
            let quant_output = match quant_transcriptome_sam_output.as_str() {
                "BanSingleEnd" => QuantTrSamOutput::BanSingleEnd,
                "BanSingleEnd_BanIndels_ExtendSoftclip" => {
                    QuantTrSamOutput::BanSingleEndBanIndelsExtendSoftclip
                }
                "BanSingleEnd_ExtendSoftclip" => QuantTrSamOutput::BanSingleEndExtendSoftclip,
                other => {
                    return Err(format!("invalid --quant-transcriptome-sam-output: {other}").into());
                }
            };

            let mut params = StarParams {
                genome_dir: genome_dir.clone(),
                read_files_in,
                out_file_name_prefix: out_prefix,
                run_thread_n: threads,
                run_rng_seed,
                sjdb_gtf_file,
                twopass_mode: twopass,
                quant_tr_sam,
                quant_tr_sam_output: quant_output,
                write_pass1_sj_path: write_pass1_sj,
                write_sjdb_dir,
                out_filter_multimap_nmax,
                align_sjdb_overhang_min,
                out_sam_strand_field: strand_field,
                ..StarParams::default()
            };
            params.parse_sam_attributes(&out_sam_attributes)?;
            if let Some(rg) = out_sam_attr_rg_line {
                params.set_rg_line(&rg);
            }
            params.finalize_sam_attributes();

            let backend: Option<Box<dyn WaveSeedBatcher>> = if verify_gpu {
                Some(Box::new(VerifyingGpuSeedBatcher(GpuSeedBatcher::new()?)))
            } else if gpu {
                Some(Box::new(GpuSeedBatcher::new()?))
            } else {
                None
            };
            let options = MappingOptions {
                batch_size: batch_size.unwrap_or(if backend.is_some() {
                    DEFAULT_GPU_BATCH_SIZE
                } else {
                    DEFAULT_BATCH_SIZE
                }),
                wavefront: backend.as_deref(),
            };
            let index_load_start = Instant::now();
            let mut index = StarIndex::load(&genome_dir, &mut params)?;
            let index_load = index_load_start.elapsed();
            eprintln!(
                "Loaded index: n_chr={}, n_genome={}, n_sa={}, sjdb_n={}, win_bin_n={}",
                index.n_chr_real, index.n_genome, index.n_sa, index.sjdb_n, params.win_bin_n
            );
            let summary = if no_bam {
                let mut source = DiskFastxSource::new(params.read_files_in.clone())?;
                run_alignment_with_options(
                    &mut index,
                    &mut params,
                    &mut source,
                    &mut NoopSink,
                    true,
                    options,
                )?
            } else {
                run_star_to_disk_with_options(&mut index, &mut params, true, options)?
            };
            if let Some(timing) = &summary.pass1_timing {
                print_mapping_timing("Pass 1", timing);
            }
            let final_pass = if summary.pass1_timing.is_some() {
                "Pass 2"
            } else {
                "Single pass"
            };
            print_mapping_timing(final_pass, &summary.final_pass_timing);
            if let Some(rep) = summary.startup_insert {
                eprintln!(
                    "Startup SJDB insert: total={}, new={}, old={}, new_sa={}",
                    rep.total_junctions, rep.new_junctions, rep.old_junctions, rep.new_sa_entries
                );
            }
            if let Some(rep) = summary.pass2_insert {
                eprintln!(
                    "Pass-2 SJDB insert: total={}, new={}, old={}, new_sa={}",
                    rep.total_junctions, rep.new_junctions, rep.old_junctions, rep.new_sa_entries
                );
            }
            eprintln!(
                "Aligned {} reads in {:.2}s: unique={}, multi={}, unmapped_multi={}, unmapped_mm={}, unmapped_short={}, unmapped_other={}, sj={}",
                summary.stats.read_n,
                summary.elapsed_secs,
                summary.stats.mapped_reads_u,
                summary.stats.mapped_reads_m,
                summary.stats.unmapped_multi,
                summary.stats.unmapped_mismatch,
                summary.stats.unmapped_short,
                summary.stats.unmapped_other,
                summary.junctions.len(),
            );
            let empty_pass = MappingPassTiming::default();
            let pass1 = summary.pass1_timing.as_ref().unwrap_or(&empty_pass);
            let pass2 = &summary.final_pass_timing;
            eprintln!(
                concat!(
                    "Stage seconds (overlap allowed) index_load={:.3} pass1_read={:.3} ",
                    "pass1_seed={:.3} pass1_stitch={:.3} sjdb_insert={:.3} pass2_read={:.3} ",
                    "pass2_seed={:.3} pass2_stitch_tx={:.3} commit_and_sink={:.3}"
                ),
                index_load.as_secs_f64(),
                pass1.read.as_secs_f64(),
                pass1.seed.as_secs_f64(),
                pass1.stitch_tx.as_secs_f64(),
                summary.sjdb_insert_time.as_secs_f64(),
                pass2.read.as_secs_f64(),
                pass2.seed.as_secs_f64(),
                pass2.stitch_tx.as_secs_f64(),
                (pass1.commit_and_sink + pass2.commit_and_sink).as_secs_f64(),
            );
        }
    }
    Ok(())
}

fn print_mapping_timing(pass: &str, timing: &MappingPassTiming) {
    eprint!("{pass} wall {:.3}s", timing.wall.as_secs_f64());
    if let Some(seed) = timing.wavefront {
        eprint!(
            ", wavefront seeding wall {:.3}s, GPU kernel {:.3}s, {} waves, {} queries",
            seed.wall.as_secs_f64(),
            seed.kernel_ms / 1000.0,
            seed.waves,
            seed.queries,
        );
    }
    eprintln!(
        ", stats and junction reduction {:.3}s",
        timing.stats_and_junctions.as_secs_f64(),
    );
    if let Some(seed) = timing.wavefront {
        eprintln!(
            "{pass} wavefront stages: prepare={:.3}s schedule={:.3}s backend_wall={:.3}s apply_hits={:.3}s",
            seed.prepare.as_secs_f64(),
            seed.schedule.as_secs_f64(),
            seed.backend_wall.as_secs_f64(),
            seed.apply_hits.as_secs_f64(),
        );
    }
}
