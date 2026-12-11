use crate::exit_status::Error as CliError;
use crate::run_summary::{self, Device, Run};
use std::num::{NonZeroU32, NonZeroUsize};
use std::path::PathBuf;

use clap::Args as ClapArgs;
use bmb_star::fastq::SoloFastqSource;
use bmb_star::index::StarIndex;
use bmb_star::params::StarParams;
use bmb_star::runner::MappingOptions;
use bmb_star::seed::{GpuSeedBatcher, WaveSeedBatcher};
use bmb_star::sj::write_sj_out_tab;
use bmb_star::solo::run_solo;

use crate::rnaseq::Timing;

#[derive(ClapArgs)]
pub struct Args {
    /// cDNA R2 FASTQs in lane order.
    #[arg(long, required = true, num_args = 1.., value_name = "FASTQ")]
    cdna: Vec<PathBuf>,
    /// Barcode + UMI R1 FASTQs in matching lane order (16-base CB, 12-base UMI).
    #[arg(long, required = true, num_args = 1.., value_name = "FASTQ")]
    cb_umi: Vec<PathBuf>,
    /// Directory containing the STAR 2.7.11b genome index.
    #[arg(long)]
    genome_dir: PathBuf,
    /// Gene annotation in GTF format.
    #[arg(long)]
    gtf: PathBuf,
    /// Cell barcode whitelist (plain text or gzip).
    #[arg(long)]
    whitelist: PathBuf,
    /// New directory for STARsolo Gene matrices and reports.
    #[arg(long)]
    outdir: PathBuf,
    /// Expected cell count for CellRanger2.2 cell calling (0.99, 10).
    #[arg(long, default_value = "1000")]
    expected_cells: NonZeroU32,
    /// Worker threads (defaults to available parallelism).
    #[arg(long)]
    threads: Option<NonZeroUsize>,
    /// Use CUDA STAR wavefront seeding (also enabled by default in CUDA builds).
    #[arg(long, conflicts_with = "no_gpu")]
    gpu: bool,
    /// Use CPU STAR seeding even in a CUDA build.
    #[arg(long)]
    no_gpu: bool,
    /// Reads per STAR batch (default 65536 GPU, 16384 CPU).
    #[arg(long)]
    batch_size: Option<NonZeroUsize>,
    /// Disable the run.json summary.
    #[arg(long = run_summary::NO_SUMMARY_FLAG)]
    no_run_json: bool,
}

impl Args {
    pub fn cli(self) -> std::process::ExitCode {
        let mut run = Run::new(&self.outdir, !self.no_run_json, "scrnaseq", None, Some("reference-parity"), Some(&self.genome_dir));
        let result = self.run(&mut run);
        run.finish("scrnaseq", result)
    }

    fn run(self, run: &mut Run) -> Result<(), CliError> {
        let paths: Vec<_> = self.cdna.iter().chain(&self.cb_umi)
            .chain([&self.gtf, &self.whitelist]).cloned()
            .chain(run_summary::star_index_files(&self.genome_dir)).collect();
        run.inputs(&paths);
        if self.cdna.len() != self.cb_umi.len() {
            return Err(CliError::input("cDNA and barcode FASTQ lane counts differ"));
        }
        run_summary::check_inputs(run, &paths)?;
        let mut timing = Timing::new(&mut run.stages);
        let mut source = SoloFastqSource::new(self.cdna, self.cb_umi).map_err(CliError::input)?;
        let threads = self
            .threads
            .unwrap_or_else(|| std::thread::available_parallelism().unwrap_or(NonZeroUsize::MIN));
        // HIP inherits the workspace cuda feature, but STAR's GPU path targets CUDA.
        let use_gpu =
            self.gpu || (cfg!(all(feature = "cuda", not(feature = "hip"))) && !self.no_gpu);
        if self.gpu && cfg!(feature = "hip") {
            return Err(CliError::environment("scRNA-seq GPU seeding requires the CUDA build"));
        }
        timing.begin("backend-setup");
        let backend = use_gpu.then(GpuSeedBatcher::new).transpose().map_err(CliError::environment)?;
        run.device = Some(Device::cpu());
        let options = MappingOptions {
            batch_size: self
                .batch_size
                .unwrap_or_else(|| NonZeroUsize::new(if use_gpu { 65536 } else { 16384 }).unwrap()),
            wavefront: backend.as_ref().map(|gpu| gpu as &dyn WaveSeedBatcher),
        };
        timing.lap("input and backend setup");

        timing.begin("STAR index load");
        let mut params = StarParams {
            genome_dir: self.genome_dir.clone(),
            sjdb_gtf_file: Some(self.gtf),
            run_thread_n: threads.get(),
            ..StarParams::scrnaseq_preset()
        };
        let mut index = StarIndex::load(&self.genome_dir, &mut params)?;
        timing.lap("STAR index load");

        timing.begin("STARsolo alignment + counting");
        let (alignment, report) = run_solo(
            &mut index,
            &mut params,
            &mut source,
            self.whitelist,
            self.outdir.clone(),
            self.expected_cells.get(),
            options,
        )?;
        timing.lap("STARsolo alignment + counting");

        timing.begin("STAR log output");
        write_sj_out_tab(
            &self.outdir.join("SJ.out.tab"),
            &alignment.junctions,
            &index,
        )?;
        alignment
            .stats
            .write_log_final(&self.outdir.join("Log.final.out"), alignment.elapsed_secs)?;
        timing.lap("STAR log output");

        let stats = &alignment.stats;
        eprintln!(
            "Reads {} (unique {}, multi {}, unmapped {})",
            stats.read_n, stats.mapped_reads_u, stats.mapped_reads_m, stats.unmapped_all,
        );
        eprintln!(
            "Cells called {}, UMIs {}, counted reads {}",
            report.cells, report.umis, report.counted_reads,
        );
        if let Some(pass) = alignment.pass1_timing {
            eprintln!(
                "STAR pass 1 {:.3}s, junction insertion {:.3}s, pass 2 {:.3}s",
                pass.wall.as_secs_f64(),
                alignment.sjdb_insert_time.as_secs_f64(),
                alignment.final_pass_timing.wall.as_secs_f64(),
            );
        }
        timing.print();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::{Parser, error::ErrorKind};

    fn parse_cli(extra: &[&str]) -> Result<Args, clap::Error> {
        let mut argv = vec![
            "bmb",
            "scrnaseq",
            "--genome-dir",
            "/ref/star",
            "--gtf",
            "/ref/genes.gtf",
            "--whitelist",
            "/ref/barcodes.txt.gz",
            "--outdir",
            "/out",
        ];
        argv.extend_from_slice(extra);
        match crate::Cli::try_parse_from(argv)?.command {
            crate::Command::Scrnaseq(args) => Ok(args),
            _ => unreachable!(),
        }
    }

    #[test]
    fn cli_preserves_lane_order_and_defaults_expected_cells() {
        let args = parse_cli(&[
            "--cdna",
            "L001_R2.fq.gz",
            "L002_R2.fq.gz",
            "--cb-umi",
            "L001_R1.fq.gz",
            "L002_R1.fq.gz",
            "--no-gpu",
        ])
        .unwrap();
        assert_eq!(
            args.cdna,
            ["L001_R2.fq.gz", "L002_R2.fq.gz"].map(PathBuf::from)
        );
        assert_eq!(
            args.cb_umi,
            ["L001_R1.fq.gz", "L002_R1.fq.gz"].map(PathBuf::from)
        );
        assert_eq!(args.expected_cells.get(), 1000);
        assert!(args.threads.is_none());
        assert!(args.batch_size.is_none());
        assert!(args.no_gpu);
    }

    #[test]
    fn cli_rejects_missing_and_mismatched_lanes() {
        let missing = parse_cli(&["--cdna", "a.fq"]).err().unwrap();
        assert_eq!(missing.kind(), ErrorKind::MissingRequiredArgument);

        let args = parse_cli(&["--cdna", "a.fq", "b.fq", "--cb-umi", "c.fq"]).unwrap();
        let mut run = Run::new(&args.outdir, false, "scrnaseq", None, None, None);
        let error = args.run(&mut run).unwrap_err();
        assert_eq!(error.status, crate::exit_status::Status::Input);
    }

    #[test]
    fn cli_rejects_conflicting_backends_and_zero_values() {
        let lanes = ["--cdna", "a.fq", "--cb-umi", "b.fq"];
        let conflict = parse_cli(&[lanes.as_slice(), &["--gpu", "--no-gpu"]].concat())
            .err()
            .unwrap();
        assert_eq!(conflict.kind(), ErrorKind::ArgumentConflict);
        for arg in ["--expected-cells", "--threads", "--batch-size"] {
            let error = parse_cli(&[lanes.as_slice(), &[arg, "0"]].concat())
                .err()
                .unwrap();
            assert_eq!(error.kind(), ErrorKind::ValueValidation);
        }
    }
}
