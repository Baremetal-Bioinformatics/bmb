use crate::exit_status::Error as CliError;
use crate::run_summary::{self, Device, Run, Stages};
use std::fs::{self, DirBuilder, File};
use std::io::{self, BufRead, BufReader};
use std::num::NonZeroUsize;
use std::os::unix::fs::DirBuilderExt;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc::{SyncSender, sync_channel};
use std::thread;
use std::time::Instant;

use clap::{Args as ClapArgs, ValueEnum};
use bmb_io::gzip::GzReader;
use bmb_quant::{GeneMap, InMemoryOptions, LibraryType};
use bmb_rnaseq_qc::{ref_prep, summarized_experiment, tximport};
use bmb_star::index::StarIndex;
use bmb_star::params::{StarParams, TwoPassMode};
use bmb_star::runner::{MappingOptions, run_alignment_with_options};
use bmb_star::seed::{GpuSeedBatcher, WaveSeedBatcher};

mod align;
mod postalign;
mod samplesheet;
mod trim;

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
enum Strandedness {
    Auto,
    Unstranded,
    Forward,
    Reverse,
}

impl Strandedness {
    fn parse_csv(value: &str) -> Result<Self, String> {
        match value.trim().to_ascii_lowercase().as_str() {
            "auto" => Ok(Self::Auto),
            "unstranded" => Ok(Self::Unstranded),
            "forward" => Ok(Self::Forward),
            "reverse" => Ok(Self::Reverse),
            other => Err(format!(
                "invalid strandedness {other:?} (expected auto, unstranded, forward, or reverse)"
            )),
        }
    }

    /// nf-core's `calculateStrandedness` for `auto`, from Salmon's sense share:
    /// stranded from 0.8 (`--stranded_threshold`) and unstranded otherwise,
    /// `undetermined` included. Salmon's own cut-offs are 0.3 and 0.7.
    fn from_sense_share(sense: Option<f64>) -> Self {
        const STRANDED: f64 = 0.8;
        match sense {
            Some(sense) if sense >= STRANDED => Self::Forward,
            Some(sense) if 1.0 - sense >= STRANDED => Self::Reverse,
            _ => Self::Unstranded,
        }
    }

    fn salmon_type(self) -> LibraryType {
        match self {
            Self::Auto => LibraryType::Auto,
            Self::Unstranded => LibraryType::Iu,
            Self::Forward => LibraryType::Isf,
            Self::Reverse => LibraryType::Isr,
        }
    }

    fn qc_strand(format: LibraryType) -> u8 {
        match format {
            LibraryType::Isf | LibraryType::Osf | LibraryType::Msf | LibraryType::Sf => 1,
            LibraryType::Isr | LibraryType::Osr | LibraryType::Msr | LibraryType::Sr => 2,
            _ => 0,
        }
    }
}

#[derive(ClapArgs)]
pub struct Args {
    /// nf-core/rnaseq CSV samplesheet (`sample,fastq_1,fastq_2,strandedness`).
    #[arg(long, conflicts_with_all = ["sample", "r1", "r2"])]
    samplesheet: Option<PathBuf>,
    /// Sample identifier used in filenames and the STAR read group.
    #[arg(long, required_unless_present = "samplesheet")]
    sample: Option<String>,
    #[arg(long, required_unless_present = "samplesheet")]
    r1: Option<PathBuf>,
    #[arg(long, required_unless_present = "samplesheet")]
    r2: Option<PathBuf>,
    /// Directory containing the STAR 2.7.11b genome index.
    #[arg(long)]
    genome_dir: PathBuf,
    #[arg(long)]
    fasta: PathBuf,
    #[arg(long)]
    gtf: PathBuf,
    #[arg(long)]
    outdir: PathBuf,
    /// Strand protocol for single-sample mode (samplesheet rows provide their own strandedness).
    #[arg(
        long,
        value_enum,
        default_value = "auto",
        conflicts_with = "samplesheet"
    )]
    strandedness: Strandedness,
    /// Worker threads (defaults to available parallelism).
    #[arg(long)]
    threads: Option<NonZeroUsize>,
    /// Search STAR seeds on the GPU, in a CUDA or Metal build (the default in CUDA builds).
    #[arg(long, conflicts_with = "no_gpu")]
    gpu: bool,
    /// Search STAR seeds on the CPU, even in a CUDA build.
    #[arg(long)]
    no_gpu: bool,
    /// Read pairs per STAR batch (default: 65536 with a GPU, else 16384 to 65536 by thread count).
    #[arg(long)]
    batch_size: Option<NonZeroUsize>,
    /// Skip FastQC, featureCounts, bigWig, RSeQC and dupRadar.
    #[arg(long)]
    skip_qc: bool,
    /// Publish the unsorted genomic and transcriptome STAR BAMs for gating.
    #[arg(long)]
    emit_star_bams: bool,
    /// Force disk spill (automatic when a sample's FASTQs exceed 4 GiB).
    #[arg(long, conflicts_with = "no_spill")]
    spill: bool,
    /// Keep trimmed pairs and genomic records in memory.
    #[arg(long)]
    no_spill: bool,
    /// Disable the run.json summary.
    #[arg(long = run_summary::NO_SUMMARY_FLAG)]
    no_run_json: bool,
}

impl Args {
    fn resolve_samples(&self) -> io::Result<Vec<samplesheet::SampleInput>> {
        if let Some(path) = &self.samplesheet {
            samplesheet::load(path)
        } else {
            let name = self
                .sample
                .clone()
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing --sample"))?;
            crate::pipeline::check_identifier("--sample", &name)?;
            let r1 = self
                .r1
                .clone()
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing --r1"))?;
            let r2 = self
                .r2
                .clone()
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing --r2"))?;
            Ok(vec![samplesheet::SampleInput {
                name,
                r1: vec![r1],
                r2: vec![r2],
                strandedness: self.strandedness,
            }])
        }
    }

    fn use_spill(&self, sample: &samplesheet::SampleInput) -> io::Result<bool> {
        if self.spill || self.no_spill {
            return Ok(self.spill);
        }
        let bytes = sample
            .r1
            .iter()
            .chain(&sample.r2)
            .try_fold(0_u64, |total, path| {
                Ok::<_, io::Error>(total.saturating_add(fs::metadata(path)?.len()))
            })?;
        Ok(bytes > 4 * (1 << 30))
    }

    pub fn cli(&self) -> std::process::ExitCode {
        let mut run = Run::new(&self.outdir, !self.no_run_json, "rnaseq", None, Some("reference-parity"), Some(&self.genome_dir));
        let result = self.run_with_shard_limit(1 << 30, &mut run);
        run.finish("rnaseq", result)
    }

    fn run_with_shard_limit(&self, shard_limit: usize, run: &mut Run) -> Result<(), CliError> {
        run.inputs(self.samplesheet.iter().chain(&self.r1).chain(&self.r2));
        let samples = self.resolve_samples().map_err(CliError::input)?;
        let inputs: Vec<_> = samples.iter().flat_map(|sample| sample.r1.iter().chain(&sample.r2))
            .chain([&self.gtf, &self.fasta]).cloned()
            .chain(run_summary::star_index_files(&self.genome_dir)).collect();
        run_summary::check_inputs(run, &inputs)?;
        let multi_sample = samples.len() > 1;
        let mut timing = Timing::new(&mut run.stages);
        timing.begin("backend-setup");
        let threads = self
            .threads
            .unwrap_or_else(|| std::thread::available_parallelism().unwrap_or(NonZeroUsize::MIN))
            .get();
        // HIP inherits the workspace cuda feature, but STAR's GPU path targets CUDA.
        let use_gpu =
            self.gpu || (cfg!(all(feature = "cuda", not(feature = "hip"))) && !self.no_gpu);
        if self.gpu && cfg!(feature = "hip") {
            return Err(CliError::environment("RNA-seq GPU seeding requires the CUDA build"));
        }
        let backend = use_gpu.then(GpuSeedBatcher::new).transpose().map_err(CliError::environment)?;
        run.device = Some(Device::cpu());
        let options = MappingOptions {
            batch_size: self
                .batch_size
                .unwrap_or_else(|| {
                    // Larger batches keep more threads busy, for more memory.
                    let reads = if use_gpu { 65536 } else { (threads * 2048).clamp(16384, 65536) };
                    NonZeroUsize::new(reads).unwrap()
                }),
            wavefront: backend.as_ref().map(|gpu| gpu as &dyn WaveSeedBatcher),
        };
        let pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .map_err(io::Error::other)?,
        );

        let root = self.outdir.join("star_salmon");
        let log_dir = root.join("log");
        fs::create_dir_all(&log_dir)?;
        let scratch = ScratchDir::new()?;
        let gtf_name = uncompressed_basename(&self.gtf)?;
        let annotation_stem = gtf_name.strip_suffix(".gtf").unwrap_or(gtf_name);
        let filtered = scratch.0.join(format!("{annotation_stem}.filtered.gtf"));
        let bed = filtered.with_extension("bed");
        let prepare = |filtered_ready: SyncSender<()>| {
            let start = Instant::now();
            pool.install(|| {
                ref_prep::filter_gtf(
                    open_reference(&self.gtf)?,
                    open_reference(&self.fasta)?,
                    File::create(&filtered)?,
                )
            })?;
            let filter = start.elapsed();
            let _ = filtered_ready.send(());
            let ((tx2gene, gene_map), qc_ref) = pool.install(|| {
                rayon::join(
                    || {
                        rayon::join(
                            || tximport::build_tx2gene(BufReader::new(File::open(&filtered)?)),
                            || GeneMap::load(&filtered),
                        )
                    },
                    || {
                        (!self.skip_qc)
                            .then(|| postalign::QcReference::load(&filtered, &bed))
                            .transpose()
                    },
                )
            });
            let (tx2gene, gene_map, qc_ref) = (tx2gene?, gene_map?, qc_ref?);
            eprintln!(
                "Reference preparation {:.3}s, annotation filtered in {:.3}s",
                start.elapsed().as_secs_f64(),
                filter.as_secs_f64(),
            );
            Ok::<_, io::Error>((tx2gene, gene_map, qc_ref))
        };
        let label = |sample: &samplesheet::SampleInput, stage: &str| {
            if multi_sample { format!("[{}] {stage}", sample.name) } else { stage.to_owned() }
        };
        // STAR needs only the filtered annotation, and the steps after it the rest.
        let (filtered_ready, filtered_wait) = sync_channel(1);
        let (tx2gene, gene_map, qc_ref) = thread::scope(|scope| {
            let mut preparing = Some(scope.spawn(move || prepare(filtered_ready)));
            let mut prepared = None;
            for (idx, sample) in samples.iter().enumerate() {
                if multi_sample {
                    eprintln!(
                        "=== [{}/{}] sample {} ({} lane{}) ===",
                        idx + 1,
                        samples.len(),
                        sample.name,
                        sample.r1.len(),
                        if sample.r1.len() == 1 { "" } else { "s" },
                    );
                }
                let lap_label = |stage: &str| label(sample, stage);

                let spill = self.use_spill(sample)?;
                let spill_path = scratch.0.join(format!("trimmed.{}.bin", sample.name));
                let (trimmed, reads) = trim::channel(spill.then_some(spill_path), pool.clone())?;
                let aligned = thread::scope(|scope| {
                    let trimming = scope.spawn(|| {
                        trim::run(sample, &self.outdir, self.skip_qc, threads, &scratch.0, trimmed)
                    });
                    // Taking the reads stops the trimmer when alignment fails.
                    let align = || {
                        let reads = &mut { reads };
                        timing.begin(lap_label("STAR index load"));
                        let prefix = log_dir.join(format!("{}.", sample.name));
                        let mut params = StarParams {
                            genome_dir: self.genome_dir.clone(),
                            sjdb_gtf_file: Some(filtered.clone()),
                            out_file_name_prefix: path_str(&prefix)?.to_owned(),
                            run_thread_n: threads,
                            twopass_mode: TwoPassMode::Basic,
                            quant_tr_sam: true,
                            ..StarParams::rnaseq_preset()
                        };
                        params.set_rg_line(&[
                            format!("ID:{}", sample.name),
                            format!("SM:{}", sample.name),
                        ]);
                        params.finalize_sam_attributes();
                        let mut index = StarIndex::load(&self.genome_dir, &mut params)?;
                        timing.lap(lap_label("STAR index load"));

                        if preparing.is_some() {
                            timing.begin("waiting for the filtered annotation");
                            filtered_wait.recv().map_err(io::Error::other)?;
                            timing.lap("waiting for the filtered annotation");
                        }

                        timing.begin(lap_label("STAR two-pass alignment"));
                        let mut sink = align::Sink::new(&pool, &root, &sample.name, self.emit_star_bams);
                        if spill {
                            sink = sink.with_spill(postalign::Shards::new(&scratch.0, shard_limit));
                        }
                        let alignment = run_alignment_with_options(
                            &mut index,
                            &mut params,
                            reads,
                            &mut sink,
                            true,
                            options,
                        )?;
                        Ok::<_, io::Error>((alignment, sink))
                    };
                    let aligned = align();
                    let trimmed = trimming.join().expect("trimming panicked");
                    match (aligned, trimmed) {
                        (Ok(aligned), Ok(())) => Ok(aligned),
                        // The trimmer reports a broken pipe when STAR stopped first.
                        (Err(error), Err(trim)) if trim.kind() == io::ErrorKind::BrokenPipe => Err(error),
                        (_, Err(trim)) => {
                            timing.begin(lap_label("Trim Galore + FastQC"));
                            Err(trim)
                        }
                        (Err(error), Ok(())) => Err(error),
                    }
                });
                if aligned.is_ok() {
                    timing.lap(lap_label("STAR two-pass alignment"));
                }
                if let Some(preparing) = preparing.take() {
                    if aligned.is_ok() {
                        timing.begin("waiting for reference preparation");
                    }
                    // STAR also fails when the annotation does, so report that error first.
                    prepared = Some(preparing.join().expect("reference preparation panicked")?);
                    timing.lap("waiting for reference preparation");
                }
                let (alignment, sink) = aligned?;
                let (_, gene_map, qc_ref) = prepared.as_ref().unwrap();
                if let Some(pass) = alignment.pass1_timing {
                    eprintln!(
                        "STAR pass 1 {:.3}s, junction insertion {:.3}s, pass 2 {:.3}s",
                        pass.wall.as_secs_f64(),
                        alignment.sjdb_insert_time.as_secs_f64(),
                        alignment.final_pass_timing.wall.as_secs_f64()
                    );
                    for (name, insert) in
                        [("startup", alignment.startup_insert), ("pass 1", alignment.pass2_insert)]
                    {
                        let Some(insert) = insert else { continue };
                        eprintln!(
                            "STAR {name} junctions: {} inserted, prepare {:.3}s, search {:.3}s, merge {:.3}s, SAindex {:.3}s",
                            insert.new_junctions,
                            insert.prepare.as_secs_f64(),
                            insert.search.as_secs_f64(),
                            insert.merge.as_secs_f64(),
                            insert.sa_index.as_secs_f64(),
                        );
                    }
                    for (name, pass) in [("pass 1", pass), ("pass 2", alignment.final_pass_timing)] {
                        eprintln!(
                            "STAR {name} stage totals: read {:.3}s, seed {:.3}s, stitch and project {:.3}s, commit {:.3}s",
                            pass.read.as_secs_f64(),
                            pass.seed.as_secs_f64(),
                            pass.stitch_tx.as_secs_f64(),
                            pass.commit_and_sink.as_secs_f64(),
                        );
                        if let Some(seed) = pass.wavefront {
                            eprintln!(
                                "STAR {name} GPU seeding {:.3}s: kernel {:.3}s, launch to results {:.3}s, prepare {:.3}s, schedule {:.3}s, apply {:.3}s; {} queries in {} waves",
                                seed.wall.as_secs_f64(),
                                seed.kernel_ms / 1e3,
                                seed.backend_wall.as_secs_f64(),
                                seed.prepare.as_secs_f64(),
                                seed.schedule.as_secs_f64(),
                                seed.apply_hits.as_secs_f64(),
                                seed.queries,
                                seed.waves,
                            );
                        }
                    }
                }

                timing.begin(lap_label("coordinate sort"));
                let (transcripts, fragments, header, genomic) = sink.into_parts()?;
                let postalign = postalign::Pipeline::new(&root, &sample.name, &self.fasta, threads)?;
                // nf-core settles `auto` before the main run, which then gets an explicit type.
                // The fragments' orientations decide it, so the QC need not wait for Salmon.
                let strandedness = match sample.strandedness {
                    Strandedness::Auto => {
                        let sense = fragments.strand_mapping_bias();
                        let inferred = Strandedness::from_sense_share(sense);
                        eprintln!(
                            "Strandedness {inferred:?} inferred for {} (sense share {})",
                            sample.name,
                            sense.map_or("unknown".to_owned(), |sense| format!("{sense:.3}")),
                        );
                        inferred
                    }
                    given => given,
                };
                let library = strandedness.salmon_type();
                let strand = Strandedness::qc_strand(library);
                thread::scope(|scope| {
                    let salmon = scope.spawn(|| {
                        pool.install(|| {
                            run_salmon(
                                sample,
                                library,
                                threads,
                                gene_map,
                                &root,
                                &transcripts,
                                fragments,
                            )
                        })
                    });
                    let qc_ref = qc_ref.as_ref();
                    let outputs = lap_label("Picard MarkDuplicates + BAM and QC outputs");
                    let written = (|| {
                        let sorted = postalign.sort(&header, genomic, &pool)?;
                        timing.lap(lap_label("coordinate sort"));
                        timing.begin(&outputs);
                        postalign.mark_and_write(sorted, qc_ref, strand, &pool)
                    })();
                    if written.is_ok() {
                        timing.lap(outputs);
                        timing.begin(lap_label("waiting for Salmon"));
                    }
                    // Salmon comes first in the pipeline, so its error does too.
                    let resolved = salmon.join().expect("Salmon panicked");
                    if resolved.is_err() {
                        timing.begin(lap_label("Salmon"));
                    }
                    let resolved = resolved?;
                    written?;
                    assert_eq!(resolved, library, "Salmon resolved another library type");
                    timing.lap(lap_label("waiting for Salmon"));
                    Ok::<_, CliError>(())
                })?;
            }
            Ok::<_, CliError>(prepared.expect("at least one sample"))
        })?;

        drop(scratch);
        drop(qc_ref);
        drop(gene_map);

        timing.begin("tximport");
        let mut sample_quants: Vec<tximport::SampleQuant> = samples
            .iter()
            .map(|sample| {
                tximport::SampleQuant::read_file(
                    &sample.name,
                    &root.join(&sample.name).join("quant.sf"),
                )
            })
            .collect::<io::Result<_>>()?;
        samplesheet::sort_quants_nfcore_order(&mut sample_quants);
        tximport::merge_salmon(tx2gene, &sample_quants)?.write_all(&root)?;
        timing.lap("tximport");

        timing.begin("SummarizedExperiment");
        let sheet = self.samplesheet.as_ref().map(fs::read_to_string).transpose()?;
        let sheet = if let Some(csv) = &sheet {
            summarized_experiment::SampleSheet::Csv(csv)
        } else {
            let sample = &samples[0];
            summarized_experiment::SampleSheet::Single([
                &sample.name,
                path_str(&sample.r1[0])?,
                path_str(&sample.r2[0])?,
                match sample.strandedness {
                    Strandedness::Auto => "auto",
                    Strandedness::Forward => "forward",
                    Strandedness::Reverse => "reverse",
                    Strandedness::Unstranded => "unstranded",
                },
            ])
        };
        for reason in summarized_experiment::write_all(&root, sheet)? {
            eprintln!("warning: not written: {reason}");
        }
        timing.lap("SummarizedExperiment");

        timing.print();
        Ok(())
    }
}

fn run_salmon(
    sample: &samplesheet::SampleInput,
    library: LibraryType,
    threads: usize,
    gene_map: &GeneMap,
    root: &Path,
    transcripts: &[bmb_quant::TranscriptInfo],
    fragments: bmb_quant::FragmentSink,
) -> io::Result<LibraryType> {
    let start = Instant::now();
    let quant = bmb_quant::run_star_salmon(
        transcripts,
        fragments,
        &InMemoryOptions {
            output: root.join(&sample.name),
            lib_type: library.as_str().to_owned(),
            incompat_prior: 0.0,
            threads,
        },
        gene_map,
        &sample.name,
    )?;
    let library = quant.expected_format.parse()?;
    eprintln!(
        "Salmon library format {} (QC strand {}), {:.3}s",
        quant.expected_format,
        Strandedness::qc_strand(library),
        start.elapsed().as_secs_f64()
    );
    Ok(library)
}

fn open_reference(path: &Path) -> io::Result<Box<dyn BufRead>> {
    if path.extension().is_some_and(|ext| ext == "gz") {
        Ok(Box::new(BufReader::new(GzReader::open(path)?)))
    } else {
        Ok(Box::new(BufReader::new(File::open(path)?)))
    }
}

fn path_str(path: &Path) -> io::Result<&str> {
    path.to_str().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("path is not UTF-8: {}", path.display()),
        )
    })
}

fn basename(path: &Path) -> io::Result<&str> {
    path.file_name()
        .and_then(|name| name.to_str())
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("expected a UTF-8 filename: {}", path.display()),
            )
        })
}

fn uncompressed_basename(path: &Path) -> io::Result<&str> {
    let name = basename(path)?;
    Ok(name.strip_suffix(".gz").unwrap_or(name))
}

struct ScratchDir(PathBuf);

impl ScratchDir {
    fn new() -> io::Result<Self> {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        loop {
            let serial = NEXT.fetch_add(1, Ordering::Relaxed);
            let path =
                std::env::temp_dir().join(format!("bmb-rnaseq-{}-{serial}", std::process::id()));
            match DirBuilder::new().mode(0o700).create(&path) {
                Ok(()) => return Ok(Self(path)),
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => {}
                Err(e) => return Err(e),
            }
        }
    }
}

impl Drop for ScratchDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

pub(super) struct Timing<'a> {
    start: Instant,
    last: Instant,
    stages: &'a mut Stages,
}

impl<'a> Timing<'a> {
    pub(super) fn new(stages: &'a mut Stages) -> Self {
        let start = Instant::now();
        Self { start, last: start, stages }
    }

    pub(super) fn begin(&mut self, stage: impl Into<String>) {
        self.stages.begin(stage);
    }

    pub(super) fn lap(&mut self, stage: impl Into<String>) {
        let now = Instant::now();
        self.stages.record(stage, now - self.last);
        self.last = now;
    }

    pub(super) fn print(self) {
        let format_rss = |rss: Option<u64>| rss.map_or_else(
            || "n/a".to_owned(),
            |bytes| format!("{:.3}", bytes as f64 / (1u64 << 30) as f64),
        );
        eprintln!("stage\twall_s\tprocess_peak_rss_gib");
        for row in self.stages.rows() {
            eprintln!("{}\t{:.3}\t{}", row.name, row.wall.as_secs_f64(), format_rss(row.peak_rss));
        }
        eprintln!("total\t{:.3}\t{}", self.start.elapsed().as_secs_f64(), format_rss(bmb_mem::peak_rss_bytes()));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::Parser;

    #[derive(Parser)]
    struct TestCli {
        #[command(flatten)]
        args: Args,
    }

    fn parse_cli(extra: &[&str]) -> Result<Args, clap::Error> {
        let mut argv = vec![
            "rnaseq",
            "--genome-dir",
            "/ref/star",
            "--fasta",
            "/ref/genome.fa",
            "--gtf",
            "/ref/genes.gtf",
            "--outdir",
            "/out",
        ];
        argv.extend_from_slice(extra);
        TestCli::try_parse_from(argv).map(|cli| cli.args)
    }

    #[test]
    fn auto_strandedness_follows_nfcore_thresholds() {
        use Strandedness::{Forward, Reverse, Unstranded};
        for (sense, expected) in [
            (Some(1.0), Forward),
            (Some(0.8), Forward),
            // Salmon itself would call these two stranded.
            (Some(0.79), Unstranded),
            (Some(0.25), Unstranded),
            (Some(0.5), Unstranded),
            (Some(0.19), Reverse),
            (Some(0.0), Reverse),
            (None, Unstranded),
        ] {
            assert_eq!(Strandedness::from_sense_share(sense), expected, "{sense:?}");
        }
    }

    #[test]
    fn auto_spill_uses_total_fastq_bytes_across_lanes() {
        let scratch = ScratchDir::new().unwrap();
        let lane = |name: &str, bytes| {
            let path = scratch.0.join(name);
            File::create(&path).unwrap().set_len(bytes).unwrap();
            path
        };
        let gib = 1_u64 << 30;
        let mut sample = samplesheet::SampleInput {
            name: "TINY".to_owned(),
            r1: vec![lane("a1", gib), lane("b1", gib)],
            r2: vec![lane("a2", gib), lane("b2", gib)],
            strandedness: Strandedness::Auto,
        };
        let mut args = parse_cli(&["--sample", "TINY", "--r1", "r1", "--r2", "r2"]).unwrap();
        assert!(!args.use_spill(&sample).unwrap());
        sample.r2[1] = lane("b2", gib + 1);
        assert!(args.use_spill(&sample).unwrap());
        args.no_spill = true;
        assert!(!args.use_spill(&sample).unwrap());
        args.no_spill = false;
        args.spill = true;
        sample.r2[1] = lane("b2", gib);
        assert!(args.use_spill(&sample).unwrap());
    }

    #[test]
    fn spill_matches_in_memory_rnaseq() {
        use std::collections::BTreeMap;

        fn outputs(root: &Path, dir: &Path, files: &mut BTreeMap<PathBuf, Vec<u8>>) {
            for entry in fs::read_dir(dir).unwrap() {
                let path = entry.unwrap().path();
                if path.is_dir() {
                    outputs(root, &path, files);
                } else {
                    let mut bytes = fs::read(&path).unwrap();
                    if path.ends_with("TINY.Log.final.out") {
                        // Keep every byte except the wall-clock-derived mapping rate.
                        const FIELD: &[u8] = b"Mapping speed, Million of reads per hour |\t";
                        let start = bytes.windows(FIELD.len()).position(|w| w == FIELD).unwrap()
                            + FIELD.len();
                        let end = start + bytes[start..].iter().position(|&b| b == b'\n').unwrap();
                        bytes.splice(start..end, b"<rate>".iter().copied());
                    }
                    if path.ends_with("aux_info/meta_info.json") {
                        let mut meta: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
                        let object = meta.as_object_mut().unwrap();
                        for key in ["start_time", "end_time", "total_time_seconds", "peak_rss_kb"] {
                            assert!(object.remove(key).is_some(), "{key}");
                        }
                        bytes = serde_json::to_vec(&meta).unwrap();
                    }
                    if path.ends_with("logs/salmon_quant.log") {
                        let log = std::str::from_utf8(&bytes).unwrap();
                        bytes = log.lines()
                            .filter(|line| !line.starts_with("start: ") && !line.starts_with("end:   "))
                            .collect::<Vec<_>>().join("\n").into_bytes();
                    }
                    files.insert(path.strip_prefix(root).unwrap().to_owned(), bytes);
                }
            }
        }

        let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/rnaseq-spill");
        let temp = ScratchDir::new().unwrap();
        let out = temp.0.join("out");
        let paths =
            ["index", "tiny.fa", "tiny.gtf", "r1.fq.gz", "r2.fq.gz"].map(|name| fixture.join(name));
        let [index, fasta, gtf, r1, r2] = paths.each_ref().map(|path| path.to_str().unwrap());
        let argv = [
            "rnaseq",
            "--sample",
            "TINY",
            "--no-gpu",
            "--batch-size",
            "1",
            "--strandedness",
            "forward",
            "--emit-star-bams",
            "--genome-dir",
            index,
            "--fasta",
            fasta,
            "--gtf",
            gtf,
            "--r1",
            r1,
            "--r2",
            r2,
            "--outdir",
            out.to_str().unwrap(),
        ];
        let both = argv.into_iter().chain(["--spill", "--no-spill"]);
        assert!(TestCli::try_parse_from(both).is_err());

        let mut results = Vec::new();
        // With 24 threads the slowest QC consumers also split their work.
        for (threads, flag) in
            [("2", "--no-spill"), ("2", "--spill"), ("24", "--no-spill"), ("24", "--spill")]
        {
            let args = TestCli::try_parse_from(argv.into_iter().chain(["--threads", threads, flag]))
                .unwrap()
                .args;
            // One-pair STAR batches and a 1 KiB limit create multiple shards,
            // including equal-coordinate records from different shards.
            let mut run = Run::new(&args.outdir, false, "rnaseq", None, None, None);
            args.run_with_shard_limit(1 << 10, &mut run).unwrap();
            let bam = out.join("star_salmon/TINY.markdup.sorted.bam");
            let records = bmb_io::bam::RecordSet::load(&bam, 1).unwrap();
            assert_eq!(records.len(), 84);
            assert_eq!(
                records.header.text.split(|&b| b == b'\n').next().unwrap(),
                b"@HD\tVN:1.6\tSO:coordinate"
            );
            let mut files = BTreeMap::new();
            outputs(&out, &out, &mut files);
            let featurecounts = &files[Path::new("star_salmon/featurecounts/TINY.featureCounts.tsv")];
            let command = featurecounts.split(|&b| b == b'\n').next().unwrap();
            let stock_threads = b"\"-T\" \"6\"";
            assert!(command.windows(stock_threads.len()).any(|w| w == stock_threads));
            let curve = &files[Path::new(
                "star_salmon/rseqc/junction_saturation/TINY.junctionSaturation_summary.txt",
            )];
            assert_eq!(curve.iter().filter(|&&b| b == b'\n').count(), 21);
            results.push(files);
            fs::remove_dir_all(&out).unwrap();
        }
        let (first, others) = results.split_first().unwrap();
        assert_eq!(first.len(), 75);
        for other in others {
            assert_eq!(
                first.keys().collect::<Vec<_>>(),
                other.keys().collect::<Vec<_>>()
            );
            for (path, bytes) in first {
                assert!(bytes == &other[path], "output differs: {}", path.display());
            }
        }
    }

    #[test]
    fn samplesheet_spill_publishes_cohort_and_sample_reports() {
        let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/rnaseq-spill");
        let temp = ScratchDir::new().unwrap();
        let out = temp.0.join("out");
        let sheet = temp.0.join("samplesheet.csv");
        let r1 = fixture.join("r1.fq.gz");
        let r2 = fixture.join("r2.fq.gz");
        fs::write(&sheet, format!(
            "sample,fastq_1,fastq_2,strandedness,group,unused\n2,{0},{1},auto,b,NA\n10,{0},{1},forward,a,NA\n2,{0},{1},auto,b,NA\n",
            r1.display(), r2.display(),
        )).unwrap();
        let paths = ["index", "tiny.fa", "tiny.gtf"].map(|name| fixture.join(name));
        let [index, fasta, gtf] = paths.each_ref().map(|path| path.to_str().unwrap());
        let args = TestCli::try_parse_from([
            "rnaseq", "--samplesheet", sheet.to_str().unwrap(), "--genome-dir", index,
            "--fasta", fasta, "--gtf", gtf, "--outdir", out.to_str().unwrap(),
            "--no-gpu", "--skip-qc", "--threads", "2", "--spill",
        ]).unwrap().args;
        let mut run = Run::new(&args.outdir, false, "rnaseq", None, None, None);
        args.run_with_shard_limit(1 << 10, &mut run).unwrap();
        let root = out.join("star_salmon");
        let counts = fs::read_to_string(root.join("salmon.merged.gene_counts.tsv")).unwrap();
        assert_eq!(counts.lines().next(), Some("gene_id\tgene_name\t10\t2"));
        for kind in ["gene", "transcript"] {
            assert!(root.join(format!("salmon.merged.{kind}.SummarizedExperiment.rds")).is_file());
        }
        for sample in ["10", "2"] {
            let dir = root.join(sample);
            for path in ["cmd_info.json", "aux_info/meta_info.json", "libParams/flenDist.txt", "logs/salmon_quant.log"] {
                assert!(dir.join(path).is_file());
            }
            let meta: serde_json::Value =
                serde_json::from_slice(&fs::read(dir.join("aux_info/meta_info.json")).unwrap()).unwrap();
            assert_eq!(meta["incomplete_meta_info_fields"][0]["field"], "alignment_provenance");
        }
    }

    #[test]
    fn cli_single_sample_mode_backward_compatible() {
        let args = parse_cli(&[
            "--sample",
            "SAMPLE_A",
            "--r1",
            "/data/a_1.fastq.gz",
            "--r2",
            "/data/a_2.fastq.gz",
        ])
        .unwrap();
        let resolved = args.resolve_samples().unwrap();
        assert_eq!(
            resolved,
            vec![samplesheet::SampleInput {
                name: "SAMPLE_A".to_owned(),
                r1: vec![PathBuf::from("/data/a_1.fastq.gz")],
                r2: vec![PathBuf::from("/data/a_2.fastq.gz")],
                strandedness: Strandedness::Auto,
            }]
        );

        let rev = parse_cli(&[
            "--sample",
            "SAMPLE_A",
            "--r1",
            "/data/a_1.fastq.gz",
            "--r2",
            "/data/a_2.fastq.gz",
            "--strandedness",
            "reverse",
        ])
        .unwrap();
        assert_eq!(
            rev.resolve_samples().unwrap()[0].strandedness,
            Strandedness::Reverse
        );
    }

    #[test]
    fn cli_samplesheet_mode_and_mutual_exclusion() {
        let scratch = ScratchDir::new().unwrap();
        let sheet = scratch.0.join("samplesheet.csv");
        fs::write(
            &sheet,
            concat!(
                "sample,fastq_1,fastq_2,strandedness\n",
                "SAMPLE_A,/data/a_1.fastq.gz,/data/a_2.fastq.gz,auto\n",
                "SAMPLE_B,/data/b_1.fastq.gz,/data/b_2.fastq.gz,reverse\n",
            ),
        )
        .unwrap();
        let sheet_str = sheet.to_str().unwrap();

        let args = parse_cli(&["--samplesheet", sheet_str]).unwrap();
        let resolved = args.resolve_samples().unwrap();
        assert_eq!(resolved.len(), 2);
        assert_eq!(resolved[0].name, "SAMPLE_A");
        assert_eq!(resolved[1].name, "SAMPLE_B");
        assert_eq!(resolved[1].strandedness, Strandedness::Reverse);

        // Mutual exclusion with --sample, --r1, --r2, and --strandedness.
        for conflict in [
            vec!["--samplesheet", sheet_str, "--sample", "S1"],
            vec!["--samplesheet", sheet_str, "--r1", "/data/a_1.fastq.gz"],
            vec!["--samplesheet", sheet_str, "--r2", "/data/a_2.fastq.gz"],
            vec!["--samplesheet", sheet_str, "--strandedness", "reverse"],
        ] {
            assert!(
                parse_cli(&conflict).is_err(),
                "expected CLI conflict for {conflict:?}"
            );
        }

        // Neither --samplesheet nor complete single-sample args.
        for incomplete in [
            vec![],
            vec!["--sample", "S1"],
            vec!["--sample", "S1", "--r1", "/data/a_1.fastq.gz"],
        ] {
            assert!(
                parse_cli(&incomplete).is_err(),
                "expected missing-argument error for {incomplete:?}"
            );
        }
    }
}
