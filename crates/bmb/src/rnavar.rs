//! Single-process RNA-seq short variant calling:
//!
//!   FASTQ(s) → STAR 2.7.11b two-pass (GB10 GPU / CPU) → coordinate sort
//!            → GATK MarkDuplicates → SplitNCigarReads (in-memory)
//!            → BaseRecalibrator + ApplyBQSR (in-memory)
//!            → HaplotypeCaller (`--dont-use-soft-clipped-bases`, `--call-conf 20`)
//!            → VariantFiltration (`SnpCluster` 3/35, `FS > 30.0`, `QD < 2.0`)
//!
//! Also supports `--bam` (resume after MarkDuplicates) and `--split-bam`
//! (resume after SplitNCigarReads) for stage-boundary golden gating.

use crate::exit_status::Error as CliError;
use crate::run_summary::{self, Device, Run, Stages};
use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, Read, Write};
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::Args as ClapArgs;
use bmb_hc::caller::{Context, header_meta};
use bmb_hc::dbsnp::Dbsnp;
use bmb_hc::jrandom::JavaRandom;
use bmb_hc::reads::{Interval, Intervals, read_stream};
use bmb_hc::variant_filtration::{self, Options as VfOptions};
use bmb_hc::vcf::{Header as VcfHeader, write_vcf_gz, write_vcf_gz_with_filters};
use bmb_io::bam::{self, Header, RecordSet, RecordView};
use bmb_io::fasta::Fasta;
use bmb_io::gzip::GzReader;
use bmb_io::htsjdk_index::write_tbi_htsjdk_vcf;
use bmb_io::samtools_bai::write_from_bam_threads;
use bmb_markdup::{MarkdupCompat, Options as MarkdupOptions, mark_sets_with_compat};
use bmb_splitncigar::Options as SplitOptions;
use bmb_star::bam::{build_genomic_header, encode_mapped_read_bam};
use bmb_star::fastq::DiskFastxSource;
use bmb_star::filter::MapOutcome;
use bmb_star::index::StarIndex;
use bmb_star::params::{StarParams, TwoPassMode};
use bmb_star::runner::{MappingOptions, run_alignment_with_options};
use bmb_star::seed::{EncodedRead, GpuSeedBatcher, WaveSeedBatcher};
use bmb_star::sink::{AlignOutputSink, MappedRead};
use bmb_star::transcriptome::Transcriptome;
use rayon::prelude::*;

#[derive(ClapArgs, Debug)]
pub struct Args {
    /// Sample name (used for @RG ID/SM, VCF sample column, and output filenames).
    #[arg(long)]
    pub sample: String,

    /// Read 1 FASTQ (plain or .gz). Required unless --bam or --split-bam is given.
    #[arg(
        long,
        required_unless_present_any = ["bam", "split_bam"],
        conflicts_with_all = ["bam", "split_bam"]
    )]
    pub r1: Option<PathBuf>,

    /// Read 2 FASTQ (plain or .gz) for paired-end input.
    #[arg(long, conflicts_with_all = ["bam", "split_bam"])]
    pub r2: Option<PathBuf>,

    /// STAR genome index directory (required when starting from FASTQs).
    #[arg(long, required_unless_present_any = ["bam", "split_bam"])]
    pub genome_dir: Option<PathBuf>,

    /// Resume from a coordinate-sorted MarkDuplicates BAM (skips STAR + MarkDuplicates).
    #[arg(long, conflicts_with = "split_bam")]
    pub bam: Option<PathBuf>,

    /// Resume from an already SplitNCigarReads-processed BAM (skips STAR + MarkDuplicates + SplitNCigarReads).
    #[arg(long)]
    pub split_bam: Option<PathBuf>,

    /// Reference FASTA for SplitNCigarReads, BQSR, and HaplotypeCaller.
    #[arg(long)]
    pub fasta: PathBuf,

    /// Gene annotation GTF (used for STAR SJDB and to derive exon intervals when --intervals is omitted).
    #[arg(long)]
    pub gtf: Option<PathBuf>,

    /// Target BED for SplitNCigarReads, BQSR, and HaplotypeCaller (overrides GTF exons).
    #[arg(long)]
    pub intervals: Option<PathBuf>,

    /// Known-sites VCFs for BaseRecalibrator (repeatable; skips BQSR when omitted or --skip-bqsr).
    #[arg(long = "known-sites")]
    pub known_sites: Vec<PathBuf>,

    /// Optional known-sites binary cache for BaseRecalibrator.
    #[arg(long)]
    pub known_sites_cache: Option<PathBuf>,

    /// Skip BaseRecalibrator + ApplyBQSR and run HaplotypeCaller directly on SplitNCigarReads output.
    #[arg(long)]
    pub skip_bqsr: bool,

    /// dbSNP VCF.gz for HaplotypeCaller rsID annotation.
    #[arg(long)]
    pub dbsnp: Option<PathBuf>,

    /// Output directory (nf-core/rnavar layout: preprocessing/<sample>/ and variant_calling/<sample>/).
    #[arg(long)]
    pub outdir: PathBuf,

    /// Sequencing platform for STAR @RG PL tag (nf-core/rnavar default: illumina).
    #[arg(long, default_value = "illumina")]
    pub seq_platform: String,

    /// HaplotypeCaller --standard-min-confidence-threshold-for-calling (nf-core/rnavar default: 20.0).
    #[arg(long, default_value_t = 20.0)]
    pub call_conf: f64,

    /// VariantFiltration --cluster-size (nf-core/rnavar default: 3).
    #[arg(long, default_value_t = 3)]
    pub cluster_size: usize,

    /// VariantFiltration --cluster-window-size (nf-core/rnavar default: 35; 0 disables SnpCluster).
    #[arg(long, default_value_t = 35)]
    pub cluster_window: i64,

    /// VariantFiltration FS > threshold (nf-core/rnavar default: 30.0).
    #[arg(long, default_value_t = 30.0)]
    pub fs_filter: f64,

    /// VariantFiltration QD < threshold (nf-core/rnavar default: 2.0).
    #[arg(long, default_value_t = 2.0)]
    pub qd_filter: f64,

    /// Skip VariantFiltration (emit only raw HaplotypeCaller VCF).
    #[arg(long)]
    pub skip_variant_filtration: bool,

    /// Also write intermediate SplitNCigarReads BAM + BAI under preprocessing/<sample>/.
    #[arg(long)]
    pub save_split_bam: bool,

    /// Disable GPU acceleration for STAR wavefront seeding.
    #[arg(long)]
    pub no_gpu: bool,

    /// Opt in to GPU PairHMM in HaplotypeCaller (defaults to CPU PairHMM).
    #[arg(long)]
    pub hc_gpu: bool,

    /// Worker threads (default: 20).
    #[arg(long, default_value_t = 20)]
    pub threads: usize,

    /// Disable the run.json summary.
    #[arg(long = run_summary::NO_SUMMARY_FLAG)]
    no_run_json: bool,
}

struct StageTimer<'a> {
    total: Instant,
    step: Instant,
    stages: &'a mut Stages,
}

impl<'a> StageTimer<'a> {
    fn new(stages: &'a mut Stages) -> Self {
        let now = Instant::now();
        Self {
            total: now,
            step: now,
            stages,
        }
    }

    fn begin(&mut self, name: &str) {
        self.stages.begin(name);
    }

    fn lap(&mut self, name: impl Into<String>) {
        let d = self.step.elapsed();
        let name = name.into();
        eprintln!("rnavar stage {name}: {:.2}s", d.as_secs_f64());
        self.stages.record(name, d);
        self.step = Instant::now();
    }

    fn print_summary(&self) {
        eprintln!("=== rnavar timing breakdown ===");
        for row in self.stages.rows() {
            eprintln!("  {:<36} {:7.2}s", row.name, row.wall.as_secs_f64());
        }
        eprintln!(
            "  {:<36} {:7.2}s",
            "TOTAL",
            self.total.elapsed().as_secs_f64()
        );
        if let Some(rss_gib) = peak_rss_gib() {
            eprintln!("  {:<36} {:6.2} GiB", "PEAK RSS", rss_gib);
        }
    }
}

/// Genomic-only `AlignOutputSink` for STAR 2.7.11b two-pass alignment (no transcriptome encoding).
struct GenomicSink<'a> {
    pool: &'a rayon::ThreadPool,
    genomic: Vec<u8>,
}

impl<'a> GenomicSink<'a> {
    fn new(pool: &'a rayon::ThreadPool) -> Self {
        Self {
            pool,
            genomic: Vec::new(),
        }
    }

    fn into_record_set(self) -> io::Result<RecordSet> {
        RecordSet::from_stream(self.genomic)
    }
}

impl AlignOutputSink for GenomicSink<'_> {
    fn on_start(
        &mut self,
        index: &StarIndex,
        _transcriptome: Option<&Transcriptome>,
        params: &StarParams,
    ) -> io::Result<()> {
        let header = build_genomic_header(index, params);
        header.write(&mut self.genomic)
    }

    fn on_batch(
        &mut self,
        reads: &[EncodedRead],
        mapped: &[MappedRead],
        index: &StarIndex,
        _transcriptome: Option<&Transcriptome>,
        params: &StarParams,
    ) -> io::Result<()> {
        let chunk_len = (mapped.len() / self.pool.current_num_threads().saturating_mul(2)).max(64);
        let chunks: Vec<Vec<u8>> = self.pool.install(|| {
            mapped
                .par_chunks(chunk_len)
                .map(|chunk| {
                    let mut out = Vec::with_capacity(chunk.len() * 160);
                    for mr in chunk.iter().filter(|m| m.outcome == MapOutcome::Mapped) {
                        encode_mapped_read_bam(
                            &reads[mr.read_idx],
                            &mr.genomic,
                            index,
                            params,
                            &mut out,
                        );
                    }
                    out
                })
                .collect()
        });
        for c in chunks {
            self.genomic.extend_from_slice(&c);
        }
        Ok(())
    }

    fn finish(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl Args {
    pub fn cli(&self) -> std::process::ExitCode {
        let mut run = Run::new(&self.outdir, !self.no_run_json, "rnavar", Some("gatk"), Some("reference-parity"), self.fasta.parent());
        let result = self.run(&mut run);
        run.finish("rnavar", result)
    }

    fn run(&self, run: &mut Run) -> Result<(), CliError> {
        let mut paths: Vec<_> = self.r1.iter().chain(&self.r2).chain(&self.bam).chain(&self.split_bam)
            .chain(&self.gtf).chain(&self.intervals).chain(&self.dbsnp).chain([&self.fasta])
            .cloned().collect();
        paths.push(run_summary::with_suffix(&self.fasta, ".fai"));
        if let Some(dbsnp) = &self.dbsnp {
            paths.push(run_summary::with_suffix(dbsnp, ".tbi"));
        }
        if !self.skip_bqsr {
            paths.extend(self.known_sites.iter().cloned());
        }
        if let Some(dir) = &self.genome_dir {
            paths.extend(run_summary::star_index_files(dir));
        }
        crate::pipeline::check_identifier("--sample", &self.sample).map_err(CliError::input)?;
        run_summary::check_inputs(run, &paths)?;
        run.device = Some(Device::cpu());
        let threads = self.threads.max(1);
        let mut timer = StageTimer::new(&mut run.stages);
        timer.begin("output-setup");

        let preproc_dir = self.outdir.join("preprocessing").join(&self.sample);
        let calling_dir = self.outdir.join("variant_calling").join(&self.sample);
        fs::create_dir_all(&preproc_dir)?;
        fs::create_dir_all(&calling_dir)?;

        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(io::Error::other)?;

        // Start from FASTQ, a markdup BAM, or an already-split BAM. Resolve
        // targets before any splitting so both passes see the same reads.
        let (fasta, split_set, intervals_bed, intervals) = if let Some(split_bam) = &self.split_bam {
            timer.begin("FASTA load");
            let mut fasta = Fasta::load(&self.fasta, threads)?;
            fasta.normalize_gatk_reference()?;
            timer.lap("FASTA load");
            timer.begin("load split BAM");
            let set = RecordSet::load(split_bam, threads)?;
            timer.lap("load split BAM");
            timer.begin("target intervals");
            let (bed, intervals) = self.load_intervals(&set.header, &preproc_dir)?;
            (fasta, set, bed, intervals)
        } else if let Some(md_bam) = &self.bam {
            timer.begin("FASTA load");
            let mut fasta = Fasta::load(&self.fasta, threads)?;
            timer.lap("FASTA load");
            timer.begin("load markdup BAM");
            let md_set = RecordSet::load(md_bam, threads)?;
            timer.lap("load markdup BAM");
            timer.begin("target intervals");
            let (bed, intervals) = self.load_intervals(&md_set.header, &preproc_dir)?;
            timer.begin("SplitNCigarReads");
            let (split_set, summary) = self.split_markdup(&md_set, &mut fasta, &intervals, threads)?;
            eprintln!(
                "split-n-cigar: {} in → {} out ({} mate-changed reads)",
                summary.input_records, summary.output_records, summary.mate_changed_reads
            );
            drop(md_set);
            timer.lap("SplitNCigarReads");
            (fasta, split_set, bed, intervals)
        } else {
            let r1 = self.r1.as_ref().expect("clap required_unless_present_any");
            let genome_dir = self
                .genome_dir
                .as_ref()
                .expect("clap required_unless_present_any");

            let star_prefix = preproc_dir.join(format!("{}.", self.sample));
            let mut params = StarParams {
                genome_dir: genome_dir.clone(),
                sjdb_gtf_file: self.gtf.clone(),
                out_file_name_prefix: path_str(&star_prefix)?.to_owned(),
                run_thread_n: threads,
                twopass_mode: TwoPassMode::Basic,
                quant_tr_sam: false,
                ..StarParams::default()
            };
            params.set_rg_line(&[
                format!("ID:{}", self.sample),
                format!("SM:{}", self.sample),
                format!("PL:{}", self.seq_platform),
            ]);
            params.finalize_sam_attributes();

            timer.begin("STAR index load");
            let mut index = StarIndex::load(genome_dir, &mut params)?;
            timer.lap("STAR index load");

            timer.begin("STAR two-pass alignment");
            let mut fastq_paths = vec![r1.clone()];
            if let Some(r2) = &self.r2 {
                fastq_paths.push(r2.clone());
            }
            let mut source = DiskFastxSource::new(fastq_paths)?;
            let mut sink = GenomicSink::new(&pool);
            let use_star_gpu =
                cfg!(all(feature = "cuda", not(feature = "hip"))) && !self.no_gpu;
            let gpu_backend = use_star_gpu.then(GpuSeedBatcher::new).transpose().map_err(CliError::environment)?;
            let map_opts = MappingOptions {
                batch_size: NonZeroUsize::new(if use_star_gpu { 65536 } else { 16384 }).unwrap(),
                wavefront: gpu_backend.as_ref().map(|g| g as &dyn WaveSeedBatcher),
            };
            let alignment = run_alignment_with_options(
                &mut index,
                &mut params,
                &mut source,
                &mut sink,
                true,
                map_opts,
            )?;
            drop(index);
            drop(source);
            if let Some(pass1) = alignment.pass1_timing {
                eprintln!(
                    "STAR pass 1 {:.2}s, SJDB insert {:.2}s, pass 2 {:.2}s",
                    pass1.wall.as_secs_f64(),
                    alignment.sjdb_insert_time.as_secs_f64(),
                    alignment.final_pass_timing.wall.as_secs_f64()
                );
            }
            let unsorted = sink.into_record_set()?;
            timer.lap("STAR two-pass alignment");

            timer.begin("coordinate sort");
            let sorted = coordinate_sort(unsorted, &pool)?;
            timer.lap("coordinate sort");

            timer.begin("MarkDuplicates");
            let md_bam_path = preproc_dir.join(format!("{}.md.bam", self.sample));
            let md_bai_path = preproc_dir.join(format!("{}.md.bam.bai", self.sample));
            let md_metrics_path = preproc_dir.join(format!("{}.md.metrics.txt", self.sample));
            let compat = MarkdupCompat::Gatk4620;
            let md_opts = MarkdupOptions {
                inputs: Vec::new(),
                output: md_bam_path.clone(),
                metrics: md_metrics_path,
                pg_version: compat.default_pg_version().to_owned(),
                pg_command_line: format!("bmb rnavar --sample {}", self.sample),
                threads,
            };
            let (md_set, _metrics) = mark_sets_with_compat(vec![sorted], &md_opts, compat)?;
            timer.lap("MarkDuplicates");

            timer.begin("FASTA load");
            let mut fasta = Fasta::load(&self.fasta, threads)?;
            timer.lap("FASTA load");
            timer.begin("target intervals");
            let (bed, intervals) = self.load_intervals(&md_set.header, &preproc_dir)?;

            // Write published md.bam + md.bam.bai concurrently while running SplitNCigarReads in memory.
            timer.begin("SplitNCigarReads");
            let (split_set, summary) = std::thread::scope(|scope| -> io::Result<_> {
                let md_ref = &md_set;
                let bam_path = &md_bam_path;
                let bai_path = &md_bai_path;
                let writer = scope.spawn(move || -> io::Result<()> {
                    md_ref.write_bam_with_header(bam_path, threads)?;
                    write_from_bam_threads(bam_path, bai_path, threads)
                });
                let split_res = self.split_markdup(md_ref, &mut fasta, &intervals, threads);
                writer
                    .join()
                    .map_err(|_| io::Error::other("md.bam writer thread panicked"))??;
                split_res
            })?;
            eprintln!(
                "split-n-cigar: {} in → {} out ({} mate-changed reads)",
                summary.input_records, summary.output_records, summary.mate_changed_reads
            );
            drop(md_set);
            timer.lap("SplitNCigarReads (+ md.bam/bai)");
            (fasta, split_set, bed, intervals)
        };

        if self.save_split_bam {
            timer.begin("write splitncigarreads.bam/bai");
            let split_path = preproc_dir.join(format!("{}.splitncigarreads.bam", self.sample));
            let split_bai = preproc_dir.join(format!("{}.splitncigarreads.bam.bai", self.sample));
            split_set.write(&split_path, threads)?;
            write_from_bam_threads(&split_path, &split_bai, threads)?;
            timer.lap("write splitncigarreads.bam/bai");
        }

        // BaseRecalibrator + ApplyBQSR (in-memory).
        let recal_bam_path = preproc_dir.join(format!("{}.recal.bam", self.sample));
        let recal_bai_path = preproc_dir.join(format!("{}.recal.bam.bai", self.sample));
        let recal_table_path = preproc_dir.join(format!("{}.recal.table", self.sample));

        let run_bqsr = !self.skip_bqsr && !self.known_sites.is_empty();
        let (hc_set, write_recal_bam) = if run_bqsr {
            timer.begin("BaseRecalibrator + ApplyBQSR");
            let bqsr_opts = bmb_bqsr::Options {
                input: PathBuf::new(),
                reference: self.fasta.clone(),
                known_sites: self.known_sites.clone(),
                intervals: intervals_bed.clone(),
                scatter: None,
                known_sites_cache: self.known_sites_cache.clone(),
                output_table: recal_table_path,
                output_bam: Some(recal_bam_path.clone()),
                pg_command_line: format!("bmb rnavar ApplyBQSR --sample {}", self.sample),
                threads,
            };
            let recal_set = bmb_bqsr::run_on_rnavar_set(&split_set, &bqsr_opts)?;
            drop(split_set);
            timer.lap("BaseRecalibrator + ApplyBQSR");
            (recal_set, true)
        } else {
            (split_set, false)
        };

        // HaplotypeCaller overlaps recal.bam + recal.bam.bai writing when BQSR ran.
        timer.begin("HaplotypeCaller");
        let HeaderContigs { names, lens, .. } = header_contigs(&hc_set.header)?;
        for (i, name) in names.iter().enumerate() {
            if fasta.index.get(i).map(|e| &e.name) != Some(name) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "FASTA and BAM contig order differ",
                ).into());
            }
        }
        let sample_name = header_rg_sm(&hc_set.header).unwrap_or_else(|| self.sample.clone());
        let dbsnp = self.dbsnp.as_deref().map(Dbsnp::open).transpose()?;
        let stream = read_stream(&hc_set, &intervals, &lens)?;
        let reference = |contig: usize, pos: i64| fasta.contig(contig)[(pos - 1) as usize];
        let contig_bases = |contig: usize| fasta.contig(contig);
        let ctx = Context {
            contig_names: names.clone(),
            contig_lens: lens.clone(),
            reference: &contig_bases,
            dbsnp: dbsnp.as_ref(),
            dont_use_soft_clipped_bases: true,
            stand_call_conf: self.call_conf,
            disable_gpu: self.no_gpu || !self.hc_gpu,
        };

        let (traversal, records, hc_timing) = std::thread::scope(|scope| -> io::Result<_> {
            let recal_writer = write_recal_bam.then(|| {
                let set_ref = &hc_set;
                let bam_path = &recal_bam_path;
                let bai_path = &recal_bai_path;
                scope.spawn(move || -> io::Result<()> {
                    set_ref.write(bam_path, threads)?;
                    write_from_bam_threads(bam_path, bai_path, threads)
                })
            });
            let hc_res = bmb_hc::caller::run_with_rng(
                &ctx,
                &hc_set,
                &stream,
                &intervals.unpadded,
                &reference,
                threads,
                &mut JavaRandom::gatk(),
            );
            if let Some(writer) = recal_writer {
                writer
                    .join()
                    .map_err(|_| io::Error::other("recal.bam writer thread panicked"))??;
            }
            hc_res
        })?;
        drop(hc_set);
        eprintln!(
            "haplotypecaller: {} active regions, {} variant records (finalize {:.1}s, asm {:.1}s, lk {:.1}s, call {:.1}s, ann {:.1}s summed)",
            traversal.regions.len(),
            records.len(),
            hc_timing[0].as_secs_f64(),
            hc_timing[1].as_secs_f64(),
            hc_timing[3].as_secs_f64(),
            hc_timing[5].as_secs_f64(),
            hc_timing[6].as_secs_f64(),
        );
        timer.lap(if write_recal_bam {
            "HaplotypeCaller (+ recal.bam/bai)"
        } else {
            "HaplotypeCaller"
        });

        timer.begin("VariantFiltration + VCF/TBI");
        let vcf_header = VcfHeader {
            meta: header_meta(&format!(
                r#"GATKCommandLine=<ID=HaplotypeCaller,CommandLine="bmb rnavar --dont-use-soft-clipped-bases --call-conf {}",Version="4.6.2.0",Date="">"#,
                self.call_conf
            )),
            contigs: names
                .iter()
                .cloned()
                .zip(lens.iter().map(|&len| len as u64))
                .collect(),
            sample: sample_name,
        };

        let raw_vcf = calling_dir.join(format!("{}.haplotypecaller.vcf.gz", self.sample));
        let raw_tbi = calling_dir.join(format!("{}.haplotypecaller.vcf.gz.tbi", self.sample));
        write_vcf_gz(File::create(&raw_vcf)?, &vcf_header, &records, threads)?;
        write_tbi_htsjdk_vcf(&raw_vcf, &raw_tbi)?;

        // VariantFiltration (in-memory).
        if !self.skip_variant_filtration {
            let vf_opts = VfOptions::rnavar(
                self.cluster_size,
                self.cluster_window,
                Some(self.fs_filter),
                Some(self.qd_filter),
            );
            let (filters, vf_summary) = variant_filtration::filter_records(&records, &vf_opts);
            let filtered_hdr = variant_filtration::filtered_header(&vcf_header, &vf_opts);
            let filt_vcf =
                calling_dir.join(format!("{}.haplotypecaller.filtered.vcf.gz", self.sample));
            let filt_tbi = calling_dir.join(format!(
                "{}.haplotypecaller.filtered.vcf.gz.tbi",
                self.sample
            ));
            write_vcf_gz_with_filters(
                File::create(&filt_vcf)?,
                &filtered_hdr,
                &records,
                &filters,
                threads,
            )?;
            write_tbi_htsjdk_vcf(&filt_vcf, &filt_tbi)?;
            eprintln!(
                "variant-filtration: {} total, {} PASS, {} filtered ({} SnpCluster)",
                vf_summary.total, vf_summary.pass, vf_summary.filtered, vf_summary.snp_cluster
            );
        }
        timer.lap("VariantFiltration + VCF/TBI");

        timer.print_summary();
        Ok(())
    }

    fn split_markdup(
        &self,
        md_set: &RecordSet,
        fasta: &mut Fasta,
        intervals: &Intervals,
        threads: usize,
    ) -> io::Result<(RecordSet, bmb_splitncigar::Summary)> {
        let opts = SplitOptions {
            threads,
            pg_command_line: format!("bmb rnavar SplitNCigarReads --sample {}", self.sample),
            ..SplitOptions::default()
        };
        if self.intervals.is_none() && self.gtf.is_none() {
            return bmb_splitncigar::split_record_set(md_set, fasta, &opts);
        }
        bmb_splitncigar::split_record_set_filtered(md_set, fasta, &opts, |read| {
            overlaps_split_target(read, &intervals.unpadded)
        })
    }

    fn load_intervals(&self, header: &Header, preproc_dir: &Path) -> io::Result<(PathBuf, Intervals)> {
        let bed = self.resolve_intervals(header, preproc_dir)?;
        let intervals = Intervals::from_bed(&bed, &header_contigs(header)?.raw)?;
        Ok((bed, intervals))
    }

    fn resolve_intervals(&self, header: &Header, preproc_dir: &Path) -> io::Result<PathBuf> {
        if let Some(bed) = &self.intervals {
            return Ok(bed.clone());
        }
        if let Some(gtf) = &self.gtf {
            let bed = preproc_dir.join(format!("{}.exons.bed", self.sample));
            write_merged_exon_bed(gtf, header, &bed)?;
            return Ok(bed);
        }
        let bed = preproc_dir.join(format!("{}.contigs.bed", self.sample));
        let mut out = io::BufWriter::new(File::create(&bed)?);
        for r in &header.refs {
            let name = std::str::from_utf8(&r.name).map_err(io::Error::other)?;
            writeln!(out, "{name}\t0\t{}", r.len)?;
        }
        out.flush()?;
        Ok(bed)
    }
}

/// htsjdk interval queries use the whole aligned span, including skips, and
/// query placed unmapped reads at their assigned position.
fn overlaps_split_target(read: RecordView<'_>, targets: &[Vec<Interval>]) -> bool {
    let Some(intervals) = targets.get(read.ref_id() as usize) else {
        return false;
    };
    let start = i64::from(read.pos()) + 1;
    if start <= 0 {
        return false;
    }
    let end = if read.flag() & 0x4 != 0 {
        start
    } else {
        start + i64::from(read.reference_length()) - 1
    };
    intervals
        .get(intervals.partition_point(|interval| interval.end < start))
        .is_some_and(|interval| interval.start <= end)
}

/// Coordinate-sort genomic BAM records in exact `samtools sort` order and update `@HD SO:coordinate`.
fn coordinate_sort(genomic: RecordSet, pool: &rayon::ThreadPool) -> io::Result<RecordSet> {
    let mut order: Vec<(u64, usize)> = pool.install(|| {
        (0..genomic.len())
            .into_par_iter()
            .map(|i| {
                RecordView::new(genomic.record(i)).map(|v| {
                    let key = (u64::from(v.ref_id() as u32) << 32)
                        | (u64::from(v.pos().wrapping_add(1) as u32) << 1)
                        | u64::from(v.flag() & 0x10 != 0);
                    (key, i)
                })
            })
            .collect::<io::Result<_>>()
    })?;
    pool.install(|| order.par_sort_unstable());

    let mut header = genomic.header.clone();
    let head_end = header
        .text
        .iter()
        .position(|&b| b == b'\n')
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing STAR BAM header"))?;
    header
        .text
        .splice(..head_end, b"@HD\tVN:1.4\tSO:coordinate".iter().copied());

    let mut encoded = Vec::with_capacity(genomic.bytes() + 256);
    header.write(&mut encoded)?;
    for (_, i) in order {
        bam::write_raw_record(&mut encoded, genomic.record(i))?;
    }
    drop(genomic);
    RecordSet::from_stream(encoded)
}

/// Extract all `exon` rows from a GTF (plain or `.gz`), drop contigs not in the BAM header
/// (matching `nf-core/rnavar` `GATK4_BEDTOINTERVALLIST --DROP_MISSING_CONTIGS TRUE`), sort
/// and merge overlapping intervals per contig in BAM dictionary order, and write a 0-based BED.
fn write_merged_exon_bed(gtf: &Path, header: &Header, out_bed: &Path) -> io::Result<()> {
    let mut contig_idx: HashMap<String, usize> = HashMap::with_capacity(header.refs.len());
    let mut names: Vec<String> = Vec::with_capacity(header.refs.len());
    for (i, r) in header.refs.iter().enumerate() {
        let name = std::str::from_utf8(&r.name)
            .map_err(io::Error::other)?
            .to_owned();
        contig_idx.insert(name.clone(), i);
        names.push(name);
    }
    let mut per_contig: Vec<Vec<(u64, u64)>> = vec![Vec::new(); names.len()];

    let mut reader = open_maybe_gz(gtf)?;
    let mut line = String::new();
    while reader.read_line(&mut line)? > 0 {
        if !line.starts_with('#') {
            let mut cols = line.split('\t');
            if let (Some(chrom), Some(_), Some(feature), Some(start_s), Some(end_s)) = (
                cols.next(),
                cols.next(),
                cols.next(),
                cols.next(),
                cols.next(),
            ) && feature == "exon"
                && let Some(&cid) = contig_idx.get(chrom)
                && let (Ok(start1), Ok(end1)) = (start_s.parse::<u64>(), end_s.parse::<u64>())
                && start1 >= 1
                && end1 >= start1
            {
                per_contig[cid].push((start1 - 1, end1));
            }
        }
        line.clear();
    }

    let mut out = io::BufWriter::new(File::create(out_bed)?);
    for (cid, ivs) in per_contig.iter_mut().enumerate() {
        if ivs.is_empty() {
            continue;
        }
        ivs.sort_unstable();
        let mut cur = ivs[0];
        for &(s, e) in &ivs[1..] {
            if s <= cur.1 {
                cur.1 = cur.1.max(e);
            } else {
                writeln!(out, "{}\t{}\t{}", names[cid], cur.0, cur.1)?;
                cur = (s, e);
            }
        }
        writeln!(out, "{}\t{}\t{}", names[cid], cur.0, cur.1)?;
    }
    out.flush()
}

fn open_maybe_gz(path: &Path) -> io::Result<BufReader<Box<dyn Read>>> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    drop(f);
    let inner: Box<dyn Read> = if n == 2 && magic == [0x1f, 0x8b] {
        Box::new(GzReader::open(path)?)
    } else {
        Box::new(File::open(path)?)
    };
    Ok(BufReader::with_capacity(1 << 20, inner))
}

struct HeaderContigs {
    names: Vec<String>,
    lens: Vec<i64>,
    raw: Vec<(Vec<u8>, i64)>,
}

fn header_contigs(header: &Header) -> io::Result<HeaderContigs> {
    let mut names = Vec::with_capacity(header.refs.len());
    let mut lens = Vec::with_capacity(header.refs.len());
    let mut raw = Vec::with_capacity(header.refs.len());
    for r in &header.refs {
        let name = std::str::from_utf8(&r.name)
            .map_err(io::Error::other)?
            .to_owned();
        raw.push((r.name.clone(), i64::from(r.len)));
        names.push(name);
        lens.push(i64::from(r.len));
    }
    Ok(HeaderContigs { names, lens, raw })
}

fn header_rg_sm(header: &Header) -> Option<String> {
    let text = std::str::from_utf8(&header.text).ok()?;
    for line in text.lines() {
        if let Some(rest) = line.strip_prefix("@RG\t") {
            for field in rest.split('\t') {
                if let Some(sm) = field.strip_prefix("SM:") {
                    return Some(sm.to_owned());
                }
            }
        }
    }
    None
}

fn path_str(path: &Path) -> io::Result<&str> {
    path.to_str()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "non-UTF-8 path"))
}

fn peak_rss_gib() -> Option<f64> {
    #[cfg(target_os = "linux")]
    {
        let status = fs::read_to_string("/proc/self/status").ok()?;
        for line in status.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:") {
                let kb: f64 = rest.split_whitespace().next()?.parse().ok()?;
                return Some(kb / (1024.0 * 1024.0));
            }
        }
        None
    }
    #[cfg(not(target_os = "linux"))]
    {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::Parser;
    use bmb_io::bam::{BinRule, Record, Reference};

    #[derive(Parser)]
    struct Command {
        #[command(flatten)]
        args: Args,
    }

    #[test]
    fn split_traversal_uses_unpadded_bed_spans_and_placed_unmapped_positions() {
        let dir = std::env::temp_dir().join(format!("bmb-rnavar-targets-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let ref_path = dir.join("ref.fa");
        fs::write(&ref_path, format!(">chr1\n{}\n", "A".repeat(100))).unwrap();
        fs::write(dir.join("ref.fa.fai"), "chr1\t100\t6\t100\t101\n").unwrap();
        let mut fasta = Fasta::load(&ref_path, 1).unwrap();
        let bed = dir.join("targets.bed");
        fs::write(&bed, "chr1\t14\t17\nchr1\t17\t20\n").unwrap();
        let mut args = Command::parse_from([
            "rnavar", "--sample", "fixture", "--bam", "fixture.md.bam",
            "--fasta", ref_path.to_str().unwrap(), "--outdir", dir.to_str().unwrap(),
            "--gtf", "unused.gtf", "--intervals", bed.to_str().unwrap(),
        ]).args;
        let header = Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n".to_vec(),
            refs: vec![Reference { name: b"chr1".to_vec(), len: 100 }],
        };
        let (resolved, targets) = args.load_intervals(&header, &dir).unwrap();
        assert_eq!(resolved, bed);
        assert_eq!(targets.unpadded, [vec![Interval { start: 15, end: 20 }]]);

        let mut stream = Vec::new();
        header.write(&mut stream).unwrap();
        let cases: &[(&[u8], i32, u16, &[u32], usize, bool)] = &[
            (b"skip", 10, 0, &[3 << 4, (8 << 4) | 3, 3 << 4], 6, true),
            (b"ends-before", 10, 0, &[4 << 4], 4, false),
            (b"placed-mate", 14, 0x85, &[], 4, true),
            (b"last-base", 19, 0, &[1 << 4], 1, true),
            (b"starts-after", 20, 0, &[4 << 4], 4, false),
            (b"unplaced", -1, 0x4, &[], 4, false),
        ];
        for &(name, pos, flag, cigar, len, expected) in cases {
            let record = Record {
                ref_id: if pos < 0 { -1 } else { 0 }, pos, flag, mapq: 60, cigar: cigar.to_vec(),
                next_ref_id: 0, next_pos: 17, tlen: 0, read_name: name.to_vec(),
                seq: vec![b'A'; len], qual: vec![30; len], tags: Vec::new(),
            };
            let mut raw = Vec::new();
            record.encode(BinRule::Htsjdk, &mut raw).unwrap();
            assert_eq!(overlaps_split_target(RecordView::new(&raw).unwrap(), &targets.unpadded), expected);
            bam::write_raw_record(&mut stream, &raw).unwrap();
        }
        let input = RecordSet::from_stream(stream).unwrap();
        let (split, summary) = args.split_markdup(&input, &mut fasta, &targets, 1).unwrap();
        assert_eq!(summary.input_records, 3);
        let mut names: Vec<_> = (0..split.len())
            .map(|i| RecordView::new(split.record(i)).unwrap().read_name())
            .collect();
        names.sort_unstable();
        assert_eq!(names, [b"last-base".as_slice(), b"placed-mate", b"skip", b"skip"]);

        let gtf = dir.join("exons.gtf");
        fs::write(&gtf, "chr1\tsrc\texon\t15\t20\t.\t+\t.\tgene_id \"x\";\n").unwrap();
        args.gtf = Some(gtf);
        args.intervals = None;
        let (derived, targets) = args.load_intervals(&header, &dir).unwrap();
        assert_eq!(targets.unpadded, [vec![Interval { start: 15, end: 20 }]]);
        assert_eq!(fs::read_to_string(derived).unwrap(), "chr1\t14\t20\n");

        args.gtf = None;
        let (whole, targets) = args.load_intervals(&header, &dir).unwrap();
        assert_eq!(fs::read_to_string(whole).unwrap(), "chr1\t0\t100\n");
        let (_, summary) = args.split_markdup(&input, &mut fasta, &targets, 1).unwrap();
        assert_eq!(summary.input_records, cases.len());
        fs::remove_dir_all(dir).unwrap();
    }
}
