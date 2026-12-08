use std::io;
use std::num::NonZeroUsize;
use std::path::PathBuf;
use std::time::Instant;

use clap::Args as ClapArgs;
use nomics_splitncigar::{Options, run_bam};

#[derive(ClapArgs)]
pub struct Args {
    /// Coordinate-sorted input BAM.
    #[arg(short = 'I', long)]
    input: PathBuf,
    /// Reference FASTA (requires `<reference>.fai`).
    #[arg(short = 'R', long)]
    reference: PathBuf,
    /// Output coordinate-sorted BAM.
    #[arg(short = 'O', long)]
    output: PathBuf,
    /// Refactor N-D-N CIGAR motifs to a single N before splitting.
    #[arg(long = "refactor-cigar-string")]
    refactor_ndn: bool,
    /// Skip the default MAPQ 255 -> 60 transform.
    #[arg(long = "skip-mapping-quality-transform")]
    skip_mq_transform: bool,
    /// Do not soft-clip mismatching intronic overhangs.
    #[arg(long = "do-not-fix-overhangs")]
    do_not_fix_overhangs: bool,
    /// Also split and overhang-clip secondary alignments (0x100).
    #[arg(long = "process-secondary-alignments")]
    process_secondary_alignments: bool,
    /// Maximum mismatches tolerated in an intronic overhang before soft-clipping.
    #[arg(long = "max-mismatches-in-overhang", default_value_t = 1)]
    max_mismatches_in_overhang: i32,
    /// Maximum overhang length (bp) considered for soft-clipping.
    #[arg(long = "max-bases-in-overhang", default_value_t = 40)]
    max_bases_in_overhang: i32,
    /// OverhangFixingManager queue high-water mark (GATK default 150000).
    #[arg(long = "max-reads-in-memory", default_value_t = 150_000)]
    max_reads_in_memory: usize,
    /// Do not write a companion htsjdk `.bai` index.
    #[arg(long = "no-index")]
    no_index: bool,
    /// Worker threads (defaults to available parallelism).
    #[arg(long)]
    threads: Option<NonZeroUsize>,
}

impl Args {
    pub fn run(self) -> io::Result<()> {
        let t0 = Instant::now();
        let threads = self
            .threads
            .map(NonZeroUsize::get)
            .unwrap_or_else(|| {
                std::thread::available_parallelism()
                    .map(NonZeroUsize::get)
                    .unwrap_or(1)
            });
        let opts = Options {
            refactor_ndn: self.refactor_ndn,
            skip_mq_transform: self.skip_mq_transform,
            max_reads_in_memory: self.max_reads_in_memory,
            max_mismatches_in_overhang: self.max_mismatches_in_overhang,
            max_bases_in_overhang: self.max_bases_in_overhang,
            do_not_fix_overhangs: self.do_not_fix_overhangs,
            process_secondary_alignments: self.process_secondary_alignments,
            create_index: !self.no_index,
            threads,
            pg_command_line: format!(
                "SplitNCigarReads --input {} --reference {} --output {}",
                self.input.display(),
                self.reference.display(),
                self.output.display()
            ),
        };
        let summary = run_bam(&self.input, &self.reference, &self.output, &opts)?;
        eprintln!(
            "split-n-cigar: {} -> {} records ({} overhang-clipped mates) in {:.2}s",
            summary.input_records,
            summary.output_records,
            summary.mate_changed_reads,
            t0.elapsed().as_secs_f64()
        );
        Ok(())
    }
}
