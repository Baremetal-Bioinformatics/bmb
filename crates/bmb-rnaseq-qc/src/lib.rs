#![forbid(unsafe_code)]

//! Exact, single-pass, in-memory implementation of the deterministic `nf-core/rnaseq 3.27.0`
//! (`star_salmon`) reference-prep, Salmon merge (`tximport`), combined `bigWig`,
//! `RSeQC 5.0.4`, and `dupRadar 1.38.0` stages.
//!
//! Specification: `docs/spec/rnaseq-qc-and-merge.md`.

pub mod bigwig;
pub mod dupradar;
pub mod r_fmt;
pub mod ref_prep;
pub mod rseqc;
pub mod tximport;
pub mod summarized_experiment;

use std::io;
use std::path::Path;
use std::time::{Duration, Instant};

use bmb_io::bam::{Header, RecordView};
use bmb_io::bamstream::BamStream;

use crate::bigwig::{BedGraphItem, CoverageAccumulator};
use crate::dupradar::{DupRadarAccumulator, DupRadarAnnotation, DupRadarConfig, DupRadarOutput};
use crate::rseqc::{RseqcAccumulator, RseqcBedModel, RseqcConfig, RseqcOutputs};

/// Configuration for the fused single-pass BAM QC & coverage sweep ([`RnaseqBamQc`]).
#[derive(Clone, Debug)]
pub struct RnaseqBamQcConfig {
    pub rseqc: RseqcConfig,
    pub dupradar: DupRadarConfig,
}

/// Fused single-pass streaming consumer over coordinate-sorted markdup BAM records
/// (from either a `BamStream` or an in-memory resident slice).
///
/// Simultaneously accumulates:
/// 1. Combined bigWig coverage (`bedtools genomecov -split -bg` + `bedClip`)
/// 2. All 7 `RSeQC 5.0.4` tools (`bam_stat`, `infer_experiment`, `inner_distance`,
///    `junction_annotation`, `junction_saturation`, `read_distribution`, `read_duplication`)
/// 3. `dupRadar 1.38.0` (4-way `Rsubread::featureCounts` + binomial logit GLM)
pub struct RnaseqBamQc<'a> {
    coverage: CoverageAccumulator,
    rseqc: RseqcAccumulator<'a>,
    dupradar: DupRadarAccumulator<'a>,
    records_processed: u64,
}

/// Finalized outputs and timing telemetry from [`RnaseqBamQc`].
pub struct RnaseqBamQcResult {
    /// C-locale sorted non-empty contigs ready for [`bigwig::write_bigwig`].
    pub coverage: Vec<(String, u32, Vec<BedGraphItem>)>,
    pub rseqc: RseqcOutputs,
    pub dupradar: DupRadarOutput,
    pub records_processed: u64,
    pub elapsed: Duration,
    pub peak_rss_bytes: Option<u64>,
}

impl<'a> RnaseqBamQc<'a> {
    /// Initialize the fused streaming consumer from a BAM header (or synthetic contig list).
    pub fn from_header(
        cfg: RnaseqBamQcConfig,
        header: &Header,
        bed_model: &'a RseqcBedModel,
        dupradar_ann: &'a DupRadarAnnotation,
    ) -> io::Result<Self> {
        let chroms: Vec<(String, u32)> = header
            .refs
            .iter()
            .map(|r| {
                let name = std::str::from_utf8(&r.name)
                    .map_err(|e| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("non-UTF-8 contig name in BAM header: {e}"),
                        )
                    })?
                    .to_owned();
                Ok((name, r.len))
            })
            .collect::<io::Result<_>>()?;
        Ok(Self::new(cfg, chroms, bed_model, dupradar_ann))
    }

    /// Initialize from an explicit `(chrom_name, chrom_len)` list (for resident in-memory
    /// alignments without a BAM file on disk).
    pub fn new(
        cfg: RnaseqBamQcConfig,
        chroms: Vec<(String, u32)>,
        bed_model: &'a RseqcBedModel,
        dupradar_ann: &'a DupRadarAnnotation,
    ) -> Self {
        let chrom_names: Vec<String> = chroms.iter().map(|(n, _)| n.clone()).collect();
        let coverage = CoverageAccumulator::new(chroms);
        let rseqc = RseqcAccumulator::new(cfg.rseqc, bed_model, &chrom_names);
        let dupradar = DupRadarAccumulator::new(cfg.dupradar, dupradar_ann, &chrom_names);
        Self {
            coverage,
            rseqc,
            dupradar,
            records_processed: 0,
        }
    }

    /// Feed one BAM record into all three consumers in a single pass.
    #[inline]
    pub fn push_record(&mut self, rec: RecordView<'_>) -> io::Result<()> {
        self.records_processed += 1;
        self.coverage.push_record(rec);
        self.rseqc.push_record(rec)?;
        self.dupradar.push_record(rec);
        Ok(())
    }

    /// The three consumers, to feed on separate threads instead of through
    /// [`Self::push_record`]. Each needs every record, in order.
    /// `records_processed` then stays zero.
    pub fn consumers(
        &mut self,
    ) -> (
        &mut CoverageAccumulator,
        &mut RseqcAccumulator<'a>,
        &mut DupRadarAccumulator<'a>,
    ) {
        (&mut self.coverage, &mut self.rseqc, &mut self.dupradar)
    }

    /// The three consumers, to finish separately instead of through
    /// [`Self::finish`].
    pub fn into_consumers(
        self,
    ) -> (
        CoverageAccumulator,
        RseqcAccumulator<'a>,
        DupRadarAccumulator<'a>,
    ) {
        (self.coverage, self.rseqc, self.dupradar)
    }

    /// Feed a slice of raw BAM record byte buffers (without `block_size` prefix), e.g. from
    /// an in-memory resident alignment buffer.
    pub fn push_raw_records(&mut self, raw_records: &[&[u8]]) -> io::Result<()> {
        for raw in raw_records {
            let rec = RecordView::new(raw)?;
            self.push_record(rec)?;
        }
        Ok(())
    }

    /// Finalize all consumers.
    pub fn finish(self) -> io::Result<RnaseqBamQcResult> {
        self.finish_with_start(Instant::now())
    }

    fn finish_with_start(self, start: Instant) -> io::Result<RnaseqBamQcResult> {
        let coverage = self.coverage.finish();
        let rseqc = self.rseqc.finish()?;
        let dupradar = self.dupradar.finish();
        Ok(RnaseqBamQcResult {
            coverage,
            rseqc,
            dupradar,
            records_processed: self.records_processed,
            elapsed: start.elapsed(),
            peak_rss_bytes: bmb_mem::peak_rss_bytes(),
        })
    }

    /// Convenience helper: stream a coordinate-sorted BAM file with parallel BGZF inflation
    /// and execute bigWig coverage + all 7 RSeQC tools + 4-way dupRadar in a single pass.
    pub fn run_bam(
        bam_path: &Path,
        inflate_threads: usize,
        cfg: RnaseqBamQcConfig,
        bed_model: &'a RseqcBedModel,
        dupradar_ann: &'a DupRadarAnnotation,
    ) -> io::Result<RnaseqBamQcResult> {
        let start = Instant::now();
        let mut stream = BamStream::open(bam_path, 8192, 4, inflate_threads.max(1))?;
        let mut qc = Self::from_header(cfg, &stream.header, bed_model, dupradar_ann)?;
        while let Some(batch) = stream.next_batch()? {
            for i in 0..batch.len() {
                let rec = RecordView::new(batch.record(i))?;
                qc.push_record(rec)?;
            }
        }
        qc.finish_with_start(start)
    }
}
