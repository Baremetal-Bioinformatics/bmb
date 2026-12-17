//! Pluggable STAR alignment output sinks (`AlignOutputSink`).
//!
//! Decouples alignment & transcriptome projection from serialization so `bmb-star` can:
//! - Write BGZF BAM files to disk ([`DiskBamSink`]) for standalone gating (`Aligned.out.bam`
//!   and `Aligned.toTranscriptome.out.bam`).
//! - Stream structured genomic & transcriptome alignments directly in memory (via custom
//!   [`AlignOutputSink`] implementations or [`CollectingAlignSink`]) into `bmb-quant`,
//!   `bmb-markdup`, and `RnaseqBamQc` with zero intermediate BAM disk I/O.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;

use bmb_io::bam::Header;
use bmb_io::bgzf::ParallelBgzfWriter;
use rayon::prelude::*;

use crate::bam::{
    build_genomic_header, build_transcriptome_header, encode_mapped_read_bam,
    encode_mapped_read_transcriptome_bam,
};
use crate::filter::MapOutcome;
use crate::index::StarIndex;
use crate::params::StarParams;
use crate::seed::EncodedRead;
use crate::stitch::Transcript;
use crate::projection::Projections;
use crate::transcriptome::Transcriptome;

/// Per-read alignment outputs delivered in deterministic input read order to [`AlignOutputSink`].
#[derive(Debug, Clone)]
pub struct MappedRead {
    /// Index into the current batch's `&[EncodedRead]`.
    pub read_idx: usize,
    /// Mapping outcome (`Mapped` vs unmapped category).
    pub outcome: MapOutcome,
    /// Selected genomic alignments (`trMult[0..nTr]`), when requested and mapped.
    pub genomic: Vec<Transcript>,
    /// Projected transcriptome alignments (`alignT[0..nAlignT]`) with `primary_flag` already
    /// assigned in exact input read order by `mt19937`, when requested, enabled, and mapped.
    pub transcriptome: Projections,
}

impl MappedRead {
    pub(crate) fn empty() -> Self {
        Self {
            read_idx: 0,
            outcome: MapOutcome::UnmappedOther,
            genomic: Vec::new(),
            transcriptome: Projections::default(),
        }
    }

    pub(crate) fn reset(&mut self, read_idx: usize, outcome: MapOutcome) {
        self.read_idx = read_idx;
        self.outcome = outcome;
        self.transcriptome.clear();
        let len = self.genomic.len();
        self.genomic.clear();
        // Reclaim capacity after a large buffer goes underused. Shrink
        // while empty so no live transcripts need to be moved.
        if self.genomic.capacity() > 8 && len <= self.genomic.capacity() / 4 {
            self.genomic.shrink_to(len.max(8));
        }
    }
}

/// Alignment records a sink consumes. Transcriptome records also require
/// `StarParams::quant_tr_sam`.
#[derive(Clone, Copy)]
pub enum AlignmentOutput {
    None,
    Genomic,
    Transcriptome,
    Both,
}

impl AlignmentOutput {
    pub(crate) fn collect(self) -> bool {
        !matches!(self, Self::None)
    }

    pub(crate) fn genomic(self) -> bool {
        matches!(self, Self::Genomic | Self::Both)
    }

    pub(crate) fn transcriptome(self) -> bool {
        matches!(self, Self::Transcriptome | Self::Both)
    }
}

/// Destination for genomic and transcriptome alignments produced by `bmb-star`.
/// Batches arrive on their own thread while the next one is mapped.
pub trait AlignOutputSink: Send {
    /// Select records to prepare for this run. The selection is read before
    /// `on_start` and should stay fixed for the run. `None` skips `on_batch`.
    fn alignment_output(&self) -> AlignmentOutput {
        AlignmentOutput::Both
    }

    /// Receive the startup annotation once, in the geneInfo index order.
    fn on_annotation(&mut self, _tables: Option<&crate::gtf::GtfTables>) -> io::Result<()> {
        Ok(())
    }

    /// Called once before Pass-2 (or single-pass) mapping begins.
    fn on_start(
        &mut self,
        index: &StarIndex,
        transcriptome: Option<&Transcriptome>,
        params: &StarParams,
    ) -> io::Result<()> {
        let _ = (index, transcriptome, params);
        Ok(())
    }

    /// Receive one batch of reads and their alignments in exact input read order.
    fn on_batch(
        &mut self,
        reads: &[EncodedRead],
        mapped: &[MappedRead],
        index: &StarIndex,
        transcriptome: Option<&Transcriptome>,
        params: &StarParams,
    ) -> io::Result<()>;

    /// Flush and close all outputs.
    fn finish(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// Sink that discards all alignment records (used for Pass 1 or `--no-bam`).
#[derive(Debug, Default)]
pub struct NoopSink;

impl AlignOutputSink for NoopSink {
    fn alignment_output(&self) -> AlignmentOutput {
        AlignmentOutput::None
    }

    fn on_batch(
        &mut self,
        _reads: &[EncodedRead],
        _mapped: &[MappedRead],
        _index: &StarIndex,
        _transcriptome: Option<&Transcriptome>,
        _params: &StarParams,
    ) -> io::Result<()> {
        Ok(())
    }
}

/// Disk BAM writer writing `<prefix>Aligned.out.bam` and/or `<prefix>Aligned.toTranscriptome.out.bam`
/// via `ParallelBgzfWriter`.
pub struct DiskBamSink {
    emit_genomic: bool,
    emit_transcriptome: bool,
    genomic_writer: Option<ParallelBgzfWriter<BufWriter<File>>>,
    tr_writer: Option<ParallelBgzfWriter<BufWriter<File>>>,
    encode_pool: Option<rayon::ThreadPool>,
    threads: usize,
}

impl DiskBamSink {
    pub fn new(emit_genomic: bool, emit_transcriptome: bool) -> Self {
        Self {
            emit_genomic,
            emit_transcriptome,
            genomic_writer: None,
            tr_writer: None,
            encode_pool: None,
            threads: 1,
        }
    }
}

impl AlignOutputSink for DiskBamSink {
    fn alignment_output(&self) -> AlignmentOutput {
        match (self.emit_genomic, self.emit_transcriptome) {
            (true, true) => AlignmentOutput::Both,
            (true, false) => AlignmentOutput::Genomic,
            (false, true) => AlignmentOutput::Transcriptome,
            (false, false) => AlignmentOutput::None,
        }
    }

    fn on_start(
        &mut self,
        index: &StarIndex,
        transcriptome: Option<&Transcriptome>,
        params: &StarParams,
    ) -> io::Result<()> {
        let threads = params.run_thread_n.max(1);
        self.threads = threads;
        if threads > 1 && (self.emit_genomic || self.emit_transcriptome) {
            self.encode_pool = Some(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .map_err(io::Error::other)?,
            );
        }

        if self.emit_genomic {
            let bam_path = PathBuf::from(format!("{}Aligned.out.bam", params.out_file_name_prefix));
            let f = BufWriter::with_capacity(1 << 22, File::create(&bam_path)?);
            let mut w = ParallelBgzfWriter::for_bam(f, threads);
            let header = build_genomic_header(index, params);
            header.write(&mut w)?;
            self.genomic_writer = Some(w);
        }

        if self.emit_transcriptome
            && let Some(tr) = transcriptome
        {
            let bam_path = PathBuf::from(format!(
                "{}Aligned.toTranscriptome.out.bam",
                params.out_file_name_prefix
            ));
            let f = BufWriter::with_capacity(1 << 22, File::create(&bam_path)?);
            let mut w = ParallelBgzfWriter::for_bam(f, threads);
            let header = build_transcriptome_header(&tr.tr_id, &tr.tr_len, params);
            header.write(&mut w)?;
            self.tr_writer = Some(w);
        }

        Ok(())
    }

    fn on_batch(
        &mut self,
        reads: &[EncodedRead],
        mapped: &[MappedRead],
        index: &StarIndex,
        _transcriptome: Option<&Transcriptome>,
        params: &StarParams,
    ) -> io::Result<()> {
        let do_gen = self.genomic_writer.is_some();
        let do_tr = self.tr_writer.is_some();
        if (!do_gen && !do_tr) || mapped.is_empty() {
            return Ok(());
        }

        let chunk_len = (mapped.len() / (self.threads * 2)).max(64);
        let encode_chunk = |slice: &[MappedRead]| -> (Vec<u8>, Vec<u8>) {
            let mut gen_bytes = Vec::new();
            let mut tr_bytes = Vec::new();
            for m in slice {
                if m.outcome != MapOutcome::Mapped {
                    continue;
                }
                let read = &reads[m.read_idx];
                if do_gen {
                    encode_mapped_read_bam(read, &m.genomic, index, params, &mut gen_bytes);
                }
                if do_tr && !m.transcriptome.is_empty() {
                    encode_mapped_read_transcriptome_bam(
                        read,
                        &m.transcriptome.to_transcripts(),
                        index,
                        params,
                        &mut tr_bytes,
                    );
                }
            }
            (gen_bytes, tr_bytes)
        };

        let encoded: Vec<(Vec<u8>, Vec<u8>)> = if let Some(pool) = self.encode_pool.as_ref() {
            pool.install(|| mapped.par_chunks(chunk_len).map(encode_chunk).collect())
        } else {
            vec![encode_chunk(mapped)]
        };

        for (gen_bytes, tr_bytes) in encoded {
            if let Some(w) = self.genomic_writer.as_mut()
                && !gen_bytes.is_empty()
            {
                w.write_all(&gen_bytes)?;
            }
            if let Some(w) = self.tr_writer.as_mut()
                && !tr_bytes.is_empty()
            {
                w.write_all(&tr_bytes)?;
            }
        }
        Ok(())
    }

    fn finish(&mut self) -> io::Result<()> {
        if let Some(w) = self.genomic_writer.take() {
            w.finish()?.flush()?;
        }
        if let Some(w) = self.tr_writer.take() {
            w.finish()?.flush()?;
        }
        Ok(())
    }
}

/// One read's collected in-memory alignments (for zero-disk fusion or verification).
#[derive(Debug, Clone)]
pub struct CollectedRead {
    pub read: EncodedRead,
    pub outcome: MapOutcome,
    pub genomic: Vec<Transcript>,
    pub transcriptome: Vec<Transcript>,
}

/// In-memory [`AlignOutputSink`] collecting structured alignments without BAM serialization,
/// plus optional raw BAM header/record buffers for direct parity checks against [`DiskBamSink`].
#[derive(Debug, Default)]
pub struct CollectingAlignSink {
    pub genomic_header: Option<Header>,
    pub transcriptome_header: Option<Header>,
    pub reads: Vec<CollectedRead>,
    pub genomic_bam_records: Vec<u8>,
    pub transcriptome_bam_records: Vec<u8>,
    record_raw_bam: bool,
}

impl CollectingAlignSink {
    /// Collect structured alignments only (zero BAM encoding overhead).
    pub fn new() -> Self {
        Self::default()
    }

    /// Collect structured alignments AND raw `block_size`-prefixed BAM record bytes in memory.
    pub fn with_raw_bam() -> Self {
        Self {
            record_raw_bam: true,
            ..Self::default()
        }
    }
}

impl AlignOutputSink for CollectingAlignSink {
    fn on_start(
        &mut self,
        index: &StarIndex,
        transcriptome: Option<&Transcriptome>,
        params: &StarParams,
    ) -> io::Result<()> {
        self.genomic_header = Some(build_genomic_header(index, params));
        if let Some(tr) = transcriptome {
            self.transcriptome_header =
                Some(build_transcriptome_header(&tr.tr_id, &tr.tr_len, params));
        }
        Ok(())
    }

    fn on_batch(
        &mut self,
        reads: &[EncodedRead],
        mapped: &[MappedRead],
        index: &StarIndex,
        transcriptome: Option<&Transcriptome>,
        params: &StarParams,
    ) -> io::Result<()> {
        for m in mapped {
            let read = &reads[m.read_idx];
            if self.record_raw_bam && m.outcome == MapOutcome::Mapped {
                encode_mapped_read_bam(
                    read,
                    &m.genomic,
                    index,
                    params,
                    &mut self.genomic_bam_records,
                );
                if transcriptome.is_some() && !m.transcriptome.is_empty() {
                    encode_mapped_read_transcriptome_bam(
                        read,
                        &m.transcriptome.to_transcripts(),
                        index,
                        params,
                        &mut self.transcriptome_bam_records,
                    );
                }
            }
            self.reads.push(CollectedRead {
                read: read.clone(),
                outcome: m.outcome,
                genomic: m.genomic.clone(),
                transcriptome: m.transcriptome.to_transcripts(),
            });
        }
        Ok(())
    }
}
