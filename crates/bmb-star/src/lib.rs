//! Exact STAR 2.7.11b splice-aware RNA-seq aligner (Phases 0–4).
//!
//! Modules:
//! - [`params`]: STAR 2.7.11b parameters & defaults
//! - [`packed_array`]: bit-packed `PackedArray` backed by `bmb_mem::HostBuf` (with tail-aligned `SApass2` layout)
//! - [`index`]: prebuilt STAR index loader (`Genome`, `SA`, `SAindex`, `sjdbInfo.txt`)
//! - [`gtf`]: exact GTF parser generating `_STARgenome/*.tab` tables
//! - [`seed`]: read encoding, `qualitySplit`, `SeedBatcher` trait, `CpuSeedBatcher`
//! - [`window`]: anchor window creation/merging/flanking, `sjAlignSplit`, `WA` assignment
//! - [`stitch`]: `stitchWindowAligns`, `stitchAlignToTranscript`, `extendAlign`, `blocksOverlap`
//! - [`filter`]: `multMapSelect`, `mappedFilter`, primary flag, MAPQ
//! - [`sj`]: per-read SJ recording, `OutSJ` collapse, donor/acceptor filters, `SJ.out.tab`
//! - [`sjdb_insert`]: startup GTF & two-pass `sjdbInsertJunctions` (`sjdbPrepare`, `sjdbBuildIndex`)
//! - [`transcriptome`]: `Transcriptome::quantAlign`, `alignToTranscript`, `Mt19937` primary draw
//! - [`bam`]: genomic & transcriptome BAM header + record encoders (`NH/HI/AS/NM/MD/RG/XS`)
//! - [`sink`]: `AlignOutputSink` trait (`DiskBamSink`, `CollectingAlignSink`, `NoopSink`)
//! - [`stats`]: `Log.final.out` counters & formatter
//! - [`fastq`]: streaming disk & in-memory paired/single-end read batch sources
//! - [`runner`]: deterministic parallel single-pass & two-pass alignment orchestrator

#![forbid(unsafe_code)]

pub mod bam;
pub mod fastq;
pub mod filter;
pub mod gtf;
pub mod index;
pub mod packed_array;
pub mod params;
pub mod projection;
pub mod runner;
pub mod seed;
pub mod sink;
pub mod sj;
pub mod sjdb_insert;
pub mod solo;
pub mod stats;
pub mod stitch;
pub mod transcriptome;
pub mod window;
