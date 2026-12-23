//! Track 2 Native Long-Read DeepVariant 1.10.0 germline caller (PacBio HiFi &
//! ONT R10.4.1, Rung 2b: BAM-in germline caller with native internal
//! DirectPhasing, zero `unsafe`).
//!
//! Invoked via `bmb longread --preset pacbio|ont --bam ... --reference ... --output ...`:
//! 1. Resolves DeepVariant 1.10.0 PacBio HiFi or ONT R10.4.1 folded Inception-v3
//!    and 106-feature haplotype Small Model weights, verifies their SHA-256 digests
//!    in a single pass into a private (`0o700`) staging snapshot, and loads them
//!    into [`bmb_gpu::dv::DvEngine::load_with_spec`].
//! 2. Validates input BAM, reference FASTA, optional target BED, and CLI flags
//!    (matching contig names/lengths, no duplicates, non-empty target
//!    intersection, `<= 2^29` BAI/TBI coordinate limit, distinct VCF/gVCF
//!    destinations).
//! 3. Loads long reads per contig cleanly with `u32` sequence/CIGAR lengths,
//!    4-bit BAM sequence storage, uncapped raw Phred base qualities (`0..=93`),
//!    and preset-matched supplementary alignment filtering (`PacBio`:
//!    `keep_supplementary_alignments = true`; `ONT`: `false`, `min_mapping_quality = 1`).
//!    By default (`phase_reads = true`), BAM `HP` aux tags are ignored and replaced
//!    by native internal DirectPhasing; pass `--use-bam-hp` to opt out and consume
//!    pre-existing BAM `HP` tags (`0/1/2`).
//! 4. Discovers candidate sites without local realignment (`realign_reads = false`,
//!    `min_count = 2`; PacBio: `min_bq = 10`, `snps = 0.12`, `small_indels = 0.12`,
//!    `large_indels = 0.05`, SM GQ `(19, 22)`; ONT: `min_bq = 1`, uniform
//!    `snps/indels = 0.10`, SM GQ `(9, 17)`), runs per-25 kb partition DirectPhasing
//!    (padded ±20% = ±5 kb, matching upstream DeepVariant 1.10.0 `direct_phasing.cc`
//!    and `PHASE_READS_REGION_PADDING_PCT`), computes per-candidate `ALT_PS` allele
//!    phases for ONT (`DirectPhasing::phased_variants()` and `infer_allele_phase()`),
//!    and extracts exact 106-feature haplotype Small Model vectors.
//! 5. Renders exact `100 x 147 x 10` PacBio (`[1..=7, 26, 9, 10]`, ch7 =
//!    `CH_SUPPLEMENTARY_ALIGNMENT`) or `100 x 199 x 10` ONT (`[1..=7, 25, 9, 10]`,
//!    ch7 = `CH_READ_SUPPORTS_VARIANT_FUZZY`) pileup tensors with alt-aligned
//!    `diff_channels` for indels via full-row semi-global affine-gap Gotoh
//!    alignment on trimmed reads, and runs double-buffered async GPU Inception-v3
//!    inference.
//! 6. Applies DeepVariant 1.10.0 germline postprocessing (`MultiallelicMode::Product`,
//!    arbitrary `Number=G` PL formatting, allele simplification) and publishes
//!    BGZF `.vcf.gz` + `.tbi` (and optional `.g.vcf.gz` + `.tbi`) transactionally
//!    under an advisory lock.
//!
//! ## Rung 2a Disclosures & Tracked Follow-Ups
//! - **Phasing (`HP` tags):** Native internal DirectPhasing (`crate::direct_phasing`,
//!   enabled by default matching upstream `model.example_info.json` `phase_reads = true`)
//!   phases untagged PacBio HiFi BAMs on contig-aligned 25 kb partitions (`pos / 25_000`,
//!   padded ±20% = ±5 kb using only reads overlapping the unpadded 25 kb core partition)
//!   with zero external phasing tools. Under `--targets`, read queries are expanded by
//!   `LR_MAX_INDEL_LEN` before rounding to contig-aligned 25 kb partition boundaries (±5 kb)
//!   so cross-partition deletions receive identical phasing to whole-contig runs. Pass
//!   `--use-bam-hp` to consume pre-existing BAM `HP` tags (e.g. WhatsHap/HipPhase); a
//!   `< 50%` warning is emitted only in `--use-bam-hp` mode.
//! - **Small Model multiallelic routing:** Conservative native policy routes
//!   multiallelic sites directly to Inception-v3 with alt-aligned `diff_channels`.
//! - **Alt-alignment & partition cap:** Uses native full-row semi-global Gotoh
//!   DP (`+4/-6/-8/-2`) rather than upstream's `FastPassAligner` k-mer/SSW path,
//!   and does not yet enforce upstream's `max_reads_per_partition=600` reservoir cap.
//! - **Verification scope:** Rung 2a Science Gate covers GIAB HG002 and held-out
//!   HG003 `chr20` (untagged and HP-tagged) on Apple Metal; `chr20–22` expansion
//!   and Spark CUDA runtime verification are tracked follow-ups.

use std::cell::RefCell;
use std::collections::{HashMap, HashSet};
use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc::sync_channel;
use std::time::Instant;

use bmb_gpu::dv::{DvEngine, DvModelSpec, dv_is_available};
use bmb_io::bam::{Header, RecordView, aux_value_len};
use bmb_io::bam_query::ParallelBamQuery;
use bmb_io::bamstream::BamStream;
use bmb_io::fasta::Fasta;
use bmb_io::htsjdk_index::write_tbi_htsjdk_vcf;
use rayon::prelude::*;

use crate::call::{
    MultiallelicMode, VcfOut, acquire_output_lock, base_color, fuse_multiallelic_probs,
    publish_staged_files, simplified_span_overlaps_targets, simplify_alleles, write_vaf,
};
use crate::direct_phasing::{
    DEFAULT_PHASE_MAX_CANDIDATES, DirectPhasing, DirectPhasingOptions,
    PHASE_READS_REGION_PADDING_PCT, PhasingCandidate, ReadSupport,
    phased_genotype_from_counts, phased_genotype_from_phased_variant,
};
use crate::gvcf::{
    EmittedVariant, GvcfCounts, GvcfSpanCounts, write_gvcf_contig, write_gvcf_nonref_pl_tail,
};
use crate::index::{base_to_2bit, bit2_to_ascii, compute_fasta_sha256, digest_hex, sha256_bytes};
use crate::paths_refer_to_same_file;
use crate::prep::{AltAllele, BaseStat, Example, Site, context_vaf, map_stripes};
use crate::somatic::{
    Mt19937_64, ReadNameTable, convert_bam_cigar, has_bai_index, intervals_overlap_range,
    merge_intervals, parse_targets_bed, read_bam_header,
};

pub const LR_IMG_H: usize = 100;
pub const LR_IMG_W: usize = 147;
pub const LR_ONT_IMG_W: usize = 199;
pub const LR_IMG_C: usize = 10;
pub const LR_HALF: usize = 73;
pub const LR_ONT_HALF: usize = 99;
pub const LR_REF_H: usize = 5;
pub const LR_MAX_READS: usize = LR_IMG_H - LR_REF_H;
pub const LR_IMG_BYTES: usize = LR_IMG_H * LR_IMG_W * LR_IMG_C;
pub const LR_ONT_IMG_BYTES: usize = LR_IMG_H * LR_ONT_IMG_W * LR_IMG_C;

pub const LR_SM_FEATS: usize = 106;
pub const LR_SM_H1: usize = 750;
pub const LR_SM_H2: usize = 750;

pub const LR_PACBIO_INC_FILE: &str = "dv110_pacbio_inception_v3_folded.bin";
pub const LR_PACBIO_SM_FILE: &str = "small_model_pacbio_1.10.0.bin";
pub const LR_PACBIO_SCHED_FILE: &str = "dv110_pacbio_schedule.txt";

pub const LR_ONT_INC_FILE: &str = "dv110_ont_inception_v3_folded.bin";
pub const LR_ONT_SM_FILE: &str = "small_model_ont_1.10.0.bin";
pub const LR_ONT_SCHED_FILE: &str = "dv110_ont_schedule.txt";

/// Pinned SHA-256 digests of the official Google DeepVariant 1.10.0 PacBio HiFi export.
pub const LR_PACBIO_INC_SHA256: &str =
    "1fa64d888d79ae84b6cc0730de8737c378a347d8455c1fc6b83fc0c01d6966f9";
pub const LR_PACBIO_SM_SHA256: &str =
    "6efb19c4ca674b1e23caa65fa072b6a4534ba31b4643d736d43dfdd884d857b3";
pub const LR_PACBIO_SCHED_SHA256: &str =
    "76ff67c2d213b2e89e548d1d4ce4e91848e8d83ab91a161a701343ba3039c2bc";

/// Pinned SHA-256 digests of the official Google DeepVariant 1.10.0 ONT R10.4.1 export.
pub const LR_ONT_INC_SHA256: &str =
    "115dd92c177fb0a26ff147dc0a1d3ac753d0cf2affa96829c57afe4545199b13";
pub const LR_ONT_SM_SHA256: &str =
    "b668d28d2fbca244cee5706c96d9a02c312b071411dedc16a6071f39a953a495";
pub const LR_ONT_SCHED_SHA256: &str =
    "76ff67c2d213b2e89e548d1d4ce4e91848e8d83ab91a161a701343ba3039c2bc";

/// Official DeepVariant 1.10.0 PacBio HiFi calling thresholds (`model.example_info.json`).
pub const LR_MIN_MAPQ: u8 = 1;
pub const LR_MIN_BQ: u8 = 10;
pub const LR_MIN_COUNT_SNPS: u16 = 2;
pub const LR_MIN_COUNT_INDELS: u16 = 2;
pub const LR_MIN_FRACTION_SNPS: f64 = 0.12;
pub const LR_SMALL_INDEL_THRESHOLD: usize = 1;
pub const LR_MIN_FRACTION_SMALL_INDELS: f64 = 0.12;
pub const LR_MIN_FRACTION_LARGE_INDELS: f64 = 0.05;
pub const LR_SM_SNP_GQ_THRESHOLD: f64 = 19.0;
pub const LR_SM_INDEL_GQ_THRESHOLD: f64 = 22.0;
pub const LR_QUAL_FILTER: f64 = 1.0;

/// Official DeepVariant 1.10.0 ONT R10.4.1 calling thresholds (`model.example_info.json`).
/// Note: upstream `VariantCallerOptions` stores `min_fraction_*` as protobuf `float`
/// promoted to `double` in `IsGoodAltAlleleWithReason` (`0.1_f32 as f64`).
pub const LR_ONT_MIN_BQ: u8 = 1;
pub const LR_ONT_MIN_FRACTION_SNPS: f64 = 0.1_f32 as f64;
pub const LR_ONT_MIN_FRACTION_INDELS: f64 = 0.1_f32 as f64;
pub const LR_ONT_SM_SNP_GQ_THRESHOLD: f64 = 9.0;
pub const LR_ONT_SM_INDEL_GQ_THRESHOLD: f64 = 17.0;

/// Maximum indel length tracked in long-read candidate discovery (captures GIAB v4.2.1
/// benchmark indels > 120 bp such as 176 bp chr20 events while staying bounded).
pub const LR_MAX_INDEL_LEN: usize = 500;
/// DeepVariant PacBio `partition_size = 25000` (`model.example_info.json`).
const LR_PARTITION_BP: u32 = 25_000;
/// Parallel pileup stripe width (multiple of `LR_PARTITION_BP`).
const LR_STRIPE_BP: u32 = 250_000;
/// VAF context halo (bp) on each side of a candidate (`-25..=+25`).
const LR_PILE_HALO: u32 = 25;
/// Upstream `kDefaultMinimumReadOverlap` for `TrimReads`.
const LR_MIN_TRIM_OVERLAP: u32 = 15;
/// Read overlap buffer around candidate variant (`read_overlap_buffer_bp = 5`).
const LR_OVERLAP_BUF: i64 = 5;
/// Padding around target BED intervals when querying BAM records (covers
/// `LR_MAX_INDEL_LEN` left-anchored deletions plus pileup flank context).
const TARGET_READ_PAD: u32 = 1000;
/// Expanded padding around target BED intervals when internal DirectPhasing is
/// enabled (covers the ±5 kb phasing window around targeted 25 kb partitions).
const TARGET_READ_PAD_PHASE: u32 = 5_000;
/// Maximum BAI/TBI coordinate (`2^29`).
const BAI_MAX_COORD: u32 = 1 << 29;
/// BAM flags rejected by PacBio HiFi `ReadRequirements`:
/// unmapped (0x4), secondary (0x100), QC-fail (0x200), duplicate (0x400).
/// Supplementary alignments (`0x800`) are KEPT (`keep_supplementary_alignments = true`).
const LR_BAM_REJECT_FLAGS: u16 = 0x4 | 0x100 | 0x200 | 0x400;
/// BAM flags rejected by ONT R10.4.1 `ReadRequirements` (`keep_supplementary_alignments = false`).
const LR_ONT_BAM_REJECT_FLAGS: u16 = LR_BAM_REJECT_FLAGS | 0x800;
/// Maximum unindexed multi-contig BAM size before requiring `.bai` (2 GiB).
const MAX_UNINDEXED_MULTI_CONTIG_BAM_BYTES: u64 = 2 << 30;
/// Maximum trimmed read / haplotype length for alt-aligned Gotoh DP.
const MAX_ALT_ALIGN_LEN: usize = 1024;

/// BAM 4-bit base code (`=ACMGRSVTWYHKDBN`) -> uppercase ASCII (non-ACGT -> `'N'`).
const BAM_4BIT_TO_ASCII: [u8; 16] = *b"NACNGNNNTNNNNNNN";
/// BAM 4-bit base code -> 2-bit index (`A=0, C=1, G=2, T=3, other=4`).
const BAM_4BIT_TO_2BIT: [u8; 16] = [4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LongReadPreset {
    Pacbio,
    Ont,
}

impl LongReadPreset {
    pub fn parse(s: &str) -> io::Result<Self> {
        match s.to_ascii_lowercase().as_str() {
            "pacbio" | "hifi" | "pacbio-hifi" | "pacbio_hifi" => Ok(Self::Pacbio),
            "ont" | "ont_r104" | "ont-r104" => Ok(Self::Ont),
            other => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("unsupported long-read preset '{other}' (expected 'pacbio' or 'ont')"),
            )),
        }
    }

    pub const fn canonical_name(self) -> &'static str {
        match self {
            Self::Pacbio => "pacbio",
            Self::Ont => "ont",
        }
    }

    pub const fn img_w(self) -> usize {
        match self {
            Self::Pacbio => LR_IMG_W,
            Self::Ont => LR_ONT_IMG_W,
        }
    }

    pub const fn half_width(self) -> usize {
        match self {
            Self::Pacbio => LR_HALF,
            Self::Ont => LR_ONT_HALF,
        }
    }

    pub const fn img_bytes(self) -> usize {
        LR_IMG_H * self.img_w() * LR_IMG_C
    }

    pub const fn model_spec(self, use_small_model: bool) -> DvModelSpec {
        DvModelSpec {
            img_h: LR_IMG_H,
            img_w: self.img_w(),
            img_c: LR_IMG_C,
            n_classes: 3,
            sm_in_feats: if use_small_model { LR_SM_FEATS } else { 0 },
            sm_hidden1: if use_small_model { LR_SM_H1 } else { 0 },
            sm_hidden2: if use_small_model { LR_SM_H2 } else { 0 },
        }
    }

    pub const fn inc_file(self) -> &'static str {
        match self {
            Self::Pacbio => LR_PACBIO_INC_FILE,
            Self::Ont => LR_ONT_INC_FILE,
        }
    }

    pub const fn sm_file(self) -> &'static str {
        match self {
            Self::Pacbio => LR_PACBIO_SM_FILE,
            Self::Ont => LR_ONT_SM_FILE,
        }
    }

    pub const fn sched_file(self) -> &'static str {
        match self {
            Self::Pacbio => LR_PACBIO_SCHED_FILE,
            Self::Ont => LR_ONT_SCHED_FILE,
        }
    }

    pub const fn inc_sha256(self) -> &'static str {
        match self {
            Self::Pacbio => LR_PACBIO_INC_SHA256,
            Self::Ont => LR_ONT_INC_SHA256,
        }
    }

    pub const fn sm_sha256(self) -> &'static str {
        match self {
            Self::Pacbio => LR_PACBIO_SM_SHA256,
            Self::Ont => LR_ONT_SM_SHA256,
        }
    }

    pub const fn sched_sha256(self) -> &'static str {
        match self {
            Self::Pacbio => LR_PACBIO_SCHED_SHA256,
            Self::Ont => LR_ONT_SCHED_SHA256,
        }
    }

    pub const fn default_subdir(self) -> &'static str {
        match self {
            Self::Pacbio => "dv110_pacbio",
            Self::Ont => "dv110_ont",
        }
    }

    pub const fn label(self) -> &'static str {
        match self {
            Self::Pacbio => "PacBio HiFi",
            Self::Ont => "ONT R10.4.1",
        }
    }

    pub const fn keep_supplementary_alignments(self) -> bool {
        match self {
            Self::Pacbio => true,
            Self::Ont => false,
        }
    }

    pub const fn bam_reject_flags(self) -> u16 {
        match self {
            Self::Pacbio => LR_BAM_REJECT_FLAGS,
            Self::Ont => LR_ONT_BAM_REJECT_FLAGS,
        }
    }

    pub const fn min_bq(self) -> u8 {
        match self {
            Self::Pacbio => LR_MIN_BQ,
            Self::Ont => LR_ONT_MIN_BQ,
        }
    }

    pub const fn min_fraction_snps(self) -> f64 {
        match self {
            Self::Pacbio => LR_MIN_FRACTION_SNPS,
            Self::Ont => LR_ONT_MIN_FRACTION_SNPS,
        }
    }

    pub const fn indel_min_fraction(self, indel_abs_len: usize) -> f64 {
        match self {
            Self::Pacbio => pacbio_indel_min_fraction(indel_abs_len),
            Self::Ont => LR_ONT_MIN_FRACTION_INDELS,
        }
    }

    pub const fn sm_snp_gq_threshold(self) -> f64 {
        match self {
            Self::Pacbio => LR_SM_SNP_GQ_THRESHOLD,
            Self::Ont => LR_ONT_SM_SNP_GQ_THRESHOLD,
        }
    }

    pub const fn sm_indel_gq_threshold(self) -> f64 {
        match self {
            Self::Pacbio => LR_SM_INDEL_GQ_THRESHOLD,
            Self::Ont => LR_ONT_SM_INDEL_GQ_THRESHOLD,
        }
    }

    pub const fn uses_fuzzy_support_channel(self) -> bool {
        match self {
            Self::Pacbio => false,
            Self::Ont => true,
        }
    }
}

#[derive(Debug, Clone)]
pub struct LongReadModelPaths {
    pub preset: LongReadPreset,
    pub sm_weights: Option<PathBuf>,
    pub inc_weights: PathBuf,
    pub schedule: PathBuf,
}

fn custom_models_allowed() -> bool {
    std::env::var("BMB_DV_ALLOW_CUSTOM_MODELS")
        .map(|v| v == "1" || v.eq_ignore_ascii_case("true"))
        .unwrap_or(false)
}

impl LongReadModelPaths {
    /// Resolve and verify DeepVariant 1.10.0 long-read model files from
    /// `--model-dir`, `$BMB_DV_LR_MODEL_DIR`, or `$HOME/.cache/bmb/models/dv110_pacbio`.
    pub fn resolve(
        preset: LongReadPreset,
        model_dir: Option<&Path>,
        use_small_model: bool,
    ) -> io::Result<Self> {
        Self::resolve_with_policy(preset, model_dir, use_small_model, custom_models_allowed())
    }

    fn resolve_paths(
        preset: LongReadPreset,
        model_dir: Option<&Path>,
        use_small_model: bool,
    ) -> io::Result<Self> {
        let env_hint = match preset {
            LongReadPreset::Pacbio => "BMB_DV_LR_MODEL_DIR",
            LongReadPreset::Ont => "BMB_DV_ONT_MODEL_DIR or BMB_DV_LR_MODEL_DIR",
        };
        let dir = if let Some(d) = model_dir {
            d.to_path_buf()
        } else if preset == LongReadPreset::Ont
            && let Ok(env_d) = std::env::var("BMB_DV_ONT_MODEL_DIR")
        {
            PathBuf::from(env_d)
        } else if let Ok(env_d) = std::env::var("BMB_DV_LR_MODEL_DIR") {
            PathBuf::from(env_d)
        } else if let Ok(home) = std::env::var("HOME") {
            PathBuf::from(home)
                .join(".cache/bmb/models")
                .join(preset.default_subdir())
        } else {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!(
                    "cannot locate DeepVariant {} model directory; pass --model-dir or set {env_hint}",
                    preset.label()
                ),
            ));
        };
        let sm_weights = use_small_model.then(|| dir.join(preset.sm_file()));
        let inc_weights = dir.join(preset.inc_file());
        let schedule = dir.join(preset.sched_file());
        if let Some(sm) = &sm_weights
            && !sm.exists()
        {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!(
                    "missing DeepVariant 1.10.0 {} Small Model weights: {} (pass --model-dir or set {env_hint})",
                    preset.label(),
                    sm.display()
                ),
            ));
        }
        for (label, p) in [
            ("Inception-v3 weights", &inc_weights),
            ("Inception-v3 schedule", &schedule),
        ] {
            if !p.exists() {
                return Err(io::Error::new(
                    io::ErrorKind::NotFound,
                    format!(
                        "missing DeepVariant 1.10.0 {} {label}: {} (pass --model-dir or set {env_hint})",
                        preset.label(),
                        p.display()
                    ),
                ));
            }
        }
        Ok(Self {
            preset,
            sm_weights,
            inc_weights,
            schedule,
        })
    }

    fn resolve_with_policy(
        preset: LongReadPreset,
        model_dir: Option<&Path>,
        use_small_model: bool,
        allow_custom: bool,
    ) -> io::Result<Self> {
        let resolved = Self::resolve_paths(preset, model_dir, use_small_model)?;
        if !allow_custom {
            let mut checks: Vec<(&str, &Path, &str)> = vec![
                (
                    "Inception-v3 weights",
                    &resolved.inc_weights,
                    preset.inc_sha256(),
                ),
                (
                    "Inception-v3 schedule",
                    &resolved.schedule,
                    preset.sched_sha256(),
                ),
            ];
            if let Some(sm) = &resolved.sm_weights {
                checks.push(("Small Model weights", sm, preset.sm_sha256()));
            }
            for (label, p, expected_sha) in checks {
                let actual = digest_hex(&compute_fasta_sha256(p)?);
                if actual != expected_sha {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "DeepVariant 1.10.0 {} {label} SHA-256 mismatch for {}: got {actual}, expected {expected_sha} (set BMB_DV_ALLOW_CUSTOM_MODELS=1 to override)",
                            preset.label(),
                            p.display()
                        ),
                    ));
                }
            }
        }
        Ok(resolved)
    }
}

/// Verified single-pass snapshot of long-read model bytes materialized in a
/// private (`0o700`) staging directory so `DvEngine::load_with_spec` always
/// opens the exact bytes whose SHA-256 digests were verified.
#[derive(Debug)]
struct VerifiedLongReadModelSnapshot {
    dir: PathBuf,
    paths: LongReadModelPaths,
}

impl VerifiedLongReadModelSnapshot {
    fn create(models: &LongReadModelPaths, parent_dir: &Path) -> io::Result<Self> {
        Self::create_with_policy(models, parent_dir, custom_models_allowed())
    }

    fn create_with_policy(
        models: &LongReadModelPaths,
        parent_dir: &Path,
        allow_custom: bool,
    ) -> io::Result<Self> {
        static NEXT_SEQ: AtomicU64 = AtomicU64::new(0);
        fs::create_dir_all(parent_dir)?;
        let dir = loop {
            let seq = NEXT_SEQ.fetch_add(1, Ordering::Relaxed);
            let candidate = parent_dir.join(format!(
                ".bmb_lr_verified_models.{}.{seq}",
                std::process::id()
            ));
            let mut builder = fs::DirBuilder::new();
            #[cfg(unix)]
            {
                use std::os::unix::fs::DirBuilderExt;
                builder.mode(0o700);
            }
            match builder.create(&candidate) {
                Ok(()) => break candidate,
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e),
            }
        };
        let preset = models.preset;
        let stage_one =
            |label: &str, src: &Path, name: &str, expected_sha: &str| -> io::Result<PathBuf> {
                let bytes = fs::read(src)?;
                if !allow_custom {
                    let actual = digest_hex(&sha256_bytes(&bytes));
                    if actual != expected_sha {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "DeepVariant 1.10.0 {} {label} SHA-256 mismatch for {}: got {actual}, expected {expected_sha} (set BMB_DV_ALLOW_CUSTOM_MODELS=1 to override)",
                                preset.label(),
                                src.display()
                            ),
                        ));
                    }
                }
                let dst = dir.join(name);
                fs::write(&dst, &bytes)?;
                Ok(dst)
            };
        let res = (|| -> io::Result<LongReadModelPaths> {
            let sm_weights = match &models.sm_weights {
                Some(sm) => Some(stage_one(
                    "Small Model weights",
                    sm,
                    preset.sm_file(),
                    preset.sm_sha256(),
                )?),
                None => None,
            };
            Ok(LongReadModelPaths {
                preset,
                sm_weights,
                inc_weights: stage_one(
                    "Inception-v3 weights",
                    &models.inc_weights,
                    preset.inc_file(),
                    preset.inc_sha256(),
                )?,
                schedule: stage_one(
                    "Inception-v3 schedule",
                    &models.schedule,
                    preset.sched_file(),
                    preset.sched_sha256(),
                )?,
            })
        })();
        match res {
            Ok(paths) => Ok(Self { dir, paths }),
            Err(e) => {
                let _ = fs::remove_dir_all(&dir);
                Err(e)
            }
        }
    }
}

impl Drop for VerifiedLongReadModelSnapshot {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

#[derive(Debug, Clone)]
pub struct LongReadConfig {
    pub bam: PathBuf,
    pub ref_fasta: PathBuf,
    pub out_vcf: PathBuf,
    pub out_gvcf: Option<PathBuf>,
    pub targets: Option<PathBuf>,
    pub preset: LongReadPreset,
    pub model_dir: Option<PathBuf>,
    pub sample: Option<String>,
    pub threads: usize,
    pub batch_size: usize,
    pub no_small_model: bool,
    /// Run native internal DirectPhasing per 25 kb partition (default `true`
    /// for PacBio HiFi and ONT R10.4.1; set to `false` via `--use-bam-hp` to use BAM `HP` tags).
    pub phase_reads: bool,
    pub only_pass: bool,
}

#[derive(Debug, Clone)]
pub struct LongReadReport {
    pub total_sites: usize,
    pub total_examples: usize,
    pub total_sm_resolved: usize,
    pub total_cnn_examples: usize,
    pub total_pass: usize,
    pub total_lowqual: usize,
    pub total_refcall: usize,
    pub total_nocall: usize,
    pub total_wall_s: f64,
    pub phasing_wall_s: f64,
    pub inference_wall_s: f64,
}

// ---------------- Long-read compact representation & BAM loader ----------------

/// Compact representation of one long read (10–25+ kbp, `u32` lengths, uncapped
/// Phred qualities, supplementary flag, and `HP` haplotype tag `0/1/2`).
#[derive(Debug, Clone, Copy, Default)]
pub struct LongRead {
    /// Byte offset into `seq_pool` (4-bit BAM packed sequence, `seq_len.div_ceil(2)` bytes).
    pub seq_off: u64,
    /// Byte offset into `qual_pool` (raw Phred qualities, `seq_len` bytes, uncapped `0..=93`).
    pub qual_off: u64,
    /// Element offset into `cig_pool` (`n_cig` words).
    pub cig_off: u64,
    /// 0-based reference start coordinate.
    pub pos: u32,
    /// 0-based exclusive reference end coordinate.
    pub end_pos: u32,
    pub seq_len: u32,
    pub n_cig: u32,
    pub mq: u8,
    pub is_rev: u8,
    pub is_supp: u8,
    /// Haplotype tag from BAM `HP` integer aux field (`0` = untagged, `1`, `2`).
    pub hp: u8,
}

#[derive(Default)]
pub struct LongReadBuf {
    pub reads: Vec<LongRead>,
    pub max_end: Vec<u32>,
    pub seq_pool: Vec<u8>,
    pub qual_pool: Vec<u8>,
    pub cig_pool: Vec<u32>,
    pub(crate) names: ReadNameTable,
}

impl LongReadBuf {
    #[inline]
    fn seq_slice(&self, rd: &LongRead) -> &[u8] {
        let off = rd.seq_off as usize;
        let len = (rd.seq_len as usize).div_ceil(2);
        &self.seq_pool[off..off + len]
    }

    #[inline]
    fn qual_slice(&self, rd: &LongRead) -> &[u8] {
        let off = rd.qual_off as usize;
        &self.qual_pool[off..off + rd.seq_len as usize]
    }

    #[inline]
    fn cig_slice(&self, rd: &LongRead) -> &[u32] {
        let off = rd.cig_off as usize;
        &self.cig_pool[off..off + rd.n_cig as usize]
    }

    /// Return the tight `[r_lo, r_hi)` slice of coordinate-sorted reads that may
    /// overlap `[lo, hi)` using the monotonic `max_end` prefix array (`O(log N)`
    /// regardless of read length).
    #[inline]
    fn overlap_range(&self, lo: u32, hi: u32) -> (usize, usize) {
        let r_lo = self.max_end.partition_point(|&me| me <= lo);
        let r_hi = r_lo + self.reads[r_lo..].partition_point(|r| r.pos < hi);
        (r_lo, r_hi)
    }
}

#[inline]
fn bam_4bit_code(seq_slice: &[u8], qpos: usize) -> u8 {
    let b = seq_slice[qpos >> 1];
    if (qpos & 1) == 0 { b >> 4 } else { b & 0xF }
}

#[inline]
fn lr_base_ascii(seq_slice: &[u8], qpos: usize) -> u8 {
    BAM_4BIT_TO_ASCII[usize::from(bam_4bit_code(seq_slice, qpos))]
}

#[inline]
fn lr_base_2bit(seq_slice: &[u8], qpos: usize) -> u8 {
    BAM_4BIT_TO_2BIT[usize::from(bam_4bit_code(seq_slice, qpos))]
}

/// Extract integer `HP` aux tag from raw BAM auxiliary bytes (`0`, `1`, or `2`).
/// Supports all BAM integer types (`c`/`C`/`s`/`S`/`i`/`I`); last occurrence wins.
pub fn extract_hp_tag_from_aux(mut aux: &[u8]) -> u8 {
    let mut hp = 0u8;
    while aux.len() >= 3 {
        let tag = [aux[0], aux[1]];
        let ty = aux[2];
        let body = &aux[3..];
        let Some(len) = aux_value_len(ty, body).filter(|&l| l <= body.len()) else {
            break;
        };
        if tag == *b"HP" {
            let val: Option<i64> = match ty {
                b'c' => Some(i64::from(body[0] as i8)),
                b'C' => Some(i64::from(body[0])),
                b's' => Some(i64::from(i16::from_le_bytes([body[0], body[1]]))),
                b'S' => Some(i64::from(u16::from_le_bytes([body[0], body[1]]))),
                b'i' => Some(i64::from(i32::from_le_bytes([
                    body[0], body[1], body[2], body[3],
                ]))),
                b'I' => Some(i64::from(u32::from_le_bytes([
                    body[0], body[1], body[2], body[3],
                ]))),
                _ => None,
            };
            hp = match val {
                Some(1) => 1,
                Some(2) => 2,
                _ => 0,
            };
        }
        aux = &body[len..];
    }
    hp
}

/// Extract the `CG:B,I,...` long-CIGAR aux array if a BAM record encodes > 65535
/// CIGAR operations via the SAM/BAM CG convention (`n_cigar_op == 2` placeholder).
fn extract_cg_long_cigar(mut aux: &[u8]) -> Option<Vec<u32>> {
    while aux.len() >= 3 {
        let tag = [aux[0], aux[1]];
        let ty = aux[2];
        let body = &aux[3..];
        let len = aux_value_len(ty, body).filter(|&l| l <= body.len())?;
        if tag == *b"CG" && ty == b'B' && len >= 5 && body[0] == b'I' {
            let n = u32::from_le_bytes([body[1], body[2], body[3], body[4]]) as usize;
            if 5 + 4 * n == len {
                let mut out = Vec::with_capacity(n);
                for &chunk in body[5..len].as_chunks::<4>().0 {
                    out.push(u32::from_le_bytes(chunk));
                }
                return Some(out);
            }
        }
        aux = &body[len..];
    }
    None
}

/// Validate a VCF sample name: non-empty and free of ASCII whitespace or control chars.
fn validate_sample_name(sample: &str, source: &str) -> io::Result<()> {
    if sample.is_empty()
        || sample
            .bytes()
            .any(|b| b.is_ascii_whitespace() || b.is_ascii_control())
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "{source} sample name '{sample}' must be non-empty and contain no whitespace or control characters"
            ),
        ));
    }
    Ok(())
}

/// Inspect BAM `@RG` header lines to enforce single-sample input and resolve
/// the VCF sample name.
///
/// Rejects multi-sample BAMs (> 1 distinct `SM:` tag) with `InvalidInput` even
/// when `cli_override` is provided. When `cli_override` is `None`, validates the
/// inferred `SM:` tag (falling back to `"SAMPLE"` if no `@RG SM:` is present).
pub fn resolve_sample_name_from_header(
    header: &Header,
    cli_override: Option<&str>,
) -> io::Result<String> {
    let mut samples: Vec<String> = Vec::new();
    let text = String::from_utf8_lossy(&header.text);
    for line in text.lines() {
        let line = line.trim_end_matches('\r');
        if !line.starts_with("@RG\t") {
            continue;
        }
        for field in line.split('\t').skip(1) {
            if let Some(sm) = field.strip_prefix("SM:")
                && !samples.iter().any(|s| s == sm)
            {
                samples.push(sm.to_owned());
            }
        }
    }
    if samples.len() > 1 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "multi-sample BAM detected ({} distinct @RG SM tags, e.g. '{}', '{}'); multi-sample long-read BAMs are not supported yet",
                samples.len(),
                samples[0],
                samples[1]
            ),
        ));
    }
    if let Some(s) = cli_override {
        validate_sample_name(s, "--sample")?;
        return Ok(s.to_owned());
    }
    match samples.pop() {
        Some(sm) => {
            validate_sample_name(&sm, "BAM @RG SM")?;
            Ok(sm)
        }
        None => Ok("SAMPLE".to_owned()),
    }
}

/// Inspect BAM `@RG` header lines to collect distinct `SM:` values.
/// Rejects multi-sample BAMs (> 1 distinct `SM:` tag) with `InvalidInput` and
/// validates the inferred sample name when present (falling back to `"SAMPLE"`).
pub fn infer_sample_name_from_header(header: &Header) -> io::Result<String> {
    resolve_sample_name_from_header(header, None)
}

/// Filter one BAM record against DeepVariant 1.10.0 long-read
/// `ReadRequirements` (PacBio keeps supplementary `0x800`; ONT rejects `0x800`)
/// and append into `LongReadBuf` if accepted.
///
/// Detects the SAMv1.tex long-CIGAR `[kS, mN]` placeholder (`k == l_seq`, `m > 0`)
/// first and decodes the real CIGAR from the `CG:B,I` aux tag, returning
/// `InvalidData` if a placeholder lacks a valid `CG:B,I` tag.
fn filter_and_pack_long_read(
    rec: RecordView<'_>,
    cig_tmp: &mut Vec<u32>,
    out: &mut LongReadBuf,
    padded_targets: Option<&[(u32, u32)]>,
    parse_bam_hp: bool,
    preset: LongReadPreset,
) -> io::Result<bool> {
    let flag = rec.flag();
    if (flag & preset.bam_reject_flags()) != 0 {
        return Ok(false);
    }
    if rec.mapq() < LR_MIN_MAPQ {
        return Ok(false);
    }
    let pos_i32 = rec.pos();
    if pos_i32 < 0 {
        return Ok(false);
    }
    let pos = pos_i32 as u32;
    let l_seq = rec.len();
    if l_seq == 0 || u32::try_from(l_seq).is_err() {
        return Ok(false);
    }
    let Some(quals) = rec.quals() else {
        return Ok(false);
    };
    if quals.len() != l_seq || quals.iter().all(|&q| q == 0xFF) {
        return Ok(false);
    }
    let packed_seq = rec.packed_seq();
    if packed_seq.len() != l_seq.div_ceil(2) {
        return Ok(false);
    }

    // SAMv1.tex Section 4.2.2: records with > 65,535 CIGAR ops store a 2-op
    // placeholder `[kS, mN]` where `k == l_seq` and `m > 0`, with the real
    // CIGAR in `CG:B,I`. Detect this BEFORE `convert_bam_cigar` because
    // `[kS, mN]` is otherwise syntactically valid!
    let mut raw_cig = rec.cigar();
    let cg_placeholder_ref_span: Option<u32> = match (raw_cig.next(), raw_cig.next(), raw_cig.next())
    {
        (Some(c0), Some(c1), None)
            if (c0 & 0xF) == 4 && (c0 >> 4) as usize == l_seq && (c1 & 0xF) == 3 && (c1 >> 4) > 0 =>
        {
            Some(c1 >> 4)
        }
        _ => None,
    };
    let (ref_consumed, q_consumed) = if let Some(expected_ref_span) = cg_placeholder_ref_span {
        let aux = rec.aux().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM record has long-CIGAR [kS, mN] placeholder but truncated aux block (missing CG:B,I)",
            )
        })?;
        let cg = extract_cg_long_cigar(aux).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM record has long-CIGAR [kS, mN] placeholder without a valid CG:B,I tag",
            )
        })?;
        let (rc, qc) = convert_bam_cigar(cg.into_iter(), cig_tmp).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM record has malformed CG:B,I long CIGAR",
            )
        })?;
        if qc != l_seq || rc == 0 || rc != expected_ref_span {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "BAM CG:B,I long CIGAR mismatch: query_consumed={qc} (l_seq={l_seq}), ref_consumed={rc} (placeholder={expected_ref_span})"
                ),
            ));
        }
        (rc, qc)
    } else {
        let Some((rc, qc)) = convert_bam_cigar(rec.cigar(), cig_tmp) else {
            return Ok(false);
        };
        if qc != l_seq || rc == 0 {
            return Ok(false);
        }
        (rc, qc)
    };
    if q_consumed != l_seq || u32::try_from(cig_tmp.len()).is_err() {
        return Ok(false);
    }
    let Some(end_pos) = pos.checked_add(ref_consumed) else {
        return Ok(false);
    };
    if let Some(ivs) = padded_targets
        && !intervals_overlap_range(ivs, pos, end_pos)
    {
        return Ok(false);
    }

    let hp = if parse_bam_hp {
        rec.aux().map_or(0, extract_hp_tag_from_aux)
    } else {
        0
    };
    let seq_off = out.seq_pool.len() as u64;
    let qual_off = out.qual_pool.len() as u64;
    let cig_off = out.cig_pool.len() as u64;
    out.seq_pool.extend_from_slice(packed_seq);
    out.qual_pool.extend_from_slice(quals);
    out.cig_pool.extend_from_slice(cig_tmp);

    let read_num = if (flag & 0x40) != 0 {
        1u8
    } else if (flag & 0x80) != 0 {
        2u8
    } else {
        0u8
    };
    out.names.push(rec.read_name(), read_num);
    out.reads.push(LongRead {
        seq_off,
        qual_off,
        cig_off,
        pos,
        end_pos,
        seq_len: l_seq as u32,
        n_cig: cig_tmp.len() as u32,
        mq: rec.mapq(),
        is_rev: u8::from((flag & 0x10) != 0),
        is_supp: u8::from((flag & 0x800) != 0),
        hp,
    });
    Ok(true)
}

fn finalize_long_read_buf(buf: &mut LongReadBuf) {
    let n = buf.reads.len();
    if n > 1 {
        let has_names = buf.names.meta.len() == n;
        let mut order: Vec<usize> = (0..n).collect();
        let reads = &buf.reads;
        let name_pool = &buf.names.pool;
        let name_meta = &buf.names.meta;
        order.sort_unstable_by(|&a, &b| {
            let ra = reads[a];
            let rb = reads[b];
            ra.pos
                .cmp(&rb.pos)
                .then_with(|| {
                    if has_names {
                        let (na, rna) = ReadNameTable::get_from(name_pool, name_meta[a]);
                        let (nb, rnb) = ReadNameTable::get_from(name_pool, name_meta[b]);
                        na.cmp(nb).then_with(|| rna.cmp(&rnb))
                    } else {
                        std::cmp::Ordering::Equal
                    }
                })
                .then_with(|| ra.end_pos.cmp(&rb.end_pos))
                .then_with(|| ra.is_rev.cmp(&rb.is_rev))
                .then_with(|| ra.is_supp.cmp(&rb.is_supp))
                .then_with(|| ra.hp.cmp(&rb.hp))
                .then_with(|| ra.mq.cmp(&rb.mq))
                .then_with(|| a.cmp(&b))
        });
        buf.reads = order.iter().map(|&i| reads[i]).collect();
        if has_names {
            buf.names.meta = order.iter().map(|&i| name_meta[i]).collect();
        }
    }
    buf.max_end.clear();
    buf.max_end.reserve(n);
    let mut running = 0u32;
    for rd in &buf.reads {
        running = running.max(rd.end_pos);
        buf.max_end.push(running);
    }
}

fn padded_target_intervals(
    targets: &[(u32, u32)],
    clen: u32,
    phase_reads: bool,
) -> Vec<(u32, u32)> {
    let cap = clen.min(BAI_MAX_COORD);
    let mut padded = Vec::with_capacity(targets.len());
    for &(s, e) in targets {
        let (ps, pe) = if phase_reads && s < e {
            // Account for deletions up to `LR_MAX_INDEL_LEN` bp anchored in the
            // preceding 25 kb partition whose span extends into `[s, e)`.
            let s_anchor = s.saturating_sub(LR_MAX_INDEL_LEN as u32);
            let p_start = (s_anchor / LR_PARTITION_BP) * LR_PARTITION_BP;
            let p_end = e
                .div_ceil(LR_PARTITION_BP)
                .saturating_mul(LR_PARTITION_BP);
            (
                p_start.saturating_sub(TARGET_READ_PAD_PHASE).min(cap),
                p_end.saturating_add(TARGET_READ_PAD_PHASE).min(cap),
            )
        } else {
            (
                s.saturating_sub(TARGET_READ_PAD).min(cap),
                e.saturating_add(TARGET_READ_PAD).min(cap),
            )
        };
        if ps < pe {
            padded.push((ps, pe));
        }
    }
    merge_intervals(&mut padded);
    padded
}

fn load_contig_long_reads_indexed(
    bam_path: &Path,
    tid: usize,
    clen: u32,
    targets: Option<&[(u32, u32)]>,
    inflate_threads: usize,
    parse_bam_hp: bool,
    preset: LongReadPreset,
) -> io::Result<LongReadBuf> {
    let mut out = LongReadBuf::default();
    if clen == 0 {
        return Ok(out);
    }
    if clen > BAI_MAX_COORD {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "contig tid={tid} length {clen} exceeds BAI coordinate limit ({BAI_MAX_COORD})"
            ),
        ));
    }
    let padded_owned: Option<Vec<(u32, u32)>> =
        targets.map(|ivs| padded_target_intervals(ivs, clen, !parse_bam_hp));
    let query_ivs: Vec<(usize, u32, u32)> = match &padded_owned {
        Some(padded) => padded.iter().map(|&(s, e)| (tid, s, e)).collect(),
        None => vec![(tid, 0, clen)],
    };
    if query_ivs.is_empty() {
        return Ok(out);
    }
    let mut q = ParallelBamQuery::open(bam_path, &query_ivs, inflate_threads)?;
    let mut cig_tmp = Vec::with_capacity(256);
    let tid_i32 = tid as i32;
    let padded_ref = padded_owned.as_deref();
    while let Some(raw) = q.next_record()? {
        let rec = RecordView::new(raw)?;
        if rec.ref_id() != tid_i32 {
            continue;
        }
        filter_and_pack_long_read(rec, &mut cig_tmp, &mut out, padded_ref, parse_bam_hp, preset)?;
    }
    finalize_long_read_buf(&mut out);
    Ok(out)
}

#[inline]
fn long_read_buf_retained_bytes(buf: &LongReadBuf) -> usize {
    buf.seq_pool.len()
        + buf.qual_pool.len()
        + buf.cig_pool.len() * std::mem::size_of::<u32>()
        + buf.reads.len() * std::mem::size_of::<LongRead>()
        + buf.names.pool.len()
        + buf.names.meta.len() * std::mem::size_of::<u64>()
}

fn load_all_contigs_unindexed(
    bam_path: &Path,
    active_contigs: &[(usize, String, u32)],
    targets_by_name: Option<&HashMap<String, Vec<(u32, u32)>>>,
    inflate_threads: usize,
    parse_bam_hp: bool,
    preset: LongReadPreset,
) -> io::Result<Vec<LongReadBuf>> {
    load_all_contigs_unindexed_with_limit(
        bam_path,
        active_contigs,
        targets_by_name,
        inflate_threads,
        MAX_UNINDEXED_MULTI_CONTIG_BAM_BYTES as usize,
        parse_bam_hp,
        preset,
    )
}

fn load_all_contigs_unindexed_with_limit(
    bam_path: &Path,
    active_contigs: &[(usize, String, u32)],
    targets_by_name: Option<&HashMap<String, Vec<(u32, u32)>>>,
    inflate_threads: usize,
    max_retained_bytes: usize,
    parse_bam_hp: bool,
    preset: LongReadPreset,
) -> io::Result<Vec<LongReadBuf>> {
    if active_contigs.len() > 1 && targets_by_name.is_none() {
        let file_len = fs::metadata(bam_path)?.len();
        if file_len > MAX_UNINDEXED_MULTI_CONTIG_BAM_BYTES {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "unindexed multi-contig BAM {} ({:.2} GiB) requires a .bai index (or --targets) to avoid unbounded memory usage",
                    bam_path.display(),
                    file_len as f64 / (1u64 << 30) as f64
                ),
            ));
        }
    }
    let mut stream = BamStream::open(bam_path, 4096, 4, inflate_threads.max(1))?;
    let mut tid_to_slot: HashMap<i32, usize> = HashMap::new();
    let mut padded_by_slot: Vec<Option<Vec<(u32, u32)>>> = Vec::with_capacity(active_contigs.len());
    for (slot, (_, name, clen)) in active_contigs.iter().enumerate() {
        if let Some(tid) = stream
            .header
            .refs
            .iter()
            .position(|r| r.name == name.as_bytes())
        {
            tid_to_slot.insert(tid as i32, slot);
        }
        let padded = targets_by_name
            .and_then(|m| m.get(name))
            .map(|ivs| padded_target_intervals(ivs, *clen, !parse_bam_hp));
        padded_by_slot.push(padded);
    }
    let mut bufs: Vec<LongReadBuf> = (0..active_contigs.len())
        .map(|_| LongReadBuf::default())
        .collect();
    let mut cig_tmp = Vec::with_capacity(256);
    let mut retained_bytes = 0usize;
    while let Some(batch) = stream.next_batch()? {
        for i in 0..batch.len() {
            let rec = RecordView::new(batch.record(i))?;
            let Some(&slot) = tid_to_slot.get(&rec.ref_id()) else {
                continue;
            };
            let before = long_read_buf_retained_bytes(&bufs[slot]);
            let kept = filter_and_pack_long_read(
                rec,
                &mut cig_tmp,
                &mut bufs[slot],
                padded_by_slot[slot].as_deref(),
                parse_bam_hp,
                preset,
            )?;
            if kept {
                let after = long_read_buf_retained_bytes(&bufs[slot]);
                retained_bytes += after.saturating_sub(before);
                if retained_bytes > max_retained_bytes {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "unindexed BAM {} retained buffer exceeded {:.2} GiB limit; create a .bai index (`samtools index`) before running `bmb longread`",
                            bam_path.display(),
                            max_retained_bytes as f64 / (1u64 << 30) as f64
                        ),
                    ));
                }
            }
        }
    }
    for buf in &mut bufs {
        finalize_long_read_buf(buf);
    }
    Ok(bufs)
}

// ---------------- Long-read AlleleCounter helpers ----------------

/// DeepVariant `AlleleCounter::MakeIndelReadAllele` validity for long reads
/// (4-bit BAM seq slice, max indel length `LR_MAX_INDEL_LEN`).
#[inline]
fn lr_indel_allele_anchor(
    seq_slice: &[u8],
    seq_len: usize,
    qpos: usize,
    rpos: u32,
    cw: u32,
    refseq: &[u8],
) -> Option<u8> {
    let len = (cw >> 4) as usize;
    let op = cw & 0xF;
    if len == 0 || rpos == 0 || rpos as usize > refseq.len() {
        return None;
    }
    let prev = if qpos > 0 {
        if qpos > seq_len {
            return None;
        }
        lr_base_ascii(seq_slice, qpos - 1)
    } else {
        refseq[rpos as usize - 1].to_ascii_uppercase()
    };
    if base_to_2bit(prev) >= 4 {
        return None;
    }
    match op {
        1 | 3 => {
            if op == 1 && len > LR_MAX_INDEL_LEN {
                return None;
            }
            if qpos + len > seq_len {
                return None;
            }
            for i in 0..len {
                if lr_base_2bit(seq_slice, qpos + i) >= 4 {
                    return None;
                }
            }
        }
        2 => {
            if len > LR_MAX_INDEL_LEN {
                return None;
            }
            let r = refseq.get(rpos as usize..rpos as usize + len)?;
            if r.iter().any(|&b| base_to_2bit(b) >= 4) {
                return None;
            }
        }
        _ => return None,
    }
    Some(prev)
}

#[inline]
fn lr_match_end_superseded(
    seq_slice: &[u8],
    seq_len: usize,
    cig: &[u32],
    next_ci: usize,
    qpos_end: usize,
    rpos_end: u32,
    refseq: &[u8],
) -> bool {
    cig.get(next_ci).is_some_and(|&ncw| {
        matches!(ncw & 0xF, 1..=3)
            && lr_indel_allele_anchor(seq_slice, seq_len, qpos_end, rpos_end, ncw, refseq).is_some()
    })
}

/// What a single long read contributes to DeepVariant `AlleleCounter` at `site_pos`.
#[derive(Debug, Clone, Copy)]
enum ReadSiteObs {
    None,
    Base {
        base: u8,
        bq: u8,
    },
    Ins {
        anchor: u8,
        seq_start: usize,
        len: usize,
        mean_bq: u32,
    },
    Del {
        anchor: u8,
        len: usize,
        bq: u32,
    },
    SoftClip,
}

/// Fast CIGAR walk returning the exact `AlleleCounter` observation of `rd` at `site_pos`.
fn classify_read_at_site(
    rd: &LongRead,
    seq_slice: &[u8],
    qual_slice: &[u8],
    cig: &[u32],
    refseq: &[u8],
    site_pos: u32,
) -> ReadSiteObs {
    if site_pos < rd.pos.saturating_sub(1) || site_pos >= rd.end_pos {
        return ReadSiteObs::None;
    }
    let slen = rd.seq_len as usize;
    let mut rp = rd.pos;
    let mut qp = 0usize;
    for (ci, &cw) in cig.iter().enumerate() {
        let len = (cw >> 4) as usize;
        let op = cw & 0xF;
        match op {
            0 => {
                let rp_end = rp + len as u32;
                if site_pos >= rp && site_pos < rp_end {
                    let offset = (site_pos - rp) as usize;
                    if offset + 1 == len
                        && lr_match_end_superseded(
                            seq_slice,
                            slen,
                            cig,
                            ci + 1,
                            qp + len,
                            rp_end,
                            refseq,
                        )
                    {
                        // Handled by the immediately following INS/DEL/S op.
                    } else {
                        let base = lr_base_ascii(seq_slice, qp + offset);
                        if base_to_2bit(base) < 4 {
                            return ReadSiteObs::Base {
                                base,
                                bq: qual_slice[qp + offset],
                            };
                        }
                        return ReadSiteObs::None;
                    }
                }
                rp = rp_end;
                qp += len;
                if rp > site_pos + 1 {
                    break;
                }
            }
            1 => {
                if rp == site_pos + 1
                    && !lr_match_end_superseded(
                        seq_slice,
                        slen,
                        cig,
                        ci + 1,
                        qp + len,
                        rp,
                        refseq,
                    )
                    && let Some(anchor) = lr_indel_allele_anchor(seq_slice, slen, qp, rp, cw, refseq)
                {
                    let bsum: u32 = qual_slice[qp..qp + len]
                        .iter()
                        .map(|&q| u32::from(q))
                        .sum();
                    return ReadSiteObs::Ins {
                        anchor,
                        seq_start: qp,
                        len,
                        mean_bq: bsum / len as u32,
                    };
                }
                qp += len;
            }
            2 => {
                if rp == site_pos + 1
                    && let Some(anchor) = lr_indel_allele_anchor(seq_slice, slen, qp, rp, cw, refseq)
                {
                    let bq = u32::from(qual_slice[qp.saturating_sub(1)]);
                    return ReadSiteObs::Del { anchor, len, bq };
                }
                rp += len as u32;
                if rp > site_pos + 1 {
                    break;
                }
            }
            3 => {
                if rp == site_pos + 1
                    && !lr_match_end_superseded(
                        seq_slice,
                        slen,
                        cig,
                        ci + 1,
                        qp + len,
                        rp,
                        refseq,
                    )
                    && lr_indel_allele_anchor(seq_slice, slen, qp, rp, cw, refseq).is_some()
                {
                    return ReadSiteObs::SoftClip;
                }
                qp += len;
            }
            4 => {
                rp += len as u32;
                if rp > site_pos + 1 {
                    break;
                }
            }
            _ => {}
        }
    }
    ReadSiteObs::None
}

#[inline]
fn obs_matches_alt(obs: ReadSiteObs, seq_slice: &[u8], al: &AltAllele, require_hq: bool) -> bool {
    match obs {
        ReadSiteObs::Base { base, bq } => {
            al.kind == 0 && base == al.snp_base && (!require_hq || bq >= LR_MIN_BQ)
        }
        ReadSiteObs::Ins {
            anchor,
            seq_start,
            len,
            mean_bq,
        } => {
            al.kind == 1
                && anchor == al.anchor
                && len == al.indel_len as usize
                && (!require_hq || mean_bq >= u32::from(LR_MIN_BQ))
                && (0..len).all(|i| lr_base_ascii(seq_slice, seq_start + i) == al.ins_seq[i])
        }
        ReadSiteObs::Del { anchor, len, .. } => {
            al.kind == 2 && anchor == al.anchor && len == (-al.indel_len) as usize
        }
        _ => false,
    }
}

/// Whether `rd` carries `al` at `site_pos` (matching DeepVariant `allele_support`,
/// which requires `mean_bq >= 10` for insertions, and matches `AlleleCounter`).
#[inline]
fn lr_read_supports_allele(
    rd: &LongRead,
    seq_slice: &[u8],
    qual_slice: &[u8],
    cig: &[u32],
    refseq: &[u8],
    site_pos: u32,
    al: &AltAllele,
) -> bool {
    let obs = classify_read_at_site(rd, seq_slice, qual_slice, cig, refseq, site_pos);
    // Upstream `ReadSupportsVariant` checks membership in `dv_call.allele_support[alt]`.
    // In `AlleleCounter`, low-BQ insertions are skipped from `allele_support`, while SNPs
    // and deletions are matched by base/anchor+length.
    match obs {
        ReadSiteObs::Base { base, .. } => al.kind == 0 && base == al.snp_base,
        ReadSiteObs::Ins { .. } => obs_matches_alt(obs, seq_slice, al, false),
        ReadSiteObs::Del { .. } => obs_matches_alt(obs, seq_slice, al, false),
        _ => false,
    }
}

/// DeepVariant `EncodeRead` (`pileup_channel_lib.cc:147-149, 217-260`) drops a
/// read if ANY operation drawn at `site_pos` (both a match base at `site_pos`
/// AND any immediately following INS/DEL anchored at `site_pos`) has `BQ < min_bq`.
fn lr_low_bq_at_site(
    rd_pos: u32,
    qual_slice: &[u8],
    cig: &[u32],
    site_pos: u32,
    min_bq: u8,
) -> bool {
    let mut rp = rd_pos;
    let mut qp = 0usize;
    for &cw in cig {
        let len = (cw >> 4) as usize;
        match cw & 0xF {
            0 => {
                if site_pos >= rp
                    && site_pos < rp + len as u32
                    && qual_slice[qp + (site_pos - rp) as usize] < min_bq
                {
                    return true;
                }
                rp += len as u32;
                qp += len;
                if rp > site_pos + 1 {
                    break;
                }
            }
            1 => {
                if rp > 0 && rp - 1 == site_pos && qual_slice[qp] < min_bq {
                    return true;
                }
                qp += len;
            }
            2 => {
                if rp > 0 && rp - 1 == site_pos && qp > 0 && qual_slice[qp - 1] < min_bq {
                    return true;
                }
                rp += len as u32;
                if rp > site_pos + 1 {
                    break;
                }
            }
            3 => qp += len,
            4 => {
                rp += len as u32;
                if rp > site_pos + 1 {
                    break;
                }
            }
            _ => {}
        }
    }
    false
}

// ---------------- Candidate discovery & 106-feature Small Model ----------------

/// Per-base low-BQ (< 10) tally (supports uncapped Phred qualities).
#[derive(Debug, Clone, Copy, Default)]
struct LrLoStat {
    cnt: u16,
    rev: u16,
    sum_mq: u32,
    sum_bq: u32,
}

impl LrLoStat {
    #[inline]
    fn add(&mut self, mq: u8, bq: u8, is_rev: u8) {
        self.cnt = self.cnt.saturating_add(1);
        self.rev = self.rev.saturating_add(u16::from(is_rev));
        self.sum_mq += u32::from(mq);
        self.sum_bq += u32::from(bq);
    }

    #[inline]
    fn plus_hq(&self, hq: &BaseStat) -> BaseStat {
        BaseStat {
            cnt: hq.cnt.saturating_add(self.cnt),
            sum_rev: hq.sum_rev.saturating_add(self.rev),
            sum_mq: hq.sum_mq + self.sum_mq,
            sum_bq: hq.sum_bq + self.sum_bq,
        }
    }
}

#[derive(Debug, Clone, Copy, Default)]
struct LrPosPileup {
    dp_hq: u16,
    nonref_all: u16,
    b: [BaseStat; 4],
    lo: [LrLoStat; 4],
}

#[derive(Hash, PartialEq, Eq, Clone)]
struct LrIndelKey {
    pos: u32,
    len: i16,
    anchor: u8,
    seq: Vec<u8>,
}

/// PacBio HiFi indel allele fraction threshold:
/// `indel_len <= vsc_small_indel_threshold (1)` -> `0.12`, else `0.05`.
#[inline]
pub const fn pacbio_indel_min_fraction(indel_abs_len: usize) -> f64 {
    if indel_abs_len <= LR_SMALL_INDEL_THRESHOLD {
        LR_MIN_FRACTION_SMALL_INDELS
    } else {
        LR_MIN_FRACTION_LARGE_INDELS
    }
}

/// Encode 12 `BaseFeature`s (`make_small_model_examples.py::FeatureEncoder`).
///
/// NOTE: `total_depth` is ALWAYS the unfiltered total depth across all haplotypes
/// (`FeatureEncoder._get_total_depth` reads `self.candidate.ref_support_ext` and
/// `self.candidate.allele_support_ext` directly, even when `haplotype` is 0/1/2).
#[inline]
pub fn encode_base_features_12(
    ref_s: &BaseStat,
    alt_s: &BaseStat,
    unfiltered_total_depth: u32,
) -> [f32; 12] {
    let n_ref = u32::from(ref_s.cnt);
    let n_alt = u32::from(alt_s.cnt);
    let alt_idx_dp = n_ref + n_alt;
    let mean = |sum: u32, n: u32| sum.checked_div(n).unwrap_or(0) as f32;
    [
        n_ref as f32,
        n_alt as f32,
        alt_idx_dp as f32,
        unfiltered_total_depth as f32,
        mean(100 * n_alt, unfiltered_total_depth),
        mean(100 * n_alt, alt_idx_dp),
        mean(ref_s.sum_mq, n_ref),
        mean(alt_s.sum_mq, n_alt),
        mean(ref_s.sum_bq, n_ref),
        mean(alt_s.sum_bq, n_alt),
        mean(100 * u32::from(ref_s.sum_rev), n_ref),
        mean(100 * u32::from(alt_s.sum_rev), n_alt),
    ]
}

/// Compact per-25 kb-partition DirectPhasing read haplotype table for a contig.
///
/// For any candidate at `site_pos`, partition `p = site_pos / LR_PARTITION_BP`
/// stores a contiguous slice of `HP` tags (`0`, `1`, or `2`) covering global
/// read indices `r_lo..r_hi`, giving `O(1)` lookup with zero hashing for both
/// 106-feature Small Model extraction and pileup rendering. For presets using
/// `CH_READ_SUPPORTS_VARIANT_FUZZY` (ONT), also stores per-site `ALT_PS[1..]`
/// alt-allele phase tags (`0`, `1`, or `2`).
#[derive(Debug, Default, Clone)]
pub struct PartitionHpTable {
    /// Per-partition `(r_lo, r_hi, data_off)` into `phases`.
    parts: Vec<(usize, usize, usize)>,
    /// Flat array of `0 / 1 / 2` HP tags across all phased partitions.
    phases: Vec<u8>,
    /// Per-site `(start, len)` slices into `site_alt_phases` (empty for PacBio).
    site_alt_phase_ranges: Vec<(usize, usize)>,
    /// Flat array of `ALT_PS[1..]` alt-allele phases (`0 / 1 / 2`) per site.
    site_alt_phases: Vec<u8>,
    /// Number of alignment records in the contig buffer assigned `HP=1` or
    /// `HP=2` in at least one partition.
    pub phased_alignments: usize,
    /// Total alignment records in the contig buffer.
    pub total_reads: usize,
    /// Wall time spent running DirectPhasing for this contig (seconds).
    pub phasing_s: f64,
}

impl PartitionHpTable {
    /// Look up the DirectPhasing `HP` tag (`0`, `1`, or `2`) for global read
    /// index `read_idx` in the 25 kb partition containing `site_pos`.
    #[inline]
    pub fn hp_for_site_read(&self, site_pos: u32, read_idx: usize) -> u8 {
        let p = (site_pos / LR_PARTITION_BP) as usize;
        if let Some(&(r_lo, r_hi, off)) = self.parts.get(p)
            && read_idx >= r_lo
            && read_idx < r_hi
        {
            return self.phases[off + (read_idx - r_lo)];
        }
        0
    }

    /// Look up per-site `ALT_PS[1..]` alt-allele phase tags (`0`, `1`, or `2`)
    /// computed via `DirectPhasing::phased_variants()` + `infer_allele_phase()`
    /// (empty slice when unavailable or for presets that don't use Channel 25).
    #[inline]
    pub fn alt_phases_for_site(&self, site_idx: usize) -> &[u8] {
        if let Some(&(off, len)) = self.site_alt_phase_ranges.get(site_idx) {
            &self.site_alt_phases[off..off + len]
        } else {
            &[]
        }
    }
}

/// Compact candidate descriptor retained across stripes for per-partition
/// DirectPhasing.
#[derive(Debug, Clone, Copy)]
struct PhasingSite {
    pos: u32,
    end_pos: u32,
    num_called_alleles: u8,
    is_pure_snp: bool,
    /// Bitmask of called SNP alt bases (`A=1, C=2, G=4, T=8`) when `is_pure_snp`.
    snp_alt_mask: u8,
}

#[derive(Debug, Clone, Copy, Default)]
struct FlankPileup {
    dp_hq: u16,
    b_cnt: [u16; 4],
}

/// Discover long-read candidate `PhasingSite`s inside padding flank `[win_lo, win_hi)`
/// using **only** `core_reads` (reads overlapping the unpadded 25 kb partition
/// `[p_start, p_end)`), matching upstream `make_examples_core.py:2264, 2869-2893`.
fn discover_flank_phasing_sites(
    core_reads: &[usize],
    buf: &LongReadBuf,
    refseq: &[u8],
    win_lo: u32,
    win_hi: u32,
    preset: LongReadPreset,
) -> Vec<PhasingSite> {
    let clen = refseq.len() as u32;
    let win_hi = win_hi.min(clen);
    if win_lo >= win_hi || core_reads.is_empty() {
        return Vec::new();
    }
    let min_bq = preset.min_bq();
    let min_frac_snps = preset.min_fraction_snps();
    let wlen = (win_hi - win_lo) as usize;
    let mut pile = vec![FlankPileup::default(); wlen];
    let mut ind_map: HashMap<LrIndelKey, u16> = HashMap::new();

    for &ri in core_reads {
        let rd = &buf.reads[ri];
        if rd.end_pos <= win_lo || rd.pos > win_hi {
            continue;
        }
        let slen = rd.seq_len as usize;
        let seq_slice = buf.seq_slice(rd);
        let qual_slice = buf.qual_slice(rd);
        let cig = buf.cig_slice(rd);
        let mut rpos = rd.pos;
        let mut qpos = 0usize;

        for (ci, &cw) in cig.iter().enumerate() {
            let len = (cw >> 4) as usize;
            let op = cw & 0xF;
            match op {
                0 => {
                    let rpos_end = rpos + len as u32;
                    if rpos_end > win_lo && rpos < win_hi {
                        let superseded = len > 0
                            && lr_match_end_superseded(
                                seq_slice,
                                slen,
                                cig,
                                ci + 1,
                                qpos + len,
                                rpos_end,
                                refseq,
                            );
                        let m_end = if superseded { len - 1 } else { len };
                        let i0 = win_lo.saturating_sub(rpos) as usize;
                        let i1 = (win_hi.saturating_sub(rpos) as usize).min(m_end);
                        if i0 < i1 {
                            let p0 = (rpos as usize + i0) - win_lo as usize;
                            for off in 0..(i1 - i0) {
                                let qi = qpos + i0 + off;
                                let bi = lr_base_2bit(seq_slice, qi);
                                if bi >= 4 {
                                    continue;
                                }
                                if qual_slice[qi] >= min_bq {
                                    let pp = &mut pile[p0 + off];
                                    pp.dp_hq = pp.dp_hq.saturating_add(1);
                                    pp.b_cnt[usize::from(bi)] =
                                        pp.b_cnt[usize::from(bi)].saturating_add(1);
                                }
                            }
                        }
                    }
                    rpos = rpos_end;
                    qpos += len;
                    if rpos > win_hi {
                        break;
                    }
                }
                1 => {
                    if rpos > win_lo
                        && rpos <= win_hi
                        && !lr_match_end_superseded(
                            seq_slice,
                            slen,
                            cig,
                            ci + 1,
                            qpos + len,
                            rpos,
                            refseq,
                        )
                        && let Some(anchor_b) =
                            lr_indel_allele_anchor(seq_slice, slen, qpos, rpos, cw, refseq)
                    {
                        let bsum: u32 = qual_slice[qpos..qpos + len]
                            .iter()
                            .map(|&q| u32::from(q))
                            .sum();
                        if bsum / len as u32 >= u32::from(min_bq) {
                            let anchor = rpos - 1;
                            let pp = &mut pile[(anchor - win_lo) as usize];
                            pp.dp_hq = pp.dp_hq.saturating_add(1);
                            let mut seq_vec = Vec::with_capacity(len);
                            for i in 0..len {
                                seq_vec.push(lr_base_ascii(seq_slice, qpos + i));
                            }
                            let ik = LrIndelKey {
                                pos: anchor,
                                len: len as i16,
                                anchor: anchor_b,
                                seq: seq_vec,
                            };
                            let e = ind_map.entry(ik).or_default();
                            *e = e.saturating_add(1);
                        }
                    }
                    qpos += len;
                }
                2 => {
                    if rpos > win_lo
                        && rpos <= win_hi
                        && let Some(anchor_b) =
                            lr_indel_allele_anchor(seq_slice, slen, qpos, rpos, cw, refseq)
                    {
                        let anchor = rpos - 1;
                        let pp = &mut pile[(anchor - win_lo) as usize];
                        pp.dp_hq = pp.dp_hq.saturating_add(1);
                        let ik = LrIndelKey {
                            pos: anchor,
                            len: -(len as i16),
                            anchor: anchor_b,
                            seq: Vec::new(),
                        };
                        let e = ind_map.entry(ik).or_default();
                        *e = e.saturating_add(1);
                    }
                    rpos += len as u32;
                    if rpos > win_hi {
                        break;
                    }
                }
                3 => {
                    if rpos > win_lo
                        && rpos <= win_hi
                        && !lr_match_end_superseded(
                            seq_slice,
                            slen,
                            cig,
                            ci + 1,
                            qpos + len,
                            rpos,
                            refseq,
                        )
                        && lr_indel_allele_anchor(seq_slice, slen, qpos, rpos, cw, refseq).is_some()
                    {
                        let bsum: u32 = qual_slice[qpos..qpos + len]
                            .iter()
                            .map(|&q| u32::from(q))
                            .sum();
                        if bsum / len as u32 >= u32::from(min_bq) {
                            let anchor = rpos - 1;
                            let pp = &mut pile[(anchor - win_lo) as usize];
                            pp.dp_hq = pp.dp_hq.saturating_add(1);
                        }
                    }
                    qpos += len;
                }
                4 => {
                    rpos += len as u32;
                    if rpos > win_hi {
                        break;
                    }
                }
                _ => {}
            }
        }
    }

    let mut indels_at: HashMap<u32, Vec<(LrIndelKey, u16)>> = HashMap::new();
    let mut has_ind = vec![false; wlen];
    for (k, cnt) in ind_map {
        let idx = (k.pos - win_lo) as usize;
        let dp = pile[idx].dp_hq;
        if cnt >= LR_MIN_COUNT_INDELS && dp > 0 {
            let vaf = f64::from(cnt) / f64::from(dp);
            if vaf >= preset.indel_min_fraction(usize::from(k.len.unsigned_abs())) {
                has_ind[idx] = true;
                indels_at.entry(k.pos).or_default().push((k, cnt));
            }
        }
    }

    let mut out: Vec<PhasingSite> = Vec::new();
    for pos in win_lo..win_hi {
        let idx = (pos - win_lo) as usize;
        let pp = &pile[idx];
        if pp.dp_hq < LR_MIN_COUNT_SNPS.min(LR_MIN_COUNT_INDELS) {
            continue;
        }
        let rbi = base_to_2bit(refseq[pos as usize]);
        if rbi >= 4 {
            continue;
        }
        let snp_ok = |b: u8| {
            let c = pp.b_cnt[usize::from(b)];
            c >= LR_MIN_COUNT_SNPS && (f64::from(c) / f64::from(pp.dp_hq)) >= min_frac_snps
        };
        if !has_ind[idx] && !(0..4u8).any(|b| b != rbi && snp_ok(b)) {
            continue;
        }

        // Collect (cnt, kind, snp_base, indel_len, anchor, seq) to match top-8 truncation.
        let mut alts: Vec<(u16, u8, u8, i16, u8, Vec<u8>)> = Vec::new();
        for b in 0..4u8 {
            if b != rbi && snp_ok(b) {
                alts.push((pp.b_cnt[usize::from(b)], 0, bit2_to_ascii(b), 0, 0, Vec::new()));
            }
        }
        if let Some(ivec) = indels_at.get(&pos).filter(|_| has_ind[idx]) {
            for (ik, cnt) in ivec {
                let kind = if ik.len > 0 { 1u8 } else { 2u8 };
                alts.push((*cnt, kind, 0, ik.len, ik.anchor, ik.seq.clone()));
            }
        }
        if alts.is_empty() {
            continue;
        }
        if alts.len() > 8 {
            alts.sort_unstable_by(|a, b| {
                b.0.cmp(&a.0)
                    .then_with(|| a.1.cmp(&b.1))
                    .then_with(|| a.2.cmp(&b.2))
                    .then_with(|| a.3.cmp(&b.3))
                    .then_with(|| a.4.cmp(&b.4))
                    .then_with(|| a.5.cmp(&b.5))
            });
            alts.truncate(8);
        }
        let max_del = alts
            .iter()
            .filter(|a| a.1 == 2)
            .map(|a| (-a.3) as usize)
            .max()
            .unwrap_or(0);
        if (pos as usize) + 1 + max_del > clen as usize {
            continue;
        }
        let is_pure_snp = max_del == 0 && alts.iter().all(|a| a.1 == 0);
        let mut snp_alt_mask = 0u8;
        if is_pure_snp {
            for a in &alts {
                let b2 = base_to_2bit(a.2);
                if b2 < 4 {
                    snp_alt_mask |= 1 << b2;
                }
            }
        }
        out.push(PhasingSite {
            pos,
            end_pos: pos + 1 + max_del as u32,
            num_called_alleles: alts.len() as u8,
            is_pure_snp,
            snp_alt_mask,
        });
    }
    out
}

/// Compute exact per-haplotype `(ref_hp[0..3], alt_hp[alt_i][0..3])` all-reads
/// `BaseStat`s at a candidate site for the 106-feature haplotype Small Model.
fn compute_site_hp_stats(
    pos: u32,
    ref_base: u8,
    alts: &[AltAllele],
    buf: &LongReadBuf,
    refseq: &[u8],
    hp_table: Option<&PartitionHpTable>,
) -> ([BaseStat; 3], Vec<[BaseStat; 3]>) {
    let mut ref_hp = [BaseStat::default(); 3];
    let mut alt_hp = vec![[BaseStat::default(); 3]; alts.len()];
    let (r_lo, r_hi) = buf.overlap_range(pos, pos.saturating_add(2));
    for (rel, rd) in buf.reads[r_lo..r_hi].iter().enumerate() {
        if rd.end_pos <= pos {
            continue;
        }
        let ri = r_lo + rel;
        let seq_slice = buf.seq_slice(rd);
        let qual_slice = buf.qual_slice(rd);
        let cig = buf.cig_slice(rd);
        let obs = classify_read_at_site(rd, seq_slice, qual_slice, cig, refseq, pos);
        let hp = match hp_table {
            Some(t) => t.hp_for_site_read(pos, ri),
            None => rd.hp,
        };
        let h = usize::from(hp.min(2));
        match obs {
            ReadSiteObs::Base { base, bq } => {
                if base == ref_base {
                    ref_hp[h].add(rd.mq, u32::from(bq), rd.is_rev);
                } else {
                    for (ai, al) in alts.iter().enumerate() {
                        if al.kind == 0 && al.snp_base == base {
                            alt_hp[ai][h].add(rd.mq, u32::from(bq), rd.is_rev);
                            break;
                        }
                    }
                }
            }
            ReadSiteObs::Ins {
                anchor,
                seq_start,
                len,
                mean_bq,
            } => {
                for (ai, al) in alts.iter().enumerate() {
                    if al.kind == 1
                        && al.anchor == anchor
                        && al.indel_len as usize == len
                        && (0..len).all(|i| lr_base_ascii(seq_slice, seq_start + i) == al.ins_seq[i])
                    {
                        alt_hp[ai][h].add(rd.mq, mean_bq, rd.is_rev);
                        break;
                    }
                }
            }
            ReadSiteObs::Del { anchor, len, bq } => {
                for (ai, al) in alts.iter().enumerate() {
                    if al.kind == 2 && al.anchor == anchor && (-al.indel_len) as usize == len {
                        alt_hp[ai][h].add(rd.mq, bq, rd.is_rev);
                        break;
                    }
                }
            }
            ReadSiteObs::None | ReadSiteObs::SoftClip => {}
        }
    }
    (ref_hp, alt_hp)
}

/// Match a classified read observation against `alts`, returning the first matching alt index.
#[inline]
fn find_matching_alt_idx(obs: ReadSiteObs, seq_slice: &[u8], alts: &[AltAllele]) -> Option<usize> {
    match obs {
        ReadSiteObs::Base { base, .. } => alts
            .iter()
            .position(|al| al.kind == 0 && al.snp_base == base),
        ReadSiteObs::Ins { .. } | ReadSiteObs::Del { .. } => alts
            .iter()
            .position(|al| obs_matches_alt(obs, seq_slice, al, false)),
        ReadSiteObs::None | ReadSiteObs::SoftClip => None,
    }
}

/// Phase every active 25 kb partition on a contig independently in parallel
/// using upstream-exact `DirectPhasing` with ±20% (±5 kb) region padding.
///
/// Matches upstream `make_examples_core.py:2264, 2869-2893`: only reads
/// overlapping the unpadded core partition `[p_start, p_end)` participate in
/// padding candidate discovery, `ref_total` depth checks, and the phasing graph.
/// When `preset.uses_fuzzy_support_channel()` (ONT), also computes per-site
/// `ALT_PS[1..]` allele phases via `DirectPhasing::phased_variants()` and
/// `infer_allele_phase()` (`make_examples_core.py:2640-2785`).
fn phase_contig_partitions(
    buf: &LongReadBuf,
    refseq: &[u8],
    all_sites: &[Site],
    all_phasing_sites: &[PhasingSite],
    preset: LongReadPreset,
) -> PartitionHpTable {
    let t_phase = Instant::now();
    let clen = refseq.len() as u32;
    let total_reads = buf.reads.len();
    if clen == 0 || total_reads == 0 || all_sites.is_empty() {
        return PartitionHpTable {
            parts: Vec::new(),
            phases: Vec::new(),
            site_alt_phase_ranges: Vec::new(),
            site_alt_phases: Vec::new(),
            phased_alignments: 0,
            total_reads,
            phasing_s: t_phase.elapsed().as_secs_f64(),
        };
    }

    let n_parts = clen.div_ceil(LR_PARTITION_BP) as usize;
    let has_names = buf.names.meta.len() == total_reads;
    let min_bq = preset.min_bq();
    let compute_alt_ps = preset.uses_fuzzy_support_channel();

    type PartPhaseOut = (usize, usize, Vec<u8>, Vec<(usize, Vec<u8>)>);
    let part_results: Vec<PartPhaseOut> = (0..n_parts)
        .into_par_iter()
        .map(|p| {
            let p_start = (p as u32).saturating_mul(LR_PARTITION_BP);
            let p_end = p_start.saturating_add(LR_PARTITION_BP).min(clen);
            // Skip partitions with zero emitted candidate sites.
            let s_lo = all_sites.partition_point(|s| s.pos < p_start);
            if s_lo >= all_sites.len() || all_sites[s_lo].pos >= p_end {
                return (0usize, 0usize, Vec::new(), Vec::new());
            }
            let s_hi = s_lo + all_sites[s_lo..].partition_point(|s| s.pos < p_end);

            let pad = ((u64::from(p_end - p_start) * u64::from(PHASE_READS_REGION_PADDING_PCT))
                / 100) as u32;
            let e_start = p_start.saturating_sub(pad);
            let e_end = p_end.saturating_add(pad).min(clen);

            // Restrict reads strictly to those overlapping the unpadded core
            // partition `[p_start, p_end)` (`rd.pos < p_end && rd.end_pos > p_start`).
            let (r_lo, r_hi) = buf.overlap_range(p_start, p_end);
            if r_lo >= r_hi {
                return (r_lo, r_hi, Vec::new(), Vec::new());
            }
            let mut core_reads: Vec<usize> = Vec::with_capacity(r_hi - r_lo);
            let mut core_max_end: Vec<u32> = Vec::with_capacity(r_hi - r_lo);
            let mut running_end = 0u32;
            for ri in r_lo..r_hi {
                let rd = &buf.reads[ri];
                if rd.pos < p_end && rd.end_pos > p_start {
                    core_reads.push(ri);
                    running_end = running_end.max(rd.end_pos);
                    core_max_end.push(running_end);
                }
            }
            if core_reads.is_empty() {
                return (r_lo, r_hi, vec![0u8; r_hi - r_lo], Vec::new());
            }

            // Recompute ALL phasing candidates across `[e_start, e_end)` strictly
            // from `core_reads` so even a non-core read starting at `p_end` with
            // a leading soft clip cannot leak depth into `p_end - 1`.
            let _ = all_phasing_sites;
            let window_cands =
                discover_flank_phasing_sites(&core_reads, buf, refseq, e_start, e_end, preset);

            let total_cands = window_cands.len();
            if total_cands == 0 || total_cands > DEFAULT_PHASE_MAX_CANDIDATES {
                return (r_lo, r_hi, vec![0u8; r_hi - r_lo], Vec::new());
            }

            // Map each core-overlapping alignment to its canonical `(qname, read_num)`
            // key ID so primary + supplementary alignments share one DirectPhasing `ReadIndex`.
            let n_core = core_reads.len();
            let mut core_key_ids: Vec<usize> = Vec::with_capacity(n_core);
            let num_unique_reads = if has_names {
                let mut key_map: HashMap<(&[u8], u8), usize> = HashMap::with_capacity(n_core);
                let mut next_id = 0usize;
                for &ri in &core_reads {
                    let key = ReadNameTable::get_from(&buf.names.pool, buf.names.meta[ri]);
                    let id = *key_map.entry(key).or_insert_with(|| {
                        let cur = next_id;
                        next_id += 1;
                        cur
                    });
                    core_key_ids.push(id);
                }
                next_id
            } else {
                core_key_ids.extend(0..n_core);
                n_core
            };

            let mut dp_cands: Vec<PhasingCandidate> = Vec::with_capacity(total_cands);
            // Per-canonical-key observation scratch: `(gen, slot_0ref_1to4alt, is_hq)`.
            let mut key_obs: Vec<(u32, u8, bool)> = vec![(0u32, 0u8, false); num_unique_reads];
            let mut touched_keys: Vec<usize> = Vec::with_capacity(64);
            let mut cur_gen = 0u32;
            const BASE_STR: [&str; 4] = ["A", "C", "G", "T"];

            for ps in &window_cands {
                cur_gen = cur_gen.wrapping_add(1);
                if cur_gen == 0 {
                    for slot in &mut key_obs {
                        slot.0 = 0;
                    }
                    cur_gen = 1;
                }
                touched_keys.clear();

                let ref_base = refseq[ps.pos as usize];
                let ov_lo = core_max_end.partition_point(|&me| me <= ps.pos);
                let ov_hi =
                    ov_lo + core_reads[ov_lo..].partition_point(|&ri| buf.reads[ri].pos <= ps.pos);

                if !ps.is_pure_snp {
                    // Count canonical-key-deduplicated REF support from core reads only,
                    // resolving conflicting HQ non-ref vs LQ REF observations per canonical
                    // key (matching the SNP canonical-key HQ-over-LQ preference), and pass
                    // `ref_total` directly (zero dummy ReadSupport allocations).
                    for ci in ov_lo..ov_hi {
                        let ri = core_reads[ci];
                        let rd = &buf.reads[ri];
                        if rd.end_pos <= ps.pos {
                            continue;
                        }
                        let obs = classify_read_at_site(
                            rd,
                            buf.seq_slice(rd),
                            buf.qual_slice(rd),
                            buf.cig_slice(rd),
                            refseq,
                            ps.pos,
                        );
                        let (slot, is_hq) = match obs {
                            ReadSiteObs::None => continue,
                            ReadSiteObs::Base { base, bq } => {
                                (if base == ref_base { 0u8 } else { 1u8 }, bq >= min_bq)
                            }
                            ReadSiteObs::Ins { mean_bq, .. } => {
                                (1u8, mean_bq >= u32::from(min_bq))
                            }
                            ReadSiteObs::Del { .. } | ReadSiteObs::SoftClip => (1u8, true),
                        };
                        let key_id = core_key_ids[ci];
                        if key_obs[key_id].0 != cur_gen {
                            key_obs[key_id] = (cur_gen, slot, is_hq);
                            touched_keys.push(key_id);
                        } else if !key_obs[key_id].2 && is_hq {
                            key_obs[key_id] = (cur_gen, slot, true);
                        }
                    }
                    let canon_ref_total = touched_keys
                        .iter()
                        .filter(|&&key_id| key_obs[key_id].1 == 0)
                        .count();

                    let ref_span = ps.end_pos.saturating_sub(ps.pos) as usize;
                    let marker_pair: [&str; 2] = if ref_span == 1 {
                        ["AA", "AC"]
                    } else {
                        ["A", "C"]
                    };
                    let n_markers = usize::from(ps.num_called_alleles).min(2);
                    let alt_support = marker_pair[..n_markers]
                        .iter()
                        .map(|&s| (s.to_owned(), Vec::new()))
                        .collect();
                    dp_cands.push(PhasingCandidate {
                        start: ps.pos,
                        end: ps.end_pos,
                        ref_total: canon_ref_total,
                        ref_support: Vec::new(),
                        alt_support,
                    });
                    continue;
                }

                // Pure SNP candidate: deduplicate canonical keys while preferring HQ
                // (`bq >= min_bq`) over LQ if primary + supplementary overlap `ps.pos`.
                for ci in ov_lo..ov_hi {
                    let ri = core_reads[ci];
                    let rd = &buf.reads[ri];
                    if rd.end_pos <= ps.pos {
                        continue;
                    }
                    let obs = classify_read_at_site(
                        rd,
                        buf.seq_slice(rd),
                        buf.qual_slice(rd),
                        buf.cig_slice(rd),
                        refseq,
                        ps.pos,
                    );
                    if let ReadSiteObs::Base { base, bq } = obs {
                        let slot = if base == ref_base {
                            0u8
                        } else {
                            let b2 = base_to_2bit(base);
                            if b2 < 4 && (ps.snp_alt_mask & (1 << b2)) != 0 {
                                1 + b2
                            } else {
                                continue;
                            }
                        };
                        let is_hq = bq >= min_bq;
                        let key_id = core_key_ids[ci];
                        let entry = &mut key_obs[key_id];
                        if entry.0 != cur_gen {
                            *entry = (cur_gen, slot, is_hq);
                            touched_keys.push(key_id);
                        } else if !entry.2 && is_hq {
                            entry.1 = slot;
                            entry.2 = true;
                        }
                    }
                }

                let mut canon_ref_total = 0usize;
                let mut ref_support: Vec<ReadSupport> = Vec::with_capacity(touched_keys.len());
                let mut alt_buckets: [Vec<ReadSupport>; 4] =
                    [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
                for &key_id in &touched_keys {
                    let (_, slot, is_hq) = key_obs[key_id];
                    if slot == 0 {
                        canon_ref_total += 1;
                        if is_hq {
                            ref_support.push(ReadSupport {
                                read_index: key_id,
                                is_low_quality: false,
                            });
                        }
                    } else if is_hq {
                        alt_buckets[usize::from(slot - 1)].push(ReadSupport {
                            read_index: key_id,
                            is_low_quality: false,
                        });
                    }
                }

                let mut alt_support: Vec<(String, Vec<ReadSupport>)> = Vec::with_capacity(2);
                for (b2, bucket) in alt_buckets.into_iter().enumerate() {
                    if (ps.snp_alt_mask & (1 << b2)) != 0 {
                        alt_support.push((BASE_STR[b2].to_owned(), bucket));
                    }
                }
                dp_cands.push(PhasingCandidate {
                    start: ps.pos,
                    end: ps.end_pos,
                    ref_total: canon_ref_total,
                    ref_support,
                    alt_support,
                });
            }

            let mut dp = DirectPhasing::new(DirectPhasingOptions::default());
            let core_phases = dp.phase_reads(&dp_cands, num_unique_reads, &core_key_ids);
            let mut phases = vec![0u8; r_hi - r_lo];
            for (&ri, &hp) in core_reads.iter().zip(core_phases.iter()) {
                phases[ri - r_lo] = hp;
            }

            // Compute per-site `ALT_PS[1..]` allele phases for presets using
            // `CH_READ_SUPPORTS_VARIANT_FUZZY` (`make_examples_core.py:2640-2785`).
            let site_alt_ps: Vec<(usize, Vec<u8>)> = if compute_alt_ps {
                let phased_vars = dp.phased_variants();
                let mut out_ps = Vec::with_capacity(s_hi - s_lo);
                let mut seen_gen = vec![0u32; num_unique_reads];
                let mut sgen = 0u32;
                let mut alt_slices: Vec<&[u8]> = Vec::with_capacity(8);

                for (rel_s, st) in all_sites[s_lo..s_hi].iter().enumerate() {
                    let site_idx = s_lo + rel_s;
                    let k_alts = st.alts.len();
                    if let Ok(pv_i) = phased_vars.binary_search_by_key(&st.pos, |pv| pv.position) {
                        alt_slices.clear();
                        for al in &st.alts {
                            alt_slices.push(al.vcf_alt.as_slice());
                        }
                        let alt_phases = phased_genotype_from_phased_variant(
                            &phased_vars[pv_i],
                            &alt_slices,
                        )
                        .map_or_else(|| vec![0u8; k_alts], |gt| gt[1..].to_vec());
                        out_ps.push((site_idx, alt_phases));
                        continue;
                    }

                    // Candidate not directly phased -> `infer_allele_phase()` from supporting reads.
                    sgen = sgen.wrapping_add(1);
                    if sgen == 0 {
                        seen_gen.fill(0);
                        sgen = 1;
                    }
                    let mut p_counts = vec![[0usize; 2]; k_alts];
                    let ov_lo = core_max_end.partition_point(|&me| me <= st.pos);
                    let ov_hi = ov_lo
                        + core_reads[ov_lo..]
                            .partition_point(|&ri| buf.reads[ri].pos <= st.pos + 1);
                    for ci in ov_lo..ov_hi {
                        let hp = core_phases[ci];
                        if hp != 1 && hp != 2 {
                            continue;
                        }
                        let key_id = core_key_ids[ci];
                        if seen_gen[key_id] == sgen {
                            continue;
                        }
                        let ri = core_reads[ci];
                        let rd = &buf.reads[ri];
                        if rd.end_pos <= st.pos {
                            continue;
                        }
                        let seq_slice = buf.seq_slice(rd);
                        let obs = classify_read_at_site(
                            rd,
                            seq_slice,
                            buf.qual_slice(rd),
                            buf.cig_slice(rd),
                            refseq,
                            st.pos,
                        );
                        if let Some(ai) = find_matching_alt_idx(obs, seq_slice, &st.alts) {
                            seen_gen[key_id] = sgen;
                            p_counts[ai][usize::from(hp - 1)] += 1;
                        }
                    }
                    let alt_phases: Vec<u8> = p_counts
                        .iter()
                        .map(|&[p1, p2]| phased_genotype_from_counts(p1, p2))
                        .collect();
                    out_ps.push((site_idx, alt_phases));
                }
                out_ps
            } else {
                Vec::new()
            };

            (r_lo, r_hi, phases, site_alt_ps)
        })
        .collect();

    let total_entries: usize = part_results.iter().map(|p| p.2.len()).sum();
    let total_alt_ps_entries: usize = part_results
        .iter()
        .map(|p| p.3.iter().map(|(_, v)| v.len()).sum::<usize>())
        .sum();
    let mut parts: Vec<(usize, usize, usize)> = Vec::with_capacity(n_parts);
    let mut phases: Vec<u8> = Vec::with_capacity(total_entries);
    let mut site_alt_phase_ranges: Vec<(usize, usize)> = if compute_alt_ps {
        vec![(0, 0); all_sites.len()]
    } else {
        Vec::new()
    };
    let mut site_alt_phases: Vec<u8> = Vec::with_capacity(total_alt_ps_entries);
    let mut aln_phased = vec![false; total_reads];

    for (r_lo, r_hi, p_phases, p_site_ps) in part_results {
        let off = phases.len();
        if p_phases.is_empty() {
            parts.push((0, 0, off));
        } else {
            for (rel, &hp) in p_phases.iter().enumerate() {
                if hp == 1 || hp == 2 {
                    aln_phased[r_lo + rel] = true;
                }
            }
            phases.extend_from_slice(&p_phases);
            parts.push((r_lo, r_hi, off));
        }
        for (site_idx, alt_ps) in p_site_ps {
            let ps_off = site_alt_phases.len();
            let ps_len = alt_ps.len();
            site_alt_phases.extend_from_slice(&alt_ps);
            site_alt_phase_ranges[site_idx] = (ps_off, ps_len);
        }
    }

    let phased_alignments = aln_phased.iter().filter(|&&b| b).count();
    PartitionHpTable {
        parts,
        phases,
        site_alt_phase_ranges,
        site_alt_phases,
        phased_alignments,
        total_reads,
        phasing_s: t_phase.elapsed().as_secs_f64(),
    }
}

/// Populate the 36 haplotype Small Model features (`70..106`: `HP_0`, `HP_1`, `HP_2`)
/// across all sites using DirectPhasing `hp_table` in parallel.
fn fill_sm_hp_features(
    sites: &[Site],
    examples: &[Example],
    feats: &mut [f32],
    buf: &LongReadBuf,
    refseq: &[u8],
    hp_table: &PartitionHpTable,
) {
    let site_hp_stats: Vec<([BaseStat; 3], Vec<[BaseStat; 3]>)> = sites
        .par_iter()
        .map(|st| {
            compute_site_hp_stats(
                st.pos,
                refseq[st.pos as usize],
                &st.alts,
                buf,
                refseq,
                Some(hp_table),
            )
        })
        .collect();

    for (st, (ref_hp, alt_hp)) in sites.iter().zip(site_hp_stats.iter()) {
        for (rel, ex) in examples[st.ex_start..st.ex_start + st.ex_count]
            .iter()
            .enumerate()
        {
            let ex_i = st.ex_start + rel;
            let base_off = ex_i * LR_SM_FEATS;
            let unfiltered_total_depth = feats[base_off + 3] as u32;
            let cur_alt_hp: [BaseStat; 3] = if ex.a2 < 0 {
                alt_hp[ex.a1]
            } else {
                let j = ex.a2 as usize;
                [
                    alt_hp[ex.a1][0].merged(&alt_hp[j][0]),
                    alt_hp[ex.a1][1].merged(&alt_hp[j][1]),
                    alt_hp[ex.a1][2].merged(&alt_hp[j][2]),
                ]
            };
            for h in 0..3 {
                let f12 = encode_base_features_12(&ref_hp[h], &cur_alt_hp[h], unfiltered_total_depth);
                let dst = base_off + 70 + h * 12;
                feats[dst..dst + 12].copy_from_slice(&f12);
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn push_sm_106_features(
    feats: &mut Vec<f32>,
    pos: u32,
    h_lo: u32,
    h_hi: u32,
    pile: &[LrPosPileup],
    ref2: &[u8],
    is_cand_pos: &[bool],
    ref_all: &BaseStat,
    alt_all: &BaseStat,
    ref_hp: &[BaseStat; 3],
    alt_hp: &[BaseStat; 3],
    total_nonref: u32,
    is_snp: bool,
    is_ins: bool,
    is_del: bool,
    ins_len: i32,
    del_len: i32,
    is_multi: bool,
    is_multi_alts: bool,
) {
    let unfiltered_total_depth = u32::from(ref_all.cnt) + total_nonref;
    // 0..12: All reads 12 BaseFeatures
    feats.extend_from_slice(&encode_base_features_12(
        ref_all,
        alt_all,
        unfiltered_total_depth,
    ));
    // 12..19: 7 VariantFeatures
    feats.push(if is_snp { 1.0 } else { 0.0 });
    feats.push(if is_ins { 1.0 } else { 0.0 });
    feats.push(if is_del { 1.0 } else { 0.0 });
    feats.push(ins_len as f32);
    feats.push(del_len as f32);
    feats.push(if is_multi { 1.0 } else { 0.0 });
    feats.push(if is_multi_alts { 1.0 } else { 0.0 });
    // 19..70: 51 VAF-context features (-25..=+25), masked to `LR_PARTITION_BP` tile
    let tile = pos / LR_PARTITION_BP;
    for delta in -25i64..=25i64 {
        let p2 = i64::from(pos) + delta;
        let mut cv = 0u32;
        if p2 >= i64::from(h_lo)
            && p2 < i64::from(h_hi)
            && (p2 as u32) / LR_PARTITION_BP == tile
        {
            let idx2 = (p2 - i64::from(h_lo)) as usize;
            let pp2 = &pile[idx2];
            let rbi2 = ref2[idx2];
            let (hq_ref, all_ref) = if rbi2 < 4 {
                let r = usize::from(rbi2);
                (
                    u32::from(pp2.b[r].cnt),
                    u32::from(pp2.b[r].cnt) + u32::from(pp2.lo[r].cnt),
                )
            } else {
                (0, 0)
            };
            cv = context_vaf(
                is_cand_pos[idx2],
                hq_ref,
                all_ref,
                u32::from(pp2.nonref_all),
            );
        }
        feats.push(cv as f32);
    }
    // 70..82: HP_0, 82..94: HP_1, 94..106: HP_2 (each uses unfiltered `total_depth`)
    for h in 0..3 {
        feats.extend_from_slice(&encode_base_features_12(
            &ref_hp[h],
            &alt_hp[h],
            unfiltered_total_depth,
        ));
    }
}

type LrStripeOut = (
    Vec<Site>,
    Vec<Example>,
    Vec<f32>,
    Vec<GvcfSpanCounts>,
    Vec<PhasingSite>,
);

/// Intersect `[s_lo, s_hi)` with optional merged target intervals, clipped to `clen`.
fn clipped_stripe_gvcf_ranges(
    s_lo: u32,
    s_hi: u32,
    clen: u32,
    targets: Option<&[(u32, u32)]>,
) -> Vec<(u32, u32)> {
    let hi = s_hi.min(clen);
    if s_lo >= hi {
        return Vec::new();
    }
    match targets {
        None => vec![(s_lo, hi)],
        Some(ivs) => {
            let mut out = Vec::new();
            let mut idx = ivs.partition_point(|&(_, e)| e <= s_lo);
            while idx < ivs.len() {
                let (ts, te) = ivs[idx];
                if ts >= hi {
                    break;
                }
                let lo = ts.max(s_lo);
                let end = te.min(hi);
                if lo < end {
                    out.push((lo, end));
                }
                idx += 1;
            }
            out
        }
    }
}

#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
fn discover_longread_stripe(
    buf: &LongReadBuf,
    refseq: &[u8],
    targets: Option<&[(u32, u32)]>,
    preset: LongReadPreset,
    extract_sm_feats: bool,
    emit_gvcf: bool,
    phase_reads: bool,
    s_lo: u32,
    s_hi: u32,
) -> LrStripeOut {
    let clen = refseq.len() as u32;
    let s_hi = s_hi.min(clen);
    if s_lo >= s_hi {
        return (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    }
    let min_bq = preset.min_bq();
    let min_frac_snps = preset.min_fraction_snps();
    // A deletion of up to `LR_MAX_INDEL_LEN` bp anchored near the end of this
    // stripe (`pos < s_hi`) has `site_end <= pos + 1 + LR_MAX_INDEL_LEN`, so
    // it can overlap a target starting in the next stripe (`< s_hi + LR_MAX_INDEL_LEN`).
    // When internal DirectPhasing is active with `--targets`, retain stripes within
    // `[-LR_PARTITION_BP, +LR_PARTITION_BP + LR_MAX_INDEL_LEN]` so any partition that
    // contains a target-overlapping site (including left-anchored deletions) is kept;
    // phasing candidates inside each partition are recomputed directly from `core_reads`.
    let cand_lo = if phase_reads {
        s_lo.saturating_sub(LR_PARTITION_BP)
    } else {
        s_lo
    };
    let cand_hi = if phase_reads {
        s_hi.saturating_add(LR_PARTITION_BP + LR_MAX_INDEL_LEN as u32)
    } else {
        s_hi.saturating_add(LR_MAX_INDEL_LEN as u32)
    };
    if let Some(ivs) = targets
        && !intervals_overlap_range(ivs, cand_lo, cand_hi)
    {
        return (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    }

    let gvcf_ranges = if emit_gvcf {
        clipped_stripe_gvcf_ranges(s_lo, s_hi, clen, targets)
    } else {
        Vec::new()
    };

    let h_lo = s_lo.saturating_sub(LR_PILE_HALO);
    let h_hi = (s_hi + LR_PILE_HALO).min(clen);
    let h_len = (h_hi - h_lo) as usize;

    let (r_lo, r_hi) = buf.overlap_range(h_lo, h_hi.saturating_add(1));
    if r_lo >= r_hi {
        let gvcf_spans = gvcf_ranges
            .into_iter()
            .map(|(lo, hi)| GvcfSpanCounts {
                start: lo,
                end: hi,
                counts: vec![(0, 0); (hi - lo) as usize],
            })
            .collect();
        return (Vec::new(), Vec::new(), Vec::new(), gvcf_spans, Vec::new());
    }

    let mut pile = vec![LrPosPileup::default(); h_len];
    let ref2: Vec<u8> = refseq[h_lo as usize..h_hi as usize]
        .iter()
        .map(|&b| base_to_2bit(b))
        .collect();
    let mut ind_map: HashMap<LrIndelKey, [BaseStat; 2]> = HashMap::with_capacity(4096);

    for rd in &buf.reads[r_lo..r_hi] {
        if rd.end_pos <= h_lo {
            continue;
        }
        let slen = rd.seq_len as usize;
        let seq_slice = buf.seq_slice(rd);
        let qual_slice = buf.qual_slice(rd);
        let cig = buf.cig_slice(rd);
        let mut rpos = rd.pos;
        let mut qpos = 0usize;

        for (ci, &cw) in cig.iter().enumerate() {
            let len = (cw >> 4) as usize;
            let op = cw & 0xF;
            match op {
                0 => {
                    let rpos_end = rpos + len as u32;
                    if rpos_end > h_lo && rpos < h_hi {
                        let superseded = len > 0
                            && lr_match_end_superseded(
                                seq_slice,
                                slen,
                                cig,
                                ci + 1,
                                qpos + len,
                                rpos_end,
                                refseq,
                            );
                        let m_end = if superseded { len - 1 } else { len };
                        let i0 = h_lo.saturating_sub(rpos) as usize;
                        let i1 = (h_hi.saturating_sub(rpos) as usize).min(m_end);
                        if i0 < i1 {
                            let p0 = (rpos as usize + i0) - h_lo as usize;
                            let (mq, rev) = (rd.mq, rd.is_rev);
                            for off in 0..(i1 - i0) {
                                let qi = qpos + i0 + off;
                                let bi = lr_base_2bit(seq_slice, qi);
                                if bi >= 4 {
                                    continue;
                                }
                                let bq = qual_slice[qi];
                                let pi = p0 + off;
                                let pp = &mut pile[pi];
                                if bi != ref2[pi] {
                                    pp.nonref_all = pp.nonref_all.saturating_add(1);
                                }
                                if bq >= min_bq {
                                    pp.dp_hq = pp.dp_hq.saturating_add(1);
                                    pp.b[usize::from(bi)].add(mq, u32::from(bq), rev);
                                } else {
                                    pp.lo[usize::from(bi)].add(mq, bq, rev);
                                }
                            }
                        }
                    }
                    rpos = rpos_end;
                    qpos += len;
                    if rpos > h_hi {
                        break;
                    }
                }
                1 => {
                    if rpos > h_lo
                        && rpos <= h_hi
                        && !lr_match_end_superseded(
                            seq_slice,
                            slen,
                            cig,
                            ci + 1,
                            qpos + len,
                            rpos,
                            refseq,
                        )
                        && let Some(anchor_b) =
                            lr_indel_allele_anchor(seq_slice, slen, qpos, rpos, cw, refseq)
                    {
                        let anchor = rpos - 1;
                        let bsum: u32 = qual_slice[qpos..qpos + len]
                            .iter()
                            .map(|&q| u32::from(q))
                            .sum();
                        let mean_bq = bsum / len as u32;
                        let hq = mean_bq >= u32::from(min_bq);
                        let pp = &mut pile[(anchor - h_lo) as usize];
                        pp.nonref_all = pp.nonref_all.saturating_add(1);
                        if hq {
                            pp.dp_hq = pp.dp_hq.saturating_add(1);
                        }
                        let mut seq_vec = Vec::with_capacity(len);
                        for i in 0..len {
                            seq_vec.push(lr_base_ascii(seq_slice, qpos + i));
                        }
                        let ik = LrIndelKey {
                            pos: anchor,
                            len: len as i16,
                            anchor: anchor_b,
                            seq: seq_vec,
                        };
                        let e = ind_map.entry(ik).or_default();
                        if hq {
                            e[0].add(rd.mq, mean_bq, rd.is_rev);
                        }
                        e[1].add(rd.mq, mean_bq, rd.is_rev);
                    }
                    qpos += len;
                }
                2 => {
                    if rpos > h_lo && rpos <= h_hi
                        && let Some(anchor_b) =
                            lr_indel_allele_anchor(seq_slice, slen, qpos, rpos, cw, refseq)
                    {
                        let anchor = rpos - 1;
                        let bq_l = u32::from(qual_slice[qpos.saturating_sub(1)]);
                        let pp = &mut pile[(anchor - h_lo) as usize];
                        pp.nonref_all = pp.nonref_all.saturating_add(1);
                        pp.dp_hq = pp.dp_hq.saturating_add(1);
                        let ik = LrIndelKey {
                            pos: anchor,
                            len: -(len as i16),
                            anchor: anchor_b,
                            seq: Vec::new(),
                        };
                        let e = ind_map.entry(ik).or_default();
                        e[0].add(rd.mq, bq_l, rd.is_rev);
                        e[1].add(rd.mq, bq_l, rd.is_rev);
                    }
                    rpos += len as u32;
                    if rpos > h_hi {
                        break;
                    }
                }
                3 => {
                    if rpos > h_lo
                        && rpos <= h_hi
                        && !lr_match_end_superseded(
                            seq_slice,
                            slen,
                            cig,
                            ci + 1,
                            qpos + len,
                            rpos,
                            refseq,
                        )
                        && lr_indel_allele_anchor(seq_slice, slen, qpos, rpos, cw, refseq).is_some()
                    {
                        let anchor = rpos - 1;
                        let bsum: u32 = qual_slice[qpos..qpos + len]
                            .iter()
                            .map(|&q| u32::from(q))
                            .sum();
                        let pp = &mut pile[(anchor - h_lo) as usize];
                        pp.nonref_all = pp.nonref_all.saturating_add(1);
                        if bsum / len as u32 >= u32::from(min_bq) {
                            pp.dp_hq = pp.dp_hq.saturating_add(1);
                        }
                    }
                    qpos += len;
                }
                4 => {
                    rpos += len as u32;
                    if rpos > h_hi {
                        break;
                    }
                }
                _ => {}
            }
        }
    }

    // Collect gVCF per-base (ref_n, total_n) counts strictly within target-clipped
    // sub-ranges of `[s_lo, s_hi)` so targeted gVCF emits zero off-target blocks.
    let gvcf_spans: Vec<GvcfSpanCounts> = gvcf_ranges
        .into_iter()
        .map(|(lo, hi)| {
            let mut counts = Vec::with_capacity((hi - lo) as usize);
            for pos in lo..hi {
                let idx = (pos - h_lo) as usize;
                let pp = &pile[idx];
                let rbi = ref2[idx];
                let ref_n = if rbi < 4 {
                    pp.b[usize::from(rbi)].cnt
                } else {
                    0
                };
                counts.push((ref_n, pp.dp_hq));
            }
            GvcfSpanCounts {
                start: lo,
                end: hi,
                counts,
            }
        })
        .collect();

    // Filter indels by preset allele fraction thresholds (PacBio small/large split; ONT uniform 0.10).
    let mut indels_at: HashMap<u32, Vec<(LrIndelKey, [BaseStat; 2])>> = HashMap::new();
    let mut has_ind = vec![false; h_len];
    for (k, v) in ind_map {
        let idx = (k.pos - h_lo) as usize;
        let dp = pile[idx].dp_hq;
        if v[0].cnt >= LR_MIN_COUNT_INDELS && dp > 0 {
            let vaf = f64::from(v[0].cnt) / f64::from(dp);
            let min_frac = preset.indel_min_fraction(usize::from(k.len.unsigned_abs()));
            if vaf >= min_frac {
                has_ind[idx] = true;
                indels_at.entry(k.pos).or_default().push((k, v));
            }
        }
    }

    // Mark candidate positions across the full halo for Small Model `context_vaf`.
    let snp_alt_ok = |pp: &LrPosPileup, b: u8| {
        pp.b[usize::from(b)].cnt >= LR_MIN_COUNT_SNPS
            && pp.dp_hq > 0
            && (f64::from(pp.b[usize::from(b)].cnt) / f64::from(pp.dp_hq)) >= min_frac_snps
    };
    let mut is_cand_pos = vec![false; h_len];
    for (idx, pp) in pile.iter().enumerate() {
        if pp.dp_hq < LR_MIN_COUNT_SNPS.min(LR_MIN_COUNT_INDELS) {
            continue;
        }
        let rbi = ref2[idx];
        if rbi >= 4 {
            continue;
        }
        if has_ind[idx] || (0..4u8).any(|b| b != rbi && snp_alt_ok(pp, b)) {
            is_cand_pos[idx] = true;
        }
    }

    let mut sites: Vec<Site> = Vec::new();
    let mut examples: Vec<Example> = Vec::new();
    let mut feats: Vec<f32> = Vec::new();
    let mut phasing_sites: Vec<PhasingSite> = Vec::new();

    for pos in s_lo..s_hi {
        let idx = (pos - h_lo) as usize;
        let pp = &pile[idx];
        if pp.dp_hq < LR_MIN_COUNT_SNPS.min(LR_MIN_COUNT_INDELS) {
            continue;
        }
        let rbi = ref2[idx];
        if rbi >= 4 {
            continue;
        }
        if !has_ind[idx] && !(0..4u8).any(|b| b != rbi && snp_alt_ok(pp, b)) {
            continue;
        }
        let mut alts: Vec<AltAllele> = Vec::new();
        for b in 0..4u8 {
            if b != rbi && snp_alt_ok(pp, b) {
                let hq = pp.b[usize::from(b)];
                alts.push(AltAllele {
                    kind: 0,
                    snp_base: bit2_to_ascii(b),
                    indel_len: 0,
                    anchor: 0,
                    ins_seq: Vec::new(),
                    vcf_alt: Vec::new(),
                    stat: hq,
                    stat_all: pp.lo[usize::from(b)].plus_hq(&hq),
                });
            }
        }
        if let Some(ivec) = indels_at.get(&pos).filter(|_| has_ind[idx]) {
            for (ik, st) in ivec {
                let (kind, ins_seq) = if ik.len > 0 {
                    (1u8, ik.seq.clone())
                } else {
                    (2u8, Vec::new())
                };
                alts.push(AltAllele {
                    kind,
                    snp_base: 0,
                    indel_len: ik.len,
                    anchor: ik.anchor,
                    ins_seq,
                    vcf_alt: Vec::new(),
                    stat: st[0],
                    stat_all: st[1],
                });
            }
        }
        if alts.is_empty() {
            continue;
        }

        // Keep top 8 alts by support count if >8, then sort lexicographically by
        // canonical VCF allele string (matching upstream `variant_calling_multisample.cc`).
        if alts.len() > 8 {
            alts.sort_unstable_by(|a, b| {
                b.stat
                    .cnt
                    .cmp(&a.stat.cnt)
                    .then_with(|| a.kind.cmp(&b.kind))
                    .then_with(|| a.snp_base.cmp(&b.snp_base))
                    .then_with(|| a.indel_len.cmp(&b.indel_len))
                    .then_with(|| a.anchor.cmp(&b.anchor))
                    .then_with(|| a.ins_seq.cmp(&b.ins_seq))
            });
            alts.truncate(8);
        }

        let max_del = alts
            .iter()
            .filter(|a| a.kind == 2)
            .map(|a| (-a.indel_len) as usize)
            .max()
            .unwrap_or(0);
        if (pos as usize) + 1 + max_del > clen as usize {
            continue;
        }
        let site_end = pos + 1 + max_del as u32;
        let ref_s = pp.b[usize::from(rbi)];
        let ref_all = pp.lo[usize::from(rbi)].plus_hq(&ref_s);
        if phase_reads {
            let is_pure_snp = max_del == 0 && alts.iter().all(|a| a.kind == 0);
            let mut snp_alt_mask = 0u8;
            if is_pure_snp {
                for a in &alts {
                    let b2 = base_to_2bit(a.snp_base);
                    if b2 < 4 {
                        snp_alt_mask |= 1 << b2;
                    }
                }
            }
            phasing_sites.push(PhasingSite {
                pos,
                end_pos: site_end,
                num_called_alleles: alts.len() as u8,
                is_pure_snp,
                snp_alt_mask,
            });
        }
        if let Some(t_ivs) = targets
            && !intervals_overlap_range(t_ivs, pos, site_end)
        {
            continue;
        }
        let site_ref = refseq[pos as usize..pos as usize + 1 + max_del].to_vec();
        let suffix = &site_ref[1..];
        for al in &mut alts {
            let mut v = Vec::with_capacity(1 + al.ins_seq.len() + suffix.len());
            match al.kind {
                0 => {
                    v.push(al.snp_base);
                    v.extend_from_slice(suffix);
                }
                1 => {
                    v.push(al.anchor);
                    v.extend_from_slice(&al.ins_seq);
                    v.extend_from_slice(suffix);
                }
                _ => {
                    v.push(al.anchor);
                    v.extend_from_slice(&site_ref[1 + (-al.indel_len) as usize..]);
                }
            }
            al.vcf_alt = v;
        }
        alts.sort_unstable_by(|a, b| {
            a.vcf_alt
                .cmp(&b.vcf_alt)
                .then_with(|| a.kind.cmp(&b.kind))
                .then_with(|| a.indel_len.cmp(&b.indel_len))
        });

        let total_nonref = u32::from(pp.nonref_all);
        let (ref_hp, alt_hp) = if extract_sm_feats && !phase_reads {
            compute_site_hp_stats(pos, refseq[pos as usize], &alts, buf, refseq, None)
        } else if extract_sm_feats {
            // Haplotype features `70..106` are populated after per-partition
            // DirectPhasing via `fill_sm_hp_features`.
            ([BaseStat::default(); 3], vec![[BaseStat::default(); 3]; alts.len()])
        } else {
            ([BaseStat::default(); 3], Vec::new())
        };

        let sidx = sites.len();
        let ex_start = examples.len();
        let k_alts = alts.len();
        let is_multi = k_alts > 1;
        // Upstream `variant_utils.py` / `make_small_model_examples.py` predicates
        // evaluated on the canonical VCF `site_ref` and included `vcf_alt` strings.
        let canonical_preds = |included: &[&[u8]]| -> (bool, bool, bool, i32, i32) {
            let rlen = site_ref.len();
            let is_snp = rlen == 1 && included.iter().all(|a| a.len() == 1);
            let is_ins = included.iter().all(|a| a.len() > rlen);
            let is_del = included.iter().all(|a| a.len() < rlen);
            let ins_l = included
                .iter()
                .map(|a| (a.len() as i32 - rlen as i32).max(0))
                .max()
                .unwrap_or(0);
            let del_l = included
                .iter()
                .map(|a| (rlen as i32 - a.len() as i32).max(0))
                .max()
                .unwrap_or(0);
            (is_snp, is_ins, is_del, ins_l, del_l)
        };

        for (i, al) in alts.iter().enumerate() {
            examples.push(Example {
                site_idx: sidx,
                a1: i,
                a2: -1,
                is_snp_only: al.kind == 0,
                p: [0.0; 3],
                resolved_sm: false,
            });
            if extract_sm_feats {
                let (is_snp, is_ins, is_del, ins_l, del_l) =
                    canonical_preds(&[al.vcf_alt.as_slice()]);
                push_sm_106_features(
                    &mut feats,
                    pos,
                    h_lo,
                    h_hi,
                    &pile,
                    &ref2,
                    &is_cand_pos,
                    &ref_all,
                    &al.stat_all,
                    &ref_hp,
                    &alt_hp[i],
                    total_nonref,
                    is_snp,
                    is_ins,
                    is_del,
                    ins_l,
                    del_l,
                    is_multi,
                    false,
                );
            }
        }
        for i in 0..k_alts {
            for j in i + 1..k_alts {
                let (a1, a2) = (&alts[i], &alts[j]);
                examples.push(Example {
                    site_idx: sidx,
                    a1: i,
                    a2: j as i32,
                    is_snp_only: a1.kind == 0 && a2.kind == 0,
                    p: [0.0; 3],
                    resolved_sm: false,
                });
                if extract_sm_feats {
                    let merged_hp = [
                        alt_hp[i][0].merged(&alt_hp[j][0]),
                        alt_hp[i][1].merged(&alt_hp[j][1]),
                        alt_hp[i][2].merged(&alt_hp[j][2]),
                    ];
                    let (is_snp, is_ins, is_del, ins_l, del_l) =
                        canonical_preds(&[a1.vcf_alt.as_slice(), a2.vcf_alt.as_slice()]);
                    push_sm_106_features(
                        &mut feats,
                        pos,
                        h_lo,
                        h_hi,
                        &pile,
                        &ref2,
                        &is_cand_pos,
                        &ref_all,
                        &a1.stat_all.merged(&a2.stat_all),
                        &ref_hp,
                        &merged_hp,
                        total_nonref,
                        is_snp,
                        is_ins,
                        is_del,
                        ins_l,
                        del_l,
                        true,
                        true,
                    );
                }
            }
        }
        let ex_count = examples.len() - ex_start;
        sites.push(Site {
            pos,
            end_pos: site_end,
            ref_seq: site_ref,
            dp: pp.dp_hq,
            ref_cnt: ref_s.cnt,
            alts,
            ex_start,
            ex_count,
        });
    }

    (sites, examples, feats, gvcf_spans, phasing_sites)
}

pub fn discover_longread_candidates(
    buf: &LongReadBuf,
    refseq: &[u8],
    targets: Option<&[(u32, u32)]>,
    extract_sm_feats: bool,
    emit_gvcf: bool,
) -> (Vec<Site>, Vec<Example>, Vec<f32>, GvcfCounts) {
    let (sites, examples, feats, gvcf, _) = discover_longread_candidates_with_phasing(
        buf,
        refseq,
        targets,
        extract_sm_feats,
        emit_gvcf,
        false,
    );
    (sites, examples, feats, gvcf)
}

pub fn discover_longread_candidates_with_phasing(
    buf: &LongReadBuf,
    refseq: &[u8],
    targets: Option<&[(u32, u32)]>,
    extract_sm_feats: bool,
    emit_gvcf: bool,
    phase_reads: bool,
) -> (Vec<Site>, Vec<Example>, Vec<f32>, GvcfCounts, Option<PartitionHpTable>) {
    discover_longread_candidates_for_preset(
        buf,
        refseq,
        targets,
        LongReadPreset::Pacbio,
        extract_sm_feats,
        emit_gvcf,
        phase_reads,
    )
}

pub fn discover_longread_candidates_for_preset(
    buf: &LongReadBuf,
    refseq: &[u8],
    targets: Option<&[(u32, u32)]>,
    preset: LongReadPreset,
    extract_sm_feats: bool,
    emit_gvcf: bool,
    phase_reads: bool,
) -> (Vec<Site>, Vec<Example>, Vec<f32>, GvcfCounts, Option<PartitionHpTable>) {
    let clen = refseq.len() as u32;
    if clen == 0 {
        return (
            Vec::new(),
            Vec::new(),
            Vec::new(),
            GvcfCounts::None,
            phase_reads.then(PartitionHpTable::default),
        );
    }
    if buf.reads.is_empty() {
        let gvcf = if emit_gvcf {
            let zero_spans = clipped_stripe_gvcf_ranges(0, clen, clen, targets);
            if zero_spans.is_empty() {
                GvcfCounts::None
            } else {
                GvcfCounts::ZeroSpans(zero_spans)
            }
        } else {
            GvcfCounts::None
        };
        return (
            Vec::new(),
            Vec::new(),
            Vec::new(),
            gvcf,
            phase_reads.then(PartitionHpTable::default),
        );
    }
    let stripes: Vec<LrStripeOut> = map_stripes(clen, LR_STRIPE_BP, |s_lo, s_hi| {
        discover_longread_stripe(
            buf,
            refseq,
            targets,
            preset,
            extract_sm_feats,
            emit_gvcf,
            phase_reads,
            s_lo,
            s_hi,
        )
    });

    let total_sites: usize = stripes.iter().map(|s| s.0.len()).sum();
    let total_ex: usize = stripes.iter().map(|s| s.1.len()).sum();
    let total_feats: usize = stripes.iter().map(|s| s.2.len()).sum();
    let total_phasing: usize = stripes.iter().map(|s| s.4.len()).sum();
    let mut all_sites = Vec::with_capacity(total_sites);
    let mut all_examples = Vec::with_capacity(total_ex);
    let mut all_feats = Vec::with_capacity(total_feats);
    let mut gvcf_spans: Vec<GvcfSpanCounts> = Vec::new();
    let mut all_phasing_sites: Vec<PhasingSite> = Vec::with_capacity(total_phasing);
    for (sites, examples, feats, gspans, psites) in stripes {
        let s_off = all_sites.len();
        let e_off = all_examples.len();
        for mut st in sites {
            st.ex_start += e_off;
            all_sites.push(st);
        }
        for mut ex in examples {
            ex.site_idx += s_off;
            all_examples.push(ex);
        }
        all_feats.extend_from_slice(&feats);
        gvcf_spans.extend(gspans);
        all_phasing_sites.extend(psites);
    }
    let gvcf_counts = if emit_gvcf && !gvcf_spans.is_empty() {
        GvcfCounts::Spans(gvcf_spans)
    } else {
        GvcfCounts::None
    };

    let hp_table = if phase_reads {
        let table = phase_contig_partitions(buf, refseq, &all_sites, &all_phasing_sites, preset);
        if extract_sm_feats && !all_sites.is_empty() {
            fill_sm_hp_features(&all_sites, &all_examples, &mut all_feats, buf, refseq, &table);
        }
        Some(table)
    } else {
        None
    };

    (all_sites, all_examples, all_feats, gvcf_counts, hp_table)
}

// ---------------- Read trimming & alt-haplotype alignment ----------------

/// Trimmed slice of a long read covering `[align_start, align_end)` around a
/// candidate site (exact port of `alt_aligned_pileup_lib.cc::TrimRead`).
#[derive(Debug, Clone)]
struct TrimmedRead {
    read_idx: usize,
    orig_pos: u32,
    trim_pos: u32,
    hp: u8,
    mq: u8,
    is_rev: u8,
    is_supp: u8,
    supports_alt: bool,
    fuzzy_px: u8,
    seq: Vec<u8>,
    qual: Vec<u8>,
    cigar: Vec<u32>,
}

/// Trim `rd` to reference interval `[reg_start, reg_end)` (`alt_aligned_pileup_lib.cc::TrimCigar`).
/// Returns `None` if trimmed ref span `< LR_MIN_TRIM_OVERLAP` or trimmed seq is empty.
#[allow(clippy::too_many_arguments)]
fn trim_read_to_region(
    read_idx: usize,
    rd: &LongRead,
    hp: u8,
    seq_slice: &[u8],
    qual_slice: &[u8],
    cig: &[u32],
    reg_start: u32,
    reg_end: u32,
    supports_alt: bool,
    fuzzy_px: u8,
) -> Option<TrimmedRead> {
    if reg_end <= reg_start || rd.end_pos <= reg_start || rd.pos >= reg_end {
        return None;
    }
    let trim_left = reg_start.saturating_sub(rd.pos);
    let effective_start = reg_start.max(rd.pos);
    let ref_length = reg_end.saturating_sub(effective_start);
    if ref_length == 0 {
        return None;
    }

    let mut trim_remaining = trim_left;
    let mut ref_to_cover = ref_length;
    let mut read_start = 0usize;
    let mut new_read_len = 0usize;
    let mut ref_covered = 0u32;
    let mut new_cigar: Vec<u32> = Vec::with_capacity(16);

    for &cw in cig {
        let mut op_len = cw >> 4;
        let op = cw & 0xF;
        let advances_ref = matches!(op, 0 | 2 | 4);
        let advances_read = matches!(op, 0 | 1 | 3);
        let mut ref_step = if advances_ref { op_len } else { 0 };

        if trim_remaining > 0 {
            if ref_step <= trim_remaining {
                trim_remaining -= ref_step;
                if advances_read {
                    read_start += op_len as usize;
                }
                continue;
            } else {
                ref_step -= trim_remaining;
                if advances_read {
                    read_start += trim_remaining as usize;
                }
                op_len = ref_step;
                trim_remaining = 0;
            }
        }

        if trim_remaining == 0 {
            if ref_step <= ref_to_cover {
                new_cigar.push((op_len << 4) | op);
                ref_to_cover -= ref_step;
                ref_covered += ref_step;
                if advances_read {
                    new_read_len += op_len as usize;
                }
            } else {
                let take = ref_to_cover;
                if take > 0 {
                    new_cigar.push((take << 4) | op);
                    ref_covered += take;
                    if advances_read {
                        new_read_len += take as usize;
                    }
                }
                break;
            }
        }
    }

    if ref_covered < LR_MIN_TRIM_OVERLAP
        || new_read_len == 0
        || read_start + new_read_len > rd.seq_len as usize
    {
        return None;
    }
    let mut seq = Vec::with_capacity(new_read_len);
    for i in 0..new_read_len {
        seq.push(lr_base_ascii(seq_slice, read_start + i));
    }
    let qual = qual_slice[read_start..read_start + new_read_len].to_vec();

    Some(TrimmedRead {
        read_idx,
        orig_pos: rd.pos,
        trim_pos: effective_start,
        hp,
        mq: rd.mq,
        is_rev: rd.is_rev,
        is_supp: rd.is_supp,
        supports_alt,
        fuzzy_px,
        seq,
        qual,
        cigar: new_cigar,
    })
}

/// Thread-local scratch buffers for full-row semi-global affine-gap Gotoh DP
/// aligning trimmed reads (~150 bp) to candidate alt haplotypes (~150–250 bp).
#[derive(Default)]
struct AltAlignScratch {
    m_prev: Vec<i32>,
    m_curr: Vec<i32>,
    e_prev: Vec<i32>,
    e_curr: Vec<i32>,
    f_prev: Vec<i32>,
    f_curr: Vec<i32>,
    tb: Vec<u8>,
}

thread_local! {
    static ALT_ALIGN_SCRATCH: RefCell<AltAlignScratch> = RefCell::new(AltAlignScratch::default());
}

/// Left-align indels in a compact CIGAR (`op: 0=M, 1=I, 2=D, 3=S`) against `hap`.
fn left_align_cigar(start: usize, seq: &[u8], hap: &[u8], cig: &mut Vec<u32>) {
    if cig.len() <= 1 {
        return;
    }
    for _ in 0..2 {
        let mut hp = start;
        let mut qp = 0usize;
        let mut k = 0usize;
        let mut shifted_any = false;
        while k < cig.len() {
            let op = cig[k] & 0xF;
            let len = (cig[k] >> 4) as usize;
            match op {
                0 => {
                    hp += len;
                    qp += len;
                }
                1 => {
                    if k > 0 && (cig[k - 1] & 0xF) == 0 {
                        let mut prev_len = cig[k - 1] >> 4;
                        let mut shifted = 0u32;
                        while prev_len > 1
                            && hp > 0
                            && qp > 0
                            && qp + len <= seq.len()
                            && hp <= hap.len()
                            && seq[qp + len - 1] == hap[hp - 1]
                            && seq[qp - 1] == hap[hp - 1]
                        {
                            hp -= 1;
                            qp -= 1;
                            shifted += 1;
                            prev_len -= 1;
                        }
                        if shifted > 0 {
                            shifted_any = true;
                            cig[k - 1] = prev_len << 4;
                            if k + 1 < cig.len() && (cig[k + 1] & 0xF) == 0 {
                                let nl = (cig[k + 1] >> 4) + shifted;
                                cig[k + 1] = nl << 4;
                            } else {
                                cig.insert(k + 1, shifted << 4);
                            }
                        }
                    }
                    qp += len;
                }
                2 => {
                    if k > 0 && (cig[k - 1] & 0xF) == 0 {
                        let mut prev_len = cig[k - 1] >> 4;
                        let mut shifted = 0u32;
                        while prev_len > 1
                            && hp > 0
                            && qp > 0
                            && hp + len <= hap.len()
                            && hap[hp + len - 1] == hap[hp - 1]
                            && seq[qp - 1] == hap[hp - 1]
                        {
                            hp -= 1;
                            qp -= 1;
                            shifted += 1;
                            prev_len -= 1;
                        }
                        if shifted > 0 {
                            shifted_any = true;
                            cig[k - 1] = prev_len << 4;
                            if k + 1 < cig.len() && (cig[k + 1] & 0xF) == 0 {
                                let nl = (cig[k + 1] >> 4) + shifted;
                                cig[k + 1] = nl << 4;
                            } else {
                                cig.insert(k + 1, shifted << 4);
                            }
                        }
                    }
                    hp += len;
                }
                3 => qp += len,
                4 => hp += len,
                _ => {}
            }
            k += 1;
        }
        if !shifted_any {
            break;
        }
        // Merge adjacent identical ops
        let mut w = 0usize;
        for r in 0..cig.len() {
            let cw = cig[r];
            if (cw >> 4) == 0 {
                continue;
            }
            if w > 0 && (cig[w - 1] & 0xF) == (cw & 0xF) {
                let nl = (cig[w - 1] >> 4) + (cw >> 4);
                cig[w - 1] = (nl << 4) | (cw & 0xF);
            } else {
                cig[w] = cw;
                w += 1;
            }
        }
        cig.truncate(w);
    }
}

/// Full-row semi-global affine-gap Gotoh alignment of `query` against `hap`
/// using DeepVariant `AlignerOptions` scoring (`match=+4, mismatch=-6,
/// gap_open=8, gap_extend=2`, free leading/trailing gaps in `hap`).
///
/// Returns `Some((hap_start_offset, cigar))` where `cigar` uses `0=M, 1=I, 2=D, 3=S`.
pub fn align_read_to_haplotype(
    query: &[u8],
    hap: &[u8],
    expected_offset: usize,
) -> Option<(usize, Vec<u32>)> {
    let qlen = query.len();
    let hlen = hap.len();
    if qlen == 0 || hlen == 0 || qlen > MAX_ALT_ALIGN_LEN || hlen > MAX_ALT_ALIGN_LEN {
        return None;
    }

    // Fast exact 0-mismatch ungapped check at `expected_offset` (and `0`):
    // optimal score `4 * qlen` cannot be beaten by any gapped or mismatched alignment.
    for cand_off in [expected_offset, 0usize] {
        if let Some(end) = cand_off.checked_add(qlen)
            && end <= hlen
            && &hap[cand_off..end] == query
        {
            return Some((cand_off, vec![(qlen as u32) << 4]));
        }
    }

    // Full semi-global Gotoh DP (qlen <= 1024, hlen <= 1024; typical 150x160).
    // Scoring: match = +4, mismatch = -6, gap of length g = -(8 + 2*(g-1)).
    const MATCH: i32 = 4;
    const MISMATCH: i32 = -6;
    const GAP_OPEN: i32 = 8;
    const GAP_EXT: i32 = 2;
    const NEG_INF: i32 = i32::MIN / 4;

    // Traceback byte layout per cell `(i, j)`:
    // - bits 0..2: state that produced M[i][j] (0=M, 1=E, 2=F)
    // - bit  2:    E[i][j] came from E[i][j-1] (1) vs M[i][j-1] (0)
    // - bit  3:    F[i][j] came from F[i-1][j] (1) vs M[i-1][j] (0)
    let stride = hlen + 1;
    let total_cells = (qlen + 1) * stride;

    ALT_ALIGN_SCRATCH.with_borrow_mut(|sc| {
        if sc.m_prev.len() < stride {
            sc.m_prev.resize(stride, 0);
            sc.m_curr.resize(stride, 0);
            sc.e_prev.resize(stride, 0);
            sc.e_curr.resize(stride, 0);
            sc.f_prev.resize(stride, 0);
            sc.f_curr.resize(stride, 0);
        }
        if sc.tb.len() < total_cells {
            sc.tb.resize(total_cells, 0);
        }

        // Row 0: free start anywhere in `hap`
        for j in 0..=hlen {
            sc.m_prev[j] = 0;
            sc.e_prev[j] = NEG_INF;
            sc.f_prev[j] = NEG_INF;
        }

        for i in 1..=qlen {
            let qb = query[i - 1];
            let row_off = i * stride;
            sc.m_curr[0] = NEG_INF;
            sc.e_curr[0] = NEG_INF;
            sc.f_curr[0] = if i == 1 {
                -GAP_OPEN
            } else {
                sc.f_prev[0] - GAP_EXT
            };
            sc.tb[row_off] = if i == 1 { 0 } else { 1 << 3 };

            for j in 1..=hlen {
                let sub = if qb == hap[j - 1] { MATCH } else { MISMATCH };
                // M[i][j] from (i-1, j-1)
                let dm = sc.m_prev[j - 1];
                let de = sc.e_prev[j - 1];
                let df = sc.f_prev[j - 1];
                let (best_prev, m_from) = if dm >= de && dm >= df {
                    (dm, 0u8)
                } else if de >= df {
                    (de, 1u8)
                } else {
                    (df, 2u8)
                };
                sc.m_curr[j] = best_prev + sub;

                // E[i][j] (deletion in query / advance hap j)
                let e_open = sc.m_curr[j - 1] - GAP_OPEN;
                let e_ext = sc.e_curr[j - 1] - GAP_EXT;
                let (e_val, e_from) = if e_ext >= e_open {
                    (e_ext, 1u8 << 2)
                } else {
                    (e_open, 0u8)
                };
                sc.e_curr[j] = e_val;

                // F[i][j] (insertion in query / advance query i)
                let f_open = sc.m_prev[j] - GAP_OPEN;
                let f_ext = sc.f_prev[j] - GAP_EXT;
                let (f_val, f_from) = if f_ext >= f_open {
                    (f_ext, 1u8 << 3)
                } else {
                    (f_open, 0u8)
                };
                sc.f_curr[j] = f_val;

                sc.tb[row_off + j] = m_from | e_from | f_from;
            }

            std::mem::swap(&mut sc.m_prev, &mut sc.m_curr);
            std::mem::swap(&mut sc.e_prev, &mut sc.e_curr);
            std::mem::swap(&mut sc.f_prev, &mut sc.f_curr);
        }

        // Best end position in row `qlen` (free trailing gap in `hap`)
        let mut best_score = NEG_INF;
        let mut best_j = 0usize;
        let mut best_state = 0u8; // 0=M, 2=F
        for j in 0..=hlen {
            if sc.m_prev[j] > best_score {
                best_score = sc.m_prev[j];
                best_j = j;
                best_state = 0;
            }
            if sc.f_prev[j] > best_score {
                best_score = sc.f_prev[j];
                best_j = j;
                best_state = 2;
            }
        }
        if best_score <= NEG_INF / 2 {
            return None;
        }

        // Traceback from (qlen, best_j, best_state) back to i == 0
        let mut rev_ops: Vec<u32> = Vec::with_capacity(32);
        let mut push_op = |op: u32| {
            if let Some(last) = rev_ops.last_mut()
                && (*last & 0xF) == op
            {
                let nl = (*last >> 4) + 1;
                *last = (nl << 4) | op;
            } else {
                rev_ops.push((1u32 << 4) | op);
            }
        };

        let mut i = qlen;
        let mut j = best_j;
        let mut state = best_state;
        while i > 0 {
            let cell = sc.tb[i * stride + j];
            match state {
                0 => {
                    push_op(0);
                    state = cell & 0x3;
                    i -= 1;
                    j -= 1;
                }
                1 => {
                    push_op(2);
                    state = if (cell & (1 << 2)) != 0 { 1 } else { 0 };
                    j -= 1;
                }
                _ => {
                    push_op(1);
                    state = if (cell & (1 << 3)) != 0 { 2 } else { 0 };
                    i -= 1;
                }
            }
        }
        rev_ops.reverse();

        // Convert leading/trailing insertions to soft clips and trim leading/trailing deletions
        let mut hap_start = j;
        if let Some(first) = rev_ops.first_mut()
            && (*first & 0xF) == 1
        {
            *first = (*first & !0xF) | 3;
        }
        if let Some(last) = rev_ops.last_mut()
            && (*last & 0xF) == 1
        {
            *last = (*last & !0xF) | 3;
        }
        while let Some(&first) = rev_ops.first()
            && (first & 0xF) == 2
        {
            hap_start += (first >> 4) as usize;
            rev_ops.remove(0);
        }
        while let Some(&last) = rev_ops.last()
            && (last & 0xF) == 2
        {
            rev_ops.pop();
        }
        if rev_ops.is_empty() {
            return None;
        }
        left_align_cigar(hap_start, query, hap, &mut rev_ops);
        Some((hap_start, rev_ops))
    })
}

// ---------------- Channel 25 (`CH_READ_SUPPORTS_VARIANT_FUZZY`) ----------------

pub const FUZZY_SUPPORT_REF_OR_NONE: u8 = 0;
pub const FUZZY_SUPPORT_EXACT: u8 = 1;
pub const FUZZY_SUPPORT_OTHER_ALT: u8 = 2;
pub const FUZZY_SUPPORT_TWO_BP_DIFF: u8 = 9;
pub const FUZZY_SUPPORT_ONE_BP_DIFF: u8 = 10;

/// Exact port of `ReadSupportsVariantFuzzyChannel::SupportsAltColor`
/// (`read_supports_variant_fuzzy_channel.cc:287-309`) with DeepVariant 1.10.0
/// default `PileupImageOptions` (`allele_supporting_read_alpha = 1.0`,
/// `allele_unsupporting_read_alpha = 0.6`, `other_allele_supporting_read_alpha = 0.6`).
#[inline]
pub fn fuzzy_supports_alt_color(read_supports_alt: u8) -> u8 {
    let alpha: f32 = match read_supports_alt {
        FUZZY_SUPPORT_REF_OR_NONE => 0.6,
        FUZZY_SUPPORT_EXACT => 1.0,
        FUZZY_SUPPORT_ONE_BP_DIFF => 0.90,
        FUZZY_SUPPORT_TWO_BP_DIFF => 0.80,
        8 => 0.70,
        FUZZY_SUPPORT_OTHER_ALT => 0.6,
        _ => 0.6,
    };
    (254.0_f32 * alpha) as u8
}

/// Exact port of `ReadSupportsVariantFuzzyChannel::ReadSupportsAlt`
/// (`read_supports_variant_fuzzy_channel.cc:113-285`, `use_rejected_alleles = false`).
///
/// Categorizes a read's support for `image_alt_indices` (`[ex.a1]` or `[ex.a1, ex.a2]`):
/// - `1` (`FUZZY_SUPPORT_EXACT` -> `254`): read supports one of `image_alt_indices`.
/// - `10` (`FUZZY_SUPPORT_ONE_BP_DIFF` -> `228`) / `9` (`FUZZY_SUPPORT_TWO_BP_DIFF` -> `203`):
///   read supports another candidate alt allele OR the REF allele (`supports_ref = true`)
///   whose length differs by `1` or `2` bp from an image alt allele with compatible phase
///   (`alt_phase == 0 || read_hp == 0 || alt_phase == read_hp`).
/// - `0` (`FUZZY_SUPPORT_REF_OR_NONE` -> `152`): reference, non-supporting, or ordinary
///   non-fuzzy alternate allele (upstream `ReadSupportsAlt` discards `2` for ordinary
///   alternates when `use_rejected_alleles = false` and returns `0`).
pub fn compute_fuzzy_read_support(
    ref_len: usize,
    all_alt_lens: &[usize],
    image_alt_indices: &[usize],
    alt_allele_phases: &[u8],
    read_hp: u8,
    matched_alt_idx: Option<usize>,
    supports_ref: bool,
) -> u8 {
    let check_fuzzy_len = |observed_len: usize| -> Option<u8> {
        for &img_idx in image_alt_indices {
            let alt_phase = alt_allele_phases.get(img_idx).copied().unwrap_or(0);
            if alt_phase == 0 || read_hp == 0 || alt_phase == read_hp {
                let diff = all_alt_lens[img_idx].abs_diff(observed_len);
                if diff == 1 {
                    return Some(FUZZY_SUPPORT_ONE_BP_DIFF);
                }
                if diff == 2 {
                    return Some(FUZZY_SUPPORT_TWO_BP_DIFF);
                }
            }
        }
        None
    };

    if let Some(ai) = matched_alt_idx {
        if image_alt_indices.contains(&ai) {
            return FUZZY_SUPPORT_EXACT;
        }
        if let Some(fuzzy) = check_fuzzy_len(all_alt_lens[ai]) {
            return fuzzy;
        }
        return FUZZY_SUPPORT_REF_OR_NONE;
    }

    if supports_ref
        && let Some(fuzzy) = check_fuzzy_len(ref_len)
    {
        return fuzzy;
    }

    FUZZY_SUPPORT_REF_OR_NONE
}

// ---------------- 100 x {147,199} x 10 Long-Read pileup tensor renderer ----------------

/// Build candidate haplotype `ref[ref_start..var_start] + alt + ref[var_end..ref_end]`.
fn build_alt_haplotype<const HALF: usize>(
    site: &Site,
    alt_bases: &[u8],
    refseq: &[u8],
) -> (usize, Vec<u8>) {
    let var_start = site.pos as usize;
    let var_end = site.end_pos as usize;
    let ref_start = var_start.saturating_sub(HALF);
    let ref_end = (var_end + HALF).min(refseq.len());
    let mut hap = Vec::with_capacity((var_start - ref_start) + alt_bases.len() + (ref_end - var_end));
    hap.extend_from_slice(&refseq[ref_start..var_start]);
    hap.extend_from_slice(alt_bases);
    hap.extend_from_slice(&refseq[var_end..ref_end]);
    (ref_start, hap)
}

/// Downsample and sort trimmed reads by `(hp, orig_pos, qname, read_num, read_idx)`
/// matching upstream `pileup_image_native.cc::BuildPileupForOneSample` + `SortImageRows`.
fn select_and_sort_rows(
    trimmed: &[TrimmedRead],
    names: &ReadNameTable,
    site_pos: u32,
    min_bq: u8,
    alt_alignments: Option<&[(u32, Vec<u32>)]>,
) -> Vec<usize> {
    let n = trimmed.len();
    let mut order: Vec<usize> = (0..n).collect();
    if n > LR_MAX_READS {
        let mut rng = Mt19937_64::new(2_101_079_370u64);
        rng.shuffle(&mut order);
    }
    let mut kept: Vec<usize> = Vec::with_capacity(LR_MAX_READS.min(n));
    for idx in order {
        if kept.len() >= LR_MAX_READS {
            break;
        }
        let tr = &trimmed[idx];
        let (rpos, cig): (u32, &[u32]) = match alt_alignments {
            Some(alns) => {
                if alns[idx].1.is_empty() {
                    continue;
                }
                (alns[idx].0, &alns[idx].1)
            }
            None => (tr.trim_pos, &tr.cigar),
        };
        if lr_low_bq_at_site(rpos, &tr.qual, cig, site_pos, min_bq) {
            continue;
        }
        kept.push(idx);
    }

    let has_names = !names.meta.is_empty();
    kept.sort_unstable_by(|&a, &b| {
        let ta = &trimmed[a];
        let tb = &trimmed[b];
        ta.hp
            .cmp(&tb.hp)
            .then_with(|| ta.orig_pos.cmp(&tb.orig_pos))
            .then_with(|| {
                if has_names {
                    let (na, rna) = ReadNameTable::get_from(&names.pool, names.meta[ta.read_idx]);
                    let (nb, rnb) = ReadNameTable::get_from(&names.pool, names.meta[tb.read_idx]);
                    na.cmp(nb).then_with(|| rna.cmp(&rnb))
                } else {
                    std::cmp::Ordering::Equal
                }
            })
            .then_with(|| ta.read_idx.cmp(&tb.read_idx))
    });
    kept
}

/// Render channel 5 (`base_differs_from_ref`) of one alt-aligned pileup into
/// channel `dst_ch` (`8` or `9`) of `img`.
#[allow(clippy::too_many_arguments)]
fn render_alt_diff_channel<const W: usize, const HALF: usize>(
    site: &Site,
    alt_bases: &[u8],
    refseq: &[u8],
    trimmed: &[TrimmedRead],
    names: &ReadNameTable,
    img_start: i64,
    min_bq: u8,
    dst_ch: usize,
    img: &mut [u8],
) -> bool {
    let (hap_ref_start, hap) = build_alt_haplotype::<HALF>(site, alt_bases, refseq);
    if hap.len() < W {
        return false;
    }
    let hap_win = &hap[..W];

    // Reference band (rows 0..LR_REF_H): channel 5 (`base_differs_from_ref`) is `50`.
    for col in 0..W {
        for r in 0..LR_REF_H {
            img[(r * W + col) * LR_IMG_C + dst_ch] = 50;
        }
    }

    // Align trimmed reads to `hap`, preserving order for deterministic downsampling.
    let mut alns: Vec<(u32, Vec<u32>)> = Vec::with_capacity(trimmed.len());
    for tr in trimmed {
        let expected_off = (tr.trim_pos as usize).saturating_sub(hap_ref_start);
        match align_read_to_haplotype(&tr.seq, &hap, expected_off) {
            Some((hap_off, cig)) => {
                alns.push(((hap_ref_start + hap_off) as u32, cig));
            }
            None => alns.push((0, Vec::new())),
        }
    }

    let rows = select_and_sort_rows(trimmed, names, site.pos, min_bq, Some(&alns));
    for (row, &ti) in (LR_REF_H..LR_IMG_H).zip(rows.iter()) {
        let tr = &trimmed[ti];
        let (aln_pos, ref cig) = alns[ti];
        let row_off = row * W * LR_IMG_C;
        let mut rp = i64::from(aln_pos);
        let mut qp = 0usize;
        for &cw in cig {
            let len = (cw >> 4) as usize;
            let op = cw & 0xF;
            match op {
                0 => {
                    for i in 0..len {
                        let col = (rp + i as i64) - img_start;
                        if col >= 0 && (col as usize) < W {
                            let c = col as usize;
                            let diff = if tr.seq[qp + i] == hap_win[c] { 50 } else { 254 };
                            img[row_off + c * LR_IMG_C + dst_ch] = diff;
                        }
                    }
                    rp += len as i64;
                    qp += len;
                }
                1 => {
                    let col = (rp - 1) - img_start;
                    if col >= 0 && (col as usize) < W {
                        img[row_off + (col as usize) * LR_IMG_C + dst_ch] = 254;
                    }
                    qp += len;
                }
                2 => {
                    let col = (rp - 1) - img_start;
                    if col >= 0 && (col as usize) < W {
                        img[row_off + (col as usize) * LR_IMG_C + dst_ch] = 254;
                    }
                    rp += len as i64;
                }
                3 => qp += len,
                4 => rp += len as i64,
                _ => {}
            }
        }
    }
    true
}

/// Const-generic monomorphized long-read pileup tensor renderer:
/// - PacBio HiFi: `W = 147, HALF = 73, FUZZY_CH7 = false` (channels `[1..=7, 26, 9, 10]`).
/// - ONT R10.4.1: `W = 199, HALF = 99, FUZZY_CH7 = true`  (channels `[1..=7, 25, 9, 10]`).
#[allow(clippy::too_many_arguments)]
fn render_longread_pileup_impl<const W: usize, const HALF: usize, const FUZZY_CH7: bool>(
    site: &Site,
    ex: &Example,
    refseq: &[u8],
    buf: &LongReadBuf,
    hp_table: Option<&PartitionHpTable>,
    alt_allele_phases: &[u8],
    min_bq: u8,
    img: &mut [u8],
) {
    debug_assert_eq!(img.len(), LR_IMG_H * W * LR_IMG_C);
    img.fill(0);

    let img_start = i64::from(site.pos) - HALF as i64;
    let clen = refseq.len() as i64;
    let ov_start = i64::from(site.pos) - LR_OVERLAP_BUF;
    let ov_end = i64::from(site.end_pos) + LR_OVERLAP_BUF;

    // Reference band (rows 0..5), 'N'-padded at contig edges:
    // ch0=base_color, ch1=254, ch2=254, ch3=70, ch4=152, ch5=50, ch6(HP)=0,
    // ch7 = 0 for PacBio (`SupplementaryAlignmentChannel::FillRefBase`) or
    //       152 for ONT (`ReadSupportsVariantFuzzyChannel::FillRefBase -> SupportsAltColor(0)`),
    // ch8(ALT1_DIFF)=0 (filled below if INDEL), ch9(ALT2_DIFF)=0.
    let ref_ch7 = if FUZZY_CH7 {
        fuzzy_supports_alt_color(FUZZY_SUPPORT_REF_OR_NONE)
    } else {
        0u8
    };
    for col in 0..W {
        let gp = img_start + col as i64;
        let ref_base = if gp < 0 || gp >= clen {
            b'N'
        } else {
            refseq[gp as usize]
        };
        let px = [base_color(ref_base), 254, 254, 70, 152, 50, 0, ref_ch7, 0, 0];
        for r in 0..LR_REF_H {
            let dst = (r * W + col) * LR_IMG_C;
            img[dst..dst + LR_IMG_C].copy_from_slice(&px);
        }
    }

    // Gather overlapping candidate reads and trim to `[align_start, align_end)`
    // (`trim_reads_for_pileup = true`).
    let align_start = site.pos.saturating_sub(HALF as u32);
    let align_end = (site.end_pos + HALF as u32).min(refseq.len() as u32);
    let q_lo = ov_start.max(0) as u32;
    let q_hi = ov_end.clamp(0, clen) as u32;
    let (r_lo, r_hi) = buf.overlap_range(q_lo, q_hi);

    let all_alt_lens: [usize; 8] = if FUZZY_CH7 {
        let mut lens = [0usize; 8];
        for (i, al) in site.alts.iter().enumerate().take(8) {
            lens[i] = al.vcf_alt.len();
        }
        lens
    } else {
        [0usize; 8]
    };
    let img_alt_buf = [ex.a1, if ex.a2 >= 0 { ex.a2 as usize } else { 0 }];
    let img_alt_indices: &[usize] = if ex.a2 >= 0 {
        &img_alt_buf[..2]
    } else {
        &img_alt_buf[..1]
    };
    let site_ref_base = refseq[site.pos as usize];

    let mut trimmed: Vec<TrimmedRead> = Vec::with_capacity(64);
    for (rel, rd) in buf.reads[r_lo..r_hi].iter().enumerate() {
        if i64::from(rd.pos) >= ov_end {
            break;
        }
        if i64::from(rd.end_pos) <= ov_start || rd.mq < LR_MIN_MAPQ {
            continue;
        }
        let ri = r_lo + rel;
        let seq_slice = buf.seq_slice(rd);
        let qual_slice = buf.qual_slice(rd);
        let cig = buf.cig_slice(rd);
        let hp = match hp_table {
            Some(t) => t.hp_for_site_read(site.pos, ri),
            None => rd.hp,
        };
        let (supports, fuzzy_px) = if FUZZY_CH7 {
            let obs = classify_read_at_site(rd, seq_slice, qual_slice, cig, refseq, site.pos);
            let matched_alt = find_matching_alt_idx(obs, seq_slice, &site.alts);
            let supports_ref =
                matches!(obs, ReadSiteObs::Base { base, .. } if base == site_ref_base);
            let exact = matched_alt.is_some_and(|ai| img_alt_indices.contains(&ai));
            let code = compute_fuzzy_read_support(
                site.ref_seq.len(),
                &all_alt_lens[..site.alts.len().min(8)],
                img_alt_indices,
                alt_allele_phases,
                hp,
                matched_alt,
                supports_ref,
            );
            (exact, fuzzy_supports_alt_color(code))
        } else {
            let mut s = lr_read_supports_allele(
                rd,
                seq_slice,
                qual_slice,
                cig,
                refseq,
                site.pos,
                &site.alts[ex.a1],
            );
            if !s && ex.a2 >= 0 {
                s = lr_read_supports_allele(
                    rd,
                    seq_slice,
                    qual_slice,
                    cig,
                    refseq,
                    site.pos,
                    &site.alts[ex.a2 as usize],
                );
            }
            (s, 0u8)
        };
        if let Some(tr) = trim_read_to_region(
            ri,
            rd,
            hp,
            seq_slice,
            qual_slice,
            cig,
            align_start,
            align_end,
            supports,
            fuzzy_px,
        ) {
            trimmed.push(tr);
        }
    }

    // Downsample and sort rows for the main pileup (channels 0..8).
    let rows = select_and_sort_rows(&trimmed, &buf.names, site.pos, min_bq, None);
    for (row, &ti) in (LR_REF_H..LR_IMG_H).zip(rows.iter()) {
        let tr = &trimmed[ti];
        let mq_px = (254.0f32 * (f32::from(tr.mq.min(60)) / 60.0f32)) as u8;
        let st_px = if tr.is_rev != 0 { 240u8 } else { 70u8 };
        let sup_px = if tr.supports_alt { 254u8 } else { 152u8 };
        let hp_px = match tr.hp {
            1 => 127u8,
            2 => 254u8,
            _ => 0u8,
        };
        let ch7_px = if FUZZY_CH7 {
            tr.fuzzy_px
        } else if tr.is_supp != 0 {
            254u8
        } else {
            152u8
        };
        let row_off = row * W * LR_IMG_C;

        let mut rp = i64::from(tr.trim_pos);
        let mut qp = 0usize;
        for &cw in &tr.cigar {
            let len = (cw >> 4) as usize;
            let op = cw & 0xF;
            match op {
                0 => {
                    for i in 0..len {
                        let gp = rp + i as i64;
                        let col = gp - img_start;
                        if col >= 0 && (col as usize) < W && gp >= 0 && gp < clen {
                            let rb = tr.seq[qp + i];
                            let bq = tr.qual[qp + i].min(40);
                            let bq_px = (254.0f32 * (f32::from(bq) / 40.0f32)) as u8;
                            let p = row_off + (col as usize) * LR_IMG_C;
                            img[p] = base_color(rb);
                            img[p + 1] = bq_px;
                            img[p + 2] = mq_px;
                            img[p + 3] = st_px;
                            img[p + 4] = sup_px;
                            img[p + 5] = if rb == refseq[gp as usize] { 50 } else { 254 };
                            img[p + 6] = hp_px;
                            img[p + 7] = ch7_px;
                        }
                    }
                    rp += len as i64;
                    qp += len;
                }
                1 => {
                    let gp = rp - 1;
                    let col = gp - img_start;
                    if col >= 0 && (col as usize) < W && gp >= 0 && gp < clen {
                        let bq = tr.qual[qp].min(40);
                        let bq_px = (254.0f32 * (f32::from(bq) / 40.0f32)) as u8;
                        let p = row_off + (col as usize) * LR_IMG_C;
                        img[p] = 0;
                        img[p + 1] = bq_px;
                        img[p + 2] = mq_px;
                        img[p + 3] = st_px;
                        img[p + 4] = sup_px;
                        img[p + 5] = 254;
                        img[p + 6] = hp_px;
                        img[p + 7] = ch7_px;
                    }
                    qp += len;
                }
                2 => {
                    let gp = rp - 1;
                    let col = gp - img_start;
                    if col >= 0 && (col as usize) < W && gp >= 0 && gp < clen {
                        let bq_val = if qp > 0 { tr.qual[qp - 1] } else { 20 };
                        let bq_px = (254.0f32 * (f32::from(bq_val.min(40)) / 40.0f32)) as u8;
                        let p = row_off + (col as usize) * LR_IMG_C;
                        img[p] = 0;
                        img[p + 1] = bq_px;
                        img[p + 2] = mq_px;
                        img[p + 3] = st_px;
                        img[p + 4] = sup_px;
                        img[p + 5] = 254;
                        img[p + 6] = hp_px;
                        img[p + 7] = ch7_px;
                    }
                    rp += len as i64;
                }
                3 => qp += len,
                4 => rp += len as i64,
                _ => {}
            }
        }
    }

    // Alt-aligned diff channels (channels 8 & 9) for INDEL sites
    // (`alt_aligned_pileup = "diff_channels"`, `types_to_alt_align = "indels"`).
    let needs_alt_align =
        site.ref_seq.len() > 1 || site.alts.iter().any(|a| a.vcf_alt.len() > 1);
    if needs_alt_align {
        let rendered_a1 = render_alt_diff_channel::<W, HALF>(
            site,
            &site.alts[ex.a1].vcf_alt,
            refseq,
            &trimmed,
            &buf.names,
            img_start,
            min_bq,
            8,
            img,
        );
        if rendered_a1 {
            if ex.a2 >= 0 {
                let rendered_a2 = render_alt_diff_channel::<W, HALF>(
                    site,
                    &site.alts[ex.a2 as usize].vcf_alt,
                    refseq,
                    &trimmed,
                    &buf.names,
                    img_start,
                    min_bq,
                    9,
                    img,
                );
                if !rendered_a2 {
                    copy_channel_8_to_9(img);
                }
            } else {
                // Upstream `pileup_image_native.h::FillPileupArray`: when alt2 is empty
                // (biallelic example), channel 9 duplicates channel 8.
                copy_channel_8_to_9(img);
            }
        }
    }
}

/// Render one `100 x 147 x 10` DeepVariant 1.10.0 PacBio HiFi pileup tensor
/// (`channels = [1, 2, 3, 4, 5, 6, 7, 26, 9, 10]`) using pre-existing BAM `HP` tags.
pub fn render_pacbio_pileup_image(
    site: &Site,
    ex: &Example,
    refseq: &[u8],
    buf: &LongReadBuf,
    img: &mut [u8],
) {
    render_pacbio_pileup_image_with_hp(site, ex, refseq, buf, None, img);
}

/// Render one `100 x 147 x 10` DeepVariant 1.10.0 PacBio HiFi pileup tensor
/// (`channels = [1, 2, 3, 4, 5, 6, 7, 26, 9, 10]`), using DirectPhasing
/// per-partition `HP` tags when `hp_table` is `Some(...)` or BAM `rd.hp` when `None`.
pub fn render_pacbio_pileup_image_with_hp(
    site: &Site,
    ex: &Example,
    refseq: &[u8],
    buf: &LongReadBuf,
    hp_table: Option<&PartitionHpTable>,
    img: &mut [u8],
) {
    render_longread_pileup_impl::<LR_IMG_W, LR_HALF, false>(
        site,
        ex,
        refseq,
        buf,
        hp_table,
        &[],
        LR_MIN_BQ,
        img,
    );
}

/// Render one `100 x 199 x 10` DeepVariant 1.10.0 ONT R10.4.1 pileup tensor
/// (`channels = [1, 2, 3, 4, 5, 6, 7, 25, 9, 10]`) using pre-existing BAM `HP` tags
/// and unphased (`ALT_PS` = all 0s) fuzzy allele support.
pub fn render_ont_pileup_image(
    site: &Site,
    ex: &Example,
    refseq: &[u8],
    buf: &LongReadBuf,
    img: &mut [u8],
) {
    render_ont_pileup_image_with_phasing(site, ex, refseq, buf, None, &[], img);
}

/// Render one `100 x 199 x 10` DeepVariant 1.10.0 ONT R10.4.1 pileup tensor
/// (`channels = [1, 2, 3, 4, 5, 6, 7, 25, 9, 10]`), using DirectPhasing
/// per-partition `HP` tags and per-candidate `ALT_PS[1..]` allele phases.
pub fn render_ont_pileup_image_with_phasing(
    site: &Site,
    ex: &Example,
    refseq: &[u8],
    buf: &LongReadBuf,
    hp_table: Option<&PartitionHpTable>,
    alt_allele_phases: &[u8],
    img: &mut [u8],
) {
    render_longread_pileup_impl::<LR_ONT_IMG_W, LR_ONT_HALF, true>(
        site,
        ex,
        refseq,
        buf,
        hp_table,
        alt_allele_phases,
        LR_ONT_MIN_BQ,
        img,
    );
}

#[inline]
fn copy_channel_8_to_9(img: &mut [u8]) {
    for px in img.as_chunks_mut::<LR_IMG_C>().0 {
        px[9] = px[8];
    }
}

// ---------------- Germline postprocessing & arbitrary Number=G PL ----------------

/// Format Phred-scaled genotype likelihoods (VCF 4.2 `PL`, min-normalized to 0)
/// for an arbitrary number of genotypes (no fixed-size truncation).
pub fn write_pl_dynamic(out: &mut String, gprobs: &[f64]) {
    use std::fmt::Write as _;
    let mut raw: Vec<i32> = Vec::with_capacity(gprobs.len());
    let mut min_v = i32::MAX;
    for &p in gprobs {
        let v = (-10.0 * p.clamp(1e-9, 1.0).log10()).round() as i32;
        raw.push(v);
        if v < min_v {
            min_v = v;
        }
    }
    if min_v == i32::MAX {
        min_v = 0;
    }
    for (i, &v) in raw.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        let _ = write!(out, "{}", (v - min_v).max(0));
    }
}

/// Validate GPU softmax 3-class probability triples before clamping or
/// postprocessing: every element must be finite and within `[-1e-4, 1.0 + 1e-3]`,
/// and every row sum must lie within `1e-2` of `1.0`.
pub fn validate_gpu_probs(probs: &[f32], stage: &str) -> io::Result<()> {
    if !probs.len().is_multiple_of(3) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("GPU probability buffer length {} is not a multiple of 3 in {stage}", probs.len()),
        ));
    }
    for &[p0, p1, p2] in probs.as_chunks::<3>().0 {
        let range_ok = [p0, p1, p2]
            .iter()
            .all(|&p| p.is_finite() && (-1e-4_f32..=1.001_f32).contains(&p));
        let sum = f64::from(p0) + f64::from(p1) + f64::from(p2);
        if !range_ok || !sum.is_finite() || (sum - 1.0).abs() > 1e-2 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "invalid GPU probability distribution [{p0}, {p1}, {p2}] (sum={sum:.6}) in {stage}"
                ),
            ));
        }
    }
    Ok(())
}

/// Return `true` when `a` and `b` refer to the same path, canonical target, or
/// Unix inode `(dev, ino)` (catches symlinks and hardlinks).
fn paths_collide(a: &Path, b: &Path) -> bool {
    if paths_refer_to_same_file(a, b) {
        return true;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if let (Ok(ma), Ok(mb)) = (fs::metadata(a), fs::metadata(b))
            && ma.dev() == mb.dev()
            && ma.ino() == mb.ino()
        {
            return true;
        }
    }
    false
}

/// Reject any overwrite collision between output paths (`--output`, `.tbi`,
/// `--emit-gvcf`, `.g.vcf.gz.tbi`) and input files (`--bam`, `.bai`,
/// `--reference`, `.fai`, `--targets`, and resolved model files).
pub fn validate_no_output_input_collisions(
    cfg: &LongReadConfig,
    models: Option<&LongReadModelPaths>,
) -> io::Result<()> {
    let vcf_tbi = PathBuf::from(format!("{}.tbi", cfg.out_vcf.display()));
    let mut outputs: Vec<(&str, PathBuf)> = vec![
        ("--output", cfg.out_vcf.clone()),
        ("--output .tbi", vcf_tbi),
    ];
    if let Some(gvcf) = &cfg.out_gvcf {
        let gvcf_tbi = PathBuf::from(format!("{}.tbi", gvcf.display()));
        outputs.push(("--emit-gvcf", gvcf.clone()));
        outputs.push(("--emit-gvcf .tbi", gvcf_tbi));
    }

    let mut bam_bai_dot = cfg.bam.as_os_str().to_owned();
    bam_bai_dot.push(".bai");
    let mut ref_fai = cfg.ref_fasta.as_os_str().to_owned();
    ref_fai.push(".fai");
    let mut inputs: Vec<(&str, PathBuf)> = vec![
        ("--bam", cfg.bam.clone()),
        ("--bam .bai", PathBuf::from(bam_bai_dot)),
        ("--bam .bai", cfg.bam.with_extension("bai")),
        ("--reference", cfg.ref_fasta.clone()),
        ("--reference .fai", PathBuf::from(ref_fai)),
    ];
    if let Some(t) = &cfg.targets {
        inputs.push(("--targets", t.clone()));
    }
    if let Some(m) = models {
        inputs.push(("Inception-v3 weights", m.inc_weights.clone()));
        inputs.push(("Inception-v3 schedule", m.schedule.clone()));
        if let Some(sm) = &m.sm_weights {
            inputs.push(("Small Model weights", sm.clone()));
        }
    }

    for (out_label, out_p) in &outputs {
        for (in_label, in_p) in &inputs {
            if paths_collide(out_p, in_p) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "output {out_label} ({}) collides with input {in_label} ({}); refusing to overwrite input file",
                        out_p.display(),
                        in_p.display()
                    ),
                ));
            }
        }
    }
    Ok(())
}

// ---------------- Config & header validation ----------------

fn check_backend() -> io::Result<()> {
    if !dv_is_available() {
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "`bmb longread` requires a CUDA (`--features cuda`, non-HIP) or Metal (`--features metal`) build",
        ));
    }
    Ok(())
}

/// Validate CLI / configuration parameters up front before loading reference,
/// BAM, or GPU weights.
pub fn validate_longread_config(cfg: &LongReadConfig) -> io::Result<()> {
    if cfg.threads == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--threads must be >= 1",
        ));
    }
    if cfg.batch_size == 0 || cfg.batch_size > 256 || !cfg.batch_size.is_multiple_of(8) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "--batch-size must be a multiple of 8 in 8..=256 (got {})",
                cfg.batch_size
            ),
        ));
    }
    if let Some(sample) = &cfg.sample {
        validate_sample_name(sample, "--sample")?;
    }
    if let Some(gvcf_path) = cfg.out_gvcf.as_deref() {
        let vcf_tbi = PathBuf::from(format!("{}.tbi", cfg.out_vcf.display()));
        let gvcf_tbi = PathBuf::from(format!("{}.tbi", gvcf_path.display()));
        if paths_collide(&cfg.out_vcf, gvcf_path)
            || paths_collide(&cfg.out_vcf, &gvcf_tbi)
            || paths_collide(gvcf_path, &vcf_tbi)
            || paths_collide(&vcf_tbi, &gvcf_tbi)
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "--emit-gvcf and --output (and their .tbi indexes) must be distinct paths",
            ));
        }
    }
    validate_no_output_input_collisions(cfg, None)?;
    Ok(())
}

type SelectedLongReadContigs = (Vec<(usize, String, u32)>, HashMap<String, usize>);

/// Validate FASTA and BAM contig dictionaries and return active contigs plus
/// verified `name -> tid` map.
pub fn validate_and_select_contigs(
    fasta_contigs: &[(&str, u64)],
    bam_hdr: &Header,
    targets_map: Option<&HashMap<String, Vec<(u32, u32)>>>,
) -> io::Result<SelectedLongReadContigs> {
    let mut fasta_seen: HashSet<&str> = HashSet::with_capacity(fasta_contigs.len());
    for &(name, _) in fasta_contigs {
        if !fasta_seen.insert(name) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("duplicate contig '{name}' in reference FASTA index"),
            ));
        }
    }

    let mut bam_map: HashMap<String, (usize, u32)> = HashMap::with_capacity(bam_hdr.refs.len());
    for (i, r) in bam_hdr.refs.iter().enumerate() {
        let name = std::str::from_utf8(&r.name).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("non-UTF-8 contig name at tid={i} in BAM header"),
            )
        })?;
        if bam_map.insert(name.to_owned(), (i, r.len)).is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("duplicate contig '{name}' in BAM header"),
            ));
        }
    }

    let mut active_contigs: Vec<(usize, String, u32)> = Vec::new();
    let mut bam_tids: HashMap<String, usize> = HashMap::new();
    for (cid, &(name, raw_len)) in fasta_contigs.iter().enumerate() {
        let clen = u32::try_from(raw_len).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("contig '{name}' exceeds 32-bit length ({raw_len})"),
            )
        })?;
        let targeted = match targets_map {
            Some(tmap) => tmap
                .get(name)
                .is_some_and(|ivs| ivs.iter().any(|&(s, e)| s < clen && s < e)),
            None => true,
        };
        if !targeted {
            continue;
        }
        let Some((tid, bam_len)) = bam_map.get(name).copied() else {
            continue;
        };
        if bam_len != clen {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "contig '{name}' length mismatch between BAM ({bam_len}) and reference FASTA ({clen})"
                ),
            ));
        }
        if clen > BAI_MAX_COORD {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "contig '{name}' length {clen} exceeds BAI/TBI coordinate limit ({BAI_MAX_COORD})"
                ),
            ));
        }
        bam_tids.insert(name.to_owned(), tid);
        active_contigs.push((cid, name.to_owned(), clen));
    }

    if active_contigs.is_empty() {
        let msg = if targets_map.is_some() {
            "no callable contigs intersect reference FASTA, input BAM, and --targets BED (check contig naming, e.g. 'chr1' vs '1')"
        } else {
            "no contigs intersect reference FASTA and input BAM headers (check reference build and contig naming)"
        };
        return Err(io::Error::new(io::ErrorKind::InvalidInput, msg));
    }

    Ok((active_contigs, bam_tids))
}

fn write_longread_vcf_header(
    out: &mut String,
    preset: LongReadPreset,
    backend_label: &str,
    contigs: &[(usize, String, u32)],
    sample_name: &str,
    is_gvcf: bool,
) {
    use std::fmt::Write as _;
    out.push_str("##fileformat=VCFv4.2\n");
    let _ = writeln!(
        out,
        "##source=bmb-dv (DeepVariant 1.10.0 {} long-read caller; {} inference)",
        preset.label(),
        backend_label
    );
    out.push_str("##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
    out.push_str("##FILTER=<ID=RefCall,Description=\"Genotyping model thinks this site is reference.\">\n");
    out.push_str("##FILTER=<ID=LowQual,Description=\"Confidence in this variant being real is below calling threshold.\">\n");
    out.push_str("##FILTER=<ID=NoCall,Description=\"Site has depth=0 resulting in no call.\">\n");
    if is_gvcf {
        out.push_str("##ALT=<ID=*,Description=\"Represents allele(s) other than observed.\">\n");
        out.push_str("##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position of the interval\">\n");
    }
    for (_, name, len) in contigs {
        let _ = writeln!(out, "##contig=<ID={name},length={len}>");
    }
    out.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    out.push_str("##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Conditional genotype quality\">\n");
    out.push_str("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n");
    if is_gvcf {
        out.push_str("##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum DP observed within the GVCF block.\">\n");
    }
    out.push_str("##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Read depth for each allele\">\n");
    out.push_str("##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"Variant allele fractions.\">\n");
    out.push_str("##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods rounded to the closest integer\">\n");
    let _ = writeln!(
        out,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}"
    );
}

// ---------------- End-to-end Long-Read DeepVariant runner ----------------

struct PreparedLongReadContig {
    fasta_cid: usize,
    name: String,
    reads: LongReadBuf,
    sites: Vec<Site>,
    examples: Vec<Example>,
    feats: Vec<f32>,
    gvcf_counts: GvcfCounts,
    hp_table: Option<PartitionHpTable>,
    prep_s: f64,
}

/// Run the full BAM-in long-read DeepVariant 1.10.0 germline caller.
#[allow(clippy::too_many_lines)]
pub fn run_longread_dv(cfg: &LongReadConfig) -> io::Result<LongReadReport> {
    validate_longread_config(cfg)?;
    check_backend()?;
    let t0 = Instant::now();

    // 1. Locate model files, check output/input overwrite collisions, and
    //    acquire advisory output lock(s) up front.
    let use_small_model = !cfg.no_small_model;
    let models =
        LongReadModelPaths::resolve_paths(cfg.preset, cfg.model_dir.as_deref(), use_small_model)?;
    validate_no_output_input_collisions(cfg, Some(&models))?;
    let _out_lock = acquire_output_lock(&cfg.out_vcf)?;
    let _gvcf_lock = cfg
        .out_gvcf
        .as_deref()
        .map(acquire_output_lock)
        .transpose()?;

    // 2. Load reference FASTA + .fai and optional target BED.
    let t_ref = Instant::now();
    let mut fasta = Fasta::load(&cfg.ref_fasta, cfg.threads)?;
    fasta.normalize_upper_acgtn();
    let targets_map = match &cfg.targets {
        Some(p) => Some(parse_targets_bed(p)?),
        None => None,
    };
    eprintln!(
        "[bmb-lr] loaded reference {} ({} contigs) in {:.2} s",
        cfg.ref_fasta.display(),
        fasta.len(),
        t_ref.elapsed().as_secs_f64()
    );

    // 3. Read BAM header, validate single-sample @RG SM and contig dictionary/lengths,
    //    and select active contigs.
    let bam_hdr = read_bam_header(&cfg.bam)?;
    let sample_name = resolve_sample_name_from_header(&bam_hdr, cfg.sample.as_deref())?;
    let bam_has_bai = has_bai_index(&cfg.bam);
    let fasta_summary: Vec<(&str, u64)> = fasta
        .index
        .iter()
        .map(|c| (c.name.as_str(), c.len))
        .collect();
    let (active_contigs, bam_tids) =
        validate_and_select_contigs(&fasta_summary, &bam_hdr, targets_map.as_ref())?;

    // 4. Verify model SHA-256 digests in a single pass into a private (0o700)
    //    staging snapshot in $TMPDIR (falling back to output dir only when
    //    $TMPDIR is unusable, never retrying on digest mismatch or missing files)
    //    and initialize GPU DvEngine.
    let t_eng = Instant::now();
    let stage_parent = std::env::temp_dir();
    let verified_models = match VerifiedLongReadModelSnapshot::create(&models, &stage_parent) {
        Ok(snap) => snap,
        Err(first_err)
            if !matches!(
                first_err.kind(),
                io::ErrorKind::InvalidData | io::ErrorKind::NotFound
            ) =>
        {
            let fallback = cfg
                .out_vcf
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .map(Path::to_path_buf)
                .unwrap_or_else(|| PathBuf::from("."));
            VerifiedLongReadModelSnapshot::create(&models, &fallback).map_err(|fb_err| {
                io::Error::new(
                    first_err.kind(),
                    format!(
                        "failed to stage verified models in {} ({first_err}) and fallback {} ({fb_err})",
                        stage_parent.display(),
                        fallback.display()
                    ),
                )
            })?
        }
        Err(first_err) => return Err(first_err),
    };
    let spec = cfg.preset.model_spec(use_small_model);
    let mut engine = DvEngine::load_with_spec(
        verified_models.paths.sm_weights.as_deref(),
        &verified_models.paths.inc_weights,
        &verified_models.paths.schedule,
        spec,
        cfg.batch_size,
    )
    .map_err(|e| {
        io::Error::other(format!(
            "failed to initialize DeepVariant {} GPU engine: {e}",
            cfg.preset.label()
        ))
    })?;
    drop(verified_models);
    eprintln!(
        "[bmb-lr] initialized DeepVariant 1.10.0 {} {} engine (batch={}, small_model={}, phase_reads={}) in {:.2} s",
        cfg.preset.label(),
        engine.backend_label(),
        engine.batch_size(),
        use_small_model,
        cfg.phase_reads,
        t_eng.elapsed().as_secs_f64()
    );

    // 5. Set up exclusively created private (0o700) staging directory(ies) on the
    //    destination filesystem(s) so staging paths can never collide with or
    //    truncate any existing file (including inputs).
    struct PrivateStageDir {
        dir: PathBuf,
    }
    impl PrivateStageDir {
        fn create(parent: &Path, prefix: &str) -> io::Result<Self> {
            fs::create_dir_all(parent)?;
            let mut builder = fs::DirBuilder::new();
            #[cfg(unix)]
            {
                use std::os::unix::fs::DirBuilderExt;
                builder.mode(0o700);
            }
            let pid = std::process::id();
            static COUNTER: AtomicU64 = AtomicU64::new(0);
            for _ in 0..1024 {
                let seq = COUNTER.fetch_add(1, Ordering::Relaxed);
                let dir = parent.join(format!(".{prefix}.{pid}.{seq}"));
                match builder.create(&dir) {
                    Ok(()) => return Ok(Self { dir }),
                    Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                    Err(e) => return Err(e),
                }
            }
            Err(io::Error::new(
                io::ErrorKind::AlreadyExists,
                format!(
                    "unable to create unique staging directory under {}",
                    parent.display()
                ),
            ))
        }
    }
    impl Drop for PrivateStageDir {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.dir);
        }
    }

    let is_bgzf = cfg
        .out_vcf
        .to_str()
        .is_some_and(|s| s.ends_with(".gz") || s.ends_with(".bgz"));
    let vcf_parent = cfg
        .out_vcf
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let vcf_stage_dir = PrivateStageDir::create(vcf_parent, "bmb_lr_stage_vcf")?;
    let stage_vcf = vcf_stage_dir.dir.join("out.vcf");
    let stage_tbi = vcf_stage_dir.dir.join("out.vcf.tbi");
    let (_gvcf_stage_dir, gvcf_stage) = match cfg.out_gvcf.as_deref() {
        Some(gvcf_path) => {
            let gvcf_parent = gvcf_path
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."));
            let gdir = PrivateStageDir::create(gvcf_parent, "bmb_lr_stage_gvcf")?;
            let g_bgzf = gvcf_path
                .to_str()
                .is_some_and(|s| s.ends_with(".gz") || s.ends_with(".bgz"));
            let sg = gdir.dir.join("out.g.vcf");
            let st = gdir.dir.join("out.g.vcf.tbi");
            (Some(gdir), Some((gvcf_path, g_bgzf, sg, st)))
        }
        None => (None, None),
    };

    let mut vcf = VcfOut::create_staged(&stage_vcf, is_bgzf)?;
    {
        let mut hdr = String::with_capacity(4096);
        write_longread_vcf_header(
            &mut hdr,
            cfg.preset,
            engine.backend_label(),
            &active_contigs,
            &sample_name,
            false,
        );
        vcf.write_all(hdr.as_bytes())?;
    }
    let mut gvcf_out = match &gvcf_stage {
        Some((_, g_bgzf, sg, _)) => {
            let mut g = VcfOut::create_staged(sg, *g_bgzf)?;
            let mut ghdr = String::with_capacity(4096);
            write_longread_vcf_header(
                &mut ghdr,
                cfg.preset,
                engine.backend_label(),
                &active_contigs,
                &sample_name,
                true,
            );
            g.write_all(ghdr.as_bytes())?;
            Some(g)
        }
        None => None,
    };
    let emit_gvcf = gvcf_out.is_some();

    // 6. Build worker pools and optionally preload unindexed BAM.
    // Long-read INDEL pileup rendering runs Gotoh alt-haplotype alignment per
    // trimmed read, so allocate the majority of CPU workers to `render_pool`
    // so alt-aligned pileup rendering stays completely hidden behind GPU inference.
    let render_threads = if cfg.threads <= 2 {
        1
    } else {
        (cfg.threads * 3 / 4).max(2)
    };
    let prep_threads = cfg.threads.saturating_sub(render_threads).max(1);
    let prep_pool = rayon::ThreadPoolBuilder::new()
        .num_threads(prep_threads)
        .build()
        .map_err(|e| io::Error::other(e.to_string()))?;
    let render_pool = rayon::ThreadPoolBuilder::new()
        .num_threads(render_threads)
        .build()
        .map_err(|e| io::Error::other(e.to_string()))?;

    let parse_bam_hp = !cfg.phase_reads;
    let phase_reads = cfg.phase_reads;
    let preset = cfg.preset;
    let img_bytes = preset.img_bytes();
    let sm_snp_gq_thresh = preset.sm_snp_gq_threshold();
    let sm_indel_gq_thresh = preset.sm_indel_gq_threshold();

    let inflate_threads = cfg.threads.min(8);
    let mut unindexed_bufs: Option<Vec<LongReadBuf>> = if !bam_has_bai {
        let t_u = Instant::now();
        let bufs = load_all_contigs_unindexed(
            &cfg.bam,
            &active_contigs,
            targets_map.as_ref(),
            inflate_threads,
            parse_bam_hp,
            preset,
        )?;
        eprintln!(
            "[bmb-lr] streamed unindexed BAM {} in {:.2} s",
            cfg.bam.display(),
            t_u.elapsed().as_secs_f64()
        );
        Some(bufs)
    } else {
        None
    };

    let batch = engine.batch_size();
    let mut img_slots = [
        vec![0u8; batch * img_bytes],
        vec![0u8; batch * img_bytes],
    ];
    let mut prob_slots = [vec![0.0f32; batch * 3], vec![0.0f32; batch * 3]];

    let mut total_sites = 0usize;
    let mut total_examples = 0usize;
    let mut total_sm_resolved = 0usize;
    let mut total_cnn_examples = 0usize;
    let mut total_pass = 0usize;
    let mut total_lowqual = 0usize;
    let mut total_refcall = 0usize;
    let mut total_nocall = 0usize;
    let mut total_phase_s = 0.0f64;
    let mut total_infer_s = 0.0f64;

    let fasta_ref = &fasta;
    let targets_ref = targets_map.as_ref();
    let active_ref = &active_contigs;
    let tids_ref = &bam_tids;
    let bam_path = &cfg.bam;
    let only_pass = cfg.only_pass;

    std::thread::scope(|scope| -> io::Result<()> {
        let (tx, rx) = sync_channel::<io::Result<(PreparedLongReadContig, Option<Vec<(u32, u32)>>)>>(1);
        let prep_handle = scope.spawn(move || {
            for (slot, (fasta_cid, name, clen)) in active_ref.iter().enumerate() {
                let t_c = Instant::now();
                let contig_targets = targets_ref.and_then(|m| m.get(name)).cloned();
                let read_res = if let Some(ref mut all_u) = unindexed_bufs {
                    Ok(std::mem::take(&mut all_u[slot]))
                } else {
                    let tid = tids_ref[name];
                    load_contig_long_reads_indexed(
                        bam_path,
                        tid,
                        *clen,
                        contig_targets.as_deref(),
                        inflate_threads,
                        parse_bam_hp,
                        preset,
                    )
                };
                let res = read_res.map(|reads| {
                    let refseq = fasta_ref.contig(*fasta_cid);
                    let (sites, examples, feats, gvcf_counts, hp_table) = prep_pool.install(|| {
                        discover_longread_candidates_for_preset(
                            &reads,
                            refseq,
                            contig_targets.as_deref(),
                            preset,
                            use_small_model,
                            emit_gvcf,
                            phase_reads,
                        )
                    });
                    (
                        PreparedLongReadContig {
                            fasta_cid: *fasta_cid,
                            name: name.clone(),
                            reads,
                            sites,
                            examples,
                            feats,
                            gvcf_counts,
                            hp_table,
                            prep_s: t_c.elapsed().as_secs_f64(),
                        },
                        contig_targets,
                    )
                });
                let is_err = res.is_err();
                if tx.send(res).is_err() || is_err {
                    break;
                }
            }
        });

        for item in rx {
            let (mut pc, contig_targets) = item?;
            let contig_targets_ref = contig_targets.as_deref();
            let refseq = fasta_ref.contig(pc.fasta_cid);
            if pc.examples.is_empty() {
                let n_reads = pc.reads.reads.len();
                if let Some(hp_t) = &pc.hp_table {
                    let hp_pct = if n_reads > 0 {
                        100.0 * hp_t.phased_alignments as f64 / n_reads as f64
                    } else {
                        0.0
                    };
                    total_phase_s += hp_t.phasing_s;
                    eprintln!(
                        "[bmb-lr] {}: reads={} phased_alns={} ({:.1}%) phase={:.2}s sites=0 ex=0 prep={:.2}s",
                        pc.name, n_reads, hp_t.phased_alignments, hp_pct, hp_t.phasing_s, pc.prep_s
                    );
                } else {
                    let hp_tagged = pc.reads.reads.iter().filter(|r| r.hp == 1 || r.hp == 2).count();
                    let hp_pct = if n_reads > 0 {
                        100.0 * hp_tagged as f64 / n_reads as f64
                    } else {
                        0.0
                    };
                    if n_reads > 0 && hp_tagged * 2 < n_reads {
                        eprintln!(
                            "[bmb-lr] WARNING: {}: only {hp_tagged}/{n_reads} reads ({hp_pct:.1}%) carry BAM HP=1/2 tags (--use-bam-hp mode); omit --use-bam-hp to enable native DirectPhasing.",
                            pc.name
                        );
                    }
                    eprintln!(
                        "[bmb-lr] {}: reads={} hp_tagged={} ({:.1}%) sites=0 ex=0 prep={:.2}s",
                        pc.name, n_reads, hp_tagged, hp_pct, pc.prep_s
                    );
                }
                if let Some(gvcf_w) = gvcf_out.as_mut() {
                    write_gvcf_contig(&pc.name, refseq, &pc.gvcf_counts, &[], &mut |chunk| {
                        gvcf_w.write_all(chunk.as_bytes())
                    })?;
                }
                continue;
            }

            let tg0 = Instant::now();
            let n_ex = pc.examples.len();

            // 1. Optional 106-feature haplotype Small Model MLP on GPU
            let hard_idx: Vec<usize> = if engine.has_small_model() {
                let mut sm_probs = vec![0.0f32; n_ex * 3];
                engine
                    .small_model_batch(&pc.feats, n_ex, &mut sm_probs)
                    .map_err(|e| io::Error::other(format!("GPU small model: {e}")))?;
                validate_gpu_probs(&sm_probs, "small model")?;
                pc.feats.clear();
                pc.feats.shrink_to_fit();

                let mut hard = Vec::with_capacity(n_ex / 3);
                for i in 0..n_ex {
                    let p0 = f64::from(sm_probs[3 * i]);
                    let p1 = f64::from(sm_probs[3 * i + 1]);
                    let p2 = f64::from(sm_probs[3 * i + 2]);
                    pc.examples[i].p = [p0, p1, p2];
                    let pmax = p0.max(p1).max(p2).min(1.0 - 1.25e-10);
                    let gq = -10.0 * (1.0 - pmax).log10();
                    let st_i = &pc.sites[pc.examples[i].site_idx];
                    let is_multi = st_i.alts.len() > 1;
                    let thresh = if pc.examples[i].is_snp_only {
                        sm_snp_gq_thresh
                    } else {
                        sm_indel_gq_thresh
                    };
                    // Intentional conservative native policy: route all multiallelic
                    // candidates directly to Inception-v3 (with full alt-aligned diff
                    // channels) for maximum multiallelic INDEL fidelity.
                    let resolved = !is_multi && gq >= thresh;
                    pc.examples[i].resolved_sm = resolved;
                    if !resolved {
                        hard.push(i);
                    }
                }
                hard
            } else {
                pc.feats.clear();
                pc.feats.shrink_to_fit();
                (0..n_ex).collect()
            };

            let n_hard = hard_idx.len();
            let n_sm_resolved = n_ex - n_hard;

            // 2. Double-buffered async 10-channel pileup rendering || Inception-v3 GPU inference
            let n_batches = n_hard.div_ceil(batch);
            let render_into = |base: usize, cur_b: usize, dst: &mut [u8]| {
                let (live, tail) = dst.split_at_mut(cur_b * img_bytes);
                tail.fill(0);
                render_pool.install(|| {
                    live.par_chunks_mut(img_bytes)
                        .enumerate()
                        .for_each(|(bi, img_slice)| {
                            let hi = base + bi;
                            let ex = &pc.examples[hard_idx[hi]];
                            let st = &pc.sites[ex.site_idx];
                            match preset {
                                LongReadPreset::Pacbio => render_pacbio_pileup_image_with_hp(
                                    st,
                                    ex,
                                    refseq,
                                    &pc.reads,
                                    pc.hp_table.as_ref(),
                                    img_slice,
                                ),
                                LongReadPreset::Ont => {
                                    let alt_phases = pc
                                        .hp_table
                                        .as_ref()
                                        .map_or(&[][..], |t| t.alt_phases_for_site(ex.site_idx));
                                    render_ont_pileup_image_with_phasing(
                                        st,
                                        ex,
                                        refseq,
                                        &pc.reads,
                                        pc.hp_table.as_ref(),
                                        alt_phases,
                                        img_slice,
                                    );
                                }
                            }
                        });
                });
            };

            let mut hard_probs = vec![[0.0f64; 3]; n_hard];
            for bi in 0..=n_batches {
                if bi < n_batches {
                    let slot = bi & 1;
                    let base = bi * batch;
                    let count = batch.min(n_hard - base);
                    render_into(base, count, &mut img_slots[slot]);
                    engine
                        .inception_submit(slot, &img_slots[slot])
                        .map_err(|e| io::Error::other(format!("GPU inception submit: {e}")))?;
                }
                if bi == 0 {
                    continue;
                }
                let cur = (bi - 1) & 1;
                let base = (bi - 1) * batch;
                let cur_b = batch.min(n_hard - base);
                engine
                    .inception_sync(cur, &mut prob_slots[cur])
                    .map_err(|e| io::Error::other(format!("GPU inception sync: {e}")))?;
                validate_gpu_probs(&prob_slots[cur][..cur_b * 3], "inception-v3")?;
                for i in 0..cur_b {
                    hard_probs[base + i] = [
                        f64::from(prob_slots[cur][3 * i]),
                        f64::from(prob_slots[cur][3 * i + 1]),
                        f64::from(prob_slots[cur][3 * i + 2]),
                    ];
                }
            }
            for (&ei, &probs) in hard_idx.iter().zip(hard_probs.iter()) {
                pc.examples[ei].p = probs;
            }

            // 3. DeepVariant 1.10.0 germline postprocessing (`MultiallelicMode::Product`)
            let mut out_buf = String::with_capacity(4 << 20);
            let mut emitted_variants: Vec<EmittedVariant> = if emit_gvcf {
                Vec::with_capacity(pc.sites.len())
            } else {
                Vec::new()
            };
            let mut c_pass = 0usize;
            let mut c_lowqual = 0usize;
            let mut c_refcall = 0usize;
            let mut c_nocall = 0usize;

            for st in &pc.sites {
                let k_alts = st.alts.len();
                if k_alts == 1 {
                    let ex = &pc.examples[st.ex_start];
                    let mut best = usize::from(ex.p[1] > ex.p[0]);
                    if ex.p[2] > ex.p[best] {
                        best = 2;
                    }
                    let qual = -10.0 * ex.p[0].max(1.25e-10).log10();
                    let pmax = ex.p[best].min(1.0 - 1.25e-10);
                    let mut gq = (-10.0 * (1.0 - pmax).log10()).round() as i32;
                    let alt_cnt = st.alts[0].stat.cnt;
                    let (gt, filter) = if st.dp == 0 || (st.ref_cnt == 0 && alt_cnt == 0) {
                        gq = 0;
                        ("./.", "NoCall")
                    } else if best == 0 {
                        if gq < 20 && !ex.resolved_sm {
                            ("./.", "NoCall")
                        } else {
                            ("0/0", "RefCall")
                        }
                    } else if qual < LR_QUAL_FILTER {
                        (if best == 1 { "0/1" } else { "1/1" }, "LowQual")
                    } else {
                        (if best == 1 { "0/1" } else { "1/1" }, "PASS")
                    };
                    let mut ref_s = st.ref_seq.clone();
                    let mut alts = vec![st.alts[0].vcf_alt.clone()];
                    simplify_alleles(&mut ref_s, &mut alts);
                    if !simplified_span_overlaps_targets(st.pos, ref_s.len(), contig_targets_ref) {
                        continue;
                    }
                    match filter {
                        "PASS" => c_pass += 1,
                        "LowQual" => c_lowqual += 1,
                        "RefCall" => c_refcall += 1,
                        _ => c_nocall += 1,
                    }
                    let ref_str = std::str::from_utf8(&ref_s).unwrap();
                    let alt0_str = std::str::from_utf8(&alts[0]).unwrap();
                    use std::fmt::Write as _;
                    if !only_pass || filter == "PASS" {
                        let _ = write!(
                            out_buf,
                            "{}\t{}\t.\t{ref_str}\t{alt0_str}\t{qual:.1}\t{filter}\t.\tGT:GQ:DP:AD:VAF:PL\t{gt}:{gq}:{}:{},{alt_cnt}:",
                            pc.name,
                            st.pos + 1,
                            st.dp,
                            st.ref_cnt
                        );
                        write_vaf(&mut out_buf, alt_cnt, st.dp);
                        out_buf.push(':');
                        write_pl_dynamic(&mut out_buf, &ex.p);
                        out_buf.push('\n');
                    }
                    if emit_gvcf {
                        let mut gline = String::with_capacity(128);
                        let _ = write!(
                            gline,
                            "{}\t{}\t.\t{ref_str}\t{alt0_str},<*>\t{qual:.1}\t{filter}\t.\tGT:GQ:DP:AD:VAF:PL\t{gt}:{gq}:{}:{},{alt_cnt},0:",
                            pc.name,
                            st.pos + 1,
                            st.dp,
                            st.ref_cnt
                        );
                        write_vaf(&mut gline, alt_cnt, st.dp);
                        gline.push_str(",0:");
                        write_pl_dynamic(&mut gline, &ex.p);
                        write_gvcf_nonref_pl_tail(&mut gline, 1);
                        gline.push('\n');
                        emitted_variants.push(EmittedVariant {
                            start: st.pos,
                            end: st.pos + ref_s.len() as u32,
                            gvcf_line: gline,
                        });
                    }
                } else {
                    let mut kept = Vec::new();
                    let mut best_alt_i = 0usize;
                    let mut best_alt_q = -1.0f64;
                    for i in 0..k_alts {
                        let q = -10.0 * pc.examples[st.ex_start + i].p[0].max(1.25e-10).log10();
                        if q > best_alt_q {
                            best_alt_q = q;
                            best_alt_i = i;
                        }
                        if q >= LR_QUAL_FILTER {
                            kept.push(i);
                        }
                    }
                    let all_filtered = kept.is_empty();
                    if all_filtered {
                        kept.push(best_alt_i);
                    }
                    let surv: Vec<&Example> = (st.ex_start..st.ex_start + st.ex_count)
                        .map(|e| &pc.examples[e])
                        .filter(|ex| {
                            kept.contains(&ex.a1) && (ex.a2 < 0 || kept.contains(&(ex.a2 as usize)))
                        })
                        .collect();
                    let (gts, gprobs) =
                        fuse_multiallelic_probs(&surv, &kept, MultiallelicMode::Product);
                    let mut best = 0usize;
                    let mut best_p = -1.0f64;
                    for (i, &gp) in gprobs.iter().enumerate() {
                        if gp > best_p {
                            best_p = gp;
                            best = i;
                        }
                    }
                    let qual = -10.0 * gprobs[0].max(1.25e-10).log10();
                    let pmax = gprobs[best].min(1.0 - 1.25e-10);
                    let mut gq = (-10.0 * (1.0 - pmax).log10()).round() as i32;
                    let ad_sum: u32 = u32::from(st.ref_cnt)
                        + kept
                            .iter()
                            .map(|&idx| u32::from(st.alts[idx].stat.cnt))
                            .sum::<u32>();
                    let (is_nocall, filter) = if st.dp == 0 || ad_sum == 0 {
                        gq = 0;
                        (true, "NoCall")
                    } else if gts[best] == (0, 0) {
                        if gq < 20 {
                            (true, "NoCall")
                        } else {
                            (false, "RefCall")
                        }
                    } else if qual < LR_QUAL_FILTER {
                        (false, "LowQual")
                    } else {
                        (false, "PASS")
                    };
                    let mut ref_s = st.ref_seq.clone();
                    let mut alts: Vec<Vec<u8>> =
                        kept.iter().map(|&idx| st.alts[idx].vcf_alt.clone()).collect();
                    simplify_alleles(&mut ref_s, &mut alts);
                    if !simplified_span_overlaps_targets(st.pos, ref_s.len(), contig_targets_ref) {
                        continue;
                    }
                    match filter {
                        "PASS" => c_pass += 1,
                        "LowQual" => c_lowqual += 1,
                        "RefCall" => c_refcall += 1,
                        _ => c_nocall += 1,
                    }
                    let ref_str = std::str::from_utf8(&ref_s).unwrap();
                    use std::fmt::Write as _;
                    let (g1, g2) = gts[best];
                    if !only_pass || filter == "PASS" {
                        let _ = write!(out_buf, "{}\t{}\t.\t{ref_str}\t", pc.name, st.pos + 1);
                        for (i, a) in alts.iter().enumerate() {
                            if i > 0 {
                                out_buf.push(',');
                            }
                            out_buf.push_str(std::str::from_utf8(a).unwrap());
                        }
                        if is_nocall {
                            let _ = write!(
                                out_buf,
                                "\t{qual:.1}\t{filter}\t.\tGT:GQ:DP:AD:VAF:PL\t./.:{gq}:{}:{}",
                                st.dp, st.ref_cnt
                            );
                        } else {
                            let _ = write!(
                                out_buf,
                                "\t{qual:.1}\t{filter}\t.\tGT:GQ:DP:AD:VAF:PL\t{g1}/{g2}:{gq}:{}:{}",
                                st.dp, st.ref_cnt
                            );
                        }
                        for &idx in &kept {
                            let _ = write!(out_buf, ",{}", st.alts[idx].stat.cnt);
                        }
                        out_buf.push(':');
                        for (i, &idx) in kept.iter().enumerate() {
                            if i > 0 {
                                out_buf.push(',');
                            }
                            write_vaf(&mut out_buf, st.alts[idx].stat.cnt, st.dp);
                        }
                        out_buf.push(':');
                        write_pl_dynamic(&mut out_buf, &gprobs);
                        out_buf.push('\n');
                    }
                    if emit_gvcf {
                        let mut gline = String::with_capacity(192);
                        let _ = write!(gline, "{}\t{}\t.\t{ref_str}\t", pc.name, st.pos + 1);
                        for (i, a) in alts.iter().enumerate() {
                            if i > 0 {
                                gline.push(',');
                            }
                            gline.push_str(std::str::from_utf8(a).unwrap());
                        }
                        if is_nocall {
                            let _ = write!(
                                gline,
                                ",<*>\t{qual:.1}\t{filter}\t.\tGT:GQ:DP:AD:VAF:PL\t./.:{gq}:{}:{}",
                                st.dp, st.ref_cnt
                            );
                        } else {
                            let _ = write!(
                                gline,
                                ",<*>\t{qual:.1}\t{filter}\t.\tGT:GQ:DP:AD:VAF:PL\t{g1}/{g2}:{gq}:{}:{}",
                                st.dp, st.ref_cnt
                            );
                        }
                        for &idx in &kept {
                            let _ = write!(gline, ",{}", st.alts[idx].stat.cnt);
                        }
                        gline.push_str(",0:");
                        for &idx in &kept {
                            write_vaf(&mut gline, st.alts[idx].stat.cnt, st.dp);
                            gline.push(',');
                        }
                        gline.push_str("0:");
                        write_pl_dynamic(&mut gline, &gprobs);
                        write_gvcf_nonref_pl_tail(&mut gline, kept.len());
                        gline.push('\n');
                        emitted_variants.push(EmittedVariant {
                            start: st.pos,
                            end: st.pos + ref_s.len() as u32,
                            gvcf_line: gline,
                        });
                    }
                }
            }

            if !out_buf.is_empty() {
                vcf.write_all(out_buf.as_bytes())?;
            }
            if let Some(gvcf_w) = gvcf_out.as_mut() {
                write_gvcf_contig(
                    &pc.name,
                    refseq,
                    &pc.gvcf_counts,
                    &emitted_variants,
                    &mut |chunk| gvcf_w.write_all(chunk.as_bytes()),
                )?;
            }

            let infer_s = tg0.elapsed().as_secs_f64();
            let n_reads = pc.reads.reads.len();
            let sm_pct = if n_ex > 0 {
                100.0 * n_sm_resolved as f64 / n_ex as f64
            } else {
                0.0
            };
            let img_per_s = if infer_s > 0.0 {
                n_hard as f64 / infer_s
            } else {
                0.0
            };
            if let Some(hp_t) = &pc.hp_table {
                let hp_pct = if n_reads > 0 {
                    100.0 * hp_t.phased_alignments as f64 / n_reads as f64
                } else {
                    0.0
                };
                total_phase_s += hp_t.phasing_s;
                eprintln!(
                    "[bmb-lr] {}: reads={} phased_alns={} ({:.1}%) phase={:.2}s sites={} ex={} sm_resolved={} ({:.1}%) cnn={} ({:.0} img/s) PASS={} LowQual={} RefCall={} NoCall={} prep={:.2}s call={:.2}s",
                    pc.name,
                    n_reads,
                    hp_t.phased_alignments,
                    hp_pct,
                    hp_t.phasing_s,
                    pc.sites.len(),
                    n_ex,
                    n_sm_resolved,
                    sm_pct,
                    n_hard,
                    img_per_s,
                    c_pass,
                    c_lowqual,
                    c_refcall,
                    c_nocall,
                    pc.prep_s,
                    infer_s
                );
            } else {
                let hp_tagged = pc.reads.reads.iter().filter(|r| r.hp == 1 || r.hp == 2).count();
                let hp_pct = if n_reads > 0 {
                    100.0 * hp_tagged as f64 / n_reads as f64
                } else {
                    0.0
                };
                if n_reads > 0 && hp_tagged * 2 < n_reads {
                    eprintln!(
                        "[bmb-lr] WARNING: {}: only {hp_tagged}/{n_reads} reads ({hp_pct:.1}%) carry BAM HP=1/2 tags (--use-bam-hp mode); omit --use-bam-hp to enable native DirectPhasing.",
                        pc.name
                    );
                }
                eprintln!(
                    "[bmb-lr] {}: reads={} hp_tagged={} ({:.1}%) sites={} ex={} sm_resolved={} ({:.1}%) cnn={} ({:.0} img/s) PASS={} LowQual={} RefCall={} NoCall={} prep={:.2}s call={:.2}s",
                    pc.name,
                    n_reads,
                    hp_tagged,
                    hp_pct,
                    pc.sites.len(),
                    n_ex,
                    n_sm_resolved,
                    sm_pct,
                    n_hard,
                    img_per_s,
                    c_pass,
                    c_lowqual,
                    c_refcall,
                    c_nocall,
                    pc.prep_s,
                    infer_s
                );
            }

            total_sites += pc.sites.len();
            total_examples += n_ex;
            total_sm_resolved += n_sm_resolved;
            total_cnn_examples += n_hard;
            total_pass += c_pass;
            total_lowqual += c_lowqual;
            total_refcall += c_refcall;
            total_nocall += c_nocall;
            total_infer_s += infer_s;
        }

        if prep_handle.join().is_err() {
            return Err(io::Error::other("long-read contig prep worker panicked"));
        }
        Ok(())
    })?;

    // 7. Finalize BGZF streams, write TBI index(es), and publish transactionally.
    vcf.finish()?;
    if let Some(g) = gvcf_out {
        g.finish()?;
    }

    let out_tbi = PathBuf::from(format!("{}.tbi", cfg.out_vcf.display()));
    let mut publish_pairs: Vec<(PathBuf, PathBuf)> = Vec::with_capacity(4);
    publish_pairs.push((stage_vcf.clone(), cfg.out_vcf.clone()));
    if is_bgzf {
        write_tbi_htsjdk_vcf(&stage_vcf, &stage_tbi)?;
        publish_pairs.push((stage_tbi.clone(), out_tbi));
    }
    if let Some((gvcf_path, g_bgzf, sg, st)) = gvcf_stage {
        publish_pairs.push((sg.clone(), gvcf_path.to_path_buf()));
        if g_bgzf {
            write_tbi_htsjdk_vcf(&sg, &st)?;
            let out_gtbi = PathBuf::from(format!("{}.tbi", gvcf_path.display()));
            publish_pairs.push((st.clone(), out_gtbi));
        }
    }
    let pair_refs: Vec<(&Path, &Path)> = publish_pairs
        .iter()
        .map(|(s, d)| (s.as_path(), d.as_path()))
        .collect();
    publish_staged_files(&pair_refs)?;

    let total_wall_s = t0.elapsed().as_secs_f64();
    let sm_pct = if total_examples > 0 {
        100.0 * total_sm_resolved as f64 / total_examples as f64
    } else {
        0.0
    };
    let cnn_img_s = if total_infer_s > 0.0 {
        total_cnn_examples as f64 / total_infer_s
    } else {
        0.0
    };
    eprintln!(
        "[bmb-lr] DONE ({}): wall={:.2}s phase={:.2}s infer={:.2}s sites={} ex={} sm_resolved={} ({:.1}%) cnn={} ({:.0} img/s) PASS={} LowQual={} RefCall={} NoCall={} -> {}",
        cfg.preset.label(),
        total_wall_s,
        total_phase_s,
        total_infer_s,
        total_sites,
        total_examples,
        total_sm_resolved,
        sm_pct,
        total_cnn_examples,
        cnn_img_s,
        total_pass,
        total_lowqual,
        total_refcall,
        total_nocall,
        cfg.out_vcf.display()
    );

    Ok(LongReadReport {
        total_sites,
        total_examples,
        total_sm_resolved,
        total_cnn_examples,
        total_pass,
        total_lowqual,
        total_refcall,
        total_nocall,
        total_wall_s,
        phasing_wall_s: total_phase_s,
        inference_wall_s: total_infer_s,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use bmb_io::bam::Reference;

    fn pack_4bit(seq: &[u8]) -> Vec<u8> {
        let enc = |b: u8| -> u8 {
            match b.to_ascii_uppercase() {
                b'A' => 1,
                b'C' => 2,
                b'G' => 4,
                b'T' => 8,
                _ => 15,
            }
        };
        let mut out = vec![0u8; seq.len().div_ceil(2)];
        for (i, &b) in seq.iter().enumerate() {
            let code = enc(b);
            if (i & 1) == 0 {
                out[i >> 1] |= code << 4;
            } else {
                out[i >> 1] |= code;
            }
        }
        out
    }

    #[allow(clippy::too_many_arguments)]
    fn push_synthetic_read(
        buf: &mut LongReadBuf,
        qname: &[u8],
        pos: u32,
        seq: &[u8],
        quals: &[u8],
        cigar: &[u32],
        mq: u8,
        is_rev: u8,
        is_supp: u8,
        hp: u8,
    ) {
        let packed = pack_4bit(seq);
        let seq_off = buf.seq_pool.len() as u64;
        let qual_off = buf.qual_pool.len() as u64;
        let cig_off = buf.cig_pool.len() as u64;
        buf.seq_pool.extend_from_slice(&packed);
        buf.qual_pool.extend_from_slice(quals);
        buf.cig_pool.extend_from_slice(cigar);
        buf.names.push(qname, 0);
        let ref_span: u32 = cigar
            .iter()
            .filter(|&&c| matches!(c & 0xF, 0 | 2 | 4))
            .map(|&c| c >> 4)
            .sum();
        buf.reads.push(LongRead {
            seq_off,
            qual_off,
            cig_off,
            pos,
            end_pos: pos + ref_span,
            seq_len: seq.len() as u32,
            n_cig: cigar.len() as u32,
            mq,
            is_rev,
            is_supp,
            hp,
        });
    }

    #[test]
    fn extract_hp_tag_parses_all_bam_integer_types_and_last_wins() {
        // Empty aux -> 0
        assert_eq!(extract_hp_tag_from_aux(&[]), 0);

        // RG:Z:sample + HP:C:1
        let mut aux = Vec::new();
        aux.extend_from_slice(b"RGZsample\0");
        aux.extend_from_slice(&[b'H', b'P', b'C', 1]);
        assert_eq!(extract_hp_tag_from_aux(&aux), 1);

        // HP:i:2 (int32 LE)
        let mut aux_i32 = Vec::new();
        aux_i32.extend_from_slice(b"HPi");
        aux_i32.extend_from_slice(&2i32.to_le_bytes());
        assert_eq!(extract_hp_tag_from_aux(&aux_i32), 2);

        // HP:s:2 (int16 LE) after HP:c:1 -> last wins (2)
        let mut aux_dup = Vec::new();
        aux_dup.extend_from_slice(&[b'H', b'P', b'c', 1]);
        aux_dup.extend_from_slice(b"HPs");
        aux_dup.extend_from_slice(&2i16.to_le_bytes());
        assert_eq!(extract_hp_tag_from_aux(&aux_dup), 2);

        // Negative or unsupported HP values clamp/fall back to 0
        let mut aux_neg = Vec::new();
        aux_neg.extend_from_slice(b"HPi");
        aux_neg.extend_from_slice(&(-1i32).to_le_bytes());
        assert_eq!(extract_hp_tag_from_aux(&aux_neg), 0);

        // Skip B-array tag before HP:I:1
        let mut aux_arr = Vec::new();
        aux_arr.extend_from_slice(b"mmBC");
        aux_arr.extend_from_slice(&2u32.to_le_bytes());
        aux_arr.extend_from_slice(&[10, 20]);
        aux_arr.extend_from_slice(b"HPI");
        aux_arr.extend_from_slice(&1u32.to_le_bytes());
        assert_eq!(extract_hp_tag_from_aux(&aux_arr), 1);
    }

    #[test]
    fn pacbio_indel_thresholds_distinguish_small_and_large_indels() {
        assert!((pacbio_indel_min_fraction(1) - 0.12).abs() < 1e-12);
        assert!((pacbio_indel_min_fraction(2) - 0.05).abs() < 1e-12);
        assert!((pacbio_indel_min_fraction(50) - 0.05).abs() < 1e-12);

        // Build 20 reads over a 200 bp reference:
        // - 2 reads carry a 1 bp insertion (VAF = 2/20 = 0.10 < 0.12 -> REJECTED)
        // - 2 reads carry a 3 bp insertion (VAF = 2/20 = 0.10 >= 0.05 -> ACCEPTED)
        let refseq = vec![b'A'; 200];
        let mut buf = LongReadBuf::default();
        for i in 0..16 {
            push_synthetic_read(
                &mut buf,
                format!("ref_{i}").as_bytes(),
                10,
                &[b'A'; 180],
                &[80u8; 180],
                &[180 << 4],
                60,
                0,
                0,
                1,
            );
        }
        // 2 reads with 1 bp insertion at anchor pos 60 (rp = 61)
        for i in 0..2 {
            let mut seq = vec![b'A'; 181];
            seq[51] = b'C';
            push_synthetic_read(
                &mut buf,
                format!("ins1_{i}").as_bytes(),
                10,
                &seq,
                &[80u8; 181],
                &[51 << 4, (1 << 4) | 1, 129 << 4],
                60,
                0,
                0,
                2,
            );
        }
        // 2 reads with 3 bp insertion at anchor pos 120 (rp = 121)
        for i in 0..2 {
            let mut seq = vec![b'A'; 183];
            seq[111] = b'G';
            seq[112] = b'T';
            seq[113] = b'C';
            push_synthetic_read(
                &mut buf,
                format!("ins3_{i}").as_bytes(),
                10,
                &seq,
                &[80u8; 183],
                &[111 << 4, (3 << 4) | 1, 69 << 4],
                60,
                0,
                0,
                2,
            );
        }
        finalize_long_read_buf(&mut buf);

        let (sites, _, _, _) = discover_longread_candidates(&buf, &refseq, None, true, false);
        assert_eq!(sites.len(), 1);
        assert_eq!(sites[0].pos, 120);
        assert_eq!(sites[0].alts[0].kind, 1);
        assert_eq!(sites[0].alts[0].indel_len, 3);
    }

    #[test]
    fn small_model_106_features_preserve_uncapped_bq_and_unfiltered_total_depth() {
        let mut refseq = vec![b'A'; 300];
        refseq[150] = b'C';
        let mut buf = LongReadBuf::default();
        // 4 HP=1 REF reads with BQ=93 (uncapped!)
        for i in 0..4 {
            let seq = refseq[50..250].to_vec();
            push_synthetic_read(
                &mut buf,
                format!("r_hp1_{i}").as_bytes(),
                50,
                &seq,
                &[93u8; 200],
                &[200 << 4],
                60,
                0,
                0,
                1,
            );
        }
        // 4 HP=2 ALT ('T') reads with BQ=90
        for i in 0..4 {
            let mut seq = refseq[50..250].to_vec();
            seq[100] = b'T';
            push_synthetic_read(
                &mut buf,
                format!("a_hp2_{i}").as_bytes(),
                50,
                &seq,
                &[90u8; 200],
                &[200 << 4],
                50,
                1,
                0,
                2,
            );
        }
        // 2 HP=0 REF reads with BQ=80
        for i in 0..2 {
            let seq = refseq[50..250].to_vec();
            push_synthetic_read(
                &mut buf,
                format!("r_hp0_{i}").as_bytes(),
                50,
                &seq,
                &[80u8; 200],
                &[200 << 4],
                40,
                0,
                0,
                0,
            );
        }
        finalize_long_read_buf(&mut buf);

        let (sites, examples, feats, _) =
            discover_longread_candidates(&buf, &refseq, None, true, false);
        assert_eq!(sites.len(), 1);
        assert_eq!(examples.len(), 1);
        assert_eq!(feats.len(), LR_SM_FEATS);

        // All reads block (0..12): 6 REF, 4 ALT, alt_idx_dp=10, total_dp=10
        assert_eq!(feats[0], 6.0);
        assert_eq!(feats[1], 4.0);
        assert_eq!(feats[2], 10.0);
        assert_eq!(feats[3], 10.0);
        assert_eq!(feats[4], 40.0); // 100*4/10
        assert_eq!(feats[5], 40.0);
        assert_eq!(feats[8], ((4 * 93 + 2 * 80) / 6) as f32); // uncapped ref BQ = 88!
        assert_eq!(feats[9], 90.0); // uncapped alt BQ = 90!
        assert_eq!(feats[11], 100.0); // alt rev ratio = 100%

        // Variant features (12..19): is_snp=1
        assert_eq!(feats[12], 1.0);
        assert_eq!(feats[13], 0.0);
        assert_eq!(feats[14], 0.0);

        // HP_0 block (70..82): 2 REF, 0 ALT, alt_idx_dp=2, UNFILTERED total_dp=10
        assert_eq!(feats[70], 2.0);
        assert_eq!(feats[71], 0.0);
        assert_eq!(feats[72], 2.0);
        assert_eq!(feats[73], 10.0);
        assert_eq!(feats[78], 80.0);

        // HP_1 block (82..94): 4 REF, 0 ALT, alt_idx_dp=4, UNFILTERED total_dp=10, ref_bq=93
        assert_eq!(feats[82], 4.0);
        assert_eq!(feats[83], 0.0);
        assert_eq!(feats[84], 4.0);
        assert_eq!(feats[85], 10.0);
        assert_eq!(feats[90], 93.0);

        // HP_2 block (94..106): 0 REF, 4 ALT, alt_idx_dp=4, UNFILTERED total_dp=10,
        // vaf=100*4/10=40, alt_idx_vaf=100*4/4=100, alt_bq=90
        assert_eq!(feats[94], 0.0);
        assert_eq!(feats[95], 4.0);
        assert_eq!(feats[96], 4.0);
        assert_eq!(feats[97], 10.0);
        assert_eq!(feats[98], 40.0);
        assert_eq!(feats[99], 100.0);
        assert_eq!(feats[103], 90.0);
    }

    #[test]
    fn pileup_renders_hp_supplementary_sort_order_and_alt_diff_channels() {
        // 400 bp diverse reference so Gotoh alignment has an unambiguous match
        let bases = *b"ACGT";
        let refseq: Vec<u8> = (0..400).map(|i| bases[(i * 7 + i / 5) & 3]).collect();

        // Site at pos 200: 4 bp insertion "ACGT"
        let mut buf = LongReadBuf::default();
        // HP=2 primary read carrying REF (should sort AFTER HP=0 and HP=1)
        push_synthetic_read(
            &mut buf,
            b"read_hp2",
            50,
            &refseq[50..350],
            &vec![50u8; 300],
            &[300 << 4],
            60,
            0,
            0,
            2,
        );
        // HP=0 supplementary read carrying the 4 bp insertion (should sort FIRST!)
        let mut ins_seq = Vec::with_capacity(304);
        ins_seq.extend_from_slice(&refseq[50..201]);
        ins_seq.extend_from_slice(b"ACGT");
        ins_seq.extend_from_slice(&refseq[201..350]);
        push_synthetic_read(
            &mut buf,
            b"read_hp0_supp",
            50,
            &ins_seq,
            &vec![50u8; 304],
            &[151 << 4, (4 << 4) | 1, 149 << 4],
            60,
            1,
            1,
            0,
        );
        // HP=1 primary read carrying the 4 bp insertion (should sort SECOND!)
        push_synthetic_read(
            &mut buf,
            b"read_hp1",
            50,
            &ins_seq,
            &vec![50u8; 304],
            &[151 << 4, (4 << 4) | 1, 149 << 4],
            60,
            0,
            0,
            1,
        );
        finalize_long_read_buf(&mut buf);

        let (sites, examples, _, _) =
            discover_longread_candidates(&buf, &refseq, None, false, false);
        assert_eq!(sites.len(), 1);
        assert_eq!(examples.len(), 1);

        let mut img = vec![0u8; LR_IMG_BYTES];
        render_pacbio_pileup_image(&sites[0], &examples[0], &refseq, &buf, &mut img);

        let px = |r: usize, c: usize, ch: usize| img[(r * LR_IMG_W + c) * LR_IMG_C + ch];

        // Reference band (row 0, col 73): HP=0, SUPP=0 (upstream FillRefBase), ALT1_DIFF=50, ALT2_DIFF=50
        assert_eq!(px(0, LR_HALF, 5), 50);
        assert_eq!(px(0, LR_HALF, 6), 0);
        assert_eq!(px(0, LR_HALF, 7), 0);
        assert_eq!(px(0, LR_HALF, 8), 50);
        assert_eq!(px(0, LR_HALF, 9), 50);

        // Row 5 = HP=0 supplementary read carrying alt1:
        assert_eq!(px(5, LR_HALF, 6), 0); // HP=0
        assert_eq!(px(5, LR_HALF, 7), 254); // supplementary
        assert_eq!(px(5, LR_HALF, 4), 254); // supports alt
        assert_eq!(px(5, LR_HALF, 5), 254); // differs from ref (INS anchor)
        // Against alt1 haplotype, the INS read matches cleanly (50, not 254)!
        assert_eq!(px(5, LR_HALF, 8), 50);
        // Biallelic: channel 9 duplicates channel 8
        assert_eq!(px(5, LR_HALF, 9), px(5, LR_HALF, 8));

        // Row 6 = HP=1 primary read carrying alt1:
        assert_eq!(px(6, LR_HALF, 6), 127); // HP=1
        assert_eq!(px(6, LR_HALF, 7), 152); // primary
        assert_eq!(px(6, LR_HALF, 8), 50); // matches alt1 haplotype

        // Row 7 = HP=2 primary read carrying REF:
        assert_eq!(px(7, LR_HALF, 6), 254); // HP=2
        assert_eq!(px(7, LR_HALF, 7), 152); // primary
        assert_eq!(px(7, LR_HALF, 4), 152); // does not support alt
        assert_eq!(px(7, LR_HALF, 5), 50); // matches ref
        // Against alt1 haplotype, REF read has a 4 bp deletion -> bright 254 pixel near col 73!
        let has_diff_near_center = (LR_HALF - 6..=LR_HALF + 6).any(|c| px(7, c, 8) == 254);
        assert!(has_diff_near_center);
        assert_eq!(px(7, LR_HALF, 9), px(7, LR_HALF, 8));
    }

    #[test]
    fn multiallelic_pair_example_renders_distinct_alt1_and_alt2_diff_channels() {
        let bases = *b"ACGT";
        let refseq: Vec<u8> = (0..400).map(|i| bases[(i * 7 + i / 5) & 3]).collect();

        // Site at pos 200 with TWO distinct insertions: "ACGT" (alt1) and "TTTT" (alt2)
        let mut buf = LongReadBuf::default();
        let make_ins = |ins: &[u8]| {
            let mut seq = Vec::with_capacity(304);
            seq.extend_from_slice(&refseq[50..201]);
            seq.extend_from_slice(ins);
            seq.extend_from_slice(&refseq[201..350]);
            seq
        };
        let seq_a1 = make_ins(b"ACGT");
        let seq_a2 = make_ins(b"TTTT");
        for i in 0..2 {
            push_synthetic_read(
                &mut buf,
                format!("a1_{i}").as_bytes(),
                50,
                &seq_a1,
                &[60u8; 304],
                &[151 << 4, (4 << 4) | 1, 149 << 4],
                60,
                0,
                0,
                1,
            );
            push_synthetic_read(
                &mut buf,
                format!("a2_{i}").as_bytes(),
                50,
                &seq_a2,
                &[60u8; 304],
                &[151 << 4, (4 << 4) | 1, 149 << 4],
                60,
                0,
                0,
                2,
            );
        }
        finalize_long_read_buf(&mut buf);

        let (sites, examples, _, _) =
            discover_longread_candidates(&buf, &refseq, None, false, false);
        assert_eq!(sites.len(), 1);
        assert_eq!(sites[0].alts.len(), 2);
        // Example 2 is the pair example (a1=0, a2=1)
        let pair_ex = examples.iter().find(|e| e.a2 >= 0).expect("pair example");

        let mut img = vec![0u8; LR_IMG_BYTES];
        render_pacbio_pileup_image(&sites[0], pair_ex, &refseq, &buf, &mut img);

        let px = |r: usize, c: usize, ch: usize| img[(r * LR_IMG_W + c) * LR_IMG_C + ch];
        // Rows 5..7 are HP=1 (alt1 "ACGT"): match ch8 cleanly (all 50 around center), differ on ch9 (254)
        assert!((LR_HALF..=LR_HALF + 4).all(|c| px(5, c, 8) == 50));
        assert!((LR_HALF..=LR_HALF + 4).any(|c| px(5, c, 9) == 254));
        // Rows 7..9 are HP=2 (alt2 "TTTT"): differ on ch8 (254), match ch9 cleanly (all 50 around center)
        assert!((LR_HALF..=LR_HALF + 4).any(|c| px(7, c, 8) == 254));
        assert!((LR_HALF..=LR_HALF + 4).all(|c| px(7, c, 9) == 50));
    }

    #[test]
    fn snp_pileup_keeps_alt_diff_channels_zero_and_pads_contig_edge_with_n() {
        let mut refseq = vec![b'A'; 200];
        refseq[10] = b'C'; // near contig start (col 73 -> img_start = -63)
        let mut buf = LongReadBuf::default();
        for i in 0..4 {
            let mut seq = refseq[0..150].to_vec();
            if i < 2 {
                seq[10] = b'G';
            }
            push_synthetic_read(
                &mut buf,
                format!("r{i}").as_bytes(),
                0,
                &seq,
                &[60u8; 150],
                &[150 << 4],
                60,
                0,
                0,
                1,
            );
        }
        finalize_long_read_buf(&mut buf);

        let (sites, examples, _, _) =
            discover_longread_candidates(&buf, &refseq, None, false, false);
        assert_eq!(sites.len(), 1);
        assert_eq!(sites[0].pos, 10);

        let mut img = vec![0u8; LR_IMG_BYTES];
        render_pacbio_pileup_image(&sites[0], &examples[0], &refseq, &buf, &mut img);

        // Contig edge col 0 (gp = -63 < 0) is 'N'-padded in ref band:
        // ch0=0, ch1=254, ch2=254, ch3=70, ch4=152, ch5=50, ch6=0, ch7=0
        assert_eq!(img[0], 0);
        assert_eq!(img[1], 254);
        assert_eq!(img[5], 50);
        // SNP site: channels 8 and 9 are strictly 0 across the entire tensor
        for px in img.as_chunks::<LR_IMG_C>().0 {
            assert_eq!(px[8], 0);
            assert_eq!(px[9], 0);
        }
    }

    #[test]
    fn long_read_cigar_slicing_handles_20kbp_reads() {
        let mut buf = LongReadBuf::default();
        let seq = vec![b'A'; 20_000];
        let quals = vec![75u8; 20_000];
        // 20 kbp read starting at pos 1000, spanning [1000, 21000)
        push_synthetic_read(
            &mut buf,
            b"hifi_20k",
            1000,
            &seq,
            &quals,
            &[20_000 << 4],
            60,
            0,
            0,
            1,
        );
        finalize_long_read_buf(&mut buf);

        let rd = &buf.reads[0];
        assert_eq!(rd.seq_len, 20_000);
        let tr = trim_read_to_region(
            0,
            rd,
            rd.hp,
            buf.seq_slice(rd),
            buf.qual_slice(rd),
            buf.cig_slice(rd),
            10_000,
            10_147,
            false,
            0,
        )
        .expect("trimmed slice");
        assert_eq!(tr.orig_pos, 1000);
        assert_eq!(tr.trim_pos, 10_000);
        assert_eq!(tr.seq.len(), 147);
        assert_eq!(tr.qual.len(), 147);
        assert_eq!(tr.cigar, vec![147 << 4]);
    }

    #[test]
    fn config_and_header_validation_rejects_invalid_inputs() {
        let base = LongReadConfig {
            bam: PathBuf::from("in.bam"),
            ref_fasta: PathBuf::from("ref.fa"),
            out_vcf: PathBuf::from("out.vcf.gz"),
            out_gvcf: None,
            targets: None,
            preset: LongReadPreset::Pacbio,
            model_dir: None,
            sample: Some("HG002".to_owned()),
            threads: 4,
            batch_size: 64,
            no_small_model: false,
            phase_reads: true,
            only_pass: false,
        };
        assert!(validate_longread_config(&base).is_ok());

        let mut bad_threads = base.clone();
        bad_threads.threads = 0;
        assert!(validate_longread_config(&bad_threads).is_err());

        let mut bad_batch = base.clone();
        bad_batch.batch_size = 12;
        assert!(validate_longread_config(&bad_batch).is_err());

        let mut bad_sample = base.clone();
        bad_sample.sample = Some("HG 002".to_owned());
        assert!(validate_longread_config(&bad_sample).is_err());

        let mut same_gvcf = base.clone();
        same_gvcf.out_gvcf = Some(PathBuf::from("out.vcf.gz"));
        assert!(validate_longread_config(&same_gvcf).is_err());

        // Header validation: duplicate FASTA, duplicate BAM, length mismatch, >2^29, empty intersection
        let mk_hdr = |refs: Vec<(&str, u32)>| Header {
            text: Vec::new(),
            refs: refs
                .into_iter()
                .map(|(n, l)| Reference {
                    name: n.as_bytes().to_vec(),
                    len: l,
                })
                .collect(),
        };
        let hdr_ok = mk_hdr(vec![("chr20", 1000)]);
        assert!(validate_and_select_contigs(&[("chr20", 1000), ("chr20", 1000)], &hdr_ok, None).is_err());
        let hdr_dup = mk_hdr(vec![("chr20", 1000), ("chr20", 1000)]);
        assert!(validate_and_select_contigs(&[("chr20", 1000)], &hdr_dup, None).is_err());
        assert!(validate_and_select_contigs(&[("chr20", 999)], &hdr_ok, None).is_err());
        let hdr_big = mk_hdr(vec![("chr20", BAI_MAX_COORD + 1)]);
        assert!(validate_and_select_contigs(&[("chr20", u64::from(BAI_MAX_COORD + 1))], &hdr_big, None).is_err());
        let mut tmap = HashMap::new();
        tmap.insert("chr1".to_owned(), vec![(0, 100)]);
        assert!(validate_and_select_contigs(&[("chr20", 1000)], &hdr_ok, Some(&tmap)).is_err());
    }

    #[test]
    fn write_pl_dynamic_handles_more_than_45_genotypes() {
        let probs = vec![1.0 / 66.0; 66];
        let mut s = String::new();
        write_pl_dynamic(&mut s, &probs);
        assert_eq!(s.split(',').count(), 66);
    }

    #[test]
    fn pacbio_model_snapshot_enforces_sha256_and_supports_no_small_model() {
        let dir = std::env::temp_dir().join(format!("bmb_lr_model_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join(LR_PACBIO_INC_FILE), b"inc_dummy").unwrap();
        fs::write(dir.join(LR_PACBIO_SM_FILE), b"sm_dummy").unwrap();
        fs::write(dir.join(LR_PACBIO_SCHED_FILE), b"CONV 1 0 0 2 2 0\n").unwrap();

        let err = LongReadModelPaths::resolve_with_policy(
            LongReadPreset::Pacbio,
            Some(&dir),
            true,
            false,
        )
        .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);

        let ok = LongReadModelPaths::resolve_with_policy(
            LongReadPreset::Pacbio,
            Some(&dir),
            false,
            true,
        )
        .unwrap();
        assert!(ok.sm_weights.is_none());

        let snap_parent = dir.join("stage");
        // Strict SHA-256 verification (allow_custom = false) rejects tampered bytes
        // and cleans up its private staging directory.
        let strict_err =
            VerifiedLongReadModelSnapshot::create_with_policy(&ok, &snap_parent, false)
                .unwrap_err();
        assert_eq!(strict_err.kind(), io::ErrorKind::InvalidData);
        assert!(fs::read_dir(&snap_parent).unwrap().next().is_none());

        let snap = VerifiedLongReadModelSnapshot::create_with_policy(&ok, &snap_parent, true)
            .unwrap();
        let snap_dir = snap.dir.clone();
        assert!(snap.paths.inc_weights.exists());
        assert!(snap.paths.sm_weights.is_none());
        drop(snap);
        assert!(!snap_dir.exists());

        assert!(LongReadPreset::Pacbio.model_spec(true).validate(true).is_ok());
        assert!(LongReadPreset::Pacbio.model_spec(false).validate(false).is_ok());
        let _ = fs::remove_dir_all(&dir);
    }

    #[allow(clippy::too_many_arguments)]
    fn make_raw_bam_record_with_aux(
        qname: &[u8],
        pos: i32,
        flag: u16,
        mq: u8,
        cigar: &[u32],
        seq: &[u8],
        quals: &[u8],
        aux: &[u8],
    ) -> Vec<u8> {
        assert_eq!(seq.len(), quals.len());
        let l_read_name = (qname.len() + 1) as u8;
        let packed = pack_4bit(seq);
        let mut raw = Vec::with_capacity(
            32 + usize::from(l_read_name) + 4 * cigar.len() + packed.len() + quals.len() + aux.len(),
        );
        raw.extend_from_slice(&0i32.to_le_bytes()); // refID = 0
        raw.extend_from_slice(&pos.to_le_bytes());
        raw.push(l_read_name);
        raw.push(mq);
        raw.extend_from_slice(&4680u16.to_le_bytes()); // bin (ignored on read)
        raw.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
        raw.extend_from_slice(&flag.to_le_bytes());
        raw.extend_from_slice(&(seq.len() as u32).to_le_bytes());
        raw.extend_from_slice(&(-1i32).to_le_bytes()); // next_refID
        raw.extend_from_slice(&(-1i32).to_le_bytes()); // next_pos
        raw.extend_from_slice(&0i32.to_le_bytes()); // tlen
        raw.extend_from_slice(qname);
        raw.push(0);
        for &cw in cigar {
            raw.extend_from_slice(&cw.to_le_bytes());
        }
        raw.extend_from_slice(&packed);
        raw.extend_from_slice(quals);
        raw.extend_from_slice(aux);
        raw
    }

    #[test]
    fn bam_cg_long_cigar_placeholder_loads_gt_65535_ops_indexed_and_unindexed() {
        let dir = std::env::temp_dir().join(format!("bmb_lr_cg_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let bam_path = dir.join("long_cigar.bam");
        let bai_path = dir.join("long_cigar.bam.bai");

        // 66,000 CIGAR ops: 33,000 pairs of (1M, 1I) -> l_seq = 66,000, ref_span = 33,000
        const PAIRS: usize = 33_000;
        const N_OPS: usize = PAIRS * 2;
        const L_SEQ: usize = PAIRS * 2;
        const REF_SPAN: u32 = PAIRS as u32;
        let mut real_cigar = Vec::with_capacity(N_OPS);
        for _ in 0..PAIRS {
            real_cigar.push(1u32 << 4); // 1M
            real_cigar.push((1u32 << 4) | 1); // 1I
        }
        // SAMv1.tex placeholder: [l_seq S, ref_span N] + CG:B,I,... + HP:i:2
        let placeholder = [((L_SEQ as u32) << 4) | 4, (REF_SPAN << 4) | 3];
        let mut aux = Vec::with_capacity(8 + 4 * N_OPS + 7);
        aux.extend_from_slice(b"CGBI");
        aux.extend_from_slice(&(N_OPS as u32).to_le_bytes());
        for &cw in &real_cigar {
            aux.extend_from_slice(&cw.to_le_bytes());
        }
        aux.extend_from_slice(b"HPi");
        aux.extend_from_slice(&2i32.to_le_bytes());

        let seq = vec![b'A'; L_SEQ];
        let quals = vec![60u8; L_SEQ];
        let header = Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n@RG\tID:rg1\tSM:HG002\n".to_vec(),
            refs: vec![Reference {
                name: b"chr20".to_vec(),
                len: 100_000,
            }],
        };
        let mut w = bmb_io::bgzf::BgzfWriter::new(
            fs::File::create(&bam_path).unwrap(),
            bmb_io::bgzf::Stored,
            bmb_io::bgzf::Profile::HTSJDK,
        );
        header.write(&mut w).unwrap();
        let raw = make_raw_bam_record_with_aux(
            b"ultra_long_cg",
            1000,
            0,
            60,
            &placeholder,
            &seq,
            &quals,
            &aux,
        );
        bmb_io::bam::write_raw_record(&mut w, &raw).unwrap();
        w.finish().unwrap();
        bmb_io::htsjdk_index::write_bai_htsjdk(&bam_path, &bai_path).unwrap();

        let idx_buf = load_contig_long_reads_indexed(
            &bam_path,
            0,
            100_000,
            None,
            4,
            true,
            LongReadPreset::Pacbio,
        )
        .unwrap();
        let active = vec![(0usize, "chr20".to_owned(), 100_000u32)];
        let unidx_bufs = load_all_contigs_unindexed(
            &bam_path,
            &active,
            None,
            2,
            true,
            LongReadPreset::Pacbio,
        )
        .unwrap();

        for buf in [&idx_buf, &unidx_bufs[0]] {
            assert_eq!(buf.reads.len(), 1);
            let rd = &buf.reads[0];
            assert_eq!(rd.pos, 1000);
            assert_eq!(rd.end_pos, 1000 + REF_SPAN);
            assert_eq!(rd.seq_len, L_SEQ as u32);
            assert_eq!(rd.n_cig, N_OPS as u32);
            assert_eq!(rd.hp, 2);
        }
        assert_eq!(idx_buf.cig_pool, unidx_bufs[0].cig_pool);

        // When `parse_bam_hp = false` (default DirectPhasing), BAM HP tags are ignored (rd.hp == 0).
        let idx_no_hp = load_contig_long_reads_indexed(
            &bam_path,
            0,
            100_000,
            None,
            4,
            false,
            LongReadPreset::Pacbio,
        )
        .unwrap();
        assert_eq!(idx_no_hp.reads[0].hp, 0);

        // Unindexed retained-buffer memory guard MUST trigger even with --targets
        let mut tmap = HashMap::new();
        tmap.insert("chr20".to_owned(), vec![(500, 50_000)]);
        let mem_err = load_all_contigs_unindexed_with_limit(
            &bam_path,
            &active,
            Some(&tmap),
            2,
            1024, // far below ~360 KiB retained for this 66k read
            true,
            LongReadPreset::Pacbio,
        )
        .err()
        .expect("retained byte guard must reject");
        assert_eq!(mem_err.kind(), io::ErrorKind::InvalidInput);

        // Placeholder without CG:B,I must fail with InvalidData (never silently accepted as [kS, mN])
        let bad_raw = make_raw_bam_record_with_aux(
            b"bad_cg",
            1000,
            0,
            60,
            &placeholder,
            &seq,
            &quals,
            &[],
        );
        let rec = RecordView::new(&bad_raw).unwrap();
        let mut cig_tmp = Vec::new();
        let mut out = LongReadBuf::default();
        let err = filter_and_pack_long_read(
            rec,
            &mut cig_tmp,
            &mut out,
            None,
            true,
            LongReadPreset::Pacbio,
        )
        .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);

        // Placeholder whose mN reference span disagrees with CG:B,I decoded reference span
        // (e.g. declares REF_SPAN - 1000 instead of REF_SPAN) must fail with InvalidData.
        let bad_span_placeholder = [((L_SEQ as u32) << 4) | 4, ((REF_SPAN - 1000) << 4) | 3];
        let bad_span_raw = make_raw_bam_record_with_aux(
            b"bad_cg_span",
            1000,
            0,
            60,
            &bad_span_placeholder,
            &seq,
            &quals,
            &aux,
        );
        let rec_span = RecordView::new(&bad_span_raw).unwrap();
        let err_span = filter_and_pack_long_read(
            rec_span,
            &mut cig_tmp,
            &mut out,
            None,
            true,
            LongReadPreset::Pacbio,
        )
        .unwrap_err();
        assert_eq!(err_span.kind(), io::ErrorKind::InvalidData);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn spanning_deletion_across_stripe_boundary_is_discovered_under_targets() {
        // Stripe 0 is [0, 250_000), Stripe 1 is [250_000, 250_500).
        // Anchor a 20 bp deletion at pos = 249_990 (span [249_990, 250_011)) in Stripe 0,
        // overlapping target [250_000, 250_010) in Stripe 1.
        let clen = 250_500usize;
        let refseq = vec![b'A'; clen];
        let mut buf = LongReadBuf::default();
        let rd_start = 249_800u32;
        // 4 reads carrying 20 bp deletion at anchor 249_990 (191M 20D 189M -> ref span 400, seq len 380)
        for i in 0..4 {
            push_synthetic_read(
                &mut buf,
                format!("del_{i}").as_bytes(),
                rd_start,
                &[b'A'; 380],
                &[60u8; 380],
                &[191 << 4, (20 << 4) | 2, 189 << 4],
                60,
                0,
                0,
                1,
            );
        }
        // 4 REF reads spanning [249_800, 250_200)
        for i in 0..4 {
            push_synthetic_read(
                &mut buf,
                format!("ref_{i}").as_bytes(),
                rd_start,
                &[b'A'; 400],
                &[60u8; 400],
                &[400 << 4],
                60,
                0,
                0,
                2,
            );
        }
        finalize_long_read_buf(&mut buf);

        let targets = [(250_000u32, 250_010u32)];
        let (sites, _, _, _) =
            discover_longread_candidates(&buf, &refseq, Some(&targets), false, false);
        assert_eq!(sites.len(), 1);
        assert_eq!(sites[0].pos, 249_990);
        assert_eq!(sites[0].end_pos, 250_011);
        assert_eq!(sites[0].alts[0].kind, 2);
        assert_eq!(sites[0].alts[0].indel_len, -20);
    }

    #[test]
    fn targeted_gvcf_emits_only_in_target_blocks_for_covered_and_zero_cov_spans() {
        let refseq = vec![b'C'; 5000];
        let mut buf = LongReadBuf::default();
        // Reads cover [500, 1500), leaving [2000, 2100) at zero coverage
        for i in 0..6 {
            push_synthetic_read(
                &mut buf,
                format!("r_{i}").as_bytes(),
                500,
                &vec![b'C'; 1000],
                &vec![60u8; 1000],
                &[1000 << 4],
                60,
                0,
                0,
                1,
            );
        }
        finalize_long_read_buf(&mut buf);

        let targets = [(1000u32, 1100u32), (2000u32, 2100u32)];
        let (sites, _, _, gvcf_counts) =
            discover_longread_candidates(&buf, &refseq, Some(&targets), false, true);
        assert!(sites.is_empty());

        let mut out = String::new();
        write_gvcf_contig("chr20", &refseq, &gvcf_counts, &[], &mut |chunk| {
            out.push_str(chunk);
            Ok(())
        })
        .unwrap();

        let mut covered_bases = 0u32;
        let mut saw_t1 = false;
        let mut saw_t2 = false;
        for line in out.lines() {
            let fields: Vec<&str> = line.split('\t').collect();
            let pos1: u32 = fields[1].parse().unwrap();
            let end1: u32 = fields[7].strip_prefix("END=").unwrap().parse().unwrap();
            let start0 = pos1 - 1;
            let end0 = end1;
            let in_t1 = start0 >= 1000 && end0 <= 1100;
            let in_t2 = start0 >= 2000 && end0 <= 2100;
            assert!(
                in_t1 || in_t2,
                "off-target gVCF block emitted: [{start0}, {end0}) in line: {line}"
            );
            if in_t1 {
                saw_t1 = true;
            }
            if in_t2 {
                saw_t2 = true;
            }
            covered_bases += end0 - start0;
        }
        assert!(saw_t1 && saw_t2);
        assert_eq!(covered_bases, 200);
    }

    #[test]
    fn gpu_probability_validation_rejects_out_of_range_bad_sum_and_non_finite() {
        assert!(validate_gpu_probs(&[0.999, 0.001, 0.0], "test").is_ok());
        assert!(validate_gpu_probs(&[0.3333, 0.3333, 0.3334, 0.0, 1.0, 0.0], "test").is_ok());
        // Out of range even though sum == 1.0
        assert_eq!(
            validate_gpu_probs(&[1.2, -0.2, 0.0], "test").unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        // Row sum far from 1.0 even though each element in [0, 1]
        assert_eq!(
            validate_gpu_probs(&[0.9999, 0.9999, 0.0], "test").unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        // Non-finite
        assert_eq!(
            validate_gpu_probs(&[f32::NAN, 0.5, 0.5], "test").unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(
            validate_gpu_probs(&[f32::INFINITY, 0.0, 0.0], "test").unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        // Non-multiple of 3
        assert_eq!(
            validate_gpu_probs(&[0.5, 0.5], "test").unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
    }

    #[test]
    fn output_input_collision_rejects_direct_hardlink_and_symlink_overwrites() {
        let dir = std::env::temp_dir().join(format!("bmb_lr_collide_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let bam = dir.join("in.bam");
        let ref_fa = dir.join("ref.fa");
        let hardlink = dir.join("hardlink.vcf.gz");
        let symlink = dir.join("symlink.vcf.gz");
        fs::write(&bam, b"bam").unwrap();
        fs::write(&ref_fa, b">chr1\nACGT\n").unwrap();
        fs::hard_link(&bam, &hardlink).unwrap();
        #[cfg(unix)]
        std::os::unix::fs::symlink(&bam, &symlink).unwrap();

        let mk_cfg = |out: PathBuf| LongReadConfig {
            bam: bam.clone(),
            ref_fasta: ref_fa.clone(),
            out_vcf: out,
            out_gvcf: None,
            targets: None,
            preset: LongReadPreset::Pacbio,
            model_dir: None,
            sample: Some("HG002".to_owned()),
            threads: 4,
            batch_size: 64,
            no_small_model: false,
            phase_reads: true,
            only_pass: false,
        };

        assert_eq!(
            validate_longread_config(&mk_cfg(bam.clone())).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );
        assert_eq!(
            validate_longread_config(&mk_cfg(hardlink)).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );
        #[cfg(unix)]
        assert_eq!(
            validate_longread_config(&mk_cfg(symlink)).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );
        assert!(validate_longread_config(&mk_cfg(dir.join("safe.vcf.gz"))).is_ok());

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn sample_header_validation_rejects_multisample_and_invalid_inferred_names() {
        let mk_hdr = |text: &[u8]| Header {
            text: text.to_vec(),
            refs: Vec::new(),
        };
        // Two @RG lines with same SM -> OK
        let same_sm = mk_hdr(b"@RG\tID:1\tSM:HG002\n@RG\tID:2\tSM:HG002\n");
        assert_eq!(infer_sample_name_from_header(&same_sm).unwrap(), "HG002");

        // No @RG -> fallback "SAMPLE"
        assert_eq!(infer_sample_name_from_header(&mk_hdr(b"@HD\tVN:1.6\n")).unwrap(), "SAMPLE");

        // Multi-sample BAM -> InvalidInput
        let multi = mk_hdr(b"@RG\tID:1\tSM:HG002\n@RG\tID:2\tSM:HG003\n");
        let err = infer_sample_name_from_header(&multi).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
        assert!(err.to_string().contains("multi-sample"));

        // Invalid whitespace / control char in inferred SM -> InvalidInput,
        // unless overridden by a valid CLI `--sample` (while multi-sample still rejects!).
        let bad_space = mk_hdr(b"@RG\tID:1\tSM:HG 002\n");
        assert_eq!(
            infer_sample_name_from_header(&bad_space).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );
        assert_eq!(
            resolve_sample_name_from_header(&bad_space, Some("HG002")).unwrap(),
            "HG002"
        );
        assert_eq!(
            resolve_sample_name_from_header(&multi, Some("HG002"))
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidInput
        );
        let bad_ctrl = mk_hdr(b"@RG\tID:1\tSM:HG\x07002\n");
        assert_eq!(
            infer_sample_name_from_header(&bad_ctrl).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );
    }

    #[test]
    fn low_bq_at_site_checks_insertion_following_high_bq_match_anchor() {
        // 50M 1I 50M starting at pos 100 -> anchor at pos 149 (match idx 49), insertion at qual[50]
        let cig = [50u32 << 4, (1u32 << 4) | 1, 50u32 << 4];
        let mut quals = vec![40u8; 101];
        quals[50] = 5; // Q40 at match anchor (idx 49), Q5 at inserted base (idx 50)
        assert!(lr_low_bq_at_site(100, &quals, &cig, 149, LR_MIN_BQ));
        assert!(!lr_low_bq_at_site(100, &quals, &cig, 149, LR_ONT_MIN_BQ));

        quals[50] = 40;
        assert!(!lr_low_bq_at_site(100, &quals, &cig, 149, LR_MIN_BQ));
    }

    #[test]
    fn direct_phasing_end_to_end_populates_sm_features_and_pileup_from_untagged_reads() {
        // 1,000 bp reference with two linked heterozygous SNPs (pos 200: A->G, pos 600: C->T)
        // plus a heterozygous 3 bp insertion at pos 400 on Haplotype 2.
        // Every input read has BAM `hp = 0` (completely untagged!).
        let mut refseq = vec![b'A'; 1_000];
        for (i, b) in refseq.iter_mut().enumerate() {
            *b = b"ACGT"[i % 4];
        }
        refseq[200] = b'A';
        refseq[400] = b'A';
        refseq[600] = b'C';

        let build_fixture = |input_hp_hap1: u8, input_hp_hap2: u8| -> LongReadBuf {
            let mut buf = LongReadBuf::default();
            // 5 reads on Haplotype 1 (REF at 200, REF at 400, REF at 600), starting at pos 100..105
            for i in 0..5u32 {
                let start = 100 + i;
                let seq = refseq[start as usize..(start + 700) as usize].to_vec();
                push_synthetic_read(
                    &mut buf,
                    format!("hap1_{i}").as_bytes(),
                    start,
                    &seq,
                    &vec![80u8; seq.len()],
                    &[700 << 4],
                    60,
                    0,
                    0,
                    input_hp_hap1,
                );
            }
            // 5 reads on Haplotype 2 (G at 200, +CCC insertion at anchor 400, T at 600),
            // starting at pos 90..95 (earlier than hap1 so haplotype sort order is testable!).
            for i in 0..5u32 {
                let start = 90 + i;
                let left_len = (401 - start) as usize;
                let right_len = 700 - left_len;
                let mut seq = Vec::with_capacity(703);
                seq.extend_from_slice(&refseq[start as usize..401]);
                seq[(200 - start) as usize] = b'G';
                seq.extend_from_slice(b"CCC");
                seq.extend_from_slice(&refseq[401..(start + 700) as usize]);
                seq[(600 - start) as usize + 3] = b'T';
                push_synthetic_read(
                    &mut buf,
                    format!("hap2_{i}").as_bytes(),
                    start,
                    &seq,
                    &vec![80u8; seq.len()],
                    &[(left_len as u32) << 4, (3 << 4) | 1, (right_len as u32) << 4],
                    60,
                    1,
                    0,
                    input_hp_hap2,
                );
            }
            finalize_long_read_buf(&mut buf);
            buf
        };

        let buf_untagged = build_fixture(0, 0);
        let (sites_dp, ex_dp, feats_dp, _, hp_opt) = discover_longread_candidates_with_phasing(
            &buf_untagged,
            &refseq,
            None,
            true,
            false,
            true,
        );
        let hp_table = hp_opt.expect("DirectPhasing table");
        assert_eq!(hp_table.phased_alignments, 10);
        assert_eq!(sites_dp.len(), 3); // SNP@200, INS@400, SNP@600

        // Locate the INDEL at pos 400: DirectPhasing must phase it cleanly via linked SNPs!
        let ins_idx = sites_dp.iter().position(|s| s.pos == 400).expect("INS@400");
        let ins_ex = sites_dp[ins_idx].ex_start;
        let f_ins = &feats_dp[ins_ex * LR_SM_FEATS..(ins_ex + 1) * LR_SM_FEATS];
        // HP_0 (70..82) must have 0 ref and 0 alt reads
        assert_eq!(f_ins[70], 0.0);
        assert_eq!(f_ins[71], 0.0);
        // HP_1 (82..94) and HP_2 (94..106) must be cleanly separated: (5 ref, 0 alt) vs (0 ref, 5 alt)
        let hp1_pair = (f_ins[82], f_ins[83]);
        let hp2_pair = (f_ins[94], f_ins[95]);
        assert!(
            (hp1_pair == (5.0, 0.0) && hp2_pair == (0.0, 5.0))
                || (hp1_pair == (0.0, 5.0) && hp2_pair == (5.0, 0.0)),
            "expected clean haplotype split on INS@400, got HP_1={hp1_pair:?}, HP_2={hp2_pair:?}"
        );
        // Unfiltered total_depth preserved in HP blocks
        assert_eq!(f_ins[85], 10.0);
        assert_eq!(f_ins[97], 10.0);

        // Render pileup at INS@400 with DirectPhasing HP table:
        // rows 5..10 must all have channel 6 = 127 (HP=1), rows 10..15 must all have channel 6 = 254 (HP=2)!
        let mut img_dp = vec![0u8; LR_IMG_BYTES];
        render_pacbio_pileup_image_with_hp(
            &sites_dp[ins_idx],
            &ex_dp[ins_ex],
            &refseq,
            &buf_untagged,
            Some(&hp_table),
            &mut img_dp,
        );
        let center_col = LR_HALF;
        for r in 5..10 {
            let hp_px = img_dp[(r * LR_IMG_W + center_col) * LR_IMG_C + 6];
            assert_eq!(hp_px, 127, "row {r} should be sorted HP=1 (127)");
        }
        for r in 10..15 {
            let hp_px = img_dp[(r * LR_IMG_W + center_col) * LR_IMG_C + 6];
            assert_eq!(hp_px, 254, "row {r} should be sorted HP=2 (254)");
        }

        // Verify `--use-bam-hp` (`phase_reads = false`) preserves pre-existing BAM HP tags:
        // on untagged fixture, HP_0 gets all 10 reads and HP_1/HP_2 get 0;
        // on tagged fixture (hap1=2, hap2=1), HP_1 gets alt (5) and HP_2 gets ref (5).
        let (sites_no_dp, _, feats_no_dp, _, hp_none) = discover_longread_candidates_with_phasing(
            &buf_untagged,
            &refseq,
            None,
            true,
            false,
            false,
        );
        assert!(hp_none.is_none());
        let ins_no_dp = sites_no_dp.iter().position(|s| s.pos == 400).unwrap();
        let f_no_dp = &feats_no_dp[sites_no_dp[ins_no_dp].ex_start * LR_SM_FEATS..];
        assert_eq!(f_no_dp[70], 5.0);
        assert_eq!(f_no_dp[71], 5.0);
        assert_eq!(f_no_dp[82], 0.0);
        assert_eq!(f_no_dp[94], 0.0);

        let buf_tagged = build_fixture(2, 1);
        let (sites_bam_hp, _, feats_bam_hp, _, _) = discover_longread_candidates_with_phasing(
            &buf_tagged,
            &refseq,
            None,
            true,
            false,
            false,
        );
        let ins_bam_hp = sites_bam_hp.iter().position(|s| s.pos == 400).unwrap();
        let f_bam_hp = &feats_bam_hp[sites_bam_hp[ins_bam_hp].ex_start * LR_SM_FEATS..];
        assert_eq!((f_bam_hp[82], f_bam_hp[83]), (0.0, 5.0)); // HP_1 = hap2 (alt)
        assert_eq!((f_bam_hp[94], f_bam_hp[95]), (5.0, 0.0)); // HP_2 = hap1 (ref)

        // Verify multi-thread determinism (1 thread vs 4 threads) on DirectPhasing outputs.
        let pool1 = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        let pool4 = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        let (_, _, f1, _, t1) = pool1.install(|| {
            discover_longread_candidates_with_phasing(&buf_untagged, &refseq, None, true, false, true)
        });
        let (_, _, f4, _, t4) = pool4.install(|| {
            discover_longread_candidates_with_phasing(&buf_untagged, &refseq, None, true, false, true)
        });
        assert_eq!(f1, f4);
        assert_eq!(t1.unwrap().phases, t4.unwrap().phases);
    }

    #[test]
    fn direct_phasing_ignores_flank_only_reads_in_padding_window() {
        // Partition 1 is `[25_000, 50_000)`, left padding is `[20_000, 25_000)`.
        // At padding SNP `pos = 22_000`:
        // - 2 core-overlapping reads (spanning 21_500..27_000) carry REF (`A`)
        // - 3 core-overlapping reads (spanning 21_500..27_000) carry ALT (`G`)
        // - 1 flank-only read (spanning 21_500..24_000, ending BEFORE 25_000) carries REF (`A`)
        // At core SNP `pos = 26_000`:
        // - the 2 REF reads + 1 more core REF read (starting at 25_100) carry REF (`C`)
        // - the 3 ALT reads carry ALT (`T`)
        // Because the flank-only read does NOT overlap `[25_000, 50_000)`, SNP `22_000`
        // has only 2 core REF reads (< MIN_REF_ALLELE_DEPTH = 3), so `22_000` is filtered
        // as homozygous; only 1 SNP (`26_000`) remains -> partition 1 MUST NOT phase reads!
        let mut refseq = vec![b'A'; 52_000];
        for (i, b) in refseq.iter_mut().enumerate() {
            *b = b"ACGT"[i % 4];
        }
        refseq[22_000] = b'A';
        refseq[26_000] = b'C';

        let build_buf = |third_ref_reaches_core: bool| -> LongReadBuf {
            let mut buf = LongReadBuf::default();
            // 2 core REF reads covering both 22_000 and 26_000
            for i in 0..2u32 {
                let start = 21_500 + i;
                let seq = refseq[start as usize..(start + 5_500) as usize].to_vec();
                push_synthetic_read(
                    &mut buf,
                    format!("core_ref_{i}").as_bytes(),
                    start,
                    &seq,
                    &vec![60u8; seq.len()],
                    &[5_500 << 4],
                    60,
                    0,
                    0,
                    0,
                );
            }
            // 3rd REF read: either flank-only (ends at 24_000 < 25_000) or core-overlapping (ends at 27_000)
            let third_len = if third_ref_reaches_core { 5_500 } else { 2_500 };
            let third_seq = refseq[21_500..21_500 + third_len].to_vec();
            push_synthetic_read(
                &mut buf,
                b"flank_or_core_ref",
                21_500,
                &third_seq,
                &vec![60u8; third_seq.len()],
                &[(third_len as u32) << 4],
                60,
                0,
                0,
                0,
            );
            // Extra core-only REF read at 25_100..27_000 so pos 26_000 always has >= 3 REF reads
            let extra_seq = refseq[25_100..27_000].to_vec();
            push_synthetic_read(
                &mut buf,
                b"core_only_ref",
                25_100,
                &extra_seq,
                &vec![60u8; extra_seq.len()],
                &[1_900 << 4],
                60,
                0,
                0,
                0,
            );
            // 3 core ALT reads covering both 22_000 (G) and 26_000 (T)
            for i in 0..3u32 {
                let start = 21_510 + i;
                let mut seq = refseq[start as usize..(start + 5_500) as usize].to_vec();
                seq[(22_000 - start) as usize] = b'G';
                seq[(26_000 - start) as usize] = b'T';
                push_synthetic_read(
                    &mut buf,
                    format!("core_alt_{i}").as_bytes(),
                    start,
                    &seq,
                    &vec![60u8; seq.len()],
                    &[5_500 << 4],
                    60,
                    0,
                    0,
                    0,
                );
            }
            finalize_long_read_buf(&mut buf);
            buf
        };

        // Case A: 3rd REF read is flank-only -> SNP 22_000 has only 2 core REF reads -> unphased in partition 1!
        let buf_flank_only = build_buf(false);
        let targets = [(25_000u32, 28_000u32)];
        let (_, _, _, _, hp_flank) = discover_longread_candidates_with_phasing(
            &buf_flank_only,
            &refseq,
            Some(&targets),
            false,
            false,
            true,
        );
        let t_flank = hp_flank.unwrap();
        for ri in 0..buf_flank_only.reads.len() {
            assert_eq!(
                t_flank.hp_for_site_read(26_000, ri),
                0,
                "flank-only read must not lift padding SNP 22_000 to MIN_REF_ALLELE_DEPTH=3"
            );
        }

        // Case B: 3rd REF read overlaps core -> SNP 22_000 has 3 core REF reads -> cleanly phased!
        let buf_all_core = build_buf(true);
        let (_, _, _, _, hp_core) = discover_longread_candidates_with_phasing(
            &buf_all_core,
            &refseq,
            Some(&targets),
            false,
            false,
            true,
        );
        let t_core = hp_core.unwrap();
        let phased_in_p1 = (0..buf_all_core.reads.len())
            .filter(|&ri| matches!(t_core.hp_for_site_read(26_000, ri), 1 | 2))
            .count();
        assert!(
            phased_in_p1 >= 6,
            "when 3rd REF read overlaps core, partition 1 should phase linked reads (got {phased_in_p1})"
        );
    }

    #[test]
    fn targeted_cross_partition_deletion_matches_unrestricted_phasing_through_bam_loaders() {
        // Target BED `[250_000, 250_010)` sits at the start of partition 10 (`[250_000, 275_000)`),
        // while a 20 bp deletion anchored at `249_990` (end = `250_011`) lies in partition 9
        // (`[225_000, 250_000)`) and is linked to two heterozygous SNPs at `226_000` and `238_000`
        // plus a left-flank SNP at `222_000` (`[220_000, 225_000)`).
        const CLEN: u32 = 280_000;
        let mut refseq = vec![b'A'; CLEN as usize];
        for (i, b) in refseq.iter_mut().enumerate() {
            *b = b"ACGT"[i % 4];
        }
        refseq[222_000] = b'A';
        refseq[226_000] = b'C';
        refseq[238_000] = b'G';
        refseq[249_990] = b'A';

        let dir = std::env::temp_dir().join(format!(
            "bmb_lr_xpart_del_test_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let bam_path = dir.join("xpart.bam");
        let bai_path = dir.join("xpart.bam.bai");

        let hdr = Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr20\tLN:280000\n".to_vec(),
            refs: vec![Reference {
                name: b"chr20".to_vec(),
                len: CLEN,
            }],
        };
        let mut raw_records: Vec<(i32, Vec<u8>)> = Vec::new();
        // Group A (bridge reads): 4 Hap1 + 4 Hap2 reads spanning 221_500..240_500 (ending BEFORE
        // 245_000 so they are NOT loaded without `LR_MAX_INDEL_LEN` BED expansion to 220_000!),
        // carrying linked heterozygous SNPs at 222_000, 226_000, and 238_000.
        for i in 0..4u32 {
            let start = 221_500 + i;
            let seq = refseq[start as usize..(start + 19_000) as usize].to_vec();
            let quals = vec![60u8; seq.len()];
            let cig = [19_000u32 << 4];
            raw_records.push((
                start as i32,
                make_raw_bam_record_with_aux(
                    format!("br_h1_{i}").as_bytes(),
                    start as i32,
                    0,
                    60,
                    &cig,
                    &seq,
                    &quals,
                    &[],
                ),
            ));
        }
        for i in 0..4u32 {
            let start = 221_510 + i;
            let mut seq = refseq[start as usize..(start + 19_000) as usize].to_vec();
            seq[(222_000 - start) as usize] = b'T';
            seq[(226_000 - start) as usize] = b'G';
            seq[(238_000 - start) as usize] = b'A';
            let quals = vec![60u8; seq.len()];
            let cig = [19_000u32 << 4];
            raw_records.push((
                start as i32,
                make_raw_bam_record_with_aux(
                    format!("br_h2_{i}").as_bytes(),
                    start as i32,
                    0,
                    60,
                    &cig,
                    &seq,
                    &quals,
                    &[],
                ),
            ));
        }
        // Group B (deletion reads): 4 Hap1 + 4 Hap2 reads spanning 236_000..251_000 (15 kb),
        // covering ONLY SNP 238_000 and the 20 bp DEL at 249_990. Without Group A loaded from
        // [220_000, 245_000), only 1 SNP exists -> 1-vertex block is discarded -> all deletion
        // reads would get HP=0! With BED expansion, Group A bridges 222k/226k/238k so Group B
        // is phased into HP=1 / HP=2 identically to an unrestricted whole-contig run.
        for i in 0..4u32 {
            let start = 236_000 + i;
            let seq = refseq[start as usize..(start + 15_000) as usize].to_vec();
            let quals = vec![60u8; seq.len()];
            let cig = [15_000u32 << 4];
            raw_records.push((
                start as i32,
                make_raw_bam_record_with_aux(
                    format!("h1_{i}").as_bytes(),
                    start as i32,
                    0,
                    60,
                    &cig,
                    &seq,
                    &quals,
                    &[],
                ),
            ));
        }
        for i in 0..4u32 {
            let start = 236_010 + i;
            let left_len = (249_991 - start) as usize;
            let right_ref_start = 249_991 + 20;
            let right_len = (start as usize + 15_000) - right_ref_start;
            let mut seq = Vec::with_capacity(left_len + right_len);
            seq.extend_from_slice(&refseq[start as usize..249_991]);
            seq[(238_000 - start) as usize] = b'A';
            seq.extend_from_slice(&refseq[right_ref_start..start as usize + 15_000]);
            let quals = vec![60u8; seq.len()];
            let cig = [
                (left_len as u32) << 4,
                (20u32 << 4) | 2, // 20D
                (right_len as u32) << 4,
            ];
            raw_records.push((
                start as i32,
                make_raw_bam_record_with_aux(
                    format!("h2_{i}").as_bytes(),
                    start as i32,
                    0,
                    60,
                    &cig,
                    &seq,
                    &quals,
                    &[],
                ),
            ));
        }
        raw_records.sort_by_key(|(pos, _)| *pos);

        let mut w = bmb_io::bgzf::BgzfWriter::new(
            fs::File::create(&bam_path).unwrap(),
            bmb_io::bgzf::Stored,
            bmb_io::bgzf::Profile::HTSJDK,
        );
        hdr.write(&mut w).unwrap();
        for (_, raw) in &raw_records {
            bmb_io::bam::write_raw_record(&mut w, raw).unwrap();
        }
        w.finish().unwrap();
        bmb_io::htsjdk_index::write_bai_htsjdk(&bam_path, &bai_path).unwrap();

        let targets = vec![(250_000u32, 250_010u32)];
        let mut tmap = HashMap::new();
        tmap.insert("chr20".to_owned(), targets.clone());
        let active = vec![(0usize, "chr20".to_owned(), CLEN)];

        // Load unrestricted whole-contig vs targeted indexed vs targeted unindexed
        let buf_full = load_contig_long_reads_indexed(
            &bam_path,
            0,
            CLEN,
            None,
            4,
            false,
            LongReadPreset::Pacbio,
        )
        .unwrap();
        let buf_idx = load_contig_long_reads_indexed(
            &bam_path,
            0,
            CLEN,
            Some(&targets),
            4,
            false,
            LongReadPreset::Pacbio,
        )
        .unwrap();
        let buf_unidx = load_all_contigs_unindexed(
            &bam_path,
            &active,
            Some(&tmap),
            2,
            false,
            LongReadPreset::Pacbio,
        )
        .unwrap()
        .pop()
        .unwrap();

        let (s_full, ex_full, f_full, _, hp_full) =
            discover_longread_candidates_with_phasing(&buf_full, &refseq, None, true, false, true);
        let (s_idx, ex_idx, f_idx, _, hp_idx) = discover_longread_candidates_with_phasing(
            &buf_idx,
            &refseq,
            Some(&targets),
            true,
            false,
            true,
        );
        let (s_unidx, ex_unidx, f_unidx, _, hp_unidx) = discover_longread_candidates_with_phasing(
            &buf_unidx,
            &refseq,
            Some(&targets),
            true,
            false,
            true,
        );

        let del_full = s_full.iter().position(|s| s.pos == 249_990).expect("full DEL");
        let del_idx = s_idx.iter().position(|s| s.pos == 249_990).expect("idx DEL");
        let del_unidx = s_unidx.iter().position(|s| s.pos == 249_990).expect("unidx DEL");

        fn slice_f<'a>(feats: &'a [f32], site: &Site) -> &'a [f32] {
            &feats[site.ex_start * LR_SM_FEATS..(site.ex_start + 1) * LR_SM_FEATS]
        }
        let ff = slice_f(&f_full, &s_full[del_full]);
        let fi = slice_f(&f_idx, &s_idx[del_idx]);
        let fu = slice_f(&f_unidx, &s_unidx[del_unidx]);

        // Small Model features (especially HP_0/HP_1/HP_2 at 70..106) must be bit-identical!
        assert_eq!(fi, ff);
        assert_eq!(fu, ff);
        assert_eq!(fi[70], 0.0);
        assert_eq!(fi[71], 0.0);
        assert!(
            (fi[82] == 4.0 && fi[83] == 0.0 && fi[94] == 0.0 && fi[95] == 4.0)
                || (fi[82] == 0.0 && fi[83] == 4.0 && fi[94] == 4.0 && fi[95] == 0.0),
            "expected clean 4/0 vs 0/4 haplotype split on cross-partition DEL, got HP1=({}, {}), HP2=({}, {})",
            fi[82], fi[83], fi[94], fi[95]
        );

        // Pileup tensors (including channel 6 HP and alt-aligned channels 8/9) must be bit-identical!
        let mut img_full = vec![0u8; LR_IMG_BYTES];
        let mut img_idx = vec![0u8; LR_IMG_BYTES];
        let mut img_unidx = vec![0u8; LR_IMG_BYTES];
        render_pacbio_pileup_image_with_hp(
            &s_full[del_full],
            &ex_full[s_full[del_full].ex_start],
            &refseq,
            &buf_full,
            hp_full.as_ref(),
            &mut img_full,
        );
        render_pacbio_pileup_image_with_hp(
            &s_idx[del_idx],
            &ex_idx[s_idx[del_idx].ex_start],
            &refseq,
            &buf_idx,
            hp_idx.as_ref(),
            &mut img_idx,
        );
        render_pacbio_pileup_image_with_hp(
            &s_unidx[del_unidx],
            &ex_unidx[s_unidx[del_unidx].ex_start],
            &refseq,
            &buf_unidx,
            hp_unidx.as_ref(),
            &mut img_unidx,
        );
        assert_eq!(img_idx, img_full);
        assert_eq!(img_unidx, img_full);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn overlapping_primary_and_supplementary_alignment_deduplicates_and_prefers_hq() {
        // Two heterozygous SNPs at pos 200 (A->G) and pos 500 (C->T).
        // Read `split_r` has:
        // - Primary alignment starting at pos 100 carrying LQ REF (`A`, bq=5) at pos 200 and HQ ALT (`T`, bq=60) at pos 500
        // - Supplementary alignment (`is_supp=1`, same qname `split_r`) starting at pos 150 carrying HQ ALT (`G`, bq=60) at pos 200!
        // Because HQ supersedes LQ for canonical key `split_r`, `split_r` supports Hap2 at BOTH SNPs
        // (and BOTH alignment records receive the exact same Hap2 phase!).
        let mut refseq = vec![b'A'; 1_000];
        for (i, b) in refseq.iter_mut().enumerate() {
            *b = b"ACGT"[i % 4];
        }
        refseq[200] = b'A';
        refseq[500] = b'C';

        let mut buf = LongReadBuf::default();
        // 4 clean Hap1 REF reads
        for i in 0..4u32 {
            let start = 100 + i;
            let seq = refseq[start as usize..(start + 600) as usize].to_vec();
            push_synthetic_read(
                &mut buf,
                format!("h1_{i}").as_bytes(),
                start,
                &seq,
                &vec![60u8; seq.len()],
                &[600 << 4],
                60,
                0,
                0,
                0,
            );
        }
        // 3 clean Hap2 ALT reads
        for i in 0..3u32 {
            let start = 110 + i;
            let mut seq = refseq[start as usize..(start + 600) as usize].to_vec();
            seq[(200 - start) as usize] = b'G';
            seq[(500 - start) as usize] = b'T';
            push_synthetic_read(
                &mut buf,
                format!("h2_{i}").as_bytes(),
                start,
                &seq,
                &vec![60u8; seq.len()],
                &[600 << 4],
                60,
                0,
                0,
                0,
            );
        }
        // `split_r` primary: LQ REF (bq=5) at 200, HQ ALT (bq=60) at 500
        {
            let start = 100u32;
            let mut seq = refseq[start as usize..(start + 600) as usize].to_vec();
            seq[(500 - start) as usize] = b'T';
            let mut quals = vec![60u8; seq.len()];
            quals[(200 - start) as usize] = 5; // LQ REF at 200
            push_synthetic_read(&mut buf, b"split_r", start, &seq, &quals, &[600 << 4], 60, 0, 0, 0);
        }
        // `split_r` supplementary: HQ ALT (`G`, bq=60) at 200 (only covers 150..350)
        {
            let start = 150u32;
            let mut seq = refseq[start as usize..(start + 200) as usize].to_vec();
            seq[(200 - start) as usize] = b'G';
            push_synthetic_read(
                &mut buf,
                b"split_r",
                start,
                &seq,
                &vec![60u8; seq.len()],
                &[200 << 4],
                60,
                0,
                1,
                0,
            );
        }
        finalize_long_read_buf(&mut buf);

        let (_, _, _, _, hp_opt) =
            discover_longread_candidates_with_phasing(&buf, &refseq, None, false, false, true);
        let hp_table = hp_opt.unwrap();

        let mut h1_hp = 0u8;
        let mut h2_hp = 0u8;
        let mut split_hps = Vec::new();
        for ri in 0..buf.reads.len() {
            let (qn, _) = ReadNameTable::get_from(&buf.names.pool, buf.names.meta[ri]);
            let hp = hp_table.hp_for_site_read(200, ri);
            if qn.starts_with(b"h1_") {
                h1_hp = hp;
            } else if qn.starts_with(b"h2_") {
                h2_hp = hp;
            } else if qn == b"split_r" {
                split_hps.push(hp);
            }
        }
        assert!(h1_hp == 1 || h1_hp == 2);
        assert_eq!(h2_hp, 3 - h1_hp);
        assert_eq!(split_hps, vec![h2_hp, h2_hp]);
    }

    #[test]
    fn phase_max_candidates_skips_phasing_when_window_exceeds_limit() {
        // Create 5,001 heterozygous SNPs inside partition 0 `[0, 25_000)` -> exceeds
        // `DEFAULT_PHASE_MAX_CANDIDATES = 5_000` -> DirectPhasing MUST skip this window!
        let refseq = vec![b'A'; 12_000];
        let mut buf = LongReadBuf::default();
        for i in 0..3u32 {
            let seq = vec![b'A'; 11_000];
            push_synthetic_read(
                &mut buf,
                format!("r1_{i}").as_bytes(),
                100,
                &seq,
                &vec![60u8; seq.len()],
                &[11_000 << 4],
                60,
                0,
                0,
                0,
            );
        }
        for i in 0..3u32 {
            let mut seq = vec![b'A'; 11_000];
            for k in 0..5_001usize {
                seq[2 * k] = b'G';
            }
            push_synthetic_read(
                &mut buf,
                format!("r2_{i}").as_bytes(),
                100,
                &seq,
                &vec![60u8; seq.len()],
                &[11_000 << 4],
                60,
                0,
                0,
                0,
            );
        }
        finalize_long_read_buf(&mut buf);

        let (sites, _, _, _, hp_opt) =
            discover_longread_candidates_with_phasing(&buf, &refseq, None, false, false, true);
        assert_eq!(sites.len(), 5_001);
        let hp_table = hp_opt.unwrap();
        assert_eq!(hp_table.phased_alignments, 0);
        for ri in 0..buf.reads.len() {
            assert_eq!(hp_table.hp_for_site_read(100, ri), 0);
        }
    }

    #[test]
    fn direct_phasing_multi_partition_multi_word_bitset_determinism_and_alt_diff_channels() {
        // 55,000 bp contig -> 2 full 25 kb partitions (`[0, 25_000)`, `[25_000, 50_000)`)
        // plus a partial final partition (`[50_000, 55_000)`).
        // 70 unique reads (`> 64` -> exercises multi-word `ReadBitSet`!) across the contig,
        // including a heterozygous 3 bp insertion at `pos = 52_000` inside the partial final
        // partition linked to heterozygous SNPs at `51_000` and `53_000`.
        let mut refseq = vec![b'A'; 55_000];
        for (i, b) in refseq.iter_mut().enumerate() {
            *b = b"ACGT"[i % 4];
        }
        for &p in &[1_000usize, 2_000, 26_000, 27_000, 51_000, 53_000] {
            refseq[p] = b'A';
        }
        refseq[52_000] = b'A';

        let mut buf = LongReadBuf::default();
        // Partitions 0 and 1: 4 hap1 + 4 hap2 reads each
        for &(base, p1, p2) in &[(500u32, 1_000u32, 2_000u32), (25_500u32, 26_000u32, 27_000u32)] {
            for i in 0..4u32 {
                let start = base + i;
                let seq = refseq[start as usize..(start + 2_500) as usize].to_vec();
                push_synthetic_read(
                    &mut buf,
                    format!("p{base}_h1_{i}").as_bytes(),
                    start,
                    &seq,
                    &vec![60u8; seq.len()],
                    &[2_500 << 4],
                    60,
                    0,
                    0,
                    0,
                );
                let mut aseq = refseq[start as usize..(start + 2_500) as usize].to_vec();
                aseq[(p1 - start) as usize] = b'G';
                aseq[(p2 - start) as usize] = b'T';
                push_synthetic_read(
                    &mut buf,
                    format!("p{base}_h2_{i}").as_bytes(),
                    start,
                    &aseq,
                    &vec![60u8; aseq.len()],
                    &[2_500 << 4],
                    60,
                    0,
                    0,
                    0,
                );
            }
        }
        // Partial final partition `[50_000, 55_000)`: 35 hap1 + 35 hap2 = 70 reads (> 64!)
        for i in 0..35u32 {
            let start = 50_200 + i;
            let seq = refseq[start as usize..(start + 3_500) as usize].to_vec();
            push_synthetic_read(
                &mut buf,
                format!("tail_h1_{i:02}").as_bytes(),
                start,
                &seq,
                &vec![60u8; seq.len()],
                &[3_500 << 4],
                60,
                0,
                0,
                0,
            );
            let left_len = (52_001 - start) as usize;
            let right_len = 3_500 - left_len;
            let mut aseq = Vec::with_capacity(3_503);
            aseq.extend_from_slice(&refseq[start as usize..52_001]);
            aseq[(51_000 - start) as usize] = b'G';
            aseq.extend_from_slice(b"CCC");
            aseq.extend_from_slice(&refseq[52_001..(start + 3_500) as usize]);
            aseq[(53_000 - start) as usize + 3] = b'T';
            push_synthetic_read(
                &mut buf,
                format!("tail_h2_{i:02}").as_bytes(),
                start,
                &aseq,
                &vec![60u8; aseq.len()],
                &[(left_len as u32) << 4, (3 << 4) | 1, (right_len as u32) << 4],
                60,
                1,
                0,
                0,
            );
        }
        finalize_long_read_buf(&mut buf);

        let pool1 = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        let pool4 = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        let (s1, ex1, f1, _, t1) = pool1.install(|| {
            discover_longread_candidates_with_phasing(&buf, &refseq, None, true, false, true)
        });
        let (s4, ex4, f4, _, t4) = pool4.install(|| {
            discover_longread_candidates_with_phasing(&buf, &refseq, None, true, false, true)
        });

        let hp1 = t1.unwrap();
        let hp4 = t4.unwrap();
        assert_eq!(s1.len(), s4.len());
        assert_eq!(f1, f4);
        assert_eq!(hp1.phases, hp4.phases);
        // All 16 + 70 = 86 alignments across all 3 partitions (including partial tail) must be phased!
        assert_eq!(hp1.phased_alignments, 86);

        // Render the INDEL at 52_000 and verify bit-identical pileup + active alt-aligned channels 8 & 9!
        let ins_i = s1.iter().position(|s| s.pos == 52_000).expect("tail INS@52_000");
        let mut img1 = vec![0u8; LR_IMG_BYTES];
        let mut img4 = vec![0u8; LR_IMG_BYTES];
        render_pacbio_pileup_image_with_hp(
            &s1[ins_i],
            &ex1[s1[ins_i].ex_start],
            &refseq,
            &buf,
            Some(&hp1),
            &mut img1,
        );
        render_pacbio_pileup_image_with_hp(
            &s4[ins_i],
            &ex4[s4[ins_i].ex_start],
            &refseq,
            &buf,
            Some(&hp4),
            &mut img4,
        );
        assert_eq!(img1, img4);

        // Verify channel 6 (HP) cleanly separates rows 5..40 (HP=1 -> 127) and rows 40..75 (HP=2 -> 254),
        // AND verify alt-aligned diff channels 8 & 9 are populated and duplicated for biallelic INDEL!
        for r in 5..40 {
            assert_eq!(img1[(r * LR_IMG_W + LR_HALF) * LR_IMG_C + 6], 127);
        }
        for r in 40..75 {
            assert_eq!(img1[(r * LR_IMG_W + LR_HALF) * LR_IMG_C + 6], 254);
        }
        let ch8_ref_px = img1[LR_HALF * LR_IMG_C + 8];
        let ch9_ref_px = img1[LR_HALF * LR_IMG_C + 9];
        assert_eq!(ch8_ref_px, 50);
        assert_eq!(ch9_ref_px, 50);
        let mut ch8_diff_254 = 0usize;
        let mut ch8_match_50 = 0usize;
        for r in 5..75 {
            let p = (r * LR_IMG_W + LR_HALF) * LR_IMG_C;
            assert_eq!(img1[p + 8], img1[p + 9], "biallelic INDEL ch9 must duplicate ch8");
            if img1[p + 8] == 254 {
                ch8_diff_254 += 1;
            } else if img1[p + 8] == 50 {
                ch8_match_50 += 1;
            }
        }
        assert!(ch8_diff_254 >= 30 && ch8_match_50 >= 30, "expected alt-aligned diff signal in ch8/ch9: match={ch8_match_50}, diff={ch8_diff_254}");
    }

    #[test]
    fn ont_preset_spec_sha256_and_thresholds_match_dv110() {
        assert_eq!(LongReadPreset::parse("ont").unwrap(), LongReadPreset::Ont);
        assert_eq!(LongReadPreset::parse("ont_r104").unwrap(), LongReadPreset::Ont);
        assert_eq!(LongReadPreset::parse("ONT-R104").unwrap(), LongReadPreset::Ont);
        assert_eq!(LongReadPreset::Ont.canonical_name(), "ont");
        assert_eq!(LongReadPreset::Ont.default_subdir(), "dv110_ont");
        assert!(!LongReadPreset::Ont.keep_supplementary_alignments());
        assert!(LongReadPreset::Pacbio.keep_supplementary_alignments());
        assert_eq!(LongReadPreset::Ont.min_bq(), 1);
        assert_eq!(LongReadPreset::Pacbio.min_bq(), 10);
        assert_eq!(LongReadPreset::Ont.min_fraction_snps(), 0.1_f32 as f64);
        assert_eq!(LongReadPreset::Ont.indel_min_fraction(1), 0.1_f32 as f64);
        assert_eq!(LongReadPreset::Ont.indel_min_fraction(2), 0.1_f32 as f64);
        assert_eq!(LongReadPreset::Ont.indel_min_fraction(50), 0.1_f32 as f64);
        assert_eq!(LongReadPreset::Ont.sm_snp_gq_threshold(), 9.0);
        assert_eq!(LongReadPreset::Ont.sm_indel_gq_threshold(), 17.0);
        assert!(LongReadPreset::Ont.uses_fuzzy_support_channel());
        assert!(!LongReadPreset::Pacbio.uses_fuzzy_support_channel());

        let spec = LongReadPreset::Ont.model_spec(true);
        assert_eq!(spec.img_h, 100);
        assert_eq!(spec.img_w, 199);
        assert_eq!(spec.img_c, 10);
        assert_eq!(spec.n_classes, 3);
        assert_eq!(spec.sm_in_feats, 106);
        assert_eq!(spec.sm_hidden1, 750);
        assert_eq!(spec.sm_hidden2, 750);
        assert_eq!(LongReadPreset::Ont.img_bytes(), 199_000);

        // Verify pinned SHA-256 constants match official DeepVariant 1.10.0 ONT export
        assert_eq!(
            LongReadPreset::Ont.inc_sha256(),
            "115dd92c177fb0a26ff147dc0a1d3ac753d0cf2affa96829c57afe4545199b13"
        );
        assert_eq!(
            LongReadPreset::Ont.sched_sha256(),
            "76ff67c2d213b2e89e548d1d4ce4e91848e8d83ab91a161a701343ba3039c2bc"
        );
        assert_eq!(
            LongReadPreset::Ont.sm_sha256(),
            "b668d28d2fbca244cee5706c96d9a02c312b071411dedc16a6071f39a953a495"
        );

        // SHA-256 verification rejects tampered ONT model files
        let dir = std::env::temp_dir().join(format!("bmb_ont_sha_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join(LR_ONT_INC_FILE), b"tampered_inc").unwrap();
        fs::write(dir.join(LR_ONT_SCHED_FILE), b"tampered_sched").unwrap();
        fs::write(dir.join(LR_ONT_SM_FILE), b"tampered_sm").unwrap();
        let err = LongReadModelPaths::resolve_with_policy(
            LongReadPreset::Ont,
            Some(&dir),
            true,
            false,
        )
        .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("SHA-256 mismatch"));
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn ont_filters_supplementary_reads_and_applies_uniform_vaf_and_min_bq_1() {
        // 1. Supplementary alignment (`0x800`) is KEPT in PacBio, REJECTED in ONT.
        let seq = vec![b'A'; 100];
        let quals = vec![15u8; 100];
        let cig = [(100u32) << 4];
        let raw_prim = make_raw_bam_record_with_aux(b"r_prim", 100, 0, 60, &cig, &seq, &quals, &[]);
        let raw_supp =
            make_raw_bam_record_with_aux(b"r_supp", 100, 0x800, 60, &cig, &seq, &quals, &[]);
        let mut cig_tmp = Vec::new();
        let mut pb_buf = LongReadBuf::default();
        let mut ont_buf = LongReadBuf::default();
        for raw in [&raw_prim, &raw_supp] {
            let rec = RecordView::new(raw).unwrap();
            filter_and_pack_long_read(rec, &mut cig_tmp, &mut pb_buf, None, false, LongReadPreset::Pacbio)
                .unwrap();
            let rec2 = RecordView::new(raw).unwrap();
            filter_and_pack_long_read(rec2, &mut cig_tmp, &mut ont_buf, None, false, LongReadPreset::Ont)
                .unwrap();
        }
        assert_eq!(pb_buf.reads.len(), 2, "PacBio must keep supplementary 0x800");
        assert_eq!(ont_buf.reads.len(), 1, "ONT must filter out supplementary 0x800");

        // 2. Uniform 0.10 SNP/INDEL VAF threshold + min_bq = 1:
        // Build 29 reads over 300 bp ref ('A' everywhere):
        // - Pos 80: 3 reads with BQ=5 SNP 'C' (VAF = 3/29 = 0.1034 >= 0.10, BQ=5 >= 1 -> ONT accepts; PacBio rejects BQ<10)
        // - Pos 140: 2 reads with 3 bp INS (VAF = 2/29 = 0.0690 < 0.10 -> ONT rejects; PacBio accepts >= 0.05!)
        // - Pos 200: 3 reads with 1 bp INS (VAF = 3/29 = 0.1034 >= 0.10 -> ONT accepts; PacBio rejects < 0.12!)
        let refseq = vec![b'A'; 300];
        let mut buf = LongReadBuf::default();
        for i in 0..29 {
            let mut seq = vec![b'A'; 260];
            let mut q = vec![20u8; 260];
            let mut c = vec![260u32 << 4];
            if i < 3 {
                // Pos 80 -> offset 60 (pos starts at 20), low BQ = 5
                seq[60] = b'C';
                q[60] = 5;
            } else if i < 5 {
                // Pos 140 -> 3bp INS (2/29 = 0.069: < 0.10 ONT, >= 0.05 PacBio)
                seq.insert(121, b'G');
                seq.insert(122, b'T');
                seq.insert(123, b'C');
                q.splice(121..121, [20u8; 3]);
                c = vec![121 << 4, (3 << 4) | 1, 139 << 4];
            } else if i < 8 {
                // Pos 200 -> 1bp INS (3/29 = 0.1034: >= 0.10 ONT, < 0.12 PacBio)
                seq.insert(181, b'G');
                q.insert(181, 20);
                c = vec![181 << 4, (1 << 4) | 1, 79 << 4];
            }
            push_synthetic_read(
                &mut buf,
                format!("ont_r{i}").as_bytes(),
                20,
                &seq,
                &q,
                &c,
                60,
                0,
                0,
                0,
            );
        }
        finalize_long_read_buf(&mut buf);

        let (ont_sites, _, _, _, _) = discover_longread_candidates_for_preset(
            &buf,
            &refseq,
            None,
            LongReadPreset::Ont,
            false,
            false,
            false,
        );
        let ont_pos: Vec<u32> = ont_sites.iter().map(|s| s.pos).collect();
        assert_eq!(ont_pos, vec![80, 200], "ONT keeps BQ=5 SNP@80 and 10.3% 1bp INS@200, drops 6.9% 3bp INS@140");

        let (pb_sites, _, _, _, _) = discover_longread_candidates_for_preset(
            &buf,
            &refseq,
            None,
            LongReadPreset::Pacbio,
            false,
            false,
            false,
        );
        let pb_pos: Vec<u32> = pb_sites.iter().map(|s| s.pos).collect();
        assert_eq!(pb_pos, vec![140], "PacBio keeps 6.9% 3bp INS@140, drops BQ=5 SNP@80 and 10.3% 1bp INS@200");
    }

    #[test]
    fn fuzzy_support_channel_matches_upstream_exact_fuzzy_ref_and_phase_rules() {
        // Color mapping check (`SupportsAltColor` with default alphas 1.0/0.6/0.6)
        assert_eq!(fuzzy_supports_alt_color(FUZZY_SUPPORT_REF_OR_NONE), 152);
        assert_eq!(fuzzy_supports_alt_color(FUZZY_SUPPORT_EXACT), 254);
        assert_eq!(fuzzy_supports_alt_color(FUZZY_SUPPORT_ONE_BP_DIFF), 228);
        assert_eq!(fuzzy_supports_alt_color(FUZZY_SUPPORT_TWO_BP_DIFF), 203);
        assert_eq!(fuzzy_supports_alt_color(FUZZY_SUPPORT_OTHER_ALT), 152);

        // Candidate: REF len = 1 ("A"), alts:
        //   alt0: 1bp INS ("AT", len=2), phase 1
        //   alt1: 2bp INS ("ATT", len=3), phase 1
        //   alt2: 3bp INS ("ATTT", len=4), phase 1
        //   alt3: 5bp INS ("ATTTTT", len=6), phase 1
        let alt_lens = [2usize, 3, 4, 6];
        let alt_phases = [1u8, 1, 1, 1];

        // Image for alt0 (len 2, phase 1):
        // 1. Exact alt0 support -> 1 (254) regardless of HP
        assert_eq!(
            compute_fuzzy_read_support(1, &alt_lens, &[0], &alt_phases, 2, Some(0), false),
            FUZZY_SUPPORT_EXACT
        );
        // 2. alt1 (len 3, diff=1) on same phase (HP=1) -> 10 (228)
        assert_eq!(
            compute_fuzzy_read_support(1, &alt_lens, &[0], &alt_phases, 1, Some(1), false),
            FUZZY_SUPPORT_ONE_BP_DIFF
        );
        // 3. alt1 (len 3, diff=1) on unphased read (HP=0) -> 10 (228)
        assert_eq!(
            compute_fuzzy_read_support(1, &alt_lens, &[0], &alt_phases, 0, Some(1), false),
            FUZZY_SUPPORT_ONE_BP_DIFF
        );
        // 4. alt1 (len 3, diff=1) on OPPOSITE phase (HP=2 != alt_phase 1) -> 0 (152; upstream
        //    `ReadSupportsAlt` discards code 2 for ordinary non-fuzzy alts and returns 0)
        assert_eq!(
            compute_fuzzy_read_support(1, &alt_lens, &[0], &alt_phases, 2, Some(1), false),
            FUZZY_SUPPORT_REF_OR_NONE
        );
        // 5. alt2 (len 4, diff=2) on same phase (HP=1) -> 9 (203)
        assert_eq!(
            compute_fuzzy_read_support(1, &alt_lens, &[0], &alt_phases, 1, Some(2), false),
            FUZZY_SUPPORT_TWO_BP_DIFF
        );
        // 6. alt3 (len 6, diff=4) on same phase (HP=1) -> 0 (152, non-fuzzy ordinary alt)
        assert_eq!(
            compute_fuzzy_read_support(1, &alt_lens, &[0], &alt_phases, 1, Some(3), false),
            FUZZY_SUPPORT_REF_OR_NONE
        );
        // 7. REF read (len=1, diff=|2-1|=1) on same phase (HP=1) -> 10 (228)!
        assert_eq!(
            compute_fuzzy_read_support(1, &alt_lens, &[0], &alt_phases, 1, None, true),
            FUZZY_SUPPORT_ONE_BP_DIFF
        );
        // 8. REF read (len=1) on opposite phase (HP=2) -> 0 (152)!
        assert_eq!(
            compute_fuzzy_read_support(1, &alt_lens, &[0], &alt_phases, 2, None, true),
            FUZZY_SUPPORT_REF_OR_NONE
        );
        // 9. REF read against 2bp INS alt1 (len=3, diff=|3-1|=2) on same phase (HP=1) -> 9 (203)!
        assert_eq!(
            compute_fuzzy_read_support(1, &alt_lens, &[1], &alt_phases, 1, None, true),
            FUZZY_SUPPORT_TWO_BP_DIFF
        );
        // 10. REF read against 3bp INS alt2 (len=4, diff=3) on same phase -> 0 (152)!
        assert_eq!(
            compute_fuzzy_read_support(1, &alt_lens, &[2], &alt_phases, 1, None, true),
            FUZZY_SUPPORT_REF_OR_NONE
        );
        // 11. Unphased alt (`alt_phase = 0`) allows fuzzy match even when read has HP=2.
        assert_eq!(
            compute_fuzzy_read_support(1, &alt_lens, &[0], &[0, 0, 0, 0], 2, Some(1), false),
            FUZZY_SUPPORT_ONE_BP_DIFF
        );
        // 12. Uncalled allele (`matched_alt = None, supports_ref = false`) -> 0 (152).
        assert_eq!(
            compute_fuzzy_read_support(1, &alt_lens, &[0], &alt_phases, 1, None, false),
            FUZZY_SUPPORT_REF_OR_NONE
        );
    }

    #[test]
    fn ont_pileup_renders_100x199x10_with_channel25_and_direct_phasing_alt_ps() {
        // End-to-end ONT test: 2000 bp contig with:
        // - Two het SNPs at 400 ('G') and 1400 ('C') defining HP=1 vs HP=2 via DirectPhasing.
        // - A 1bp insertion ('AT') at pos 900 supported by 5 reads on the HP-A haplotype,
        //   plus 1 HP-A read mis-called as REF (fuzzy 1bp match -> 228!),
        //   plus 2 HP-A reads with a 2bp insertion ('ATT') (fuzzy 1bp match to 1bp INS -> 228!),
        //   plus 8 HP-B reads supporting REF (opposite phase -> 152!).
        let refseq = vec![b'A'; 2000];
        let mut buf = LongReadBuf::default();

        // 8 reads on haplotype A (SNPs at 400='G', 1400='C'):
        //   - 5 reads carry 1bp INS ('T') at pos 900
        //   - 2 reads carry 2bp INS ('TT') at pos 900 (also forms candidate alt1!)
        //   - 1 read carries REF at pos 900 (simulating homopolymer error on hap A)
        for i in 0..8 {
            let mut seq = vec![b'A'; 1800];
            seq[300] = b'G'; // pos 400 (read starts at 100)
            seq[1300] = b'C'; // pos 1400
            let (cig, quals) = if i < 5 {
                seq.insert(801, b'T');
                (vec![801 << 4, (1 << 4) | 1, 999 << 4], vec![20u8; 1801])
            } else if i < 7 {
                seq.splice(801..801, *b"TT");
                (vec![801 << 4, (2 << 4) | 1, 999 << 4], vec![20u8; 1802])
            } else {
                (vec![1800 << 4], vec![20u8; 1800])
            };
            push_synthetic_read(
                &mut buf,
                format!("hapA_{i}").as_bytes(),
                100,
                &seq,
                &quals,
                &cig,
                60,
                0,
                0,
                0,
            );
        }
        // 8 reads on haplotype B (all REF at 400, 900, 1400)
        for i in 0..8 {
            let seq = vec![b'A'; 1800];
            push_synthetic_read(
                &mut buf,
                format!("hapB_{i}").as_bytes(),
                100,
                &seq,
                &[20u8; 1800],
                &[1800 << 4],
                60,
                1,
                0,
                0,
            );
        }
        finalize_long_read_buf(&mut buf);

        let (sites, examples, _, _, hp_opt) = discover_longread_candidates_for_preset(
            &buf,
            &refseq,
            None,
            LongReadPreset::Ont,
            true,
            false,
            true,
        );
        let hp_table = hp_opt.expect("DirectPhasing enabled");
        assert_eq!(hp_table.phased_alignments, 16);

        // Verify site at 900 has both 1bp INS ("AT") and 2bp INS ("ATT")
        let s_idx = sites.iter().position(|s| s.pos == 900).expect("site@900");
        let st = &sites[s_idx];
        assert_eq!(st.alts.len(), 2);
        assert_eq!(st.alts[0].vcf_alt, b"AT");
        assert_eq!(st.alts[1].vcf_alt, b"ATT");

        // Verify ALT_PS inferred from DirectPhasing:
        // alt0 ("AT"): 5 reads on hap A, 0 on hap B -> diff = 5 > 3 -> phased to hap A!
        // alt1 ("ATT"): 2 reads on hap A, 0 on hap B -> diff = 2 <= 3 -> phase 0!
        let alt_ps = hp_table.alt_phases_for_site(s_idx);
        assert_eq!(alt_ps.len(), 2);
        let hap_a_phase = hp_table.hp_for_site_read(900, 0);
        assert!(hap_a_phase == 1 || hap_a_phase == 2);
        assert_eq!(alt_ps[0], hap_a_phase, "1bp INS alt0 (5 vs 0) must get hap A phase");
        assert_eq!(alt_ps[1], 0, "2bp INS alt1 (2 vs 0 <= 3) must remain phase 0");

        // Also verify direct-phased SNP at 400 got ALT_PS from DirectPhasing::phased_variants()!
        let snp_idx = sites.iter().position(|s| s.pos == 400).expect("snp@400");
        assert_eq!(hp_table.alt_phases_for_site(snp_idx), &[hap_a_phase]);

        // Render ONT 100 x 199 x 10 pileup for alt0 ("AT", biallelic example)
        let ex0 = &examples[st.ex_start];
        let mut img = vec![0u8; LR_ONT_IMG_BYTES];
        render_ont_pileup_image_with_phasing(
            st,
            ex0,
            &refseq,
            &buf,
            Some(&hp_table),
            alt_ps,
            &mut img,
        );
        let px = |r: usize, c: usize, ch: usize| img[(r * LR_ONT_IMG_W + c) * LR_IMG_C + ch];

        // Reference band rows 0..5: Channel 25 FillRefBase = SupportsAltColor(0) = 152!
        for r in 0..LR_REF_H {
            assert_eq!(px(r, LR_ONT_HALF, 7), 152, "ONT ref row ch7 must be 152");
            assert_eq!(px(r, LR_ONT_HALF, 8), 50, "INDEL alt1 diff ref band");
            assert_eq!(px(r, LR_ONT_HALF, 9), 50, "INDEL alt2 diff ref band");
        }

        // Across the 16 rendered read rows (rows 5..21):
        // - 5 hap-A exact 1bp-INS reads -> ch4=254, ch7=254
        // - 3 hap-A fuzzy reads (2x 2bp-INS + 1x REF on hap A!) -> ch4=152, ch7=228
        // - 8 hap-B REF reads (opposite phase!) -> ch4=152, ch7=152
        let mut n_exact = 0usize;
        let mut n_fuzzy_1bp = 0usize;
        let mut n_unsup = 0usize;
        for r in 5..21 {
            let c4 = px(r, LR_ONT_HALF, 4);
            let c7 = px(r, LR_ONT_HALF, 7);
            match (c4, c7) {
                (254, 254) => n_exact += 1,
                (152, 228) => n_fuzzy_1bp += 1,
                (152, 152) => n_unsup += 1,
                other => panic!("unexpected (ch4, ch7)={other:?} at row {r}"),
            }
        }
        assert_eq!(n_exact, 5, "5 exact 1bp-INS reads");
        assert_eq!(n_fuzzy_1bp, 3, "2x 2bp-INS + 1x same-phase REF read fuzzy-matched at 228");
        assert_eq!(n_unsup, 8, "8 opposite-phase REF reads remain 152");
    }

    #[test]
    fn adjacent_indels_supersede_preceding_op_without_double_counting_depth() {
        // Upstream `AlleleCounter::AddReadAlleles` (`allelecounter.cc:489-492`) skips
        // an observation when the immediately following observation shares its position
        // (e.g. `202M1I103D854M` -> the trailing `D` supersedes `1I`, counting DP once).
        let refseq = vec![b'A'; 400];
        let mut buf = LongReadBuf::default();
        // 10 reads total covering pos 100:
        // - 6 REF reads (`200M` starting at pos 50)
        // - 4 reads with `51M 1I 3D 146M` starting at pos 50:
        //     51M ends at rp=101 (pos 100 superseded by 1I),
        //     1I anchors at pos 100 (superseded by immediately following 3D!),
        //     3D anchors at pos 100 (survives and counts ONCE!).
        for i in 0..6 {
            let seq = vec![b'A'; 200];
            let q = vec![25u8; 200];
            let cig = [200u32 << 4];
            push_synthetic_read(&mut buf, format!("ref_{i}").as_bytes(), 50, &seq, &q, &cig, 60, 0, 0, 0);
        }
        for i in 0..4 {
            let mut seq = vec![b'A'; 198]; // 51 + 1 + 146
            seq[51] = b'G'; // inserted base (superseded by trailing 3D)
            let q = vec![25u8; 198];
            let cig = [51u32 << 4, (1u32 << 4) | 1, (3u32 << 4) | 2, 146u32 << 4];
            push_synthetic_read(&mut buf, format!("adj_{i}").as_bytes(), 50, &seq, &q, &cig, 60, 0, 0, 0);
        }
        finalize_long_read_buf(&mut buf);

        // 1. `classify_read_at_site` must report the surviving `Del(len=3)`, NOT `Ins(len=1)`.
        let adj_rd = buf.reads.iter().find(|r| r.n_cig == 4).unwrap();
        let obs = classify_read_at_site(
            adj_rd,
            buf.seq_slice(adj_rd),
            buf.qual_slice(adj_rd),
            buf.cig_slice(adj_rd),
            &refseq,
            100,
        );
        assert!(
            matches!(obs, ReadSiteObs::Del { len: 3, .. }),
            "expected Del(len=3) superseding 1I, got {obs:?}"
        );

        // 2. Main candidate discovery must count DP == 10 (NOT 14) and emit ONLY the 3bp deletion.
        let (sites, _, _, _, _) = discover_longread_candidates_for_preset(
            &buf,
            &refseq,
            None,
            LongReadPreset::Ont,
            false,
            false,
            false,
        );
        assert_eq!(sites.len(), 1);
        assert_eq!(sites[0].pos, 100);
        assert_eq!(sites[0].dp, 10, "adjacent 1I3D must not double-count DP");
        assert_eq!(sites[0].alts.len(), 1, "superseded 1I must not become a candidate alt");
        assert_eq!(sites[0].alts[0].kind, 2);
        assert_eq!(sites[0].alts[0].indel_len, -3);
        assert_eq!(sites[0].alts[0].stat.cnt, 4);

        // 3. Flank phasing discovery must also avoid double-counting DP and emit only the 3bp deletion.
        let core_idx: Vec<usize> = (0..buf.reads.len()).collect();
        let flank_sites = discover_flank_phasing_sites(
            &core_idx,
            &buf,
            &refseq,
            50,
            250,
            LongReadPreset::Ont,
        );
        assert_eq!(flank_sites.len(), 1);
        assert_eq!(flank_sites[0].pos, 100);
        assert_eq!(flank_sites[0].end_pos, 104);
        assert_eq!(flank_sites[0].num_called_alleles, 1);
        assert!(!flank_sites[0].is_pure_snp);
    }
}
