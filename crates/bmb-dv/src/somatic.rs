//! Track 2 Native Somatic DeepSomatic 1.10.0 caller (BAM-in paired
//! tumor-normal `200x221x7` Inception-v3 + WGS 94-feature Small Model MLP, plus
//! tumor-only WGS/WES `100x221x8` Inception-v3 with Channel 8 `allele_frequency`
//! from a clean-room PON/population VCF loader; zero `unsafe`).
//!
//! Invoked via `bmb somatic deepsomatic`:
//! 1. Resolves DeepSomatic 1.10.0 folded WGS/WES paired or tumor-only model
//!    weights (plus the 94-feature WGS Small Model MLP in paired WGS mode unless
//!    `--no-small-model` is set), verifies their SHA-256 digests in a single
//!    pass into a private (`0o700`) staging snapshot, and loads them into
//!    [`bmb_gpu::dv::DvEngine::load_with_spec`].
//! 2. Validates tumor BAM, optional normal BAM (paired mode) or population/PON
//!    VCF (`--tumor-only` mode), reference FASTA, and optional target BED
//!    headers (matching contig names/lengths, non-empty target intersection,
//!    distinct tumor/normal inputs) and loads reads per contig from BAM (using
//!    BAI index via [`bmb_io::bam_query::BamQuery`] when present, or parallel
//!    BGZF streaming via [`bmb_io::bamstream::BamStream`] otherwise).
//! 3. Runs joint tumor + normal (paired) or single-sample tumor (`--tumor-only`)
//!    De Bruijn haplotype assembly and banded Smith-Waterman local realignment
//!    (reusing [`crate::prep`]).
//! 4. Discovers candidate sites on tumor reads (`min_count=2`, paired
//!    `min_fraction_snps=0.029`, `min_fraction_indels=0.05`; tumor-only
//!    `min_fraction_snps=0.05`, `min_fraction_indels=0.07`), applies
//!    DeepSomatic's normal non-target filter in paired mode (`max_fraction=0.5`
//!    at positive normal depth `DP >= 1`), captures paired-normal
//!    `NDP`/`NAD`/`NAF` (paired) or haplotype-matched population `INFO/AF`
//!    (tumor-only), and extracts exact 94-feature Small Model vectors when
//!    enabled.
//! 5. Runs the GPU Small Model MLP (paired WGS default) to resolve
//!    high-confidence candidates (`GQ >= 31` SNP, `GQ >= 29` INDEL), then
//!    renders exact `200 x 221 x 7` paired stacked pileups (rows `0..100`
//!    NORMAL, rows `100..200` TUMOR, channels `[1, 2, 3, 4, 5, 6, 19]`) or
//!    `100 x 221 x 8` tumor-only pileups (rows `0..5` reference, `5..100` TUMOR,
//!    channels `[1, 2, 3, 4, 5, 6, 19, 8]`) and runs double-buffered async GPU
//!    Inception-v3 inference on unresolved sites.
//! 6. Applies upstream `r1.10` `WriteSomatic` 3-class postprocessing
//!    (`0/0 -> 0/0 RefCall`, `1/1 -> 1/1 PASS/LowQual`, all other non-missing
//!    genotypes including `0/1`, `1/2`, `2/2` -> `0/0 GERMLINE`) with
//!    `NDP`/`NAD`/`NAF` FORMAT fields in paired mode (omitted in tumor-only
//!    mode) and publishes BGZF `.vcf.gz` + `.tbi` (or `.vcf`) from a private
//!    `0o700` staging directory under an advisory lock.

use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc::sync_channel;
use std::time::Instant;

use bmb_gpu::dv::{DvEngine, DvModelSpec, dv_is_available};
use bmb_io::bam::{Header, RecordView};
use bmb_io::bam_query::BamQuery;
use bmb_io::bamstream::BamStream;
use bmb_io::bgzf::BgzfReader;
use bmb_io::fasta::Fasta;
use bmb_io::gzip::GzReader;
use bmb_io::htsjdk_index::write_tbi_htsjdk_vcf;
use bmb_io::tabix::Tabix;
use bmb_io::vcf::parse_line as parse_vcf_line;
use rayon::prelude::*;

use crate::call::{
    VcfOut, acquire_output_lock, base_color, low_bq_at_site, pass2_workers, publish_vcf_pair,
    read_supports_allele, simplify_alleles, write_vaf,
};
use crate::index::{base_to_2bit, bit2_to_ascii, compute_fasta_sha256, digest_hex, sha256_bytes};
use crate::prep::{
    AltAllele, BaseStat, CompactRead, Example, READ_LOOKBACK, Site, indel_allele_anchor,
    map_stripes, match_end_superseded, realign_sorted_reads_in_place, stripe_width,
    unpack_base_ascii, unpack_bq,
};

pub const DS_IMG_H: usize = 200;
pub const DS_SAMPLE_H: usize = 100;
pub const DS_IMG_W: usize = 221;
pub const DS_IMG_C: usize = 7;
pub const DS_SAMPLE_BYTES: usize = DS_SAMPLE_H * DS_IMG_W * DS_IMG_C;
pub const DS_IMG_BYTES: usize = DS_IMG_H * DS_IMG_W * DS_IMG_C;
/// DeepSomatic 1.10.0 tumor-only pileup geometry (`100 x 221 x 8`, channels `[1, 2, 3, 4, 5, 6, 19, 8]`).
pub const DS_TO_IMG_H: usize = 100;
pub const DS_TO_IMG_C: usize = 8;
pub const DS_TO_IMG_BYTES: usize = DS_TO_IMG_H * DS_IMG_W * DS_TO_IMG_C;
/// Upstream `pileup_image.py:72`: `min_non_zero_allele_frequency = 0.00001`.
pub const DS_MIN_NON_ZERO_AF: f32 = 0.00001;

pub const DS_WGS_INC_FILE: &str = "ds110_wgs_inception_v3_folded.bin";
pub const DS_WGS_SCHED_FILE: &str = "ds110_wgs_schedule.txt";
pub const DS_WGS_SM_FILE: &str = "small_model_deepsomatic_wgs_1.10.0.bin";
pub const DS_WGS_INC_SHA256: &str =
    "ba1573ce7844817e14d3b6b650661baf0875ce61acc4cf49db12579fbafd2ce7";
pub const DS_WGS_SCHED_SHA256: &str =
    "76ff67c2d213b2e89e548d1d4ce4e91848e8d83ab91a161a701343ba3039c2bc";
pub const DS_WGS_SM_SHA256: &str =
    "dddd12095ec58ec8a37355b806e73137e0ab07bcb3a4517a44a399ec6d8a6037";
pub const DS_WGS_SM_FEATS: usize = 94;
pub const DS_WGS_SM_HIDDEN1: usize = 750;
pub const DS_WGS_SM_HIDDEN2: usize = 750;
/// Official DeepSomatic 1.10.0 WGS Small Model GQ thresholds (`model.example_info.json`).
pub const DS_WGS_SM_SNP_GQ_THRESHOLD: f64 = 31.0;
pub const DS_WGS_SM_INDEL_GQ_THRESHOLD: f64 = 29.0;
/// Official DeepSomatic 1.10.0 WGS Small Model VAF context window (`-25..=+25` = 51 bp).
pub const DS_SM_VAF_CONTEXT_WINDOW: usize = 51;
const DS_SM_PILE_HALO: u32 = (DS_SM_VAF_CONTEXT_WINDOW / 2) as u32;
const _: () = assert!(DS_SM_VAF_CONTEXT_WINDOW % 2 == 1);
const _: () = assert!(DS_WGS_SM_FEATS == 43 + DS_SM_VAF_CONTEXT_WINDOW);
/// DeepVariant/DeepSomatic `partition_size` (1000 bp tile boundary for VAF context).
const DS_PARTITION_BP: u32 = 1000;

pub const DS_WES_INC_FILE: &str = "ds110_wes_inception_v3_folded.bin";
pub const DS_WES_SCHED_FILE: &str = "ds110_wes_schedule.txt";
pub const DS_WES_INC_SHA256: &str =
    "bfffcd3639635404ae22f194ad810f30ef4fc02f3fa49a8b4b80c9de919b5eda";
pub const DS_WES_SCHED_SHA256: &str =
    "76ff67c2d213b2e89e548d1d4ce4e91848e8d83ab91a161a701343ba3039c2bc";

pub const DS_WGS_TO_INC_FILE: &str = "ds110_wgs_to_inception_v3_folded.bin";
pub const DS_WGS_TO_SCHED_FILE: &str = "ds110_wgs_to_schedule.txt";
pub const DS_WGS_TO_INC_SHA256: &str =
    "8c5d8de8cd0eea9ae3afc54290b9062146a43653dc23b3b2bbf36f6482aca97e";
pub const DS_WGS_TO_SCHED_SHA256: &str =
    "76ff67c2d213b2e89e548d1d4ce4e91848e8d83ab91a161a701343ba3039c2bc";

pub const DS_WES_TO_INC_FILE: &str = "ds110_wes_to_inception_v3_folded.bin";
pub const DS_WES_TO_SCHED_FILE: &str = "ds110_wes_to_schedule.txt";
pub const DS_WES_TO_INC_SHA256: &str =
    "c6f8de7136794b787e9b9955e775317bc4226238f7d7e484129d58e7fe765662";
pub const DS_WES_TO_SCHED_SHA256: &str =
    "76ff67c2d213b2e89e548d1d4ce4e91848e8d83ab91a161a701343ba3039c2bc";

/// Official DeepSomatic 1.10.0 candidate discovery thresholds (`model.example_info.json`).
/// Tumor-only fractions use `f32`-promoted values (`0.05f32 as f64`, `0.07f32 as f64`)
/// matching upstream protobuf `float` promoted to `double` in `variant_calling_multisample.cc`.
pub const DS_MIN_COUNT_SNPS: u16 = 2;
pub const DS_MIN_COUNT_INDELS: u16 = 2;
pub const DS_MIN_FRACTION_SNPS: f64 = 0.029;
pub const DS_MIN_FRACTION_INDELS: f64 = 0.05;
pub const DS_TO_MIN_FRACTION_SNPS: f64 = 0.05f32 as f64;
pub const DS_TO_MIN_FRACTION_INDELS: f64 = 0.07f32 as f64;
pub const DS_MAX_FRACTION_NON_TARGET_SNPS: f64 = 0.5;
pub const DS_MAX_FRACTION_NON_TARGET_INDELS: f64 = 0.5;
pub const DS_QUAL_FILTER: f64 = 1.0;

/// Padding (bp) around target BED intervals when querying reads from BAM so
/// boundary reads remain available for local realignment and pileup context.
const TARGET_READ_PAD: u32 = 500;
/// Maximum BAI coordinate supported by `BamQuery` (2^29).
const BAI_MAX_COORD: u32 = 1 << 29;
/// BAM flag mask rejected by DeepSomatic `ReadRequirements`:
/// unmapped (0x4), secondary (0x100), QC-fail (0x200), duplicate (0x400), supplementary (0x800).
const BAM_REJECT_FLAGS: u16 = 0x4 | 0x100 | 0x200 | 0x400 | 0x800;
/// Maximum unindexed BAM file size (bytes) allowed for multi-contig runs without
/// a `.bai` index before requiring indexing to prevent unbounded RAM usage.
const MAX_UNINDEXED_MULTI_CONTIG_BAM_BYTES: u64 = 2 << 30;
/// Maximum unindexed population/PON VCF file size (bytes) allowed for multi-contig
/// runs without a `.tbi` tabix index to prevent unbounded RAM usage.
const MAX_UNINDEXED_MULTI_CONTIG_PON_BYTES: u64 = 2 << 30;
/// Maximum short-read length supported by `prep` local assembly & realignment.
const MAX_REALIGN_READ_LEN: usize = 160;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DeepSomaticPreset {
    Wgs,
    Wes,
    WgsTumorOnly,
    WesTumorOnly,
}

impl DeepSomaticPreset {
    /// Whether this preset runs single-sample tumor-only mode (`100x221x8` with
    /// Channel 8 `allele_frequency`).
    pub const fn is_tumor_only(self) -> bool {
        matches!(self, Self::WgsTumorOnly | Self::WesTumorOnly)
    }

    /// Whether this preset ships an official DeepSomatic 1.10.0 Small Model MLP.
    pub const fn has_small_model(self) -> bool {
        matches!(self, Self::Wgs)
    }

    pub const fn img_h(self) -> usize {
        if self.is_tumor_only() { DS_TO_IMG_H } else { DS_IMG_H }
    }

    pub const fn img_c(self) -> usize {
        if self.is_tumor_only() { DS_TO_IMG_C } else { DS_IMG_C }
    }

    pub const fn img_bytes(self) -> usize {
        if self.is_tumor_only() {
            DS_TO_IMG_BYTES
        } else {
            DS_IMG_BYTES
        }
    }

    pub const fn min_fraction_snps(self) -> f64 {
        if self.is_tumor_only() {
            DS_TO_MIN_FRACTION_SNPS
        } else {
            DS_MIN_FRACTION_SNPS
        }
    }

    pub const fn min_fraction_indels(self) -> f64 {
        if self.is_tumor_only() {
            DS_TO_MIN_FRACTION_INDELS
        } else {
            DS_MIN_FRACTION_INDELS
        }
    }

    /// Default model geometry for this preset (paired WGS enables the 94-feature
    /// Small Model; WES and Tumor-Only presets have no Small Model).
    pub const fn model_spec(self) -> DvModelSpec {
        self.model_spec_with_small_model(true)
    }

    /// Model geometry with explicit Small Model toggle (`use_small_model = false`
    /// disables the paired WGS Small Model for `--no-small-model` full Inception-v3 mode).
    pub const fn model_spec_with_small_model(self, use_small_model: bool) -> DvModelSpec {
        let enable_sm = use_small_model && self.has_small_model();
        DvModelSpec {
            img_h: self.img_h(),
            img_w: DS_IMG_W,
            img_c: self.img_c(),
            n_classes: 3,
            sm_in_feats: if enable_sm { DS_WGS_SM_FEATS } else { 0 },
            sm_hidden1: if enable_sm { DS_WGS_SM_HIDDEN1 } else { 0 },
            sm_hidden2: if enable_sm { DS_WGS_SM_HIDDEN2 } else { 0 },
        }
    }

    /// Official DeepSomatic 1.10.0 `model.example_info.json` setting:
    /// `true` for paired WGS; `false` (default) for WES, WGS_TUMOR_ONLY, and WES_TUMOR_ONLY.
    pub const fn sort_by_alt_allele_support(self) -> bool {
        matches!(self, Self::Wgs)
    }

    pub const fn inc_file(self) -> &'static str {
        match self {
            Self::Wgs => DS_WGS_INC_FILE,
            Self::Wes => DS_WES_INC_FILE,
            Self::WgsTumorOnly => DS_WGS_TO_INC_FILE,
            Self::WesTumorOnly => DS_WES_TO_INC_FILE,
        }
    }

    pub const fn sched_file(self) -> &'static str {
        match self {
            Self::Wgs => DS_WGS_SCHED_FILE,
            Self::Wes => DS_WES_SCHED_FILE,
            Self::WgsTumorOnly => DS_WGS_TO_SCHED_FILE,
            Self::WesTumorOnly => DS_WES_TO_SCHED_FILE,
        }
    }

    pub const fn sm_file(self) -> Option<&'static str> {
        match self {
            Self::Wgs => Some(DS_WGS_SM_FILE),
            Self::Wes | Self::WgsTumorOnly | Self::WesTumorOnly => None,
        }
    }

    pub const fn inc_sha256(self) -> &'static str {
        match self {
            Self::Wgs => DS_WGS_INC_SHA256,
            Self::Wes => DS_WES_INC_SHA256,
            Self::WgsTumorOnly => DS_WGS_TO_INC_SHA256,
            Self::WesTumorOnly => DS_WES_TO_INC_SHA256,
        }
    }

    pub const fn sched_sha256(self) -> &'static str {
        match self {
            Self::Wgs => DS_WGS_SCHED_SHA256,
            Self::Wes => DS_WES_SCHED_SHA256,
            Self::WgsTumorOnly => DS_WGS_TO_SCHED_SHA256,
            Self::WesTumorOnly => DS_WES_TO_SCHED_SHA256,
        }
    }

    pub const fn sm_sha256(self) -> Option<&'static str> {
        match self {
            Self::Wgs => Some(DS_WGS_SM_SHA256),
            Self::Wes | Self::WgsTumorOnly | Self::WesTumorOnly => None,
        }
    }

    pub const fn default_subdir(self) -> &'static str {
        match self {
            Self::Wgs => "ds110_wgs",
            Self::Wes => "ds110_wes",
            Self::WgsTumorOnly => "ds110_wgs_tumor_only",
            Self::WesTumorOnly => "ds110_wes_tumor_only",
        }
    }

    pub const fn label(self) -> &'static str {
        match self {
            Self::Wgs => "WGS",
            Self::Wes => "WES",
            Self::WgsTumorOnly => "WGS_TUMOR_ONLY",
            Self::WesTumorOnly => "WES_TUMOR_ONLY",
        }
    }
}

#[derive(Debug, Clone)]
pub struct DeepSomaticModelPaths {
    pub preset: DeepSomaticPreset,
    pub inc_weights: PathBuf,
    pub schedule: PathBuf,
    pub sm_weights: Option<PathBuf>,
}

impl DeepSomaticModelPaths {
    /// Resolve and verify DeepSomatic 1.10.0 model files from `--model-dir`,
    /// `$BMB_DS_MODEL_DIR`, or
    /// `$HOME/.cache/bmb/models/{ds110_wgs|ds110_wes|ds110_wgs_tumor_only|ds110_wes_tumor_only}`.
    ///
    /// Verifies each file's SHA-256 against the pinned DeepSomatic 1.10.0 export
    /// unless `BMB_DV_ALLOW_CUSTOM_MODELS=1` (or `true`) is explicitly set.
    pub fn resolve(preset: DeepSomaticPreset, model_dir: Option<&Path>) -> io::Result<Self> {
        Self::resolve_with_small_model(preset, model_dir, true)
    }

    /// Resolve and verify DeepSomatic 1.10.0 model files with explicit Small Model toggle.
    pub fn resolve_with_small_model(
        preset: DeepSomaticPreset,
        model_dir: Option<&Path>,
        use_small_model: bool,
    ) -> io::Result<Self> {
        let allow_custom = custom_models_allowed();
        Self::resolve_with_policy(preset, model_dir, use_small_model, allow_custom)
    }

    /// Locate DeepSomatic 1.10.0 model files without hashing (used before
    /// single-pass verified snapshot creation).
    fn resolve_paths(
        preset: DeepSomaticPreset,
        model_dir: Option<&Path>,
        use_small_model: bool,
    ) -> io::Result<Self> {
        let dir = if let Some(d) = model_dir {
            d.to_path_buf()
        } else if let Ok(env_d) = std::env::var("BMB_DS_MODEL_DIR") {
            PathBuf::from(env_d)
        } else if let Ok(home) = std::env::var("HOME") {
            PathBuf::from(home)
                .join(".cache/bmb/models")
                .join(preset.default_subdir())
        } else {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!(
                    "cannot locate DeepSomatic {} model directory; pass --model-dir or set BMB_DS_MODEL_DIR",
                    preset.label()
                ),
            ));
        };
        let inc_weights = dir.join(preset.inc_file());
        let schedule = dir.join(preset.sched_file());
        let sm_weights = if use_small_model {
            preset.sm_file().map(|f| dir.join(f))
        } else {
            None
        };
        for (label, p) in [
            ("Inception-v3 weights", &inc_weights),
            ("Inception-v3 schedule", &schedule),
        ] {
            if !p.exists() {
                return Err(io::Error::new(
                    io::ErrorKind::NotFound,
                    format!(
                        "missing DeepSomatic 1.10.0 {} {label}: {} (pass --model-dir or set BMB_DS_MODEL_DIR)",
                        preset.label(),
                        p.display()
                    ),
                ));
            }
        }
        if let Some(sm) = &sm_weights
            && !sm.exists()
        {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!(
                    "missing DeepSomatic 1.10.0 {} Small Model weights: {} (pass --model-dir, set BMB_DS_MODEL_DIR, or pass --no-small-model)",
                    preset.label(),
                    sm.display()
                ),
            ));
        }
        Ok(Self {
            preset,
            inc_weights,
            schedule,
            sm_weights,
        })
    }

    fn resolve_with_policy(
        preset: DeepSomaticPreset,
        model_dir: Option<&Path>,
        use_small_model: bool,
        allow_custom: bool,
    ) -> io::Result<Self> {
        let resolved = Self::resolve_paths(preset, model_dir, use_small_model)?;
        if !allow_custom {
            for (label, p, expected_sha) in [
                ("Inception-v3 weights", &resolved.inc_weights, preset.inc_sha256()),
                ("Inception-v3 schedule", &resolved.schedule, preset.sched_sha256()),
            ] {
                let actual = digest_hex(&compute_fasta_sha256(p)?);
                if actual != expected_sha {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "DeepSomatic 1.10.0 {} {label} SHA-256 mismatch for {}: got {actual}, expected {expected_sha} (set BMB_DV_ALLOW_CUSTOM_MODELS=1 to override)",
                            preset.label(),
                            p.display()
                        ),
                    ));
                }
            }
            if let (Some(sm), Some(expected_sha)) = (&resolved.sm_weights, preset.sm_sha256()) {
                let actual = digest_hex(&compute_fasta_sha256(sm)?);
                if actual != expected_sha {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "DeepSomatic 1.10.0 {} Small Model weights SHA-256 mismatch for {}: got {actual}, expected {expected_sha} (set BMB_DV_ALLOW_CUSTOM_MODELS=1 to override)",
                            preset.label(),
                            sm.display()
                        ),
                    ));
                }
            }
        }
        Ok(resolved)
    }
}

fn custom_models_allowed() -> bool {
    std::env::var("BMB_DV_ALLOW_CUSTOM_MODELS")
        .map(|v| v == "1" || v.eq_ignore_ascii_case("true"))
        .unwrap_or(false)
}

/// Verified snapshot of DeepSomatic 1.10.0 model bytes materialized in a
/// private (`0o700`) staging directory so `DvEngine::load_with_spec` opens the
/// exact bytes whose SHA-256 digests were verified.
#[derive(Debug)]
struct VerifiedSomaticModelSnapshot {
    dir: PathBuf,
    paths: DeepSomaticModelPaths,
}

impl VerifiedSomaticModelSnapshot {
    fn create(models: &DeepSomaticModelPaths, parent_dir: &Path) -> io::Result<Self> {
        Self::create_with_policy(models, parent_dir, custom_models_allowed())
    }

    fn create_with_policy(
        models: &DeepSomaticModelPaths,
        parent_dir: &Path,
        allow_custom: bool,
    ) -> io::Result<Self> {
        static NEXT_SEQ: AtomicU64 = AtomicU64::new(0);
        fs::create_dir_all(parent_dir)?;
        let dir = loop {
            let seq = NEXT_SEQ.fetch_add(1, Ordering::Relaxed);
            let candidate = parent_dir.join(format!(
                ".bmb_ds_verified_models.{}.{seq}",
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
                                "DeepSomatic 1.10.0 {} {label} SHA-256 mismatch for {}: got {actual}, expected {expected_sha} (set BMB_DV_ALLOW_CUSTOM_MODELS=1 to override)",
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
        let res = (|| -> io::Result<DeepSomaticModelPaths> {
            let sm_weights = match (&models.sm_weights, preset.sm_file(), preset.sm_sha256()) {
                (Some(src), Some(name), Some(expected_sha)) => {
                    Some(stage_one("Small Model weights", src, name, expected_sha)?)
                }
                _ => None,
            };
            Ok(DeepSomaticModelPaths {
                preset,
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
                sm_weights,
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

impl Drop for VerifiedSomaticModelSnapshot {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

#[derive(Debug, Clone)]
pub struct DeepSomaticConfig {
    pub tumor_bam: PathBuf,
    pub normal_bam: Option<PathBuf>,
    pub population_vcf: Option<PathBuf>,
    pub pon_filter: Option<PathBuf>,
    pub ref_fasta: PathBuf,
    pub out_vcf: PathBuf,
    pub targets: Option<PathBuf>,
    pub preset: DeepSomaticPreset,
    pub model_dir: Option<PathBuf>,
    pub sample: Option<String>,
    pub threads: usize,
    pub batch_size: usize,
    pub only_pass: bool,
    pub use_small_model: bool,
}

#[derive(Debug, Clone)]
pub struct DeepSomaticReport {
    pub total_sites: usize,
    pub total_examples: usize,
    pub total_sm_resolved: usize,
    pub somatic_pass: usize,
    pub pon_filtered: usize,
    pub somatic_lowqual: usize,
    pub germline: usize,
    pub ref_calls: usize,
    pub no_calls: usize,
    pub total_wall_s: f64,
    pub inference_wall_s: f64,
}

// ---------------- BED target parsing ----------------

/// Parse a 0-based half-open BED file into sorted, merged intervals per contig.
pub fn parse_targets_bed(path: &Path) -> io::Result<HashMap<String, Vec<(u32, u32)>>> {
    let text = fs::read_to_string(path)?;
    parse_targets_bed_str(&text)
}

fn parse_targets_bed_str(text: &str) -> io::Result<HashMap<String, Vec<(u32, u32)>>> {
    let mut map: HashMap<String, Vec<(u32, u32)>> = HashMap::new();
    for (line_no, raw_line) in text.lines().enumerate() {
        let trimmed = raw_line.trim();
        if trimmed.is_empty()
            || trimmed.starts_with('#')
            || trimmed == "track"
            || trimmed.starts_with("track ")
            || trimmed.starts_with("track\t")
            || trimmed == "browser"
            || trimmed.starts_with("browser ")
            || trimmed.starts_with("browser\t")
        {
            continue;
        }
        let stripped = raw_line.trim_end_matches(['\r', '\n']);
        let (chrom, start_s, end_s) = if stripped.contains('\t') {
            let mut fields = stripped.split('\t');
            let c = fields.next().unwrap_or("");
            let s = fields.next().ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("malformed BED line {}: missing start", line_no + 1),
                )
            })?;
            let e = fields.next().ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("malformed BED line {}: missing end", line_no + 1),
                )
            })?;
            (c.trim(), s.trim(), e.trim())
        } else {
            let mut fields = trimmed.split_whitespace();
            let c = fields.next().unwrap_or("");
            let s = fields.next().ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("malformed BED line {}: missing start", line_no + 1),
                )
            })?;
            let e = fields.next().ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("malformed BED line {}: missing end", line_no + 1),
                )
            })?;
            (c, s, e)
        };
        if chrom.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("malformed BED line {}: empty contig name", line_no + 1),
            ));
        }
        let start: u32 = start_s.parse().map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("malformed BED line {}: invalid start '{start_s}'", line_no + 1),
            )
        })?;
        let end: u32 = end_s.parse().map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("malformed BED line {}: invalid end '{end_s}'", line_no + 1),
            )
        })?;
        if start >= end {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "invalid BED interval on line {}: start ({start}) >= end ({end})",
                    line_no + 1
                ),
            ));
        }
        map.entry(chrom.to_owned()).or_default().push((start, end));
    }
    if map.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "target BED contains no callable intervals",
        ));
    }
    for ivs in map.values_mut() {
        merge_intervals(ivs);
    }
    Ok(map)
}

pub(crate) fn merge_intervals(ivs: &mut Vec<(u32, u32)>) {
    if ivs.len() <= 1 {
        return;
    }
    ivs.sort_unstable();
    let mut write = 0usize;
    for read in 1..ivs.len() {
        let (s, e) = ivs[read];
        if s <= ivs[write].1 {
            ivs[write].1 = ivs[write].1.max(e);
        } else {
            write += 1;
            ivs[write] = (s, e);
        }
    }
    ivs.truncate(write + 1);
}

#[inline]
fn intervals_contain_pos(ivs: &[(u32, u32)], pos: u32) -> bool {
    intervals_find_pos(ivs, pos).is_some()
}

#[inline]
fn intervals_find_pos(ivs: &[(u32, u32)], pos: u32) -> Option<(u32, u32)> {
    let idx = ivs.partition_point(|&(_, e)| e <= pos);
    if idx < ivs.len() && ivs[idx].0 <= pos {
        Some(ivs[idx])
    } else {
        None
    }
}

#[inline]
pub(crate) fn intervals_overlap_range(ivs: &[(u32, u32)], lo: u32, hi: u32) -> bool {
    let idx = ivs.partition_point(|&(_, e)| e <= lo);
    idx < ivs.len() && ivs[idx].0 < hi
}

// ---------------- BAM header & clean-room read loader ----------------

pub(crate) fn read_bam_header(path: &Path) -> io::Result<Header> {
    let mut reader = BgzfReader::new(BufReader::new(File::open(path)?));
    Header::read(&mut reader)
}

/// Infer sample name from BAM `@RG` header `SM:` tag, falling back to `"TUMOR"`.
pub fn infer_sample_name_from_header(header: &Header) -> String {
    let text = String::from_utf8_lossy(&header.text);
    for line in text.lines() {
        if !line.starts_with("@RG\t") {
            continue;
        }
        for field in line.split('\t').skip(1) {
            if let Some(sm) = field.strip_prefix("SM:") {
                let sm = sm.trim();
                if !sm.is_empty() {
                    return sm.to_owned();
                }
            }
        }
    }
    "TUMOR".to_owned()
}

pub(crate) fn has_bai_index(path: &Path) -> bool {
    let mut p = path.as_os_str().to_owned();
    p.push(".bai");
    Path::new(&p).exists() || path.with_extension("bai").exists()
}

/// Convert BAM CIGAR ops to `bmb-dv` internal encoding:
/// - `M(0) / =(7) / X(8) -> 0` (merging adjacent `0` ops)
/// - `I(1) -> 1`, `D(2) -> 2`, `S(4) -> 3`, `N(3) -> 4`
/// - skips `H(5) / P(6)`
///
/// Returns `Some((ref_consumed, q_consumed))` or `None` on malformed ops.
pub fn convert_bam_cigar(
    raw_cigar: impl Iterator<Item = u32>,
    out: &mut Vec<u32>,
) -> Option<(u32, usize)> {
    out.clear();
    let mut ref_consumed = 0u32;
    let mut q_consumed = 0usize;
    for cw in raw_cigar {
        let len = cw >> 4;
        if len == 0 {
            return None;
        }
        let op = match cw & 0xF {
            0 | 7 | 8 => {
                ref_consumed = ref_consumed.checked_add(len)?;
                q_consumed = q_consumed.checked_add(len as usize)?;
                0u32
            }
            1 => {
                q_consumed = q_consumed.checked_add(len as usize)?;
                1u32
            }
            2 => {
                ref_consumed = ref_consumed.checked_add(len)?;
                2u32
            }
            4 => {
                q_consumed = q_consumed.checked_add(len as usize)?;
                3u32
            }
            3 => {
                ref_consumed = ref_consumed.checked_add(len)?;
                4u32
            }
            5 | 6 => continue,
            _ => return None,
        };
        if op == 0
            && let Some(last) = out.last_mut()
            && (*last & 0xF) == 0
        {
            let merged_len = (*last >> 4).checked_add(len)?;
            if merged_len >= (1u32 << 28) {
                return None;
            }
            *last = merged_len << 4;
            continue;
        }
        out.push((len << 4) | op);
    }
    if out.is_empty() || ref_consumed == 0 {
        return None;
    }
    Some((ref_consumed, q_consumed))
}

/// Compact storage for BAM `(fragment_name, read_number)` tie-breaking keys
/// without bloating `CompactRead`. Each `meta` word packs:
/// - bits `0..48`: byte offset into `pool`
/// - bits `48..58`: byte length (<= 1023; BAM max QNAME length is 254)
/// - bits `58..60`: `read_number` (1 for R1 `0x40`, 2 for R2 `0x80`, else 0)
#[derive(Default)]
pub(crate) struct ReadNameTable {
    pub(crate) pool: Vec<u8>,
    pub(crate) meta: Vec<u64>,
}

impl ReadNameTable {
    pub(crate) fn push(&mut self, qname: &[u8], read_num: u8) {
        let off = self.pool.len() as u64;
        let len = qname.len().min(1023);
        self.pool.extend_from_slice(&qname[..len]);
        let word = (off & ((1u64 << 48) - 1))
            | ((len as u64) << 48)
            | ((u64::from(read_num & 0x3)) << 58);
        self.meta.push(word);
    }

    #[inline]
    pub(crate) fn get_from(pool: &[u8], word: u64) -> (&[u8], u8) {
        let off = (word & ((1u64 << 48) - 1)) as usize;
        let len = ((word >> 48) & 0x3FF) as usize;
        let read_num = ((word >> 58) & 0x3) as u8;
        (&pool[off..off + len], read_num)
    }

    #[inline]
    fn shift_meta(word: u64, off_delta: u64) -> u64 {
        let off = (word & ((1u64 << 48) - 1)) + off_delta;
        (word & !((1u64 << 48) - 1)) | (off & ((1u64 << 48) - 1))
    }
}

/// Standard C++11 `std::mt19937_64` Mersenne Twister (matches upstream
/// `pileup_image_native.cc::DownsampleReadIndices`).
pub(crate) struct Mt19937_64 {
    mt: [u64; 312],
    idx: usize,
}

impl Mt19937_64 {
    const N: usize = 312;
    const M: usize = 156;
    const MATRIX_A: u64 = 0xB502_6F5A_A966_19E9;
    const UM: u64 = 0xFFFF_FFFF_8000_0000;
    const LM: u64 = 0x7FFF_FFFF;

    pub(crate) fn new(seed: u64) -> Self {
        let mut mt = [0u64; Self::N];
        mt[0] = seed;
        for i in 1..Self::N {
            mt[i] = 6364136223846793005u64
                .wrapping_mul(mt[i - 1] ^ (mt[i - 1] >> 62))
                .wrapping_add(i as u64);
        }
        Self { mt, idx: Self::N }
    }

    fn twist(&mut self) {
        for i in 0..Self::N {
            let x = (self.mt[i] & Self::UM) | (self.mt[(i + 1) % Self::N] & Self::LM);
            let mut xa = x >> 1;
            if (x & 1) != 0 {
                xa ^= Self::MATRIX_A;
            }
            self.mt[i] = self.mt[(i + Self::M) % Self::N] ^ xa;
        }
        self.idx = 0;
    }

    #[inline]
    fn next_u64(&mut self) -> u64 {
        if self.idx >= Self::N {
            self.twist();
        }
        let mut x = self.mt[self.idx];
        self.idx += 1;
        x ^= (x >> 29) & 0x5555_5555_5555_5555;
        x ^= (x << 17) & 0x71D6_7FFF_EDA6_0000;
        x ^= (x << 37) & 0xFFF7_EEE0_0000_0000;
        x ^= x >> 43;
        x
    }

    /// Lemire's nearly-divisionless 128-bit uniform reduction (`_S_nd` in GCC 11+
    /// libstdc++ `<bits/uniform_int_dist.h>`) returning a uniform integer in `0..range`.
    #[inline]
    fn gen_uniform_below(&mut self, range: u64) -> u64 {
        if range <= 1 {
            return 0;
        }
        let r128 = u128::from(range);
        let mut prod = u128::from(self.next_u64()) * r128;
        let mut low = prod as u64;
        if low < range {
            let threshold = range.wrapping_neg() % range;
            while low < threshold {
                prod = u128::from(self.next_u64()) * r128;
                low = prod as u64;
            }
        }
        (prod >> 64) as u64
    }

    /// Exact port of GCC 11+/12 libstdc++ `std::shuffle` (`<bits/stl_algo.h>`):
    /// paired forward swaps via `__gen_two_uniform_ints` + `_S_nd`, matching
    /// upstream DeepVariant/DeepSomatic `DownsampleReadIndices` on Linux x86_64/arm64.
    pub(crate) fn shuffle(&mut self, slice: &mut [usize]) {
        let n = slice.len();
        if n <= 1 {
            return;
        }
        let urange = n as u64;
        if u64::MAX / urange >= urange {
            let mut i = 1usize;
            if urange.is_multiple_of(2) {
                let j = self.gen_uniform_below(2) as usize;
                slice.swap(i, j);
                i += 1;
            }
            while i < n {
                let swap_range = (i as u64) + 1;
                let b0 = swap_range;
                let b1 = swap_range + 1;
                let x = self.gen_uniform_below(b0 * b1);
                let p0 = (x / b1) as usize;
                let p1 = (x % b1) as usize;
                slice.swap(i, p0);
                i += 1;
                slice.swap(i, p1);
                i += 1;
            }
        } else {
            for i in 1..n {
                let j = self.gen_uniform_below((i as u64) + 1) as usize;
                slice.swap(i, j);
            }
        }
    }
}

#[derive(Default)]
struct SampleReadBuf {
    reads: Vec<CompactRead>,
    packed_pool: Vec<u8>,
    cig_pool: Vec<u32>,
    names: ReadNameTable,
}

/// Filter one BAM record against DeepSomatic `ReadRequirements` and append into
/// `SampleReadBuf` if accepted. Returns `Ok(true)` when kept, `Err` if the read
/// exceeds the short-read length supported by local assembly/realignment.
fn filter_and_pack_bam_record(
    rec: RecordView<'_>,
    cig_tmp: &mut Vec<u32>,
    out: &mut SampleReadBuf,
    padded_targets: Option<&[(u32, u32)]>,
) -> io::Result<bool> {
    let flag = rec.flag();
    if (flag & BAM_REJECT_FLAGS) != 0 {
        return Ok(false);
    }
    if rec.mapq() < 5 {
        return Ok(false);
    }
    let pos_i32 = rec.pos();
    if pos_i32 < 0 {
        return Ok(false);
    }
    let pos = pos_i32 as u32;
    let l_seq = rec.len();
    if l_seq == 0 {
        return Ok(false);
    }
    if l_seq > MAX_REALIGN_READ_LEN {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "unsupported read length {l_seq} bp exceeds DeepSomatic Rung 1 short-read limit ({MAX_REALIGN_READ_LEN} bp)"
            ),
        ));
    }
    let Some(quals) = rec.quals() else {
        return Ok(false);
    };
    if quals.len() != l_seq || quals.iter().all(|&q| q == 0xFF) {
        return Ok(false);
    }
    let Some((ref_consumed, q_consumed)) = convert_bam_cigar(rec.cigar(), cig_tmp) else {
        return Ok(false);
    };
    if q_consumed != l_seq || cig_tmp.len() > usize::from(u16::MAX) {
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

    let seq_off = out.packed_pool.len() as u64;
    let cig_off = out.cig_pool.len() as u64;
    out.packed_pool.reserve(l_seq);
    for (i, &q) in quals.iter().enumerate() {
        let b2 = base_to_2bit(rec.base(i));
        let packed = if b2 < 4 {
            (b2 << 6) | q.min(62)
        } else {
            0x3F
        };
        out.packed_pool.push(packed);
    }
    out.cig_pool.extend_from_slice(cig_tmp);
    let read_num = if (flag & 0x40) != 0 {
        1u8
    } else if (flag & 0x80) != 0 {
        2u8
    } else {
        0u8
    };
    out.names.push(rec.read_name(), read_num);
    out.reads.push(CompactRead {
        seq_off,
        cig_off,
        pos,
        end_pos,
        seq_len: l_seq as u16,
        n_cig: cig_tmp.len() as u16,
        abs_tlen: rec.tlen().unsigned_abs().min(u32::from(u16::MAX)) as u16,
        mq: rec.mapq(),
        is_rev: u8::from((flag & 0x10) != 0),
    });
    Ok(true)
}

/// Deterministic coordinate sort matching `(pos, qname, read_num, end_pos, is_rev, mq, orig_idx)`.
fn sort_reads_deterministic(buf: &mut SampleReadBuf) {
    if buf.reads.len() <= 1 {
        return;
    }
    let has_names = buf.names.meta.len() == buf.reads.len();
    let mut order: Vec<usize> = (0..buf.reads.len()).collect();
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
            .then_with(|| ra.mq.cmp(&rb.mq))
            .then_with(|| a.cmp(&b))
    });
    let new_reads: Vec<CompactRead> = order.iter().map(|&i| reads[i]).collect();
    buf.reads = new_reads;
    if has_names {
        let new_meta: Vec<u64> = order.iter().map(|&i| name_meta[i]).collect();
        buf.names.meta = new_meta;
    }
}

fn padded_target_intervals(targets: &[(u32, u32)], clen: u32) -> Vec<(u32, u32)> {
    let cap = clen.min(BAI_MAX_COORD);
    let mut padded = Vec::with_capacity(targets.len());
    for &(s, e) in targets {
        let ps = s.saturating_sub(TARGET_READ_PAD).min(cap);
        let pe = e.saturating_add(TARGET_READ_PAD).min(cap);
        if ps < pe {
            padded.push((ps, pe));
        }
    }
    merge_intervals(&mut padded);
    padded
}

fn load_contig_reads_indexed(
    bam_path: &Path,
    tid: usize,
    clen: u32,
    targets: Option<&[(u32, u32)]>,
) -> io::Result<SampleReadBuf> {
    let mut out = SampleReadBuf::default();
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
        targets.map(|ivs| padded_target_intervals(ivs, clen));
    let query_ivs: Vec<(usize, u32, u32)> = match &padded_owned {
        Some(padded) => padded.iter().map(|&(s, e)| (tid, s, e)).collect(),
        None => vec![(tid, 0, clen)],
    };
    if query_ivs.is_empty() {
        return Ok(out);
    }
    let mut q = BamQuery::open(bam_path, &query_ivs)?;
    let mut raw = Vec::with_capacity(1024);
    let mut cig_tmp = Vec::with_capacity(32);
    let tid_i32 = tid as i32;
    let padded_ref = padded_owned.as_deref();
    while q.next_record(&mut raw)? {
        let rec = RecordView::new(&raw)?;
        if rec.ref_id() != tid_i32 {
            continue;
        }
        filter_and_pack_bam_record(rec, &mut cig_tmp, &mut out, padded_ref)?;
    }
    sort_reads_deterministic(&mut out);
    Ok(out)
}

fn load_all_contigs_unindexed(
    bam_path: &Path,
    active_contigs: &[(usize, String, u32)],
    targets_by_name: Option<&HashMap<String, Vec<(u32, u32)>>>,
    inflate_threads: usize,
) -> io::Result<Vec<SampleReadBuf>> {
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
    let mut stream = BamStream::open(bam_path, 16_384, 4, inflate_threads.max(1))?;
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
            .map(|ivs| padded_target_intervals(ivs, *clen));
        padded_by_slot.push(padded);
    }
    let mut bufs: Vec<SampleReadBuf> = (0..active_contigs.len())
        .map(|_| SampleReadBuf::default())
        .collect();
    let mut cig_tmp = Vec::with_capacity(32);
    while let Some(batch) = stream.next_batch()? {
        for i in 0..batch.len() {
            let rec = RecordView::new(batch.record(i))?;
            let Some(&slot) = tid_to_slot.get(&rec.ref_id()) else {
                continue;
            };
            filter_and_pack_bam_record(
                rec,
                &mut cig_tmp,
                &mut bufs[slot],
                padded_by_slot[slot].as_deref(),
            )?;
        }
    }
    for buf in &mut bufs {
        sort_reads_deterministic(buf);
    }
    Ok(bufs)
}

// ---------------- Channel 8 (allele_frequency) & clean-room PON/population VCF loader ----------------

/// Upstream `allele_frequency_channel.cc::AlleleFrequencyColor` (`r1.10`):
/// maps a population allele frequency to a pixel intensity in `0..=254` via
/// log10 scaling against `min_non_zero_allele_frequency = 0.00001`.
#[inline]
pub fn allele_frequency_color(allele_frequency: f32) -> u8 {
    if !allele_frequency.is_finite() || allele_frequency <= DS_MIN_NON_ZERO_AF {
        return 0;
    }
    let af_clamped = allele_frequency.min(1.0);
    let log10_af = af_clamped.log10();
    let log10_min = DS_MIN_NON_ZERO_AF.log10();
    let scaled = ((log10_min - log10_af) / log10_min) * 254.0f32;
    scaled.clamp(0.0, 254.0) as u8
}

#[derive(Debug, Clone, Copy)]
struct CompactPonRec {
    start: u32,
    end: u32,
    alt_off: u32,
    alt_len: u32,
}

#[derive(Debug, Clone, Copy)]
struct CompactPonAlt {
    seq_off: u32,
    seq_len: u32,
    af: f32,
}

/// Compact per-contig population/PON VCF index supporting O(log N) interval overlap
/// queries and exact upstream haplotype-based allele-frequency matching
/// (`allele_frequency.py::find_matching_allele_frequency`).
#[derive(Debug, Clone, Default)]
pub struct ContigPonIndex {
    records: Vec<CompactPonRec>,
    alts: Vec<CompactPonAlt>,
    seq_pool: Vec<u8>,
    prefix_max_end: Vec<u32>,
    max_span: u32,
}

impl ContigPonIndex {
    pub fn len(&self) -> usize {
        self.records.len()
    }

    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    fn push_vcf_line(&mut self, line: &[u8]) -> io::Result<()> {
        let rec = parse_vcf_line(line)?;
        if rec.pos == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "population VCF record has invalid 1-based POS=0",
            ));
        }
        let start = u32::try_from(rec.pos - 1).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("population VCF POS {} exceeds 32-bit coordinate range", rec.pos),
            )
        })?;
        if rec.ref_allele.is_empty() || rec.ref_allele == b"." {
            return Ok(());
        }
        if rec.alt.is_empty() || rec.alt == b"." {
            return Ok(());
        }
        let ref_len = u32::try_from(rec.ref_allele.len()).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "population VCF REF allele exceeds 32-bit length",
            )
        })?;
        let Some(end) = start.checked_add(ref_len) else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "population VCF REF span overflows u32",
            ));
        };

        // Require INFO/AF (comma-separated Number=A floats) with exact cardinality
        // matching ALT alleles (upstream `allele_frequency.py:43-67`). Explicit `.`
        // maps to 0.0; malformed strings, negative values, NaN/Inf, or AF > 1.0 fail.
        let af_raw: &[u8] = rec
            .info
            .split(|&b| b == b';')
            .find_map(|field| field.strip_prefix(b"AF="))
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "population VCF record {}:{} is missing required INFO/AF field",
                        String::from_utf8_lossy(rec.chrom),
                        rec.pos
                    ),
                )
            })?;
        let alt_tokens: Vec<&[u8]> = rec.alt.split(|&b| b == b',').collect();
        let af_tokens: Vec<&[u8]> = af_raw.split(|&b| b == b',').collect();
        if af_tokens.len() != alt_tokens.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "population VCF record {}:{} INFO/AF cardinality ({}) does not match ALT count ({})",
                    String::from_utf8_lossy(rec.chrom),
                    rec.pos,
                    af_tokens.len(),
                    alt_tokens.len()
                ),
            ));
        }

        let alt_off = u32::try_from(self.alts.len()).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "population VCF exceeds u32 alt entry capacity",
            )
        })?;
        let mut alt_count = 0u32;
        for (alt_tok, af_tok) in alt_tokens.into_iter().zip(af_tokens) {
            let af: f32 = if af_tok == b"." {
                0.0
            } else {
                let s = std::str::from_utf8(af_tok).map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "population VCF record {}:{} has non-UTF-8 INFO/AF token",
                            String::from_utf8_lossy(rec.chrom),
                            rec.pos
                        ),
                    )
                })?;
                let v = s.parse::<f64>().map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "population VCF record {}:{} has invalid INFO/AF value '{s}'",
                            String::from_utf8_lossy(rec.chrom),
                            rec.pos
                        ),
                    )
                })?;
                if !v.is_finite() || v < 0.0 || v.is_sign_negative() || v > 1.0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "population VCF record {}:{} has out-of-range INFO/AF value '{s}' (must be finite in [0.0, 1.0])",
                            String::from_utf8_lossy(rec.chrom),
                            rec.pos
                        ),
                    ));
                }
                v as f32
            };
            if alt_tok.is_empty()
                || alt_tok == b"."
                || alt_tok == b"*"
                || alt_tok.starts_with(b"<")
            {
                continue;
            }
            let seq_off = u32::try_from(self.seq_pool.len()).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "population VCF allele sequence pool exceeds 4 GiB",
                )
            })?;
            let seq_len = u32::try_from(alt_tok.len()).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "population VCF ALT allele exceeds 32-bit length",
                )
            })?;
            self.seq_pool
                .extend(alt_tok.iter().map(u8::to_ascii_uppercase));
            self.alts.push(CompactPonAlt {
                seq_off,
                seq_len,
                af,
            });
            alt_count += 1;
        }
        if alt_count > 0 {
            self.records.push(CompactPonRec {
                start,
                end,
                alt_off,
                alt_len: alt_count,
            });
        }
        Ok(())
    }

    fn finalize(&mut self) {
        // Stable sort by `start` alone so records sharing the same `start` preserve
        // exact VCF file order regardless of REF length, ensuring upstream's
        // last-matching-record-wins rule (`allele_frequency.py:193-207`) holds even
        // for non-normalized duplicates (e.g. `AC->GC` vs `A->G`).
        self.records.sort_by_key(|r| r.start);
        self.prefix_max_end.clear();
        self.prefix_max_end.reserve(self.records.len());
        let mut run_max = 0u32;
        let mut max_span = 0u32;
        for r in &self.records {
            run_max = run_max.max(r.end);
            self.prefix_max_end.push(run_max);
            max_span = max_span.max(r.end - r.start);
        }
        self.max_span = max_span;
    }

    #[inline]
    fn alt_seq(&self, a: &CompactPonAlt) -> &[u8] {
        let s = a.seq_off as usize;
        &self.seq_pool[s..s + a.seq_len as usize]
    }

    /// Match each candidate alt allele in `site` against overlapping population/PON
    /// VCF records using upstream `allele_frequency.py::find_matching_allele_frequency`
    /// haplotype equivalence (`ref_hap[..off] + alt + ref_hap[end_off..]`).
    pub fn lookup_site_alt_afs(&self, site: &Site, refseq: &[u8]) -> Vec<f32> {
        let mut out = vec![0.0f32; site.alts.len()];
        if self.records.is_empty() || site.alts.is_empty() {
            return out;
        }
        let hi = self.records.partition_point(|r| r.start < site.end_pos);
        if hi == 0 {
            return out;
        }
        let lo_span = self.records[..hi]
            .partition_point(|r| r.start < site.pos.saturating_sub(self.max_span));
        let lo_pme = self.prefix_max_end[..hi].partition_point(|&me| me <= site.pos);
        let lo = lo_span.max(lo_pme);
        if lo >= hi {
            return out;
        }

        let mut ov_indices: Vec<usize> = Vec::new();
        let mut all_same_span = true;
        let mut min_start = site.pos;
        let mut max_end = site.end_pos;
        for (i, r) in self.records[lo..hi].iter().enumerate() {
            if r.end > site.pos {
                ov_indices.push(lo + i);
                if r.start != site.pos || r.end != site.end_pos {
                    all_same_span = false;
                }
                min_start = min_start.min(r.start);
                max_end = max_end.max(r.end);
            }
        }
        if ov_indices.is_empty() {
            return out;
        }

        // Fast path: when candidate and all overlapping cohort records share the exact
        // same [start, end) span (e.g. SNPs), haplotype equality reduces directly to
        // alt-sequence equality and avoids haplotype construction and per-allele allocations.
        if all_same_span {
            for &ri in &ov_indices {
                let r = self.records[ri];
                let a0 = r.alt_off as usize;
                let a1 = a0 + r.alt_len as usize;
                for ca in &self.alts[a0..a1] {
                    let c_seq = self.alt_seq(ca);
                    for (ai, al) in site.alts.iter().enumerate() {
                        if al.vcf_alt.as_slice() == c_seq {
                            out[ai] = ca.af;
                        }
                    }
                }
            }
            return out;
        }

        if (max_end as usize) > refseq.len() {
            return out;
        }
        let ref_hap = &refseq[min_start as usize..max_end as usize];
        let site_pre = &ref_hap[..(site.pos - min_start) as usize];
        let site_suf = &ref_hap[(site.end_pos - min_start) as usize..];
        let cand_haps: Vec<Vec<u8>> = site
            .alts
            .iter()
            .map(|al| {
                let mut h = Vec::with_capacity(site_pre.len() + al.vcf_alt.len() + site_suf.len());
                h.extend_from_slice(site_pre);
                h.extend_from_slice(&al.vcf_alt);
                h.extend_from_slice(site_suf);
                h
            })
            .collect();

        let mut cohort_hap: Vec<u8> = Vec::with_capacity(ref_hap.len() + 32);
        for &ri in &ov_indices {
            let r = self.records[ri];
            let c_pre = &ref_hap[..(r.start - min_start) as usize];
            let c_suf = &ref_hap[(r.end - min_start) as usize..];
            let a0 = r.alt_off as usize;
            let a1 = a0 + r.alt_len as usize;
            for ca in &self.alts[a0..a1] {
                let c_seq = self.alt_seq(ca);
                cohort_hap.clear();
                cohort_hap.extend_from_slice(c_pre);
                cohort_hap.extend_from_slice(c_seq);
                cohort_hap.extend_from_slice(c_suf);
                for (ai, ch) in cand_haps.iter().enumerate() {
                    if ch.as_slice() == cohort_hap.as_slice() {
                        out[ai] = ca.af;
                    }
                }
            }
        }
        out
    }
}

fn has_tbi_index(path: &Path) -> bool {
    let mut p = path.as_os_str().to_owned();
    p.push(".tbi");
    Path::new(&p).exists()
}

fn file_is_gzip(path: &Path) -> io::Result<bool> {
    file_is_gzip_labeled(path, "population VCF")
}

fn file_is_gzip_labeled(path: &Path, label: &str) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    if n == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{label} {} is empty", path.display()),
        ));
    }
    Ok(n == 2 && magic == [0x1f, 0x8b])
}

const VCF_FIXED_HEADER: &[u8] = b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";

#[derive(Debug, Clone, Default)]
struct PonVcfHeader {
    has_af_info: bool,
    declared_contigs: HashMap<String, Option<u64>>,
}

fn is_valid_vcf_chrom_header(line: &[u8]) -> bool {
    line == VCF_FIXED_HEADER
        || line
            .strip_prefix(VCF_FIXED_HEADER)
            .is_some_and(|rest| rest.starts_with(b"\t"))
}

fn split_vcf_meta_fields(inner: &[u8]) -> Option<Vec<&[u8]>> {
    let mut fields = Vec::new();
    let mut start = 0usize;
    let mut in_quotes = false;
    let mut escaped = false;
    for (i, &b) in inner.iter().enumerate() {
        if in_quotes {
            if escaped {
                escaped = false;
            } else if b == b'\\' {
                escaped = true;
            } else if b == b'"' {
                in_quotes = false;
            }
        } else if b == b'"' {
            in_quotes = true;
        } else if b == b',' {
            fields.push(&inner[start..i]);
            start = i + 1;
        }
    }
    if in_quotes || escaped {
        return None;
    }
    fields.push(&inner[start..]);
    Some(fields)
}

fn is_info_af_header(line: &[u8]) -> bool {
    let Some(inner) = line
        .strip_prefix(b"##INFO=<")
        .and_then(|s| s.strip_suffix(b">"))
    else {
        return false;
    };
    let Some(fields) = split_vcf_meta_fields(inner) else {
        return false;
    };
    let mut id_val: Option<&[u8]> = None;
    for field in fields {
        let field = field.trim_ascii();
        if let Some(val) = field.strip_prefix(b"ID=") {
            if id_val.is_some() {
                return false;
            }
            id_val = Some(val);
        }
    }
    id_val == Some(b"AF")
}

fn parse_vcf_contig_header(line: &[u8]) -> io::Result<Option<(String, Option<u64>)>> {
    let Some(inner) = line
        .strip_prefix(b"##contig=<")
        .and_then(|s| s.strip_suffix(b">"))
    else {
        return Ok(None);
    };
    let fields = split_vcf_meta_fields(inner).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "unterminated quote in population VCF ##contig header",
        )
    })?;
    let mut id: Option<String> = None;
    let mut len: Option<u64> = None;
    for field in fields {
        let field = field.trim_ascii();
        if let Some(raw_id) = field.strip_prefix(b"ID=") {
            let s = std::str::from_utf8(raw_id).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "non-UTF-8 contig ID in population VCF ##contig header",
                )
            })?;
            if !s.is_empty() {
                id = Some(s.to_owned());
            }
        } else if let Some(raw_len) = field.strip_prefix(b"length=") {
            let s = std::str::from_utf8(raw_len).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "non-UTF-8 contig length in population VCF ##contig header",
                )
            })?;
            let parsed = s.parse::<u64>().map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid contig length '{s}' in population VCF ##contig header"),
                )
            })?;
            len = Some(parsed);
        }
    }
    Ok(id.map(|name| (name, len)))
}

/// Validate that a VCF file is readable, non-empty, contains a valid 8-column
/// `#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO` header line, optionally declares
/// `##INFO=<ID=AF,...>`, and extract all `##contig=<ID=...,length=...>` declarations.
fn parse_vcf_header_labeled(path: &Path, label: &str, require_af: bool) -> io::Result<PonVcfHeader> {
    let is_gz = file_is_gzip_labeled(path, label)?;
    let mut reader: Box<dyn BufRead> = if is_gz {
        Box::new(BufReader::new(GzReader::open(path)?))
    } else {
        Box::new(BufReader::new(File::open(path)?))
    };
    let mut line = Vec::new();
    let mut saw_chrom_hdr = false;
    let mut hdr = PonVcfHeader::default();
    loop {
        line.clear();
        let n = reader.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.strip_suffix(b"\n").unwrap_or(&line);
        let trimmed = trimmed.strip_suffix(b"\r").unwrap_or(trimmed);
        if trimmed.is_empty() {
            continue;
        }
        if trimmed.starts_with(b"##") {
            if is_info_af_header(trimmed) {
                hdr.has_af_info = true;
            } else if let Some((cid, clen)) = parse_vcf_contig_header(trimmed)? {
                hdr.declared_contigs.insert(cid, clen);
            }
            continue;
        }
        if trimmed.starts_with(b"#CHROM") {
            if is_valid_vcf_chrom_header(trimmed) {
                saw_chrom_hdr = true;
            }
            break;
        }
        if !trimmed.starts_with(b"#") {
            break;
        }
    }
    if !saw_chrom_hdr {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "{label} {} is missing a valid '#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO' header line",
                path.display()
            ),
        ));
    }
    if require_af && !hdr.has_af_info {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "{label} {} header does not declare '##INFO=<ID=AF,...>' (required for Channel 8 allele_frequency)",
                path.display()
            ),
        ));
    }
    Ok(hdr)
}

/// Validate that a population/PON VCF file is readable, non-empty, declares
/// `##INFO=<ID=AF,...>`, and contains a valid 8-column `#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO`
/// header line; also extracts all `##contig=<ID=...,length=...>` declarations.
fn parse_population_vcf_header(path: &Path) -> io::Result<PonVcfHeader> {
    parse_vcf_header_labeled(path, "population VCF", true)
}

/// Validate that a post-calling PON filter VCF file is readable, non-empty, and
/// contains a valid 8-column `#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO` header
/// (does NOT require `##INFO=<ID=AF,...>`).
fn parse_pon_filter_vcf_header(path: &Path) -> io::Result<PonVcfHeader> {
    parse_vcf_header_labeled(path, "PON filter VCF", false)
}

/// Validate declared VCF `##contig` lengths against the reference FASTA and ensure
/// the VCF contig dictionary (tabix sequence names when indexed, or header `##contig`
/// declarations when unindexed) overlaps at least one active contig.
fn validate_vcf_header_against_contigs(
    path: &Path,
    label: &str,
    pon_hdr: &PonVcfHeader,
    fasta_contigs: &[(&str, u64)],
    active_contigs: &[(usize, String, u32)],
    tbi_contigs: Option<&[Vec<u8>]>,
) -> io::Result<()> {
    let fasta_lens: HashMap<&str, u64> = fasta_contigs.iter().copied().collect();
    for (name, len_opt) in &pon_hdr.declared_contigs {
        if let (Some(&pon_len), Some(&fasta_len)) = (len_opt.as_ref(), fasta_lens.get(name.as_str()))
            && pon_len != fasta_len
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "{label} {} contig '{name}' length ({pon_len}) mismatches reference FASTA ({fasta_len}); check genome build (e.g. GRCh37 vs GRCh38)",
                    path.display()
                ),
            ));
        }
    }
    let active_names: HashSet<&str> = active_contigs.iter().map(|(_, n, _)| n.as_str()).collect();
    if let Some(tbi_names) = tbi_contigs {
        let overlaps = tbi_names
            .iter()
            .filter_map(|b| std::str::from_utf8(b).ok())
            .any(|n| active_names.contains(n));
        if !overlaps {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "{label} {} tabix index shares no contigs with active contigs (e.g. '{}'); check contig naming (e.g. 'chr1' vs '1')",
                    path.display(),
                    active_contigs.first().map_or("", |(_, n, _)| n.as_str())
                ),
            ));
        }
    } else if !pon_hdr.declared_contigs.is_empty() {
        let overlaps = pon_hdr
            .declared_contigs
            .keys()
            .any(|n| active_names.contains(n.as_str()));
        if !overlaps {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "{label} {} declared ##contig headers share no contigs with active contigs (e.g. '{}'); check contig naming (e.g. 'chr1' vs '1')",
                    path.display(),
                    active_contigs.first().map_or("", |(_, n, _)| n.as_str())
                ),
            ));
        }
    }
    Ok(())
}

fn validate_pon_header_against_contigs(
    path: &Path,
    pon_hdr: &PonVcfHeader,
    fasta_contigs: &[(&str, u64)],
    active_contigs: &[(usize, String, u32)],
    tbi_contigs: Option<&[Vec<u8>]>,
) -> io::Result<()> {
    validate_vcf_header_against_contigs(
        path,
        "population VCF",
        pon_hdr,
        fasta_contigs,
        active_contigs,
        tbi_contigs,
    )
}

/// Load all PON/population VCF records for a single contig via a `.tbi` tabix index.
pub fn load_contig_pon_indexed(tabix: &Tabix, contig: &str) -> io::Result<ContigPonIndex> {
    let mut idx = ContigPonIndex::default();
    tabix.for_each_contig_line(contig.as_bytes(), |line| idx.push_vcf_line(line))?;
    idx.finalize();
    Ok(idx)
}

/// Stream an unindexed plain `.vcf` or compressed `.vcf.gz` (BGZF or standard gzip)
/// population/PON VCF and build per-contig indices strictly for `active_contigs`.
pub fn load_all_contigs_pon_unindexed(
    path: &Path,
    active_contigs: &[(usize, String, u32)],
) -> io::Result<HashMap<String, ContigPonIndex>> {
    if active_contigs.len() > 1 {
        let file_len = fs::metadata(path)?.len();
        if file_len > MAX_UNINDEXED_MULTI_CONTIG_PON_BYTES {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "unindexed multi-contig population VCF {} ({:.2} GiB) requires a .tbi tabix index to avoid unbounded memory usage",
                    path.display(),
                    file_len as f64 / (1u64 << 30) as f64
                ),
            ));
        }
    }
    let is_gz = file_is_gzip(path)?;
    let mut reader: Box<dyn BufRead> = if is_gz {
        Box::new(BufReader::new(GzReader::open(path)?))
    } else {
        Box::new(BufReader::new(File::open(path)?))
    };
    let mut active_map: HashMap<Vec<u8>, (String, ContigPonIndex)> =
        HashMap::with_capacity(active_contigs.len());
    for (_, name, _) in active_contigs {
        active_map.insert(
            name.as_bytes().to_vec(),
            (name.clone(), ContigPonIndex::default()),
        );
    }
    let mut line = Vec::with_capacity(256);
    let mut saw_chrom_hdr = false;
    let mut pon_hdr = PonVcfHeader::default();
    let mut saw_any_record = false;
    let mut saw_active_record = false;
    loop {
        line.clear();
        let n = reader.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.strip_suffix(b"\n").unwrap_or(&line);
        let trimmed = trimmed.strip_suffix(b"\r").unwrap_or(trimmed);
        if trimmed.is_empty() {
            continue;
        }
        if trimmed[0] == b'#' {
            if trimmed.starts_with(b"##") {
                if is_info_af_header(trimmed) {
                    pon_hdr.has_af_info = true;
                } else if let Some((cid, clen)) = parse_vcf_contig_header(trimmed)? {
                    pon_hdr.declared_contigs.insert(cid, clen);
                }
            } else if trimmed.starts_with(b"#CHROM") && is_valid_vcf_chrom_header(trimmed) {
                saw_chrom_hdr = true;
            }
            continue;
        }
        saw_any_record = true;
        let chrom = trimmed.split(|&b| b == b'\t').next().unwrap_or(b"");
        if let Some((_, idx)) = active_map.get_mut(chrom) {
            saw_active_record = true;
            idx.push_vcf_line(trimmed)?;
        }
    }
    if !saw_chrom_hdr {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "population VCF {} is missing a valid '#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO' header line",
                path.display()
            ),
        ));
    }
    if !pon_hdr.has_af_info {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "population VCF {} header does not declare '##INFO=<ID=AF,...>' (required for Channel 8 allele_frequency)",
                path.display()
            ),
        ));
    }
    let declared_overlaps = pon_hdr
        .declared_contigs
        .keys()
        .any(|n| active_map.contains_key(n.as_bytes()));
    if (!pon_hdr.declared_contigs.is_empty() && !declared_overlaps)
        || (pon_hdr.declared_contigs.is_empty() && (!saw_any_record || !saw_active_record))
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "population VCF {} shares no contigs with active contigs (e.g. '{}'); check contig naming (e.g. 'chr1' vs '1')",
                path.display(),
                active_contigs.first().map_or("", |(_, n, _)| n.as_str())
            ),
        ));
    }
    let mut out = HashMap::with_capacity(active_map.len());
    for (_, (name, mut idx)) in active_map {
        idx.finalize();
        out.insert(name, idx);
    }
    Ok(out)
}

// ---------------- Post-calling Panel of Normals (PON) filter ----------------
//
// Matches DeepSomatic 1.10.0 `postprocess_variants.py::add_pon_filter` +
// `should_filter` + `variant_utils.variant_key(variant, sort_alleles=True)`:
// inspect ONLY `FILTER=PASS` calls, match exact `(chrom, pos1, REF, sorted(ALT))`,
// and rewrite matching calls' `FILTER` from `"PASS"` to `"PON"`.

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct PonFilterKey {
    pos1: u64,
    ref_allele: Vec<u8>,
    sorted_alts: Vec<Vec<u8>>,
}

/// Normalize one VCF allele to match Nucleus `vcf_conversion.cc` (lines 859-897):
/// uppercase sequence alleles, leaving symbolic alleles starting with `<` verbatim.
fn normalize_vcf_allele(allele: &[u8]) -> Vec<u8> {
    if allele.starts_with(b"<") {
        allele.to_vec()
    } else {
        allele.iter().map(u8::to_ascii_uppercase).collect()
    }
}

fn pon_filter_key_from_alleles(
    pos1: u64,
    ref_allele: &[u8],
    alt_alleles: &[Vec<u8>],
) -> PonFilterKey {
    let mut sorted_alts: Vec<Vec<u8>> = alt_alleles
        .iter()
        .map(|a| normalize_vcf_allele(a))
        .collect();
    sorted_alts.sort();
    PonFilterKey {
        pos1,
        ref_allele: normalize_vcf_allele(ref_allele),
        sorted_alts,
    }
}

struct PonFilterRecord<'a> {
    chrom: &'a [u8],
    pos1: u64,
    ref_allele: &'a [u8],
    alt_raw: &'a [u8],
}

/// Validate one PON filter VCF data line without heap allocations and return
/// its borrowed `(chrom, pos1, ref_allele, alt_raw)`.
fn validate_pon_filter_record(line: &[u8]) -> io::Result<PonFilterRecord<'_>> {
    let rec = parse_vcf_line(line)?;
    if rec.chrom.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "PON filter VCF record has empty CHROM",
        ));
    }
    if rec.pos == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "PON filter VCF record has invalid 1-based POS=0",
        ));
    }
    if rec.ref_allele.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "PON filter VCF record {}:{} has empty REF allele",
                String::from_utf8_lossy(rec.chrom),
                rec.pos
            ),
        ));
    }
    if rec.alt.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "PON filter VCF record {}:{} has empty ALT field",
                String::from_utf8_lossy(rec.chrom),
                rec.pos
            ),
        ));
    }
    if rec.alt != b"." && rec.alt.split(|&b| b == b',').any(|tok| tok.is_empty()) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "PON filter VCF record {}:{} has empty ALT allele",
                String::from_utf8_lossy(rec.chrom),
                rec.pos
            ),
        ));
    }
    Ok(PonFilterRecord {
        chrom: rec.chrom,
        pos1: rec.pos,
        ref_allele: rec.ref_allele,
        alt_raw: rec.alt,
    })
}

fn pon_filter_key_from_raw(pos1: u64, ref_allele: &[u8], alt_raw: &[u8]) -> Option<PonFilterKey> {
    if ref_allele == b"." || alt_raw == b"." {
        return None;
    }
    let mut sorted_alts: Vec<Vec<u8>> = alt_raw
        .split(|&b| b == b',')
        .map(normalize_vcf_allele)
        .collect();
    sorted_alts.sort();
    Some(PonFilterKey {
        pos1,
        ref_allele: normalize_vcf_allele(ref_allele),
        sorted_alts,
    })
}

/// Apply post-calling PON filtering on a single contig using an indexed `.vcf.gz` + `.tbi`.
/// Only `FILTER == "PASS"` calls are queried and potentially rewritten to `"PON"`.
fn apply_pon_filter_contig_indexed(
    tabix: &Tabix,
    contig: &str,
    positions0: &[u32],
    calls: &mut [SomaticSiteCall],
) -> io::Result<usize> {
    debug_assert_eq!(positions0.len(), calls.len());
    let mut pass_positions: Vec<u64> = Vec::new();
    let mut pass_keys: HashSet<PonFilterKey> = HashSet::new();
    for (&pos0, call) in positions0.iter().zip(calls.iter()) {
        if call.filter == "PASS" {
            let pos1 = u64::from(pos0) + 1;
            pass_positions.push(pos1);
            pass_keys.insert(pon_filter_key_from_alleles(
                pos1,
                &call.ref_allele,
                &call.alt_alleles,
            ));
        }
    }
    if pass_positions.is_empty() {
        return Ok(0);
    }
    pass_positions.sort_unstable();
    pass_positions.dedup();

    let mut matched: HashSet<PonFilterKey> = HashSet::new();
    let found =
        tabix.for_each_line_at_sorted_positions(contig.as_bytes(), &pass_positions, |line| {
            let rec = validate_pon_filter_record(line)?;
            if let Some(key) = pon_filter_key_from_raw(rec.pos1, rec.ref_allele, rec.alt_raw)
                && pass_keys.contains(&key)
            {
                matched.insert(key);
            }
            Ok(())
        })?;
    if !found {
        eprintln!("  note: PON filter VCF index has 0 entries on active contig {contig}");
    }
    Ok(apply_pon_filter_matches_to_calls(
        positions0, calls, &matched,
    ))
}

fn apply_pon_filter_matches_to_calls(
    positions0: &[u32],
    calls: &mut [SomaticSiteCall],
    matched: &HashSet<PonFilterKey>,
) -> usize {
    if matched.is_empty() {
        return 0;
    }
    let mut filtered = 0usize;
    for (&pos0, call) in positions0.iter().zip(calls.iter_mut()) {
        if call.filter == "PASS" {
            let key = pon_filter_key_from_alleles(
                u64::from(pos0) + 1,
                &call.ref_allele,
                &call.alt_alleles,
            );
            if matched.contains(&key) {
                call.filter = "PON";
                filtered += 1;
            }
        }
    }
    filtered
}

/// Stream an unindexed PON filter VCF (plain `.vcf` or `.vcf.gz` without `.tbi`) once,
/// validating header, contig overlap, and every data line, while retaining O(PASS calls)
/// memory by only constructing keys at positions present in `wanted_keys`.
fn match_pon_filter_unindexed(
    path: &Path,
    active_contigs: &[(usize, String, u32)],
    wanted_keys: &HashMap<String, HashSet<PonFilterKey>>,
) -> io::Result<HashMap<String, HashSet<PonFilterKey>>> {
    let is_gz = file_is_gzip_labeled(path, "PON filter VCF")?;
    let mut reader: Box<dyn BufRead> = if is_gz {
        Box::new(BufReader::new(GzReader::open(path)?))
    } else {
        Box::new(BufReader::new(File::open(path)?))
    };

    let active_set: HashSet<&[u8]> = active_contigs
        .iter()
        .map(|(_, name, _)| name.as_bytes())
        .collect();
    let mut wanted_pos_by_chrom: HashMap<&[u8], (&str, HashSet<u64>)> =
        HashMap::with_capacity(wanted_keys.len());
    for (chrom, keys) in wanted_keys {
        if !keys.is_empty() {
            let mut pos_set = HashSet::with_capacity(keys.len());
            for k in keys {
                pos_set.insert(k.pos1);
            }
            wanted_pos_by_chrom.insert(chrom.as_bytes(), (chrom.as_str(), pos_set));
        }
    }

    let mut matched: HashMap<String, HashSet<PonFilterKey>> = HashMap::new();
    let mut line = Vec::with_capacity(256);
    let mut saw_chrom_hdr = false;
    let mut pon_hdr = PonVcfHeader::default();
    let mut saw_any_record = false;
    let mut saw_active_record = false;

    loop {
        line.clear();
        let n = reader.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.strip_suffix(b"\n").unwrap_or(&line);
        let trimmed = trimmed.strip_suffix(b"\r").unwrap_or(trimmed);
        if trimmed.is_empty() {
            continue;
        }
        if trimmed[0] == b'#' {
            if trimmed.starts_with(b"##") {
                if let Some((cid, clen)) = parse_vcf_contig_header(trimmed)? {
                    pon_hdr.declared_contigs.insert(cid, clen);
                }
            } else if trimmed.starts_with(b"#CHROM") && is_valid_vcf_chrom_header(trimmed) {
                saw_chrom_hdr = true;
            }
            continue;
        }
        let rec = validate_pon_filter_record(trimmed)?;
        saw_any_record = true;
        if active_set.contains(rec.chrom) {
            saw_active_record = true;
        }
        if let Some(&(chrom_str, ref pos_set)) = wanted_pos_by_chrom.get(rec.chrom)
            && pos_set.contains(&rec.pos1)
            && let Some(key) = pon_filter_key_from_raw(rec.pos1, rec.ref_allele, rec.alt_raw)
            && wanted_keys
                .get(chrom_str)
                .is_some_and(|ks| ks.contains(&key))
        {
            matched.entry(chrom_str.to_owned()).or_default().insert(key);
        }
    }

    if !saw_chrom_hdr {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "PON filter VCF {} is missing a valid '#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO' header line",
                path.display()
            ),
        ));
    }
    let declared_overlaps = pon_hdr
        .declared_contigs
        .keys()
        .any(|n| active_set.contains(n.as_bytes()));
    if (!pon_hdr.declared_contigs.is_empty() && !declared_overlaps)
        || (pon_hdr.declared_contigs.is_empty() && (!saw_any_record || !saw_active_record))
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "PON filter VCF {} shares no contigs with active contigs (e.g. '{}'); check contig naming (e.g. 'chr1' vs '1')",
                path.display(),
                active_contigs.first().map_or("", |(_, n, _)| n.as_str())
            ),
        ));
    }
    Ok(matched)
}

/// Stream staged pre-PON VCF body records, rewriting matching `FILTER=PASS`
/// records to `FILTER=PON` (or dropping them when `only_pass` is true).
/// Returns the total number of `PASS` records rewritten to `PON`.
fn rewrite_pre_pon_vcf_stream<R: BufRead, F: FnMut(&[u8]) -> io::Result<()>>(
    mut reader: R,
    mut emit: F,
    matched: &HashMap<String, HashSet<PonFilterKey>>,
    only_pass: bool,
) -> io::Result<usize> {
    let mut line = Vec::with_capacity(512);
    let mut out_buf = Vec::with_capacity(4 << 20);
    let mut pon_filtered = 0usize;
    loop {
        line.clear();
        let n = reader.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        let body = line.strip_suffix(b"\n").unwrap_or(&line);
        let body = body.strip_suffix(b"\r").unwrap_or(body);
        if body.is_empty() {
            continue;
        }
        // Locate column 6 (FILTER) byte range in `body`.
        let mut tab_idx = [0usize; 7];
        let mut found = 0usize;
        for (i, &b) in body.iter().enumerate() {
            if b == b'\t' {
                tab_idx[found] = i;
                found += 1;
                if found == 7 {
                    break;
                }
            }
        }
        if found == 7 {
            let filter_start = tab_idx[5] + 1;
            let filter_end = tab_idx[6];
            if &body[filter_start..filter_end] == b"PASS" {
                let chrom = std::str::from_utf8(&body[..tab_idx[0]]).map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidData, "non-UTF-8 CHROM in staged VCF")
                })?;
                if let Some(chrom_matched) = matched.get(chrom) {
                    let pos1: u64 = std::str::from_utf8(&body[tab_idx[0] + 1..tab_idx[1]])
                        .ok()
                        .and_then(|s| s.parse().ok())
                        .ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::InvalidData,
                                "invalid POS in staged VCF",
                            )
                        })?;
                    let ref_allele = &body[tab_idx[2] + 1..tab_idx[3]];
                    let alt_raw = &body[tab_idx[3] + 1..tab_idx[4]];
                    if let Some(key) = pon_filter_key_from_raw(pos1, ref_allele, alt_raw)
                        && chrom_matched.contains(&key)
                    {
                        pon_filtered += 1;
                        if !only_pass {
                            out_buf.extend_from_slice(&body[..filter_start]);
                            out_buf.extend_from_slice(b"PON");
                            out_buf.extend_from_slice(&body[filter_end..]);
                            out_buf.push(b'\n');
                        }
                        if out_buf.len() >= 4 << 20 {
                            emit(&out_buf)?;
                            out_buf.clear();
                        }
                        continue;
                    }
                }
            }
        }
        out_buf.extend_from_slice(body);
        out_buf.push(b'\n');
        if out_buf.len() >= 4 << 20 {
            emit(&out_buf)?;
            out_buf.clear();
        }
    }
    if !out_buf.is_empty() {
        emit(&out_buf)?;
    }
    Ok(pon_filtered)
}

// ---------------- Joint tumor + normal & tumor-only local realignment ----------------

struct JointContigReads {
    tumor_reads: Vec<CompactRead>,
    normal_reads: Vec<CompactRead>,
    packed_pool: Vec<u8>,
    cig_pool: Vec<u32>,
    name_pool: Vec<u8>,
    tumor_name_meta: Vec<u64>,
    normal_name_meta: Vec<u64>,
    n_windows: usize,
    n_assembled: usize,
    n_realigned: usize,
}

/// Merge tumor and normal reads into a unified pool, run joint De Bruijn
/// haplotype assembly + banded SW local realignment so both samples realign
/// against the exact same candidate haplotypes, then split back into
/// deterministically sorted tumor and normal read lists.
fn joint_realign_contig(
    tumor: SampleReadBuf,
    normal: SampleReadBuf,
    refseq: &[u8],
) -> JointContigReads {
    let t_seq_base = tumor.packed_pool.len() as u64;
    let t_cig_base = tumor.cig_pool.len() as u64;
    let t_name_base = tumor.names.pool.len() as u64;
    let mut packed_pool = tumor.packed_pool;
    packed_pool.extend_from_slice(&normal.packed_pool);
    let mut cig_pool = tumor.cig_pool;
    cig_pool.extend_from_slice(&normal.cig_pool);
    let mut name_pool = tumor.names.pool;
    name_pool.extend_from_slice(&normal.names.pool);

    let t_has_names = tumor.names.meta.len() == tumor.reads.len();
    let n_has_names = normal.names.meta.len() == normal.reads.len();

    let mut tagged: Vec<(CompactRead, u8, usize, u64)> =
        Vec::with_capacity(tumor.reads.len() + normal.reads.len());
    for (i, r) in tumor.reads.into_iter().enumerate() {
        let nm = if t_has_names { tumor.names.meta[i] } else { 0 };
        tagged.push((r, 1u8, i, nm));
    }
    for (i, mut r) in normal.reads.into_iter().enumerate() {
        r.seq_off += t_seq_base;
        r.cig_off += t_cig_base;
        let nm = if n_has_names {
            ReadNameTable::shift_meta(normal.names.meta[i], t_name_base)
        } else {
            0
        };
        tagged.push((r, 0u8, i, nm));
    }
    tagged.sort_unstable_by_key(|&(r, is_t, orig_idx, _)| {
        (r.pos, r.end_pos, r.is_rev, r.mq, is_t, orig_idx)
    });

    let mut joint_reads: Vec<CompactRead> = Vec::with_capacity(tagged.len());
    let mut joint_meta: Vec<(u8, usize, u64)> = Vec::with_capacity(tagged.len());
    for (r, is_t, orig_idx, nm) in tagged {
        joint_reads.push(r);
        joint_meta.push((is_t, orig_idx, nm));
    }

    let (n_windows, n_assembled, n_realigned) =
        realign_sorted_reads_in_place(&mut joint_reads, &packed_pool, &mut cig_pool, refseq);

    let mut tumor_tagged: Vec<(CompactRead, usize, u64)> = Vec::new();
    let mut normal_tagged: Vec<(CompactRead, usize, u64)> = Vec::new();
    for (r, (is_t, orig_idx, nm)) in joint_reads.into_iter().zip(joint_meta) {
        if is_t != 0 {
            tumor_tagged.push((r, orig_idx, nm));
        } else {
            normal_tagged.push((r, orig_idx, nm));
        }
    }
    let sort_sample = |items: &mut Vec<(CompactRead, usize, u64)>, has_names: bool| {
        items.sort_unstable_by(|a, b| {
            a.0.pos
                .cmp(&b.0.pos)
                .then_with(|| {
                    if has_names {
                        let (na, rna) = ReadNameTable::get_from(&name_pool, a.2);
                        let (nb, rnb) = ReadNameTable::get_from(&name_pool, b.2);
                        na.cmp(nb).then_with(|| rna.cmp(&rnb))
                    } else {
                        std::cmp::Ordering::Equal
                    }
                })
                .then_with(|| a.0.end_pos.cmp(&b.0.end_pos))
                .then_with(|| a.0.is_rev.cmp(&b.0.is_rev))
                .then_with(|| a.0.mq.cmp(&b.0.mq))
                .then_with(|| a.1.cmp(&b.1))
        });
    };
    sort_sample(&mut tumor_tagged, t_has_names);
    sort_sample(&mut normal_tagged, n_has_names);

    let mut tumor_reads = Vec::with_capacity(tumor_tagged.len());
    let mut tumor_name_meta = Vec::with_capacity(if t_has_names { tumor_tagged.len() } else { 0 });
    for (r, _, nm) in tumor_tagged {
        tumor_reads.push(r);
        if t_has_names {
            tumor_name_meta.push(nm);
        }
    }
    let mut normal_reads = Vec::with_capacity(normal_tagged.len());
    let mut normal_name_meta = Vec::with_capacity(if n_has_names { normal_tagged.len() } else { 0 });
    for (r, _, nm) in normal_tagged {
        normal_reads.push(r);
        if n_has_names {
            normal_name_meta.push(nm);
        }
    }

    JointContigReads {
        tumor_reads,
        normal_reads,
        packed_pool,
        cig_pool,
        name_pool,
        tumor_name_meta,
        normal_name_meta,
        n_windows,
        n_assembled,
        n_realigned,
    }
}

/// Single-sample De Bruijn haplotype assembly + banded SW local realignment for
/// tumor-only mode, returning deterministically sorted tumor reads.
fn realign_tumor_only_contig(mut tumor: SampleReadBuf, refseq: &[u8]) -> JointContigReads {
    let (n_windows, n_assembled, n_realigned) = realign_sorted_reads_in_place(
        &mut tumor.reads,
        &tumor.packed_pool,
        &mut tumor.cig_pool,
        refseq,
    );
    sort_reads_deterministic(&mut tumor);
    JointContigReads {
        tumor_reads: tumor.reads,
        normal_reads: Vec::new(),
        packed_pool: tumor.packed_pool,
        cig_pool: tumor.cig_pool,
        name_pool: tumor.names.pool,
        tumor_name_meta: tumor.names.meta,
        normal_name_meta: Vec::new(),
        n_windows,
        n_assembled,
        n_realigned,
    }
}

// ---------------- DeepSomatic candidate discovery & normal non-target filter ----------------

/// Compact tally of low-BQ (`< 10`) observations of one base, saturating at `u16::MAX` reads.
#[derive(Debug, Clone, Copy, Default)]
struct SomaticLoStat {
    cnt: u16,
    rev: u16,
    sum_mq: u32,
    sum_bq: u32,
}

impl SomaticLoStat {
    #[inline]
    fn add(&mut self, mq: u8, bq: u8, is_rev: u8) {
        if self.cnt < u16::MAX {
            self.cnt += 1;
            self.rev += u16::from(is_rev);
            self.sum_mq += u32::from(mq);
            self.sum_bq += u32::from(bq);
        }
    }
}

#[inline]
fn base_stat_plus_lo(hq: &BaseStat, lo: &SomaticLoStat) -> BaseStat {
    BaseStat {
        cnt: hq.cnt.saturating_add(lo.cnt),
        sum_rev: hq.sum_rev.saturating_add(lo.rev),
        sum_mq: hq.sum_mq + lo.sum_mq,
        sum_bq: hq.sum_bq + lo.sum_bq,
    }
}

#[inline]
fn merge_base_stat(a: &BaseStat, b: &BaseStat) -> BaseStat {
    BaseStat {
        cnt: a.cnt.saturating_add(b.cnt),
        sum_rev: a.sum_rev.saturating_add(b.sum_rev),
        sum_mq: a.sum_mq + b.sum_mq,
        sum_bq: a.sum_bq + b.sum_bq,
    }
}

/// Encode the 12 `BaseFeature`s of upstream `make_small_model_examples.py::FeatureEncoder`
/// (`NUM_READS_SUPPORTS_REF`, `NUM_READS_SUPPORTS_ALT`, `ALT_INDICES_DEPTH`, `TOTAL_DEPTH`,
/// `VARIANT_ALLELE_FREQUENCY`, `ALT_INDICES_VARIANT_ALLELE_FREQUENCY`,
/// `REF_MAPPING_QUALITY`, `ALT_MAPPING_QUALITY`, `REF_BASE_QUALITY`, `ALT_BASE_QUALITY`,
/// `REF_REVERSE_STRAND_RATIO`, `ALT_REVERSE_STRAND_RATIO`).
///
/// Crucially, upstream `FeatureEncoder._get_total_depth()` ALWAYS returns the combined
/// total depth across ALL samples and ALL alleles (both ref and non-ref, including low-BQ
/// and uncalled alleles), even for per-sample encoders (`NORMAL` and `TUMOR`).
#[inline]
fn somatic_sm_base_feats(ref_s: &BaseStat, alt_s: &BaseStat, combined_tot_dp: u32) -> [f32; 12] {
    let n_ref = u32::from(ref_s.cnt);
    let n_alt = u32::from(alt_s.cnt);
    let alt_idx_dp = n_ref + n_alt;
    let mean = |sum: u32, n: u32| sum.checked_div(n).unwrap_or(0) as f32;
    [
        n_ref as f32,
        n_alt as f32,
        alt_idx_dp as f32,
        combined_tot_dp as f32,
        mean(100 * n_alt, combined_tot_dp),
        mean(100 * n_alt, alt_idx_dp),
        mean(ref_s.sum_mq, n_ref),
        mean(alt_s.sum_mq, n_alt),
        mean(ref_s.sum_bq, n_ref),
        mean(alt_s.sum_bq, n_alt),
        mean(100 * u32::from(ref_s.sum_rev), n_ref),
        mean(100 * u32::from(alt_s.sum_rev), n_alt),
    ]
}

/// Upstream `AddAdjacentAlleleFractionsAtPosition` (`variant_calling_multisample.cc:1288-1314`)
/// at one tumor context position: `read_alleles` holds every non-ref observation plus, at
/// candidate positions (`track_ref_reads`), every REF observation including low-BQ ones;
/// depth adds the BQ >= 10 `ref_supporting_read_count`.
#[inline]
fn somatic_context_vaf(is_cand: bool, hq_ref: u32, all_ref: u32, nonref_all: u32) -> u32 {
    let ra = nonref_all + if is_cand { all_ref } else { 0 };
    (100 * ra).checked_div(hq_ref + ra).unwrap_or(0).min(100)
}

#[derive(Debug, Clone, Copy, Default)]
struct SomaticPosTally {
    dp_hq: u16,
    b: [BaseStat; 4],
}

/// Optional per-position Small Model tally (allocated only when `extract_sm_feats == true`,
/// keeping `--wes` and `--no-small-model` free of extra allocations and per-base work).
#[derive(Debug, Clone, Copy, Default)]
struct SomaticSmPosTally {
    nonref_all: u16,
    lo: [SomaticLoStat; 4],
}

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct SomaticIndelKey {
    pos: u32,
    len: i16,
    anchor: u8,
    seq: Vec<u8>,
}

/// Compute upstream `variant_utils.{is_snp, variant_is_insertion, variant_is_deletion}`
/// plus `insertion_length` and `deletion_length` (`make_small_model_examples.py:368-383`,
/// taking `max(0, max(len(alt) - len(ref)))` / `max(0, max(len(ref) - len(alt)))` across
/// the selected `alt_allele_indices`) directly from canonical VCF `site_ref` and `vcf_alt`.
#[inline]
fn somatic_variant_predicates(site_ref: &[u8], sel_alts: &[&[u8]]) -> (bool, bool, bool, i32, i32) {
    let ref_len = site_ref.len();
    let is_snp = ref_len == 1 && !sel_alts.is_empty() && sel_alts.iter().all(|a| a.len() == 1);
    let is_ins = !sel_alts.is_empty() && sel_alts.iter().all(|a| a.len() > ref_len);
    let is_del = !sel_alts.is_empty() && sel_alts.iter().all(|a| a.len() < ref_len);
    let ins_len = sel_alts
        .iter()
        .map(|a| a.len() as i32 - ref_len as i32)
        .max()
        .unwrap_or(0)
        .max(0);
    let del_len = sel_alts
        .iter()
        .map(|a| ref_len as i32 - a.len() as i32)
        .max()
        .unwrap_or(0)
        .max(0);
    (is_snp, is_ins, is_del, ins_len, del_len)
}

fn read_lookback_for(reads: &[CompactRead]) -> u32 {
    reads
        .par_iter()
        .map(|r| r.end_pos.saturating_sub(r.pos))
        .max()
        .unwrap_or(0)
        .max(READ_LOOKBACK)
}

struct NormalSiteTally {
    dp_hq: u16,
    nonref_all: u16,
    snp_hq: [u16; 4],
    snp_all: [BaseStat; 4],
    indel_hq: Vec<u16>,
    indel_all: Vec<BaseStat>,
    /// All HQ normal indels observed at `pos` (populated only when `collect_sm_stats == true`)
    /// so we can evaluate upstream `normal.variant_caller.get_candidate_positions()` accurately.
    all_indels_hq: Vec<(SomaticIndelKey, u16)>,
}

/// Tally normal HQ (`BQ >= 10`) and, when `collect_sm_stats` is true, all-reads
/// (`MQ >= 5`, including `BQ < 10`) allele depth and read stats at `pos`.
#[allow(clippy::too_many_arguments)]
fn tally_normal_at_site(
    pos: u32,
    rbi: u8,
    cand_alts: &[AltAllele],
    normal_reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
    normal_lookback: u32,
    collect_sm_stats: bool,
) -> NormalSiteTally {
    let mut dp_hq = 0u16;
    let mut nonref_all = 0u16;
    let mut snp_hq = [0u16; 4];
    let mut snp_all = [BaseStat::default(); 4];
    let mut indel_hq = vec![0u16; cand_alts.len()];
    let mut indel_all = if collect_sm_stats {
        vec![BaseStat::default(); cand_alts.len()]
    } else {
        Vec::new()
    };
    let mut all_indels_hq: Vec<(SomaticIndelKey, u16)> = Vec::new();
    if normal_reads.is_empty() {
        return NormalSiteTally {
            dp_hq,
            nonref_all,
            snp_hq,
            snp_all,
            indel_hq,
            indel_all,
            all_indels_hq,
        };
    }
    let q_lo = pos.saturating_sub(normal_lookback);
    let r_lo = normal_reads.partition_point(|r| r.pos < q_lo);
    let r_hi = r_lo + normal_reads[r_lo..].partition_point(|r| r.pos <= pos + 1);

    for rd in &normal_reads[r_lo..r_hi] {
        if rd.end_pos <= pos || rd.mq < 5 {
            continue;
        }
        let slen = rd.seq_len as usize;
        let pslice = &packed_pool[rd.seq_off as usize..rd.seq_off as usize + slen];
        let cig = &cig_pool[rd.cig_off as usize..rd.cig_off as usize + rd.n_cig as usize];
        let mut rpos = rd.pos;
        let mut qpos = 0usize;
        for (ci, &cw) in cig.iter().enumerate() {
            let len = (cw >> 4) as usize;
            let op = cw & 0xF;
            match op {
                0 => {
                    let superseded = len > 0
                        && match_end_superseded(
                            pslice,
                            cig,
                            ci + 1,
                            qpos + len,
                            rpos + len as u32,
                            refseq,
                        );
                    let m_end = if superseded { len - 1 } else { len };
                    if pos >= rpos && pos < rpos + m_end as u32 {
                        let v = pslice[qpos + (pos - rpos) as usize];
                        if v != 0x3F {
                            let (bi, bq) = (v >> 6, v & 0x3F);
                            if collect_sm_stats {
                                if bi != rbi {
                                    nonref_all = nonref_all.saturating_add(1);
                                }
                                snp_all[usize::from(bi)].add(rd.mq, u32::from(bq), rd.is_rev);
                            }
                            if bq >= 10 {
                                dp_hq = dp_hq.saturating_add(1);
                                snp_hq[usize::from(bi)] =
                                    snp_hq[usize::from(bi)].saturating_add(1);
                            }
                        }
                    }
                    rpos += len as u32;
                    qpos += len;
                }
                1 => {
                    if rpos == pos + 1
                        && let Some(anchor_b) = indel_allele_anchor(pslice, qpos, rpos, cw, refseq)
                    {
                        let s = &pslice[qpos..qpos + len];
                        let bsum: u32 = s.iter().map(|&v| u32::from(unpack_bq(v))).sum();
                        let mean_bq = bsum / (len as u32);
                        let hq = mean_bq >= 10;
                        if collect_sm_stats {
                            nonref_all = nonref_all.saturating_add(1);
                        }
                        if hq {
                            dp_hq = dp_hq.saturating_add(1);
                            if collect_sm_stats {
                                let ins_len = len as i16;
                                if let Some(entry) = all_indels_hq.iter_mut().find(|(k, _)| {
                                    k.len == ins_len
                                        && k.anchor == anchor_b
                                        && s.iter()
                                            .zip(&k.seq)
                                            .all(|(&v, &b)| unpack_base_ascii(v) == b)
                                }) {
                                    entry.1 = entry.1.saturating_add(1);
                                } else {
                                    all_indels_hq.push((
                                        SomaticIndelKey {
                                            pos,
                                            len: ins_len,
                                            anchor: anchor_b,
                                            seq: s.iter().map(|&v| unpack_base_ascii(v)).collect(),
                                        },
                                        1,
                                    ));
                                }
                            }
                        }
                        for (ai, al) in cand_alts.iter().enumerate() {
                            if al.kind == 1
                                && al.indel_len as usize == len
                                && al.anchor == anchor_b
                                && s.iter()
                                    .zip(&al.ins_seq)
                                    .all(|(&v, &b)| unpack_base_ascii(v) == b)
                            {
                                if collect_sm_stats {
                                    indel_all[ai].add(rd.mq, mean_bq, rd.is_rev);
                                }
                                if hq {
                                    indel_hq[ai] = indel_hq[ai].saturating_add(1);
                                }
                            }
                        }
                    }
                    qpos += len;
                }
                2 => {
                    if rpos == pos + 1
                        && let Some(anchor_b) = indel_allele_anchor(pslice, qpos, rpos, cw, refseq)
                    {
                        let bq_l = u32::from(unpack_bq(pslice[qpos.saturating_sub(1)]));
                        if collect_sm_stats {
                            nonref_all = nonref_all.saturating_add(1);
                            let del_len = -(len as i16);
                            if let Some(entry) = all_indels_hq
                                .iter_mut()
                                .find(|(k, _)| k.len == del_len && k.anchor == anchor_b)
                            {
                                entry.1 = entry.1.saturating_add(1);
                            } else {
                                all_indels_hq.push((
                                    SomaticIndelKey {
                                        pos,
                                        len: del_len,
                                        anchor: anchor_b,
                                        seq: Vec::new(),
                                    },
                                    1,
                                ));
                            }
                        }
                        dp_hq = dp_hq.saturating_add(1);
                        for (ai, al) in cand_alts.iter().enumerate() {
                            if al.kind == 2
                                && (-al.indel_len) as usize == len
                                && al.anchor == anchor_b
                            {
                                if collect_sm_stats {
                                    indel_all[ai].add(rd.mq, bq_l, rd.is_rev);
                                }
                                indel_hq[ai] = indel_hq[ai].saturating_add(1);
                            }
                        }
                    }
                    rpos += len as u32;
                }
                3 => {
                    if rpos == pos + 1
                        && indel_allele_anchor(pslice, qpos, rpos, cw, refseq).is_some()
                    {
                        if collect_sm_stats {
                            nonref_all = nonref_all.saturating_add(1);
                        }
                        let bsum: u32 = pslice[qpos..qpos + len]
                            .iter()
                            .map(|&v| u32::from(unpack_bq(v)))
                            .sum();
                        if bsum / (len as u32) >= 10 {
                            dp_hq = dp_hq.saturating_add(1);
                        }
                    }
                    qpos += len;
                }
                4 => rpos += len as u32,
                _ => {}
            }
        }
    }
    NormalSiteTally {
        dp_hq,
        nonref_all,
        snp_hq,
        snp_all,
        indel_hq,
        indel_all,
        all_indels_hq,
    }
}

/// Paired-normal depth and allele counts corresponding 1-to-1 with a [`Site`].
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SomaticSiteNormal {
    pub dp: u16,
    pub ref_cnt: u16,
    pub alt_cnts: Vec<u16>,
}

type SomaticStripeOut = (Vec<Site>, Vec<Example>, Vec<SomaticSiteNormal>, Vec<f32>);

#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn discover_somatic_stripe(
    tumor_reads: &[CompactRead],
    normal_reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
    targets: Option<&[(u32, u32)]>,
    tumor_lookback: u32,
    normal_lookback: u32,
    s_lo: u32,
    s_hi: u32,
    min_fraction_snps: f64,
    min_fraction_indels: f64,
    extract_sm_feats: bool,
) -> SomaticStripeOut {
    let clen = refseq.len() as u32;
    let s_hi = s_hi.min(clen);
    if s_lo >= s_hi || tumor_reads.is_empty() {
        return (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    }
    if let Some(ivs) = targets
        && !intervals_overlap_range(ivs, s_lo, s_hi)
    {
        return (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    }

    let halo = if extract_sm_feats { DS_SM_PILE_HALO } else { 0 };
    let h_lo = s_lo.saturating_sub(halo);
    let h_hi = (s_hi + halo).min(clen);

    let q_lo = h_lo.saturating_sub(tumor_lookback);
    let r_lo = tumor_reads.partition_point(|r| r.pos < q_lo);
    let r_hi = r_lo + tumor_reads[r_lo..].partition_point(|r| r.pos <= h_hi);
    if r_lo >= r_hi {
        return (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    }

    let h_len = (h_hi - h_lo) as usize;
    let mut pile = vec![SomaticPosTally::default(); h_len];
    let mut sm_pile: Vec<SomaticSmPosTally> = if extract_sm_feats {
        vec![SomaticSmPosTally::default(); h_len]
    } else {
        Vec::new()
    };
    let ref2: Vec<u8> = refseq[h_lo as usize..h_hi as usize]
        .iter()
        .map(|&b| base_to_2bit(b))
        .collect();
    // [BQ >= 10 support, all-reads support]
    let mut ind_map: HashMap<SomaticIndelKey, [BaseStat; 2]> = HashMap::new();

    for rd in &tumor_reads[r_lo..r_hi] {
        if rd.end_pos <= h_lo || rd.mq < 5 {
            continue;
        }
        let slen = rd.seq_len as usize;
        let pslice = &packed_pool[rd.seq_off as usize..rd.seq_off as usize + slen];
        let cig = &cig_pool[rd.cig_off as usize..rd.cig_off as usize + rd.n_cig as usize];
        let mut rpos = rd.pos;
        let mut qpos = 0usize;

        for (ci, &cw) in cig.iter().enumerate() {
            let len = (cw >> 4) as usize;
            let op = cw & 0xF;
            match op {
                0 => {
                    let superseded = len > 0
                        && match_end_superseded(
                            pslice,
                            cig,
                            ci + 1,
                            qpos + len,
                            rpos + len as u32,
                            refseq,
                        );
                    let m_end = if superseded { len - 1 } else { len };
                    let i0 = h_lo.saturating_sub(rpos) as usize;
                    let i1 = (h_hi.saturating_sub(rpos) as usize).min(m_end);
                    if i0 < i1 {
                        let p0 = (rpos as usize + i0) - h_lo as usize;
                        let n = i1 - i0;
                        let (mq, rev) = (rd.mq, rd.is_rev);
                        if extract_sm_feats {
                            for (((&v, &ref_bi), pp), smp) in pslice[qpos + i0..qpos + i1]
                                .iter()
                                .zip(&ref2[p0..p0 + n])
                                .zip(&mut pile[p0..p0 + n])
                                .zip(&mut sm_pile[p0..p0 + n])
                            {
                                if v == 0x3F {
                                    continue;
                                }
                                let (bi, bq) = (v >> 6, v & 0x3F);
                                if bi != ref_bi {
                                    smp.nonref_all = smp.nonref_all.saturating_add(1);
                                }
                                if bq >= 10 {
                                    pp.dp_hq = pp.dp_hq.saturating_add(1);
                                    pp.b[usize::from(bi)].add(mq, u32::from(bq), rev);
                                } else {
                                    smp.lo[usize::from(bi)].add(mq, bq, rev);
                                }
                            }
                        } else {
                            for (&v, pp) in pslice[qpos + i0..qpos + i1]
                                .iter()
                                .zip(&mut pile[p0..p0 + n])
                            {
                                if v == 0x3F {
                                    continue;
                                }
                                let (bi, bq) = (v >> 6, v & 0x3F);
                                if bq >= 10 {
                                    pp.dp_hq = pp.dp_hq.saturating_add(1);
                                    pp.b[usize::from(bi)].add(mq, u32::from(bq), rev);
                                }
                            }
                        }
                    }
                    rpos += len as u32;
                    qpos += len;
                }
                1 => {
                    if let Some(anchor_b) = indel_allele_anchor(pslice, qpos, rpos, cw, refseq) {
                        let anchor = rpos - 1;
                        if anchor >= h_lo && anchor < h_hi {
                            let s = &pslice[qpos..qpos + len];
                            let bsum: u32 = s.iter().map(|&v| u32::from(unpack_bq(v))).sum();
                            let mean_bq = bsum / (len as u32);
                            let hq = mean_bq >= 10;
                            let idx = (anchor - h_lo) as usize;
                            if extract_sm_feats {
                                sm_pile[idx].nonref_all =
                                    sm_pile[idx].nonref_all.saturating_add(1);
                            }
                            if hq {
                                pile[idx].dp_hq = pile[idx].dp_hq.saturating_add(1);
                            }
                            if hq || extract_sm_feats {
                                let ik = SomaticIndelKey {
                                    pos: anchor,
                                    len: len as i16,
                                    anchor: anchor_b,
                                    seq: s.iter().map(|&v| unpack_base_ascii(v)).collect(),
                                };
                                let e = ind_map.entry(ik).or_default();
                                if hq {
                                    e[0].add(rd.mq, mean_bq, rd.is_rev);
                                }
                                if extract_sm_feats {
                                    e[1].add(rd.mq, mean_bq, rd.is_rev);
                                }
                            }
                        }
                    }
                    qpos += len;
                }
                2 => {
                    if let Some(anchor_b) = indel_allele_anchor(pslice, qpos, rpos, cw, refseq) {
                        let anchor = rpos - 1;
                        if anchor >= h_lo && anchor < h_hi {
                            let bq_l = u32::from(unpack_bq(pslice[qpos.saturating_sub(1)]));
                            let idx = (anchor - h_lo) as usize;
                            if extract_sm_feats {
                                sm_pile[idx].nonref_all =
                                    sm_pile[idx].nonref_all.saturating_add(1);
                            }
                            pile[idx].dp_hq = pile[idx].dp_hq.saturating_add(1);
                            let ik = SomaticIndelKey {
                                pos: anchor,
                                len: -(len as i16),
                                anchor: anchor_b,
                                seq: Vec::new(),
                            };
                            let e = ind_map.entry(ik).or_default();
                            e[0].add(rd.mq, bq_l, rd.is_rev);
                            if extract_sm_feats {
                                e[1].add(rd.mq, bq_l, rd.is_rev);
                            }
                        }
                    }
                    rpos += len as u32;
                }
                3 => {
                    if indel_allele_anchor(pslice, qpos, rpos, cw, refseq).is_some() {
                        let anchor = rpos - 1;
                        if anchor >= h_lo && anchor < h_hi {
                            let bsum: u32 = pslice[qpos..qpos + len]
                                .iter()
                                .map(|&v| u32::from(unpack_bq(v)))
                                .sum();
                            let idx = (anchor - h_lo) as usize;
                            if extract_sm_feats {
                                sm_pile[idx].nonref_all =
                                    sm_pile[idx].nonref_all.saturating_add(1);
                            }
                            if bsum / (len as u32) >= 10 {
                                pile[idx].dp_hq = pile[idx].dp_hq.saturating_add(1);
                            }
                        }
                    }
                    qpos += len;
                }
                4 => rpos += len as u32,
                _ => {}
            }
        }
    }

    let mut indels_at: HashMap<u32, Vec<(SomaticIndelKey, [BaseStat; 2])>> = HashMap::new();
    let mut tumor_ind_hq: HashMap<SomaticIndelKey, u16> = if extract_sm_feats {
        HashMap::with_capacity(ind_map.len())
    } else {
        HashMap::new()
    };
    let mut has_ind = vec![false; h_len];
    for (k, st) in ind_map {
        let dp = pile[(k.pos - h_lo) as usize].dp_hq;
        if extract_sm_feats && st[0].cnt > 0 {
            tumor_ind_hq.insert(k.clone(), st[0].cnt);
        }
        if st[0].cnt >= DS_MIN_COUNT_INDELS
            && dp > 0
            && (f64::from(st[0].cnt) / f64::from(dp)) >= min_fraction_indels
        {
            has_ind[(k.pos - h_lo) as usize] = true;
            indels_at.entry(k.pos).or_default().push((k, st));
        }
    }

    let build_tumor_cand_alts = |pos: u32, idx: usize, rbi: u8| -> Vec<AltAllele> {
        let pp = &pile[idx];
        let mut cand_alts: Vec<AltAllele> = Vec::new();
        for b in 0..4u8 {
            if b == rbi {
                continue;
            }
            let bs = pp.b[usize::from(b)];
            if bs.cnt >= DS_MIN_COUNT_SNPS
                && (f64::from(bs.cnt) / f64::from(pp.dp_hq)) >= min_fraction_snps
            {
                let stat_all = if extract_sm_feats {
                    base_stat_plus_lo(&bs, &sm_pile[idx].lo[usize::from(b)])
                } else {
                    bs
                };
                cand_alts.push(AltAllele {
                    kind: 0,
                    snp_base: bit2_to_ascii(b),
                    indel_len: 0,
                    anchor: 0,
                    ins_seq: Vec::new(),
                    vcf_alt: Vec::new(),
                    stat: bs,
                    stat_all,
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
                cand_alts.push(AltAllele {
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
        cand_alts
    };

    // Upstream `make_examples_core.py:2880-2932` computes tumor candidate positions
    // AFTER non-target (normal) exclusion (`AlleleFilter`) before `track_ref_reads`.
    // Evaluating each halo candidate once also populates `cached_sites` for `s_lo..s_hi`
    // so `tally_normal_at_site` is never called twice for the same position.
    let mut is_cand_pos: Vec<bool> = if extract_sm_feats {
        vec![false; h_len]
    } else {
        Vec::new()
    };
    let mut cached_sites: Vec<(u32, u8, Vec<AltAllele>, NormalSiteTally)> = Vec::new();
    if extract_sm_feats {
        for idx in 0..h_len {
            let pos = h_lo + idx as u32;
            if let Some(ivs) = targets
                && !intervals_contain_pos(ivs, pos)
            {
                continue;
            }
            let pp = &pile[idx];
            if pp.dp_hq < DS_MIN_COUNT_SNPS.min(DS_MIN_COUNT_INDELS) {
                continue;
            }
            let rbi = ref2[idx];
            if rbi >= 4 {
                continue;
            }
            if !has_ind[idx]
                && !(0..4).any(|b| b != rbi && pp.b[usize::from(b)].cnt >= DS_MIN_COUNT_SNPS)
            {
                continue;
            }
            let cand_alts = build_tumor_cand_alts(pos, idx, rbi);
            if cand_alts.is_empty() {
                continue;
            }
            let in_stripe = pos >= s_lo && pos < s_hi;
            let norm = tally_normal_at_site(
                pos,
                rbi,
                &cand_alts,
                normal_reads,
                packed_pool,
                cig_pool,
                refseq,
                normal_lookback,
                in_stripe,
            );
            let survives_normal = cand_alts.iter().enumerate().any(|(ai, al)| {
                let norm_alt_cnt = if al.kind == 0 {
                    norm.snp_hq[usize::from(base_to_2bit(al.snp_base))]
                } else {
                    norm.indel_hq[ai]
                };
                if norm.dp_hq >= 1 {
                    let norm_vaf = f64::from(norm_alt_cnt) / f64::from(norm.dp_hq);
                    let max_frac = if al.kind == 0 {
                        DS_MAX_FRACTION_NON_TARGET_SNPS
                    } else {
                        DS_MAX_FRACTION_NON_TARGET_INDELS
                    };
                    norm_vaf <= max_frac
                } else {
                    true
                }
            });
            if survives_normal {
                is_cand_pos[idx] = true;
                if in_stripe {
                    cached_sites.push((pos, rbi, cand_alts, norm));
                }
            }
        }
    }

    let mut sites: Vec<Site> = Vec::new();
    let mut examples: Vec<Example> = Vec::new();
    let mut normals: Vec<SomaticSiteNormal> = Vec::new();
    let mut feats: Vec<f32> = Vec::new();

    #[allow(clippy::too_many_arguments)]
    let push_somatic_feat = |feats: &mut Vec<f32>,
                             pos: u32,
                             norm_ref_all: &BaseStat,
                             norm_alt_all: &BaseStat,
                             tumor_ref_all: &BaseStat,
                             tumor_alt_all: &BaseStat,
                             combined_tot_dp: u32,
                             is_snp: bool,
                             is_ins: bool,
                             is_del: bool,
                             ins_len: i32,
                             del_len: i32,
                             is_multi: bool,
                             is_multi_alts: bool| {
        let comb_ref = merge_base_stat(norm_ref_all, tumor_ref_all);
        let comb_alt = merge_base_stat(norm_alt_all, tumor_alt_all);
        // 0..12: Combined (NORMAL + TUMOR) BaseFeatures
        feats.extend_from_slice(&somatic_sm_base_feats(&comb_ref, &comb_alt, combined_tot_dp));
        // 12..24: Sample 0 (NORMAL) BaseFeatures
        feats.extend_from_slice(&somatic_sm_base_feats(
            norm_ref_all,
            norm_alt_all,
            combined_tot_dp,
        ));
        // 24..36: Sample 1 (TUMOR) BaseFeatures
        feats.extend_from_slice(&somatic_sm_base_feats(
            tumor_ref_all,
            tumor_alt_all,
            combined_tot_dp,
        ));
        // 36..43: 7 VariantFeatures
        feats.push(if is_snp { 1.0 } else { 0.0 });
        feats.push(if is_ins { 1.0 } else { 0.0 });
        feats.push(if is_del { 1.0 } else { 0.0 });
        feats.push(ins_len as f32);
        feats.push(del_len as f32);
        feats.push(if is_multi { 1.0 } else { 0.0 });
        feats.push(if is_multi_alts { 1.0 } else { 0.0 });
        // 43..94: 51 tumor VAF-context features (-half..=+half within 1000 bp partition tile,
        // anchored at the containing target interval start when `--targets` is supplied).
        let (iv_lo, iv_hi) = targets
            .and_then(|ivs| intervals_find_pos(ivs, pos))
            .unwrap_or((0, clen));
        let bound_lo = i64::from(iv_lo.max(h_lo));
        let bound_hi = i64::from(iv_hi.min(h_hi));
        let tile = (pos - iv_lo) / DS_PARTITION_BP;
        let half = i64::from(DS_SM_PILE_HALO);
        for delta in -half..=half {
            let p2 = i64::from(pos) + delta;
            let mut cv = 0u32;
            if p2 >= bound_lo
                && p2 < bound_hi
                && ((p2 as u32) - iv_lo) / DS_PARTITION_BP == tile
            {
                let idx2 = (p2 - i64::from(h_lo)) as usize;
                let pp2 = &pile[idx2];
                let smp2 = &sm_pile[idx2];
                let rbi2 = ref2[idx2];
                let (hq_ref, all_ref) = if rbi2 < 4 {
                    let r = usize::from(rbi2);
                    (
                        u32::from(pp2.b[r].cnt),
                        u32::from(pp2.b[r].cnt) + u32::from(smp2.lo[r].cnt),
                    )
                } else {
                    (0, 0)
                };
                cv = somatic_context_vaf(
                    is_cand_pos[idx2],
                    hq_ref,
                    all_ref,
                    u32::from(smp2.nonref_all),
                );
            }
            feats.push(cv as f32);
        }
    };

    let mut process_site = |pos: u32, rbi: u8, cand_alts: Vec<AltAllele>, norm: NormalSiteTally| {
        let idx = (pos - h_lo) as usize;
        let pp = &pile[idx];
        let norm_ref_cnt = norm.snp_hq[usize::from(rbi)];
        let mut kept_pairs: Vec<(AltAllele, u16, BaseStat)> = Vec::with_capacity(cand_alts.len());
        for (ai, al) in cand_alts.into_iter().enumerate() {
            let (norm_alt_cnt, norm_alt_all) = if al.kind == 0 {
                let bi = usize::from(base_to_2bit(al.snp_base));
                (
                    norm.snp_hq[bi],
                    if extract_sm_feats {
                        norm.snp_all[bi]
                    } else {
                        BaseStat::default()
                    },
                )
            } else {
                (
                    norm.indel_hq[ai],
                    if extract_sm_feats {
                        norm.indel_all[ai]
                    } else {
                        BaseStat::default()
                    },
                )
            };
            if norm.dp_hq >= 1 {
                let norm_vaf = f64::from(norm_alt_cnt) / f64::from(norm.dp_hq);
                let max_frac = if al.kind == 0 {
                    DS_MAX_FRACTION_NON_TARGET_SNPS
                } else {
                    DS_MAX_FRACTION_NON_TARGET_INDELS
                };
                if norm_vaf > max_frac {
                    continue;
                }
            }
            kept_pairs.push((al, norm_alt_cnt, norm_alt_all));
        }
        if kept_pairs.is_empty() {
            return;
        }

        // If >8 alts pass, retain the top 8 by tumor support count first, then
        // build canonical VCF allele strings and sort lexicographically by
        // `vcf_alt` (matching upstream `variant_calling_multisample.cc`).
        if kept_pairs.len() > 8 {
            kept_pairs.sort_unstable_by(|(a, _, _), (b, _, _)| {
                b.stat
                    .cnt
                    .cmp(&a.stat.cnt)
                    .then_with(|| a.kind.cmp(&b.kind))
                    .then_with(|| a.snp_base.cmp(&b.snp_base))
                    .then_with(|| a.indel_len.cmp(&b.indel_len))
                    .then_with(|| a.anchor.cmp(&b.anchor))
                    .then_with(|| a.ins_seq.cmp(&b.ins_seq))
            });
            kept_pairs.truncate(8);
        }

        let max_del = kept_pairs
            .iter()
            .filter(|(a, _, _)| a.kind == 2)
            .map(|(a, _, _)| (-a.indel_len) as usize)
            .max()
            .unwrap_or(0);
        if (pos as usize) + 1 + max_del > clen as usize {
            return;
        }
        let site_ref = refseq[pos as usize..pos as usize + 1 + max_del].to_vec();
        let suffix = &site_ref[1..];
        for (al, _, _) in &mut kept_pairs {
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
        kept_pairs.sort_unstable_by(|(a, _, _), (b, _, _)| {
            a.vcf_alt
                .cmp(&b.vcf_alt)
                .then_with(|| a.kind.cmp(&b.kind))
                .then_with(|| a.indel_len.cmp(&b.indel_len))
        });

        let mut alts: Vec<AltAllele> = Vec::with_capacity(kept_pairs.len());
        let mut norm_alt_cnts: Vec<u16> = Vec::with_capacity(kept_pairs.len());
        let mut norm_alt_all_stats: Vec<BaseStat> = if extract_sm_feats {
            Vec::with_capacity(kept_pairs.len())
        } else {
            Vec::new()
        };
        for (al, nc, ns) in kept_pairs {
            alts.push(al);
            norm_alt_cnts.push(nc);
            if extract_sm_feats {
                norm_alt_all_stats.push(ns);
            }
        }

        // Per-sample `track_ref_reads` (upstream `make_examples_core.py:2880-2932`,
        // `allelecounter.cc:503-513`, `variant_calling_multisample.cc:956-1004`):
        // Tumor tracks ref reads at every tumor candidate site; Normal tracks ref
        // reads at `pos` ONLY if `pos` is also a Normal candidate position (normal
        // has a non-ref allele passing count/fraction thresholds and not exceeding
        // `0.5` fraction in the non-target Tumor sample).
        let (tumor_ref_all, norm_ref_all, combined_tot_dp) = if extract_sm_feats {
            let smp = &sm_pile[idx];
            let t_ref = base_stat_plus_lo(&pp.b[usize::from(rbi)], &smp.lo[usize::from(rbi)]);
            let norm_is_cand = norm.dp_hq >= DS_MIN_COUNT_SNPS.min(DS_MIN_COUNT_INDELS)
                && ((0..4u8).any(|b| {
                    b != rbi
                        && norm.snp_hq[usize::from(b)] >= DS_MIN_COUNT_SNPS
                        && (f64::from(norm.snp_hq[usize::from(b)]) / f64::from(norm.dp_hq))
                            >= min_fraction_snps
                        && !(pp.dp_hq >= 1
                            && (f64::from(pp.b[usize::from(b)].cnt) / f64::from(pp.dp_hq))
                                > DS_MAX_FRACTION_NON_TARGET_SNPS)
                }) || norm.all_indels_hq.iter().any(|(nk, ncnt)| {
                    *ncnt >= DS_MIN_COUNT_INDELS
                        && (f64::from(*ncnt) / f64::from(norm.dp_hq)) >= min_fraction_indels
                        && !(pp.dp_hq >= 1
                            && (f64::from(tumor_ind_hq.get(nk).copied().unwrap_or(0))
                                / f64::from(pp.dp_hq))
                                > DS_MAX_FRACTION_NON_TARGET_INDELS)
                }));
            let n_ref = if norm_is_cand {
                norm.snp_all[usize::from(rbi)]
            } else {
                BaseStat::default()
            };
            let tot = u32::from(n_ref.cnt)
                + u32::from(norm.nonref_all)
                + u32::from(t_ref.cnt)
                + u32::from(smp.nonref_all);
            (t_ref, n_ref, tot)
        } else {
            (BaseStat::default(), BaseStat::default(), 0)
        };

        let sidx = sites.len();
        let ex_start = examples.len();
        let k_alts = alts.len();
        let is_multi = k_alts > 1;
        for (i, al) in alts.iter().enumerate() {
            let (is_snp, is_ins, is_del, ins_l, del_l) =
                somatic_variant_predicates(&site_ref, &[al.vcf_alt.as_slice()]);
            examples.push(Example {
                site_idx: sidx,
                a1: i,
                a2: -1,
                is_snp_only: is_snp,
                p: [0.0; 3],
                resolved_sm: false,
            });
            if extract_sm_feats {
                push_somatic_feat(
                    &mut feats,
                    pos,
                    &norm_ref_all,
                    &norm_alt_all_stats[i],
                    &tumor_ref_all,
                    &al.stat_all,
                    combined_tot_dp,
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
                let (is_snp, is_ins, is_del, ins_l, del_l) = somatic_variant_predicates(
                    &site_ref,
                    &[a1.vcf_alt.as_slice(), a2.vcf_alt.as_slice()],
                );
                examples.push(Example {
                    site_idx: sidx,
                    a1: i,
                    a2: j as i32,
                    is_snp_only: is_snp,
                    p: [0.0; 3],
                    resolved_sm: false,
                });
                if extract_sm_feats {
                    let norm_pair = merge_base_stat(&norm_alt_all_stats[i], &norm_alt_all_stats[j]);
                    let tumor_pair = merge_base_stat(&a1.stat_all, &a2.stat_all);
                    push_somatic_feat(
                        &mut feats,
                        pos,
                        &norm_ref_all,
                        &norm_pair,
                        &tumor_ref_all,
                        &tumor_pair,
                        combined_tot_dp,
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
            end_pos: pos + site_ref.len() as u32,
            ref_seq: site_ref,
            dp: pp.dp_hq,
            ref_cnt: pp.b[usize::from(rbi)].cnt,
            alts,
            ex_start,
            ex_count,
        });
        normals.push(SomaticSiteNormal {
            dp: norm.dp_hq,
            ref_cnt: norm_ref_cnt,
            alt_cnts: norm_alt_cnts,
        });
    };

    if extract_sm_feats {
        for (pos, rbi, cand_alts, norm) in cached_sites {
            process_site(pos, rbi, cand_alts, norm);
        }
    } else {
        for pos in s_lo..s_hi {
            if let Some(ivs) = targets
                && !intervals_contain_pos(ivs, pos)
            {
                continue;
            }
            let idx = (pos - h_lo) as usize;
            let pp = &pile[idx];
            if pp.dp_hq < DS_MIN_COUNT_SNPS.min(DS_MIN_COUNT_INDELS) {
                continue;
            }
            let rbi = ref2[idx];
            if rbi >= 4 {
                continue;
            }
            if !has_ind[idx]
                && !(0..4).any(|b| b != rbi && pp.b[usize::from(b)].cnt >= DS_MIN_COUNT_SNPS)
            {
                continue;
            }
            let cand_alts = build_tumor_cand_alts(pos, idx, rbi);
            if cand_alts.is_empty() {
                continue;
            }
            let norm = tally_normal_at_site(
                pos,
                rbi,
                &cand_alts,
                normal_reads,
                packed_pool,
                cig_pool,
                refseq,
                normal_lookback,
                false,
            );
            process_site(pos, rbi, cand_alts, norm);
        }
    }

    (sites, examples, normals, feats)
}

/// Discover DeepSomatic candidate sites across a full contig in parallel stripes
/// with explicit SNP/INDEL allele-fraction thresholds and optional 94-feature
/// Small Model vector extraction.
#[allow(clippy::too_many_arguments)]
pub fn discover_somatic_candidates_with_thresholds(
    tumor_reads: &[CompactRead],
    normal_reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
    targets: Option<&[(u32, u32)]>,
    min_fraction_snps: f64,
    min_fraction_indels: f64,
    extract_sm_feats: bool,
) -> (Vec<Site>, Vec<Example>, Vec<SomaticSiteNormal>, Vec<f32>) {
    let clen = refseq.len() as u32;
    if clen == 0 || tumor_reads.is_empty() {
        return (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    }
    let tumor_lookback = read_lookback_for(tumor_reads);
    let normal_lookback = read_lookback_for(normal_reads);
    let width = stripe_width(tumor_reads);
    let stripes: Vec<SomaticStripeOut> = map_stripes(clen, width, |s_lo, s_hi| {
        discover_somatic_stripe(
            tumor_reads,
            normal_reads,
            packed_pool,
            cig_pool,
            refseq,
            targets,
            tumor_lookback,
            normal_lookback,
            s_lo,
            s_hi,
            min_fraction_snps,
            min_fraction_indels,
            extract_sm_feats,
        )
    });

    let total_sites: usize = stripes.iter().map(|(s, _, _, _)| s.len()).sum();
    let total_examples: usize = stripes.iter().map(|(_, e, _, _)| e.len()).sum();
    let total_feats: usize = stripes.iter().map(|(_, _, _, f)| f.len()).sum();
    let mut all_sites = Vec::with_capacity(total_sites);
    let mut all_examples = Vec::with_capacity(total_examples);
    let mut all_normals = Vec::with_capacity(total_sites);
    let mut all_feats = Vec::with_capacity(total_feats);
    for (sites, examples, normals, feats) in stripes {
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
        all_normals.extend(normals);
        all_feats.extend_from_slice(&feats);
    }
    (all_sites, all_examples, all_normals, all_feats)
}

/// Discover DeepSomatic paired-mode candidate sites across a full contig in parallel
/// stripes, optionally extracting 94-feature Small Model vectors per example.
pub fn discover_somatic_candidates_with_feats(
    tumor_reads: &[CompactRead],
    normal_reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
    targets: Option<&[(u32, u32)]>,
    extract_sm_feats: bool,
) -> (Vec<Site>, Vec<Example>, Vec<SomaticSiteNormal>, Vec<f32>) {
    discover_somatic_candidates_with_thresholds(
        tumor_reads,
        normal_reads,
        packed_pool,
        cig_pool,
        refseq,
        targets,
        DS_MIN_FRACTION_SNPS,
        DS_MIN_FRACTION_INDELS,
        extract_sm_feats,
    )
}

/// Discover DeepSomatic candidate sites across a full contig in parallel stripes.
pub fn discover_somatic_candidates(
    tumor_reads: &[CompactRead],
    normal_reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
    targets: Option<&[(u32, u32)]>,
) -> (Vec<Site>, Vec<Example>, Vec<SomaticSiteNormal>) {
    let (sites, examples, normals, _) = discover_somatic_candidates_with_feats(
        tumor_reads,
        normal_reads,
        packed_pool,
        cig_pool,
        refseq,
        targets,
        false,
    );
    (sites, examples, normals)
}

// ---------------- 200 x 221 x 7 stacked tumor-normal pileup renderer ----------------

/// Determine which alt allele index `0..site.alts.len()` this read supports,
/// or `site.alts.len()` if it supports none (for `sort_by_alt_allele_support`).
#[inline]
fn read_allele_support_group(
    rd: &CompactRead,
    pslice: &[u8],
    cig: &[u32],
    refseq: &[u8],
    site: &Site,
) -> usize {
    for (i, al) in site.alts.iter().enumerate() {
        if read_supports_allele(rd, pslice, cig, refseq, site.pos, al) {
            return i;
        }
    }
    site.alts.len()
}

#[allow(clippy::too_many_arguments)]
fn render_sample_pileup_panel<const C: usize>(
    site: &Site,
    ex: &Example,
    refseq: &[u8],
    reads: &[CompactRead],
    name_pool: &[u8],
    name_meta: &[u64],
    packed_pool: &[u8],
    cig_pool: &[u32],
    read_lo: usize,
    read_hi: usize,
    sort_by_alt_allele_support: bool,
    site_alt_afs: Option<&[f32]>,
    half_img: &mut [u8],
) {
    const H: usize = DS_SAMPLE_H;
    const W: usize = DS_IMG_W;
    const HALF: i64 = 110;
    const REF_H: usize = 5;
    const MAX_READS: usize = H - REF_H;
    const OVERLAP_BUF: i64 = 5;
    debug_assert!(C == DS_IMG_C || C == DS_TO_IMG_C);
    debug_assert_eq!(half_img.len(), H * W * C);

    let img_start = i64::from(site.pos) - HALF;
    let clen = refseq.len() as i64;
    let ov_start = i64::from(site.pos) - OVERLAP_BUF;
    let ov_end = i64::from(site.end_pos) + OVERLAP_BUF;

    // 5-row reference header (pad out-of-contig columns with 'N', matching
    // upstream `make_examples_native.cc::GetReferenceBasesForPileup`).
    // Channel 8 (`allele_frequency`, index 7 when C == 8) is 0 on reference rows
    // per `allele_frequency_channel.cc::FillRefBase` (`AlleleFrequencyColor(0) == 0`).
    for col in 0..W {
        let gp = img_start + col as i64;
        let ref_base = if gp < 0 || gp >= clen {
            b'N'
        } else {
            refseq[gp as usize]
        };
        let px7 = [base_color(ref_base), 254, 254, 70, 152, 50, 254];
        for r in 0..REF_H {
            let dst = (r * W + col) * C;
            half_img[dst..dst + 7].copy_from_slice(&px7);
            if C == 8 {
                half_img[dst + 7] = 0;
            }
        }
    }

    let mut cand_reads: Vec<usize> = Vec::with_capacity(128);
    for (rel, rd) in reads[read_lo..read_hi].iter().enumerate() {
        if i64::from(rd.pos) >= ov_end {
            break;
        }
        if i64::from(rd.end_pos) <= ov_start || rd.mq < 5 {
            continue;
        }
        cand_reads.push(read_lo + rel);
    }

    let read_slices = |ri: usize| {
        let rd = &reads[ri];
        let pslice = &packed_pool[rd.seq_off as usize..rd.seq_off as usize + rd.seq_len as usize];
        let cig = &cig_pool[rd.cig_off as usize..rd.cig_off as usize + rd.n_cig as usize];
        (rd, pslice, cig)
    };

    if cand_reads.len() > MAX_READS {
        let mut rng = Mt19937_64::new(2_101_079_370u64);
        rng.shuffle(&mut cand_reads);
    }
    let has_names = name_meta.len() == reads.len();
    let mut rows: Vec<(usize, u32, usize)> = Vec::with_capacity(MAX_READS.min(cand_reads.len()));
    for ri in cand_reads {
        if rows.len() >= MAX_READS {
            break;
        }
        let (rd, pslice, cig) = read_slices(ri);
        if low_bq_at_site(rd, pslice, cig, site.pos) {
            continue;
        }
        let group = if sort_by_alt_allele_support {
            read_allele_support_group(rd, pslice, cig, refseq, site)
        } else {
            0
        };
        rows.push((group, rd.pos, ri));
    }
    rows.sort_unstable_by(|&(ga, pa, ra), &(gb, pb, rb)| {
        ga.cmp(&gb)
            .then_with(|| pa.cmp(&pb))
            .then_with(|| {
                if has_names {
                    let (na, rna) = ReadNameTable::get_from(name_pool, name_meta[ra]);
                    let (nb, rnb) = ReadNameTable::get_from(name_pool, name_meta[rb]);
                    na.cmp(nb).then_with(|| rna.cmp(&rnb))
                } else {
                    std::cmp::Ordering::Equal
                }
            })
            .then_with(|| ra.cmp(&rb))
    });

    for (row, &(_, _, ri)) in (REF_H..H).zip(rows.iter()) {
        let (rd, pslice, cig) = read_slices(ri);

        // Upstream `allele_frequency_channel.cc::ReadAlleleFrequency`:
        // iterate `alternate_bases()` in order (`ex.a1 < ex.a2`) and return the
        // AF of the supported alt in `alt_alleles`, else 0.0 (color 0).
        let (supports, af_px) =
            if read_supports_allele(rd, pslice, cig, refseq, site.pos, &site.alts[ex.a1]) {
                let af = site_alt_afs
                    .and_then(|afs| afs.get(ex.a1).copied())
                    .unwrap_or(0.0);
                (true, if C == 8 { allele_frequency_color(af) } else { 0 })
            } else if ex.a2 >= 0
                && read_supports_allele(
                    rd,
                    pslice,
                    cig,
                    refseq,
                    site.pos,
                    &site.alts[ex.a2 as usize],
                )
            {
                let af = site_alt_afs
                    .and_then(|afs| afs.get(ex.a2 as usize).copied())
                    .unwrap_or(0.0);
                (true, if C == 8 { allele_frequency_color(af) } else { 0 })
            } else {
                (false, 0)
            };

        let mq_px = (254.0f32 * (f32::from(rd.mq.min(60)) / 60.0f32)) as u8;
        let st_px = if rd.is_rev != 0 { 240u8 } else { 70u8 };
        let sup_px = if supports { 254u8 } else { 152u8 };
        let isz_px = (254.0f32 * (f32::from(rd.abs_tlen.min(1000)) / 1000.0f32)) as u8;
        let row_off = row * W * C;

        let mut rp = rd.pos;
        let mut qp = 0usize;
        for &cw in cig {
            let clen_op = (cw >> 4) as usize;
            let op = cw & 0xF;
            match op {
                0 => {
                    for i in 0..clen_op {
                        let gp = i64::from(rp) + i as i64;
                        let col = gp - img_start;
                        if col >= 0 && (col as usize) < W && gp >= 0 && gp < clen {
                            let v = pslice[qp + i];
                            let rb = unpack_base_ascii(v);
                            let bq = unpack_bq(v).min(40);
                            let bq_px = (254.0f32 * (f32::from(bq) / 40.0f32)) as u8;
                            let p = row_off + (col as usize) * C;
                            half_img[p] = base_color(rb);
                            half_img[p + 1] = bq_px;
                            half_img[p + 2] = mq_px;
                            half_img[p + 3] = st_px;
                            half_img[p + 4] = sup_px;
                            half_img[p + 5] = if rb == refseq[gp as usize] { 50 } else { 254 };
                            half_img[p + 6] = isz_px;
                            if C == 8 {
                                half_img[p + 7] = af_px;
                            }
                        }
                    }
                    rp += clen_op as u32;
                    qp += clen_op;
                }
                1 => {
                    let gp = i64::from(rp) - 1;
                    let col = gp - img_start;
                    if col >= 0 && (col as usize) < W && gp >= 0 && gp < clen {
                        let bq = unpack_bq(pslice[qp]).min(40);
                        let bq_px = (254.0f32 * (f32::from(bq) / 40.0f32)) as u8;
                        let p = row_off + (col as usize) * C;
                        half_img[p] = 0;
                        half_img[p + 1] = bq_px;
                        half_img[p + 2] = mq_px;
                        half_img[p + 3] = st_px;
                        half_img[p + 4] = sup_px;
                        half_img[p + 5] = 254;
                        half_img[p + 6] = isz_px;
                        if C == 8 {
                            half_img[p + 7] = af_px;
                        }
                    }
                    qp += clen_op;
                }
                2 => {
                    let gp = i64::from(rp) - 1;
                    let col = gp - img_start;
                    if col >= 0 && (col as usize) < W && gp >= 0 && gp < clen {
                        let bq_val = if qp > 0 { unpack_bq(pslice[qp - 1]) } else { 20 };
                        let bq_px = (254.0f32 * (f32::from(bq_val.min(40)) / 40.0f32)) as u8;
                        let p = row_off + (col as usize) * C;
                        half_img[p] = 0;
                        half_img[p + 1] = bq_px;
                        half_img[p + 2] = mq_px;
                        half_img[p + 3] = st_px;
                        half_img[p + 4] = sup_px;
                        half_img[p + 5] = 254;
                        half_img[p + 6] = isz_px;
                        if C == 8 {
                            half_img[p + 7] = af_px;
                        }
                    }
                    rp += clen_op as u32;
                }
                3 => qp += clen_op,
                4 => rp += clen_op as u32,
                _ => {}
            }
        }
    }
}

/// Render one `100 x 221 x 8` DeepSomatic 1.10.0 tumor-only pileup tensor:
/// - Rows `0..5`: reference band (channel 7 `allele_frequency` = `0`)
/// - Rows `5..100`: TUMOR reads (channels `[1, 2, 3, 4, 5, 6, 19, 8]`)
#[allow(clippy::too_many_arguments)]
pub fn render_tumor_only_pileup_image(
    site: &Site,
    ex: &Example,
    refseq: &[u8],
    tumor_reads: &[CompactRead],
    tumor_lo: usize,
    tumor_hi: usize,
    packed_pool: &[u8],
    cig_pool: &[u32],
    sort_by_alt_allele_support: bool,
    site_alt_afs: &[f32],
    img: &mut [u8],
) {
    img.fill(0);
    render_tumor_only_pileup_image_with_names(
        site,
        ex,
        refseq,
        tumor_reads,
        tumor_lo,
        tumor_hi,
        &[],
        &[],
        packed_pool,
        cig_pool,
        sort_by_alt_allele_support,
        site_alt_afs,
        img,
    );
}

#[allow(clippy::too_many_arguments)]
fn render_tumor_only_pileup_image_with_names(
    site: &Site,
    ex: &Example,
    refseq: &[u8],
    tumor_reads: &[CompactRead],
    tumor_lo: usize,
    tumor_hi: usize,
    name_pool: &[u8],
    tumor_name_meta: &[u64],
    packed_pool: &[u8],
    cig_pool: &[u32],
    sort_by_alt_allele_support: bool,
    site_alt_afs: &[f32],
    img: &mut [u8],
) {
    debug_assert_eq!(img.len(), DS_TO_IMG_BYTES);
    render_sample_pileup_panel::<DS_TO_IMG_C>(
        site,
        ex,
        refseq,
        tumor_reads,
        name_pool,
        tumor_name_meta,
        packed_pool,
        cig_pool,
        tumor_lo,
        tumor_hi,
        sort_by_alt_allele_support,
        Some(site_alt_afs),
        img,
    );
}

/// Render one `200 x 221 x 7` DeepSomatic 1.10.0 stacked pileup tensor:
/// - Rows `0..100`: NORMAL sample (`0..5` reference header, `5..100` reads)
/// - Rows `100..200`: TUMOR sample (`100..105` reference header, `105..200` reads)
#[allow(clippy::too_many_arguments)]
pub fn render_somatic_pileup_image(
    site: &Site,
    ex: &Example,
    refseq: &[u8],
    normal_reads: &[CompactRead],
    normal_lo: usize,
    normal_hi: usize,
    tumor_reads: &[CompactRead],
    tumor_lo: usize,
    tumor_hi: usize,
    packed_pool: &[u8],
    cig_pool: &[u32],
    sort_by_alt_allele_support: bool,
    img: &mut [u8],
) {
    render_somatic_pileup_image_with_names(
        site,
        ex,
        refseq,
        normal_reads,
        normal_lo,
        normal_hi,
        tumor_reads,
        tumor_lo,
        tumor_hi,
        &[],
        &[],
        &[],
        packed_pool,
        cig_pool,
        sort_by_alt_allele_support,
        img,
    );
}

#[allow(clippy::too_many_arguments)]
fn render_somatic_pileup_image_with_names(
    site: &Site,
    ex: &Example,
    refseq: &[u8],
    normal_reads: &[CompactRead],
    normal_lo: usize,
    normal_hi: usize,
    tumor_reads: &[CompactRead],
    tumor_lo: usize,
    tumor_hi: usize,
    name_pool: &[u8],
    normal_name_meta: &[u64],
    tumor_name_meta: &[u64],
    packed_pool: &[u8],
    cig_pool: &[u32],
    sort_by_alt_allele_support: bool,
    img: &mut [u8],
) {
    debug_assert_eq!(img.len(), DS_IMG_BYTES);
    let (normal_half, tumor_half) = img.split_at_mut(DS_SAMPLE_BYTES);
    render_sample_pileup_panel::<DS_IMG_C>(
        site,
        ex,
        refseq,
        normal_reads,
        name_pool,
        normal_name_meta,
        packed_pool,
        cig_pool,
        normal_lo,
        normal_hi,
        sort_by_alt_allele_support,
        None,
        normal_half,
    );
    render_sample_pileup_panel::<DS_IMG_C>(
        site,
        ex,
        refseq,
        tumor_reads,
        name_pool,
        tumor_name_meta,
        packed_pool,
        cig_pool,
        tumor_lo,
        tumor_hi,
        sort_by_alt_allele_support,
        None,
        tumor_half,
    );
}

// ---------------- DeepSomatic 3-class postprocessing ----------------

#[derive(Debug, Clone)]
pub struct SomaticSiteCall {
    pub ref_allele: Vec<u8>,
    pub alt_alleles: Vec<Vec<u8>>,
    pub qual: f64,
    pub filter: &'static str,
    pub gt: &'static str,
    pub gq: i32,
    pub dp: u16,
    pub ref_cnt: u16,
    pub alt_cnts: Vec<u16>,
    pub norm_dp: u16,
    pub norm_ref_cnt: u16,
    pub norm_alt_cnts: Vec<u16>,
    pub gprobs: Vec<f64>,
}

/// Format Phred-scaled genotype likelihoods (`Number=G`) for arbitrary allele
/// counts (no 15-entry truncation; supports up to `MAX_ALTS = 8` -> 45 entries
/// and beyond).
fn write_pl_somatic(out: &mut String, gprobs: &[f64]) {
    use std::fmt::Write as _;
    let mut vals: Vec<i32> = Vec::with_capacity(gprobs.len());
    let mut min_v = i32::MAX;
    for &p in gprobs {
        let v = ((-10.0 * p.max(1e-100).log10()).round() as i32).min(999);
        if v < min_v {
            min_v = v;
        }
        vals.push(v);
    }
    for (i, &v) in vals.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        let _ = write!(out, "{}", (v - min_v).max(0));
    }
}

#[inline]
fn bounded_qual_from_p0(p0: f64) -> f64 {
    (-10.0 * p0.max(1.25e-10).log10()).min(99.0)
}

#[inline]
fn bounded_gq_from_pbest(p_best: f64) -> i32 {
    let pmax = p_best.min(1.0 - 1.25e-10);
    ((-10.0 * (1.0 - pmax).log10()).round() as i32).min(99)
}

#[inline]
fn argmax3(p: [f64; 3]) -> usize {
    let mut best = usize::from(p[1] > p[0]);
    if p[2] > p[best] {
        best = 2;
    }
    best
}

fn normalize_probs(probs: &mut [f64]) {
    let sum: f64 = probs.iter().sum();
    if sum <= 0.0 || !sum.is_finite() {
        let unif = 1.0 / (probs.len().max(1) as f64);
        probs.fill(unif);
    } else {
        for p in probs.iter_mut() {
            *p /= sum;
        }
    }
}

fn classify_single_alt(
    site: &Site,
    normal: &SomaticSiteNormal,
    alt_idx: usize,
    p: [f64; 3],
    qual_filter: f64,
) -> SomaticSiteCall {
    let best = argmax3(p);
    let qual = bounded_qual_from_p0(p[0]);
    let mut gq = bounded_gq_from_pbest(p[best]);
    let alt_cnt = site.alts[alt_idx].stat.cnt;
    let norm_alt_cnt = normal.alt_cnts.get(alt_idx).copied().unwrap_or(0);
    let (gt, filter) = if site.dp == 0 || (site.ref_cnt == 0 && alt_cnt == 0) {
        gq = 0;
        ("./.", "NoCall")
    } else if best == 0 {
        if gq < 20 {
            ("./.", "NoCall")
        } else {
            ("0/0", "RefCall")
        }
    } else if best == 1 {
        ("0/0", "GERMLINE")
    } else if qual < qual_filter {
        ("1/1", "LowQual")
    } else {
        ("1/1", "PASS")
    };
    let mut ref_allele = site.ref_seq.clone();
    let mut alt_alleles = vec![site.alts[alt_idx].vcf_alt.clone()];
    simplify_alleles(&mut ref_allele, &mut alt_alleles);
    SomaticSiteCall {
        ref_allele,
        alt_alleles,
        qual,
        filter,
        gt,
        gq,
        dp: site.dp,
        ref_cnt: site.ref_cnt,
        alt_cnts: vec![alt_cnt],
        norm_dp: normal.dp,
        norm_ref_cnt: normal.ref_cnt,
        norm_alt_cnts: vec![norm_alt_cnt],
        gprobs: p.to_vec(),
    }
}

/// Postprocess one candidate site with upstream `r1.10` DeepSomatic semantics:
/// 1. Prune alt alleles with singleton `QUAL < 1.0` (retaining only the single
///    highest-QUAL alt if all fail).
/// 2. For multiallelic sites with >= 2 surviving alts, fuse surviving
///    combinations via overlap-count product fusion.
/// 3. Apply `vcf_writer.cc::WriteSomatic` classification literally:
///    - `0/0` -> `0/0 RefCall` (or `./. NoCall` if `DP == 0` / `GQ < 20`)
///    - `1/1` -> `1/1 PASS` (or `1/1 LowQual` if `QUAL < qual_filter`)
///    - any other non-missing genotype (`0/1`, `0/2`, `1/2`, `2/2`, ...) -> `0/0 GERMLINE`.
pub fn postprocess_somatic_site(
    site: &Site,
    normal: &SomaticSiteNormal,
    site_examples: &[Example],
    qual_filter: f64,
) -> SomaticSiteCall {
    let k_alts = site.alts.len();
    if k_alts == 1 {
        return classify_single_alt(site, normal, 0, site_examples[0].p, qual_filter);
    }

    // Prune alt alleles with singleton QUAL < 1.0 (matching `get_alt_alleles_to_remove`).
    let mut kept = Vec::with_capacity(k_alts);
    let mut best_alt_i = 0usize;
    let mut best_alt_q = -1.0f64;
    for (i, ex) in site_examples.iter().enumerate().take(k_alts) {
        let q = bounded_qual_from_p0(ex.p[0]);
        if q > best_alt_q {
            best_alt_q = q;
            best_alt_i = i;
        }
        if q >= 1.0 {
            kept.push(i);
        }
    }
    if kept.is_empty() {
        kept.push(best_alt_i);
    }
    if kept.len() == 1 {
        let alt_i = kept[0];
        return classify_single_alt(site, normal, alt_i, site_examples[alt_i].p, qual_filter);
    }

    // Multiallelic overlap-count product fusion across surviving combinations.
    let surv: Vec<&Example> = site_examples
        .iter()
        .filter(|ex| kept.contains(&ex.a1) && (ex.a2 < 0 || kept.contains(&(ex.a2 as usize))))
        .collect();
    let m = kept.len();
    let n_gt = (m + 1) * (m + 2) / 2;
    let mut gts = Vec::with_capacity(n_gt);
    let mut gprobs = Vec::with_capacity(n_gt);
    for g2 in 0..=m {
        for g1 in 0..=g2 {
            let orig1 = if g1 == 0 { -1 } else { kept[g1 - 1] as i32 };
            let orig2 = if g2 == 0 { -1 } else { kept[g2 - 1] as i32 };
            let mut prod = 1.0f64;
            for ex in &surv {
                let mut ov = 0usize;
                if orig1 >= 0 && (orig1 == ex.a1 as i32 || orig1 == ex.a2) {
                    ov += 1;
                }
                if orig2 >= 0 && (orig2 == ex.a1 as i32 || orig2 == ex.a2) {
                    ov += 1;
                }
                prod *= ex.p[ov];
            }
            gts.push((g1, g2));
            gprobs.push(prod);
        }
    }
    normalize_probs(&mut gprobs);

    let mut best = 0usize;
    let mut best_p = -1.0f64;
    for (i, &gp) in gprobs.iter().enumerate() {
        if gp > best_p {
            best_p = gp;
            best = i;
        }
    }
    let qual = bounded_qual_from_p0(gprobs[0]);
    let mut gq = bounded_gq_from_pbest(gprobs[best]);
    let (g1, g2) = gts[best];

    // Upstream `vcf_writer.cc::WriteSomatic` semantics:
    // keep `0/0`, `./.`, and `1/1`; rewrite every other genotype (`0/1`, `0/2`,
    // `1/2`, `2/2`, ...) to `0/0` with `FILTER=GERMLINE`.
    let ad_sum: u32 = u32::from(site.ref_cnt)
        + kept
            .iter()
            .map(|&idx| u32::from(site.alts[idx].stat.cnt))
            .sum::<u32>();
    let (gt, filter): (&'static str, &'static str) = if site.dp == 0 || ad_sum == 0 {
        gq = 0;
        ("./.", "NoCall")
    } else if g1 == 0 && g2 == 0 {
        if gq < 20 {
            ("./.", "NoCall")
        } else {
            ("0/0", "RefCall")
        }
    } else if g1 == 1 && g2 == 1 {
        let filt = if qual < qual_filter { "LowQual" } else { "PASS" };
        ("1/1", filt)
    } else {
        ("0/0", "GERMLINE")
    };

    let mut ref_allele = site.ref_seq.clone();
    let mut alt_alleles: Vec<Vec<u8>> = kept
        .iter()
        .map(|&idx| site.alts[idx].vcf_alt.clone())
        .collect();
    let alt_cnts: Vec<u16> = kept.iter().map(|&idx| site.alts[idx].stat.cnt).collect();
    let norm_alt_cnts: Vec<u16> = kept
        .iter()
        .map(|&idx| normal.alt_cnts.get(idx).copied().unwrap_or(0))
        .collect();
    simplify_alleles(&mut ref_allele, &mut alt_alleles);

    SomaticSiteCall {
        ref_allele,
        alt_alleles,
        qual,
        filter,
        gt,
        gq,
        dp: site.dp,
        ref_cnt: site.ref_cnt,
        alt_cnts,
        norm_dp: normal.dp,
        norm_ref_cnt: normal.ref_cnt,
        norm_alt_cnts,
        gprobs,
    }
}

fn format_somatic_vcf_header(
    preset: DeepSomaticPreset,
    backend_label: &str,
    contigs: &[(&str, u64)],
    sample_name: &str,
    include_normal_fields: bool,
    include_pon_filter: bool,
) -> String {
    let mut hdr = String::with_capacity(4096);
    hdr.push_str("##fileformat=VCFv4.2\n");
    hdr.push_str(&format!(
        "##source=bmb-dv (native DeepSomatic 1.10.0 {} weights; {} inference)\n",
        preset.label(),
        backend_label
    ));
    hdr.push_str("##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
    hdr.push_str("##FILTER=<ID=GERMLINE,Description=\"Non somatic variants\">\n");
    hdr.push_str(
        "##FILTER=<ID=RefCall,Description=\"Genotyping model thinks this site is reference.\">\n",
    );
    hdr.push_str(
        "##FILTER=<ID=LowQual,Description=\"Confidence in this variant being real is below calling threshold.\">\n",
    );
    hdr.push_str(
        "##FILTER=<ID=NoCall,Description=\"Site has depth=0 or low reference genotype quality resulting in no call.\">\n",
    );
    if include_pon_filter {
        hdr.push_str("##FILTER=<ID=PON,Description=\"Filtered by Panel of Normals (PON)\">\n");
    }
    for &(name, len) in contigs {
        hdr.push_str(&format!("##contig=<ID={name},length={len}>\n"));
    }
    hdr.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    hdr.push_str(
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Conditional genotype quality\">\n",
    );
    hdr.push_str("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n");
    hdr.push_str(
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Read depth for each allele\">\n",
    );
    hdr.push_str(
        "##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"Variant allele fractions.\">\n",
    );
    hdr.push_str("##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods rounded to the closest integer\">\n");
    if include_normal_fields {
        hdr.push_str("##FORMAT=<ID=NDP,Number=1,Type=Integer,Description=\"Number of reads in the normal sample.\">\n");
        hdr.push_str("##FORMAT=<ID=NAD,Number=R,Type=Integer,Description=\"Read depth in the normal sample for alleles reported in the tumor sample\">\n");
        hdr.push_str("##FORMAT=<ID=NAF,Number=A,Type=Float,Description=\"VAF of ALT alleles in the normal sample.\">\n");
    }
    hdr.push_str(&format!(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}\n"
    ));
    hdr
}

fn write_somatic_vcf_record(
    out: &mut String,
    chrom: &str,
    pos0: u32,
    call: &SomaticSiteCall,
    include_normal_fields: bool,
) {
    use std::fmt::Write as _;
    let _ = write!(
        out,
        "{chrom}\t{}\t.\t{}\t",
        pos0 + 1,
        std::str::from_utf8(&call.ref_allele).unwrap()
    );
    for (i, a) in call.alt_alleles.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        out.push_str(std::str::from_utf8(a).unwrap());
    }
    let fmt = if include_normal_fields {
        "GT:GQ:DP:AD:VAF:PL:NDP:NAD:NAF"
    } else {
        "GT:GQ:DP:AD:VAF:PL"
    };
    let _ = write!(
        out,
        "\t{:.1}\t{}\t.\t{fmt}\t{}:{}:{}:{}",
        call.qual, call.filter, call.gt, call.gq, call.dp, call.ref_cnt
    );
    for &cnt in &call.alt_cnts {
        let _ = write!(out, ",{cnt}");
    }
    out.push(':');
    for (i, &cnt) in call.alt_cnts.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        write_vaf(out, cnt, call.dp);
    }
    out.push(':');
    write_pl_somatic(out, &call.gprobs);
    if include_normal_fields {
        let _ = write!(out, ":{}:{}", call.norm_dp, call.norm_ref_cnt);
        for &cnt in &call.norm_alt_cnts {
            let _ = write!(out, ",{cnt}");
        }
        out.push(':');
        for (i, &cnt) in call.norm_alt_cnts.iter().enumerate() {
            if i > 0 {
                out.push(',');
            }
            write_vaf(out, cnt, call.norm_dp);
        }
    }
    out.push('\n');
}

// ---------------- End-to-end DeepSomatic runner ----------------

struct PreparedSomaticContig {
    fasta_cid: usize,
    name: String,
    tumor_reads: Vec<CompactRead>,
    normal_reads: Vec<CompactRead>,
    packed_pool: Vec<u8>,
    cig_pool: Vec<u32>,
    name_pool: Vec<u8>,
    tumor_name_meta: Vec<u64>,
    normal_name_meta: Vec<u64>,
    sites: Vec<Site>,
    examples: Vec<Example>,
    normals: Vec<SomaticSiteNormal>,
    feats: Vec<f32>,
    /// Tumor-only flat population AF pool (`site_af_offs[i]..site_af_offs[i+1]` gives
    /// per-alt AFs for `sites[i]`; empty in paired mode).
    alt_af_pool: Vec<f32>,
    site_af_offs: Vec<usize>,
    pon_entries: usize,
    prep_s: f64,
    n_windows: usize,
    n_assembled: usize,
    n_realigned: usize,
}

/// Validate a 3-class probability triple returned by GPU inference (Small Model or
/// Inception-v3): every entry must be finite within `[-1e-4, 1.0 + 1e-3]` and the
/// row sum must lie within `1.0 ± 1e-2` before clamping to `[0.0, 1.0]`.
#[inline]
fn validate_gpu_prob_triple(p: [f64; 3], label: &str, contig: &str, ex_idx: usize) -> io::Result<[f64; 3]> {
    let sum = p[0] + p[1] + p[2];
    if p.iter().any(|&v| !v.is_finite() || v < -1e-4 || v > 1.0 + 1e-3)
        || !sum.is_finite()
        || (sum - 1.0).abs() > 1e-2
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "invalid GPU {label} probability output {:?} (sum={sum}) at contig {contig} example {ex_idx}",
                p
            ),
        ));
    }
    Ok([p[0].clamp(0.0, 1.0), p[1].clamp(0.0, 1.0), p[2].clamp(0.0, 1.0)])
}

/// Decide whether the DeepSomatic 1.10.0 WGS Small Model resolves one example
/// without needing Inception-v3 pileup inference.
#[inline]
fn small_model_resolves_example(ex: &Example, p: [f64; 3]) -> bool {
    let pmax = p[0].max(p[1]).max(p[2]).min(1.0 - 1.25e-10);
    let gq = -10.0 * (1.0 - pmax).log10();
    let thresh = if ex.is_snp_only {
        DS_WGS_SM_SNP_GQ_THRESHOLD
    } else {
        DS_WGS_SM_INDEL_GQ_THRESHOLD
    };
    gq >= thresh
}

/// Intentional conservative native policy: resolve an entire site via Small Model
/// only when every example of the site clears its confidence threshold (avoiding
/// mixed Small Model + Inception-v3 probabilities in multiallelic fusion; upstream
/// `small_model/inference.py` gates individual allele combinations independently).
fn resolve_site_small_model(site_examples: &mut [Example]) -> bool {
    let all_pass = site_examples
        .iter()
        .all(|ex| small_model_resolves_example(ex, ex.p));
    for ex in site_examples.iter_mut() {
        ex.resolved_sm = all_pass;
    }
    all_pass
}

fn check_backend() -> io::Result<()> {
    if !dv_is_available() {
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "`bmb somatic deepsomatic` requires a CUDA (`--features cuda`, non-HIP) or Metal (`--features metal`) build",
        ));
    }
    Ok(())
}

fn same_path_or_file(a: &Path, b: &Path) -> bool {
    if a == b {
        return true;
    }
    if let (Ok(ac), Ok(bc)) = (fs::canonicalize(a), fs::canonicalize(b))
        && ac == bc
    {
        return true;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if let (Ok(am), Ok(bm)) = (fs::metadata(a), fs::metadata(b))
            && am.dev() == bm.dev()
            && am.ino() == bm.ino()
        {
            return true;
        }
    }
    false
}

/// Protect resolved DeepSomatic model files from being overwritten by `--output`
/// or its `.tbi` index.
fn validate_output_not_colliding_with_models(
    out_vcf: &Path,
    models: &DeepSomaticModelPaths,
) -> io::Result<()> {
    let out_tbi = PathBuf::from(format!("{}.tbi", out_vcf.display()));
    let mut protected: Vec<(&str, &Path)> = vec![
        ("Inception-v3 weights", models.inc_weights.as_path()),
        ("Inception-v3 schedule", models.schedule.as_path()),
    ];
    if let Some(sm) = models.sm_weights.as_deref() {
        protected.push(("Small Model weights", sm));
    }
    for (label, mp) in protected {
        if same_path_or_file(out_vcf, mp) || same_path_or_file(&out_tbi, mp) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "--output ({}) or its .tbi index collides with resolved {label} ({})",
                    out_vcf.display(),
                    mp.display()
                ),
            ));
        }
    }
    Ok(())
}

/// Validate CLI / configuration parameters up front before loading reference,
/// BAMs, population/PON VCF, or GPU weights.
pub fn validate_deepsomatic_config(cfg: &DeepSomaticConfig) -> io::Result<()> {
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
    if !cfg.use_small_model && !cfg.preset.has_small_model() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "--no-small-model is not supported with DeepSomatic {} (no Small Model for this preset)",
                cfg.preset.label()
            ),
        ));
    }
    if let Some(sample) = &cfg.sample {
        let trimmed = sample.trim();
        if trimmed.is_empty()
            || sample.bytes().any(|b| b == b'\t' || b == b'\n' || b == b'\r' || b == b' ')
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("--sample '{sample}' must be non-empty and contain no whitespace"),
            ));
        }
    }
    if cfg.preset.is_tumor_only() {
        if cfg.normal_bam.is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "--normal-bam cannot be used with --tumor-only",
            ));
        }
        if cfg.population_vcf.is_none() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "--population-vcf (--pon) is required in --tumor-only mode (Channel 8 allele_frequency)",
            ));
        }
    } else {
        if cfg.population_vcf.is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "--population-vcf (--pon) is only supported in --tumor-only mode (paired models have 7 channels without allele_frequency)",
            ));
        }
        let Some(normal_bam) = &cfg.normal_bam else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "--normal-bam is required in paired tumor-normal mode (pass --tumor-only for tumor-only calling)",
            ));
        };
        if &cfg.tumor_bam == normal_bam {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "--tumor-bam and --normal-bam must be distinct files (both are {})",
                    cfg.tumor_bam.display()
                ),
            ));
        }
        if let (Ok(tc), Ok(nc)) = (fs::canonicalize(&cfg.tumor_bam), fs::canonicalize(normal_bam))
            && tc == nc
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "--tumor-bam and --normal-bam resolve to the same file ({})",
                    tc.display()
                ),
            ));
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            if let (Ok(tm), Ok(nm)) = (fs::metadata(&cfg.tumor_bam), fs::metadata(normal_bam))
                && tm.dev() == nm.dev()
                && tm.ino() == nm.ino()
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "--tumor-bam ({}) and --normal-bam ({}) refer to the same underlying file (inode {})",
                        cfg.tumor_bam.display(),
                        normal_bam.display(),
                        tm.ino()
                    ),
                ));
            }
        }
    }
    let out_tbi = PathBuf::from(format!("{}.tbi", cfg.out_vcf.display()));
    let mut protected_inputs: Vec<(&str, PathBuf)> = vec![
        ("--tumor-bam", cfg.tumor_bam.clone()),
        ("tumor .bam.bai", PathBuf::from(format!("{}.bai", cfg.tumor_bam.display()))),
        ("tumor sibling .bai", cfg.tumor_bam.with_extension("bai")),
        ("--reference", cfg.ref_fasta.clone()),
        ("reference .fai", PathBuf::from(format!("{}.fai", cfg.ref_fasta.display()))),
    ];
    if let Some(normal_bam) = &cfg.normal_bam {
        protected_inputs.push(("--normal-bam", normal_bam.clone()));
        protected_inputs.push((
            "normal .bam.bai",
            PathBuf::from(format!("{}.bai", normal_bam.display())),
        ));
        protected_inputs.push(("normal sibling .bai", normal_bam.with_extension("bai")));
    }
    if let Some(pop_vcf) = &cfg.population_vcf {
        protected_inputs.push(("--population-vcf", pop_vcf.clone()));
        protected_inputs.push((
            "population VCF .tbi",
            PathBuf::from(format!("{}.tbi", pop_vcf.display())),
        ));
    }
    if let Some(pf_vcf) = &cfg.pon_filter {
        protected_inputs.push(("--pon-filter", pf_vcf.clone()));
        protected_inputs.push((
            "PON filter VCF .tbi",
            PathBuf::from(format!("{}.tbi", pf_vcf.display())),
        ));
    }
    if let Some(t) = &cfg.targets {
        protected_inputs.push(("--targets", t.clone()));
    }
    for (label, inp) in &protected_inputs {
        if same_path_or_file(&cfg.out_vcf, inp) || same_path_or_file(&out_tbi, inp) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "--output ({}) or its .tbi index collides with input {label} ({})",
                    cfg.out_vcf.display(),
                    inp.display()
                ),
            ));
        }
    }
    Ok(())
}

type SelectedContigs = (
    Vec<(usize, String, u32)>,
    HashMap<String, usize>,
    HashMap<String, usize>,
);

/// Validate FASTA, tumor BAM, and optional normal BAM contig dictionaries and return
/// the active contig list plus verified `name -> tid` maps.
fn validate_and_select_contigs(
    fasta_contigs: &[(&str, u64)],
    tumor_hdr: &Header,
    normal_hdr: Option<&Header>,
    targets_map: Option<&HashMap<String, Vec<(u32, u32)>>>,
) -> io::Result<SelectedContigs> {
    let mut fasta_seen: HashSet<&str> = HashSet::with_capacity(fasta_contigs.len());
    for &(name, _) in fasta_contigs {
        if !fasta_seen.insert(name) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("duplicate contig '{name}' in reference FASTA index"),
            ));
        }
    }

    let build_bam_map = |label: &str, hdr: &Header| -> io::Result<HashMap<String, (usize, u32)>> {
        let mut map = HashMap::with_capacity(hdr.refs.len());
        for (i, r) in hdr.refs.iter().enumerate() {
            let name = std::str::from_utf8(&r.name).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("non-UTF-8 contig name at tid={i} in {label} BAM header"),
                )
            })?;
            if map.insert(name.to_owned(), (i, r.len)).is_some() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("duplicate contig '{name}' in {label} BAM header"),
                ));
            }
        }
        Ok(map)
    };
    let tumor_map = build_bam_map("tumor", tumor_hdr)?;
    let normal_map = match normal_hdr {
        Some(hdr) => Some(build_bam_map("normal", hdr)?),
        None => None,
    };

    let mut active_contigs: Vec<(usize, String, u32)> = Vec::new();
    let mut tumor_tids: HashMap<String, usize> = HashMap::new();
    let mut normal_tids: HashMap<String, usize> = HashMap::new();

    for (cid, &(name, raw_len)) in fasta_contigs.iter().enumerate() {
        let clen = u32::try_from(raw_len).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("contig {name} exceeds 32-bit length ({raw_len})"),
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
        let t_entry = tumor_map.get(name).copied();
        let Some(nmap) = normal_map.as_ref() else {
            let Some((t_tid, t_len)) = t_entry else {
                continue;
            };
            if t_len != clen {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "contig '{name}' length mismatch between tumor BAM ({t_len}) and reference FASTA ({clen})"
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
            tumor_tids.insert(name.to_owned(), t_tid);
            active_contigs.push((cid, name.to_owned(), clen));
            continue;
        };
        let n_entry = nmap.get(name).copied();

        match (t_entry, n_entry) {
            (None, None) => {
                if targets_map.is_some() {
                    // Contig is in FASTA and BED but absent from both BAMs: ignore unless
                    // no contigs remain at all (checked below).
                }
                continue;
            }
            (Some(_), None) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "contig '{name}' is present in tumor BAM and reference FASTA but missing from normal BAM header (refusing silent tumor-only fallback)"
                    ),
                ));
            }
            (None, Some(_)) => {
                if targets_map.is_some() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "targeted contig '{name}' is present in normal BAM and reference FASTA but missing from tumor BAM header"
                        ),
                    ));
                }
                continue;
            }
            (Some((t_tid, t_len)), Some((n_tid, n_len))) => {
                if t_len != clen {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "contig '{name}' length mismatch between tumor BAM ({t_len}) and reference FASTA ({clen})"
                        ),
                    ));
                }
                if n_len != clen {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "contig '{name}' length mismatch between normal BAM ({n_len}) and reference FASTA ({clen})"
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
                tumor_tids.insert(name.to_owned(), t_tid);
                normal_tids.insert(name.to_owned(), n_tid);
                active_contigs.push((cid, name.to_owned(), clen));
            }
        }
    }

    if active_contigs.is_empty() {
        let msg = match (normal_hdr.is_some(), targets_map.is_some()) {
            (true, true) => {
                "no callable contigs intersect reference FASTA, tumor BAM, normal BAM, and --targets BED (check contig naming, e.g. 'chr1' vs '1')"
            }
            (true, false) => {
                "no contigs intersect reference FASTA, tumor BAM, and normal BAM headers (check reference build and contig naming)"
            }
            (false, true) => {
                "no callable contigs intersect reference FASTA, tumor BAM, and --targets BED (check contig naming, e.g. 'chr1' vs '1')"
            }
            (false, false) => {
                "no contigs intersect reference FASTA and tumor BAM headers (check reference build and contig naming)"
            }
        };
        return Err(io::Error::new(io::ErrorKind::InvalidInput, msg));
    }

    Ok((active_contigs, tumor_tids, normal_tids))
}

/// Run the full BAM-in DeepSomatic 1.10.0 pipeline (paired tumor-normal or tumor-only).
#[allow(clippy::too_many_lines)]
pub fn run_deepsomatic(cfg: &DeepSomaticConfig) -> io::Result<DeepSomaticReport> {
    validate_deepsomatic_config(cfg)?;
    check_backend()?;
    let t0 = Instant::now();
    let is_tumor_only = cfg.preset.is_tumor_only();
    let include_normal_fields = !is_tumor_only;
    let img_bytes = cfg.preset.img_bytes();
    let min_frac_snps = cfg.preset.min_fraction_snps();
    let min_frac_indels = cfg.preset.min_fraction_indels();

    // 1. Resolve model file paths, verify output cannot overwrite them, then acquire output lock.
    let use_small_model = cfg.use_small_model && cfg.preset.has_small_model();
    let model_spec = cfg.preset.model_spec_with_small_model(use_small_model);
    let models = DeepSomaticModelPaths::resolve_paths(
        cfg.preset,
        cfg.model_dir.as_deref(),
        use_small_model,
    )?;
    validate_output_not_colliding_with_models(&cfg.out_vcf, &models)?;
    let _out_lock = acquire_output_lock(&cfg.out_vcf)?;

    // 2. Load reference FASTA + .fai and optional BED targets.
    let t_ref = Instant::now();
    let mut fasta = Fasta::load(&cfg.ref_fasta, cfg.threads)?;
    fasta.normalize_upper_acgtn();
    let targets_map = match &cfg.targets {
        Some(p) => Some(parse_targets_bed(p)?),
        None => None,
    };
    eprintln!(
        "[bmb-ds] loaded reference {} ({} contigs) in {:.2} s",
        cfg.ref_fasta.display(),
        fasta.len(),
        t_ref.elapsed().as_secs_f64()
    );

    // 3. Read BAM header(s), validate contig dictionaries/lengths + population VCF
    //    (in tumor-only mode), and determine sample name & active contigs before GPU init.
    let tumor_hdr = read_bam_header(&cfg.tumor_bam)?;
    let normal_hdr = match &cfg.normal_bam {
        Some(nb) => Some(read_bam_header(nb)?),
        None => None,
    };
    let sample_name = cfg
        .sample
        .clone()
        .filter(|s| !s.trim().is_empty())
        .unwrap_or_else(|| infer_sample_name_from_header(&tumor_hdr));

    let tumor_has_bai = has_bai_index(&cfg.tumor_bam);
    let normal_has_bai = cfg
        .normal_bam
        .as_deref()
        .is_some_and(has_bai_index);

    let fasta_summary: Vec<(&str, u64)> = fasta
        .index
        .iter()
        .map(|e| (e.name.as_str(), e.len))
        .collect();
    let (active_contigs, tumor_tid_map, normal_tid_map) = validate_and_select_contigs(
        &fasta_summary,
        &tumor_hdr,
        normal_hdr.as_ref(),
        targets_map.as_ref(),
    )?;

    if let Some(tmap) = &targets_map {
        let fasta_names: HashSet<&str> = fasta.index.iter().map(|e| e.name.as_str()).collect();
        let unknown: Vec<&str> = tmap
            .keys()
            .map(String::as_str)
            .filter(|k| !fasta_names.contains(k))
            .collect();
        if !unknown.is_empty() {
            eprintln!(
                "[bmb-ds] note: {} target contig(s) not present in reference FASTA (e.g. {})",
                unknown.len(),
                unknown[0]
            );
        }
    }

    let pon_tabix: Option<Tabix> = if let Some(pon_path) = &cfg.population_vcf {
        let pon_hdr = parse_population_vcf_header(pon_path)?;
        let tbx = if has_tbi_index(pon_path) {
            Some(Tabix::open(pon_path)?)
        } else {
            None
        };
        validate_pon_header_against_contigs(
            pon_path,
            &pon_hdr,
            &fasta_summary,
            &active_contigs,
            tbx.as_ref().map(Tabix::contig_names),
        )?;
        tbx
    } else {
        None
    };

    let pon_filter_tabix: Option<Tabix> = if let Some(pf_path) = &cfg.pon_filter {
        let pf_hdr = parse_pon_filter_vcf_header(pf_path)?;
        let tbx = if has_tbi_index(pf_path) {
            Some(Tabix::open(pf_path)?)
        } else {
            None
        };
        validate_vcf_header_against_contigs(
            pf_path,
            "PON filter VCF",
            &pf_hdr,
            &fasta_summary,
            &active_contigs,
            tbx.as_ref().map(Tabix::contig_names),
        )?;
        tbx
    } else {
        None
    };

    // 4. Single-pass SHA-256 verification + snapshot of model bytes in local
    //    temp dir (falling back to output dir only when temp dir is unusable,
    //    never retrying on digest mismatch or missing model files).
    let t_eng = Instant::now();
    let stage_parent = std::env::temp_dir();
    let snapshot = match VerifiedSomaticModelSnapshot::create(&models, &stage_parent) {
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
                .unwrap_or_else(std::env::temp_dir);
            VerifiedSomaticModelSnapshot::create(&models, &fallback).map_err(|_| first_err)?
        }
        Err(first_err) => return Err(first_err),
    };
    let mut engine = DvEngine::load_with_spec(
        snapshot.paths.sm_weights.as_deref(),
        &snapshot.paths.inc_weights,
        &snapshot.paths.schedule,
        model_spec,
        cfg.batch_size,
    )
    .map_err(|e| io::Error::other(format!("failed to initialize DeepSomatic GPU engine: {e}")))?;
    drop(snapshot);
    let backend_label = engine.backend_label();
    let batch = engine.batch_size();
    let sort_by_alt = cfg.preset.sort_by_alt_allele_support();
    let extract_sm_feats = engine.has_small_model();
    let sm_label = if extract_sm_feats {
        format!(
            "{}->{}-{}->3",
            model_spec.sm_in_feats, model_spec.sm_hidden1, model_spec.sm_hidden2
        )
    } else {
        "off".to_owned()
    };
    eprintln!(
        "[bmb-ds] initialized DeepSomatic 1.10.0 {} {} engine ({}x{}x{}, batch={}, sort_by_alt={}, sm={}) in {:.2} s",
        cfg.preset.label(),
        backend_label,
        model_spec.img_h,
        model_spec.img_w,
        model_spec.img_c,
        batch,
        sort_by_alt,
        sm_label,
        t_eng.elapsed().as_secs_f64()
    );

    // 5. Stage output VCF / VCF.GZ inside an exclusively created private (0o700)
    //    staging directory on the destination filesystem and write VCF 4.2 header.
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
                    "failed to create unique staging directory under {}",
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
    let _stage_dir = PrivateStageDir::create(vcf_parent, "bmb_ds_stage_vcf")?;
    let stage_vcf = _stage_dir.dir.join("out.vcf");
    let stage_tbi = _stage_dir.dir.join("out.vcf.tbi");

    let mut vcf = VcfOut::create_staged(&stage_vcf, is_bgzf)?;
    {
        let hdr = format_somatic_vcf_header(
            cfg.preset,
            backend_label,
            &fasta_summary,
            &sample_name,
            include_normal_fields,
            cfg.pon_filter.is_some(),
        );
        vcf.write_all(hdr.as_bytes())?;
    }

    // 6. Set up worker pools & pre-load unindexed BAMs / unindexed PON VCF if needed.
    let (prep_threads, render_threads) = pass2_workers(cfg.threads);
    let prep_pool = rayon::ThreadPoolBuilder::new()
        .num_threads(prep_threads)
        .build()
        .map_err(|e| io::Error::other(e.to_string()))?;
    let render_pool = rayon::ThreadPoolBuilder::new()
        .num_threads(render_threads)
        .build()
        .map_err(|e| io::Error::other(e.to_string()))?;

    let mut tumor_unindexed: Option<Vec<Option<SampleReadBuf>>> = if !tumor_has_bai {
        let loaded = load_all_contigs_unindexed(
            &cfg.tumor_bam,
            &active_contigs,
            targets_map.as_ref(),
            prep_threads.min(8),
        )?;
        Some(loaded.into_iter().map(Some).collect())
    } else {
        None
    };
    let mut normal_unindexed: Option<Vec<Option<SampleReadBuf>>> =
        if let Some(normal_bam) = cfg.normal_bam.as_deref()
            && !normal_has_bai
        {
            let loaded = load_all_contigs_unindexed(
                normal_bam,
                &active_contigs,
                targets_map.as_ref(),
                prep_threads.min(8),
            )?;
            Some(loaded.into_iter().map(Some).collect())
        } else {
            None
        };
    let mut pon_unindexed: Option<HashMap<String, ContigPonIndex>> =
        if let Some(pon_path) = cfg.population_vcf.as_deref()
            && pon_tabix.is_none()
        {
            Some(load_all_contigs_pon_unindexed(pon_path, &active_contigs)?)
        } else {
            None
        };

    // 7. Overlapped per-contig prep (BAM load + realignment + candidate discovery [+ PON AF])
    //    || double-buffered async GPU Inception-v3 inference & VCF output.
    let mut img_slots = [
        vec![0u8; batch * img_bytes],
        vec![0u8; batch * img_bytes],
    ];
    let mut prob_slots = [vec![0.0f32; batch * 3], vec![0.0f32; batch * 3]];

    let mut total_sites = 0usize;
    let mut total_examples = 0usize;
    let mut total_sm_resolved = 0usize;
    let mut somatic_pass = 0usize;
    let mut pon_filtered = 0usize;
    let mut somatic_lowqual = 0usize;
    let mut germline = 0usize;
    let mut ref_calls = 0usize;
    let mut no_calls = 0usize;
    let mut inference_wall_s = 0.0f64;
    let mut pon_wall_s = 0.0f64;

    let deferred_unidx_pon =
        cfg.pon_filter.is_some() && pon_filter_tabix.is_none() && active_contigs.len() > 1;
    let pre_pon_path = _stage_dir.dir.join("pre_pon.vcf");
    let mut pre_pon_writer: Option<BufWriter<File>> = if deferred_unidx_pon {
        Some(BufWriter::with_capacity(4 << 20, File::create(&pre_pon_path)?))
    } else {
        None
    };
    let mut unidx_wanted_keys: HashMap<String, HashSet<PonFilterKey>> = HashMap::new();
    let mut unidx_pon_streamed = false;

    let fasta_ref = &fasta;
    let targets_ref = targets_map.as_ref();
    let tumor_bam = &cfg.tumor_bam;
    let normal_bam_ref = cfg.normal_bam.as_deref();
    let pon_tabix_ref = pon_tabix.as_ref();
    let tumor_tids = &tumor_tid_map;
    let normal_tids = &normal_tid_map;
    let active_ref = &active_contigs;

    std::thread::scope(|scope| -> io::Result<()> {
        let (tx, rx) = sync_channel::<io::Result<PreparedSomaticContig>>(1);
        let prep_handle = scope.spawn(move || {
            for (slot, &(cid, ref name, clen)) in active_ref.iter().enumerate() {
                let tp0 = Instant::now();
                let target_ivs = targets_ref.and_then(|m| m.get(name)).map(Vec::as_slice);
                let t_tid = tumor_tids[name];

                let res: io::Result<PreparedSomaticContig> = if is_tumor_only {
                    let load_res: io::Result<(SampleReadBuf, ContigPonIndex)> =
                        if tumor_has_bai && let Some(tbx) = pon_tabix_ref {
                            std::thread::scope(|s| {
                                let th = s.spawn(|| {
                                    load_contig_reads_indexed(tumor_bam, t_tid, clen, target_ivs)
                                });
                                let ph = s.spawn(|| load_contig_pon_indexed(tbx, name));
                                let tb = th
                                    .join()
                                    .map_err(|_| io::Error::other("tumor BAM loader panicked"))??;
                                let pon = ph
                                    .join()
                                    .map_err(|_| io::Error::other("PON VCF loader panicked"))??;
                                Ok((tb, pon))
                            })
                        } else {
                            let tb = if let Some(u) = tumor_unindexed.as_mut() {
                                Ok(u[slot].take().unwrap_or_default())
                            } else {
                                load_contig_reads_indexed(tumor_bam, t_tid, clen, target_ivs)
                            };
                            let pon = if let Some(tbx) = pon_tabix_ref {
                                load_contig_pon_indexed(tbx, name)
                            } else {
                                Ok(pon_unindexed
                                    .as_mut()
                                    .and_then(|m| m.remove(name))
                                    .unwrap_or_default())
                            };
                            match (tb, pon) {
                                (Ok(t), Ok(p)) => Ok((t, p)),
                                (Err(e), _) | (_, Err(e)) => Err(e),
                            }
                        };

                    load_res.map(|(t_buf, pon_idx)| {
                        let pon_entries = pon_idx.len();
                        if pon_entries == 0 {
                            eprintln!(
                                "[bmb-ds] note: population VCF has 0 entries on active contig {name}"
                            );
                        }
                        let refseq = fasta_ref.contig(cid);
                        let joint = prep_pool.install(|| realign_tumor_only_contig(t_buf, refseq));
                        let (sites, examples, normals, feats) = prep_pool.install(|| {
                            discover_somatic_candidates_with_thresholds(
                                &joint.tumor_reads,
                                &[],
                                &joint.packed_pool,
                                &joint.cig_pool,
                                refseq,
                                target_ivs,
                                min_frac_snps,
                                min_frac_indels,
                                false,
                            )
                        });
                        let per_site_afs: Vec<Vec<f32>> = prep_pool.install(|| {
                            sites
                                .par_iter()
                                .map(|st| pon_idx.lookup_site_alt_afs(st, refseq))
                                .collect()
                        });
                        let total_afs: usize = per_site_afs.iter().map(Vec::len).sum();
                        let mut alt_af_pool = Vec::with_capacity(total_afs);
                        let mut site_af_offs = Vec::with_capacity(sites.len() + 1);
                        site_af_offs.push(0);
                        for v in per_site_afs {
                            alt_af_pool.extend_from_slice(&v);
                            site_af_offs.push(alt_af_pool.len());
                        }
                        PreparedSomaticContig {
                            fasta_cid: cid,
                            name: name.clone(),
                            tumor_reads: joint.tumor_reads,
                            normal_reads: joint.normal_reads,
                            packed_pool: joint.packed_pool,
                            cig_pool: joint.cig_pool,
                            name_pool: joint.name_pool,
                            tumor_name_meta: joint.tumor_name_meta,
                            normal_name_meta: joint.normal_name_meta,
                            sites,
                            examples,
                            normals,
                            feats,
                            alt_af_pool,
                            site_af_offs,
                            pon_entries,
                            prep_s: tp0.elapsed().as_secs_f64(),
                            n_windows: joint.n_windows,
                            n_assembled: joint.n_assembled,
                            n_realigned: joint.n_realigned,
                        }
                    })
                } else {
                    let normal_bam = normal_bam_ref.expect("paired mode validated normal_bam");
                    let n_tid = normal_tids[name];
                    let load_res: io::Result<(SampleReadBuf, SampleReadBuf)> =
                        if tumor_has_bai && normal_has_bai {
                            std::thread::scope(|s| {
                                let th = s.spawn(|| {
                                    load_contig_reads_indexed(tumor_bam, t_tid, clen, target_ivs)
                                });
                                let nh = s.spawn(|| {
                                    load_contig_reads_indexed(normal_bam, n_tid, clen, target_ivs)
                                });
                                let tb = th
                                    .join()
                                    .map_err(|_| io::Error::other("tumor BAM loader panicked"))??;
                                let nb = nh
                                    .join()
                                    .map_err(|_| io::Error::other("normal BAM loader panicked"))??;
                                Ok((tb, nb))
                            })
                        } else {
                            let tb = if let Some(u) = tumor_unindexed.as_mut() {
                                Ok(u[slot].take().unwrap_or_default())
                            } else {
                                load_contig_reads_indexed(tumor_bam, t_tid, clen, target_ivs)
                            };
                            let nb = if let Some(u) = normal_unindexed.as_mut() {
                                Ok(u[slot].take().unwrap_or_default())
                            } else {
                                load_contig_reads_indexed(normal_bam, n_tid, clen, target_ivs)
                            };
                            match (tb, nb) {
                                (Ok(t), Ok(n)) => Ok((t, n)),
                                (Err(e), _) | (_, Err(e)) => Err(e),
                            }
                        };

                    load_res.map(|(t_buf, n_buf)| {
                        let refseq = fasta_ref.contig(cid);
                        let joint = prep_pool.install(|| joint_realign_contig(t_buf, n_buf, refseq));
                        let (sites, examples, normals, feats) = prep_pool.install(|| {
                            discover_somatic_candidates_with_thresholds(
                                &joint.tumor_reads,
                                &joint.normal_reads,
                                &joint.packed_pool,
                                &joint.cig_pool,
                                refseq,
                                target_ivs,
                                min_frac_snps,
                                min_frac_indels,
                                extract_sm_feats,
                            )
                        });
                        PreparedSomaticContig {
                            fasta_cid: cid,
                            name: name.clone(),
                            tumor_reads: joint.tumor_reads,
                            normal_reads: joint.normal_reads,
                            packed_pool: joint.packed_pool,
                            cig_pool: joint.cig_pool,
                            name_pool: joint.name_pool,
                            tumor_name_meta: joint.tumor_name_meta,
                            normal_name_meta: joint.normal_name_meta,
                            sites,
                            examples,
                            normals,
                            feats,
                            alt_af_pool: Vec::new(),
                            site_af_offs: Vec::new(),
                            pon_entries: 0,
                            prep_s: tp0.elapsed().as_secs_f64(),
                            n_windows: joint.n_windows,
                            n_assembled: joint.n_assembled,
                            n_realigned: joint.n_realigned,
                        }
                    })
                };

                let is_err = res.is_err();
                if tx.send(res).is_err() || is_err {
                    break;
                }
            }
        });

        for item in rx {
            let mut pc = item?;
            if pc.examples.is_empty() {
                if is_tumor_only {
                    eprintln!(
                        "[bmb-ds] [{:>5}] t_reads={:8} pon={:7} | sites=0 | prep={:.2}s",
                        pc.name,
                        pc.tumor_reads.len(),
                        pc.pon_entries,
                        pc.prep_s
                    );
                } else {
                    eprintln!(
                        "[bmb-ds] [{:>5}] t_reads={:8} n_reads={:8} | sites=0 | prep={:.2}s",
                        pc.name,
                        pc.tumor_reads.len(),
                        pc.normal_reads.len(),
                        pc.prep_s
                    );
                }
                continue;
            }
            let tg0 = Instant::now();
            let refseq = fasta_ref.contig(pc.fasta_cid);
            let n_ex = pc.examples.len();

            // 1. Small Model MLP on GPU (paired WGS default; skipped for WES, tumor-only, or --no-small-model).
            let hard_idx: Vec<usize> = if engine.has_small_model() {
                let expected_feats = n_ex * model_spec.sm_in_feats;
                if pc.feats.len() != expected_feats {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "Small Model feature buffer length mismatch at contig {}: got {}, expected {} ({} examples x {} features)",
                            pc.name,
                            pc.feats.len(),
                            expected_feats,
                            n_ex,
                            model_spec.sm_in_feats
                        ),
                    ));
                }
                let mut sm_probs = vec![0.0f32; n_ex * 3];
                engine
                    .small_model_batch(&pc.feats, n_ex, &mut sm_probs)
                    .map_err(|e| io::Error::other(format!("GPU small model: {e}")))?;
                pc.feats.clear();
                pc.feats.shrink_to_fit();

                let mut hard = Vec::with_capacity(n_ex / 2);
                for i in 0..n_ex {
                    let p = [
                        f64::from(sm_probs[3 * i]),
                        f64::from(sm_probs[3 * i + 1]),
                        f64::from(sm_probs[3 * i + 2]),
                    ];
                    pc.examples[i].p = validate_gpu_prob_triple(p, "small model", &pc.name, i)?;
                }
                for st in &pc.sites {
                    let slice = &mut pc.examples[st.ex_start..st.ex_start + st.ex_count];
                    if !resolve_site_small_model(slice) {
                        hard.extend(st.ex_start..st.ex_start + st.ex_count);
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

            // 2. Double-buffered async pileup render || Inception-v3 GPU inference for unresolved sites.
            if !hard_idx.is_empty() {
                let t_lookback = read_lookback_for(&pc.tumor_reads);
                let n_lookback = read_lookback_for(&pc.normal_reads);

                let rd_ranges: Vec<((usize, usize), (usize, usize))> = render_pool.install(|| {
                    hard_idx
                        .par_iter()
                        .map(|&ei| {
                            let st = &pc.sites[pc.examples[ei].site_idx];
                            let t_lo_pos = st.pos.saturating_sub(t_lookback);
                            let hi_pos = st.end_pos.saturating_add(6);
                            let t_lo = pc.tumor_reads.partition_point(|r| r.pos < t_lo_pos);
                            let t_hi =
                                t_lo + pc.tumor_reads[t_lo..].partition_point(|r| r.pos < hi_pos);
                            let (n_lo, n_hi) = if is_tumor_only {
                                (0, 0)
                            } else {
                                let n_lo_pos = st.pos.saturating_sub(n_lookback);
                                let n_lo = pc.normal_reads.partition_point(|r| r.pos < n_lo_pos);
                                let n_hi = n_lo
                                    + pc.normal_reads[n_lo..].partition_point(|r| r.pos < hi_pos);
                                (n_lo, n_hi)
                            };
                            ((n_lo, n_hi), (t_lo, t_hi))
                        })
                        .collect()
                });

                let n_batches = n_hard.div_ceil(batch);
                let render_into = |base: usize, cur_b: usize, dst: &mut [u8]| {
                    let (live, tail) = dst.split_at_mut(cur_b * img_bytes);
                    tail.fill(0);
                    render_pool.install(|| {
                        live.par_chunks_mut(img_bytes)
                            .enumerate()
                            .for_each(|(bi, img_slice)| {
                                img_slice.fill(0);
                                let hi = base + bi;
                                let ex = &pc.examples[hard_idx[hi]];
                                let st = &pc.sites[ex.site_idx];
                                let ((n_lo, n_hi), (t_lo, t_hi)) = rd_ranges[hi];
                                if is_tumor_only {
                                    let af_s = pc.site_af_offs[ex.site_idx];
                                    let af_e = pc.site_af_offs[ex.site_idx + 1];
                                    render_tumor_only_pileup_image_with_names(
                                        st,
                                        ex,
                                        refseq,
                                        &pc.tumor_reads,
                                        t_lo,
                                        t_hi,
                                        &pc.name_pool,
                                        &pc.tumor_name_meta,
                                        &pc.packed_pool,
                                        &pc.cig_pool,
                                        sort_by_alt,
                                        &pc.alt_af_pool[af_s..af_e],
                                        img_slice,
                                    );
                                } else {
                                    render_somatic_pileup_image_with_names(
                                        st,
                                        ex,
                                        refseq,
                                        &pc.normal_reads,
                                        n_lo,
                                        n_hi,
                                        &pc.tumor_reads,
                                        t_lo,
                                        t_hi,
                                        &pc.name_pool,
                                        &pc.normal_name_meta,
                                        &pc.tumor_name_meta,
                                        &pc.packed_pool,
                                        &pc.cig_pool,
                                        sort_by_alt,
                                        img_slice,
                                    );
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
                    for i in 0..cur_b {
                        let p = [
                            f64::from(prob_slots[cur][3 * i]),
                            f64::from(prob_slots[cur][3 * i + 1]),
                            f64::from(prob_slots[cur][3 * i + 2]),
                        ];
                        hard_probs[base + i] = validate_gpu_prob_triple(
                            p,
                            "inception",
                            &pc.name,
                            hard_idx[base + i],
                        )?;
                    }
                }
                for (hi, probs) in hard_probs.into_iter().enumerate() {
                    pc.examples[hard_idx[hi]].p = probs;
                }
            }

            let mut out_buf = String::with_capacity(4 << 20);
            let mut c_pass = 0usize;
            let mut c_pon = 0usize;
            let mut c_germ = 0usize;
            let mut c_pon_s = 0.0f64;

            if let Some(pf_path) = cfg.pon_filter.as_deref()
                && !deferred_unidx_pon
            {
                let mut positions0 = Vec::with_capacity(pc.sites.len());
                let mut calls = Vec::with_capacity(pc.sites.len());
                for (si, st) in pc.sites.iter().enumerate() {
                    let site_exs = &pc.examples[st.ex_start..st.ex_start + st.ex_count];
                    positions0.push(st.pos);
                    calls.push(postprocess_somatic_site(
                        st,
                        &pc.normals[si],
                        site_exs,
                        DS_QUAL_FILTER,
                    ));
                }
                let t_pon = Instant::now();
                if let Some(tbx) = pon_filter_tabix.as_ref() {
                    c_pon = apply_pon_filter_contig_indexed(tbx, &pc.name, &positions0, &mut calls)?;
                } else {
                    let mut wanted: HashMap<String, HashSet<PonFilterKey>> = HashMap::new();
                    let entry = wanted.entry(pc.name.clone()).or_default();
                    for (&pos0, call) in positions0.iter().zip(calls.iter()) {
                        if call.filter == "PASS" {
                            entry.insert(pon_filter_key_from_alleles(
                                u64::from(pos0) + 1,
                                &call.ref_allele,
                                &call.alt_alleles,
                            ));
                        }
                    }
                    let matched = match_pon_filter_unindexed(pf_path, active_ref, &wanted)?;
                    unidx_pon_streamed = true;
                    if let Some(contig_matched) = matched.get(&pc.name) {
                        c_pon = apply_pon_filter_matches_to_calls(
                            &positions0,
                            &mut calls,
                            contig_matched,
                        );
                    }
                }
                c_pon_s = t_pon.elapsed().as_secs_f64();
                pon_wall_s += c_pon_s;
                for (pos0, call) in positions0.into_iter().zip(calls) {
                    match call.filter {
                        "PASS" => {
                            somatic_pass += 1;
                            c_pass += 1;
                        }
                        "PON" => pon_filtered += 1,
                        "LowQual" => somatic_lowqual += 1,
                        "GERMLINE" => {
                            germline += 1;
                            c_germ += 1;
                        }
                        "RefCall" => ref_calls += 1,
                        _ => no_calls += 1,
                    }
                    if cfg.only_pass && call.filter != "PASS" {
                        continue;
                    }
                    write_somatic_vcf_record(
                        &mut out_buf,
                        &pc.name,
                        pos0,
                        &call,
                        include_normal_fields,
                    );
                    if out_buf.len() >= 4 << 20 {
                        vcf.write_all(out_buf.as_bytes())?;
                        out_buf.clear();
                    }
                }
                if !out_buf.is_empty() {
                    vcf.write_all(out_buf.as_bytes())?;
                }
            } else {
                for (si, st) in pc.sites.iter().enumerate() {
                    let site_exs = &pc.examples[st.ex_start..st.ex_start + st.ex_count];
                    let call =
                        postprocess_somatic_site(st, &pc.normals[si], site_exs, DS_QUAL_FILTER);
                    match call.filter {
                        "PASS" => {
                            somatic_pass += 1;
                            c_pass += 1;
                            if deferred_unidx_pon {
                                unidx_wanted_keys
                                    .entry(pc.name.clone())
                                    .or_default()
                                    .insert(pon_filter_key_from_alleles(
                                        u64::from(st.pos) + 1,
                                        &call.ref_allele,
                                        &call.alt_alleles,
                                    ));
                            }
                        }
                        "LowQual" => somatic_lowqual += 1,
                        "GERMLINE" => {
                            germline += 1;
                            c_germ += 1;
                        }
                        "RefCall" => ref_calls += 1,
                        _ => no_calls += 1,
                    }
                    if cfg.only_pass && call.filter != "PASS" {
                        continue;
                    }
                    write_somatic_vcf_record(
                        &mut out_buf,
                        &pc.name,
                        st.pos,
                        &call,
                        include_normal_fields,
                    );
                    if out_buf.len() >= 4 << 20 {
                        if let Some(pw) = pre_pon_writer.as_mut() {
                            pw.write_all(out_buf.as_bytes())?;
                        } else {
                            vcf.write_all(out_buf.as_bytes())?;
                        }
                        out_buf.clear();
                    }
                }
                if !out_buf.is_empty() {
                    if let Some(pw) = pre_pon_writer.as_mut() {
                        pw.write_all(out_buf.as_bytes())?;
                    } else {
                        vcf.write_all(out_buf.as_bytes())?;
                    }
                }
            }

            let gs = (tg0.elapsed().as_secs_f64() - c_pon_s).max(0.0);
            total_sites += pc.sites.len();
            total_examples += n_ex;
            total_sm_resolved += n_sm_resolved;
            inference_wall_s += gs;
            let sm_pct = 100.0 * (n_sm_resolved as f64) / (n_ex.max(1) as f64);
            let pon_tag = if cfg.pon_filter.is_some() && !deferred_unidx_pon {
                format!(" PON={c_pon:5} ({c_pon_s:.2}s)")
            } else {
                String::new()
            };
            if is_tumor_only {
                eprintln!(
                    "[bmb-ds] [{:>5}] t_reads={:8} pon={:7} | realign={}/{}/{} | sites={:6} ex={:6} | PASS={:5}{pon_tag} GERMLINE={:6} | prep={:.1}s call={:.1}s ({:.0} ex/s)",
                    pc.name,
                    pc.tumor_reads.len(),
                    pc.pon_entries,
                    pc.n_windows,
                    pc.n_assembled,
                    pc.n_realigned,
                    pc.sites.len(),
                    n_ex,
                    c_pass,
                    c_germ,
                    pc.prep_s,
                    gs,
                    n_ex as f64 / gs.max(0.001)
                );
            } else {
                eprintln!(
                    "[bmb-ds] [{:>5}] t_reads={:8} n_reads={:8} | realign={}/{}/{} | sites={:6} ex={:6} sm={:.1}% hard={:6} | PASS={:5}{pon_tag} GERMLINE={:6} | prep={:.1}s call={:.1}s ({:.0} ex/s)",
                    pc.name,
                    pc.tumor_reads.len(),
                    pc.normal_reads.len(),
                    pc.n_windows,
                    pc.n_assembled,
                    pc.n_realigned,
                    pc.sites.len(),
                    n_ex,
                    sm_pct,
                    n_hard,
                    c_pass,
                    c_germ,
                    pc.prep_s,
                    gs,
                    n_ex as f64 / gs.max(0.001)
                );
            }
        }

        prep_handle
            .join()
            .map_err(|_| io::Error::other("somatic prep thread panicked"))?;
        Ok(())
    })?;

    if let Some(pf_path) = cfg.pon_filter.as_deref()
        && pon_filter_tabix.is_none()
    {
        if let Some(mut pw) = pre_pon_writer.take() {
            pw.flush()?;
            drop(pw);
            let t_pon = Instant::now();
            let matched = match_pon_filter_unindexed(pf_path, &active_contigs, &unidx_wanted_keys)?;
            let pre_reader = BufReader::with_capacity(4 << 20, File::open(&pre_pon_path)?);
            let n_filt =
                rewrite_pre_pon_vcf_stream(pre_reader, |b| vcf.write_all(b), &matched, cfg.only_pass)?;
            pon_filtered += n_filt;
            somatic_pass = somatic_pass.saturating_sub(n_filt);
            pon_wall_s += t_pon.elapsed().as_secs_f64();
            let _ = fs::remove_file(&pre_pon_path);
            eprintln!(
                "[bmb-ds] PON filter (unindexed): filtered {n_filt} PASS call(s) in {pon_wall_s:.2} s"
            );
        } else if !unidx_pon_streamed {
            // Single-contig run with 0 candidate sites: still stream & validate unindexed PON VCF.
            let t_pon = Instant::now();
            let _ = match_pon_filter_unindexed(pf_path, &active_contigs, &HashMap::new())?;
            pon_wall_s += t_pon.elapsed().as_secs_f64();
        }
    }

    vcf.finish()?;
    if is_bgzf {
        write_tbi_htsjdk_vcf(&stage_vcf, &stage_tbi)?;
        let tbi_path = PathBuf::from(format!("{}.tbi", cfg.out_vcf.display()));
        publish_vcf_pair(&stage_vcf, &cfg.out_vcf, Some((&stage_tbi, &tbi_path)))?;
    } else {
        publish_vcf_pair(&stage_vcf, &cfg.out_vcf, None)?;
    }

    let total_wall_s = t0.elapsed().as_secs_f64();
    let total_sm_pct = 100.0 * (total_sm_resolved as f64) / (total_examples.max(1) as f64);
    if cfg.pon_filter.is_some() {
        eprintln!(
            "[bmb-ds] COMPLETE ({}, {}): PASS={somatic_pass} PON={pon_filtered} LowQual={somatic_lowqual} GERMLINE={germline} RefCall={ref_calls} NoCall={no_calls} ({total_sites} sites, {total_examples} examples, sm={total_sm_resolved} [{total_sm_pct:.1}%], pon={pon_wall_s:.2}s) in {total_wall_s:.2} s (call={inference_wall_s:.2} s, {:.0} ex/s) -> {}",
            cfg.preset.label(),
            backend_label,
            total_examples as f64 / inference_wall_s.max(0.01),
            cfg.out_vcf.display()
        );
    } else {
        eprintln!(
            "[bmb-ds] COMPLETE ({}, {}): PASS={somatic_pass} LowQual={somatic_lowqual} GERMLINE={germline} RefCall={ref_calls} NoCall={no_calls} ({total_sites} sites, {total_examples} examples, sm={total_sm_resolved} [{total_sm_pct:.1}%]) in {total_wall_s:.2} s (call={inference_wall_s:.2} s, {:.0} ex/s) -> {}",
            cfg.preset.label(),
            backend_label,
            total_examples as f64 / inference_wall_s.max(0.01),
            cfg.out_vcf.display()
        );
    }

    Ok(DeepSomaticReport {
        total_sites,
        total_examples,
        total_sm_resolved,
        somatic_pass,
        pon_filtered,
        somatic_lowqual,
        germline,
        ref_calls,
        no_calls,
        total_wall_s,
        inference_wall_s,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use bmb_io::bam::{BinRule, Record};

    fn pack_bases_bq(seq: &[u8], bq: u8) -> Vec<u8> {
        seq.iter()
            .map(|&b| {
                let b2 = base_to_2bit(b);
                if b2 < 4 { (b2 << 6) | bq.min(62) } else { 0x3F }
            })
            .collect()
    }

    fn make_raw_bam_record(
        pos: i32,
        flag: u16,
        mapq: u8,
        cigar: Vec<u32>,
        seq: &[u8],
        qual: Vec<u8>,
    ) -> Vec<u8> {
        let rec = Record {
            ref_id: 0,
            pos,
            mapq,
            flag,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 300,
            read_name: b"r1".to_vec(),
            cigar,
            seq: seq.to_vec(),
            qual,
            tags: Vec::new(),
        };
        let mut raw = Vec::new();
        rec.encode(BinRule::Htsjdk, &mut raw).unwrap();
        raw
    }

    #[test]
    fn bam_cigar_conversion_merges_m_eq_x_and_skips_hard_clips() {
        // 5H 10= 1X 4= 2I 3M 2D 5S 1P 4N 3M
        let raw = [
            (5 << 4) | 5,
            (10 << 4) | 7,
            (1 << 4) | 8,
            (4 << 4) | 7,
            (2 << 4) | 1,
            (3 << 4),
            (2 << 4) | 2,
            (5 << 4) | 4,
            (1 << 4) | 6,
            (4 << 4) | 3,
            (3 << 4),
        ];
        let mut out = Vec::new();
        let (ref_len, q_len) = convert_bam_cigar(raw.into_iter(), &mut out).unwrap();
        assert_eq!(
            out,
            vec![
                15 << 4,         // merged 10= + 1X + 4= -> 15M
                (2 << 4) | 1,    // 2I
                3 << 4,          // 3M
                (2 << 4) | 2,    // 2D
                (5 << 4) | 3,    // 5S -> op 3
                (4 << 4) | 4,    // 4N -> op 4
                3 << 4,          // 3M
            ]
        );
        assert_eq!(ref_len, 15 + 3 + 2 + 4 + 3);
        assert_eq!(q_len, 15 + 2 + 3 + 5 + 3);
    }

    #[test]
    fn bam_read_filtering_enforces_deepsomatic_read_requirements() {
        let seq = b"ACGTACGTAC";
        let q30 = vec![30u8; seq.len()];
        let cig = vec![(seq.len() as u32) << 4];

        let mut out = SampleReadBuf::default();
        let mut cig_tmp = Vec::new();

        // Good read
        let good = make_raw_bam_record(100, 0, 60, cig.clone(), seq, q30.clone());
        assert!(
            filter_and_pack_bam_record(
                RecordView::new(&good).unwrap(),
                &mut cig_tmp,
                &mut out,
                None
            )
            .unwrap()
        );
        assert_eq!(out.reads.len(), 1);
        assert_eq!(out.reads[0].pos, 100);
        assert_eq!(out.reads[0].end_pos, 110);
        assert_eq!(out.reads[0].abs_tlen, 300);

        // Rejected flags: unmapped, secondary, QC-fail, dup, supplementary
        for bad_flag in [0x4u16, 0x100, 0x200, 0x400, 0x800] {
            let raw = make_raw_bam_record(100, bad_flag, 60, cig.clone(), seq, q30.clone());
            assert!(
                !filter_and_pack_bam_record(
                    RecordView::new(&raw).unwrap(),
                    &mut cig_tmp,
                    &mut out,
                    None
                )
                .unwrap(),
                "flag 0x{bad_flag:x} must be filtered"
            );
        }

        // Low MQ (< 5) rejected, MQ == 5 accepted
        let mq4 = make_raw_bam_record(100, 0, 4, cig.clone(), seq, q30.clone());
        assert!(
            !filter_and_pack_bam_record(
                RecordView::new(&mq4).unwrap(),
                &mut cig_tmp,
                &mut out,
                None
            )
            .unwrap()
        );
        let mq5 = make_raw_bam_record(100, 0x10, 5, cig.clone(), seq, q30.clone());
        assert!(
            filter_and_pack_bam_record(
                RecordView::new(&mq5).unwrap(),
                &mut cig_tmp,
                &mut out,
                None
            )
            .unwrap()
        );
        assert_eq!(out.reads.len(), 2);
        assert_eq!(out.reads[1].is_rev, 1);

        // Missing base qualities (all 0xFF) rejected
        let missing_q = make_raw_bam_record(100, 0, 60, cig, seq, vec![0xFFu8; seq.len()]);
        assert!(
            !filter_and_pack_bam_record(
                RecordView::new(&missing_q).unwrap(),
                &mut cig_tmp,
                &mut out,
                None
            )
            .unwrap()
        );

        // Empty sequence rejected
        let empty = make_raw_bam_record(100, 0, 60, vec![], b"", vec![]);
        assert!(
            !filter_and_pack_bam_record(
                RecordView::new(&empty).unwrap(),
                &mut cig_tmp,
                &mut out,
                None
            )
            .unwrap()
        );

        // Oversized read (> MAX_REALIGN_READ_LEN) returns explicit InvalidData error
        let long_seq = vec![b'A'; MAX_REALIGN_READ_LEN + 1];
        let long_cig = vec![((MAX_REALIGN_READ_LEN + 1) as u32) << 4];
        let long_q = vec![30u8; MAX_REALIGN_READ_LEN + 1];
        let long_rec = make_raw_bam_record(100, 0, 60, long_cig, &long_seq, long_q);
        let long_err = filter_and_pack_bam_record(
            RecordView::new(&long_rec).unwrap(),
            &mut cig_tmp,
            &mut out,
            None,
        )
        .unwrap_err();
        assert_eq!(long_err.kind(), io::ErrorKind::InvalidData);
    }

    #[test]
    fn stacked_200x221x7_pileup_renders_normal_top_tumor_bottom_and_alt_sorting() {
        let refseq = vec![b'A'; 400];
        let site_pos = 150u32;
        let site = Site {
            pos: site_pos,
            end_pos: site_pos + 1,
            ref_seq: vec![b'A'],
            dp: 4,
            ref_cnt: 2,
            alts: vec![AltAllele {
                kind: 0,
                snp_base: b'G',
                indel_len: 0,
                anchor: 0,
                ins_seq: Vec::new(),
                vcf_alt: vec![b'G'],
                stat: BaseStat {
                    cnt: 2,
                    ..BaseStat::default()
                },
                stat_all: BaseStat::default(),
            }],
            ex_start: 0,
            ex_count: 1,
        };
        let ex = Example {
            site_idx: 0,
            a1: 0,
            a2: -1,
            is_snp_only: true,
            p: [0.0; 3],
            resolved_sm: false,
        };

        let mut packed_pool = Vec::new();
        let mut cig_pool = Vec::new();
        let mut add_read = |pos: u32, seq: &[u8], mq: u8, is_rev: u8| -> CompactRead {
            let seq_off = packed_pool.len() as u64;
            let cig_off = cig_pool.len() as u64;
            packed_pool.extend_from_slice(&pack_bases_bq(seq, 30));
            cig_pool.push((seq.len() as u32) << 4);
            CompactRead {
                seq_off,
                cig_off,
                pos,
                end_pos: pos + seq.len() as u32,
                seq_len: seq.len() as u16,
                n_cig: 1,
                abs_tlen: 400,
                mq,
                is_rev,
            }
        };

        // Normal: 1 REF read at pos 140 ('A' at 150)
        let normal_reads = vec![add_read(140, &[b'A'; 30], 60, 0)];

        // Tumor: earlier REF read at pos 135, later ALT ('G') read at pos 145
        let mut alt_seq = vec![b'A'; 30];
        alt_seq[(site_pos - 145) as usize] = b'G';
        let tumor_reads = vec![
            add_read(135, &[b'A'; 30], 60, 0),
            add_read(145, &alt_seq, 60, 1),
        ];

        // With sort_by_alt_allele_support = true (WGS)
        let mut img_wgs = vec![0u8; DS_IMG_BYTES];
        render_somatic_pileup_image(
            &site,
            &ex,
            &refseq,
            &normal_reads,
            0,
            normal_reads.len(),
            &tumor_reads,
            0,
            tumor_reads.len(),
            &packed_pool,
            &cig_pool,
            true,
            &mut img_wgs,
        );

        fn px_at(img: &[u8], row: usize, col: usize) -> &[u8] {
            let off = (row * DS_IMG_W + col) * DS_IMG_C;
            &img[off..off + DS_IMG_C]
        }

        // Reference headers at rows 0..5 (normal) and 100..105 (tumor)
        let expected_ref_px = [base_color(b'A'), 254, 254, 70, 152, 50, 254];
        for r in 0..5 {
            assert_eq!(px_at(&img_wgs, r, 110), &expected_ref_px);
            assert_eq!(px_at(&img_wgs, 100 + r, 110), &expected_ref_px);
        }

        // Normal row 5: REF 'A' read, non-supporting (ch4=152), matches ref (ch5=50)
        let n_px = px_at(&img_wgs, 5, 110);
        assert_eq!(n_px[0], base_color(b'A'));
        assert_eq!(n_px[4], 152);
        assert_eq!(n_px[5], 50);
        // Normal row 6 is zero-padded
        assert_eq!(px_at(&img_wgs, 6, 110), &[0u8; 7]);

        // Tumor row 105: ALT 'G' read MUST sort first (group 0) despite pos 145 > 135!
        let t_alt_px = px_at(&img_wgs, 105, 110);
        assert_eq!(t_alt_px[0], base_color(b'G'));
        assert_eq!(t_alt_px[3], 240); // reverse strand
        assert_eq!(t_alt_px[4], 254); // supports variant
        assert_eq!(t_alt_px[5], 254); // differs from ref
        // Tumor row 106: REF 'A' read sorts second (group 1)
        let t_ref_px = px_at(&img_wgs, 106, 110);
        assert_eq!(t_ref_px[0], base_color(b'A'));
        assert_eq!(t_ref_px[3], 70);
        assert_eq!(t_ref_px[4], 152);
        assert_eq!(t_ref_px[5], 50);

        // With sort_by_alt_allele_support = false (WES): sorted by pos, so REF (pos 135) is row 105!
        let mut img_wes = vec![0u8; DS_IMG_BYTES];
        render_somatic_pileup_image(
            &site,
            &ex,
            &refseq,
            &normal_reads,
            0,
            normal_reads.len(),
            &tumor_reads,
            0,
            tumor_reads.len(),
            &packed_pool,
            &cig_pool,
            false,
            &mut img_wes,
        );
        assert_eq!(px_at(&img_wes, 105, 110)[0], base_color(b'A'));
        assert_eq!(px_at(&img_wes, 106, 110)[0], base_color(b'G'));
    }

    #[test]
    fn candidate_discovery_respects_vaf_thresholds_and_normal_exclusion() {
        let refseq = vec![b'A'; 300];
        let mut packed_pool = Vec::new();
        let mut cig_pool = Vec::new();
        let mut tumor_reads = Vec::new();
        let mut normal_reads = Vec::new();

        let mut push_read = |dst: &mut Vec<CompactRead>, pos: u32, seq: &[u8]| {
            let seq_off = packed_pool.len() as u64;
            let cig_off = cig_pool.len() as u64;
            packed_pool.extend_from_slice(&pack_bases_bq(seq, 35));
            cig_pool.push((seq.len() as u32) << 4);
            dst.push(CompactRead {
                seq_off,
                cig_off,
                pos,
                end_pos: pos + seq.len() as u32,
                seq_len: seq.len() as u16,
                n_cig: 1,
                abs_tlen: 300,
                mq: 60,
                is_rev: 0,
            });
        };

        // 60 tumor reads covering [50, 150):
        // - pos 60: 2/60 = 0.0333 >= 0.029 ('C') -> somatic candidate kept (normal 0/10)
        // - pos 80: 1/60 = 0.0167 < 0.029 ('G')  -> dropped (cnt < 2 & vaf < 0.029)
        // - pos 100: 10/60 = 0.167 ('T'), normal 6/10 = 0.60 > 0.50 -> excluded by normal filter!
        // - pos 120: 10/60 = 0.167 ('C'), normal 5/10 = 0.50 (<= 0.50) -> kept (boundary check)!
        for i in 0..60 {
            let mut seq = vec![b'A'; 100];
            if i < 2 {
                seq[10] = b'C'; // pos 60
            }
            if i < 1 {
                seq[30] = b'G'; // pos 80
            }
            if i < 10 {
                seq[50] = b'T'; // pos 100
                seq[70] = b'C'; // pos 120
            }
            push_read(&mut tumor_reads, 50, &seq);
        }
        for i in 0..10 {
            let mut seq = vec![b'A'; 100];
            if i < 6 {
                seq[50] = b'T'; // pos 100: 6/10 = 0.6 > 0.5 -> excluded
            }
            if i < 5 {
                seq[70] = b'C'; // pos 120: 5/10 = 0.5 <= 0.5 -> kept
            }
            push_read(&mut normal_reads, 50, &seq);
        }

        let (sites, examples, normals) = discover_somatic_candidates(
            &tumor_reads,
            &normal_reads,
            &packed_pool,
            &cig_pool,
            &refseq,
            None,
        );
        let positions: Vec<u32> = sites.iter().map(|s| s.pos).collect();
        assert_eq!(positions, vec![60, 120]);
        assert_eq!(examples.len(), 2);
        assert_eq!(normals[0], SomaticSiteNormal { dp: 10, ref_cnt: 10, alt_cnts: vec![0] });
        assert_eq!(normals[1], SomaticSiteNormal { dp: 10, ref_cnt: 5, alt_cnts: vec![5] });

        // Target BED filtering restricts candidates to [55, 70)
        let targets = [(55u32, 70u32)];
        let (t_sites, _, _) = discover_somatic_candidates(
            &tumor_reads,
            &normal_reads,
            &packed_pool,
            &cig_pool,
            &refseq,
            Some(&targets),
        );
        assert_eq!(t_sites.iter().map(|s| s.pos).collect::<Vec<_>>(), vec![60]);
    }

    #[test]
    fn somatic_postprocessing_matches_upstream_writesomatic_and_normal_fields() {
        let mk_alt = |base: u8, cnt: u16| AltAllele {
            kind: 0,
            snp_base: base,
            indel_len: 0,
            anchor: 0,
            ins_seq: Vec::new(),
            vcf_alt: vec![base],
            stat: BaseStat {
                cnt,
                ..BaseStat::default()
            },
            stat_all: BaseStat::default(),
        };
        let site1 = Site {
            pos: 100,
            end_pos: 101,
            ref_seq: vec![b'A'],
            dp: 50,
            ref_cnt: 40,
            alts: vec![mk_alt(b'G', 10)],
            ex_start: 0,
            ex_count: 1,
        };
        let norm1 = SomaticSiteNormal {
            dp: 40,
            ref_cnt: 39,
            alt_cnts: vec![1],
        };
        let mk_ex = |a1: usize, a2: i32, p: [f64; 3]| Example {
            site_idx: 0,
            a1,
            a2,
            is_snp_only: true,
            p,
            resolved_sm: false,
        };

        // 1. SOMATIC PASS (`best == 2`, QUAL >= 1.0)
        let c_som =
            postprocess_somatic_site(&site1, &norm1, &[mk_ex(0, -1, [0.001, 0.009, 0.990])], 1.0);
        assert_eq!(c_som.gt, "1/1");
        assert_eq!(c_som.filter, "PASS");
        assert!((c_som.qual - 30.0).abs() < 0.1);
        assert_eq!(c_som.gq, 20);
        assert_eq!(c_som.norm_dp, 40);
        assert_eq!(c_som.norm_ref_cnt, 39);
        assert_eq!(c_som.norm_alt_cnts, vec![1]);
        let mut pl = String::new();
        write_pl_somatic(&mut pl, &c_som.gprobs);
        assert_eq!(pl, "30,20,0");

        let mut rec = String::new();
        write_somatic_vcf_record(&mut rec, "chr1", 100, &c_som, true);
        assert!(rec.contains("\tGT:GQ:DP:AD:VAF:PL:NDP:NAD:NAF\t1/1:20:50:40,10:0.2:30,20,0:40:39,1:0.025\n"));

        // 2. GERMLINE (`best == 1` -> GT rewritten to 0/0, FILTER = GERMLINE)
        let c_germ =
            postprocess_somatic_site(&site1, &norm1, &[mk_ex(0, -1, [0.001, 0.998, 0.001])], 1.0);
        assert_eq!(c_germ.gt, "0/0");
        assert_eq!(c_germ.filter, "GERMLINE");
        assert_eq!(c_germ.gq, 27);

        // 3. REF high-GQ (`best == 0`, GQ >= 20 -> 0/0 + RefCall)
        let c_ref =
            postprocess_somatic_site(&site1, &norm1, &[mk_ex(0, -1, [0.995, 0.003, 0.002])], 1.0);
        assert_eq!(c_ref.gt, "0/0");
        assert_eq!(c_ref.filter, "RefCall");
        assert_eq!(c_ref.gq, 23);

        // 4. REF low-GQ (`best == 0`, GQ < 20 -> ./. + NoCall, matching postprocess_variants.py)
        let c_low_ref =
            postprocess_somatic_site(&site1, &norm1, &[mk_ex(0, -1, [0.60, 0.25, 0.15])], 1.0);
        assert_eq!(c_low_ref.gt, "./.");
        assert_eq!(c_low_ref.filter, "NoCall");

        // 5. Low-GQ REF (`best == 0`, QUAL < 1.0 -> NoCall) vs SOMATIC LowQual (`best == 2`, QUAL < 5.0 -> 1/1 + LowQual)
        let c_lq_ref =
            postprocess_somatic_site(&site1, &norm1, &[mk_ex(0, -1, [0.85, 0.05, 0.10])], 1.0);
        assert_eq!(c_lq_ref.gt, "./.");
        assert_eq!(c_lq_ref.filter, "NoCall");
        let c_lq_som =
            postprocess_somatic_site(&site1, &norm1, &[mk_ex(0, -1, [0.40, 0.15, 0.45])], 5.0);
        assert_eq!(c_lq_som.gt, "1/1");
        assert_eq!(c_lq_som.filter, "LowQual");

        // 6. Multiallelic `WriteSomatic` cases (2 surviving alts):
        let site2 = Site {
            pos: 200,
            end_pos: 201,
            ref_seq: vec![b'A'],
            dp: 60,
            ref_cnt: 30,
            alts: vec![mk_alt(b'C', 20), mk_alt(b'T', 10)],
            ex_start: 0,
            ex_count: 3,
        };
        let norm2 = SomaticSiteNormal {
            dp: 50,
            ref_cnt: 48,
            alt_cnts: vec![2, 0],
        };

        // 6a. Mixed (ref/germline) producing best genotype `1/2` -> MUST NOT promote to PASS;
        //     upstream `WriteSomatic` rewrites `1/2` to `0/0 GERMLINE`.
        let exs_mixed_12 = [
            mk_ex(0, -1, [0.60, 0.30, 0.10]),  // alt0: QUAL ~2.2 >= 1.0 (kept), best=REF
            mk_ex(1, -1, [0.01, 0.98, 0.01]),  // alt1: best=GERMLINE
            mk_ex(0, 1, [0.01, 0.01, 0.98]),   // pair: strong (1,2)
        ];
        let c_mixed_12 = postprocess_somatic_site(&site2, &norm2, &exs_mixed_12, 1.0);
        assert_eq!(c_mixed_12.gt, "0/0");
        assert_eq!(c_mixed_12.filter, "GERMLINE");
        assert_eq!(c_mixed_12.alt_alleles.len(), 2);
        assert_eq!(c_mixed_12.gprobs.len(), 6);
        assert_eq!(c_mixed_12.norm_alt_cnts, vec![2, 0]);

        // 6b. Compound `1/2` (germline alt0 + somatic alt1, both surviving) -> `0/0 GERMLINE` per upstream `WriteSomatic`
        let exs_12 = [
            mk_ex(0, -1, [0.001, 0.998, 0.001]),
            mk_ex(1, -1, [0.001, 0.001, 0.998]),
            mk_ex(0, 1, [0.001, 0.001, 0.998]),
        ];
        let c_12 = postprocess_somatic_site(&site2, &norm2, &exs_12, 1.0);
        assert_eq!(c_12.gt, "0/0");
        assert_eq!(c_12.filter, "GERMLINE");

        // 6c. `2/2` (both alts survive pruning, best genotype is `(2, 2)`) -> `0/0 GERMLINE` per upstream `WriteSomatic`
        let exs_22 = [
            mk_ex(0, -1, [0.50, 0.40, 0.10]),    // QUAL ~3.0 >= 1.0 (kept)
            mk_ex(1, -1, [0.001, 0.001, 0.998]), // strong alt1
            mk_ex(0, 1, [0.001, 0.001, 0.998]),
        ];
        let c_22 = postprocess_somatic_site(&site2, &norm2, &exs_22, 1.0);
        assert_eq!(c_22.gt, "0/0");
        assert_eq!(c_22.filter, "GERMLINE");

        // 6d. `1/1` (both alts survive pruning, best genotype is `(1, 1)`) -> `1/1 PASS`
        let exs_11 = [
            mk_ex(0, -1, [0.001, 0.001, 0.998]), // strong alt0
            mk_ex(1, -1, [0.50, 0.40, 0.10]),    // QUAL ~3.0 >= 1.0 (kept)
            mk_ex(0, 1, [0.001, 0.001, 0.998]),
        ];
        let c_11 = postprocess_somatic_site(&site2, &norm2, &exs_11, 1.0);
        assert_eq!(c_11.gt, "1/1");
        assert_eq!(c_11.filter, "PASS");
        assert_eq!(c_11.alt_alleles.len(), 2);
        assert_eq!(c_11.gprobs.len(), 6);

        // 7. Multiallelic where alt0 is REF (pruned by QUAL < 1.0) and alt1 is SOMATIC ->
        //    pruning reduces to 1 alt so alt1 becomes `1/1 PASS` with remapped normal counts.
        let exs_prune = [
            mk_ex(0, -1, [0.99, 0.005, 0.005]),  // alt0 C = REF (QUAL ~0.04 < 1.0 -> pruned)
            mk_ex(1, -1, [0.001, 0.009, 0.990]), // alt1 T = SOMATIC
            mk_ex(0, 1, [0.001, 0.009, 0.990]),
        ];
        let c_pruned = postprocess_somatic_site(&site2, &norm2, &exs_prune, 1.0);
        assert_eq!(c_pruned.gt, "1/1");
        assert_eq!(c_pruned.filter, "PASS");
        assert_eq!(c_pruned.alt_alleles, vec![vec![b'T']]);
        assert_eq!(c_pruned.alt_cnts, vec![10]);
        assert_eq!(c_pruned.norm_alt_cnts, vec![0]);
    }

    #[test]
    fn model_sha256_verification_covers_wgs_and_wes_presets() {
        // WGS default spec uses 94->750->750->3 Small Model; --no-small-model and WES use 0.
        let wgs_sm = DeepSomaticPreset::Wgs.model_spec();
        assert_eq!(wgs_sm.img_h, 200);
        assert_eq!(wgs_sm.img_w, 221);
        assert_eq!(wgs_sm.img_c, 7);
        assert_eq!(wgs_sm.n_classes, 3);
        assert_eq!(wgs_sm.sm_in_feats, DS_WGS_SM_FEATS);
        assert_eq!(wgs_sm.sm_hidden1, DS_WGS_SM_HIDDEN1);
        assert_eq!(wgs_sm.sm_hidden2, DS_WGS_SM_HIDDEN2);
        assert!(wgs_sm.has_small_model());
        assert!(wgs_sm.validate(true).is_ok());
        assert!(wgs_sm.validate(false).is_err());

        let wgs_nosm = DeepSomaticPreset::Wgs.model_spec_with_small_model(false);
        assert_eq!(wgs_nosm.sm_in_feats, 0);
        assert_eq!(wgs_nosm.sm_hidden1, 0);
        assert_eq!(wgs_nosm.sm_hidden2, 0);
        assert!(!wgs_nosm.has_small_model());
        assert!(wgs_nosm.validate(false).is_ok());
        assert!(wgs_nosm.validate(true).is_err());

        let wes_spec = DeepSomaticPreset::Wes.model_spec();
        assert_eq!(wes_spec.sm_in_feats, 0);
        assert_eq!(wes_spec.sm_hidden1, 0);
        assert_eq!(wes_spec.sm_hidden2, 0);
        assert!(!wes_spec.has_small_model());
        assert!(wes_spec.validate(false).is_ok());
        assert!(wes_spec.validate(true).is_err());

        for to_preset in [
            DeepSomaticPreset::WgsTumorOnly,
            DeepSomaticPreset::WesTumorOnly,
        ] {
            let spec = to_preset.model_spec();
            assert_eq!(spec.img_h, DS_TO_IMG_H);
            assert_eq!(spec.img_w, DS_IMG_W);
            assert_eq!(spec.img_c, DS_TO_IMG_C);
            assert_eq!(spec.n_classes, 3);
            assert_eq!(spec.sm_in_feats, 0);
            assert_eq!(spec.sm_hidden1, 0);
            assert_eq!(spec.sm_hidden2, 0);
            assert!(!spec.has_small_model());
            assert!(to_preset.is_tumor_only());
            assert_eq!(to_preset.img_bytes(), DS_TO_IMG_BYTES);
            assert_eq!(to_preset.min_fraction_snps(), DS_TO_MIN_FRACTION_SNPS);
            assert_eq!(to_preset.min_fraction_indels(), DS_TO_MIN_FRACTION_INDELS);
            assert!(!to_preset.sort_by_alt_allele_support());
            assert!(spec.validate(false).is_ok());
            assert!(spec.validate(true).is_err());
        }

        for preset in [
            DeepSomaticPreset::Wgs,
            DeepSomaticPreset::Wes,
            DeepSomaticPreset::WgsTumorOnly,
            DeepSomaticPreset::WesTumorOnly,
        ] {
            let dir = std::env::temp_dir().join(format!(
                "bmb_ds_model_test_{}_{}",
                preset.label(),
                std::process::id()
            ));
            let _ = fs::remove_dir_all(&dir);
            fs::create_dir_all(&dir).unwrap();
            fs::write(dir.join(preset.inc_file()), b"bogus_inc_weights").unwrap();
            fs::write(dir.join(preset.sched_file()), b"bogus_schedule").unwrap();

            // WGS with Small Model enabled MUST reject missing Small Model file, while
            // --no-small-model bypasses Small Model resolution completely.
            if let Some(sm_file) = preset.sm_file() {
                let missing_sm =
                    DeepSomaticModelPaths::resolve_with_policy(preset, Some(&dir), true, true)
                        .unwrap_err();
                assert_eq!(missing_sm.kind(), io::ErrorKind::NotFound);

                let bypass =
                    DeepSomaticModelPaths::resolve_with_policy(preset, Some(&dir), false, true)
                        .unwrap();
                assert!(bypass.sm_weights.is_none());

                fs::write(dir.join(sm_file), b"bogus_sm_weights").unwrap();
            }

            // Strict SHA-256 must reject mismatched bytes
            let err =
                DeepSomaticModelPaths::resolve_with_policy(preset, Some(&dir), true, false)
                    .unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData);
            assert!(err.to_string().contains("SHA-256 mismatch"));

            // Custom override allows resolution, and snapshot enforces policy too
            let ok =
                DeepSomaticModelPaths::resolve_with_policy(preset, Some(&dir), true, true).unwrap();
            assert_eq!(ok.sm_weights.is_some(), preset.has_small_model());
            let snap_err =
                VerifiedSomaticModelSnapshot::create_with_policy(&ok, &dir, false).unwrap_err();
            assert_eq!(snap_err.kind(), io::ErrorKind::InvalidData);

            let snap = VerifiedSomaticModelSnapshot::create_with_policy(&ok, &dir, true).unwrap();
            let snap_dir = snap.dir.clone();
            assert!(snap.paths.inc_weights.exists());
            assert!(snap.paths.schedule.exists());
            if preset.has_small_model() {
                assert!(snap.paths.sm_weights.as_ref().is_some_and(|p| p.exists()));
            } else {
                assert!(snap.paths.sm_weights.is_none());
            }
            drop(snap);
            assert!(!snap_dir.exists());

            let _ = fs::remove_dir_all(&dir);
        }

        // Verify WGS vs WES sort_by_alt_allele_support
        assert!(DeepSomaticPreset::Wgs.sort_by_alt_allele_support());
        assert!(!DeepSomaticPreset::Wes.sort_by_alt_allele_support());
    }

    #[test]
    fn small_model_94_feature_layout_and_threshold_rules() {
        // Build a 1200 bp contig crossing the 1000 bp partition boundary so we test:
        // - Combined (0..12), Normal (12..24), Tumor (24..36) BaseFeatures
        // - Per-sample `track_ref_reads` (Normal REF reads tracked ONLY when Normal itself
        //   passes candidate discovery & non-target Tumor <= 0.5 filter)
        // - Tumor context `is_cand_pos` evaluated AFTER Normal <= 0.5 exclusion
        // - Low-BQ reads (< 10) included in Small Model BaseFeatures (all-reads)
        // - Combined total_depth used in ALL 3 BaseFeature blocks (upstream lines 292-296)
        // - 7 VariantFeatures (36..43)
        // - 51 tumor VAF context features (43..94) with real TUMOR cross-tile mismatches masked
        let refseq = vec![b'A'; 1200];
        let mut packed_pool = Vec::new();
        let mut cig_pool = Vec::new();
        let mut tumor_reads = Vec::new();
        let mut normal_reads = Vec::new();

        let mut push_read =
            |dst: &mut Vec<CompactRead>, pos: u32, seq: &[u8], bqs: &[u8], mq: u8, is_rev: u8| {
                let seq_off = packed_pool.len() as u64;
                let cig_off = cig_pool.len() as u64;
                for (&b, &q) in seq.iter().zip(bqs.iter()) {
                    let b2 = base_to_2bit(b);
                    packed_pool.push(if b2 < 4 { (b2 << 6) | q.min(62) } else { 0x3F });
                }
                cig_pool.push((seq.len() as u32) << 4);
                dst.push(CompactRead {
                    seq_off,
                    cig_off,
                    pos,
                    end_pos: pos + seq.len() as u32,
                    seq_len: seq.len() as u16,
                    n_cig: 1,
                    abs_tlen: 300,
                    mq,
                    is_rev,
                });
            };

        // Site at pos 990 (inside tile 0 = [0, 1000), so offsets +10..=+25 cross tile 1 -> 0).
        // Neighboring non-candidate mismatch at pos 985 (offset -5): 1/11 tumor non-ref (cnt=1 < 2).
        // Neighboring normal-excluded germline site at pos 980 (offset -10): 3/11 tumor 'C'
        //   AND 4/5 normal 'C' (normal VAF 0.80 > 0.50 -> excluded -> is_cand_pos=false!).
        // Cross-tile TUMOR mismatch at pos 1005 (offset +15, tile 1): 1/11 tumor 'C' -> must mask to 0!
        //
        // Tumor reads over [950, 1030):
        // - 5 HQ REF reads (BQ=30, MQ=60, rev=0)
        // - 1 low-BQ REF read (BQ=5, MQ=40, rev=1)
        // - 3 HQ ALT 'G' reads (BQ=36, MQ=50, rev=1)
        // - 1 low-BQ ALT 'G' read (BQ=4, MQ=30, rev=0)
        // - 1 HQ uncalled 'T' read (BQ=20, MQ=50, rev=0) -> enters total_depth & nonref_all!
        // Total tumor at 990: ref_all=6 (hq=5, lo=1), alt_all=4 (hq=3, lo=1), nonref_all=5 (4 G + 1 T), tot_tumor=11.
        // Normal reads over [950, 1030):
        // - 4 HQ REF reads (BQ=32, MQ=60, rev=0)
        // - 1 HQ ALT 'G' read (BQ=20, MQ=40, rev=1) -> cnt=1 < DS_MIN_COUNT_SNPS=2, so Normal is NOT
        //   a candidate position at 990 -> upstream `track_ref_reads` tracks 0 Normal REF reads!
        // Total tracked Normal at 990: ref_all=0, alt_all=1, nonref_all=1 -> combined_tot_dp = 11 + 1 = 12!
        let base_bqs = vec![30u8; 80];
        for i in 0..5 {
            let mut seq = vec![b'A'; 80];
            if i == 0 {
                seq[35] = b'C'; // pos 985 (offset -5): 1 non-ref read out of 11 tumor reads
                seq[55] = b'C'; // pos 1005 (offset +15, tile 1): 1/11 tumor non-ref (must mask to 0!)
            }
            if i < 3 {
                seq[30] = b'C'; // pos 980 (offset -10): 3/11 tumor 'C' (excluded by normal 4/5)
            }
            push_read(&mut tumor_reads, 950, &seq, &base_bqs, 60, 0);
        }
        {
            let seq = vec![b'A'; 80];
            let mut bqs = base_bqs.clone();
            bqs[40] = 5; // pos 990 low-BQ REF
            push_read(&mut tumor_reads, 950, &seq, &bqs, 40, 1);
        }
        for _ in 0..3 {
            let mut seq = vec![b'A'; 80];
            seq[40] = b'G';
            let mut bqs = base_bqs.clone();
            bqs[40] = 36;
            push_read(&mut tumor_reads, 950, &seq, &bqs, 50, 1);
        }
        {
            let mut seq = [b'A'; 80];
            seq[40] = b'G';
            let mut bqs = base_bqs.clone();
            bqs[40] = 4; // low-BQ ALT
            push_read(&mut tumor_reads, 950, &seq, &bqs, 30, 0);
        }
        {
            let mut seq = vec![b'A'; 80];
            seq[40] = b'T'; // uncalled SNP allele (cnt=1 < 2)
            let mut bqs = base_bqs.clone();
            bqs[40] = 20;
            push_read(&mut tumor_reads, 950, &seq, &bqs, 50, 0);
        }
        for _ in 0..4 {
            let mut seq = vec![b'A'; 80];
            seq[30] = b'C'; // pos 980: 4/5 normal 'C' -> VAF 0.80 > 0.50 excludes pos 980
            let mut bqs = base_bqs.clone();
            bqs[40] = 32;
            push_read(&mut normal_reads, 950, &seq, &bqs, 60, 0);
        }
        {
            let mut seq = [b'A'; 80];
            seq[40] = b'G';
            let mut bqs = base_bqs.clone();
            bqs[40] = 20;
            push_read(&mut normal_reads, 950, &seq, &bqs, 40, 1);
        }

        // Verify parity between extract_sm_feats=false and extract_sm_feats=true.
        let (sites_off, exs_off, norms_off, feats_off) = discover_somatic_candidates_with_feats(
            &tumor_reads,
            &normal_reads,
            &packed_pool,
            &cig_pool,
            &refseq,
            None,
            false,
        );
        assert!(feats_off.is_empty());

        let (sites, examples, normals, feats) = discover_somatic_candidates_with_feats(
            &tumor_reads,
            &normal_reads,
            &packed_pool,
            &cig_pool,
            &refseq,
            None,
            true,
        );
        assert_eq!(sites.len(), sites_off.len());
        assert_eq!(examples.len(), exs_off.len());
        assert_eq!(normals, norms_off);
        for (s_on, s_off) in sites.iter().zip(sites_off.iter()) {
            assert_eq!(s_on.pos, s_off.pos);
            assert_eq!(s_on.end_pos, s_off.end_pos);
            assert_eq!(s_on.ref_seq, s_off.ref_seq);
            assert_eq!(s_on.dp, s_off.dp);
            assert_eq!(s_on.ref_cnt, s_off.ref_cnt);
            assert_eq!(s_on.ex_start, s_off.ex_start);
            assert_eq!(s_on.ex_count, s_off.ex_count);
            let alts_on: Vec<&[u8]> = s_on.alts.iter().map(|a| a.vcf_alt.as_slice()).collect();
            let alts_off: Vec<&[u8]> = s_off.alts.iter().map(|a| a.vcf_alt.as_slice()).collect();
            assert_eq!(alts_on, alts_off);
        }
        for (e_on, e_off) in examples.iter().zip(exs_off.iter()) {
            assert_eq!(e_on.site_idx, e_off.site_idx);
            assert_eq!(e_on.a1, e_off.a1);
            assert_eq!(e_on.a2, e_off.a2);
            assert_eq!(e_on.is_snp_only, e_off.is_snp_only);
        }
        assert_eq!(sites.len(), 1);
        assert_eq!(sites[0].pos, 990);
        assert_eq!(examples.len(), 1);
        assert_eq!(normals[0], SomaticSiteNormal { dp: 5, ref_cnt: 4, alt_cnts: vec![1] });
        assert_eq!(feats.len(), DS_WGS_SM_FEATS);

        // 0..12 Combined: n_ref=6 (tumor only; normal not a candidate), n_alt=5, aid=11, tot=12
        assert_eq!(feats[0], 6.0);
        assert_eq!(feats[1], 5.0);
        assert_eq!(feats[2], 11.0);
        assert_eq!(feats[3], 12.0);
        assert_eq!(feats[4], (100 * 5 / 12) as f32);
        assert_eq!(feats[5], (100 * 5 / 11) as f32);
        assert_eq!(feats[6], ((5 * 60 + 40) / 6) as f32);
        assert_eq!(feats[7], ((3 * 50 + 30 + 40) / 5) as f32);
        assert_eq!(feats[8], ((5 * 30 + 5) / 6) as f32);
        assert_eq!(feats[9], ((3 * 36 + 4 + 20) / 5) as f32);
        assert_eq!(feats[10], (100 / 6) as f32);
        assert_eq!(feats[11], (100 * 4 / 5) as f32);

        // 12..24 Normal (sample 0): n_ref=0 (not tracked), n_alt=1, aid=1, tot=12 (COMBINED!)
        assert_eq!(feats[12], 0.0);
        assert_eq!(feats[13], 1.0);
        assert_eq!(feats[14], 1.0);
        assert_eq!(feats[15], 12.0);
        assert_eq!(feats[16], (100 / 12) as f32);
        assert_eq!(feats[17], 100.0);
        assert_eq!(feats[18], 0.0);
        assert_eq!(feats[19], 40.0);
        assert_eq!(feats[20], 0.0);
        assert_eq!(feats[21], 20.0);
        assert_eq!(feats[22], 0.0);
        assert_eq!(feats[23], 100.0);

        // 24..36 Tumor (sample 1): n_ref=6, n_alt=4, aid=10, tot=12 (COMBINED!)
        assert_eq!(feats[24], 6.0);
        assert_eq!(feats[25], 4.0);
        assert_eq!(feats[26], 10.0);
        assert_eq!(feats[27], 12.0);
        assert_eq!(feats[28], (100 * 4 / 12) as f32);
        assert_eq!(feats[29], (100 * 4 / 10) as f32);
        assert_eq!(feats[30], ((5 * 60 + 40) / 6) as f32);
        assert_eq!(feats[31], ((3 * 50 + 30) / 4) as f32);
        assert_eq!(feats[32], ((5 * 30 + 5) / 6) as f32);
        assert_eq!(feats[33], ((3 * 36 + 4) / 4) as f32);
        assert_eq!(feats[34], (100 / 6) as f32);
        assert_eq!(feats[35], (100 * 3 / 4) as f32);

        // 36..43 VariantFeatures: biallelic SNP
        assert_eq!(&feats[36..43], &[1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]);

        // 43..94 Tumor VAF context (-25..=+25):
        // offset -10 (idx 43 + 15): pos 980 was excluded by normal VAF 0.80 -> is_cand=false!
        // ra = 3 nonref_all, hq_ref = 8 -> 100*3/(8+3) = 27 (NOT (3+8)/(8+11)=57!).
        assert_eq!(feats[43 + 15], (100 * 3 / 11) as f32);
        // offset -5 (idx 43 + 20): pos 985, non-candidate, 1 non-ref / (10 hq_ref + 1) = 9
        assert_eq!(feats[43 + 20], (100 / 11) as f32);
        // offset 0 (idx 43 + 25): pos 990, candidate (is_cand=true):
        // ra = nonref_all(5) + all_ref(6) = 11, denom = hq_ref(5) + 11 = 16 -> 68
        assert_eq!(feats[43 + 25], (100 * 11 / 16) as f32);
        // offsets +10..=+25 cross into tile 1 (>= 1000) -> tumor mismatches at pos 1005 (+15) MUST be 0.0
        for delta in 10..=25usize {
            assert_eq!(feats[43 + 25 + delta], 0.0);
        }

        // Target-anchored tile check: with target [960, 1020), pos 990 and pos 1005 share
        // target-anchored tile 0 (`(pos - 960) / 1000 == 0`), so offset +15 is NOW non-zero!
        let (_, _, _, feats_tgt) = discover_somatic_candidates_with_feats(
            &tumor_reads,
            &normal_reads,
            &packed_pool,
            &cig_pool,
            &refseq,
            Some(&[(960, 1020)]),
            true,
        );
        assert!(feats_tgt[43 + 25 + 15] > 0.0);

        // Now add a 2nd HQ ALT 'G' read to Normal at pos 990 (2/6 = 0.333 <= 0.50; tumor 3/9 = 0.333 <= 0.50):
        // Normal now passes its own candidate threshold -> Normal REF reads (4) ARE tracked!
        {
            let mut seq = [b'A'; 80];
            seq[40] = b'G';
            let mut bqs = base_bqs.clone();
            bqs[40] = 20;
            let seq_off = packed_pool.len() as u64;
            let cig_off = cig_pool.len() as u64;
            for (&b, &q) in seq.iter().zip(bqs.iter()) {
                let b2 = base_to_2bit(b);
                packed_pool.push(if b2 < 4 { (b2 << 6) | q.min(62) } else { 0x3F });
            }
            cig_pool.push((seq.len() as u32) << 4);
            normal_reads.push(CompactRead {
                seq_off,
                cig_off,
                pos: 950,
                end_pos: 1030,
                seq_len: 80,
                n_cig: 1,
                abs_tlen: 300,
                mq: 40,
                is_rev: 1,
            });
        }
        let (_, _, _, feats_norm_cand) = discover_somatic_candidates_with_feats(
            &tumor_reads,
            &normal_reads,
            &packed_pool,
            &cig_pool,
            &refseq,
            None,
            true,
        );
        assert_eq!(feats_norm_cand[0], 10.0); // 6 tumor + 4 tracked normal REF
        assert_eq!(feats_norm_cand[12], 4.0); // Normal tracked REF = 4
        assert_eq!(feats_norm_cand[15], 17.0); // combined total_depth = 11 tumor + 6 normal

        // Threshold rules + GPU probability validation:
        let ex_snp = &examples[0];
        assert!(!small_model_resolves_example(ex_snp, [0.999, 0.0005, 0.0005])); // GQ 30 < 31
        assert!(small_model_resolves_example(ex_snp, [0.9993, 0.0004, 0.0003])); // GQ 31.5 >= 31
        let mut ex_indel = ex_snp.clone();
        ex_indel.is_snp_only = false;
        assert!(!small_model_resolves_example(&ex_indel, [0.9985, 0.001, 0.0005])); // GQ 28.2 < 29
        assert!(small_model_resolves_example(&ex_indel, [0.999, 0.0005, 0.0005])); // GQ 30 >= 29

        // Genuine multiallelic site examples (singleton0, singleton1, pair(0,1)):
        let mut multi_exs = vec![
            Example {
                site_idx: 0,
                a1: 0,
                a2: -1,
                is_snp_only: true,
                p: [0.9999, 0.00005, 0.00005],
                resolved_sm: false,
            },
            Example {
                site_idx: 0,
                a1: 1,
                a2: -1,
                is_snp_only: false,
                p: [0.9995, 0.00025, 0.00025],
                resolved_sm: false,
            },
            Example {
                site_idx: 0,
                a1: 0,
                a2: 1,
                is_snp_only: false,
                p: [0.99, 0.005, 0.005], // GQ 20 < 29 fails -> whole site goes to CNN
                resolved_sm: false,
            },
        ];
        assert!(!resolve_site_small_model(&mut multi_exs));
        assert!(multi_exs.iter().all(|e| !e.resolved_sm));
        multi_exs[2].p = [0.9995, 0.00025, 0.00025]; // GQ 33 >= 29
        assert!(resolve_site_small_model(&mut multi_exs));
        assert!(multi_exs.iter().all(|e| e.resolved_sm));

        // GPU probability validation rejects NaN, out-of-range, and bad row sums.
        assert!(validate_gpu_prob_triple([0.999, 0.0005, 0.0005], "sm", "chr1", 0).is_ok());
        assert!(validate_gpu_prob_triple([0.9999, 0.9999, 0.0], "sm", "chr1", 0).is_err());
        assert!(validate_gpu_prob_triple([1.2, -0.2, 0.0], "sm", "chr1", 0).is_err());
        assert!(validate_gpu_prob_triple([f64::NAN, 0.5, 0.5], "sm", "chr1", 0).is_err());
    }

    #[test]
    fn mixed_multiallelic_variant_predicates_match_upstream() {
        // 1. SNP + 1bp DEL: canonical REF="AT", ALTs=["A", "CT"]
        //    Upstream variant_utils requires len(ref)==1 for is_snp and ALL selected alts for is_ins/is_del!
        assert_eq!(somatic_variant_predicates(b"AT", &[b"CT"]), (false, false, false, 0, 0));
        assert_eq!(somatic_variant_predicates(b"AT", &[b"A"]), (false, false, true, 0, 1));
        assert_eq!(somatic_variant_predicates(b"AT", &[b"A", b"CT"]), (false, false, false, 0, 1));

        // 2. SNP + 1bp INS: canonical REF="A", ALTs=["AT", "C"]
        assert_eq!(somatic_variant_predicates(b"A", &[b"C"]), (true, false, false, 0, 0));
        assert_eq!(somatic_variant_predicates(b"A", &[b"AT"]), (false, true, false, 1, 0));
        assert_eq!(somatic_variant_predicates(b"A", &[b"AT", b"C"]), (false, false, false, 1, 0));

        // 3. INS + DEL: canonical REF="AT", ALTs=["A", "AGT"]
        assert_eq!(somatic_variant_predicates(b"AT", &[b"A", b"AGT"]), (false, false, false, 1, 1));

        // 4. Two SNPs: canonical REF="A", ALTs=["C", "G"]
        assert_eq!(somatic_variant_predicates(b"A", &[b"C", b"G"]), (true, false, false, 0, 0));

        // 5. Output-vs-input collision guard protects both `.bam.bai` and sibling `.bai`
        let base_cfg = DeepSomaticConfig {
            tumor_bam: PathBuf::from("/tmp/sample_t.bam"),
            normal_bam: Some(PathBuf::from("/tmp/sample_n.bam")),
            population_vcf: None,
            pon_filter: None,
            ref_fasta: PathBuf::from("/tmp/ref.fa"),
            out_vcf: PathBuf::from("/tmp/safe.vcf.gz"),
            targets: None,
            preset: DeepSomaticPreset::Wgs,
            model_dir: None,
            sample: None,
            threads: 4,
            batch_size: 64,
            only_pass: false,
            use_small_model: true,
        };
        assert!(validate_deepsomatic_config(&base_cfg).is_ok());
        for bad_out in [
            "/tmp/sample_t.bam",
            "/tmp/sample_t.bam.bai",
            "/tmp/sample_t.bai",
            "/tmp/sample_n.bam.bai",
            "/tmp/sample_n.bai",
            "/tmp/ref.fa.fai",
        ] {
            let mut c = base_cfg.clone();
            c.out_vcf = PathBuf::from(bad_out);
            assert_eq!(
                validate_deepsomatic_config(&c).unwrap_err().kind(),
                io::ErrorKind::InvalidInput
            );
        }
    }

    #[test]
    fn infer_sample_name_reads_rg_sm_or_defaults_to_tumor() {
        let hdr = Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n@RG\tID:rg1\tPL:ILLUMINA\tSM:HCC1395_T\n".to_vec(),
            refs: Vec::new(),
        };
        assert_eq!(infer_sample_name_from_header(&hdr), "HCC1395_T");

        let empty_hdr = Header {
            text: b"@HD\tVN:1.6\n".to_vec(),
            refs: Vec::new(),
        };
        assert_eq!(infer_sample_name_from_header(&empty_hdr), "TUMOR");
    }

    #[test]
    fn targets_bed_parser_merges_and_validates_intervals() {
        let bed = "# comment\ntrack name=test\nchr1\t200\t300\nchr1\t100\t220\nchr2\t10\t20\n";
        let m = parse_targets_bed_str(bed).unwrap();
        assert_eq!(m.get("chr1").unwrap(), &vec![(100, 300)]);
        assert_eq!(m.get("chr2").unwrap(), &vec![(10, 20)]);
        assert!(intervals_contain_pos(m.get("chr1").unwrap(), 100));
        assert!(intervals_contain_pos(m.get("chr1").unwrap(), 299));
        assert!(!intervals_contain_pos(m.get("chr1").unwrap(), 300));
        assert!(parse_targets_bed_str("chr1\t300\t200\n").is_err());
    }

    #[test]
    fn candidate_discovery_handles_indels_and_normal_indel_exclusion() {
        let mut refseq = vec![b'A'; 300];
        for (i, b) in refseq.iter_mut().enumerate() {
            *b = b"ACGT"[i % 4];
        }
        let mut packed_pool = Vec::new();
        let mut cig_pool = Vec::new();
        let mut tumor_reads = Vec::new();
        let mut normal_reads = Vec::new();

        let mut push = |dst: &mut Vec<CompactRead>, pos: u32, seq: &[u8], cig: &[u32], ref_len: u32| {
            let seq_off = packed_pool.len() as u64;
            let cig_off = cig_pool.len() as u64;
            packed_pool.extend_from_slice(&pack_bases_bq(seq, 35));
            cig_pool.extend_from_slice(cig);
            dst.push(CompactRead {
                seq_off,
                cig_off,
                pos,
                end_pos: pos + ref_len,
                seq_len: seq.len() as u16,
                n_cig: cig.len() as u16,
                abs_tlen: 300,
                mq: 60,
                is_rev: 0,
            });
        };

        // 40 tumor reads over [50, 150):
        // - 2/40 = 0.05 (exact threshold) carry 2bp insertion "TT" anchored at pos 69 (20M 2I 80M)
        // - 4/40 = 0.10 carry 2bp deletion anchored at pos 109 (60M 2D 38M), ALSO in 6/10 normal reads -> excluded!
        let ref_slice = &refseq[50..150];
        let mut ins_seq = Vec::with_capacity(102);
        ins_seq.extend_from_slice(&ref_slice[..20]);
        ins_seq.extend_from_slice(b"TT");
        ins_seq.extend_from_slice(&ref_slice[20..]);
        let ins_cig = [20u32 << 4, (2u32 << 4) | 1, 80u32 << 4];

        let mut del_seq = Vec::with_capacity(98);
        del_seq.extend_from_slice(&ref_slice[..60]);
        del_seq.extend_from_slice(&ref_slice[62..]);
        let del_cig = [60u32 << 4, (2u32 << 4) | 2, 38u32 << 4];

        let ref_cig = [100u32 << 4];
        for i in 0..40 {
            if i < 2 {
                push(&mut tumor_reads, 50, &ins_seq, &ins_cig, 100);
            } else if i < 6 {
                push(&mut tumor_reads, 50, &del_seq, &del_cig, 100);
            } else {
                push(&mut tumor_reads, 50, ref_slice, &ref_cig, 100);
            }
        }
        for i in 0..10 {
            if i < 6 {
                push(&mut normal_reads, 50, &del_seq, &del_cig, 100);
            } else {
                push(&mut normal_reads, 50, ref_slice, &ref_cig, 100);
            }
        }

        let (sites, _, _) = discover_somatic_candidates(
            &tumor_reads,
            &normal_reads,
            &packed_pool,
            &cig_pool,
            &refseq,
            None,
        );
        assert_eq!(sites.len(), 1);
        assert_eq!(sites[0].pos, 69);
        assert_eq!(sites[0].alts[0].kind, 1);
        assert_eq!(sites[0].alts[0].ins_seq, b"TT");
    }

    #[test]
    fn mt19937_64_matches_cpp11_standard_vector_and_gcc12_shuffle() {
        let mut rng = Mt19937_64::new(5489);
        let mut last = 0u64;
        for _ in 0..10_000 {
            last = rng.next_u64();
        }
        assert_eq!(last, 9_981_545_732_273_789_042u64);

        // GCC 12 libstdc++ `std::shuffle` on `0..96` with upstream DeepVariant/DeepSomatic
        // seed `2101079370` places index 56 in the 96th slot (the single excluded read when
        // downsampling 96 reads to MAX_READS = 95).
        let mut idx96: Vec<usize> = (0..96).collect();
        Mt19937_64::new(2_101_079_370u64).shuffle(&mut idx96);
        assert_eq!(idx96[95], 56, "GCC 12 std::shuffle(0..96, 2101079370) must exclude read 56");

        // Verify permutation integrity for odd and even high-depth sizes (120, 300)
        for n in [96usize, 120, 300] {
            let mut a: Vec<usize> = (0..n).collect();
            Mt19937_64::new(2_101_079_370u64).shuffle(&mut a);
            let mut sorted = a.clone();
            sorted.sort_unstable();
            assert_eq!(sorted, (0..n).collect::<Vec<_>>());
        }
    }

    #[test]
    fn normal_exclusion_applies_at_depth_one_and_boundary_fractions() {
        fn push_snp(
            packed_pool: &mut Vec<u8>,
            cig_pool: &mut Vec<u32>,
            dst: &mut Vec<CompactRead>,
            pos: u32,
            seq: &[u8],
        ) {
            let seq_off = packed_pool.len() as u64;
            let cig_off = cig_pool.len() as u64;
            packed_pool.extend_from_slice(&pack_bases_bq(seq, 35));
            cig_pool.push((seq.len() as u32) << 4);
            dst.push(CompactRead {
                seq_off,
                cig_off,
                pos,
                end_pos: pos + seq.len() as u32,
                seq_len: seq.len() as u16,
                n_cig: 1,
                abs_tlen: 300,
                mq: 60,
                is_rev: 0,
            });
        }

        let refseq = vec![b'A'; 300];
        let mut packed_pool = Vec::new();
        let mut cig_pool = Vec::new();
        let mut tumor_reads = Vec::new();

        // 20 tumor reads carrying alt 'C' at pos 100 (10/20 = 0.50)
        for i in 0..20 {
            let mut seq = vec![b'A'; 100];
            if i < 10 {
                seq[50] = b'C';
            }
            push_snp(&mut packed_pool, &mut cig_pool, &mut tumor_reads, 50, &seq);
        }

        // Case 0/0 normal -> kept
        let (s0, _, n0) =
            discover_somatic_candidates(&tumor_reads, &[], &packed_pool, &cig_pool, &refseq, None);
        assert_eq!(s0.len(), 1);
        assert_eq!(n0[0], SomaticSiteNormal { dp: 0, ref_cnt: 0, alt_cnts: vec![0] });

        // Case 1/1 normal (VAF = 1.0 > 0.5 at depth 1) -> excluded!
        let mut norm_1_1 = Vec::new();
        let mut alt_seq = vec![b'A'; 100];
        alt_seq[50] = b'C';
        push_snp(&mut packed_pool, &mut cig_pool, &mut norm_1_1, 50, &alt_seq);
        let (s11, _, _) = discover_somatic_candidates(
            &tumor_reads,
            &norm_1_1,
            &packed_pool,
            &cig_pool,
            &refseq,
            None,
        );
        assert!(s11.is_empty(), "normal 1/1 (VAF 1.0) must exclude site");

        // Case 1/2 normal (VAF = 0.5 <= 0.5) -> kept!
        let mut norm_1_2 = norm_1_1.clone();
        push_snp(&mut packed_pool, &mut cig_pool, &mut norm_1_2, 50, &[b'A'; 100]);
        let (s12, _, n12) = discover_somatic_candidates(
            &tumor_reads,
            &norm_1_2,
            &packed_pool,
            &cig_pool,
            &refseq,
            None,
        );
        assert_eq!(s12.len(), 1);
        assert_eq!(n12[0], SomaticSiteNormal { dp: 2, ref_cnt: 1, alt_cnts: vec![1] });

        // Case 2/3 normal (VAF = 0.667 > 0.5) -> excluded!
        let mut norm_2_3 = norm_1_2;
        push_snp(&mut packed_pool, &mut cig_pool, &mut norm_2_3, 50, &alt_seq);
        let (s23, _, _) = discover_somatic_candidates(
            &tumor_reads,
            &norm_2_3,
            &packed_pool,
            &cig_pool,
            &refseq,
            None,
        );
        assert!(s23.is_empty(), "normal 2/3 (VAF 0.667) must exclude site");
    }

    #[test]
    fn pl_cardinality_matches_number_g_up_to_eight_alts() {
        for k in 1..=8usize {
            let n_gt = (k + 1) * (k + 2) / 2;
            let mut gprobs = vec![0.01f64; n_gt];
            gprobs[0] = 0.90;
            let mut out = String::new();
            write_pl_somatic(&mut out, &gprobs);
            let count = out.split(',').count();
            assert_eq!(count, n_gt, "k={k} alts must emit {n_gt} PL entries");
        }
    }

    #[test]
    fn pileup_pads_contig_edges_with_n_and_breaks_ties_by_qname_and_downsamples_gt95() {
        let refseq = vec![b'A'; 60];
        let mut packed_pool = Vec::new();
        let mut cig_pool = Vec::new();
        let mut names = ReadNameTable::default();
        let mut tumor_reads = Vec::new();

        // Two reads at the exact same position 0 with reversed qname insertion order:
        // "read_b" (R1) pushed first, "read_a" (R2) and "read_a" (R1) pushed after.
        let cases: &[(&[u8], u8, u8)] = &[
            (b"read_b", 1, b'T'),
            (b"read_a", 2, b'G'),
            (b"read_a", 1, b'C'),
        ];
        for &(qn, rnum, b0) in cases {
            let mut seq = vec![b'A'; 40];
            seq[0] = b0;
            let seq_off = packed_pool.len() as u64;
            let cig_off = cig_pool.len() as u64;
            packed_pool.extend_from_slice(&pack_bases_bq(&seq, 35));
            cig_pool.push((seq.len() as u32) << 4);
            names.push(qn, rnum);
            tumor_reads.push(CompactRead {
                seq_off,
                cig_off,
                pos: 0,
                end_pos: 40,
                seq_len: 40,
                n_cig: 1,
                abs_tlen: 200,
                mq: 60,
                is_rev: 0,
            });
        }
        let mk_alt = |b: u8| AltAllele {
            kind: 0,
            snp_base: b,
            indel_len: 0,
            anchor: 0,
            ins_seq: Vec::new(),
            vcf_alt: vec![b],
            stat: BaseStat { cnt: 1, ..BaseStat::default() },
            stat_all: BaseStat::default(),
        };
        let site = Site {
            pos: 0,
            end_pos: 1,
            ref_seq: vec![b'A'],
            dp: 3,
            ref_cnt: 0,
            alts: vec![mk_alt(b'C')],
            ex_start: 0,
            ex_count: 1,
        };
        let ex = Example {
            site_idx: 0,
            a1: 0,
            a2: -1,
            is_snp_only: true,
            p: [0.0; 3],
            resolved_sm: false,
        };
        let mut img = vec![0u8; DS_IMG_BYTES];
        render_somatic_pileup_image_with_names(
            &site,
            &ex,
            &refseq,
            &[],
            0,
            0,
            &tumor_reads,
            0,
            tumor_reads.len(),
            &names.pool,
            &[],
            &names.meta,
            &packed_pool,
            &cig_pool,
            false,
            &mut img,
        );
        let px_at = |r: usize, c: usize| &img[(r * DS_IMG_W + c) * DS_IMG_C..(r * DS_IMG_W + c + 1) * DS_IMG_C];
        // Left contig edge (col 0 -> gp = -110) and right contig edge (col 220 -> gp = 110 >= 60)
        // must be 'N'-padded reference pixels (base_color(N)=0, bq=254, mq=254, st=70, sup=152, diff=50, isz=254).
        let expected_n_ref = [base_color(b'N'), 254, 254, 70, 152, 50, 254];
        assert_eq!(px_at(0, 0), &expected_n_ref);
        assert_eq!(px_at(100, 0), &expected_n_ref);
        assert_eq!(px_at(0, 220), &expected_n_ref);
        assert_eq!(px_at(100, 220), &expected_n_ref);
        // Tie-break order at pos 0: ("read_a", 1 -> 'C'), ("read_a", 2 -> 'G'), ("read_b", 1 -> 'T')
        assert_eq!(px_at(105, 110)[0], base_color(b'C'));
        assert_eq!(px_at(106, 110)[0], base_color(b'G'));
        assert_eq!(px_at(107, 110)[0], base_color(b'T'));

        // High-depth downsampling (> 95 reads) deterministically fills all 95 read rows.
        for i in 0..120usize {
            let seq = vec![b'A'; 40];
            let seq_off = packed_pool.len() as u64;
            let cig_off = cig_pool.len() as u64;
            packed_pool.extend_from_slice(&pack_bases_bq(&seq, 35));
            cig_pool.push((seq.len() as u32) << 4);
            names.push(format!("rd_{i:04}").as_bytes(), 1);
            tumor_reads.push(CompactRead {
                seq_off,
                cig_off,
                pos: 0,
                end_pos: 40,
                seq_len: 40,
                n_cig: 1,
                abs_tlen: 200,
                mq: 60,
                is_rev: 0,
            });
        }
        let mut img_hi1 = vec![0u8; DS_IMG_BYTES];
        let mut img_hi2 = vec![0u8; DS_IMG_BYTES];
        render_somatic_pileup_image_with_names(
            &site, &ex, &refseq, &[], 0, 0, &tumor_reads, 0, tumor_reads.len(),
            &names.pool, &[], &names.meta, &packed_pool, &cig_pool, false, &mut img_hi1,
        );
        render_somatic_pileup_image_with_names(
            &site, &ex, &refseq, &[], 0, 0, &tumor_reads, 0, tumor_reads.len(),
            &names.pool, &[], &names.meta, &packed_pool, &cig_pool, false, &mut img_hi2,
        );
        assert_eq!(img_hi1, img_hi2);
        // Row 199 (95th read row) is populated (non-zero)
        assert_ne!(img_hi1[(199 * DS_IMG_W + 110) * DS_IMG_C + 1], 0);
    }

    #[test]
    fn config_and_contig_validation_rejects_mismatched_and_invalid_inputs() {
        let base_cfg = DeepSomaticConfig {
            tumor_bam: PathBuf::from("/tmp/t.bam"),
            normal_bam: Some(PathBuf::from("/tmp/n.bam")),
            population_vcf: None,
            pon_filter: None,
            ref_fasta: PathBuf::from("/tmp/ref.fa"),
            out_vcf: PathBuf::from("/tmp/out.vcf.gz"),
            targets: None,
            preset: DeepSomaticPreset::Wgs,
            model_dir: None,
            sample: None,
            threads: 4,
            batch_size: 64,
            only_pass: false,
            use_small_model: true,
        };
        assert!(validate_deepsomatic_config(&base_cfg).is_ok());

        let mut bad_threads = base_cfg.clone();
        bad_threads.threads = 0;
        assert!(validate_deepsomatic_config(&bad_threads).is_err());

        let mut bad_batch = base_cfg.clone();
        bad_batch.batch_size = 0;
        assert!(validate_deepsomatic_config(&bad_batch).is_err());

        let mut bad_same = base_cfg.clone();
        bad_same.normal_bam = Some(bad_same.tumor_bam.clone());
        assert!(validate_deepsomatic_config(&bad_same).is_err());

        let mut bad_sample = base_cfg;
        bad_sample.sample = Some("bad\tsample".to_owned());
        assert!(validate_deepsomatic_config(&bad_sample).is_err());

        // BED strict checks: empty/comments-only rejected, empty tab field rejected, contig "track1" preserved
        assert!(parse_targets_bed_str("# only comment\n").is_err());
        assert!(parse_targets_bed_str("chr1\t\t100\t200\n").is_err());
        let tr = parse_targets_bed_str("track1\t10\t20\n").unwrap();
        assert_eq!(tr.get("track1").unwrap(), &vec![(10, 20)]);

        // Contig validation: missing normal contig MUST fail (no silent tumor-only fallback)
        let fasta = vec![("chr1", 1000u64)];
        let t_hdr = Header {
            text: Vec::new(),
            refs: vec![bmb_io::bam::Reference { name: b"chr1".to_vec(), len: 1000 }],
        };
        let n_missing = Header { text: Vec::new(), refs: Vec::new() };
        let err_missing =
            validate_and_select_contigs(&fasta, &t_hdr, Some(&n_missing), None).unwrap_err();
        assert!(err_missing.to_string().contains("missing from normal BAM"));

        // Mismatched contig length MUST fail
        let n_bad_len = Header {
            text: Vec::new(),
            refs: vec![bmb_io::bam::Reference { name: b"chr1".to_vec(), len: 999 }],
        };
        let err_len =
            validate_and_select_contigs(&fasta, &t_hdr, Some(&n_bad_len), None).unwrap_err();
        assert!(err_len.to_string().contains("length mismatch"));

        // Duplicate contig in BAM header MUST fail
        let t_dup = Header {
            text: Vec::new(),
            refs: vec![
                bmb_io::bam::Reference { name: b"chr1".to_vec(), len: 1000 },
                bmb_io::bam::Reference { name: b"chr1".to_vec(), len: 1000 },
            ],
        };
        assert!(validate_and_select_contigs(&fasta, &t_dup, Some(&t_hdr), None).is_err());

        // Empty target intersection MUST fail
        let bad_bed = parse_targets_bed_str("chr2\t0\t100\n").unwrap();
        assert!(validate_and_select_contigs(&fasta, &t_hdr, Some(&t_hdr), Some(&bad_bed)).is_err());

        // Contig exceeding BAI_MAX_COORD MUST fail unconditionally (BAI and TBI limit)
        let huge_fasta = vec![("chr1", u64::from(BAI_MAX_COORD) + 1)];
        let huge_hdr = Header {
            text: Vec::new(),
            refs: vec![bmb_io::bam::Reference { name: b"chr1".to_vec(), len: BAI_MAX_COORD + 1 }],
        };
        assert!(validate_and_select_contigs(&huge_fasta, &huge_hdr, Some(&huge_hdr), None).is_err());

        // Hard-linked tumor and normal BAMs MUST be rejected on Unix via (dev, ino)
        #[cfg(unix)]
        {
            let dir = std::env::temp_dir().join(format!("bmb_ds_hl_test_{}", std::process::id()));
            let _ = fs::remove_dir_all(&dir);
            fs::create_dir_all(&dir).unwrap();
            let t_file = dir.join("tumor.bam");
            let n_link = dir.join("normal_hardlink.bam");
            fs::write(&t_file, b"bam").unwrap();
            fs::hard_link(&t_file, &n_link).unwrap();
            let hl_cfg = DeepSomaticConfig {
                tumor_bam: t_file,
                normal_bam: Some(n_link),
                population_vcf: None,
                pon_filter: None,
                ref_fasta: PathBuf::from("/tmp/ref.fa"),
                out_vcf: PathBuf::from("/tmp/out.vcf.gz"),
                targets: None,
                preset: DeepSomaticPreset::Wgs,
                model_dir: None,
                sample: None,
                threads: 4,
                batch_size: 64,
                only_pass: false,
                use_small_model: true,
            };
            let hl_err = validate_deepsomatic_config(&hl_cfg).unwrap_err();
            assert_eq!(hl_err.kind(), io::ErrorKind::InvalidInput);
            assert!(hl_err.to_string().contains("inode"));
            let _ = fs::remove_dir_all(&dir);
        }
    }

    #[test]
    fn indexed_and_unindexed_bam_loaders_match_and_joint_realign_runs() {
        let dir = std::env::temp_dir().join(format!("bmb_ds_bam_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let bam_path = dir.join("sample.bam");
        let bai_path = dir.join("sample.bam.bai");

        let header = Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n@RG\tID:1\tSM:T1\n".to_vec(),
            refs: vec![bmb_io::bam::Reference {
                name: b"chr1".to_vec(),
                len: 500,
            }],
        };
        let mut w = bmb_io::bgzf::BgzfWriter::new(
            File::create(&bam_path).unwrap(),
            bmb_io::bgzf::Stored,
            bmb_io::bgzf::Profile::HTSJDK,
        );
        header.write(&mut w).unwrap();
        let seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let cig = vec![(seq.len() as u32) << 4];
        let q35 = vec![35u8; seq.len()];
        for &(pos, flag, mq) in &[(50i32, 0u16, 60u8), (50, 0x400, 60), (60, 0x10, 50), (70, 0, 3)] {
            let raw = make_raw_bam_record(pos, flag, mq, cig.clone(), seq, q35.clone());
            bmb_io::bam::write_raw_record(&mut w, &raw).unwrap();
        }
        w.finish().unwrap();
        bmb_io::htsjdk_index::write_bai_htsjdk(&bam_path, &bai_path).unwrap();

        let idx_buf = load_contig_reads_indexed(&bam_path, 0, 500, None).unwrap();
        let active = vec![(0usize, "chr1".to_owned(), 500u32)];
        let unidx_bufs = load_all_contigs_unindexed(&bam_path, &active, None, 2).unwrap();
        assert_eq!(idx_buf.reads.len(), 2); // dup and mq=3 filtered
        assert_eq!(unidx_bufs[0].reads.len(), 2);
        assert_eq!(idx_buf.reads[0].pos, 50);
        assert_eq!(idx_buf.reads[1].pos, 60);
        assert_eq!(idx_buf.packed_pool, unidx_bufs[0].packed_pool);
        assert_eq!(idx_buf.cig_pool, unidx_bufs[0].cig_pool);

        let refseq = vec![b'A'; 500];
        let joint = joint_realign_contig(idx_buf, unidx_bufs.into_iter().next().unwrap(), &refseq);
        assert_eq!(joint.tumor_reads.len(), 2);
        assert_eq!(joint.normal_reads.len(), 2);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn allele_frequency_channel_color_and_haplotype_matching_match_upstream() {
        // Exact upstream `allele_frequency_channel.cc::AlleleFrequencyColor` byte values:
        //   min_non_zero_allele_frequency = 1e-5 (log10_min = -5.0)
        //   ((log10_min - log10(af)) / log10_min) * 254, truncated to u8.
        assert_eq!(allele_frequency_color(0.0), 0);
        assert_eq!(allele_frequency_color(-0.1), 0);
        assert_eq!(allele_frequency_color(f32::NAN), 0);
        assert_eq!(allele_frequency_color(f32::INFINITY), 0);
        assert_eq!(allele_frequency_color(1e-6), 0);
        assert_eq!(allele_frequency_color(1e-5), 0);
        assert_eq!(allele_frequency_color(1e-4), 50);   // 0.2 * 254 = 50.8 -> 50
        assert_eq!(allele_frequency_color(1e-3), 101);  // 0.4 * 254 = 101.6 -> 101
        assert_eq!(allele_frequency_color(1e-2), 152);  // 0.6 * 254 = 152.4 -> 152
        assert_eq!(allele_frequency_color(0.05), 187);  // 0.739794 * 254 = 187.907 -> 187
        assert_eq!(allele_frequency_color(0.1), 203);   // 0.8 * 254 = 203.2 -> 203
        assert_eq!(allele_frequency_color(0.5), 238);   // 0.939794 * 254 = 238.707 -> 238
        assert_eq!(allele_frequency_color(1.0), 254);
        assert_eq!(allele_frequency_color(1.5), 254);   // clamped safely

        // Haplotype matching test (including right-padded deletion like chr1:10438 AAC->AA
        // matching candidate chr1:10439 AC->A, multi-allelic SNPs, explicit `.`, and strict
        // rejection of malformed / missing / wrong-cardinality / out-of-range INFO/AF):
        // Reference: index 9..16 = "GAACGGT"
        //   0-based pos 10: "AAC" (10..13) -> PON 1-based POS=11 REF=AAC ALT=AA AF=0.064187
        //   Candidate at 0-based pos 11: REF="AC" (11..13) ALT="A" -> same haplotype "AA"!
        let mut refseq = vec![b'T'; 50];
        refseq[9..16].copy_from_slice(b"GAACGGT");
        let mut pon = ContigPonIndex::default();
        pon.push_vcf_line(b"chr1\t11\t.\tAAC\tAA\t11\t.\tAF=0.064187;AQ=11")
            .unwrap();
        pon.push_vcf_line(b"chr1\t20\t.\tT\tA,C,G\t39\t.\tAF=0.640882,.,0.0")
            .unwrap();
        pon.push_vcf_line(b"chr1\t25\t.\tt\tg\t20\t.\tAQ=20;AF=0.25")
            .unwrap();
        pon.finalize();

        // Strict INFO/AF rejection checks (missing AF, cardinality mismatch, bad string,
        // negative, NaN, Inf, > 1.0) MUST all return InvalidData.
        for bad_line in [
            &b"chr1\t30\t.\tT\tA\t20\t.\tAQ=20"[..],               // missing AF=
            &b"chr1\t30\t.\tT\tA,C\t20\t.\tAF=0.2"[..],            // too few AFs
            &b"chr1\t30\t.\tT\tA\t20\t.\tAF=0.2,0.3"[..],          // too many AFs
            &b"chr1\t30\t.\tT\tA\t20\t.\tAF=bad"[..],              // non-numeric
            &b"chr1\t30\t.\tT\tA\t20\t.\tAF=-0.01"[..],            // negative
            &b"chr1\t30\t.\tT\tA\t20\t.\tAF=-1e-50"[..],           // negative tiny (underflows f32)
            &b"chr1\t30\t.\tT\tA\t20\t.\tAF=-1e-400"[..],          // negative tiny (underflows f64)
            &b"chr1\t30\t.\tT\tA\t20\t.\tAF=NaN"[..],              // NaN
            &b"chr1\t30\t.\tT\tA\t20\t.\tAF=inf"[..],              // Inf
            &b"chr1\t30\t.\tT\tA\t20\t.\tAF=1.01"[..],             // > 1.0
            &b"chr1\t30\t.\tT\tA\t20\t.\tAF=1.00000001"[..],       // > 1.0 (rounds to 1.0 in f32)
        ] {
            let mut bad_pon = ContigPonIndex::default();
            let err = bad_pon.push_vcf_line(bad_line).unwrap_err();
            assert_eq!(
                err.kind(),
                io::ErrorKind::InvalidData,
                "expected InvalidData for {:?}",
                String::from_utf8_lossy(bad_line)
            );
        }

        let make_site = |pos: u32, ref_b: &[u8], alts_b: &[&[u8]]| Site {
            pos,
            end_pos: pos + ref_b.len() as u32,
            ref_seq: ref_b.to_vec(),
            dp: 20,
            ref_cnt: 10,
            alts: alts_b
                .iter()
                .map(|a| AltAllele {
                    kind: 0,
                    snp_base: a[0],
                    indel_len: 0,
                    anchor: 0,
                    ins_seq: Vec::new(),
                    vcf_alt: a.to_vec(),
                    stat: BaseStat::default(),
                    stat_all: BaseStat::default(),
                })
                .collect(),
            ex_start: 0,
            ex_count: alts_b.len(),
        };

        // Right-padded PON deletion matches unpadded candidate deletion via haplotype equivalence!
        let del_site = make_site(11, b"AC", &[b"A"]);
        let del_afs = pon.lookup_site_alt_afs(&del_site, &refseq);
        assert!((del_afs[0] - 0.064187).abs() < 1e-6);

        // Multi-allelic SNP: A=0.640882, C='.'->0.0, G=0.0
        let multi_site = make_site(19, b"T", &[b"A", b"C", b"G"]);
        let multi_afs = pon.lookup_site_alt_afs(&multi_site, &refseq);
        assert!((multi_afs[0] - 0.640882).abs() < 1e-6);
        assert_eq!(multi_afs[1], 0.0);
        assert_eq!(multi_afs[2], 0.0);

        // Case-insensitive PON REF/ALT matches uppercase candidate
        let lc_site = make_site(24, b"T", &[b"G"]);
        assert!((pon.lookup_site_alt_afs(&lc_site, &refseq)[0] - 0.25).abs() < 1e-6);

        // Absent site returns 0.0
        let miss_site = make_site(30, b"T", &[b"A"]);
        assert_eq!(pon.lookup_site_alt_afs(&miss_site, &refseq), vec![0.0]);

        // Duplicate equivalent haplotypes with different REF lengths at the same `start`:
        // stable-sort by `start` alone preserves file order so the LAST record wins
        // in BOTH orderings (matching upstream `allele_frequency.py:193-207`).
        // refseq[11..13] == "AC"; candidate at pos=11 REF="A" ALT="G" is equivalent to
        // both (pos=11, REF="AC", ALT="GC") and (pos=11, REF="A", ALT="G").
        let dup_site = make_site(11, b"A", &[b"G"]);
        let mut pon_long_first = ContigPonIndex::default();
        pon_long_first
            .push_vcf_line(b"chr1\t12\t.\tAC\tGC\t30\t.\tAF=0.8")
            .unwrap();
        pon_long_first
            .push_vcf_line(b"chr1\t12\t.\tA\tG\t30\t.\tAF=0.2")
            .unwrap();
        pon_long_first.finalize();
        assert!((pon_long_first.lookup_site_alt_afs(&dup_site, &refseq)[0] - 0.2).abs() < 1e-6);

        let mut pon_short_first = ContigPonIndex::default();
        pon_short_first
            .push_vcf_line(b"chr1\t12\t.\tA\tG\t30\t.\tAF=0.2")
            .unwrap();
        pon_short_first
            .push_vcf_line(b"chr1\t12\t.\tAC\tGC\t30\t.\tAF=0.8")
            .unwrap();
        pon_short_first.finalize();
        assert!((pon_short_first.lookup_site_alt_afs(&dup_site, &refseq)[0] - 0.8).abs() < 1e-6);
    }

    #[test]
    fn pon_vcf_loader_indexed_and_unindexed_plain_and_bgzf() {
        use std::io::Write as _;

        let dir = std::env::temp_dir().join(format!("bmb_ds_pon_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let vcf_text = concat!(
            "##fileformat=VCFv4.2\n",
            "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency\">\n",
            "##contig=<ID=chr1,length=500>\n",
            "##contig=<ID=chr2,length=500>\n",
            "##contig=<ID=chr3,length=500>\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
            "chr1\t100\t.\tA\tG\t30\tPASS\tAF=0.125;AQ=30\n",
            "chr1\t150\t.\tC\tT,A\t40\tPASS\tAF=0.5,.\n",
            "chr1\t200\t.\tAT\tA\t25\tPASS\tAF=0.0;AQ=25\n",
            "chr2\t100\t.\tG\tC\t30\tPASS\tAF=0.9\n",
        );

        let plain_path = dir.join("pon.vcf");
        fs::write(&plain_path, vcf_text).unwrap();

        let bgzf_path = dir.join("pon.vcf.gz");
        {
            let mut w = bmb_io::bgzf::BgzfWriter::new(
                File::create(&bgzf_path).unwrap(),
                bmb_io::bgzf::Stored,
                bmb_io::bgzf::Profile::HTSJDK,
            );
            w.write_all(vcf_text.as_bytes()).unwrap();
            w.finish().unwrap();
        }
        let tbi_path = dir.join("pon.vcf.gz.tbi");
        write_tbi_htsjdk_vcf(&bgzf_path, &tbi_path).unwrap();

        let plain_hdr = parse_population_vcf_header(&plain_path).unwrap();
        let bgzf_hdr = parse_population_vcf_header(&bgzf_path).unwrap();
        assert!(plain_hdr.has_af_info);
        assert_eq!(plain_hdr.declared_contigs.get("chr1"), Some(&Some(500)));
        assert!(has_tbi_index(&bgzf_path));
        assert!(!has_tbi_index(&plain_path));

        let fasta_ok = vec![("chr1", 500u64), ("chr2", 500u64), ("chr3", 500u64)];
        let active = vec![(0usize, "chr1".to_owned(), 500u32)];
        let tbx = Tabix::open(&bgzf_path).unwrap();
        validate_pon_header_against_contigs(
            &bgzf_path,
            &bgzf_hdr,
            &fasta_ok,
            &active,
            Some(tbx.contig_names()),
        )
        .unwrap();
        validate_pon_header_against_contigs(&plain_path, &plain_hdr, &fasta_ok, &active, None)
            .unwrap();

        // Contig length mismatch (e.g. GRCh37 vs GRCh38) MUST fail with InvalidData.
        let fasta_wrong_build = vec![("chr1", 249_250_621u64)];
        let err_len = validate_pon_header_against_contigs(
            &bgzf_path,
            &bgzf_hdr,
            &fasta_wrong_build,
            &active,
            Some(tbx.contig_names()),
        )
        .unwrap_err();
        assert_eq!(err_len.kind(), io::ErrorKind::InvalidData);
        assert!(err_len.to_string().contains("mismatches reference FASTA"));

        // Globally disjoint contig dictionary (`1` vs `chr1`) MUST fail for both
        // indexed TBI and unindexed PON VCFs!
        let active_no_chr = vec![(0usize, "1".to_owned(), 500u32)];
        let err_tbi_disjoint = validate_pon_header_against_contigs(
            &bgzf_path,
            &bgzf_hdr,
            &[("1", 500u64)],
            &active_no_chr,
            Some(tbx.contig_names()),
        )
        .unwrap_err();
        assert_eq!(err_tbi_disjoint.kind(), io::ErrorKind::InvalidData);
        assert!(err_tbi_disjoint.to_string().contains("shares no contigs"));

        let err_unidx_disjoint =
            load_all_contigs_pon_unindexed(&plain_path, &active_no_chr).unwrap_err();
        assert_eq!(err_unidx_disjoint.kind(), io::ErrorKind::InvalidData);

        // Unindexed PON with NO ##contig headers whose records are only on `1`
        // MUST fail when active contigs are `chr1`.
        let no_ctg_1_path = dir.join("pon_1.vcf");
        fs::write(
            &no_ctg_1_path,
            concat!(
                "##fileformat=VCFv4.2\n",
                "##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
                "1\t100\t.\tA\tG\t30\tPASS\tAF=0.2\n",
            ),
        )
        .unwrap();
        assert_eq!(
            load_all_contigs_pon_unindexed(&no_ctg_1_path, &active)
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidData
        );

        // Individual active contig with legitimately 0 PON records succeeds when dictionary overlaps
        // (e.g., chr3 declared in ##contig alongside chr1/chr2).
        let active_chr3 = vec![(2usize, "chr3".to_owned(), 500u32)];
        let plain_chr3 = load_all_contigs_pon_unindexed(&plain_path, &active_chr3).unwrap();
        assert!(plain_chr3["chr3"].is_empty());

        let plain_map = load_all_contigs_pon_unindexed(&plain_path, &active).unwrap();
        let bgzf_unidx_map = load_all_contigs_pon_unindexed(&bgzf_path, &active).unwrap();
        let idx_chr1 = load_contig_pon_indexed(&tbx, "chr1").unwrap();
        let idx_chr3 = load_contig_pon_indexed(&tbx, "chr3").unwrap();

        // Contig filtering keeps only chr1 (3 records), excludes chr2
        assert_eq!(plain_map["chr1"].len(), 3);
        assert_eq!(bgzf_unidx_map["chr1"].len(), 3);
        assert_eq!(idx_chr1.len(), 3);
        assert!(idx_chr3.is_empty());
        assert!(!plain_map.contains_key("chr2"));

        let refseq = vec![b'A'; 500];
        let s100 = Site {
            pos: 99,
            end_pos: 100,
            ref_seq: b"A".to_vec(),
            dp: 20,
            ref_cnt: 10,
            alts: vec![AltAllele {
                kind: 0,
                snp_base: b'G',
                indel_len: 0,
                anchor: 0,
                ins_seq: Vec::new(),
                vcf_alt: b"G".to_vec(),
                stat: BaseStat::default(),
                stat_all: BaseStat::default(),
            }],
            ex_start: 0,
            ex_count: 1,
        };
        let s150 = Site {
            pos: 149,
            end_pos: 150,
            ref_seq: b"C".to_vec(),
            dp: 20,
            ref_cnt: 10,
            alts: vec![
                AltAllele {
                    kind: 0,
                    snp_base: b'A',
                    indel_len: 0,
                    anchor: 0,
                    ins_seq: Vec::new(),
                    vcf_alt: b"A".to_vec(),
                    stat: BaseStat::default(),
                    stat_all: BaseStat::default(),
                },
                AltAllele {
                    kind: 0,
                    snp_base: b'T',
                    indel_len: 0,
                    anchor: 0,
                    ins_seq: Vec::new(),
                    vcf_alt: b"T".to_vec(),
                    stat: BaseStat::default(),
                    stat_all: BaseStat::default(),
                },
            ],
            ex_start: 0,
            ex_count: 2,
        };
        for pon in [&plain_map["chr1"], &bgzf_unidx_map["chr1"], &idx_chr1] {
            assert_eq!(pon.lookup_site_alt_afs(&s100, &refseq), vec![0.125]);
            assert_eq!(pon.lookup_site_alt_afs(&s150, &refseq), vec![0.0, 0.5]);
        }

        // Empty, headerless, truncated #CHROM header, and missing ##INFO=<ID=AF> MUST fail.
        for (name, bytes) in [
            ("empty.vcf", &b""[..]),
            ("nohdr.vcf", &b"chr1\t10\t.\tA\tG\t30\tPASS\tAF=0.5\n"[..]),
            (
                "short_chrom_hdr.vcf",
                &b"##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n#CHROM\tPOS\tREF\n"[..],
            ),
            (
                "no_af_hdr.vcf",
                &b"##fileformat=VCFv4.2\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t10\t.\tA\tG\t30\tPASS\tDP=50\n"[..],
            ),
            (
                "quoted_af_spoof_hdr.vcf",
                &b"##fileformat=VCFv4.2\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth,ID=AF\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t10\t.\tA\tG\t30\tPASS\tDP=50\n"[..],
            ),
            (
                "escaped_quote_af_spoof_hdr.vcf",
                &b"##fileformat=VCFv4.2\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth \\\"note\\\",ID=AF\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t10\t.\tA\tG\t30\tPASS\tDP=50\n"[..],
            ),
        ] {
            let p = dir.join(name);
            fs::write(&p, bytes).unwrap();
            assert_eq!(
                parse_population_vcf_header(&p).unwrap_err().kind(),
                io::ErrorKind::InvalidData,
                "expected InvalidData for {name}"
            );
        }

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn tumor_only_pileup_renderer_populates_all_8_channels() {
        let refseq = vec![b'A'; 400];
        let mut packed_pool = Vec::new();
        let mut cig_pool = Vec::new();
        let mut reads = Vec::new();
        let mut push_read = |pos: u32, mut_base: Option<u8>, is_rev: u8, mq: u8, tlen: u16| {
            let mut seq = vec![b'A'; 40];
            if let Some(b) = mut_base {
                seq[(200 - pos) as usize] = b;
            }
            let seq_off = packed_pool.len() as u64;
            let cig_off = cig_pool.len() as u64;
            packed_pool.extend_from_slice(&pack_bases_bq(&seq, 30));
            cig_pool.push(40u32 << 4);
            reads.push(CompactRead {
                seq_off,
                cig_off,
                pos,
                end_pos: pos + 40,
                seq_len: 40,
                n_cig: 1,
                abs_tlen: tlen,
                mq,
                is_rev,
            });
        };
        // Row 5 (pos=178): supports alt 0 ('C', AF=0.5 -> color 238)
        push_read(178, Some(b'C'), 0, 60, 400);
        // Row 6 (pos=180): supports alt 1 ('G', AF=0.05 -> color 187)
        push_read(180, Some(b'G'), 1, 30, 500);
        // Row 7 (pos=182): supports alt 2 ('T', unlisted in pair (0,1) -> color 0)
        push_read(182, Some(b'T'), 0, 60, 300);
        // Row 8 (pos=184): supports REF ('A' -> color 0)
        push_read(184, None, 0, 60, 300);

        let make_alt = |b: u8| AltAllele {
            kind: 0,
            snp_base: b,
            indel_len: 0,
            anchor: 0,
            ins_seq: Vec::new(),
            vcf_alt: vec![b],
            stat: BaseStat::default(),
            stat_all: BaseStat::default(),
        };
        let site = Site {
            pos: 200,
            end_pos: 201,
            ref_seq: b"A".to_vec(),
            dp: 4,
            ref_cnt: 1,
            alts: vec![make_alt(b'C'), make_alt(b'G'), make_alt(b'T')],
            ex_start: 0,
            ex_count: 1,
        };
        let ex_pair = Example {
            site_idx: 0,
            a1: 0,
            a2: 1,
            is_snp_only: true,
            p: [0.0; 3],
            resolved_sm: false,
        };
        let alt_afs = [0.5f32, 0.05f32, 0.9f32];
        // Pre-fill with non-zero sentinel bytes to verify public renderer zeroes
        // uncovered columns and padding rows cleanly (no stale buffer leakage).
        let mut img = vec![0xAAu8; DS_TO_IMG_BYTES];
        render_tumor_only_pileup_image(
            &site,
            &ex_pair,
            &refseq,
            &reads,
            0,
            reads.len(),
            &packed_pool,
            &cig_pool,
            false,
            &alt_afs,
            &mut img,
        );

        let px = |row: usize, col: usize| -> &[u8] {
            let off = (row * DS_IMG_W + col) * DS_TO_IMG_C;
            &img[off..off + DS_TO_IMG_C]
        };

        // Reference band rows 0..5: standard 7 channels + Channel 8 == 0
        for r in 0..5 {
            assert_eq!(px(r, 110), &[base_color(b'A'), 254, 254, 70, 152, 50, 254, 0]);
        }
        // Row 5 (supports alt 0 'C'): covered columns (gp 178..218 -> col 88..128) get AF color 238
        assert_eq!(px(5, 110)[0], base_color(b'C'));
        assert_eq!(px(5, 110)[4], 254); // supports variant
        assert_eq!(px(5, 110)[5], 254); // differs from ref
        assert_eq!(px(5, 110)[7], allele_frequency_color(0.5));
        assert_eq!(px(5, 90)[7], allele_frequency_color(0.5)); // uniform across covered read bases
        assert_eq!(px(5, 0), &[0; 8]); // uncovered column stays 0

        // Row 6 (supports alt 1 'G'): AF color 187, reverse strand 240
        assert_eq!(px(6, 110)[3], 240);
        assert_eq!(px(6, 110)[4], 254);
        assert_eq!(px(6, 110)[7], allele_frequency_color(0.05));

        // Row 7 (supports unlisted alt 2 'T', not in pair (0,1)): supports=152, AF color=0
        assert_eq!(px(7, 110)[4], 152);
        assert_eq!(px(7, 110)[7], 0);

        // Row 8 (supports REF): supports=152, differs=50, AF color=0
        assert_eq!(px(8, 110)[4], 152);
        assert_eq!(px(8, 110)[5], 50);
        assert_eq!(px(8, 110)[7], 0);

        // Padding rows remain zeroed across all 8 channels
        assert_eq!(px(9, 110), &[0; 8]);
        assert_eq!(px(99, 110), &[0; 8]);
    }

    #[test]
    fn tumor_only_config_validation_thresholds_and_vcf_format_contract() {
        let to_cfg = DeepSomaticConfig {
            tumor_bam: PathBuf::from("/tmp/to_tumor.bam"),
            normal_bam: None,
            population_vcf: Some(PathBuf::from("/tmp/pon.vcf.gz")),
            pon_filter: None,
            ref_fasta: PathBuf::from("/tmp/ref.fa"),
            out_vcf: PathBuf::from("/tmp/to_out.vcf.gz"),
            targets: None,
            preset: DeepSomaticPreset::WgsTumorOnly,
            model_dir: None,
            sample: None,
            threads: 4,
            batch_size: 64,
            only_pass: false,
            use_small_model: true,
        };
        assert!(validate_deepsomatic_config(&to_cfg).is_ok());

        // Tumor-only REQUIRES --population-vcf
        let mut no_pon = to_cfg.clone();
        no_pon.population_vcf = None;
        assert_eq!(
            validate_deepsomatic_config(&no_pon).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );

        // Tumor-only REJECTS --normal-bam
        let mut with_norm = to_cfg.clone();
        with_norm.normal_bam = Some(PathBuf::from("/tmp/norm.bam"));
        assert_eq!(
            validate_deepsomatic_config(&with_norm).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );

        // Tumor-only REJECTS --no-small-model (use_small_model = false)
        let mut no_sm = to_cfg.clone();
        no_sm.use_small_model = false;
        assert_eq!(
            validate_deepsomatic_config(&no_sm).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );

        // Output-vs-PON and PON .tbi collision rejected
        for bad_out in ["/tmp/pon.vcf.gz", "/tmp/pon.vcf.gz.tbi"] {
            let mut c = to_cfg.clone();
            c.out_vcf = PathBuf::from(bad_out);
            assert_eq!(
                validate_deepsomatic_config(&c).unwrap_err().kind(),
                io::ErrorKind::InvalidInput
            );
        }

        // Paired mode REJECTS --population-vcf and REQUIRES --normal-bam
        let paired_with_pon = DeepSomaticConfig {
            normal_bam: Some(PathBuf::from("/tmp/norm.bam")),
            population_vcf: Some(PathBuf::from("/tmp/pon.vcf.gz")),
            preset: DeepSomaticPreset::Wgs,
            ..to_cfg.clone()
        };
        assert_eq!(
            validate_deepsomatic_config(&paired_with_pon).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );
        let paired_no_norm = DeepSomaticConfig {
            normal_bam: None,
            population_vcf: None,
            preset: DeepSomaticPreset::Wes,
            ..to_cfg.clone()
        };
        assert_eq!(
            validate_deepsomatic_config(&paired_no_norm).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );

        // Tumor-only contig validation succeeds without normal BAM
        let fasta = vec![("chr1", 1000u64)];
        let t_hdr = Header {
            text: Vec::new(),
            refs: vec![bmb_io::bam::Reference { name: b"chr1".to_vec(), len: 1000 }],
        };
        let (active, t_tids, n_tids) =
            validate_and_select_contigs(&fasta, &t_hdr, None, None).unwrap();
        assert_eq!(active, vec![(0usize, "chr1".to_owned(), 1000u32)]);
        assert_eq!(t_tids.get("chr1"), Some(&0));
        assert!(n_tids.is_empty());

        // Tumor-only VCF header & records omit NDP/NAD/NAF (paired includes them)
        let to_hdr = format_somatic_vcf_header(
            DeepSomaticPreset::WgsTumorOnly,
            "Metal-FP16",
            &fasta,
            "HCC1395_T",
            false,
            false,
        );
        assert!(to_hdr.contains("WGS_TUMOR_ONLY"));
        assert!(!to_hdr.contains("##FORMAT=<ID=NDP"));
        assert!(!to_hdr.contains("##FORMAT=<ID=NAD"));
        assert!(!to_hdr.contains("##FORMAT=<ID=NAF"));
        assert!(!to_hdr.contains("##FILTER=<ID=PON"));

        let paired_hdr = format_somatic_vcf_header(
            DeepSomaticPreset::Wgs,
            "Metal-FP16",
            &fasta,
            "HCC1395_T",
            true,
            false,
        );
        assert!(paired_hdr.contains("##FORMAT=<ID=NDP"));
        assert!(paired_hdr.contains("##FORMAT=<ID=NAD"));
        assert!(paired_hdr.contains("##FORMAT=<ID=NAF"));
        assert!(!paired_hdr.contains("##FILTER=<ID=PON"));

        let call = SomaticSiteCall {
            ref_allele: b"A".to_vec(),
            alt_alleles: vec![b"C".to_vec()],
            qual: 30.0,
            filter: "PASS",
            gt: "1/1",
            gq: 30,
            dp: 50,
            ref_cnt: 35,
            alt_cnts: vec![15],
            norm_dp: 0,
            norm_ref_cnt: 0,
            norm_alt_cnts: vec![0],
            gprobs: vec![0.001, 0.001, 0.998],
        };
        let mut to_rec = String::new();
        write_somatic_vcf_record(&mut to_rec, "chr1", 100, &call, false);
        assert!(to_rec.contains("\tGT:GQ:DP:AD:VAF:PL\t1/1:30:50:35,15:0.3:30,30,0\n"));
        assert!(!to_rec.contains("NDP"));

        // Output-vs-resolved-model collision guard protects inc_weights, schedule, and sm_weights
        let fake_models = DeepSomaticModelPaths {
            preset: DeepSomaticPreset::Wgs,
            inc_weights: PathBuf::from("/tmp/models/inc.bin"),
            schedule: PathBuf::from("/tmp/models/sched.txt"),
            sm_weights: Some(PathBuf::from("/tmp/models/sm.bin")),
        };
        assert!(
            validate_output_not_colliding_with_models(Path::new("/tmp/safe.vcf.gz"), &fake_models)
                .is_ok()
        );
        for bad_out in [
            "/tmp/models/inc.bin",
            "/tmp/models/sched.txt",
            "/tmp/models/sm.bin",
        ] {
            assert_eq!(
                validate_output_not_colliding_with_models(Path::new(bad_out), &fake_models)
                    .unwrap_err()
                    .kind(),
                io::ErrorKind::InvalidInput
            );
        }
        // Also reject when `<output>.tbi` would overwrite a model file
        let tbi_models = DeepSomaticModelPaths {
            preset: DeepSomaticPreset::WgsTumorOnly,
            inc_weights: PathBuf::from("/tmp/out.vcf.gz.tbi"),
            schedule: PathBuf::from("/tmp/models/sched.txt"),
            sm_weights: None,
        };
        assert_eq!(
            validate_output_not_colliding_with_models(Path::new("/tmp/out.vcf.gz"), &tbi_models)
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidInput
        );

        // Tumor-only thresholds match upstream protobuf `float` promoted to `double`:
        // 0.05f32 as f64 > 0.05 (so exact 2/40 SNP fails), 0.07f32 as f64 > 0.07 (so exact 7/100 INDEL fails).
        assert_eq!(DS_TO_MIN_FRACTION_SNPS, f64::from(0.05f32));
        assert_eq!(DS_TO_MIN_FRACTION_INDELS, f64::from(0.07f32));
        let refseq = vec![b'A'; 200];
        let mut packed_pool = Vec::new();
        let mut cig_pool = Vec::new();
        let mut snp_reads_2_of_40 = Vec::new();
        for i in 0..40usize {
            let mut seq = vec![b'A'; 40];
            if i < 2 {
                // 2/40 = 0.05 exact: passes paired (0.029), rejected by f32-promoted tumor-only (0.05f32 as f64)
                seq[20] = b'C';
            }
            let seq_off = packed_pool.len() as u64;
            let cig_off = cig_pool.len() as u64;
            packed_pool.extend_from_slice(&pack_bases_bq(&seq, 35));
            cig_pool.push(40u32 << 4);
            snp_reads_2_of_40.push(CompactRead {
                seq_off,
                cig_off,
                pos: 80,
                end_pos: 120,
                seq_len: 40,
                n_cig: 1,
                abs_tlen: 300,
                mq: 60,
                is_rev: 0,
            });
        }
        let (paired_sites, _, _, _) = discover_somatic_candidates_with_thresholds(
            &snp_reads_2_of_40,
            &[],
            &packed_pool,
            &cig_pool,
            &refseq,
            None,
            DS_MIN_FRACTION_SNPS,
            DS_MIN_FRACTION_INDELS,
            false,
        );
        let (to_snp_reject, _, _, _) = discover_somatic_candidates_with_thresholds(
            &snp_reads_2_of_40,
            &[],
            &packed_pool,
            &cig_pool,
            &refseq,
            None,
            DS_TO_MIN_FRACTION_SNPS,
            DS_TO_MIN_FRACTION_INDELS,
            false,
        );
        assert_eq!(paired_sites.len(), 1);
        assert!(to_snp_reject.is_empty());

        // Exact 7/100 INDEL (0.07) rejected by f32-promoted tumor-only (0.07f32 as f64); 8/100 accepted
        let mut indel_packed = Vec::new();
        let mut indel_cig = Vec::new();
        let mut indel_reads_7 = Vec::new();
        let mut indel_reads_8 = Vec::new();
        for i in 0..100usize {
            let is_ins_7 = i < 7;
            let is_ins_8 = i < 8;
            let push_one = |dst: &mut Vec<CompactRead>, is_ins: bool, pp: &mut Vec<u8>, cp: &mut Vec<u32>| {
                let (seq, cig): (Vec<u8>, Vec<u32>) = if is_ins {
                    let mut s = vec![b'A'; 41];
                    s[20] = b'G';
                    (s, vec![20u32 << 4, (1u32 << 4) | 1, 20u32 << 4])
                } else {
                    (vec![b'A'; 40], vec![40u32 << 4])
                };
                let seq_off = pp.len() as u64;
                let cig_off = cp.len() as u64;
                pp.extend_from_slice(&pack_bases_bq(&seq, 35));
                cp.extend_from_slice(&cig);
                dst.push(CompactRead {
                    seq_off,
                    cig_off,
                    pos: 80,
                    end_pos: 120,
                    seq_len: seq.len() as u16,
                    n_cig: cig.len() as u16,
                    abs_tlen: 300,
                    mq: 60,
                    is_rev: 0,
                });
            };
            push_one(&mut indel_reads_7, is_ins_7, &mut indel_packed, &mut indel_cig);
            push_one(&mut indel_reads_8, is_ins_8, &mut indel_packed, &mut indel_cig);
        }
        let (to_indel_7, _, _, _) = discover_somatic_candidates_with_thresholds(
            &indel_reads_7,
            &[],
            &indel_packed,
            &indel_cig,
            &refseq,
            None,
            DS_TO_MIN_FRACTION_SNPS,
            DS_TO_MIN_FRACTION_INDELS,
            false,
        );
        let (to_indel_8, _, _, _) = discover_somatic_candidates_with_thresholds(
            &indel_reads_8,
            &[],
            &indel_packed,
            &indel_cig,
            &refseq,
            None,
            DS_TO_MIN_FRACTION_SNPS,
            DS_TO_MIN_FRACTION_INDELS,
            false,
        );
        assert!(to_indel_7.is_empty());
        assert_eq!(to_indel_8.len(), 1);
    }

    #[test]
    fn pon_filter_variant_key_matching_header_only_pass_and_indexed_unindexed_parity() {
        use std::io::Write as _;

        let dir =
            std::env::temp_dir().join(format!("bmb_ds_pon_filter_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        // Notice: valid PON filter VCF does NOT declare ##INFO=<ID=AF,...>.
        let vcf_text = concat!(
            "##fileformat=VCFv4.1\n",
            "##contig=<ID=chr1,length=50000>\n",
            "##contig=<ID=chr2,length=50000>\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
            "chr1\t100\t.\tA\tG\t.\t.\t.\n",
            "chr1\t200\t.\tAC\tA\t.\t.\t.\n",
            "chr1\t300\t.\tT\tC,A\t.\t.\t.\n",
            "chr1\t400\t.\tG\tT\t.\t.\t.\n",
            "chr1\t500\t.\tC\tG\t.\t.\t.\n",
            "chr1\t600\t.\tA\t.\t.\t.\t.\n",
            "chr1\t20000\t.\tC\tT\t.\t.\t.\n",
            "chr2\t100\t.\tA\tG\t.\t.\t.\n",
        );

        let plain_path = dir.join("pon_filter.vcf");
        fs::write(&plain_path, vcf_text).unwrap();

        let bgzf_unidx_path = dir.join("pon_filter_unidx.vcf.gz");
        {
            let mut w = bmb_io::bgzf::BgzfWriter::new(
                File::create(&bgzf_unidx_path).unwrap(),
                bmb_io::bgzf::Stored,
                bmb_io::bgzf::Profile::HTSJDK,
            );
            w.write_all(vcf_text.as_bytes()).unwrap();
            w.finish().unwrap();
        }

        let bgzf_idx_path = dir.join("pon_filter_idx.vcf.gz");
        fs::copy(&bgzf_unidx_path, &bgzf_idx_path).unwrap();
        let tbi_path = dir.join("pon_filter_idx.vcf.gz.tbi");
        write_tbi_htsjdk_vcf(&bgzf_idx_path, &tbi_path).unwrap();

        // Header validation succeeds WITHOUT INFO/AF (whereas population_vcf rejects it).
        let pf_hdr = parse_pon_filter_vcf_header(&plain_path).unwrap();
        assert!(!pf_hdr.has_af_info);
        assert_eq!(pf_hdr.declared_contigs.get("chr1"), Some(&Some(50000)));
        assert_eq!(
            parse_population_vcf_header(&plain_path).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );

        // VCF header emits ##FILTER=<ID=PON,...> iff include_pon_filter is true.
        let fasta = vec![("chr1", 50000u64), ("chr2", 50000u64)];
        let hdr_without = format_somatic_vcf_header(
            DeepSomaticPreset::WgsTumorOnly,
            "Metal-FP16",
            &fasta,
            "S1",
            false,
            false,
        );
        let hdr_with = format_somatic_vcf_header(
            DeepSomaticPreset::WgsTumorOnly,
            "Metal-FP16",
            &fasta,
            "S1",
            false,
            true,
        );
        assert!(!hdr_without.contains("##FILTER=<ID=PON,"));
        assert!(hdr_with.contains(
            "##FILTER=<ID=PON,Description=\"Filtered by Panel of Normals (PON)\">\n"
        ));

        let make_call = |ref_a: &[u8], alts: &[&[u8]], filter: &'static str| SomaticSiteCall {
            ref_allele: ref_a.to_vec(),
            alt_alleles: alts.iter().map(|a| a.to_vec()).collect(),
            qual: 30.0,
            filter,
            gt: if filter == "PASS" { "1/1" } else { "0/0" },
            gq: 30,
            dp: 50,
            ref_cnt: 25,
            alt_cnts: vec![25; alts.len()],
            norm_dp: 0,
            norm_ref_cnt: 0,
            norm_alt_cnts: Vec::new(),
            gprobs: vec![0.001, 0.001, 0.998],
        };

        // 0-based positions corresponding to 1-based:
        // 100: PASS biallelic SNP A->G (matches PON) -> PON
        // 100: PASS SNP A->T (different ALT) -> PASS
        // 200: PASS deletion AC->A (matches PON) -> PON
        // 200: PASS deletion ACG->A (different REF) -> PASS
        // 300: PASS multiallelic T->A,C (matches PON T->C,A via sorted ALT) -> PON
        // 300: PASS biallelic T->A (subset of PON T->C,A; exact variant_key must NOT match!) -> PASS
        // 400: GERMLINE G->T (in PON, but non-PASS must stay GERMLINE!) -> GERMLINE
        // 400: LowQual G->T (in PON, must stay LowQual!) -> LowQual
        // 400: RefCall G->T (in PON, must stay RefCall!) -> RefCall
        // 400: NoCall G->T (in PON, must stay NoCall!) -> NoCall
        // 501: PASS C->G (wrong POS; PON is at 500) -> PASS
        // 600: PASS A->C (PON has ALT=. at 600; must NOT match) -> PASS
        // 20000: PASS C->T (matches PON in second 16kb window) -> PON
        let positions0 = vec![99u32, 99, 199, 199, 299, 299, 399, 399, 399, 399, 500, 599, 19999];
        let base_calls = vec![
            make_call(b"A", &[b"G"], "PASS"),
            make_call(b"A", &[b"T"], "PASS"),
            make_call(b"AC", &[b"A"], "PASS"),
            make_call(b"ACG", &[b"A"], "PASS"),
            make_call(b"T", &[b"A", b"C"], "PASS"),
            make_call(b"T", &[b"A"], "PASS"),
            make_call(b"G", &[b"T"], "GERMLINE"),
            make_call(b"G", &[b"T"], "LowQual"),
            make_call(b"G", &[b"T"], "RefCall"),
            make_call(b"G", &[b"T"], "NoCall"),
            make_call(b"C", &[b"G"], "PASS"),
            make_call(b"A", &[b"C"], "PASS"),
            make_call(b"C", &[b"T"], "PASS"),
        ];
        let expected_filters = vec![
            "PON", "PASS", "PON", "PASS", "PON", "PASS", "GERMLINE", "LowQual", "RefCall",
            "NoCall", "PASS", "PASS", "PON",
        ];

        // 1. Indexed (.vcf.gz + .tbi)
        let tbx = Tabix::open(&bgzf_idx_path).unwrap();
        let mut idx_calls = base_calls.clone();
        let idx_n =
            apply_pon_filter_contig_indexed(&tbx, "chr1", &positions0, &mut idx_calls).unwrap();
        assert_eq!(idx_n, 4);
        let idx_filters: Vec<&str> = idx_calls.iter().map(|c| c.filter).collect();
        assert_eq!(idx_filters, expected_filters);

        // 2. Unindexed plain .vcf & unindexed .vcf.gz MUST produce 100% identical results
        let active = vec![(0usize, "chr1".to_owned(), 50000u32)];
        let mut wanted: HashMap<String, HashSet<PonFilterKey>> = HashMap::new();
        for (&pos0, c) in positions0.iter().zip(base_calls.iter()) {
            if c.filter == "PASS" {
                wanted
                    .entry("chr1".to_owned())
                    .or_default()
                    .insert(pon_filter_key_from_alleles(
                        u64::from(pos0) + 1,
                        &c.ref_allele,
                        &c.alt_alleles,
                    ));
            }
        }
        for path in [&plain_path, &bgzf_unidx_path] {
            let matched = match_pon_filter_unindexed(path, &active, &wanted).unwrap();
            let mut unidx_calls = base_calls.clone();
            let unidx_n = apply_pon_filter_matches_to_calls(
                &positions0,
                &mut unidx_calls,
                matched.get("chr1").unwrap(),
            );
            assert_eq!(unidx_n, idx_n);
            let unidx_filters: Vec<&str> = unidx_calls.iter().map(|c| c.filter).collect();
            assert_eq!(unidx_filters, expected_filters);
        }

        // 3. Deferred multi-contig stream rewriter + --only-pass behavior
        let mut staged = String::new();
        for (&pos0, c) in positions0.iter().zip(base_calls.iter()) {
            write_somatic_vcf_record(&mut staged, "chr1", pos0, c, false);
        }
        let matched = match_pon_filter_unindexed(&plain_path, &active, &wanted).unwrap();
        let mut rewritten_all = Vec::new();
        let n_all = rewrite_pre_pon_vcf_stream(
            staged.as_bytes(),
            |b| {
                rewritten_all.extend_from_slice(b);
                Ok(())
            },
            &matched,
            false,
        )
        .unwrap();
        assert_eq!(n_all, 4);
        let rewritten_all_str = String::from_utf8(rewritten_all).unwrap();
        let rewritten_filters: Vec<&str> = rewritten_all_str
            .lines()
            .map(|l| l.split('\t').nth(6).unwrap())
            .collect();
        assert_eq!(rewritten_filters, expected_filters);

        // With --only-pass: PON-filtered records MUST be dropped, keeping only unflagged PASS calls!
        let mut staged_pass_only = String::new();
        for (&pos0, c) in positions0.iter().zip(base_calls.iter()) {
            if c.filter == "PASS" {
                write_somatic_vcf_record(&mut staged_pass_only, "chr1", pos0, c, false);
            }
        }
        let mut rewritten_pass = Vec::new();
        let n_pass_filt = rewrite_pre_pon_vcf_stream(
            staged_pass_only.as_bytes(),
            |b| {
                rewritten_pass.extend_from_slice(b);
                Ok(())
            },
            &matched,
            true,
        )
        .unwrap();
        assert_eq!(n_pass_filt, 4);
        let rewritten_pass_str = String::from_utf8(rewritten_pass).unwrap();
        let kept_lines: Vec<&str> = rewritten_pass_str.lines().collect();
        assert_eq!(kept_lines.len(), 5); // 9 original PASS - 4 PON = 5 kept PASS
        for l in &kept_lines {
            assert_eq!(l.split('\t').nth(6), Some("PASS"));
        }

        // 4. Mixed-case REF/ALT normalization (Nucleus vcf_conversion.cc:859-897),
        //    symbolic alleles (<DEL>, <*>, <custom> keep original case), and two-contig
        //    deferred unindexed rewrite parity.
        let mixed_pon_vcf = concat!(
            "##fileformat=VCFv4.2\n",
            "##contig=<ID=chr1,length=1000>\n",
            "##contig=<ID=chr2,length=1000>\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
            "chr1\t100\t.\ta\tg\t.\t.\t.\n",
            "chr1\t150\t.\tac\tt,g\t.\t.\t.\n",
            "chr1\t200\t.\ta\t<custom>\t.\t.\t.\n",
            "chr1\t250\t.\ta\t<*>\t.\t.\t.\n",
            "chr2\t300\t.\tc\ta\t.\t.\t.\n",
        );
        let mixed_plain = dir.join("mixed.vcf");
        fs::write(&mixed_plain, mixed_pon_vcf).unwrap();
        let mixed_bgzf = dir.join("mixed.vcf.gz");
        {
            let mut w = bmb_io::bgzf::BgzfWriter::new(
                File::create(&mixed_bgzf).unwrap(),
                bmb_io::bgzf::Stored,
                bmb_io::bgzf::Profile::HTSJDK,
            );
            w.write_all(mixed_pon_vcf.as_bytes()).unwrap();
            w.finish().unwrap();
        }
        write_tbi_htsjdk_vcf(&mixed_bgzf, &dir.join("mixed.vcf.gz.tbi")).unwrap();
        let mixed_tbx = Tabix::open(&mixed_bgzf).unwrap();

        let mixed_pos0_c1 = vec![99u32, 149, 199, 199, 249];
        let mixed_calls_c1 = vec![
            make_call(b"A", &[b"G"], "PASS"),          // matches lowercase a->g
            make_call(b"AC", &[b"G", b"T"], "PASS"),   // matches lowercase ac->t,g (unsorted)
            make_call(b"A", &[b"<custom>"], "PASS"),   // symbolic exact case matches
            make_call(b"A", &[b"<CUSTOM>"], "PASS"),   // symbolic case preserved -> no match
            make_call(b"A", &[b"<*>"], "PASS"),        // symbolic <*> matches
        ];
        let mixed_pos0_c2 = [299u32];
        let mixed_calls_c2 = [make_call(b"C", &[b"A"], "PASS")];

        let mut c1_idx = mixed_calls_c1.clone();
        assert_eq!(
            apply_pon_filter_contig_indexed(&mixed_tbx, "chr1", &mixed_pos0_c1, &mut c1_idx)
                .unwrap(),
            4
        );
        let c1_filters: Vec<&str> = c1_idx.iter().map(|c| c.filter).collect();
        assert_eq!(c1_filters, vec!["PON", "PON", "PON", "PASS", "PON"]);

        let active_two = vec![
            (0usize, "chr1".to_owned(), 1000u32),
            (1usize, "chr2".to_owned(), 1000u32),
        ];
        let mut wanted_two: HashMap<String, HashSet<PonFilterKey>> = HashMap::new();
        for (&pos0, c) in mixed_pos0_c1.iter().zip(mixed_calls_c1.iter()) {
            wanted_two
                .entry("chr1".to_owned())
                .or_default()
                .insert(pon_filter_key_from_alleles(
                    u64::from(pos0) + 1,
                    &c.ref_allele,
                    &c.alt_alleles,
                ));
        }
        wanted_two
            .entry("chr2".to_owned())
            .or_default()
            .insert(pon_filter_key_from_alleles(300, b"C", &[b"A".to_vec()]));
        let matched_two =
            match_pon_filter_unindexed(&mixed_plain, &active_two, &wanted_two).unwrap();
        let mut staged_two = String::new();
        for (&pos0, c) in mixed_pos0_c1.iter().zip(mixed_calls_c1.iter()) {
            write_somatic_vcf_record(&mut staged_two, "chr1", pos0, c, false);
        }
        for (&pos0, c) in mixed_pos0_c2.iter().zip(mixed_calls_c2.iter()) {
            write_somatic_vcf_record(&mut staged_two, "chr2", pos0, c, false);
        }
        let mut rw_two = Vec::new();
        assert_eq!(
            rewrite_pre_pon_vcf_stream(
                staged_two.as_bytes(),
                |b| {
                    rw_two.extend_from_slice(b);
                    Ok(())
                },
                &matched_two,
                false,
            )
            .unwrap(),
            5
        );
        let rw_two_str = String::from_utf8(rw_two).unwrap();
        let rw_two_filters: Vec<&str> = rw_two_str
            .lines()
            .map(|l| l.split('\t').nth(6).unwrap())
            .collect();
        assert_eq!(
            rw_two_filters,
            vec!["PON", "PON", "PON", "PASS", "PON", "PON"]
        );

        // Truncated unindexed .vcf.gz PON MUST fail cleanly (no silent partial filtering).
        let trunc_gz = dir.join("trunc_unidx.vcf.gz");
        let full_gz = fs::read(&mixed_bgzf).unwrap();
        fs::write(&trunc_gz, &full_gz[..full_gz.len() / 2]).unwrap();
        assert!(match_pon_filter_unindexed(&trunc_gz, &active_two, &wanted_two).is_err());

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn pon_filter_validation_rejects_bad_headers_contigs_malformed_lines_and_collisions() {
        use std::io::Write as _;

        let dir = std::env::temp_dir().join(format!(
            "bmb_ds_pon_filter_val_test_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let valid_pon = dir.join("valid_pon.vcf.gz");
        {
            let mut w = bmb_io::bgzf::BgzfWriter::new(
                File::create(&valid_pon).unwrap(),
                bmb_io::bgzf::Stored,
                bmb_io::bgzf::Profile::HTSJDK,
            );
            w.write_all(concat!(
                "##fileformat=VCFv4.2\n",
                "##contig=<ID=chr1,length=1000>\n",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
                "chr1\t10\t.\tA\tG\t.\t.\t.\n",
            ).as_bytes())
            .unwrap();
            w.finish().unwrap();
        }
        let valid_tbi = dir.join("valid_pon.vcf.gz.tbi");
        write_tbi_htsjdk_vcf(&valid_pon, &valid_tbi).unwrap();

        // Allowed in BOTH paired and tumor-only modes, and allowed to equal --population-vcf!
        let to_cfg = DeepSomaticConfig {
            tumor_bam: dir.join("t.bam"),
            normal_bam: None,
            population_vcf: Some(valid_pon.clone()),
            pon_filter: Some(valid_pon.clone()),
            ref_fasta: dir.join("ref.fa"),
            out_vcf: dir.join("out.vcf.gz"),
            targets: None,
            preset: DeepSomaticPreset::WgsTumorOnly,
            model_dir: None,
            sample: None,
            threads: 4,
            batch_size: 64,
            only_pass: false,
            use_small_model: true,
        };
        assert!(validate_deepsomatic_config(&to_cfg).is_ok());

        let paired_cfg = DeepSomaticConfig {
            tumor_bam: dir.join("t.bam"),
            normal_bam: Some(dir.join("n.bam")),
            population_vcf: None,
            pon_filter: Some(valid_pon.clone()),
            ref_fasta: dir.join("ref.fa"),
            out_vcf: dir.join("out.vcf.gz"),
            targets: None,
            preset: DeepSomaticPreset::Wgs,
            model_dir: None,
            sample: None,
            threads: 4,
            batch_size: 64,
            only_pass: false,
            use_small_model: true,
        };
        assert!(validate_deepsomatic_config(&paired_cfg).is_ok());

        // Direct, symlink, and hardlink output-vs-PON & .tbi collisions MUST be rejected!
        for bad_out in [valid_pon.clone(), valid_tbi.clone()] {
            let mut c = paired_cfg.clone();
            c.out_vcf = bad_out;
            assert_eq!(
                validate_deepsomatic_config(&c).unwrap_err().kind(),
                io::ErrorKind::InvalidInput
            );
        }
        #[cfg(unix)]
        {
            let sym_pon = dir.join("sym_pon.vcf.gz");
            std::os::unix::fs::symlink(&valid_pon, &sym_pon).unwrap();
            let mut c_sym = paired_cfg.clone();
            c_sym.out_vcf = sym_pon;
            assert_eq!(
                validate_deepsomatic_config(&c_sym).unwrap_err().kind(),
                io::ErrorKind::InvalidInput
            );

            let hl_tbi = dir.join("hl_pon.vcf.gz.tbi");
            fs::hard_link(&valid_tbi, &hl_tbi).unwrap();
            let mut c_hl = paired_cfg.clone();
            c_hl.out_vcf = hl_tbi;
            assert_eq!(
                validate_deepsomatic_config(&c_hl).unwrap_err().kind(),
                io::ErrorKind::InvalidInput
            );
        }

        // Missing, empty, bad-header PON filter VCFs fail pre-GPU validation.
        assert_eq!(
            parse_pon_filter_vcf_header(&dir.join("missing.vcf"))
                .unwrap_err()
                .kind(),
            io::ErrorKind::NotFound
        );
        for (name, bytes) in [
            ("empty.vcf", &b""[..]),
            ("no_hdr.vcf", &b"chr1\t10\t.\tA\tG\t.\t.\t.\n"[..]),
            ("short_hdr.vcf", &b"#CHROM\tPOS\tID\tREF\tALT\n"[..]),
        ] {
            let p = dir.join(name);
            fs::write(&p, bytes).unwrap();
            assert_eq!(
                parse_pon_filter_vcf_header(&p).unwrap_err().kind(),
                io::ErrorKind::InvalidData,
                "expected InvalidData for {name}"
            );
        }

        // Contig length mismatch & disjoint contig naming (1 vs chr1) MUST fail!
        let pf_hdr = parse_pon_filter_vcf_header(&valid_pon).unwrap();
        let tbx = Tabix::open(&valid_pon).unwrap();
        let active_chr1 = vec![(0usize, "chr1".to_owned(), 1000u32)];
        let active_1 = vec![(0usize, "1".to_owned(), 1000u32)];
        assert_eq!(
            validate_vcf_header_against_contigs(
                &valid_pon,
                "PON filter VCF",
                &pf_hdr,
                &[("chr1", 999u64)],
                &active_chr1,
                Some(tbx.contig_names()),
            )
            .unwrap_err()
            .kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(
            validate_vcf_header_against_contigs(
                &valid_pon,
                "PON filter VCF",
                &pf_hdr,
                &[("1", 1000u64)],
                &active_1,
                Some(tbx.contig_names()),
            )
            .unwrap_err()
            .kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(
            validate_vcf_header_against_contigs(
                &valid_pon,
                "PON filter VCF",
                &pf_hdr,
                &[("1", 1000u64)],
                &active_1,
                None,
            )
            .unwrap_err()
            .kind(),
            io::ErrorKind::InvalidData
        );

        // Unindexed PON with NO ##contig headers and records only on `1` fails on `chr1`.
        let disjoint_unidx = dir.join("disjoint_unidx.vcf");
        fs::write(
            &disjoint_unidx,
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t10\t.\tA\tG\t.\t.\t.\n",
        )
        .unwrap();
        assert_eq!(
            match_pon_filter_unindexed(&disjoint_unidx, &active_chr1, &HashMap::new())
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidData
        );

        // Malformed data lines (short columns, POS=0, bad POS, empty REF, empty ALT, empty ALT token).
        for (name, bad_line) in [
            ("short4", "chr1\t10\t.\tA"),
            ("pos0", "chr1\t0\t.\tA\tG\t.\t.\t."),
            ("badpos", "chr1\tabc\t.\tA\tG\t.\t.\t."),
            ("empty_ref", "chr1\t10\t.\t\tG\t.\t.\t."),
            ("empty_alt", "chr1\t10\t.\tA\t\t.\t.\t."),
            ("empty_alt_tok", "chr1\t10\t.\tA\tG,\t.\t.\t."),
        ] {
            let p = dir.join(format!("bad_{name}.vcf"));
            fs::write(
                &p,
                format!(
                    "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n{bad_line}\n"
                ),
            )
            .unwrap();
            assert_eq!(
                match_pon_filter_unindexed(&p, &active_chr1, &HashMap::new())
                    .unwrap_err()
                    .kind(),
                io::ErrorKind::InvalidData,
                "expected InvalidData for malformed line {name}"
            );
        }

        let _ = fs::remove_dir_all(&dir);
    }
}
