//! Track 2 Native Somatic DeepSomatic 1.10.0 caller (Rung 1: BAM-in paired
//! tumor-normal `200x221x7` Inception-v3 caller, zero `unsafe`).
//!
//! Invoked via `bmb somatic deepsomatic`:
//! 1. Verifies pinned official Google DeepSomatic 1.10.0 WGS/WES model weights
//!    by SHA-256 and snapshots verified bytes before loading into
//!    [`bmb_gpu::dv::DvEngine::load_with_spec`].
//! 2. Loads tumor and normal reads per contig from BAM (using BAI index via
//!    [`bmb_io::bam_query::BamQuery`] when present, or parallel BGZF streaming
//!    via [`bmb_io::bamstream::BamStream`] otherwise).
//! 3. Runs joint tumor + normal De Bruijn haplotype assembly and banded
//!    Smith-Waterman local realignment (reusing [`crate::prep`]).
//! 4. Discovers candidate sites on tumor reads (`min_count=2`,
//!    `min_fraction_snps=0.029`, `min_fraction_indels=0.05`) and applies
//!    DeepSomatic's normal non-target filter (`max_fraction=0.5` when normal
//!    `DP >= 2`).
//! 5. Renders exact `200 x 221 x 7` stacked pileup tensors (rows `0..100`
//!    NORMAL, rows `100..200` TUMOR, channels `[1, 2, 3, 4, 5, 6, 19]`, with
//!    `sort_by_alt_allele_support` enabled for WGS and disabled for WES) and
//!    runs double-buffered async GPU Inception-v3 inference.
//! 6. Applies 3-class somatic postprocessing (`0/0 = REF`, `0/1 = GERMLINE`,
//!    `1/1 = SOMATIC` with multiallelic product fusion and uncalled-allele
//!    trimming) and publishes BGZF `.vcf.gz` + `.vcf.gz.tbi` (or `.vcf`)
//!    atomically under an advisory lock.

use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{self, BufReader};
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
use bmb_io::htsjdk_index::write_tbi_htsjdk_vcf;
use rayon::prelude::*;

use crate::call::{
    VcfOut, acquire_output_lock, base_color, low_bq_at_site, next_u64, pass2_workers,
    publish_vcf_pair, read_supports_allele, simplify_alleles, write_pl, write_vaf,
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

pub const DS_WGS_INC_FILE: &str = "ds110_wgs_inception_v3_folded.bin";
pub const DS_WGS_SCHED_FILE: &str = "ds110_wgs_schedule.txt";
pub const DS_WGS_INC_SHA256: &str =
    "ba1573ce7844817e14d3b6b650661baf0875ce61acc4cf49db12579fbafd2ce7";
pub const DS_WGS_SCHED_SHA256: &str =
    "76ff67c2d213b2e89e548d1d4ce4e91848e8d83ab91a161a701343ba3039c2bc";

pub const DS_WES_INC_FILE: &str = "ds110_wes_inception_v3_folded.bin";
pub const DS_WES_SCHED_FILE: &str = "ds110_wes_schedule.txt";
pub const DS_WES_INC_SHA256: &str =
    "bfffcd3639635404ae22f194ad810f30ef4fc02f3fa49a8b4b80c9de919b5eda";
pub const DS_WES_SCHED_SHA256: &str =
    "76ff67c2d213b2e89e548d1d4ce4e91848e8d83ab91a161a701343ba3039c2bc";

/// Official DeepSomatic 1.10.0 candidate discovery thresholds (`model.example_info.json`).
pub const DS_MIN_COUNT_SNPS: u16 = 2;
pub const DS_MIN_COUNT_INDELS: u16 = 2;
pub const DS_MIN_FRACTION_SNPS: f64 = 0.029;
pub const DS_MIN_FRACTION_INDELS: f64 = 0.05;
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DeepSomaticPreset {
    Wgs,
    Wes,
}

impl DeepSomaticPreset {
    /// Rung 1 runs all candidates directly through Inception-v3 (`sm_in_feats = 0`).
    pub const fn model_spec(self) -> DvModelSpec {
        DvModelSpec {
            img_h: DS_IMG_H,
            img_w: DS_IMG_W,
            img_c: DS_IMG_C,
            n_classes: 3,
            sm_in_feats: 0,
            sm_hidden1: 0,
            sm_hidden2: 0,
        }
    }

    /// Official DeepSomatic 1.10.0 `model.example_info.json` setting.
    pub const fn sort_by_alt_allele_support(self) -> bool {
        match self {
            Self::Wgs => true,
            Self::Wes => false,
        }
    }

    pub const fn inc_file(self) -> &'static str {
        match self {
            Self::Wgs => DS_WGS_INC_FILE,
            Self::Wes => DS_WES_INC_FILE,
        }
    }

    pub const fn sched_file(self) -> &'static str {
        match self {
            Self::Wgs => DS_WGS_SCHED_FILE,
            Self::Wes => DS_WES_SCHED_FILE,
        }
    }

    pub const fn inc_sha256(self) -> &'static str {
        match self {
            Self::Wgs => DS_WGS_INC_SHA256,
            Self::Wes => DS_WES_INC_SHA256,
        }
    }

    pub const fn sched_sha256(self) -> &'static str {
        match self {
            Self::Wgs => DS_WGS_SCHED_SHA256,
            Self::Wes => DS_WES_SCHED_SHA256,
        }
    }

    pub const fn default_subdir(self) -> &'static str {
        match self {
            Self::Wgs => "ds110_wgs",
            Self::Wes => "ds110_wes",
        }
    }

    pub const fn label(self) -> &'static str {
        match self {
            Self::Wgs => "WGS",
            Self::Wes => "WES",
        }
    }
}

#[derive(Debug, Clone)]
pub struct DeepSomaticModelPaths {
    pub preset: DeepSomaticPreset,
    pub inc_weights: PathBuf,
    pub schedule: PathBuf,
}

impl DeepSomaticModelPaths {
    /// Resolve and verify DeepSomatic 1.10.0 model files from `--model-dir`,
    /// `$BMB_DS_MODEL_DIR`, or `$HOME/.cache/bmb/models/{ds110_wgs|ds110_wes}`.
    ///
    /// Verifies each file's SHA-256 against the pinned DeepSomatic 1.10.0 export
    /// unless `BMB_DV_ALLOW_CUSTOM_MODELS=1` (or `true`) is explicitly set.
    pub fn resolve(preset: DeepSomaticPreset, model_dir: Option<&Path>) -> io::Result<Self> {
        let allow_custom = custom_models_allowed();
        Self::resolve_with_policy(preset, model_dir, allow_custom)
    }

    fn resolve_with_policy(
        preset: DeepSomaticPreset,
        model_dir: Option<&Path>,
        allow_custom: bool,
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
        for (label, p, expected_sha) in [
            ("Inception-v3 weights", &inc_weights, preset.inc_sha256()),
            ("Inception-v3 schedule", &schedule, preset.sched_sha256()),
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
            if !allow_custom {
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
        }
        Ok(Self {
            preset,
            inc_weights,
            schedule,
        })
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
    pub normal_bam: PathBuf,
    pub ref_fasta: PathBuf,
    pub out_vcf: PathBuf,
    pub targets: Option<PathBuf>,
    pub preset: DeepSomaticPreset,
    pub model_dir: Option<PathBuf>,
    pub sample: Option<String>,
    pub threads: usize,
    pub batch_size: usize,
    pub only_pass: bool,
}

#[derive(Debug, Clone)]
pub struct DeepSomaticReport {
    pub total_sites: usize,
    pub total_examples: usize,
    pub somatic_pass: usize,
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
        let line = raw_line.trim();
        if line.is_empty()
            || line.starts_with('#')
            || line.starts_with("track")
            || line.starts_with("browser")
        {
            continue;
        }
        let mut fields = line.split_whitespace();
        let chrom = fields.next().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("malformed BED line {}: missing chrom", line_no + 1),
            )
        })?;
        let start_s = fields.next().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("malformed BED line {}: missing start", line_no + 1),
            )
        })?;
        let end_s = fields.next().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("malformed BED line {}: missing end", line_no + 1),
            )
        })?;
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
    for ivs in map.values_mut() {
        merge_intervals(ivs);
    }
    Ok(map)
}

fn merge_intervals(ivs: &mut Vec<(u32, u32)>) {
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
    let idx = ivs.partition_point(|&(_, e)| e <= pos);
    idx < ivs.len() && ivs[idx].0 <= pos
}

#[inline]
fn intervals_overlap_range(ivs: &[(u32, u32)], lo: u32, hi: u32) -> bool {
    let idx = ivs.partition_point(|&(_, e)| e <= lo);
    idx < ivs.len() && ivs[idx].0 < hi
}

// ---------------- BAM header & clean-room read loader ----------------

fn read_bam_header(path: &Path) -> io::Result<Header> {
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

fn has_bai_index(path: &Path) -> bool {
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

#[derive(Default)]
struct SampleReadBuf {
    reads: Vec<CompactRead>,
    packed_pool: Vec<u8>,
    cig_pool: Vec<u32>,
}

/// Filter one BAM record against DeepSomatic `ReadRequirements` and append into
/// `SampleReadBuf` if accepted. Returns `true` when kept.
fn filter_and_pack_bam_record(
    rec: RecordView<'_>,
    cig_tmp: &mut Vec<u32>,
    out: &mut SampleReadBuf,
    padded_targets: Option<&[(u32, u32)]>,
) -> bool {
    let flag = rec.flag();
    if (flag & BAM_REJECT_FLAGS) != 0 {
        return false;
    }
    if rec.mapq() < 5 {
        return false;
    }
    let pos_i32 = rec.pos();
    if pos_i32 < 0 {
        return false;
    }
    let pos = pos_i32 as u32;
    let l_seq = rec.len();
    if l_seq == 0 || l_seq > usize::from(u16::MAX) {
        return false;
    }
    let Some(quals) = rec.quals() else {
        return false;
    };
    if quals.len() != l_seq || quals.iter().all(|&q| q == 0xFF) {
        return false;
    }
    let Some((ref_consumed, q_consumed)) = convert_bam_cigar(rec.cigar(), cig_tmp) else {
        return false;
    };
    if q_consumed != l_seq || cig_tmp.len() > usize::from(u16::MAX) {
        return false;
    }
    let Some(end_pos) = pos.checked_add(ref_consumed) else {
        return false;
    };
    if let Some(ivs) = padded_targets
        && !intervals_overlap_range(ivs, pos, end_pos)
    {
        return false;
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
    true
}

/// Deterministic coordinate sort matching `(pos, end_pos, is_rev, mq, orig_idx)`.
fn sort_reads_deterministic(reads: &mut Vec<CompactRead>) {
    if reads.len() <= 1 {
        return;
    }
    let mut indexed: Vec<(CompactRead, usize)> =
        reads.iter().copied().enumerate().map(|(i, r)| (r, i)).collect();
    indexed.sort_unstable_by_key(|&(r, orig_idx)| (r.pos, r.end_pos, r.is_rev, r.mq, orig_idx));
    reads.clear();
    reads.extend(indexed.into_iter().map(|(r, _)| r));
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
    let padded_owned: Option<Vec<(u32, u32)>> =
        targets.map(|ivs| padded_target_intervals(ivs, clen));
    let query_ivs: Vec<(usize, u32, u32)> = match &padded_owned {
        Some(padded) => padded.iter().map(|&(s, e)| (tid, s, e)).collect(),
        None => {
            let end = clen.min(BAI_MAX_COORD);
            if end == 0 {
                Vec::new()
            } else {
                vec![(tid, 0, end)]
            }
        }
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
        filter_and_pack_bam_record(rec, &mut cig_tmp, &mut out, padded_ref);
    }
    sort_reads_deterministic(&mut out.reads);
    Ok(out)
}

fn load_all_contigs_unindexed(
    bam_path: &Path,
    active_contigs: &[(usize, String, u32)],
    targets_by_name: Option<&HashMap<String, Vec<(u32, u32)>>>,
    inflate_threads: usize,
) -> io::Result<Vec<SampleReadBuf>> {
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
            );
        }
    }
    for buf in &mut bufs {
        sort_reads_deterministic(&mut buf.reads);
    }
    Ok(bufs)
}

// ---------------- Joint tumor + normal local realignment ----------------

struct JointContigReads {
    tumor_reads: Vec<CompactRead>,
    normal_reads: Vec<CompactRead>,
    packed_pool: Vec<u8>,
    cig_pool: Vec<u32>,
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
    let mut packed_pool = tumor.packed_pool;
    packed_pool.extend_from_slice(&normal.packed_pool);
    let mut cig_pool = tumor.cig_pool;
    cig_pool.extend_from_slice(&normal.cig_pool);

    let mut tagged: Vec<(CompactRead, u8, usize)> =
        Vec::with_capacity(tumor.reads.len() + normal.reads.len());
    for (i, r) in tumor.reads.into_iter().enumerate() {
        tagged.push((r, 1u8, i));
    }
    for (i, mut r) in normal.reads.into_iter().enumerate() {
        r.seq_off += t_seq_base;
        r.cig_off += t_cig_base;
        tagged.push((r, 0u8, i));
    }
    tagged.sort_unstable_by_key(|&(r, is_t, orig_idx)| {
        (r.pos, r.end_pos, r.is_rev, r.mq, is_t, orig_idx)
    });

    let mut joint_reads: Vec<CompactRead> = Vec::with_capacity(tagged.len());
    let mut joint_meta: Vec<(u8, usize)> = Vec::with_capacity(tagged.len());
    for (r, is_t, orig_idx) in tagged {
        joint_reads.push(r);
        joint_meta.push((is_t, orig_idx));
    }

    let (n_windows, n_assembled, n_realigned) =
        realign_sorted_reads_in_place(&mut joint_reads, &packed_pool, &mut cig_pool, refseq);

    let mut tumor_tagged: Vec<(CompactRead, usize)> = Vec::new();
    let mut normal_tagged: Vec<(CompactRead, usize)> = Vec::new();
    for (r, (is_t, orig_idx)) in joint_reads.into_iter().zip(joint_meta) {
        if is_t != 0 {
            tumor_tagged.push((r, orig_idx));
        } else {
            normal_tagged.push((r, orig_idx));
        }
    }
    tumor_tagged.sort_unstable_by_key(|&(r, orig_idx)| (r.pos, r.end_pos, r.is_rev, r.mq, orig_idx));
    normal_tagged
        .sort_unstable_by_key(|&(r, orig_idx)| (r.pos, r.end_pos, r.is_rev, r.mq, orig_idx));

    JointContigReads {
        tumor_reads: tumor_tagged.into_iter().map(|(r, _)| r).collect(),
        normal_reads: normal_tagged.into_iter().map(|(r, _)| r).collect(),
        packed_pool,
        cig_pool,
        n_windows,
        n_assembled,
        n_realigned,
    }
}

// ---------------- DeepSomatic candidate discovery & normal non-target filter ----------------

#[derive(Debug, Clone, Copy, Default)]
struct SomaticPosTally {
    dp_hq: u16,
    b: [BaseStat; 4],
}

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct SomaticIndelKey {
    pos: u32,
    len: i16,
    anchor: u8,
    seq: Vec<u8>,
}

fn read_lookback_for(reads: &[CompactRead]) -> u32 {
    reads
        .par_iter()
        .map(|r| r.end_pos.saturating_sub(r.pos))
        .max()
        .unwrap_or(0)
        .max(READ_LOOKBACK)
}

/// Tally normal HQ allele depth and counts for candidate SNP/indel alleles at `pos`.
fn tally_normal_at_site(
    pos: u32,
    cand_alts: &[AltAllele],
    normal_reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
    normal_lookback: u32,
) -> (u16, [u16; 4], Vec<u16>) {
    let mut dp_hq = 0u16;
    let mut snp_cnt = [0u16; 4];
    let mut indel_cnt = vec![0u16; cand_alts.len()];
    if normal_reads.is_empty() {
        return (dp_hq, snp_cnt, indel_cnt);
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
                            if bq >= 10 {
                                dp_hq = dp_hq.saturating_add(1);
                                snp_cnt[usize::from(bi)] =
                                    snp_cnt[usize::from(bi)].saturating_add(1);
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
                        if bsum / (len as u32) >= 10 {
                            dp_hq = dp_hq.saturating_add(1);
                            for (ai, al) in cand_alts.iter().enumerate() {
                                if al.kind == 1
                                    && al.indel_len as usize == len
                                    && al.anchor == anchor_b
                                    && s.iter()
                                        .zip(&al.ins_seq)
                                        .all(|(&v, &b)| unpack_base_ascii(v) == b)
                                {
                                    indel_cnt[ai] = indel_cnt[ai].saturating_add(1);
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
                        dp_hq = dp_hq.saturating_add(1);
                        for (ai, al) in cand_alts.iter().enumerate() {
                            if al.kind == 2
                                && (-al.indel_len) as usize == len
                                && al.anchor == anchor_b
                            {
                                indel_cnt[ai] = indel_cnt[ai].saturating_add(1);
                            }
                        }
                    }
                    rpos += len as u32;
                }
                3 => {
                    if rpos == pos + 1
                        && indel_allele_anchor(pslice, qpos, rpos, cw, refseq).is_some()
                    {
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
    (dp_hq, snp_cnt, indel_cnt)
}

#[allow(clippy::too_many_arguments)]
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
) -> (Vec<Site>, Vec<Example>) {
    let clen = refseq.len() as u32;
    let s_hi = s_hi.min(clen);
    if s_lo >= s_hi || tumor_reads.is_empty() {
        return (Vec::new(), Vec::new());
    }
    if let Some(ivs) = targets
        && !intervals_overlap_range(ivs, s_lo, s_hi)
    {
        return (Vec::new(), Vec::new());
    }

    let q_lo = s_lo.saturating_sub(tumor_lookback);
    let r_lo = tumor_reads.partition_point(|r| r.pos < q_lo);
    let r_hi = r_lo + tumor_reads[r_lo..].partition_point(|r| r.pos <= s_hi);
    if r_lo >= r_hi {
        return (Vec::new(), Vec::new());
    }

    let s_len = (s_hi - s_lo) as usize;
    let mut pile = vec![SomaticPosTally::default(); s_len];
    let mut ind_map: HashMap<SomaticIndelKey, BaseStat> = HashMap::new();

    for rd in &tumor_reads[r_lo..r_hi] {
        if rd.end_pos <= s_lo || rd.mq < 5 {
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
                    let i0 = s_lo.saturating_sub(rpos) as usize;
                    let i1 = (s_hi.saturating_sub(rpos) as usize).min(m_end);
                    if i0 < i1 {
                        let p0 = (rpos as usize + i0) - s_lo as usize;
                        let n = i1 - i0;
                        let (mq, rev) = (rd.mq, rd.is_rev);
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
                    rpos += len as u32;
                    qpos += len;
                }
                1 => {
                    if let Some(anchor_b) = indel_allele_anchor(pslice, qpos, rpos, cw, refseq) {
                        let anchor = rpos - 1;
                        if anchor >= s_lo && anchor < s_hi {
                            let s = &pslice[qpos..qpos + len];
                            let bsum: u32 = s.iter().map(|&v| u32::from(unpack_bq(v))).sum();
                            let mean_bq = bsum / (len as u32);
                            if mean_bq >= 10 {
                                let pp = &mut pile[(anchor - s_lo) as usize];
                                pp.dp_hq = pp.dp_hq.saturating_add(1);
                                let ik = SomaticIndelKey {
                                    pos: anchor,
                                    len: len as i16,
                                    anchor: anchor_b,
                                    seq: s.iter().map(|&v| unpack_base_ascii(v)).collect(),
                                };
                                ind_map
                                    .entry(ik)
                                    .or_default()
                                    .add(rd.mq, mean_bq, rd.is_rev);
                            }
                        }
                    }
                    qpos += len;
                }
                2 => {
                    if let Some(anchor_b) = indel_allele_anchor(pslice, qpos, rpos, cw, refseq) {
                        let anchor = rpos - 1;
                        if anchor >= s_lo && anchor < s_hi {
                            let bq_l = u32::from(unpack_bq(pslice[qpos.saturating_sub(1)]));
                            let pp = &mut pile[(anchor - s_lo) as usize];
                            pp.dp_hq = pp.dp_hq.saturating_add(1);
                            let ik = SomaticIndelKey {
                                pos: anchor,
                                len: -(len as i16),
                                anchor: anchor_b,
                                seq: Vec::new(),
                            };
                            ind_map
                                .entry(ik)
                                .or_default()
                                .add(rd.mq, bq_l, rd.is_rev);
                        }
                    }
                    rpos += len as u32;
                }
                3 => {
                    if indel_allele_anchor(pslice, qpos, rpos, cw, refseq).is_some() {
                        let anchor = rpos - 1;
                        if anchor >= s_lo && anchor < s_hi {
                            let bsum: u32 = pslice[qpos..qpos + len]
                                .iter()
                                .map(|&v| u32::from(unpack_bq(v)))
                                .sum();
                            if bsum / (len as u32) >= 10 {
                                let pp = &mut pile[(anchor - s_lo) as usize];
                                pp.dp_hq = pp.dp_hq.saturating_add(1);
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

    let mut indels_at: HashMap<u32, Vec<(SomaticIndelKey, BaseStat)>> = HashMap::new();
    let mut has_ind = vec![false; s_len];
    for (k, st) in ind_map {
        let dp = pile[(k.pos - s_lo) as usize].dp_hq;
        if st.cnt >= DS_MIN_COUNT_INDELS
            && dp > 0
            && (f64::from(st.cnt) / f64::from(dp)) >= DS_MIN_FRACTION_INDELS
        {
            has_ind[(k.pos - s_lo) as usize] = true;
            indels_at.entry(k.pos).or_default().push((k, st));
        }
    }

    let mut sites: Vec<Site> = Vec::new();
    let mut examples: Vec<Example> = Vec::new();

    for pos in s_lo..s_hi {
        if let Some(ivs) = targets
            && !intervals_contain_pos(ivs, pos)
        {
            continue;
        }
        let idx = (pos - s_lo) as usize;
        let pp = &pile[idx];
        if pp.dp_hq < DS_MIN_COUNT_SNPS.min(DS_MIN_COUNT_INDELS) {
            continue;
        }
        let rbi = base_to_2bit(refseq[pos as usize]);
        if rbi >= 4 {
            continue;
        }
        if !has_ind[idx] && !(0..4).any(|b| b != rbi && pp.b[usize::from(b)].cnt >= DS_MIN_COUNT_SNPS) {
            continue;
        }

        let mut cand_alts: Vec<AltAllele> = Vec::new();
        for b in 0..4u8 {
            if b == rbi {
                continue;
            }
            let bs = pp.b[usize::from(b)];
            if bs.cnt >= DS_MIN_COUNT_SNPS
                && (f64::from(bs.cnt) / f64::from(pp.dp_hq)) >= DS_MIN_FRACTION_SNPS
            {
                cand_alts.push(AltAllele {
                    kind: 0,
                    snp_base: bit2_to_ascii(b),
                    indel_len: 0,
                    anchor: 0,
                    ins_seq: Vec::new(),
                    vcf_alt: Vec::new(),
                    stat: bs,
                    stat_all: bs,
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
                    stat: *st,
                    stat_all: *st,
                });
            }
        }
        if cand_alts.is_empty() {
            continue;
        }

        // Apply DeepSomatic non-target (normal) filter:
        // drop any allele where normal DP >= 2 and normal VAF > 0.5.
        let (norm_dp, norm_snps, norm_indels) = tally_normal_at_site(
            pos,
            &cand_alts,
            normal_reads,
            packed_pool,
            cig_pool,
            refseq,
            normal_lookback,
        );
        let mut alts: Vec<AltAllele> = Vec::with_capacity(cand_alts.len());
        for (ai, al) in cand_alts.into_iter().enumerate() {
            if norm_dp >= 2 {
                let norm_vaf = if al.kind == 0 {
                    f64::from(norm_snps[usize::from(base_to_2bit(al.snp_base))])
                        / f64::from(norm_dp)
                } else {
                    f64::from(norm_indels[ai]) / f64::from(norm_dp)
                };
                let max_frac = if al.kind == 0 {
                    DS_MAX_FRACTION_NON_TARGET_SNPS
                } else {
                    DS_MAX_FRACTION_NON_TARGET_INDELS
                };
                if norm_vaf > max_frac {
                    continue;
                }
            }
            alts.push(al);
        }
        if alts.is_empty() {
            continue;
        }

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

        let max_del = alts
            .iter()
            .filter(|a| a.kind == 2)
            .map(|a| (-a.indel_len) as usize)
            .max()
            .unwrap_or(0);
        if (pos as usize) + 1 + max_del > clen as usize {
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

        let sidx = sites.len();
        let ex_start = examples.len();
        let k_alts = alts.len();
        for (i, al) in alts.iter().enumerate() {
            examples.push(Example {
                site_idx: sidx,
                a1: i,
                a2: -1,
                is_snp_only: al.kind == 0,
                p: [0.0; 3],
                resolved_sm: false,
            });
        }
        for i in 0..k_alts {
            for j in i + 1..k_alts {
                examples.push(Example {
                    site_idx: sidx,
                    a1: i,
                    a2: j as i32,
                    is_snp_only: alts[i].kind == 0 && alts[j].kind == 0,
                    p: [0.0; 3],
                    resolved_sm: false,
                });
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
    }

    (sites, examples)
}

/// Discover DeepSomatic candidate sites across a full contig in parallel stripes.
pub fn discover_somatic_candidates(
    tumor_reads: &[CompactRead],
    normal_reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
    targets: Option<&[(u32, u32)]>,
) -> (Vec<Site>, Vec<Example>) {
    let clen = refseq.len() as u32;
    if clen == 0 || tumor_reads.is_empty() {
        return (Vec::new(), Vec::new());
    }
    let tumor_lookback = read_lookback_for(tumor_reads);
    let normal_lookback = read_lookback_for(normal_reads);
    let width = stripe_width(tumor_reads);
    let stripes: Vec<(Vec<Site>, Vec<Example>)> = map_stripes(clen, width, |s_lo, s_hi| {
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
        )
    });

    let total_sites: usize = stripes.iter().map(|(s, _)| s.len()).sum();
    let total_examples: usize = stripes.iter().map(|(_, e)| e.len()).sum();
    let mut all_sites = Vec::with_capacity(total_sites);
    let mut all_examples = Vec::with_capacity(total_examples);
    for (sites, examples) in stripes {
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
    }
    (all_sites, all_examples)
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
fn render_sample_pileup_half(
    site: &Site,
    ex: &Example,
    refseq: &[u8],
    reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    read_lo: usize,
    read_hi: usize,
    sort_by_alt_allele_support: bool,
    half_img: &mut [u8],
) {
    const H: usize = DS_SAMPLE_H;
    const W: usize = DS_IMG_W;
    const C: usize = DS_IMG_C;
    const HALF: i64 = 110;
    const REF_H: usize = 5;
    const MAX_READS: usize = H - REF_H;
    const OVERLAP_BUF: i64 = 5;

    let img_start = i64::from(site.pos) - HALF;
    let clen = refseq.len() as i64;
    let ov_start = i64::from(site.pos) - OVERLAP_BUF;
    let ov_end = i64::from(site.end_pos) + OVERLAP_BUF;

    // 5-row reference header
    for col in 0..W {
        let gp = img_start + col as i64;
        if gp < 0 || gp >= clen {
            continue;
        }
        let px = [base_color(refseq[gp as usize]), 254, 254, 70, 152, 50, 254];
        for r in 0..REF_H {
            let dst = (r * W + col) * C;
            half_img[dst..dst + C].copy_from_slice(&px);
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
        let mut rng = 2_101_079_370u64;
        for i in (1..cand_reads.len()).rev() {
            let j = (next_u64(&mut rng) as usize) % (i + 1);
            cand_reads.swap(i, j);
        }
    }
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
    rows.sort_unstable();

    for (row, &(_, _, ri)) in (REF_H..H).zip(rows.iter()) {
        let (rd, pslice, cig) = read_slices(ri);

        let mut supports =
            read_supports_allele(rd, pslice, cig, refseq, site.pos, &site.alts[ex.a1]);
        if !supports && ex.a2 >= 0 {
            supports = read_supports_allele(
                rd,
                pslice,
                cig,
                refseq,
                site.pos,
                &site.alts[ex.a2 as usize],
            );
        }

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
    debug_assert_eq!(img.len(), DS_IMG_BYTES);
    let (normal_half, tumor_half) = img.split_at_mut(DS_SAMPLE_BYTES);
    render_sample_pileup_half(
        site,
        ex,
        refseq,
        normal_reads,
        packed_pool,
        cig_pool,
        normal_lo,
        normal_hi,
        sort_by_alt_allele_support,
        normal_half,
    );
    render_sample_pileup_half(
        site,
        ex,
        refseq,
        tumor_reads,
        packed_pool,
        cig_pool,
        tumor_lo,
        tumor_hi,
        sort_by_alt_allele_support,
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
    pub gprobs: Vec<f64>,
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

#[inline]
fn gl_idx(g1: usize, g2: usize) -> usize {
    debug_assert!(g1 <= g2);
    g2 * (g2 + 1) / 2 + g1
}

fn normalize_probs(probs: &mut [f64]) {
    let sum: f64 = probs.iter().sum();
    if sum <= 0.0 {
        let unif = 1.0 / (probs.len().max(1) as f64);
        probs.fill(unif);
    } else {
        for p in probs.iter_mut() {
            *p /= sum;
        }
    }
}

fn slice_single_allele_probs(gprobs: &[f64], allele_1based: usize) -> Vec<f64> {
    let mut out = vec![
        gprobs[0],
        gprobs[gl_idx(0, allele_1based)],
        gprobs[gl_idx(allele_1based, allele_1based)],
    ];
    normalize_probs(&mut out);
    out
}

fn slice_pair_allele_probs(gprobs: &[f64], a: usize, b: usize) -> Vec<f64> {
    debug_assert!(a < b);
    let mut out = vec![
        gprobs[0],
        gprobs[gl_idx(0, a)],
        gprobs[gl_idx(a, a)],
        gprobs[gl_idx(0, b)],
        gprobs[gl_idx(a, b)],
        gprobs[gl_idx(b, b)],
    ];
    normalize_probs(&mut out);
    out
}

fn classify_single_alt(
    site: &Site,
    alt_idx: usize,
    p: [f64; 3],
    qual_filter: f64,
) -> SomaticSiteCall {
    let best = argmax3(p);
    let qual = bounded_qual_from_p0(p[0]);
    let mut gq = bounded_gq_from_pbest(p[best]);
    let alt_cnt = site.alts[alt_idx].stat.cnt;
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
        gprobs: p.to_vec(),
    }
}

/// Postprocess one candidate site with DeepSomatic 1.10.0 3-class semantics
/// (`0/0 = REF`, `0/1 = GERMLINE -> 0/0 + GERMLINE`, `1/1 = SOMATIC -> PASS/LowQual`).
///
/// Multiallelic sites prune alt alleles with singleton `QUAL < 1.0` (retaining the
/// best alt if all fail), fuse surviving combinations via overlap-count product fusion,
/// and trim uncalled alt alleles so a called somatic allele becomes allele `1` (`1/1`)
/// before somatic classification.
pub fn postprocess_somatic_site(
    site: &Site,
    site_examples: &[Example],
    qual_filter: f64,
) -> SomaticSiteCall {
    let k_alts = site.alts.len();
    if k_alts == 1 {
        return classify_single_alt(site, 0, site_examples[0].p, qual_filter);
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
        return classify_single_alt(site, alt_i, site_examples[alt_i].p, qual_filter);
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

    // Trim uncalled alt alleles before somatic classification so a called
    // somatic alt becomes allele 1 (`1/1`).
    let (final_kept, final_gprobs, gt, filter): (Vec<usize>, Vec<f64>, &'static str, &'static str) =
        if g1 == 0 && g2 == 0 {
            let ad_sum: u32 = u32::from(site.ref_cnt)
                + kept
                    .iter()
                    .map(|&idx| u32::from(site.alts[idx].stat.cnt))
                    .sum::<u32>();
            if site.dp == 0 || ad_sum == 0 {
                gq = 0;
                (kept, gprobs, "./.", "NoCall")
            } else if gq < 20 {
                (kept, gprobs, "./.", "NoCall")
            } else {
                (kept, gprobs, "0/0", "RefCall")
            }
        } else if g1 == g2 {
            // Single called SOMATIC allele (`g1/g1`) -> trim to `1/1`.
            let orig = kept[g1 - 1];
            let pl3 = slice_single_allele_probs(&gprobs, g1);
            if site.dp == 0 || (site.ref_cnt == 0 && site.alts[orig].stat.cnt == 0) {
                gq = 0;
                (vec![orig], pl3, "./.", "NoCall")
            } else {
                let filt = if qual < qual_filter { "LowQual" } else { "PASS" };
                (vec![orig], pl3, "1/1", filt)
            }
        } else if g1 == 0 {
            // Single called GERMLINE allele (`0/g2`) -> trim to allele 1, rewrite to `0/0 + GERMLINE`.
            let orig = kept[g2 - 1];
            let pl3 = slice_single_allele_probs(&gprobs, g2);
            if site.dp == 0 || (site.ref_cnt == 0 && site.alts[orig].stat.cnt == 0) {
                gq = 0;
                (vec![orig], pl3, "./.", "NoCall")
            } else {
                (vec![orig], pl3, "0/0", "GERMLINE")
            }
        } else {
            // Compound het-alt (`g1/g2`, `0 < g1 < g2`): if exactly one allele is
            // individually somatic, trim the non-somatic (e.g., germline) allele
            // so the somatic call is emitted cleanly as `1/1`.
            let orig1 = kept[g1 - 1];
            let orig2 = kept[g2 - 1];
            let cls1 = argmax3(site_examples[orig1].p);
            let cls2 = argmax3(site_examples[orig2].p);
            if cls1 == 2 && cls2 != 2 {
                let pl3 = slice_single_allele_probs(&gprobs, g1);
                if site.dp == 0 || (site.ref_cnt == 0 && site.alts[orig1].stat.cnt == 0) {
                    gq = 0;
                    (vec![orig1], pl3, "./.", "NoCall")
                } else {
                    let filt = if qual < qual_filter { "LowQual" } else { "PASS" };
                    (vec![orig1], pl3, "1/1", filt)
                }
            } else if cls2 == 2 && cls1 != 2 {
                let pl3 = slice_single_allele_probs(&gprobs, g2);
                if site.dp == 0 || (site.ref_cnt == 0 && site.alts[orig2].stat.cnt == 0) {
                    gq = 0;
                    (vec![orig2], pl3, "./.", "NoCall")
                } else {
                    let filt = if qual < qual_filter { "LowQual" } else { "PASS" };
                    (vec![orig2], pl3, "1/1", filt)
                }
            } else {
                let pl6 = slice_pair_allele_probs(&gprobs, g1, g2);
                let ad_sum = u32::from(site.ref_cnt)
                    + u32::from(site.alts[orig1].stat.cnt)
                    + u32::from(site.alts[orig2].stat.cnt);
                if site.dp == 0 || ad_sum == 0 {
                    gq = 0;
                    (vec![orig1, orig2], pl6, "./.", "NoCall")
                } else if cls1 == 1 && cls2 == 1 {
                    (vec![orig1, orig2], pl6, "0/0", "GERMLINE")
                } else {
                    let filt = if qual < qual_filter { "LowQual" } else { "PASS" };
                    (vec![orig1, orig2], pl6, "1/2", filt)
                }
            }
        };

    let mut ref_allele = site.ref_seq.clone();
    let mut alt_alleles: Vec<Vec<u8>> = final_kept
        .iter()
        .map(|&idx| site.alts[idx].vcf_alt.clone())
        .collect();
    let alt_cnts: Vec<u16> = final_kept
        .iter()
        .map(|&idx| site.alts[idx].stat.cnt)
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
        gprobs: final_gprobs,
    }
}

fn write_somatic_vcf_record(out: &mut String, chrom: &str, pos0: u32, call: &SomaticSiteCall) {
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
    let _ = write!(
        out,
        "\t{:.1}\t{}\t.\tGT:GQ:DP:AD:VAF:PL\t{}:{}:{}:{}",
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
    write_pl(out, &call.gprobs);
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
    sites: Vec<Site>,
    examples: Vec<Example>,
    prep_s: f64,
    n_windows: usize,
    n_assembled: usize,
    n_realigned: usize,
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

/// Run the full BAM-in paired tumor-normal DeepSomatic 1.10.0 pipeline.
#[allow(clippy::too_many_lines)]
pub fn run_deepsomatic(cfg: &DeepSomaticConfig) -> io::Result<DeepSomaticReport> {
    check_backend()?;
    let t0 = Instant::now();

    // 1. Acquire output lock and resolve/verify model files up front.
    let _out_lock = acquire_output_lock(&cfg.out_vcf)?;
    let models = DeepSomaticModelPaths::resolve(cfg.preset, cfg.model_dir.as_deref())?;

    // 2. Load reference FASTA + .fai and optional BED targets.
    let t_ref = Instant::now();
    let mut fasta = Fasta::load(&cfg.ref_fasta, cfg.threads.max(1))?;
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

    // 3. Read tumor & normal BAM headers and determine sample name & active contigs.
    let tumor_hdr = read_bam_header(&cfg.tumor_bam)?;
    let normal_hdr = read_bam_header(&cfg.normal_bam)?;
    let sample_name = cfg
        .sample
        .clone()
        .filter(|s| !s.trim().is_empty())
        .unwrap_or_else(|| infer_sample_name_from_header(&tumor_hdr));

    let tumor_tid_map: HashMap<&[u8], usize> = tumor_hdr
        .refs
        .iter()
        .enumerate()
        .map(|(i, r)| (r.name.as_slice(), i))
        .collect();
    let normal_tid_map: HashMap<&[u8], usize> = normal_hdr
        .refs
        .iter()
        .enumerate()
        .map(|(i, r)| (r.name.as_slice(), i))
        .collect();

    let mut active_contigs: Vec<(usize, String, u32)> = Vec::new();
    for (cid, entry) in fasta.index.iter().enumerate() {
        let Some(clen) = u32::try_from(entry.len).ok() else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("contig {} exceeds 32-bit length ({})", entry.name, entry.len),
            ));
        };
        if let Some(tmap) = &targets_map
            && !tmap.get(&entry.name).is_some_and(|ivs| !ivs.is_empty())
        {
            continue;
        }
        if !tumor_tid_map.contains_key(entry.name.as_bytes()) {
            continue;
        }
        active_contigs.push((cid, entry.name.clone(), clen));
    }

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

    // 4. Verify & snapshot model bytes, then initialize DvEngine with 200x221x7 spec.
    let t_eng = Instant::now();
    let stage_parent = cfg
        .out_vcf
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .map(Path::to_path_buf)
        .unwrap_or_else(std::env::temp_dir);
    let snapshot = VerifiedSomaticModelSnapshot::create(&models, &stage_parent)?;
    let mut engine = DvEngine::load_with_spec(
        None,
        &snapshot.paths.inc_weights,
        &snapshot.paths.schedule,
        cfg.preset.model_spec(),
        cfg.batch_size.max(1),
    )
    .map_err(|e| io::Error::other(format!("failed to initialize DeepSomatic GPU engine: {e}")))?;
    drop(snapshot);
    let backend_label = engine.backend_label();
    let batch = engine.batch_size();
    let sort_by_alt = cfg.preset.sort_by_alt_allele_support();
    eprintln!(
        "[bmb-ds] initialized DeepSomatic 1.10.0 {} {} engine (200x221x7, batch={}, sort_by_alt={}) in {:.2} s",
        cfg.preset.label(),
        backend_label,
        batch,
        sort_by_alt,
        t_eng.elapsed().as_secs_f64()
    );

    // 5. Stage output VCF / VCF.GZ and write VCF 4.2 header.
    let is_bgzf = cfg
        .out_vcf
        .to_str()
        .is_some_and(|s| s.ends_with(".gz") || s.ends_with(".bgz"));
    if let Some(parent) = cfg.out_vcf.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }
    let pid = std::process::id();
    let stage_vcf = PathBuf::from(format!("{}.tmp.{pid}", cfg.out_vcf.display()));
    let stage_tbi = PathBuf::from(format!("{}.tbi.tmp.{pid}", cfg.out_vcf.display()));
    struct StageGuard {
        vcf: PathBuf,
        tbi: PathBuf,
    }
    impl Drop for StageGuard {
        fn drop(&mut self) {
            let _ = fs::remove_file(&self.vcf);
            let _ = fs::remove_file(&self.tbi);
        }
    }
    let _guard = StageGuard {
        vcf: stage_vcf.clone(),
        tbi: stage_tbi.clone(),
    };

    let mut vcf = VcfOut::create_staged(&stage_vcf, is_bgzf)?;
    {
        let mut hdr = String::with_capacity(4096);
        hdr.push_str("##fileformat=VCFv4.2\n");
        hdr.push_str(&format!(
            "##source=bmb-dv (native DeepSomatic 1.10.0 {} weights; {} inference)\n",
            cfg.preset.label(),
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
            "##FILTER=<ID=NoCall,Description=\"Site has depth=0 resulting in no call.\">\n",
        );
        for entry in &fasta.index {
            hdr.push_str(&format!(
                "##contig=<ID={},length={}>\n",
                entry.name, entry.len
            ));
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
        hdr.push_str(&format!(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}\n"
        ));
        vcf.write_all(hdr.as_bytes())?;
    }

    // 6. Set up worker pools & pre-load unindexed BAMs if `.bai` is missing.
    let (prep_threads, render_threads) = pass2_workers(cfg.threads.max(1));
    let prep_pool = rayon::ThreadPoolBuilder::new()
        .num_threads(prep_threads)
        .build()
        .map_err(|e| io::Error::other(e.to_string()))?;
    let render_pool = rayon::ThreadPoolBuilder::new()
        .num_threads(render_threads)
        .build()
        .map_err(|e| io::Error::other(e.to_string()))?;

    let tumor_has_bai = has_bai_index(&cfg.tumor_bam);
    let normal_has_bai = has_bai_index(&cfg.normal_bam);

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
    let mut normal_unindexed: Option<Vec<Option<SampleReadBuf>>> = if !normal_has_bai {
        let loaded = load_all_contigs_unindexed(
            &cfg.normal_bam,
            &active_contigs,
            targets_map.as_ref(),
            prep_threads.min(8),
        )?;
        Some(loaded.into_iter().map(Some).collect())
    } else {
        None
    };

    // 7. Overlapped per-contig prep (BAM load + joint realignment + candidate discovery)
    //    || double-buffered async GPU Inception-v3 inference & VCF output.
    let mut img_slots = [
        vec![0u8; batch * DS_IMG_BYTES],
        vec![0u8; batch * DS_IMG_BYTES],
    ];
    let mut prob_slots = [vec![0.0f32; batch * 3], vec![0.0f32; batch * 3]];

    let mut total_sites = 0usize;
    let mut total_examples = 0usize;
    let mut somatic_pass = 0usize;
    let mut somatic_lowqual = 0usize;
    let mut germline = 0usize;
    let mut ref_calls = 0usize;
    let mut no_calls = 0usize;
    let mut inference_wall_s = 0.0f64;

    let fasta_ref = &fasta;
    let targets_ref = targets_map.as_ref();
    let tumor_bam = &cfg.tumor_bam;
    let normal_bam = &cfg.normal_bam;
    let tumor_tids = &tumor_tid_map;
    let normal_tids = &normal_tid_map;
    let active_ref = &active_contigs;

    std::thread::scope(|scope| -> io::Result<()> {
        let (tx, rx) = sync_channel::<io::Result<PreparedSomaticContig>>(1);
        let prep_handle = scope.spawn(move || {
            for (slot, &(cid, ref name, clen)) in active_ref.iter().enumerate() {
                let tp0 = Instant::now();
                let target_ivs = targets_ref.and_then(|m| m.get(name)).map(Vec::as_slice);
                let t_tid = tumor_tids.get(name.as_bytes()).copied();
                let n_tid = normal_tids.get(name.as_bytes()).copied();

                let load_res: io::Result<(SampleReadBuf, SampleReadBuf)> =
                    if tumor_has_bai && normal_has_bai {
                        std::thread::scope(|s| {
                            let th = s.spawn(|| match t_tid {
                                Some(tid) => {
                                    load_contig_reads_indexed(tumor_bam, tid, clen, target_ivs)
                                }
                                None => Ok(SampleReadBuf::default()),
                            });
                            let nh = s.spawn(|| match n_tid {
                                Some(tid) => {
                                    load_contig_reads_indexed(normal_bam, tid, clen, target_ivs)
                                }
                                None => Ok(SampleReadBuf::default()),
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
                            match t_tid {
                                Some(tid) => {
                                    load_contig_reads_indexed(tumor_bam, tid, clen, target_ivs)
                                }
                                None => Ok(SampleReadBuf::default()),
                            }
                        };
                        let nb = if let Some(u) = normal_unindexed.as_mut() {
                            Ok(u[slot].take().unwrap_or_default())
                        } else {
                            match n_tid {
                                Some(tid) => {
                                    load_contig_reads_indexed(normal_bam, tid, clen, target_ivs)
                                }
                                None => Ok(SampleReadBuf::default()),
                            }
                        };
                        match (tb, nb) {
                            (Ok(t), Ok(n)) => Ok((t, n)),
                            (Err(e), _) | (_, Err(e)) => Err(e),
                        }
                    };

                let res = load_res.map(|(t_buf, n_buf)| {
                    let refseq = fasta_ref.contig(cid);
                    let joint = prep_pool.install(|| joint_realign_contig(t_buf, n_buf, refseq));
                    let (sites, examples) = prep_pool.install(|| {
                        discover_somatic_candidates(
                            &joint.tumor_reads,
                            &joint.normal_reads,
                            &joint.packed_pool,
                            &joint.cig_pool,
                            refseq,
                            target_ivs,
                        )
                    });
                    PreparedSomaticContig {
                        fasta_cid: cid,
                        name: name.clone(),
                        tumor_reads: joint.tumor_reads,
                        normal_reads: joint.normal_reads,
                        packed_pool: joint.packed_pool,
                        cig_pool: joint.cig_pool,
                        sites,
                        examples,
                        prep_s: tp0.elapsed().as_secs_f64(),
                        n_windows: joint.n_windows,
                        n_assembled: joint.n_assembled,
                        n_realigned: joint.n_realigned,
                    }
                });

                let is_err = res.is_err();
                if tx.send(res).is_err() || is_err {
                    break;
                }
            }
        });

        for item in rx {
            let mut pc = item?;
            if pc.examples.is_empty() {
                eprintln!(
                    "[bmb-ds] [{:>5}] t_reads={:8} n_reads={:8} | sites=0 | prep={:.2}s",
                    pc.name,
                    pc.tumor_reads.len(),
                    pc.normal_reads.len(),
                    pc.prep_s
                );
                continue;
            }
            let tg0 = Instant::now();
            let refseq = fasta_ref.contig(pc.fasta_cid);
            let n_ex = pc.examples.len();
            let t_lookback = read_lookback_for(&pc.tumor_reads);
            let n_lookback = read_lookback_for(&pc.normal_reads);

            let rd_ranges: Vec<((usize, usize), (usize, usize))> = render_pool.install(|| {
                pc.examples
                    .par_iter()
                    .map(|ex| {
                        let st = &pc.sites[ex.site_idx];
                        let t_lo_pos = st.pos.saturating_sub(t_lookback);
                        let n_lo_pos = st.pos.saturating_sub(n_lookback);
                        let hi_pos = st.end_pos.saturating_add(6);
                        let t_lo = pc.tumor_reads.partition_point(|r| r.pos < t_lo_pos);
                        let t_hi =
                            t_lo + pc.tumor_reads[t_lo..].partition_point(|r| r.pos < hi_pos);
                        let n_lo = pc.normal_reads.partition_point(|r| r.pos < n_lo_pos);
                        let n_hi =
                            n_lo + pc.normal_reads[n_lo..].partition_point(|r| r.pos < hi_pos);
                        ((n_lo, n_hi), (t_lo, t_hi))
                    })
                    .collect()
            });

            let n_batches = n_ex.div_ceil(batch);
            let render_into = |base: usize, cur_b: usize, dst: &mut [u8]| {
                let (live, tail) = dst.split_at_mut(cur_b * DS_IMG_BYTES);
                tail.fill(0);
                render_pool.install(|| {
                    live.par_chunks_mut(DS_IMG_BYTES)
                        .enumerate()
                        .for_each(|(bi, img_slice)| {
                            img_slice.fill(0);
                            let ei = base + bi;
                            let ex = &pc.examples[ei];
                            let st = &pc.sites[ex.site_idx];
                            let ((n_lo, n_hi), (t_lo, t_hi)) = rd_ranges[ei];
                            render_somatic_pileup_image(
                                st,
                                ex,
                                refseq,
                                &pc.normal_reads,
                                n_lo,
                                n_hi,
                                &pc.tumor_reads,
                                t_lo,
                                t_hi,
                                &pc.packed_pool,
                                &pc.cig_pool,
                                sort_by_alt,
                                img_slice,
                            );
                        });
                });
            };

            let mut all_probs = vec![[0.0f64; 3]; n_ex];
            for bi in 0..=n_batches {
                if bi < n_batches {
                    let slot = bi & 1;
                    let base = bi * batch;
                    let count = batch.min(n_ex - base);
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
                let cur_b = batch.min(n_ex - base);
                engine
                    .inception_sync(cur, &mut prob_slots[cur])
                    .map_err(|e| io::Error::other(format!("GPU inception sync: {e}")))?;
                for i in 0..cur_b {
                    all_probs[base + i] = [
                        f64::from(prob_slots[cur][3 * i]),
                        f64::from(prob_slots[cur][3 * i + 1]),
                        f64::from(prob_slots[cur][3 * i + 2]),
                    ];
                }
            }
            for (ex, probs) in pc.examples.iter_mut().zip(all_probs) {
                ex.p = probs;
            }

            let mut out_buf = String::with_capacity(4 << 20);
            let mut c_pass = 0usize;
            let mut c_germ = 0usize;
            for st in &pc.sites {
                let site_exs = &pc.examples[st.ex_start..st.ex_start + st.ex_count];
                let call = postprocess_somatic_site(st, site_exs, DS_QUAL_FILTER);
                match call.filter {
                    "PASS" => {
                        somatic_pass += 1;
                        c_pass += 1;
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
                write_somatic_vcf_record(&mut out_buf, &pc.name, st.pos, &call);
                if out_buf.len() >= 4 << 20 {
                    vcf.write_all(out_buf.as_bytes())?;
                    out_buf.clear();
                }
            }
            if !out_buf.is_empty() {
                vcf.write_all(out_buf.as_bytes())?;
            }

            let gs = tg0.elapsed().as_secs_f64();
            total_sites += pc.sites.len();
            total_examples += n_ex;
            inference_wall_s += gs;
            eprintln!(
                "[bmb-ds] [{:>5}] t_reads={:8} n_reads={:8} | realign={}/{}/{} | sites={:6} ex={:6} | PASS={:5} GERMLINE={:6} | prep={:.1}s call={:.1}s ({:.0} img/s)",
                pc.name,
                pc.tumor_reads.len(),
                pc.normal_reads.len(),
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
        }

        prep_handle.join().expect("somatic prep thread panicked");
        Ok(())
    })?;

    vcf.finish()?;
    if is_bgzf {
        write_tbi_htsjdk_vcf(&stage_vcf, &stage_tbi)?;
        let tbi_path = PathBuf::from(format!("{}.tbi", cfg.out_vcf.display()));
        publish_vcf_pair(&stage_vcf, &cfg.out_vcf, Some((&stage_tbi, &tbi_path)))?;
    } else {
        publish_vcf_pair(&stage_vcf, &cfg.out_vcf, None)?;
    }

    let total_wall_s = t0.elapsed().as_secs_f64();
    eprintln!(
        "[bmb-ds] COMPLETE ({}, {}): PASS={somatic_pass} LowQual={somatic_lowqual} GERMLINE={germline} RefCall={ref_calls} NoCall={no_calls} ({total_sites} sites, {total_examples} examples) in {total_wall_s:.2} s (call={inference_wall_s:.2} s, {:.0} img/s) -> {}",
        cfg.preset.label(),
        backend_label,
        total_examples as f64 / inference_wall_s.max(0.01),
        cfg.out_vcf.display()
    );

    Ok(DeepSomaticReport {
        total_sites,
        total_examples,
        somatic_pass,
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
        assert!(filter_and_pack_bam_record(
            RecordView::new(&good).unwrap(),
            &mut cig_tmp,
            &mut out,
            None
        ));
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
                ),
                "flag 0x{bad_flag:x} must be filtered"
            );
        }

        // Low MQ (< 5) rejected, MQ == 5 accepted
        let mq4 = make_raw_bam_record(100, 0, 4, cig.clone(), seq, q30.clone());
        assert!(!filter_and_pack_bam_record(
            RecordView::new(&mq4).unwrap(),
            &mut cig_tmp,
            &mut out,
            None
        ));
        let mq5 = make_raw_bam_record(100, 0x10, 5, cig.clone(), seq, q30.clone());
        assert!(filter_and_pack_bam_record(
            RecordView::new(&mq5).unwrap(),
            &mut cig_tmp,
            &mut out,
            None
        ));
        assert_eq!(out.reads.len(), 2);
        assert_eq!(out.reads[1].is_rev, 1);

        // Missing base qualities (all 0xFF) rejected
        let missing_q = make_raw_bam_record(100, 0, 60, cig, seq, vec![0xFFu8; seq.len()]);
        assert!(!filter_and_pack_bam_record(
            RecordView::new(&missing_q).unwrap(),
            &mut cig_tmp,
            &mut out,
            None
        ));

        // Empty sequence rejected
        let empty = make_raw_bam_record(100, 0, 60, vec![], b"", vec![]);
        assert!(!filter_and_pack_bam_record(
            RecordView::new(&empty).unwrap(),
            &mut cig_tmp,
            &mut out,
            None
        ));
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

        let (sites, examples) = discover_somatic_candidates(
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

        // Target BED filtering restricts candidates to [55, 70)
        let targets = [(55u32, 70u32)];
        let (t_sites, _) = discover_somatic_candidates(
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
    fn somatic_postprocessing_handles_ref_germline_somatic_and_multiallelic_trimming() {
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
        let mk_ex = |a1: usize, a2: i32, p: [f64; 3]| Example {
            site_idx: 0,
            a1,
            a2,
            is_snp_only: true,
            p,
            resolved_sm: false,
        };

        // 1. SOMATIC PASS (`best == 2`, QUAL >= 1.0)
        let c_som = postprocess_somatic_site(&site1, &[mk_ex(0, -1, [0.001, 0.009, 0.990])], 1.0);
        assert_eq!(c_som.gt, "1/1");
        assert_eq!(c_som.filter, "PASS");
        assert!((c_som.qual - 30.0).abs() < 0.1);
        assert_eq!(c_som.gq, 20);
        let mut pl = String::new();
        write_pl(&mut pl, &c_som.gprobs);
        assert_eq!(pl, "30,20,0");

        // 2. GERMLINE (`best == 1` -> GT rewritten to 0/0, FILTER = GERMLINE)
        let c_germ = postprocess_somatic_site(&site1, &[mk_ex(0, -1, [0.001, 0.998, 0.001])], 1.0);
        assert_eq!(c_germ.gt, "0/0");
        assert_eq!(c_germ.filter, "GERMLINE");
        assert_eq!(c_germ.gq, 27);

        // 3. REF high-GQ (`best == 0`, GQ >= 20 -> 0/0 + RefCall)
        let c_ref = postprocess_somatic_site(&site1, &[mk_ex(0, -1, [0.995, 0.003, 0.002])], 1.0);
        assert_eq!(c_ref.gt, "0/0");
        assert_eq!(c_ref.filter, "RefCall");
        assert_eq!(c_ref.gq, 23);

        // 4. REF low-GQ (`best == 0`, GQ < 20 -> ./. + NoCall, matching postprocess_variants.py)
        let c_low_ref = postprocess_somatic_site(&site1, &[mk_ex(0, -1, [0.60, 0.25, 0.15])], 1.0);
        assert_eq!(c_low_ref.gt, "./.");
        assert_eq!(c_low_ref.filter, "NoCall");

        // 5. SOMATIC LowQual (`best == 2`, QUAL < 1.0 -> 1/1 + LowQual)
        let c_lq = postprocess_somatic_site(&site1, &[mk_ex(0, -1, [0.85, 0.05, 0.10])], 1.0);
        assert_eq!(c_lq.filter, "NoCall"); // best == 0 here
        let c_lq2 = postprocess_somatic_site(&site1, &[mk_ex(0, -1, [0.40, 0.15, 0.45])], 5.0);
        assert_eq!(c_lq2.gt, "1/1");
        assert_eq!(c_lq2.filter, "LowQual");

        // 6. Multiallelic: alt0 is GERMLINE (C), alt1 is SOMATIC (T) -> trims uncalled/germline alt,
        //    emits somatic alt 'T' as allele 1 (`1/1`, `PASS`)!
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
        let exs_multi = [
            mk_ex(0, -1, [0.001, 0.998, 0.001]), // alt0 C = GERMLINE
            mk_ex(1, -1, [0.001, 0.001, 0.998]), // alt1 T = SOMATIC
            mk_ex(0, 1, [0.001, 0.001, 0.998]),  // pair (C, T) = SOMATIC
        ];
        let c_multi = postprocess_somatic_site(&site2, &exs_multi, 1.0);
        assert_eq!(c_multi.gt, "1/1");
        assert_eq!(c_multi.filter, "PASS");
        assert_eq!(c_multi.alt_alleles, vec![vec![b'T']]);
        assert_eq!(c_multi.alt_cnts, vec![10]);
        assert_eq!(c_multi.gprobs.len(), 3);

        // 7. Multiallelic where alt0 is REF (pruned by QUAL < 1.0) and alt1 is SOMATIC
        let exs_prune = [
            mk_ex(0, -1, [0.99, 0.005, 0.005]),  // alt0 C = REF (QUAL ~0.04 < 1.0 -> pruned)
            mk_ex(1, -1, [0.001, 0.009, 0.990]), // alt1 T = SOMATIC
            mk_ex(0, 1, [0.001, 0.009, 0.990]),
        ];
        let c_pruned = postprocess_somatic_site(&site2, &exs_prune, 1.0);
        assert_eq!(c_pruned.gt, "1/1");
        assert_eq!(c_pruned.filter, "PASS");
        assert_eq!(c_pruned.alt_alleles, vec![vec![b'T']]);
        assert_eq!(c_pruned.alt_cnts, vec![10]);
    }

    #[test]
    fn model_sha256_verification_covers_wgs_and_wes_presets() {
        for preset in [DeepSomaticPreset::Wgs, DeepSomaticPreset::Wes] {
            let spec = preset.model_spec();
            assert_eq!(spec.img_h, 200);
            assert_eq!(spec.img_w, 221);
            assert_eq!(spec.img_c, 7);
            assert_eq!(spec.n_classes, 3);
            assert_eq!(spec.sm_in_feats, 0);
            assert!(spec.validate(false).is_ok());

            let dir = std::env::temp_dir().join(format!(
                "bmb_ds_model_test_{}_{}",
                preset.label(),
                std::process::id()
            ));
            let _ = fs::remove_dir_all(&dir);
            fs::create_dir_all(&dir).unwrap();
            fs::write(dir.join(preset.inc_file()), b"bogus_inc_weights").unwrap();
            fs::write(dir.join(preset.sched_file()), b"bogus_schedule").unwrap();

            // Strict SHA-256 must reject mismatched bytes
            let err = DeepSomaticModelPaths::resolve_with_policy(preset, Some(&dir), false)
                .unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData);
            assert!(err.to_string().contains("SHA-256 mismatch"));

            // Custom override allows resolution, and snapshot enforces policy too
            let ok = DeepSomaticModelPaths::resolve_with_policy(preset, Some(&dir), true).unwrap();
            let snap_err =
                VerifiedSomaticModelSnapshot::create_with_policy(&ok, &dir, false).unwrap_err();
            assert_eq!(snap_err.kind(), io::ErrorKind::InvalidData);

            let snap = VerifiedSomaticModelSnapshot::create_with_policy(&ok, &dir, true).unwrap();
            let snap_dir = snap.dir.clone();
            assert!(snap.paths.inc_weights.exists());
            assert!(snap.paths.schedule.exists());
            drop(snap);
            assert!(!snap_dir.exists());

            let _ = fs::remove_dir_all(&dir);
        }

        // Verify WGS vs WES sort_by_alt_allele_support
        assert!(DeepSomaticPreset::Wgs.sort_by_alt_allele_support());
        assert!(!DeepSomaticPreset::Wes.sort_by_alt_allele_support());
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

        let (sites, _) = discover_somatic_candidates(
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
}
