//! `bmb-dv`: Clean-room GPU minimizer aligner + DeepVariant 1.10.0 germline caller
//! (`Small Model MLP` + `CUDA FP8-E4M3` / `Metal FP16 MPSGraph` Inception-v3).
//!
//! Invoked via `bmb run --caller deepvariant` (science-gated native pipeline,
//! see `docs/adr/0001-two-gate-native-pipelines.md`). Keeps all `unsafe` inside
//! `bmb-mem` and `bmb-gpu`, loads external DeepVariant 1.10.0 model weights from
//! `--model-dir` (`$BMB_DV_MODEL_DIR` or `~/.cache/bmb/models/dv110/`), verifies
//! their SHA-256 digests against the pinned DeepVariant 1.10.0 WGS export, and
//! writes native BGZF `.vcf.gz` + `.vcf.gz.tbi` via `bmb-io`.

pub mod align;
pub mod bed;
pub mod call;
pub mod direct_phasing;
pub mod gvcf;
pub mod index;
pub mod longread;
pub mod prep;
pub mod somatic;

use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

use bmb_gpu::dv::{DV_IMG_C, DV_IMG_H, DV_IMG_W, DvEngine, DvModelSpec, dv_is_available};

use crate::align::{Pass1Stats, run_pass1_align};
use crate::bed::TargetBed;
use crate::call::{MultiallelicMode, Pass2Stats, acquire_output_lock, run_pass2_call};
use crate::index::{MinimizerIndex, compute_fasta_sha256, default_cache_path, digest_hex};

pub const SM_WEIGHTS_FILE: &str = "small_model_wgs_1.10.0.bin";
pub const INC_WEIGHTS_FILE: &str = "dv110_inception_v3_folded.bin";
pub const SCHEDULE_FILE: &str = "dv110_schedule.txt";

pub const WES_INC_WEIGHTS_FILE: &str = "dv110_wes_inception_v3_folded.bin";
pub const WES_SCHEDULE_FILE: &str = "dv110_wes_schedule.txt";

/// Pinned SHA-256 digests of the official Google DeepVariant 1.10.0 WGS export
/// produced by `scripts/export_dv110_models.py`.
pub const SM_WEIGHTS_SHA256: &str =
    "c96de283b97c82adde743f381dcabefb89825f2a64c288819a02681c030ba4ac";
pub const INC_WEIGHTS_SHA256: &str =
    "63d214ba2aa9a1e77c7253751c3f0bf8ead8916d111476286b0aaf81ff1108cb";
pub const SCHEDULE_SHA256: &str =
    "76ff67c2d213b2e89e548d1d4ce4e91848e8d83ab91a161a701343ba3039c2bc";

/// Pinned SHA-256 digests of the official Google DeepVariant 1.10.0 WES export
/// (`100x221x7`, 3 classes, no Small Model). The Inception-v3 schedule is
/// architecture-only and therefore identical across WGS and WES exports.
pub const WES_INC_WEIGHTS_SHA256: &str =
    "53d760203a7695b8fdc6af1c23ac2b3e09674dea6ea00ae35f60fb79d149fe1c";
pub const WES_SCHEDULE_SHA256: &str = SCHEDULE_SHA256;

/// Official DeepVariant 1.10.0 WES tensor geometry (`100x221x7`, 3 classes, no Small Model).
pub const fn wes_v110_spec() -> DvModelSpec {
    DvModelSpec {
        img_h: DV_IMG_H,
        img_w: DV_IMG_W,
        img_c: DV_IMG_C,
        n_classes: 3,
        sm_in_feats: 0,
        sm_hidden1: 0,
        sm_hidden2: 0,
    }
}

#[derive(Debug, Clone)]
pub struct ModelPaths {
    pub sm_weights: Option<PathBuf>,
    pub inc_weights: PathBuf,
    pub schedule: PathBuf,
}

impl ModelPaths {
    /// Resolve and validate DeepVariant 1.10.0 WGS model files from `--model-dir`,
    /// `$BMB_DV_MODEL_DIR`, or `$HOME/.cache/bmb/models/dv110/`.
    ///
    /// Verifies each file's SHA-256 against the pinned DeepVariant 1.10.0 WGS
    /// export unless `BMB_DV_ALLOW_CUSTOM_MODELS=1` is explicitly set.
    pub fn resolve(model_dir: Option<&Path>) -> io::Result<Self> {
        Self::resolve_for_mode(model_dir, false)
    }

    /// Resolve and validate DeepVariant 1.10.0 WGS (`wes == false`) or WES (`wes == true`)
    /// model files from `--model-dir`, `$BMB_DV_MODEL_DIR`, or
    /// `$HOME/.cache/bmb/models/{dv110,dv110_wes}/`.
    pub fn resolve_for_mode(model_dir: Option<&Path>, wes: bool) -> io::Result<Self> {
        let allow_custom = std::env::var("BMB_DV_ALLOW_CUSTOM_MODELS")
            .map(|v| v == "1" || v.eq_ignore_ascii_case("true"))
            .unwrap_or(false);
        Self::resolve_with_policy(model_dir, wes, allow_custom)
    }

    fn resolve_with_policy(
        model_dir: Option<&Path>,
        wes: bool,
        allow_custom: bool,
    ) -> io::Result<Self> {
        let dir = if let Some(d) = model_dir {
            d.to_path_buf()
        } else if let Ok(env_d) = std::env::var("BMB_DV_MODEL_DIR") {
            PathBuf::from(env_d)
        } else if let Ok(home) = std::env::var("HOME") {
            let subdir = if wes {
                ".cache/bmb/models/dv110_wes"
            } else {
                ".cache/bmb/models/dv110"
            };
            PathBuf::from(home).join(subdir)
        } else {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                "cannot locate DeepVariant model directory; pass --model-dir or set BMB_DV_MODEL_DIR (see scripts/export_dv110_models.py)",
            ));
        };
        let (sm_weights, inc_weights, schedule, checks) = if wes {
            let inc = dir.join(WES_INC_WEIGHTS_FILE);
            let sched = dir.join(WES_SCHEDULE_FILE);
            let checks = vec![
                ("WES Inception-v3 weights", inc.clone(), WES_INC_WEIGHTS_SHA256),
                ("WES Inception-v3 schedule", sched.clone(), WES_SCHEDULE_SHA256),
            ];
            (None, inc, sched, checks)
        } else {
            let sm = dir.join(SM_WEIGHTS_FILE);
            let inc = dir.join(INC_WEIGHTS_FILE);
            let sched = dir.join(SCHEDULE_FILE);
            let checks = vec![
                ("Small Model weights", sm.clone(), SM_WEIGHTS_SHA256),
                ("Inception-v3 weights", inc.clone(), INC_WEIGHTS_SHA256),
                ("Inception-v3 schedule", sched.clone(), SCHEDULE_SHA256),
            ];
            (Some(sm), inc, sched, checks)
        };
        for (label, p, expected_sha) in &checks {
            if !p.exists() {
                return Err(io::Error::new(
                    io::ErrorKind::NotFound,
                    format!(
                        "missing DeepVariant 1.10.0 {label}: {} (run scripts/export_dv110_models.py or pass --model-dir)",
                        p.display()
                    ),
                ));
            }
            if !allow_custom {
                let actual = digest_hex(&compute_fasta_sha256(p)?);
                if actual != *expected_sha {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "DeepVariant 1.10.0 {label} SHA-256 mismatch for {}: got {actual}, expected {expected_sha} (re-run scripts/export_dv110_models.py or set BMB_DV_ALLOW_CUSTOM_MODELS=1)",
                            p.display()
                        ),
                    ));
                }
            }
        }
        Ok(Self {
            sm_weights,
            inc_weights,
            schedule,
        })
    }
}

#[derive(Debug, Clone)]
pub struct DvConfig {
    pub fastq1: Vec<PathBuf>,
    pub fastq2: Vec<PathBuf>,
    pub ref_fasta: PathBuf,
    pub index_cache: Option<PathBuf>,
    pub model_dir: Option<PathBuf>,
    pub out_vcf: PathBuf,
    pub out_gvcf: Option<PathBuf>,
    pub targets: Option<PathBuf>,
    pub wes: bool,
    pub spill_dir: PathBuf,
    pub keep_spill: bool,
    pub sample: String,
    pub threads: usize,
    pub batch_size: usize,
    /// Opt-in homopolymer filter for PCR-amplified WGS.
    pub pcr_filter: bool,
}

#[derive(Debug, Clone)]
pub struct DvRunReport {
    pub pass1: Pass1Stats,
    pub pass2: Pass2Stats,
    pub total_wall_s: f64,
}

/// Verified snapshot of DeepVariant 1.10.0 model bytes materialized inside the
/// run-private spill directory so `DvEngine::load` always opens the exact bytes
/// whose SHA-256 digests were verified (immune to concurrent model replacement).
#[derive(Debug)]
struct VerifiedModelSnapshot {
    dir: PathBuf,
    paths: ModelPaths,
}

impl VerifiedModelSnapshot {
    fn create(models: &ModelPaths, spill_dir: &Path, wes: bool) -> io::Result<Self> {
        let allow_custom = std::env::var("BMB_DV_ALLOW_CUSTOM_MODELS")
            .map(|v| v == "1" || v.eq_ignore_ascii_case("true"))
            .unwrap_or(false);
        Self::create_with_policy(models, spill_dir, wes, allow_custom)
    }

    fn create_with_policy(
        models: &ModelPaths,
        spill_dir: &Path,
        wes: bool,
        allow_custom: bool,
    ) -> io::Result<Self> {
        use std::sync::atomic::{AtomicU64, Ordering};
        static NEXT_SEQ: AtomicU64 = AtomicU64::new(0);

        if wes && models.sm_weights.is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "DeepVariant WES model snapshot must not include Small Model weights",
            ));
        }
        if !wes && models.sm_weights.is_none() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "DeepVariant WGS model snapshot requires Small Model weights",
            ));
        }

        fs::create_dir_all(spill_dir)?;
        let dir = loop {
            let seq = NEXT_SEQ.fetch_add(1, Ordering::Relaxed);
            let candidate = spill_dir.join(format!(
                ".verified_models.{}.{seq}",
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
        let stage_one = |label: &str, src: &Path, name: &str, expected_sha: &str| -> io::Result<PathBuf> {
            let bytes = fs::read(src)?;
            if !allow_custom {
                let actual = digest_hex(&crate::index::sha256_bytes(&bytes));
                if actual != expected_sha {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "DeepVariant 1.10.0 {label} SHA-256 mismatch for {}: got {actual}, expected {expected_sha} (re-run scripts/export_dv110_models.py or set BMB_DV_ALLOW_CUSTOM_MODELS=1)",
                            src.display()
                        ),
                    ));
                }
            }
            let dst = dir.join(name);
            fs::write(&dst, &bytes)?;
            Ok(dst)
        };
        let res = (|| -> io::Result<ModelPaths> {
            let sm_weights = match &models.sm_weights {
                Some(sm) => Some(stage_one(
                    "Small Model weights",
                    sm,
                    SM_WEIGHTS_FILE,
                    SM_WEIGHTS_SHA256,
                )?),
                None => None,
            };
            let (inc_label, inc_name, inc_sha, sched_label, sched_name, sched_sha) = if wes {
                (
                    "WES Inception-v3 weights",
                    WES_INC_WEIGHTS_FILE,
                    WES_INC_WEIGHTS_SHA256,
                    "WES Inception-v3 schedule",
                    WES_SCHEDULE_FILE,
                    WES_SCHEDULE_SHA256,
                )
            } else {
                (
                    "Inception-v3 weights",
                    INC_WEIGHTS_FILE,
                    INC_WEIGHTS_SHA256,
                    "Inception-v3 schedule",
                    SCHEDULE_FILE,
                    SCHEDULE_SHA256,
                )
            };
            Ok(ModelPaths {
                sm_weights,
                inc_weights: stage_one(inc_label, &models.inc_weights, inc_name, inc_sha)?,
                schedule: stage_one(sched_label, &models.schedule, sched_name, sched_sha)?,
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

impl Drop for VerifiedModelSnapshot {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

fn normalize_lexical(path: &Path) -> PathBuf {
    use std::path::Component;
    let mut out = PathBuf::new();
    for comp in path.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                if !out.pop() {
                    out.push(comp.as_os_str());
                }
            }
            other => out.push(other.as_os_str()),
        }
    }
    out
}

pub(crate) fn paths_refer_to_same_file(a: &Path, b: &Path) -> bool {
    if a == b || normalize_lexical(a) == normalize_lexical(b) {
        return true;
    }
    if let (Ok(ca), Ok(cb)) = (fs::canonicalize(a), fs::canonicalize(b))
        && ca == cb
    {
        return true;
    }
    if let (Some(fa), Some(fb)) = (a.file_name(), b.file_name())
        && fa == fb
    {
        let pa = a.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or_else(|| Path::new("."));
        let pb = b.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or_else(|| Path::new("."));
        if let (Ok(ca), Ok(cb)) = (fs::canonicalize(pa), fs::canonicalize(pb))
            && ca == cb
        {
            return true;
        }
    }
    false
}

fn check_backend() -> io::Result<()> {
    if !dv_is_available() {
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "`--caller deepvariant` requires a CUDA (`--features cuda`, non-HIP) or Metal (`--features metal`) build",
        ));
    }
    Ok(())
}

/// Run the full end-to-end DeepVariant germline pipeline: FASTQs -> VCF/VCF.GZ + TBI
/// (and optional gVCF `.g.vcf.gz` + `.tbi`).
pub fn run_germline_dv(cfg: &DvConfig) -> io::Result<DvRunReport> {
    check_backend()?;
    let models = ModelPaths::resolve_for_mode(cfg.model_dir.as_deref(), cfg.wes)?;
    run_germline_dv_with_models(cfg, models, |_, _| {})
}

/// Run with a preflight-resolved model set. The verified snapshot still
/// checks the exact bytes the engine opens.
pub fn run_germline_dv_with_models(
    cfg: &DvConfig,
    models: ModelPaths,
    mut stage: impl FnMut(&'static str, Option<std::time::Duration>),
) -> io::Result<DvRunReport> {
    check_backend()?;
    let t0 = Instant::now();
    stage("output-setup", None);
    let target_bed = cfg
        .targets
        .as_deref()
        .map(TargetBed::from_file)
        .transpose()?;
    if let Some(gvcf_path) = cfg.out_gvcf.as_deref() {
        let vcf_tbi = PathBuf::from(format!("{}.tbi", cfg.out_vcf.display()));
        let gvcf_tbi = PathBuf::from(format!("{}.tbi", gvcf_path.display()));
        if paths_refer_to_same_file(&cfg.out_vcf, gvcf_path)
            || paths_refer_to_same_file(&cfg.out_vcf, &gvcf_tbi)
            || paths_refer_to_same_file(gvcf_path, &vcf_tbi)
            || paths_refer_to_same_file(&vcf_tbi, &gvcf_tbi)
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "out_gvcf and out_vcf (and their .tbi indexes) must be distinct paths",
            ));
        }
    }
    let out_lock = acquire_output_lock(&cfg.out_vcf)?;
    let _gvcf_lock = cfg
        .out_gvcf
        .as_deref()
        .map(acquire_output_lock)
        .transpose()?;

    // 1. Fingerprint the reference FASTA and load or build the validated minimizer index.
    stage("minimizer-index", None);
    let t_hash = Instant::now();
    let ref_digest = compute_fasta_sha256(&cfg.ref_fasta)?;
    eprintln!(
        "[bmb-dv] verified reference {} (sha256={}...) in {:.2} s",
        cfg.ref_fasta.display(),
        crate::index::digest_prefix_hex(&ref_digest),
        t_hash.elapsed().as_secs_f64()
    );

    let (cache_path, explicit_cache) = match &cfg.index_cache {
        Some(p) => (p.clone(), true),
        None => (default_cache_path(&ref_digest)?, false),
    };
    let index = if cache_path.exists() {
        match MinimizerIndex::load_cache(&cache_path, Some(&ref_digest)) {
            Ok(idx) => Arc::new(idx),
            Err(e) if !explicit_cache => {
                eprintln!(
                    "[bmb-dv] rebuilding stale/invalid default cache {} ({e})",
                    cache_path.display()
                );
                Arc::new(MinimizerIndex::build_from_fasta_with_bits(
                    &cfg.ref_fasta,
                    Some(&cache_path),
                    crate::index::HT_BITS,
                    Some(ref_digest),
                )?)
            }
            Err(e) => return Err(e),
        }
    } else {
        eprintln!(
            "[bmb-dv] building minimizer index from {} -> {}",
            cfg.ref_fasta.display(),
            cache_path.display()
        );
        Arc::new(MinimizerIndex::build_from_fasta_with_bits(
            &cfg.ref_fasta,
            Some(&cache_path),
            crate::index::HT_BITS,
            Some(ref_digest),
        )?)
    };

    stage("minimizer-index", Some(t_hash.elapsed()));
    stage("alignment", None);
    // 2. Pass 1: streaming GPU minimizer alignment -> per-contig packed spill.
    //    Discrete-GPU VRAM staging is scoped to `DvAlignSession` inside Pass 1 and
    //    released automatically before Pass 2 begins.
    let pass1 = run_pass1_align(&index, &cfg.fastq1, &cfg.fastq2, &cfg.spill_dir)?;

    stage("alignment", Some(std::time::Duration::from_secs_f64(pass1.wall_s)));
    // Extract ASCII primary contig references (~0.5 s), then drop the ~12 GiB minimizer
    // index BEFORE Pass 2 to keep Pass 2 peak RSS under ~38 GiB on 30x WGS.
    let primary_refs = index.primary_ref_ascii();
    drop(index);

    // 3. Verify and snapshot DeepVariant 1.10.0 model bytes into a run-private
    //    directory so DvEngine::load_with_spec opens the exact SHA-256-verified bytes.
    stage("model-initialization", None);
    let t_eng = Instant::now();
    let verified_models = VerifiedModelSnapshot::create(&models, &cfg.spill_dir, cfg.wes)?;
    let spec = if cfg.wes {
        wes_v110_spec()
    } else {
        DvModelSpec::wgs_v110()
    };
    let mut engine = DvEngine::load_with_spec(
        verified_models.paths.sm_weights.as_deref(),
        &verified_models.paths.inc_weights,
        &verified_models.paths.schedule,
        spec,
        cfg.batch_size,
    )
    .map_err(|e| io::Error::other(format!("failed to initialize DeepVariant GPU engine: {e}")))?;
    drop(verified_models);
    eprintln!(
        "[bmb-dv] initialized DeepVariant 1.10.0 {} {} engine (batch={}) in {:.2} s",
        if cfg.wes { "WES" } else { "WGS" },
        engine.backend_label(),
        engine.batch_size(),
        t_eng.elapsed().as_secs_f64()
    );

    stage("model-initialization", Some(t_eng.elapsed()));
    stage("calling", None);
    // 4. Pass 2: overlapped per-contig prep || GPU calling -> VCF/VCF.GZ (+ optional gVCF).
    let multiallelic_mode = if cfg.wes {
        MultiallelicMode::Min
    } else {
        MultiallelicMode::Product
    };
    let pass2 = run_pass2_call(
        &mut engine,
        &pass1.manifest,
        &primary_refs,
        &cfg.spill_dir,
        cfg.keep_spill,
        &cfg.out_vcf,
        cfg.out_gvcf.as_deref(),
        &out_lock,
        &cfg.sample,
        cfg.threads,
        cfg.pcr_filter,
        target_bed.as_ref(),
        multiallelic_mode,
    )?;

    stage("calling", Some(std::time::Duration::from_secs_f64(pass2.wall_s)));
    if !cfg.keep_spill {
        let _ = fs::remove_dir_all(&cfg.spill_dir);
    }

    let total_wall_s = t0.elapsed().as_secs_f64();
    eprintln!(
        "[bmb-dv] TOTAL 30x/E2E WALL: {:.2} s (Pass 1: {:.2} s [GPU {:.1} s], Pass 2: {:.2} s [consumer {:.1} s]) -> {}",
        total_wall_s,
        pass1.wall_s,
        pass1.gpu_busy_s,
        pass2.wall_s,
        pass2.gpu_busy_s,
        cfg.out_vcf.display()
    );

    Ok(DvRunReport {
        pass1,
        pass2,
        total_wall_s,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn model_paths_rejects_mismatched_sha256_unless_custom_allowed() {
        let dir = std::env::temp_dir().join(format!("bmb_dv_model_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        // Same-sized bogus Small Model weights plus dummy Inception/schedule files
        fs::write(dir.join(SM_WEIGHTS_FILE), vec![0u8; 2_475_012]).unwrap();
        fs::write(dir.join(INC_WEIGHTS_FILE), b"DV11dummy").unwrap();
        fs::write(dir.join(SCHEDULE_FILE), b"CONV 1 0 0 2 2 0\n").unwrap();

        let err = ModelPaths::resolve_with_policy(Some(&dir), false, false).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("SHA-256 mismatch"));

        let ok = ModelPaths::resolve_with_policy(Some(&dir), false, true).unwrap();
        assert_eq!(ok.sm_weights.as_deref(), Some(dir.join(SM_WEIGHTS_FILE).as_path()));

        // VerifiedModelSnapshot also enforces SHA-256 on the exact bytes loaded
        let spill = dir.join("spill");
        let err = VerifiedModelSnapshot::create_with_policy(&ok, &spill, false, false).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        let snap = VerifiedModelSnapshot::create_with_policy(&ok, &spill, false, true).unwrap();
        let snap_dir = snap.dir.clone();
        assert!(snap.paths.sm_weights.as_ref().unwrap().exists());
        drop(snap);
        assert!(!snap_dir.exists());
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn wes_model_paths_resolve_without_small_model_and_verify_sha256() {
        let dir =
            std::env::temp_dir().join(format!("bmb_dv_wes_model_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join(WES_INC_WEIGHTS_FILE), b"DV11wes_dummy").unwrap();
        fs::write(dir.join(WES_SCHEDULE_FILE), b"CONV 1 0 0 2 2 0\n").unwrap();

        let err = ModelPaths::resolve_with_policy(Some(&dir), true, false).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("SHA-256 mismatch"));

        let ok = ModelPaths::resolve_with_policy(Some(&dir), true, true).unwrap();
        assert!(ok.sm_weights.is_none());
        assert_eq!(ok.inc_weights, dir.join(WES_INC_WEIGHTS_FILE));
        assert_eq!(ok.schedule, dir.join(WES_SCHEDULE_FILE));

        // Passing WES models into WGS snapshot fails cleanly
        let spill = dir.join("spill");
        let err = VerifiedModelSnapshot::create_with_policy(&ok, &spill, false, true).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

        // WES snapshot succeeds with allow_custom and stages only Inception + schedule
        let snap = VerifiedModelSnapshot::create_with_policy(&ok, &spill, true, true).unwrap();
        let snap_dir = snap.dir.clone();
        assert!(snap.paths.sm_weights.is_none());
        assert!(snap.paths.inc_weights.exists());
        assert!(snap.paths.schedule.exists());
        drop(snap);
        assert!(!snap_dir.exists());

        // Spec sanity check
        let spec = wes_v110_spec();
        assert!(!spec.has_small_model());
        assert!(spec.validate(false).is_ok());
        assert!(spec.validate(true).is_err());

        let _ = fs::remove_dir_all(&dir);
    }
}
