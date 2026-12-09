//! `bmb-dv`: Clean-room GPU minimizer aligner + DeepVariant 1.10.0 germline caller
//! (`Small Model MLP` + `Blackwell FP8-E4M3 Inception-v3` CUDA Graph).
//!
//! Invoked via `bmb run --caller deepvariant` (science-gated native pipeline,
//! see `docs/adr/0001-two-gate-native-pipelines.md`). Keeps all `unsafe` inside
//! `bmb-mem` and `bmb-gpu`, loads external DeepVariant 1.10.0 model weights from
//! `--model-dir` (`$BMB_DV_MODEL_DIR` or `~/.cache/bmb/models/dv110/`), and writes
//! native BGZF `.vcf.gz` + `.vcf.gz.tbi` via `bmb-io`.

pub mod align;
pub mod call;
pub mod index;
pub mod prep;

use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

use bmb_gpu::dv::{DvEngine, dv_backend_label, dv_is_available};

use crate::align::{Pass1Stats, run_pass1_align};
use crate::call::{Pass2Stats, acquire_output_lock, run_pass2_call};
use crate::index::{MinimizerIndex, compute_fasta_sha256, default_cache_path};

pub const SM_WEIGHTS_FILE: &str = "small_model_wgs_1.10.0.bin";
pub const INC_WEIGHTS_FILE: &str = "dv110_inception_v3_folded.bin";
pub const SCHEDULE_FILE: &str = "dv110_schedule.txt";

#[derive(Debug, Clone)]
pub struct ModelPaths {
    pub sm_weights: PathBuf,
    pub inc_weights: PathBuf,
    pub schedule: PathBuf,
}

impl ModelPaths {
    /// Resolve DeepVariant 1.10.0 model files from `--model-dir`, `$BMB_DV_MODEL_DIR`,
    /// or `$HOME/.cache/bmb/models/dv110/`.
    pub fn resolve(model_dir: Option<&Path>) -> io::Result<Self> {
        let dir = if let Some(d) = model_dir {
            d.to_path_buf()
        } else if let Ok(env_d) = std::env::var("BMB_DV_MODEL_DIR") {
            PathBuf::from(env_d)
        } else if let Ok(home) = std::env::var("HOME") {
            PathBuf::from(home).join(".cache/bmb/models/dv110")
        } else {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                "cannot locate DeepVariant model directory; pass --model-dir or set BMB_DV_MODEL_DIR",
            ));
        };
        let sm_weights = dir.join(SM_WEIGHTS_FILE);
        let inc_weights = dir.join(INC_WEIGHTS_FILE);
        let schedule = dir.join(SCHEDULE_FILE);
        for (label, p) in [
            ("Small Model weights", &sm_weights),
            ("Inception-v3 weights", &inc_weights),
            ("Inception-v3 schedule", &schedule),
        ] {
            if !p.exists() {
                return Err(io::Error::new(
                    io::ErrorKind::NotFound,
                    format!(
                        "missing DeepVariant 1.10.0 {label}: {} (pass --model-dir or populate ~/.cache/bmb/models/dv110/)",
                        p.display()
                    ),
                ));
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
    pub spill_dir: PathBuf,
    pub keep_spill: bool,
    pub sample: String,
    pub threads: usize,
    pub batch_size: usize,
}

#[derive(Debug, Clone)]
pub struct DvRunReport {
    pub pass1: Pass1Stats,
    pub pass2: Pass2Stats,
    pub total_wall_s: f64,
}

/// Run the full end-to-end DeepVariant germline pipeline: FASTQs -> VCF/VCF.GZ + TBI.
pub fn run_germline_dv(cfg: &DvConfig) -> io::Result<DvRunReport> {
    if !dv_is_available() {
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "`--caller deepvariant` requires a CUDA (`--features cuda`, non-HIP) or Metal (`--features metal`) build",
        ));
    }

    let t0 = Instant::now();
    let models = ModelPaths::resolve(cfg.model_dir.as_deref())?;
    let out_lock = acquire_output_lock(&cfg.out_vcf)?;

    // 1. Fingerprint the reference FASTA and load or build the validated minimizer index.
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

    // 2. Pass 1: streaming GPU minimizer alignment -> per-contig packed spill.
    let pass1 = run_pass1_align(&index, &cfg.fastq1, &cfg.fastq2, &cfg.spill_dir)?;

    // Extract ASCII primary contig references (~0.5 s), then drop the 12 GB minimizer
    // index BEFORE Pass 2 so RAM stays well under 30 GiB on 30x WGS!
    let primary_refs = index.primary_ref_ascii();
    drop(index);

    // 3. Load DeepVariant 1.10.0 GPU inference engine (Small Model MLP + FP8 Inception-v3 Graph).
    let t_eng = Instant::now();
    let mut engine = DvEngine::load(
        &models.sm_weights,
        &models.inc_weights,
        &models.schedule,
        cfg.batch_size,
    )
    .map_err(|e| io::Error::other(format!("failed to initialize DeepVariant GPU engine: {e}")))?;
    eprintln!(
        "[bmb-dv] initialized DeepVariant 1.10.0 {} engine (batch={}) in {:.2} s",
        dv_backend_label(),
        cfg.batch_size,
        t_eng.elapsed().as_secs_f64()
    );

    // 4. Pass 2: overlapped per-contig prep || GPU calling -> VCF/VCF.GZ.
    let pass2 = run_pass2_call(
        &mut engine,
        &pass1.manifest,
        &primary_refs,
        &cfg.spill_dir,
        cfg.keep_spill,
        &cfg.out_vcf,
        &out_lock,
        &cfg.sample,
        cfg.threads,
    )?;

    if !cfg.keep_spill {
        let _ = fs::remove_dir_all(&cfg.spill_dir);
    }

    let total_wall_s = t0.elapsed().as_secs_f64();
    eprintln!(
        "[bmb-dv] TOTAL 30x/E2E WALL: {:.2} s (Pass 1: {:.2} s [GPU {:.1} s], Pass 2: {:.2} s [GPU {:.1} s]) -> {}",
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
