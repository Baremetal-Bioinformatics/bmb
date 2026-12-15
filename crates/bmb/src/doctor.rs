//! `bmb doctor`: probe host hardware, check binary exactness, select a
//! declarative `bmb-profile/1` hardware profile, and emit a human-readable
//! Hardware Fit Card or a SHA-256-sealed `bmb-doctor/2` JSON report.

use std::path::Path;
use std::process::ExitCode;
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use clap::Args;
use bmb_mem::HostBuf;

use crate::evidence;
use crate::verify::{
    self,
    descriptor::{Descriptor, SAREK_GERMLINE},
    host::{self, Host},
    report::{self, Json},
};

pub const DOCTOR_SCHEMA: &str = "bmb-doctor/2";
pub const PROFILE_FORMAT: &str = "bmb-profile/1";

const BUILTIN_PROFILE_TEXTS: &[(&str, &str)] = &[
    (
        "apple-metal-compact",
        include_str!("../profiles/apple-metal-compact.tsv"),
    ),
    // Ultra before workstation: selection takes the first match, and both have no memory cap.
    (
        "apple-metal-ultra",
        include_str!("../profiles/apple-metal-ultra.tsv"),
    ),
    (
        "apple-metal-workstation",
        include_str!("../profiles/apple-metal-workstation.tsv"),
    ),
    (
        "nvidia-spark-gb10",
        include_str!("../profiles/nvidia-spark-gb10.tsv"),
    ),
    (
        "nvidia-discrete-cuda",
        include_str!("../profiles/nvidia-discrete-cuda.tsv"),
    ),
    (
        "amd-hip-igpu",
        include_str!("../profiles/amd-hip-igpu.tsv"),
    ),
    (
        "cpu-workstation",
        include_str!("../profiles/cpu-workstation.tsv"),
    ),
];

#[derive(Args)]
pub struct DoctorArgs {
    /// Emit a deterministic, SHA-256-sealed JSON report (`bmb-doctor/2`).
    #[arg(long)]
    pub json: bool,
    /// List all built-in hardware profiles and exit.
    #[arg(long)]
    pub list_profiles: bool,
    /// Inspect a specific built-in profile id or path to a `bmb-profile/1` TSV file.
    #[arg(long)]
    pub profile: Option<String>,
    /// Skip the in-place memory/GPU bandwidth micro-check.
    #[arg(long)]
    pub no_bench: bool,
    /// Buffer size in MiB for the memory/GPU micro-check.
    #[arg(long, default_value_t = 256)]
    pub bench_mib: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FitEntry {
    pub tier: String,
    pub rating: String,
    pub note: String,
    pub peak_rss_bytes: Option<u64>,
    pub timing: Option<FitTiming>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FitTiming {
    pub seconds: u64,
    pub machine: String,
    pub input: String,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HardwareProfile {
    pub id: String,
    pub title: String,
    pub backend: String,
    pub match_arch: String,
    pub min_memory_gib: u64,
    pub max_memory_gib: u64,
    pub status: String,
    pub env: Vec<(String, String)>,
    pub flags: Vec<(String, String)>,
    pub fit: Vec<FitEntry>,
    pub evidence: Option<String>,
    pub sha256: String,
}

impl HardwareProfile {
    pub fn fit_for(&self, tier: &str) -> Option<&FitEntry> {
        self.fit.iter().find(|fit| fit.tier == tier)
    }

    pub fn parse(text: &str) -> Result<Self, String> {
        let mut format = None;
        let mut id = None;
        let mut title = None;
        let mut backend = None;
        let mut match_arch = None;
        let mut min_memory_gib = 0u64;
        let mut max_memory_gib = 0u64;
        let mut status = None;
        let mut env = Vec::new();
        let mut flags = Vec::new();
        let mut fit = Vec::new();
        let mut evidence = None;

        for (lineno, raw) in text.lines().enumerate() {
            let line = raw.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            let err = |msg: &str| format!("line {}: {msg}", lineno + 1);
            match cols[0] {
                "format" => {
                    if cols.len() != 2 {
                        return Err(err("expected `format\\t<value>`"));
                    }
                    format = Some(cols[1].to_owned());
                }
                "id" => {
                    if cols.len() != 2 {
                        return Err(err("expected `id\\t<value>`"));
                    }
                    id = Some(cols[1].to_owned());
                }
                "title" => {
                    if cols.len() != 2 {
                        return Err(err("expected `title\\t<value>`"));
                    }
                    title = Some(cols[1].to_owned());
                }
                "backend" => {
                    if cols.len() != 2 {
                        return Err(err("expected `backend\\t<metal|cuda|hip|none>`"));
                    }
                    backend = Some(cols[1].to_owned());
                }
                "match_arch" => {
                    if cols.len() != 2 {
                        return Err(err("expected `match_arch\\t<arch|any>`"));
                    }
                    match_arch = Some(cols[1].to_owned());
                }
                "min_memory_gib" => {
                    if cols.len() != 2 {
                        return Err(err("expected `min_memory_gib\\t<u64>`"));
                    }
                    min_memory_gib = cols[1]
                        .parse()
                        .map_err(|_| err("min_memory_gib must be an integer"))?;
                }
                "max_memory_gib" => {
                    if cols.len() != 2 {
                        return Err(err("expected `max_memory_gib\\t<u64>`"));
                    }
                    max_memory_gib = cols[1]
                        .parse()
                        .map_err(|_| err("max_memory_gib must be an integer"))?;
                }
                "status" => {
                    if cols.len() != 2 {
                        return Err(err("expected `status\\t<verified|experimental>`"));
                    }
                    status = Some(cols[1].to_owned());
                }
                "env" => {
                    if cols.len() != 3 {
                        return Err(err("expected `env\\t<KEY>\\t<VALUE>`"));
                    }
                    env.push((cols[1].to_owned(), cols[2].to_owned()));
                }
                "flag" => {
                    if cols.len() != 3 {
                        return Err(err("expected `flag\\t<FLAG>\\t<VALUE>`"));
                    }
                    flags.push((cols[1].to_owned(), cols[2].to_owned()));
                }
                "fit" => {
                    if !matches!(cols.len(), 4 | 5 | 8) {
                        return Err(err("expected fit, tier, rating, note, optional peak RSS bytes, and optional seconds, machine and input"));
                    }
                    let peak_rss_bytes = cols.get(4).filter(|v| !v.is_empty())
                        .map(|v| v.parse::<u64>()).transpose()
                        .map_err(|_| err("fit peak RSS must be an integer in bytes"))?;
                    let timing = if cols.len() == 8 {
                        let seconds = cols[5].parse::<u64>()
                            .map_err(|_| err("fit time must be an integer in seconds"))?;
                        Some(FitTiming { seconds, machine: cols[6].into(), input: cols[7].into() })
                    } else {
                        None
                    };
                    fit.push(FitEntry {
                        tier: cols[1].to_owned(),
                        rating: cols[2].to_owned(),
                        note: cols[3].to_owned(),
                        peak_rss_bytes,
                        timing,
                    });
                }
                "evidence" => {
                    if cols.len() != 2 {
                        return Err(err("expected `evidence\\t<path>`"));
                    }
                    evidence = Some(cols[1].to_owned());
                }
                other => return Err(err(&format!("unknown key `{other}`"))),
            }
        }

        if format.as_deref() != Some(PROFILE_FORMAT) {
            return Err(format!(
                "unsupported profile format: expected `{PROFILE_FORMAT}`, got {:?}",
                format
            ));
        }

        Ok(Self {
            id: id.ok_or("missing `id`")?,
            title: title.ok_or("missing `title`")?,
            backend: backend.ok_or("missing `backend`")?,
            match_arch: match_arch.ok_or("missing `match_arch`")?,
            min_memory_gib,
            max_memory_gib,
            status: status.ok_or("missing `status`")?,
            env,
            flags,
            fit,
            evidence,
            sha256: verify::sha256_hex(text.as_bytes()),
        })
    }

    pub fn matches(&self, host: &Host) -> bool {
        if self.backend != host.gpu_backend {
            return false;
        }
        if self.match_arch != "any" && self.match_arch != host.arch {
            return false;
        }
        if host.memory_gib < self.min_memory_gib {
            return false;
        }
        if self.max_memory_gib > 0 && host.memory_gib > self.max_memory_gib {
            return false;
        }
        true
    }

    pub fn flag_value(&self, flag: &str) -> Option<&str> {
        self.flags
            .iter()
            .find(|(k, _)| k == flag)
            .map(|(_, v)| v.as_str())
    }
}

pub fn resolve_profile(spec: &str, host: &Host) -> Result<HardwareProfile, String> {
    let builtins = builtin_profiles();
    if spec == "auto" {
        select_profile(host, &builtins)
            .cloned()
            .ok_or_else(|| "no hardware profile available".to_owned())
    } else {
        load_profile(spec, &builtins)
    }
}

pub fn builtin_profiles() -> Vec<HardwareProfile> {
    BUILTIN_PROFILE_TEXTS
        .iter()
        .map(|(name, text)| {
            HardwareProfile::parse(text)
                .unwrap_or_else(|e| panic!("invalid built-in profile `{name}`: {e}"))
        })
        .collect()
}

pub fn select_profile<'a>(
    host: &Host,
    profiles: &'a [HardwareProfile],
) -> Option<&'a HardwareProfile> {
    // Discrete CUDA GPUs without hardware-unified pageable host access use the discrete
    // VRAM profile (Track 2 DeepVariant stages index+scratch in VRAM; Track 1 stays on CPU).
    if host.gpu_backend == "cuda" && host.gpu_pageable_memory == Some(false) {
        return profiles
            .iter()
            .find(|p| p.id == "nvidia-discrete-cuda" && p.matches(host))
            .or_else(|| profiles.iter().find(|p| p.id == "cpu-workstation"));
    }
    // Prefer an exact backend + arch + memory match (excluding discrete-only CUDA on unified hosts);
    // otherwise fall back to backend match or CPU profile.
    profiles
        .iter()
        .find(|p| p.id != "nvidia-discrete-cuda" && p.matches(host))
        .or_else(|| {
            profiles
                .iter()
                .find(|p| p.id != "nvidia-discrete-cuda" && p.backend == host.gpu_backend)
        })
        .or_else(|| profiles.iter().find(|p| p.id == "cpu-workstation"))
}

fn load_profile(spec: &str, builtins: &[HardwareProfile]) -> Result<HardwareProfile, String> {
    if let Some(p) = builtins.iter().find(|p| p.id == spec) {
        return Ok(p.clone());
    }
    let path = Path::new(spec);
    if path.exists() {
        let text = std::fs::read_to_string(path)
            .map_err(|e| format!("reading profile `{spec}`: {e}"))?;
        return HardwareProfile::parse(&text)
            .map_err(|e| format!("parsing profile `{spec}`: {e}"));
    }
    let ids: Vec<&str> = builtins.iter().map(|p| p.id.as_str()).collect();
    Err(format!(
        "unknown profile `{spec}` (built-in ids: {}; or pass a .tsv path)",
        ids.join(", ")
    ))
}

#[derive(Debug, Clone)]
struct BenchResult {
    mib: usize,
    cpu_sum_gib_s: f64,
    huge_page_mib: Option<usize>,
    gpu_sum_gib_s: Option<f64>,
    gpu_kernel_ms: Option<f64>,
    gpu_error: Option<String>,
    gpu_discrete_skipped: bool,
}

fn run_micro_bench(mib: usize) -> Result<BenchResult, String> {
    let mib = mib.max(16);
    let mut buf = HostBuf::new(mib << 20).map_err(|e| format!("HostBuf allocation failed: {e}"))?;
    for (i, w) in buf.as_u64s_mut().iter_mut().enumerate() {
        *w = i as u64;
    }
    let n = buf.as_u64s().len() as u64;
    let gib = buf.len() as f64 / (1u64 << 30) as f64;
    let huge_page_mib = buf.huge_page_bytes().map(|b| b >> 20);

    let t = Instant::now();
    let cpu: u64 = buf.as_u64s().iter().copied().fold(0u64, u64::wrapping_add);
    let cpu_s = t.elapsed().as_secs_f64().max(1e-9);
    let cpu_sum_gib_s = gib / cpu_s;

    let mut gpu_sum_gib_s = None;
    let mut gpu_kernel_ms = None;
    let mut gpu_error = None;
    let mut gpu_discrete_skipped = false;

    if let Ok(info) = bmb_gpu::device_info(0) {
        if !info.pageable_memory_access {
            // Discrete PCIe GPU: do not dereference pageable HostBuf directly (avoids CUDA error 700).
            gpu_discrete_skipped = true;
        } else {
            let mut best_ms = f32::MAX;
            for _ in 0..3 {
                match bmb_gpu::sum_u64_in_place(buf.as_u64s()) {
                    Ok((sum, ms)) => {
                        if sum != cpu || sum != n.wrapping_mul(n.wrapping_sub(1)) / 2 {
                            return Err(format!("GPU sum mismatch: gpu={sum}, cpu={cpu}"));
                        }
                        best_ms = best_ms.min(ms);
                    }
                    Err(e) => {
                        gpu_error = Some(e.to_string());
                        break;
                    }
                }
            }
            if best_ms < f32::MAX && best_ms > 0.0 {
                gpu_kernel_ms = Some(best_ms as f64);
                gpu_sum_gib_s = Some(gib / (best_ms as f64 / 1e3));
            }
        }
    }

    Ok(BenchResult {
        mib,
        cpu_sum_gib_s,
        huge_page_mib,
        gpu_sum_gib_s,
        gpu_kernel_ms,
        gpu_error,
        gpu_discrete_skipped,
    })
}

fn micro_bench_json(b: &BenchResult) -> Json {
    Json::obj(vec![
        ("mib", Json::Int(b.mib as i64)),
        ("cpu_sum_gib_s", Json::Num(b.cpu_sum_gib_s)),
        (
            "huge_page_mib",
            b.huge_page_mib
                .map_or(Json::Null, |m| Json::Int(m as i64)),
        ),
        (
            "gpu_sum_gib_s",
            b.gpu_sum_gib_s.map_or(Json::Null, Json::Num),
        ),
        (
            "gpu_kernel_ms",
            b.gpu_kernel_ms.map_or(Json::Null, Json::Num),
        ),
        (
            "gpu_skip_reason",
            Json::opt_str(
                b.gpu_discrete_skipped
                    .then_some("discrete_cuda_vram_staging"),
            ),
        ),
        ("gpu_error", Json::opt_str(b.gpu_error.as_deref())),
    ])
}

fn build_hint(host: &Host) -> Option<String> {
    use bmb_gpu::{GpuError, metal_status};
    if host.gpu_compiled_backend == "none" && host.arch == "aarch64" && host.os.starts_with("macOS") {
        return Some(
            "This binary was built without Metal. Rebuild with `cargo build --release -p bmb --features metal` to enable Apple Silicon GPU acceleration."
                .to_owned(),
        );
    }
    if let Some(err) = &host.gpu_init_error {
        let backend = &host.gpu_compiled_backend;
        return Some(match err {
            GpuError::Metal(metal_status::NM_LIBRARY) => format!(
                "This binary was built with Metal, but its embedded metallib failed to load ({err}), so the GPU is not used. Check the Metal loader diagnostic. If the shaders require a newer OS, update macOS or rebuild on this Mac with `cargo build --release -p bmb --features metal`."
            ),
            GpuError::Metal(metal_status::NM_NO_DEVICE) => format!(
                "This binary was built with Metal, but no Metal device or command queue could be opened ({err}), so the GPU is not used. Run bmb in a session with GPU access and check device availability."
            ),
            _ => format!(
                "This binary was built with {backend}, but the GPU failed to initialize ({err}), so the GPU is not used."
            ),
        });
    }
    if host.gpu_backend == "cuda" && host.gpu_pageable_memory == Some(false) {
        let vram_note = match host.gpu_working_set_gib {
            Some(v) if v < 18 => format!(
                " Detected VRAM ({v} GiB) is below the ~17 GiB required for GRCh38 dual-scale Track 2 DeepVariant staging (24+ GiB VRAM recommended)."
            ),
            _ => String::new(),
        };
        return Some(format!(
            "Discrete CUDA GPU detected (`pageable_memory_access=false`): Track 2 (`bmb germline --caller deepvariant`) automatically stages its ~16 GiB dual-scale index and ~0.9 GiB chunk scratch in VRAM (24+ GiB VRAM; FP8 on sm_89+, FP16 on sm_75..sm_86). Track 1 exact (`--caller gatk`) uses portable CPU on discrete PCIe GPUs.{vram_note}"
        ));
    }
    None
}

fn host_json(host: &Host) -> Json {
    Json::obj(vec![
        ("arch", Json::str(&host.arch)),
        ("cpu", Json::str(&host.cpu)),
        ("cores", Json::Int(host.cores as i64)),
        (
            "p_cores",
            host.p_cores.map_or(Json::Null, |n| Json::Int(n as i64)),
        ),
        (
            "e_cores",
            host.e_cores.map_or(Json::Null, |n| Json::Int(n as i64)),
        ),
        ("memory_gib", Json::Int(host.memory_gib as i64)),
        ("gpu", Json::opt_str(host.gpu.as_deref())),
        ("gpu_backend", Json::str(&host.gpu_backend)),
        ("gpu_compiled_backend", Json::str(&host.gpu_compiled_backend)),
        (
            "gpu_init_error",
            Json::opt_str(host.gpu_init_error.as_ref().map(|e| e.to_string()).as_deref()),
        ),
        (
            "gpu_cores",
            host.gpu_cores.map_or(Json::Null, |n| Json::Int(n as i64)),
        ),
        (
            "gpu_working_set_gib",
            host.gpu_working_set_gib
                .map_or(Json::Null, |n| Json::Int(n as i64)),
        ),
        (
            "gpu_max_buffer_gib",
            host.gpu_max_buffer_gib
                .map_or(Json::Null, |n| Json::Int(n as i64)),
        ),
        (
            "gpu_pageable_memory",
            match host.gpu_pageable_memory {
                Some(true) => Json::str("true"),
                Some(false) => Json::str("false"),
                None => Json::Null,
            },
        ),
        ("os", Json::str(&host.os)),
        ("kernel", Json::str(&host.kernel)),
    ])
}

fn format_env_prefix(profile: &HardwareProfile) -> String {
    profile
        .env
        .iter()
        .map(|(k, v)| format!("{k}={v}"))
        .collect::<Vec<_>>()
        .join(" ")
}

fn format_flags(profile: &HardwareProfile) -> String {
    profile
        .flags
        .iter()
        .map(|(k, v)| format!("{k} {v}"))
        .collect::<Vec<_>>()
        .join(" ")
}

fn rating_badge(rating: &str) -> &'static str {
    match rating {
        "recommended" => "[OK]   ",
        "fits" => "[FITS] ",
        "tight" => "[TIGHT]",
        _ => "[NO]   ",
    }
}

pub fn run(args: &DoctorArgs) -> ExitCode {
    let builtins = builtin_profiles();

    if args.list_profiles {
        println!(
            "{:<26} {:<8} {:<8} {:<12} {:<13} {}",
            "ID", "BACKEND", "ARCH", "MEMORY", "STATUS", "EVIDENCE"
        );
        for p in &builtins {
            let mem = if p.max_memory_gib == 0 {
                format!("{}+ GiB", p.min_memory_gib)
            } else {
                format!("{}-{} GiB", p.min_memory_gib, p.max_memory_gib)
            };
            println!(
                "{:<26} {:<8} {:<8} {:<12} {:<13} {}",
                p.id,
                p.backend,
                p.match_arch,
                mem,
                p.status,
                p.evidence.as_deref().unwrap_or("-")
            );
        }
        return ExitCode::SUCCESS;
    }

    let host = host::probe();
    let profile = match &args.profile {
        Some(spec) => match load_profile(spec, &builtins) {
            Ok(p) => p,
            Err(e) => {
                eprintln!("doctor: {e}");
                return ExitCode::FAILURE;
            }
        },
        None => match select_profile(&host, &builtins) {
            Some(p) => p.clone(),
            None => {
                eprintln!("doctor: no hardware profile available");
                return ExitCode::FAILURE;
            }
        },
    };

    let quality_sum_check = bmb_markdup::quality_sum_selfcheck();
    let exactness_ok = quality_sum_check.is_ok();
    let bench = if args.no_bench {
        None
    } else {
        match run_micro_bench(args.bench_mib) {
            Ok(b) => Some(b),
            Err(e) => {
                eprintln!("doctor: micro-benchmark failed: {e}");
                return ExitCode::FAILURE;
            }
        }
    };
    let hint = build_hint(&host);

    if args.json {
        let now = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map_or(0, |d| d.as_secs());
        let features: Vec<Json> = [
            cfg!(feature = "cuda").then_some(if cfg!(feature = "hip") { "hip" } else { "cuda" }),
            cfg!(feature = "metal").then_some("metal"),
            cfg!(feature = "mimalloc").then_some("mimalloc"),
        ]
        .into_iter()
        .flatten()
        .map(Json::str)
        .collect();

        let descriptor = Descriptor::parse(SAREK_GERMLINE).expect("the shipped descriptor parses");
        let mut fields = vec![("schema", Json::str(DOCTOR_SCHEMA))];
        fields.extend(evidence::identity_fields(&descriptor, &host, None, None, None));
        fields.extend([
            ("created_at", Json::str(report::utc(now))),
            (
                "bmb",
                Json::obj(vec![
                    ("version", Json::str(env!("CARGO_PKG_VERSION"))),
                    ("commit", Json::str(verify::COMMIT)),
                    (
                        "build_profile",
                        Json::str(if cfg!(debug_assertions) {
                            "debug"
                        } else {
                            "release"
                        }),
                    ),
                    ("features", Json::Arr(features)),
                ]),
            ),
            ("host", host_json(&host)),
            (
                "checks",
                Json::obj(vec![
                    (
                        "quality_sum_selfcheck",
                        match quality_sum_check {
                            Ok(cases) => Json::obj(vec![
                                ("status", Json::str("PASS")),
                                ("cases", Json::Int(cases as i64)),
                            ]),
                            Err(len) => Json::obj(vec![
                                ("status", Json::str("FAIL")),
                                ("failing_len", Json::Int(len as i64)),
                            ]),
                        },
                    ),
                    (
                        "micro_bench",
                        match &bench {
                            Some(b) => micro_bench_json(b),
                            None => Json::Null,
                        },
                    ),
                ]),
            ),
            (
                "profile",
                Json::obj(vec![
                    ("id", Json::str(&profile.id)),
                    ("title", Json::str(&profile.title)),
                    ("backend", Json::str(&profile.backend)),
                    ("status", Json::str(&profile.status)),
                    ("sha256", Json::str(&profile.sha256)),
                    ("evidence", Json::opt_str(profile.evidence.as_deref())),
                    (
                        "env",
                        Json::Obj(
                            profile
                                .env
                                .iter()
                                .map(|(k, v)| (k.clone(), Json::str(v)))
                                .collect(),
                        ),
                    ),
                    (
                        "flags",
                        Json::Obj(
                            profile
                                .flags
                                .iter()
                                .map(|(k, v)| (k.clone(), Json::str(v)))
                                .collect(),
                        ),
                    ),
                    (
                        "fit",
                        Json::Arr(
                            profile
                                .fit
                                .iter()
                                .map(|f| {
                                    Json::obj(vec![
                                        ("tier", Json::str(&f.tier)),
                                        ("rating", Json::str(&f.rating)),
                                        ("note", Json::str(&f.note)),
                                        ("peak_rss_bytes", crate::run_summary::bytes_json(f.peak_rss_bytes)),
                                    ])
                                })
                                .collect(),
                        ),
                    ),
                ]),
            ),
            ("hint", Json::opt_str(hint.as_deref())),
            ("report_sha256", Json::str("")),
        ]);
        let (text, _hash) = report::seal(Json::obj(fields));
        print!("{text}");
        return if exactness_ok {
            ExitCode::SUCCESS
        } else {
            ExitCode::FAILURE
        };
    }

    // Human-readable Hardware Fit Card.
    let cores_str = match (host.p_cores, host.e_cores) {
        (Some(p), Some(e)) => format!("{} logical ({}P + {}E)", host.cores, p, e),
        _ => format!("{} logical", host.cores),
    };
    println!(
        "bmb {} ({}) · hardware doctor",
        env!("CARGO_PKG_VERSION"),
        &verify::COMMIT[..verify::COMMIT.len().min(12)]
    );
    println!();
    println!("Host");
    println!("  CPU:      {} ({}, {})", host.cpu, host.arch, cores_str);
    println!("  Memory:   {} GiB", host.memory_gib);
    match &host.gpu {
        Some(name) => {
            let cores = host
                .gpu_cores
                .map_or_else(String::new, |c| format!(", {c} cores/SMs"));
            let ws = host
                .gpu_working_set_gib
                .map_or_else(String::new, |g| format!(", {g} GiB working set"));
            println!("  GPU:      {name} [backend: {}{cores}{ws}]", host.gpu_backend);
        }
        None => match &host.gpu_init_error {
            Some(err) => println!(
                "  GPU:      none active (compiled backend: {}; init failed: {err})",
                host.gpu_compiled_backend
            ),
            None => println!(
                "  GPU:      none active (compiled backend: {})",
                host.gpu_compiled_backend
            ),
        },
    }
    println!("  OS:       {} (kernel {})", host.os, host.kernel);

    println!();
    println!("Self-checks");
    match quality_sum_check {
        Ok(cases) => println!("  [PASS] duplicate-score sum ({cases} arrays)"),
        Err(len) => println!("  [FAIL] duplicate-score sum miscompiled for length {len}!"),
    }
    if let Some(b) = &bench {
        let hp = b
            .huge_page_mib
            .map_or_else(String::new, |m| format!(", {m}/{} MiB huge-page", b.mib));
        println!(
            "  [PASS] HostBuf {} MiB: CPU 1-thread sum {:.1} GiB/s{hp}",
            b.mib, b.cpu_sum_gib_s
        );
        if let (Some(gb_s), Some(ms)) = (b.gpu_sum_gib_s, b.gpu_kernel_ms) {
            println!(
                "  [PASS] GPU zero-copy in-place sum: {:.1} GiB/s ({:.2} ms kernel, matches CPU)",
                gb_s, ms
            );
        } else if b.gpu_discrete_skipped {
            println!(
                "  [INFO] Discrete CUDA GPU (pageable_memory_access=false): zero-copy HostBuf sum skipped; Track 2 uses VRAM staging"
            );
        } else if let Some(err) = &b.gpu_error {
            println!("  [WARN] GPU zero-copy sum unavailable: {err}");
        }
    }

    println!();
    println!(
        "Recommended Profile: {} [{}]",
        profile.id, profile.status
    );
    println!("  Title:    {}", profile.title);
    if !profile.env.is_empty() {
        println!("  Env:      {}", format_env_prefix(&profile));
    }
    if !profile.flags.is_empty() {
        println!("  Flags:    {}", format_flags(&profile));
    }
    if let Some(ev) = &profile.evidence {
        println!("  Evidence: {ev}");
    }

    println!();
    println!("Workload Fit");
    for f in &profile.fit {
        println!("  {} {:<7} {}", rating_badge(&f.rating), f.tier, f.note);
    }

    if let Some(h) = hint {
        println!();
        println!("Note: {h}");
    }

    if exactness_ok {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fake_host(arch: &str, mem: u64, backend: &str) -> Host {
        Host {
            arch: arch.to_owned(),
            cpu: "Test CPU".to_owned(),
            cores: 16,
            p_cores: None,
            e_cores: None,
            memory_gib: mem,
            gpu: (backend != "none").then(|| "Test GPU".to_owned()),
            gpu_backend: backend.to_owned(),
            gpu_compiled_backend: backend.to_owned(),
            gpu_init_error: None,
            gpu_cores: Some(20),
            gpu_working_set_gib: Some(mem),
            gpu_max_buffer_gib: None,
            gpu_pageable_memory: Some(true),
            os: "TestOS".to_owned(),
            kernel: "1.0".to_owned(),
        }
    }

    #[test]
    fn all_builtin_profiles_parse_and_have_fit_entries() {
        let profiles = builtin_profiles();
        assert_eq!(profiles.len(), 7);
        for p in &profiles {
            assert!(!p.id.is_empty());
            assert!(!p.fit.is_empty(), "profile {} missing fit rows", p.id);
            assert_eq!(p.sha256.len(), 64);
        }
    }

    #[test]
    fn selects_expected_profile_per_hardware_class() {
        let profiles = builtin_profiles();
        assert_eq!(
            select_profile(&fake_host("aarch64", 24, "metal"), &profiles)
                .unwrap()
                .id,
            "apple-metal-compact"
        );
        assert_eq!(
            select_profile(&fake_host("aarch64", 128, "metal"), &profiles)
                .unwrap()
                .id,
            "apple-metal-workstation"
        );
        assert_eq!(
            select_profile(&fake_host("aarch64", 512, "metal"), &profiles)
                .unwrap()
                .id,
            "apple-metal-ultra"
        );
        assert_eq!(
            select_profile(&fake_host("aarch64", 128, "cuda"), &profiles)
                .unwrap()
                .id,
            "nvidia-spark-gb10"
        );
        let mut discrete = fake_host("x86_64", 52, "cuda");
        discrete.gpu_pageable_memory = Some(false);
        let discrete_prof = select_profile(&discrete, &profiles).unwrap();
        assert_eq!(discrete_prof.id, "nvidia-discrete-cuda");
        assert!(discrete_prof.env.contains(&("BMB_GPU".to_owned(), "0".to_owned())));
        assert!(discrete_prof.env.contains(&("BMB_GPU_EXTEND".to_owned(), "0".to_owned())));
        assert!(discrete_prof.env.contains(&("BMB_GPU_RESCUE".to_owned(), "0".to_owned())));
        assert!(!discrete_prof.env.iter().any(|(k, _)| k == "BMB_GPU_SEED"));
        let mut discrete_low_ram = fake_host("x86_64", 8, "cuda");
        discrete_low_ram.gpu_pageable_memory = Some(false);
        assert_eq!(
            select_profile(&discrete_low_ram, &profiles).unwrap().id,
            "cpu-workstation"
        );
        assert_eq!(
            select_profile(&fake_host("x86_64", 64, "hip"), &profiles)
                .unwrap()
                .id,
            "amd-hip-igpu"
        );
        assert_eq!(
            select_profile(&fake_host("x86_64", 64, "none"), &profiles)
                .unwrap()
                .id,
            "cpu-workstation"
        );
    }

    #[test]
    fn rejects_invalid_profile_format() {
        let bad = "format\twrong/1\nid\tx\n";
        assert!(HardwareProfile::parse(bad).is_err());
    }

    #[test]
    fn micro_bench_json_reports_discrete_gpu_skip_reason() {
        let skipped = BenchResult {
            mib: 64,
            cpu_sum_gib_s: 12.5,
            huge_page_mib: Some(64),
            gpu_sum_gib_s: None,
            gpu_kernel_ms: None,
            gpu_error: None,
            gpu_discrete_skipped: true,
        };
        let rendered = micro_bench_json(&skipped).render();
        assert!(rendered.contains("\"gpu_skip_reason\": \"discrete_cuda_vram_staging\""));
        assert!(rendered.contains("\"gpu_error\": null"));

        let active = BenchResult {
            gpu_discrete_skipped: false,
            gpu_sum_gib_s: Some(180.0),
            gpu_kernel_ms: Some(0.35),
            ..skipped
        };
        let rendered_active = micro_bench_json(&active).render();
        assert!(rendered_active.contains("\"gpu_skip_reason\": null"));
    }

    /// An Apple Silicon Mac as `host::probe` would report it for a binary
    /// built with `compiled` whose device query returned `init`.
    fn mac_host(compiled: &str, init: Result<(), bmb_gpu::GpuError>) -> Host {
        let mut h = fake_host("aarch64", 24, "metal");
        h.os = "macOS 26.1 (25B78)".to_owned();
        h.gpu_compiled_backend = compiled.to_owned();
        if compiled == "none" || init.is_err() {
            h.gpu = None;
            h.gpu_backend = "none".to_owned();
            h.gpu_cores = None;
            h.gpu_working_set_gib = None;
            h.gpu_pageable_memory = None;
        }
        h.gpu_init_error = init.err();
        h
    }

    /// The sealed report fields that depend on the host, as `run` builds them.
    fn sealed_host_report(host: &Host) -> String {
        let hint = build_hint(host);
        let (text, _) = report::seal(Json::obj(vec![
            ("schema", Json::str(DOCTOR_SCHEMA)),
            ("host", host_json(host)),
            ("hint", Json::opt_str(hint.as_deref())),
            ("report_sha256", Json::str("")),
        ]));
        assert_eq!(report::check_seal(&text), Some(true), "{text}");
        text
    }

    #[test]
    fn cpu_only_mac_build_is_told_to_rebuild_with_metal() {
        let host = mac_host("none", Ok(()));
        let hint = build_hint(&host).expect("hint");
        assert!(hint.starts_with("This binary was built without Metal."), "{hint}");
        assert!(hint.contains("--features metal"), "{hint}");
        let text = sealed_host_report(&host);
        assert!(text.contains("\"gpu_compiled_backend\": \"none\""), "{text}");
        assert!(text.contains("\"gpu_init_error\": null"), "{text}");
    }

    #[test]
    fn metal_build_without_a_device_is_not_told_to_rebuild() {
        use bmb_gpu::{GpuError, metal_status};
        let host = mac_host("metal", Err(GpuError::Metal(metal_status::NM_NO_DEVICE)));
        let hint = build_hint(&host).expect("hint");
        assert!(hint.starts_with("This binary was built with Metal"), "{hint}");
        assert!(hint.contains("NM_NO_DEVICE"), "{hint}");
        assert!(hint.contains("session with GPU access"), "{hint}");
        assert!(!hint.contains("built without Metal"), "{hint}");
        let text = sealed_host_report(&host);
        assert!(text.contains("\"gpu_backend\": \"none\""), "{text}");
        assert!(text.contains("\"gpu_compiled_backend\": \"metal\""), "{text}");
        assert!(
            text.contains("\"gpu_init_error\": \"Metal shim error 1001 (NM_NO_DEVICE: "),
            "{text}"
        );
    }

    #[test]
    fn metal_build_whose_metallib_fails_to_load_names_the_cause() {
        use bmb_gpu::{GpuError, metal_status};
        let host = mac_host("metal", Err(GpuError::Metal(metal_status::NM_LIBRARY)));
        let hint = build_hint(&host).expect("hint");
        assert!(hint.starts_with("This binary was built with Metal"), "{hint}");
        assert!(hint.contains("metallib failed to load"), "{hint}");
        assert!(hint.contains("update macOS"), "{hint}");
        assert!(!hint.contains("built without Metal"), "{hint}");
        let text = sealed_host_report(&host);
        assert!(
            text.contains("\"gpu_init_error\": \"Metal shim error 1002 (NM_LIBRARY: "),
            "{text}"
        );
    }

    #[test]
    fn working_metal_build_has_no_hint() {
        let host = mac_host("metal", Ok(()));
        assert_eq!(build_hint(&host), None);
        let text = sealed_host_report(&host);
        assert!(text.contains("\"gpu_backend\": \"metal\""), "{text}");
        assert!(text.contains("\"gpu_init_error\": null"), "{text}");
        assert!(text.contains("\"hint\": null"), "{text}");
    }

    #[test]
    fn other_gpu_init_failures_get_a_generic_hint() {
        let mut host = mac_host("metal", Err(bmb_gpu::GpuError::Metal(1003)));
        let hint = build_hint(&host).expect("hint");
        assert!(hint.contains("built with metal, but the GPU failed to initialize"), "{hint}");
        host.arch = "x86_64".to_owned();
        host.gpu_compiled_backend = "cuda".to_owned();
        host.gpu_init_error = Some(bmb_gpu::GpuError::Cuda(100));
        let hint = build_hint(&host).expect("hint");
        assert!(hint.contains("built with cuda"), "{hint}");
    }
}
