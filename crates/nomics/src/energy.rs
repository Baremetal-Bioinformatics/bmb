//! Best-effort power & energy telemetry (`--energy`) for `nomics bench`.
//!
//! Samples wall-clock power during a pipeline run and integrates it into
//! Watt-hours (`wh`), average watts (`avg_watts`), and peak watts (`peak_watts`):
//!
//! - macOS: `powermetrics --samplers cpu_power,gpu_power` (via `sudo -n` if
//!   not already root; gracefully degrades with an actionable hint if
//!   unprivileged).
//! - Linux NVIDIA: `nvidia-smi --query-gpu=power.draw` (+ RAPL package energy
//!   if readable under `/sys/class/powercap/intel-rapl:0/energy_uj`).
//! - Linux AMD: `/sys/class/drm/card*/device/hwmon/hwmon*/power1_average` (µW).
//!
//! When cumulative-only CPU RAPL energy is combined with GPU power polling on
//! Linux, `wh` and `avg_watts` reflect the combined total over the same elapsed
//! window, `peak_watts` is omitted (since RAPL has no instantaneous peak), and
//! the per-sensor breakdown (`gpu_wh`, `gpu_avg_watts`, `gpu_peak_watts`,
//! `cpu_rapl_wh`) is reported explicitly. `package-telemetry` covers these
//! combined readings because they include package energy and only cover the
//! listed sensors.

#[cfg(not(target_os = "macos"))]
use std::fs;
#[cfg(target_os = "macos")]
use std::io::{BufRead, BufReader};
#[cfg(not(target_os = "macos"))]
use std::path::PathBuf;
#[cfg(not(target_os = "macos"))]
use std::process::Command;
#[cfg(target_os = "macos")]
use std::process::{Child, Command, Stdio};
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};
use std::thread::{self, JoinHandle};
use std::time::{Duration, Instant};

#[derive(Debug, Clone)]
pub struct EnergyReport {
    pub source: String,
    /// Total integrated energy in Watt-hours across `source`.
    pub wh: f64,
    /// Average power in Watts across `source` over the measured elapsed window.
    pub avg_watts: f64,
    /// Instantaneous peak power in Watts across `source`, when directly observed
    /// (`None` when cumulative-only CPU RAPL is combined with GPU polling).
    pub peak_watts: Option<f64>,
    pub samples: usize,
    /// Per-sensor breakdown populated when GPU polling is combined with CPU RAPL.
    pub gpu_wh: Option<f64>,
    pub gpu_avg_watts: Option<f64>,
    pub gpu_peak_watts: Option<f64>,
    pub cpu_rapl_wh: Option<f64>,
}

impl EnergyReport {
    pub fn source_class(&self) -> Option<&'static str> {
        Some(match self.source.as_str() {
            "macos:powermetrics" => "soc-telemetry",
            "linux:rapl" | "linux:nvidia-smi+rapl" | "linux:amdgpu-hwmon+rapl" => "package-telemetry",
            "linux:nvidia-smi" | "linux:amdgpu-hwmon" => "gpu-only",
            _ => return None,
        })
    }
}

#[derive(Debug)]
pub enum EnergyOutcome {
    Measured(EnergyReport),
    Unavailable(String),
}

pub struct EnergySampler {
    stop: Arc<AtomicBool>,
    handle: JoinHandle<EnergyOutcome>,
}

impl EnergySampler {
    pub fn start() -> Self {
        let stop = Arc::new(AtomicBool::new(false));
        let stop_bg = Arc::clone(&stop);
        let handle = thread::spawn(move || run_sampler(stop_bg));
        Self { stop, handle }
    }

    pub fn finish(self) -> EnergyOutcome {
        self.stop.store(true, Ordering::Relaxed);
        match self.handle.join() {
            Ok(outcome) => outcome,
            Err(_) => EnergyOutcome::Unavailable("energy sampler thread panicked".to_owned()),
        }
    }
}

/// Integrate timestamped `(elapsed_seconds, watts)` samples via trapezoidal rule.
pub fn integrate_samples(samples: &[(f64, f64)], source: &str) -> Option<EnergyReport> {
    if samples.is_empty() {
        return None;
    }
    let mut peak = 0.0f64;
    let mut sum_w = 0.0f64;
    for &(_, w) in samples {
        if w > peak {
            peak = w;
        }
        sum_w += w;
    }
    let avg = sum_w / samples.len() as f64;
    let joules = if samples.len() == 1 {
        samples[0].1 * samples[0].0.max(0.25)
    } else {
        let mut j = 0.0;
        for win in samples.windows(2) {
            let dt = (win[1].0 - win[0].0).max(0.0);
            j += 0.5 * (win[0].1 + win[1].1) * dt;
        }
        if samples[0].0 > 0.0 {
            j += samples[0].1 * samples[0].0;
        }
        j
    };
    Some(EnergyReport {
        source: source.to_owned(),
        wh: joules / 3600.0,
        avg_watts: avg,
        peak_watts: Some(peak),
        samples: samples.len(),
        gpu_wh: None,
        gpu_avg_watts: None,
        gpu_peak_watts: None,
        cpu_rapl_wh: None,
    })
}

/// Combine a GPU-polled [`EnergyReport`] with cumulative CPU RAPL energy over
/// the same elapsed interval `elapsed_s`. Keeps `avg_watts * elapsed_s / 3600 == wh`,
/// clears the combined `peak_watts` (since RAPL has no instantaneous peak), and
/// preserves the GPU-only metrics in `gpu_*` alongside `cpu_rapl_wh`.
#[cfg_attr(target_os = "macos", allow(dead_code))]
pub fn combine_gpu_and_rapl(gpu: EnergyReport, rapl_wh: f64, elapsed_s: f64) -> EnergyReport {
    let total_wh = gpu.wh + rapl_wh;
    let dt = elapsed_s.max(1e-6);
    EnergyReport {
        source: format!("{}+rapl", gpu.source),
        wh: total_wh,
        avg_watts: total_wh * 3600.0 / dt,
        peak_watts: None,
        samples: gpu.samples,
        gpu_wh: Some(gpu.wh),
        gpu_avg_watts: Some(gpu.avg_watts),
        gpu_peak_watts: gpu.peak_watts,
        cpu_rapl_wh: Some(rapl_wh),
    }
}

/// Parse one power value in milliwatts from a macOS `powermetrics` line such as
/// `Combined Power (CPU + GPU + ANE): 24312 mW` or `CPU Power: 8120 mW`.
#[cfg_attr(not(target_os = "macos"), allow(dead_code))]
fn parse_mw_after_colon(line: &str) -> Option<f64> {
    let (_, rhs) = line.split_once(':')?;
    let tok = rhs.split_whitespace().next()?;
    let val: f64 = tok.parse().ok()?;
    if rhs.contains("mW") {
        Some(val / 1000.0)
    } else if rhs.contains('W') {
        Some(val)
    } else {
        None
    }
}

/// Parse a `powermetrics` text stream into per-interval total watts.
#[cfg_attr(not(target_os = "macos"), allow(dead_code))]
pub fn parse_powermetrics_watts(text: &str) -> Vec<f64> {
    let mut out = Vec::new();
    let mut cur_cpu = None;
    let mut cur_gpu = None;
    let mut cur_ane = None;
    let mut saw_combined = false;

    let flush_parts = |out: &mut Vec<f64>,
                       cpu: &mut Option<f64>,
                       gpu: &mut Option<f64>,
                       ane: &mut Option<f64>| {
        if cpu.is_some() || gpu.is_some() || ane.is_some() {
            let total = cpu.unwrap_or(0.0) + gpu.unwrap_or(0.0) + ane.unwrap_or(0.0);
            if total > 0.0 {
                out.push(total);
            }
            *cpu = None;
            *gpu = None;
            *ane = None;
        }
    };

    for line in text.lines() {
        let trimmed = line.trim();
        if trimmed.starts_with("Combined Power") {
            if let Some(w) = parse_mw_after_colon(trimmed) {
                saw_combined = true;
                out.push(w);
                cur_cpu = None;
                cur_gpu = None;
                cur_ane = None;
            }
        } else if !saw_combined {
            if trimmed.starts_with("CPU Power:") {
                if cur_cpu.is_some() {
                    flush_parts(&mut out, &mut cur_cpu, &mut cur_gpu, &mut cur_ane);
                }
                cur_cpu = parse_mw_after_colon(trimmed);
            } else if trimmed.starts_with("GPU Power:") {
                cur_gpu = parse_mw_after_colon(trimmed);
            } else if trimmed.starts_with("ANE Power:") {
                cur_ane = parse_mw_after_colon(trimmed);
            }
        }
    }
    if !saw_combined {
        flush_parts(&mut out, &mut cur_cpu, &mut cur_gpu, &mut cur_ane);
    }
    out
}

#[cfg(any(target_os = "macos", test))]
pub fn powermetrics_report(samples: &[(f64, f64)], raw: &str) -> Option<EnergyReport> {
    const SOURCE: &str = "macos:powermetrics";
    integrate_samples(samples, SOURCE).or_else(|| {
        let fallback: Vec<(f64, f64)> = parse_powermetrics_watts(raw)
            .into_iter()
            .enumerate()
            .map(|(i, w)| ((i + 1) as f64 * 0.25, w))
            .collect();
        integrate_samples(&fallback, SOURCE)
    })
}

/// Parse `nvidia-smi --query-gpu=power.draw --format=csv,noheader,nounits` output.
#[cfg_attr(target_os = "macos", allow(dead_code))]
pub fn parse_nvidia_smi_watts(text: &str) -> Option<f64> {
    let mut sum = 0.0;
    let mut any = false;
    for line in text.lines() {
        if let Ok(w) = line.trim().parse::<f64>()
            && w.is_finite()
            && w >= 0.0
        {
            sum += w;
            any = true;
        }
    }
    any.then_some(sum)
}

/// Parse Linux `hwmon` `power1_average` (microwatts) into watts.
#[cfg_attr(target_os = "macos", allow(dead_code))]
pub fn parse_hwmon_uw(text: &str) -> Option<f64> {
    let uw: f64 = text.trim().parse().ok()?;
    (uw.is_finite() && uw >= 0.0).then_some(uw / 1_000_000.0)
}

#[cfg(target_os = "macos")]
fn run_sampler(stop: Arc<AtomicBool>) -> EnergyOutcome {
    let spawn_pm = || -> Result<Child, String> {
        // Ask sudo whether *powermetrics* may run without a password. Probing
        // `sudo -n true` would reject a sudoers rule scoped to powermetrics,
        // which is exactly what the hint below recommends.
        let can_sudo = Command::new("sudo")
            .args(["-n", "-l", "powermetrics"])
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .status()
            .is_ok_and(|s| s.success());
        if !can_sudo {
            return Err(
                "macOS powermetrics needs passwordless sudo (run `sudo -v` first, or add powermetrics to sudoers)"
                    .to_owned(),
            );
        }
        Command::new("sudo")
            .args([
                "-n",
                "powermetrics",
                "--samplers",
                "cpu_power,gpu_power",
                "-i",
                "250",
                // Line-buffer: piped output is otherwise block-buffered and the
                // SIGKILL below discards it, so short runs saw no samples. It also
                // lets the orphaned root powermetrics hit SIGPIPE within one interval.
                "-b",
                "1",
            ])
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .map_err(|e| format!("failed to launch powermetrics: {e}"))
    };

    let mut child = match spawn_pm() {
        Ok(c) => c,
        Err(why) => return EnergyOutcome::Unavailable(why),
    };
    let Some(stdout) = child.stdout.take() else {
        let _ = child.kill();
        return EnergyOutcome::Unavailable("powermetrics produced no stdout".to_owned());
    };

    let stop_reader = Arc::clone(&stop);
    let started = Instant::now();
    let reader = thread::spawn(move || {
        let mut buf = String::new();
        let mut samples: Vec<(f64, f64)> = Vec::new();
        let mut r = BufReader::new(stdout);
        let mut line = String::new();
        loop {
            line.clear();
            match r.read_line(&mut line) {
                Ok(0) | Err(_) => break,
                Ok(_) => {
                    let trimmed = line.trim();
                    if trimmed.starts_with("Combined Power")
                        && let Some(w) = parse_mw_after_colon(trimmed)
                    {
                        samples.push((started.elapsed().as_secs_f64(), w));
                    }
                    buf.push_str(&line);
                    if stop_reader.load(Ordering::Relaxed) {
                        break;
                    }
                }
            }
        }
        (samples, buf)
    });

    while !stop.load(Ordering::Relaxed) {
        thread::sleep(Duration::from_millis(50));
    }
    let _ = child.kill();
    let _ = child.wait();

    let (samples, raw) = reader.join().unwrap_or_default();
    match powermetrics_report(&samples, &raw) {
        Some(rep) => EnergyOutcome::Measured(rep),
        None => EnergyOutcome::Unavailable("powermetrics produced no power samples".to_owned()),
    }
}

#[cfg(not(target_os = "macos"))]
fn find_amd_hwmon() -> Option<PathBuf> {
    for card in fs::read_dir("/sys/class/drm").ok()? {
        let card = card.ok()?.path();
        let hwmon_dir = card.join("device/hwmon");
        let Ok(entries) = fs::read_dir(&hwmon_dir) else {
            continue;
        };
        for entry in entries.flatten() {
            let p = entry.path().join("power1_average");
            if p.is_file() {
                return Some(p);
            }
        }
    }
    None
}

#[cfg(not(target_os = "macos"))]
fn read_rapl_uj() -> Option<u64> {
    fs::read_to_string("/sys/class/powercap/intel-rapl:0/energy_uj")
        .ok()?
        .trim()
        .parse()
        .ok()
}

#[cfg(not(target_os = "macos"))]
fn run_sampler(stop: Arc<AtomicBool>) -> EnergyOutcome {
    let started = Instant::now();
    let rapl_start = read_rapl_uj();
    let amd_hwmon = find_amd_hwmon();
    let has_nvidia_smi = Command::new("nvidia-smi")
        .args(["--query-gpu=power.draw", "--format=csv,noheader,nounits"])
        .output()
        .ok()
        .and_then(|o| o.status.success().then(|| String::from_utf8_lossy(&o.stdout).into_owned()))
        .and_then(|s| parse_nvidia_smi_watts(&s))
        .is_some();

    let mut samples: Vec<(f64, f64)> = Vec::new();
    let source = if has_nvidia_smi {
        "linux:nvidia-smi"
    } else if amd_hwmon.is_some() {
        "linux:amdgpu-hwmon"
    } else if rapl_start.is_some() {
        "linux:rapl"
    } else {
        return EnergyOutcome::Unavailable(
            "no readable Linux power sensor found (tried nvidia-smi, amdgpu hwmon, intel-rapl)"
                .to_owned(),
        );
    };

    while !stop.load(Ordering::Relaxed) {
        let w = if has_nvidia_smi {
            Command::new("nvidia-smi")
                .args(["--query-gpu=power.draw", "--format=csv,noheader,nounits"])
                .output()
                .ok()
                .filter(|o| o.status.success())
                .and_then(|o| parse_nvidia_smi_watts(&String::from_utf8_lossy(&o.stdout)))
        } else if let Some(p) = &amd_hwmon {
            fs::read_to_string(p).ok().and_then(|s| parse_hwmon_uw(&s))
        } else {
            None
        };
        if let Some(watts) = w {
            samples.push((started.elapsed().as_secs_f64(), watts));
        }
        thread::sleep(Duration::from_millis(250));
    }

    let elapsed_s = started.elapsed().as_secs_f64();
    if let Some(rep) = integrate_samples(&samples, source) {
        if let (Some(u0), Some(u1)) = (rapl_start, read_rapl_uj())
            && u1 >= u0
        {
            let rapl_wh = (u1 - u0) as f64 / 3_600_000_000.0;
            return EnergyOutcome::Measured(combine_gpu_and_rapl(rep, rapl_wh, elapsed_s));
        }
        return EnergyOutcome::Measured(rep);
    }

    if let (Some(u0), Some(u1)) = (rapl_start, read_rapl_uj())
        && u1 >= u0
    {
        let dt = elapsed_s.max(1e-6);
        let joules = (u1 - u0) as f64 / 1_000_000.0;
        let wh = joules / 3600.0;
        let avg = joules / dt;
        return EnergyOutcome::Measured(EnergyReport {
            source: "linux:rapl".to_owned(),
            wh,
            avg_watts: avg,
            peak_watts: None,
            samples: 1,
            gpu_wh: None,
            gpu_avg_watts: None,
            gpu_peak_watts: None,
            cpu_rapl_wh: Some(wh),
        });
    }

    EnergyOutcome::Unavailable(format!("{source} produced no samples"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn report(source: &str) -> EnergyReport {
        EnergyReport {
            source: source.to_owned(),
            wh: 1.0,
            avg_watts: 1.0,
            peak_watts: None,
            samples: 1,
            gpu_wh: None,
            gpu_avg_watts: None,
            gpu_peak_watts: None,
            cpu_rapl_wh: None,
        }
    }

    #[test]
    fn classifies_every_sampler_source() {
        for (source, class) in [
            ("macos:powermetrics", "soc-telemetry"),
            ("linux:rapl", "package-telemetry"),
            ("linux:nvidia-smi+rapl", "package-telemetry"),
            ("linux:amdgpu-hwmon+rapl", "package-telemetry"),
            ("linux:nvidia-smi", "gpu-only"),
            ("linux:amdgpu-hwmon", "gpu-only"),
        ] {
            assert_eq!(report(source).source_class(), Some(class), "{source}");
        }
        assert_eq!(report("linux:new-sensor").source_class(), None);
    }

    #[test]
    fn parses_powermetrics_combined_and_split() {
        let combined = "\
*** Sampled system activity ***
CPU Power: 9500 mW
GPU Power: 14200 mW
ANE Power: 100 mW
Combined Power (CPU + GPU + ANE): 23800 mW
Combined Power (CPU + GPU + ANE): 25200 mW
";
        assert_eq!(parse_powermetrics_watts(combined), vec![23.8, 25.2]);

        let split = "\
CPU Power: 8000 mW
GPU Power: 12000 mW
ANE Power: 0 mW
CPU Power: 9000 mW
GPU Power: 11000 mW
";
        assert_eq!(parse_powermetrics_watts(split), vec![20.0, 20.0]);
    }

    #[test]
    fn parses_nvidia_and_hwmon_and_integrates_wh() {
        assert_eq!(parse_nvidia_smi_watts("42.50\n"), Some(42.5));
        assert_eq!(parse_hwmon_uw("35500000\n"), Some(35.5));

        // 36 W constant for 100 seconds = 3600 J = 1.0 Wh.
        let rep = integrate_samples(&[(0.0, 36.0), (50.0, 36.0), (100.0, 36.0)], "test").unwrap();
        assert!((rep.wh - 1.0).abs() < 1e-9);
        assert!((rep.avg_watts - 36.0).abs() < 1e-9);
        assert_eq!(rep.peak_watts, Some(36.0));
        assert_eq!(rep.samples, 3);
    }

    #[test]
    fn combine_gpu_and_rapl_keeps_avg_watts_consistent_and_separates_gpu_peak() {
        // 36 W GPU for 100 s -> 1.0 Wh GPU; add 0.5 Wh CPU RAPL over the same 100 s -> 1.5 Wh total (54 W avg).
        let gpu =
            integrate_samples(&[(0.0, 36.0), (50.0, 36.0), (100.0, 36.0)], "linux:nvidia-smi")
                .unwrap();
        let combined = combine_gpu_and_rapl(gpu, 0.5, 100.0);
        assert_eq!(combined.source, "linux:nvidia-smi+rapl");
        assert_eq!(combined.source_class(), Some("package-telemetry"));
        assert!((combined.wh - 1.5).abs() < 1e-9);
        assert!((combined.avg_watts - 54.0).abs() < 1e-9);
        assert_eq!(combined.peak_watts, None);
        assert_eq!(combined.gpu_wh, Some(1.0));
        assert_eq!(combined.gpu_avg_watts, Some(36.0));
        assert_eq!(combined.gpu_peak_watts, Some(36.0));
        assert_eq!(combined.cpu_rapl_wh, Some(0.5));
    }
}
