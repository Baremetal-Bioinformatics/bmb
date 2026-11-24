//! What the report says about the machine: CPU, GPU, memory, OS and kernel.
//!
//! Works on both Linux (`/proc/*`, `/etc/os-release`) and macOS (`sysctl`,
//! `sw_vers`), reusing `nomics_mem::physical_memory_bytes` and
//! `nomics_gpu::device_info` so `nomics verify` and `nomics doctor` report
//! consistent hardware facts across platforms.

use std::process::Command;

#[derive(Debug, Clone)]
pub struct Host {
    pub arch: String,
    pub cpu: String,
    pub cores: usize,
    pub p_cores: Option<usize>,
    pub e_cores: Option<usize>,
    pub memory_gib: u64,
    pub gpu: Option<String>,
    pub gpu_backend: String,
    pub gpu_cores: Option<i32>,
    pub gpu_working_set_gib: Option<u64>,
    pub gpu_max_buffer_gib: Option<u64>,
    pub gpu_pageable_memory: Option<bool>,
    pub os: String,
    pub kernel: String,
}

pub fn compiled_gpu_backend() -> &'static str {
    if cfg!(feature = "metal") {
        "metal"
    } else if cfg!(feature = "hip") {
        "hip"
    } else if cfg!(feature = "cuda") {
        "cuda"
    } else {
        "none"
    }
}

fn read(path: &str) -> String {
    std::fs::read_to_string(path).unwrap_or_default()
}

fn run_stdout(program: &str, args: &[&str]) -> Option<String> {
    let out = Command::new(program).args(args).output().ok()?;
    if !out.status.success() {
        return None;
    }
    let s = String::from_utf8_lossy(&out.stdout).trim().to_owned();
    (!s.is_empty()).then_some(s)
}

/// One `sysctl -n` value (macOS has no `/proc`).
fn sysctl(name: &str) -> Option<String> {
    run_stdout("sysctl", &["-n", name])
}

#[cfg(target_os = "macos")]
fn sysctl_usize(key: &str) -> Option<usize> {
    sysctl(key)?.parse().ok()
}

fn cpu_model() -> String {
    #[cfg(target_os = "macos")]
    {
        if let Some(brand) = sysctl("machdep.cpu.brand_string") {
            return brand;
        }
    }
    let info = read("/proc/cpuinfo");
    for key in ["model name", "Hardware", "Model"] {
        if let Some(v) = info
            .lines()
            .find(|l| l.starts_with(key))
            .and_then(|l| l.split_once(':'))
            .map(|(_, v)| v.trim().to_owned())
            .filter(|v| !v.is_empty())
        {
            return v;
        }
    }
    // arm64 kernels often name no model; lscpu decodes the part number.
    run_stdout("lscpu", &[])
        .and_then(|text| {
            text.lines()
                .find(|l| l.starts_with("Model name:"))
                .map(|l| l["Model name:".len()..].trim().to_owned())
        })
        .or_else(|| sysctl("machdep.cpu.brand_string"))
        .unwrap_or_else(|| "unknown".to_owned())
}

fn core_topology() -> (Option<usize>, Option<usize>) {
    #[cfg(target_os = "macos")]
    {
        let p = sysctl_usize("hw.perflevel0.logicalcpu");
        let e = sysctl_usize("hw.perflevel1.logicalcpu");
        return (p, e);
    }
    #[cfg(not(target_os = "macos"))]
    {
        (None, None)
    }
}

fn memory_gib() -> u64 {
    if let Some(bytes) = nomics_mem::physical_memory_bytes() {
        return bytes >> 30;
    }
    read("/proc/meminfo")
        .lines()
        .find_map(|l| l.strip_prefix("MemTotal:"))
        .and_then(|v| v.split_whitespace().next()?.parse::<u64>().ok())
        .map_or(0, |kib| kib / (1 << 20))
}

fn os_name() -> String {
    #[cfg(target_os = "macos")]
    {
        let product = run_stdout("sw_vers", &["-productName"]);
        let version = run_stdout("sw_vers", &["-productVersion"]);
        let build = run_stdout("sw_vers", &["-buildVersion"]);
        if let (Some(p), Some(v)) = (product, version) {
            return match build {
                Some(b) => format!("{p} {v} ({b})"),
                None => format!("{p} {v}"),
            };
        }
    }
    read("/etc/os-release")
        .lines()
        .find_map(|l| l.strip_prefix("PRETTY_NAME="))
        .map(|v| v.trim_matches('"').to_owned())
        .or_else(|| run_stdout("sw_vers", &["-productVersion"]).map(|v| format!("macOS {v}")))
        .unwrap_or_else(|| std::env::consts::OS.to_owned())
}

fn kernel() -> String {
    let k = read("/proc/sys/kernel/osrelease").trim().to_owned();
    if !k.is_empty() {
        return k;
    }
    sysctl("kern.osrelease")
        .map(|v| format!("Darwin {v}"))
        .or_else(|| run_stdout("uname", &["-r"]))
        .unwrap_or_default()
}

pub fn probe() -> Host {
    let (p_cores, e_cores) = core_topology();
    let gpu_info = nomics_gpu::device_info(0).ok();
    let gpu_backend = if gpu_info.is_some() {
        compiled_gpu_backend().to_owned()
    } else {
        "none".to_owned()
    };
    let gpu = gpu_info.as_ref().map(|i| i.name.clone());
    let gpu_cores = gpu_info.as_ref().map(|i| i.multiprocessors);
    let gpu_working_set_gib = gpu_info
        .as_ref()
        .map(|i| (i.total_global_mem as u64) >> 30);
    let gpu_max_buffer_gib = gpu_info.as_ref().and_then(|i| {
        (i.max_buffer_bytes != usize::MAX).then_some((i.max_buffer_bytes as u64) >> 30)
    });
    let gpu_pageable_memory = gpu_info.as_ref().map(|i| i.pageable_memory_access);
    Host {
        arch: std::env::consts::ARCH.to_owned(),
        cpu: cpu_model(),
        cores: std::thread::available_parallelism().map_or(1, |n| n.get()),
        p_cores,
        e_cores,
        memory_gib: memory_gib(),
        gpu,
        gpu_backend,
        gpu_cores,
        gpu_working_set_gib,
        gpu_max_buffer_gib,
        gpu_pageable_memory,
        os: os_name(),
        kernel: kernel(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn probe_reports_basic_host_facts() {
        let h = probe();
        assert!(!h.arch.is_empty());
        assert!(h.cores >= 1);
        assert!(h.memory_gib >= 1, "expected >= 1 GiB RAM, got {}", h.memory_gib);
        assert!(!h.os.is_empty());
        assert!(!h.kernel.is_empty());
        assert_ne!(h.cpu, "unknown", "expected a detected CPU model");
    }
}
