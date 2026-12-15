//! What the report says about the machine: CPU, GPU, memory, OS and kernel.
//!
//! Works on both Linux (`/proc/*`, `/etc/os-release`) and macOS (`sysctl`,
//! `sw_vers`), reusing `bmb_mem::physical_memory_bytes` and
//! `bmb_gpu::device_info` so `bmb verify` and `bmb doctor` report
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
    /// The backend in use: the compiled one if its device opened, else `none`.
    pub gpu_backend: String,
    /// The backend this binary was built with (`compiled_gpu_backend`).
    pub gpu_compiled_backend: String,
    /// Why the compiled backend's device failed to open; `None` when it opened
    /// or when no backend was compiled in.
    pub gpu_init_error: Option<bmb_gpu::GpuError>,
    pub gpu_cores: Option<i32>,
    pub gpu_working_set_gib: Option<u64>,
    pub gpu_max_buffer_gib: Option<u64>,
    pub gpu_pageable_memory: Option<bool>,
    pub os: String,
    pub kernel: String,
}

/// Salted SHA-256 of a random per-install ID kept on this machine.
///
/// No hardware identifier (platform UUID, DMI UUID, serial) is read: a fixed-salt
/// hash of one would be linkable and, for low-entropy serials, reversible. The ID
/// is 32 random bytes written once to `$BMB_MACHINE_ID_FILE`, or
/// `$XDG_CONFIG_HOME/bmb/machine-id`, or `~/.config/bmb/machine-id`.
/// Deleting the file yields a new fingerprint; like every evidence field it is
/// self-reported, and reproduction independence also rests on the submitter's
/// account. Returns `unavailable` when the ID can be neither read nor created.
pub fn machine_fingerprint() -> String {
    match machine_id_path().and_then(|path| load_or_create_machine_id(&path)) {
        Some(id) => fingerprint_of(&id),
        None => "unavailable".to_owned(),
    }
}

fn fingerprint_of(id: &str) -> String {
    super::sha256_hex(format!("bmb-machine-fingerprint-v2\0{id}").as_bytes())
}

fn machine_id_path() -> Option<std::path::PathBuf> {
    if let Some(path) = std::env::var_os("BMB_MACHINE_ID_FILE") {
        return Some(path.into());
    }
    let config = std::env::var_os("XDG_CONFIG_HOME")
        .filter(|v| !v.is_empty())
        .map(std::path::PathBuf::from)
        .or_else(|| std::env::var_os("HOME").map(|h| std::path::PathBuf::from(h).join(".config")))?;
    Some(config.join("bmb").join("machine-id"))
}

fn is_machine_id(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f'))
}

fn load_or_create_machine_id(path: &std::path::Path) -> Option<String> {
    use std::io::{Read, Write};
    if let Ok(text) = std::fs::read_to_string(path) {
        let id = text.trim();
        return is_machine_id(id).then(|| id.to_owned());
    }
    let mut bytes = [0u8; 32];
    std::fs::File::open("/dev/urandom").ok()?.read_exact(&mut bytes).ok()?;
    let id: String = bytes.iter().map(|b| format!("{b:02x}")).collect();
    if let Some(dir) = path.parent() {
        std::fs::create_dir_all(dir).ok()?;
    }
    match std::fs::OpenOptions::new().write(true).create_new(true).open(path) {
        Ok(mut f) => {
            f.write_all(format!("{id}\n").as_bytes()).ok()?;
            Some(id)
        }
        // Another process created it first: use theirs.
        Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
            let text = std::fs::read_to_string(path).ok()?;
            let id = text.trim();
            is_machine_id(id).then(|| id.to_owned())
        }
        Err(_) => None,
    }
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

pub(crate) fn cpu_model() -> String {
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
    if let Some(bytes) = bmb_mem::physical_memory_bytes() {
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
    let compiled = compiled_gpu_backend();
    let (gpu_info, gpu_init_error) = match bmb_gpu::device_info(0) {
        Ok(info) => (Some(info), None),
        // Without a compiled backend every call is Unavailable: not a failure.
        Err(_) if compiled == "none" => (None, None),
        Err(e) => (None, Some(e)),
    };
    let gpu_backend = if gpu_info.is_some() { compiled } else { "none" }.to_owned();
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
        gpu_compiled_backend: compiled.to_owned(),
        gpu_init_error,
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
    #[test]
    fn machine_id_is_random_persistent_and_hashed() {
        let dir = std::env::temp_dir().join(format!("bmb-machine-id-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let path = dir.join("nested").join("machine-id");
        let first = load_or_create_machine_id(&path).expect("created");
        assert!(is_machine_id(&first));
        assert_eq!(load_or_create_machine_id(&path).as_deref(), Some(first.as_str()));
        let fp = fingerprint_of(&first);
        assert!(is_machine_id(&fp));
        assert_ne!(fp, first, "the stored ID itself is never published");
        std::fs::write(&path, "not-an-id\n").unwrap();
        assert_eq!(load_or_create_machine_id(&path), None);
        let _ = std::fs::remove_dir_all(&dir);
    }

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
        assert_eq!(h.gpu_compiled_backend, compiled_gpu_backend());
        if h.gpu_compiled_backend == "none" {
            assert_eq!(h.gpu_backend, "none");
            assert_eq!(h.gpu_init_error, None);
        }
        assert!(h.gpu.is_none() || h.gpu_init_error.is_none());
    }
}
