use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::{self, Write};
use std::os::unix::fs::MetadataExt;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

use crate::exit_status::{Error, Status};
use crate::verify::report::{Json, utc};

pub(crate) const FILE_NAME: &str = "run.json";
pub(crate) const NO_SUMMARY_FLAG: &str = "no-run-json";
const SCHEMA: &str = "bmb.run/1";
const TEMP_PREFIX: &str = ".bmb-run-json-";

/// Keep output-only switches out of existing SAM/VCF provenance.
pub(crate) fn pipeline_command_line() -> String {
    let flag = format!("--{NO_SUMMARY_FLAG}");
    std::env::args()
        .filter(|arg| arg != &flag)
        .collect::<Vec<_>>()
        .join(" ")
}

pub(crate) fn path_json(path: &Path) -> Json {
    Json::str(path.to_string_lossy())
}

pub(crate) fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut name = path.as_os_str().to_owned();
    name.push(suffix);
    name.into()
}

pub(crate) fn bytes_json(bytes: Option<u64>) -> Json {
    bytes
        .and_then(|n| i64::try_from(n).ok())
        .map_or(Json::Null, Json::Int)
}

fn file_json(path: &Path, bytes: Option<u64>) -> Json {
    Json::obj(vec![
        ("path", path_json(path)),
        ("bytes", bytes_json(bytes)),
    ])
}

fn now_utc() -> String {
    utc(SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_secs())
}

pub(crate) struct Stage {
    pub name: String,
    pub wall: Duration,
    pub peak_rss: Option<u64>,
}

pub(crate) struct Stages {
    rows: Vec<Stage>,
    current: String,
}

impl Default for Stages {
    fn default() -> Self {
        Self {
            rows: Vec::new(),
            current: "input-validation".into(),
        }
    }
}

impl Stages {
    pub fn begin(&mut self, name: impl Into<String>) {
        self.current = name.into();
    }

    pub fn record(&mut self, name: impl Into<String>, wall: Duration) {
        self.rows.push(Stage {
            name: name.into(),
            wall,
            peak_rss: bmb_mem::peak_rss_bytes(),
        });
    }

    pub fn rows(&self) -> &[Stage] {
        &self.rows
    }

    fn json(&self) -> Json {
        Json::Arr(
            self.rows
                .iter()
                .map(|row| {
                    Json::obj(vec![
                        ("name", Json::str(&row.name)),
                        ("seconds", Json::Num(row.wall.as_secs_f64())),
                    ])
                })
                .collect(),
        )
    }
}

#[derive(Clone)]
pub(crate) struct Device {
    pub backend: &'static str,
    pub name: String,
}

impl Device {
    pub fn cpu() -> Self {
        Self {
            backend: "cpu",
            name: crate::verify::host::cpu_model(),
        }
    }

    pub fn gpu() -> Option<Self> {
        let device = bmb_gpu::device_info(0).ok()?;
        Some(Self {
            backend: crate::verify::host::compiled_gpu_backend(),
            name: device.name,
        })
    }
}

type Inventory = BTreeMap<PathBuf, fs::Metadata>;

// Collect regular files only. Directory symlinks can refer outside the run or
// form cycles, and checkpoint/input symlinks are not new file contents.
fn inventory(root: &Path) -> Inventory {
    let mut files = BTreeMap::new();
    let mut dirs = vec![root.to_path_buf()];
    while let Some(dir) = dirs.pop() {
        let Ok(entries) = fs::read_dir(dir) else {
            continue;
        };
        for entry in entries.flatten() {
            let name = entry.file_name();
            if name == FILE_NAME || name.to_string_lossy().starts_with(TEMP_PREFIX) {
                continue;
            }
            let Ok(metadata) = entry.metadata() else {
                continue;
            };
            if metadata.is_dir() {
                dirs.push(entry.path());
            } else if metadata.is_file() {
                files.insert(entry.path(), metadata);
            }
        }
    }
    files
}

fn unchanged(before: &fs::Metadata, after: &fs::Metadata) -> bool {
    before.dev() == after.dev()
        && before.ino() == after.ino()
        && before.len() == after.len()
        && before.modified().ok() == after.modified().ok()
        && (before.ctime(), before.ctime_nsec()) == (after.ctime(), after.ctime_nsec())
}

#[derive(Default)]
pub(crate) struct Execution {
    pub requested: String,
    pub planned: Option<&'static str>,
    pub observed: Option<&'static str>,
    pub fallback: Option<&'static str>,
}

impl Execution {
    pub fn select(&mut self, gpu_enabled: bool, compiled: &'static str, probe: impl FnOnce() -> Option<Device>) -> Device {
        let device = if gpu_enabled {
            probe().unwrap_or_else(Device::cpu)
        } else {
            Device::cpu()
        };
        let backend = device.backend;
        self.planned = Some(backend);
        self.fallback = match (self.requested.as_str(), backend) {
            ("cpu", "cpu") => None,
            (_, "cpu") if compiled == "none" => Some("cpu-only-build"),
            (_, "cpu") if gpu_enabled => Some("gpu-unavailable"),
            ("auto", "cpu") => self.fallback,
            (_, "cpu") => Some("gpu-disabled-for-stages"),
            ("auto" | "gpu", _) => None,
            (wanted, actual) if wanted != actual => Some("backend-overridden"),
            _ => None,
        };
        device
    }

    fn observe(&mut self, gpu: bool, completed: bool, compiled: &'static str) {
        if gpu {
            self.observed = Some(compiled);
            self.fallback = match self.requested.as_str() {
                "auto" | "gpu" => None,
                wanted if wanted == compiled => None,
                _ => Some("backend-overridden"),
            };
        } else if completed {
            self.observed = Some("cpu");
            if self.planned.is_some_and(|p| p != "cpu") {
                self.fallback = Some("no-gpu-work-observed");
            }
        }
    }
}

pub(crate) struct Run {
    outdir: PathBuf,
    before: Option<Inventory>,
    pipeline: &'static str,
    caller: Option<&'static str>,
    track: Option<&'static str>,
    reference: Option<PathBuf>,
    pub contigs: Option<bmb_dv::index::ContigSummary>,
    inputs: BTreeSet<PathBuf>,
    started: Instant,
    start_utc: String,
    pub stages: Stages,
    pub device: Option<Device>,
    pub execution: Execution,
    pub profile: Option<String>,
}

impl Run {
    pub fn new(
        outdir: &Path,
        enabled: bool,
        pipeline: &'static str,
        caller: Option<&'static str>,
        track: Option<&'static str>,
        reference: Option<&Path>,
    ) -> Self {
        let started = Instant::now();
        let start_utc = now_utc();
        Self {
            before: enabled.then(|| inventory(outdir)),
            outdir: outdir.to_owned(),
            pipeline,
            caller,
            track,
            reference: reference.map(Path::to_owned),
            contigs: None,
            inputs: BTreeSet::new(),
            started,
            start_utc,
            stages: Stages::default(),
            device: None,
            execution: Execution { requested: "auto".into(), ..Execution::default() },
            profile: std::env::var("BMB_PROFILE_APPLIED").ok(),
        }
    }

    pub fn report(&self, mut fields: Vec<(&'static str, Json)>) -> Json {
        if self.pipeline == "germline" {
            fields.extend([
                ("requested_backend", Json::str(&self.execution.requested)),
                ("planned_backend", Json::opt_str(self.execution.planned)),
                ("observed_backend", Json::opt_str(self.execution.observed)),
                ("fallback_reason", Json::opt_str(self.execution.fallback)),
                ("verification_scope", Json::str("none")),
            ]);
        }
        fields.push(("verification", Json::str("not-run")));
        if let Some(s) = &self.contigs {
            fn strings(values: &[String]) -> Json {
                Json::Arr(values.iter().map(Json::str).collect())
            }
            fn group(g: &bmb_dv::index::ContigGroup) -> Json {
                Json::obj(vec![
                    ("count", Json::Int(g.names.len() as i64)),
                    ("bp", bytes_json(Some(g.bp))),
                    ("names", strings(&g.names)),
                ])
            }
            fields.push(("contigs", Json::obj(vec![
                ("called", group(&s.called)),
                ("alt_hla", group(&s.alt_hla)),
                ("dropped", group(&s.dropped)),
                ("grch38_length_mismatches", strings(&s.length_mismatches)),
                ("warnings", strings(&s.warnings)),
            ])));
        }
        Json::obj(fields)
    }

    pub fn inputs(&mut self, paths: impl IntoIterator<Item = impl AsRef<Path>>) {
        self.inputs
            .extend(paths.into_iter().map(|path| path.as_ref().to_owned()));
    }

    pub fn finish(mut self, command: &str, result: Result<(), Error>) -> ExitCode {
        if self.pipeline == "germline" && self.device.is_some() {
            self.execution.observe(
                bmb_gpu::pipeline_used_gpu(),
                result.is_ok() && self.caller == Some("gatk"),
                crate::verify::host::compiled_gpu_backend(),
            );
        }
        if let Some(device) = self.device.as_mut()
            && device.backend == "cpu"
            && bmb_gpu::pipeline_used_gpu()
            && let Some(gpu) = Device::gpu()
        {
            *device = gpu;
        }
        let status = result.as_ref().map_or_else(
            |e| {
                eprintln!("{command}: {}", e.message);
                e.status
            },
            |()| Status::Ok,
        );
        if let Some(before) = &self.before
            && let Err(error) = self.write(before, status, result.err().as_ref())
        {
            eprintln!(
                "{command}: cannot write {}: {error}",
                self.outdir.join(FILE_NAME).display()
            );
            return if status == Status::Ok {
                Status::Runtime
            } else {
                status
            }
            .into();
        }
        status.into()
    }

    fn write(&self, before: &Inventory, status: Status, error: Option<&Error>) -> io::Result<()> {
        let finish_utc = now_utc();
        let wall = self.started.elapsed();
        let peak = bmb_mem::peak_rss_bytes();
        let outputs = inventory(&self.outdir)
            .into_iter()
            .filter(|(path, meta)| !before.get(path).is_some_and(|old| unchanged(old, meta)))
            .map(|(path, meta)| file_json(&path, Some(meta.len())))
            .collect();
        let inputs = self
            .inputs
            .iter()
            .map(|path| {
                file_json(
                    path,
                    fs::metadata(path)
                        .ok()
                        .filter(fs::Metadata::is_file)
                        .map(|meta| meta.len()),
                )
            })
            .collect();
        let device = self.device.as_ref();
        let json = self.report(vec![
            ("schema", Json::str(SCHEMA)),
            ("bmb_version", Json::str(env!("CARGO_PKG_VERSION"))),
            ("git_commit", Json::opt_str(option_env!("BMB_COMMIT"))),
            (
                "argv",
                Json::Arr(
                    std::env::args_os()
                        .map(|arg| Json::str(arg.to_string_lossy()))
                        .collect(),
                ),
            ),
            ("pipeline", Json::str(self.pipeline)),
            ("caller", Json::opt_str(self.caller)),
            ("track", Json::opt_str(self.track)),
            ("device", Json::opt_str(device.map(|d| d.name.as_str()))),
            ("backend", Json::opt_str(device.map(|d| d.backend))),
            ("profile", Json::opt_str(self.profile.as_deref())),
            ("inputs", Json::Arr(inputs)),
            (
                "reference",
                self.reference.as_deref().map_or(Json::Null, path_json),
            ),
            ("started_utc", Json::str(&self.start_utc)),
            ("finished_utc", Json::str(finish_utc)),
            ("wall_seconds", Json::Num(wall.as_secs_f64())),
            ("stages", self.stages.json()),
            ("peak_rss_bytes", bytes_json(peak)),
            ("outputs", Json::Arr(outputs)),
            (
                "status",
                Json::str(if status == Status::Ok { "ok" } else { "failed" }),
            ),
            ("exit_code", Json::Int(status as i64)),
            (
                "failing_stage",
                Json::opt_str(error.map(|_| self.stages.current.as_str())),
            ),
            ("error", Json::opt_str(error.map(|e| e.message.as_str()))),
        ]);
        fs::create_dir_all(&self.outdir)?;
        let serial = self.started.elapsed().as_nanos();
        let temporary = self
            .outdir
            .join(format!("{TEMP_PREFIX}{}-{serial}", std::process::id()));
        let mut file = fs::OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(&temporary)?;
        let result = file
            .write_all(json.render().as_bytes())
            .and_then(|()| fs::rename(&temporary, self.outdir.join(FILE_NAME)));
        if result.is_err() {
            let _ = fs::remove_file(temporary);
        }
        result
    }
}

pub(crate) fn readable_file(path: &Path) -> io::Result<u64> {
    let result = (|| {
        // Check metadata before opening so a FIFO never blocks a preflight.
        if !fs::metadata(path)?.is_file() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "expected a regular file",
            ));
        }
        Ok(fs::File::open(path)?.metadata()?.len())
    })();
    result.map_err(|e: io::Error| io::Error::new(e.kind(), format!("{}: {e}", path.display())))
}

pub(crate) fn check_inputs(run: &mut Run, paths: &[PathBuf]) -> Result<(), Error> {
    run.inputs(paths);
    paths
        .iter()
        .try_for_each(|path| readable_file(path).map(|_| ()))
        .map_err(Error::input)
}

pub(crate) fn star_index_files(dir: &Path) -> impl Iterator<Item = PathBuf> {
    [
        "genomeParameters.txt",
        "Genome",
        "SA",
        "SAindex",
        "chrName.txt",
        "chrLength.txt",
        "chrStart.txt",
    ]
    .into_iter()
    .map(|name| dir.join(name))
    .chain(
        [dir.join("sjdbInfo.txt")]
            .into_iter()
            .filter(|path| path.exists()),
    )
}

#[test]
fn execution_distinguishes_probe_failure_and_kernel_use() {
    let mut execution = Execution { requested: "metal".into(), ..Execution::default() };
    let device = execution.select(true, "metal", || None);
    assert_eq!(device.backend, "cpu");
    assert_eq!(execution.fallback, Some("gpu-unavailable"));
    execution.observe(false, false, "metal");
    assert_eq!(execution.observed, None);
    execution.observe(false, true, "metal");
    assert_eq!(execution.observed, Some("cpu"));
    assert_eq!(execution.fallback, Some("gpu-unavailable"));

    execution.select(true, "metal", || Some(Device { backend: "metal", name: "test".into() }));
    execution.observe(false, true, "metal");
    assert_eq!(execution.fallback, Some("no-gpu-work-observed"));
    execution.observe(true, false, "metal");
    assert_eq!(execution.observed, Some("metal"));
    assert_eq!(execution.fallback, None);
}
