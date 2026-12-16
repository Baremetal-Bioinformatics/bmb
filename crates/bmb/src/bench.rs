//! `bmb bench`: run a standardized workload with a hardware profile, verify
//! exactness against a digest manifest, and emit a SHA-256-sealed
//! `bmb-evidence/2` JSON report + Markdown summary card.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode, Stdio};
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use clap::{Args, ValueEnum};
use bmb_gate::ArtifactDigest;

use crate::doctor::{self, HardwareProfile};
use crate::energy::{EnergyOutcome, EnergyReport, EnergySampler};
use crate::evidence;
use crate::quick_fixture;
use crate::verify::{
    self,
    descriptor::{Descriptor, SAREK_GERMLINE},
    gate::{self, ArtifactResult, Roots, Status},
    host,
    report::{self, Json, Verdict},
};

pub const EVIDENCE_SCHEMA: &str = "bmb-evidence/2";

/// Embedded canonical manifest for `quick-synthetic-v1`, populated once generated.
const QUICK_MANIFEST: &str = include_str!("../../../reference/quick-synthetic-v1.digest.tsv");

#[derive(Copy, Clone, Debug, PartialEq, Eq, ValueEnum)]
pub enum Tier {
    /// Zero-download 32 KiB synthetic mini-genome (~1-3 s on any laptop).
    Quick,
    /// Check a user-supplied dataset against a committed digest manifest.
    Manifest,
}

#[derive(Args)]
pub struct BenchArgs {
    /// Benchmark tier (`quick` needs no external downloads).
    #[arg(long, value_enum, default_value_t = Tier::Quick)]
    pub tier: Tier,
    /// Hardware profile id, `.tsv` path, or `auto` (default: auto-detect).
    #[arg(long, default_value = "auto")]
    pub profile: String,
    /// Write the sealed `bmb-evidence/2` JSON report to this path.
    #[arg(long)]
    pub out: Option<PathBuf>,
    /// Working directory for the run (defaults to a fresh directory under temp_dir).
    #[arg(long)]
    pub workdir: Option<PathBuf>,
    /// Keep the working directory after a PASS.
    #[arg(long)]
    pub keep_work: bool,
    /// Override thread count passed to `bmb run`.
    #[arg(long)]
    pub threads: Option<usize>,
    /// Sample power/energy (`powermetrics` on macOS, `nvidia-smi`/RAPL/`hwmon` on Linux)
    /// and record Watt-hours + average/peak watts in the sealed evidence report.
    #[arg(long)]
    pub energy: bool,
    /// Attach external wall-meter energy in Watt-hours for the timed run.
    #[arg(long, value_parser = parse_wall_meter_wh, allow_hyphen_values = true)]
    pub wall_meter_wh: Option<f64>,
    /// Add a note about the external wall-meter measurement.
    #[arg(long, requires = "wall_meter_wh")]
    pub wall_meter_note: Option<String>,
    /// With `--tier manifest`: digest manifest `.tsv` to verify against.
    #[arg(long)]
    pub manifest: Option<PathBuf>,
    /// With `--tier manifest`: R1 FASTQ.
    #[arg(long)]
    pub fastq1: Option<PathBuf>,
    /// With `--tier manifest`: R2 FASTQ.
    #[arg(long)]
    pub fastq2: Option<PathBuf>,
    /// With `--tier manifest`: iGenomes reference directory.
    #[arg(long)]
    pub reference: Option<PathBuf>,
    /// With `--tier manifest`: target BED.
    #[arg(long)]
    pub targets: Option<PathBuf>,
    /// With `--tier manifest`: sample identity (`SM`).
    #[arg(long)]
    pub sample: Option<String>,
    /// With `--tier manifest`: published prefix (`LB`).
    #[arg(long)]
    pub prefix: Option<String>,
    /// With `--tier manifest`: read-group `DS:` override.
    #[arg(long)]
    pub read_group_ds: Option<String>,
    /// With `--tier manifest`: scatter-order file.
    #[arg(long)]
    pub scatter_order: Option<PathBuf>,
    /// Maintainer utility: write freshly computed digests to this path instead of gating.
    #[arg(long, hide = true)]
    pub write_manifest: Option<PathBuf>,
}

fn parse_wall_meter_wh(value: &str) -> Result<f64, &'static str> {
    match value.parse::<f64>() {
        Ok(wh) if wh.is_finite() && wh > 0.0 => Ok(wh),
        _ => Err("expected a positive finite number of Watt-hours"),
    }
}

struct WallMeterReading<'a> {
    wh: f64,
    avg_watts: f64,
    note: Option<&'a str>,
}

#[derive(Debug, Clone)]
struct StageTiming {
    name: String,
    wall_s: f64,
}

fn parse_stages_tsv(path: &Path) -> io::Result<(Vec<StageTiming>, Option<f64>, Option<f64>)> {
    let text = fs::read_to_string(path)?;
    let mut stages = Vec::new();
    let mut total_s = None;
    let mut max_rss_gb: Option<f64> = None;
    for (i, line) in text.lines().enumerate() {
        if i == 0 || line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 2 {
            continue;
        }
        let wall_s: f64 = cols[1].parse().unwrap_or(0.0);
        let peak_rss_gb: Option<f64> = cols.get(2).and_then(|s| s.parse().ok());
        if let Some(rss) = peak_rss_gb {
            max_rss_gb = Some(max_rss_gb.map_or(rss, |cur| cur.max(rss)));
        }
        if cols[0].eq_ignore_ascii_case("total") {
            total_s = Some(wall_s);
        } else {
            stages.push(StageTiming {
                name: cols[0].to_owned(),
                wall_s,
            });
        }
    }
    Ok((stages, total_s, max_rss_gb))
}

fn parse_manifest(text: &str) -> Result<BTreeMap<String, ArtifactDigest>, String> {
    let mut out = BTreeMap::new();
    for (lineno, raw) in text.lines().enumerate() {
        let line = raw.trim_matches(' ');
        if line.trim().is_empty() || line.trim_start().starts_with('#') || line == "artifact\tsha256\tcount" {
            continue;
        }
        let n = lineno + 1;
        let mut cols = line.split('\t');
        let (Some(key), Some(hash), Some(value), None) =
            (cols.next(), cols.next(), cols.next(), cols.next())
        else {
            return Err(format!("manifest line {n}: expected 3 tab columns"));
        };
        if key.trim().is_empty() {
            return Err(format!("manifest line {n}: empty artifact key"));
        }
        if hash.len() != 64 || !hash.bytes().all(|b| b.is_ascii_hexdigit()) {
            return Err(format!("manifest line {n}: expected SHA-256 with 64 hex digits"));
        }
        let count = value.parse::<u64>().ok()
            .filter(|_| value.bytes().all(|b| b.is_ascii_digit()))
            .ok_or_else(|| format!("manifest line {n}: bad count `{value}`"))?;
        let digest = ArtifactDigest { sha256: hash.to_ascii_lowercase(), count };
        if out.insert(key.to_owned(), digest).is_some() {
            return Err(format!("manifest line {n}: duplicate artifact `{key}`"));
        }
    }
    if out.is_empty() {
        return Err(format!("manifest line {}: empty manifest (no artifacts)", text.lines().count() + 1));
    }
    Ok(out)
}

fn digest_run(d: &Descriptor, run_dir: &Path, prefix: &str) -> io::Result<BTreeMap<String, ArtifactDigest>> {
    let roots = Roots {
        run: Some(run_dir.to_path_buf()),
        ..Default::default()
    };
    let mut jobs = Vec::new();
    for spec in &d.artifacts {
        for p in gate::artifact_files(spec, &spec.bmb, &roots, prefix, "L1")?.into_values() {
            jobs.push((spec.comparator, p));
        }
    }
    let digested = gate::Digested::all(jobs);
    let mut out = BTreeMap::new();
    for spec in &d.artifacts {
        let ours = gate::artifact_files(spec, &spec.bmb, &roots, prefix, "L1")?;
        for (name, path) in ours {
            let dig = digested.take(spec.comparator, &path)?;
            out.insert(name, dig);
        }
    }
    Ok(out)
}

fn gate_against(
    d: &Descriptor,
    golden: &BTreeMap<String, ArtifactDigest>,
    run_dir: &Path,
    prefix: &str,
) -> io::Result<Vec<ArtifactResult>> {
    let roots = Roots {
        run: Some(run_dir.to_path_buf()),
        ..Default::default()
    };
    let mut jobs = Vec::new();
    for spec in &d.artifacts {
        for p in gate::artifact_files(spec, &spec.bmb, &roots, prefix, "L1")?.into_values() {
            jobs.push((spec.comparator, p));
        }
    }
    let digested = gate::Digested::all(jobs);
    let mut out = Vec::new();
    let mut seen = BTreeSet::new();
    for spec in &d.artifacts {
        let ours = gate::artifact_files(spec, &spec.bmb, &roots, prefix, "L1")?;
        let mut names: Vec<String> = ours.keys().cloned().collect();
        let in_group = |n: &str| match spec.group() {
            Some(g) => n.strip_prefix(g).is_some_and(|r| r.starts_with('/')),
            None => n == spec.name,
        };
        names.extend(golden.keys().filter(|n| in_group(n)).cloned());
        names.sort();
        names.dedup();
        for name in names {
            seen.insert(name.clone());
            let nd_result = ours.get(&name).map(|p| digested.take(spec.comparator, p));
            let unreadable = match &nd_result {
                Some(Err(e)) => Some(format!("bmb file unreadable: {e}")),
                _ => None,
            };
            let nd = nd_result.and_then(Result::ok);
            let gd = golden.get(&name).cloned();
            let status = match (&gd, &nd) {
                (Some(_), None) if ours.contains_key(&name) => Status::Unreadable,
                (Some(a), Some(b)) if a.count == 0 || b.count == 0 => Status::Empty,
                (Some(a), Some(b)) if a == b => Status::Pass,
                (Some(_), Some(_)) => Status::Fail,
                _ => Status::Missing,
            };
            out.push(ArtifactResult {
                first_difference: match (status, unreadable) {
                    (_, Some(why)) => Some(gate::Difference {
                        index: None,
                        detail: why,
                    }),
                    (Status::Fail, None) => Some(gate::Difference {
                        index: None,
                        detail: "digest differs from manifest".to_owned(),
                    }),
                    _ => None,
                },
                name,
                comparator: spec.comparator,
                normalization: spec.normalization.clone(),
                reference: gd,
                bmb: nd,
                status,
            });
        }
    }
    if let Some(extra) = golden.keys().find(|k| !seen.contains(*k)) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("manifest artifact {extra} is not in descriptor"),
        ));
    }
    Ok(out)
}

fn format_manifest_tsv(digests: &BTreeMap<String, ArtifactDigest>) -> String {
    let mut s = String::from("# bmb quick-synthetic-v1 canonical digest manifest\n");
    s.push_str("artifact\tsha256\tcount\n");
    for (name, d) in digests {
        s.push_str(&format!("{name}\t{}\t{}\n", d.sha256, d.count));
    }
    s
}

fn energy_evidence(
    telemetry: Option<&EnergyReport>,
    wall_meter: Option<&WallMeterReading<'_>>,
) -> (Option<&'static str>, Json) {
    let telemetry = telemetry.and_then(|e| e.source_class().map(|class| (class, e)));
    if let Some(wall) = wall_meter {
        let mut fields = vec![
            ("source", Json::str("external wall meter")),
            ("attached", Json::str("user")),
            ("wh", Json::PreciseNum(wall.wh)),
            ("avg_watts", Json::PreciseNum(wall.avg_watts)),
        ];
        if let Some(note) = wall.note {
            fields.push(("note", Json::str(note)));
        }
        if let Some((class, reading)) = telemetry {
            let mut secondary = telemetry_fields(reading);
            secondary.push(("energy_source_class", Json::str(class)));
            fields.push(("telemetry", Json::obj(secondary)));
        }
        (Some("wall-meter"), Json::obj(fields))
    } else if let Some((class, reading)) = telemetry {
        (Some(class), Json::obj(telemetry_fields(reading)))
    } else {
        (None, Json::Null)
    }
}

fn telemetry_fields(e: &EnergyReport) -> Vec<(&'static str, Json)> {
    let mut fields = vec![
        ("source", Json::str(&e.source)),
        ("wh", Json::Num(e.wh)),
        ("avg_watts", Json::Num(e.avg_watts)),
        ("peak_watts", e.peak_watts.map_or(Json::Null, Json::Num)),
        ("samples", Json::Int(e.samples as i64)),
    ];
    for (key, value) in [
        ("gpu_wh", e.gpu_wh),
        ("gpu_avg_watts", e.gpu_avg_watts),
        ("gpu_peak_watts", e.gpu_peak_watts),
        ("cpu_rapl_wh", e.cpu_rapl_wh),
    ] {
        if let Some(v) = value {
            fields.push((key, Json::Num(v)));
        }
    }
    fields
}

#[allow(clippy::too_many_arguments)]
fn build_evidence_json(
    now: u64,
    descriptor: &Descriptor,
    host: &host::Host,
    profile: &HardwareProfile,
    tier_name: &str,
    pairs: Option<u64>,
    manifest_name: &str,
    manifest_sha256: &str,
    wall_s: f64,
    peak_rss_gb: Option<f64>,
    energy: Option<&EnergyReport>,
    wall_meter: Option<&WallMeterReading<'_>>,
    stages: &[StageTiming],
    artifacts: &[ArtifactResult],
    verdict: Verdict,
    reason: &str,
) -> (String, String) {
    let features: Vec<Json> = [
        cfg!(feature = "cuda").then_some(if cfg!(feature = "hip") { "hip" } else { "cuda" }),
        cfg!(feature = "metal").then_some("metal"),
        cfg!(feature = "mimalloc").then_some("mimalloc"),
    ]
    .into_iter()
    .flatten()
    .map(Json::str)
    .collect();

    let count = |s: Status| artifacts.iter().filter(|r| r.status == s).count() as i64;
    let summary = Json::obj(vec![
        ("artifacts", Json::Int(artifacts.len() as i64)),
        ("pass", Json::Int(count(Status::Pass))),
        ("fail", Json::Int(count(Status::Fail))),
        ("missing", Json::Int(count(Status::Missing))),
        ("empty", Json::Int(count(Status::Empty))),
        ("unreadable", Json::Int(count(Status::Unreadable))),
    ]);

    let stages_json = Json::Obj(
        stages
            .iter()
            .map(|s| (s.name.clone(), Json::Num(s.wall_s)))
            .collect(),
    );

    let (energy_source_class, energy_json) = energy_evidence(energy, wall_meter);
    let mut fields = vec![("schema", Json::str(EVIDENCE_SCHEMA))];
    fields.extend(evidence::identity_fields(
        descriptor, host, Some(tier_name), Some(manifest_sha256), energy_source_class,
    ));
    fields.extend([
        ("verdict", Json::str(verdict.name())),
        ("verdict_reason", Json::str(reason)),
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
        (
            "host",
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
                (
                    "gpu_cores",
                    host.gpu_cores.map_or(Json::Null, |n| Json::Int(n as i64)),
                ),
                ("os", Json::str(&host.os)),
                ("kernel", Json::str(&host.kernel)),
            ]),
        ),
        (
            "profile",
            Json::obj(vec![
                ("id", Json::str(&profile.id)),
                ("backend", Json::str(&profile.backend)),
                ("status", Json::str(&profile.status)),
                ("sha256", Json::str(&profile.sha256)),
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
            ]),
        ),
        (
            "workload",
            Json::obj(vec![
                ("tier", Json::str(tier_name)),
                ("pairs", pairs.map_or(Json::Null, |p| Json::Int(p as i64))),
                ("manifest", Json::str(manifest_name)),
                ("manifest_sha256", Json::str(manifest_sha256)),
            ]),
        ),
        (
            "metrics",
            Json::obj(vec![
                ("wall_s", Json::Num(wall_s)),
                ("peak_rss_gb", peak_rss_gb.map_or(Json::Null, Json::Num)),
                ("energy", energy_json),
                ("stages_s", stages_json),
            ]),
        ),
        ("summary", summary),
        (
            "artifacts",
            Json::Arr(artifacts.iter().map(report::artifact_json).collect()),
        ),
        ("report_sha256", Json::str("")),
    ]);
    report::seal(Json::obj(fields))
}

pub fn run(args: &BenchArgs) -> ExitCode {
    let host = host::probe();
    let profile = match doctor::resolve_profile(&args.profile, &host) {
        Ok(p) => p,
        Err(e) => {
            eprintln!("bench: {e}");
            return ExitCode::FAILURE;
        }
    };
    let descriptor = match Descriptor::parse(SAREK_GERMLINE) {
        Ok(d) => d,
        Err(e) => {
            eprintln!("bench: internal descriptor error: {e}");
            return ExitCode::FAILURE;
        }
    };

    let now = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_secs());

    let own_workdir = args.workdir.is_none();
    let workdir = args.workdir.clone().unwrap_or_else(|| {
        std::env::temp_dir().join(format!("bmb-bench-{}-{now}", std::process::id()))
    });
    if let Err(e) = fs::create_dir_all(&workdir) {
        eprintln!("bench: cannot create {}: {e}", workdir.display());
        return ExitCode::FAILURE;
    }

    let (
        tier_name,
        fastq1,
        fastq2,
        reference,
        targets,
        sample,
        prefix,
        rg_ds,
        scatter_order,
        pairs,
        manifest_name,
        manifest_text,
        min_vcf_records,
    ) = match args.tier {
        Tier::Quick => {
            let gen_start = Instant::now();
            let fx = match quick_fixture::generate(&workdir.join("fixture")) {
                Ok(fx) => fx,
                Err(e) => {
                    eprintln!("bench: failed generating quick fixture: {e}");
                    return ExitCode::FAILURE;
                }
            };
            eprintln!(
                "bench: generated {} ({} pairs) in {:.2}s",
                quick_fixture::FIXTURE_ID,
                fx.pairs,
                gen_start.elapsed().as_secs_f64()
            );
            (
                quick_fixture::FIXTURE_ID.to_owned(),
                fx.fastq1,
                fx.fastq2,
                fx.reference,
                fx.targets,
                quick_fixture::SAMPLE_NAME.to_owned(),
                quick_fixture::PREFIX_NAME.to_owned(),
                Some(quick_fixture::READ_GROUP_DS.to_owned()),
                None,
                Some(fx.pairs),
                "quick-synthetic-v1.digest.tsv".to_owned(),
                QUICK_MANIFEST.to_owned(),
                10u64,
            )
        }
        Tier::Manifest => {
            let req = |opt: &Option<PathBuf>, flag: &str| {
                opt.clone()
                    .ok_or_else(|| format!("--tier manifest requires {flag}"))
            };
            let manifest_path = match req(&args.manifest, "--manifest") {
                Ok(p) => p,
                Err(e) => {
                    eprintln!("bench: {e}");
                    return ExitCode::FAILURE;
                }
            };
            let fastq1 = match req(&args.fastq1, "--fastq1") {
                Ok(p) => p,
                Err(e) => {
                    eprintln!("bench: {e}");
                    return ExitCode::FAILURE;
                }
            };
            let fastq2 = match req(&args.fastq2, "--fastq2") {
                Ok(p) => p,
                Err(e) => {
                    eprintln!("bench: {e}");
                    return ExitCode::FAILURE;
                }
            };
            let reference = match req(&args.reference, "--reference") {
                Ok(p) => p,
                Err(e) => {
                    eprintln!("bench: {e}");
                    return ExitCode::FAILURE;
                }
            };
            let targets = match req(&args.targets, "--targets") {
                Ok(p) => p,
                Err(e) => {
                    eprintln!("bench: {e}");
                    return ExitCode::FAILURE;
                }
            };
            let text = match fs::read_to_string(&manifest_path) {
                Ok(t) => t,
                Err(e) => {
                    eprintln!("bench: reading {}: {e}", manifest_path.display());
                    return ExitCode::FAILURE;
                }
            };
            let name = manifest_path
                .file_name()
                .map(|n| n.to_string_lossy().into_owned())
                .unwrap_or_else(|| manifest_path.display().to_string());
            let tier_label = name
                .strip_suffix(".digest.tsv")
                .unwrap_or(&name)
                .to_owned();
            (
                tier_label,
                fastq1,
                fastq2,
                reference,
                targets,
                args.sample.clone().unwrap_or_else(|| "BENCH_S1".to_owned()),
                args.prefix.clone().unwrap_or_else(|| "S1".to_owned()),
                args.read_group_ds.clone(),
                args.scatter_order.clone(),
                None,
                name,
                text,
                200u64,
            )
        }
    };

    let golden = if args.write_manifest.is_some() {
        BTreeMap::new()
    } else {
        match parse_manifest(&manifest_text) {
            Ok(g) => g,
            Err(e) => {
                eprintln!("bench: {e}");
                return ExitCode::FAILURE;
            }
        }
    };

    let run_dir = workdir.join("run");
    let exe = match std::env::current_exe() {
        Ok(p) => p,
        Err(e) => {
            eprintln!("bench: cannot locate bmb binary: {e}");
            return ExitCode::FAILURE;
        }
    };

    let threads = args.threads.unwrap_or(host.cores).max(1);
    let mut cmd = Command::new(&exe);
    cmd.arg("run")
        .arg("--fastq1")
        .arg(&fastq1)
        .arg("--fastq2")
        .arg(&fastq2)
        .arg("--reference")
        .arg(&reference)
        .arg("--targets")
        .arg(&targets)
        .arg("--outdir")
        .arg(&run_dir)
        .arg("--sample")
        .arg(&sample)
        .arg("--prefix")
        .arg(&prefix)
        .arg("--threads")
        .arg(threads.to_string())
        .arg("--write-intermediates")
        .arg("--save-mapped")
        .arg("true")
        .arg("--save-output-as-bam")
        .arg("true");

    // Quick tier uses SA interval 0 (no 15 GB dense-SA cache on a 32 KiB genome).
    let interval = if args.tier == Tier::Quick {
        "0".to_owned()
    } else {
        profile
            .flag_value("--dense-sa-interval")
            .unwrap_or("0")
            .to_owned()
    };
    cmd.arg("--dense-sa-interval").arg(&interval);
    if interval != "0" {
        cmd.arg("--dense-sa-cache")
            .arg(workdir.join(format!("sa{interval}.nsa")));
    }
    if profile.flag_value("--spill-prep") == Some("true") && args.tier != Tier::Quick {
        cmd.arg("--spill-prep");
    }
    if let Some(ds) = &rg_ds {
        cmd.arg("--read-group-ds").arg(ds);
    }
    if let Some(so) = &scatter_order {
        cmd.arg("--scatter-order").arg(so);
    }
    for (k, v) in &profile.env {
        if std::env::var_os(k).is_none() {
            cmd.env(k, v);
        }
    }
    cmd.env("BMB_PROFILE_APPLIED", &profile.id);
    // The child sees the resolved profile environment, not the original request.
    cmd.env("BMB_BENCH_REQUESTED_BACKEND", match args.profile.as_str() {
        "auto" => "auto",
        _ if profile.backend == "none" => "cpu",
        _ => &profile.backend,
    });
    cmd.stdout(Stdio::null());
    let log_path = workdir.join("bmb-run.log");
    let log_file = match fs::File::create(&log_path) {
        Ok(f) => f,
        Err(e) => {
            eprintln!("bench: cannot create {}: {e}", log_path.display());
            return ExitCode::FAILURE;
        }
    };
    cmd.stderr(Stdio::from(log_file));

    if cfg!(debug_assertions) {
        eprintln!("bench: note: running a debug build; rebuild with --release for official leaderboard timings");
    }
    eprintln!(
        "bench: running tier `{tier_name}` with profile `{}` ({threads} threads)...",
        profile.id
    );
    let sampler = args.energy.then(EnergySampler::start);
    let started = Instant::now();
    let status = match cmd.status() {
        Ok(s) => s,
        Err(e) => {
            if let Some(s) = sampler {
                let _ = s.finish();
            }
            eprintln!("bench: failed to launch bmb run: {e}");
            return ExitCode::FAILURE;
        }
    };
    let measured_wall_s = started.elapsed().as_secs_f64();
    let energy_report = match sampler.map(EnergySampler::finish) {
        Some(EnergyOutcome::Measured(rep)) if rep.source_class().is_some() => Some(rep),
        Some(EnergyOutcome::Measured(rep)) => {
            eprintln!("bench: energy telemetry skipped: unclassified source {}", rep.source);
            None
        }
        Some(EnergyOutcome::Unavailable(why)) => {
            eprintln!("bench: energy telemetry skipped: {why}");
            None
        }
        None => None,
    };
    if !status.success() {
        eprintln!(
            "bench: `bmb run` failed ({status}); see {}",
            log_path.display()
        );
        if let Ok(log) = fs::read_to_string(&log_path) {
            for line in log.lines().rev().take(20).collect::<Vec<_>>().into_iter().rev() {
                eprintln!("  {line}");
            }
        }
        return ExitCode::FAILURE;
    }

    if let Some(dest) = &args.write_manifest {
        match digest_run(&descriptor, &run_dir, &prefix) {
            Ok(digests) => {
                let text = format_manifest_tsv(&digests);
                if let Err(e) = fs::write(dest, &text) {
                    eprintln!("bench: writing {}: {e}", dest.display());
                    return ExitCode::FAILURE;
                }
                println!(
                    "wrote {} artifact digests to {}",
                    digests.len(),
                    dest.display()
                );
                if own_workdir && !args.keep_work {
                    let _ = fs::remove_dir_all(&workdir);
                }
                return ExitCode::SUCCESS;
            }
            Err(e) => {
                eprintln!("bench: digesting run: {e}");
                return ExitCode::FAILURE;
            }
        }
    }

    let manifest_sha256 = verify::sha256_hex(manifest_text.as_bytes());
    let artifacts = match gate_against(&descriptor, &golden, &run_dir, &prefix) {
        Ok(a) => a,
        Err(e) => {
            eprintln!("bench: gate failed: {e}");
            return ExitCode::FAILURE;
        }
    };
    let (verdict, reason) = report::verdict(&artifacts, min_vcf_records);
    let (stages, reported_total_s, peak_rss_gb) = parse_stages_tsv(&run_dir.join("stages.tsv"))
        .unwrap_or_else(|_| (Vec::new(), None, None));
    let wall_s = reported_total_s.unwrap_or(measured_wall_s);
    let wall_meter = if let Some(wh) = args.wall_meter_wh {
        let avg_watts = wh * (3600.0 / wall_s);
        if !avg_watts.is_finite() {
            eprintln!("bench: cannot derive finite average watts from --wall-meter-wh and wall_s");
            return ExitCode::FAILURE;
        }
        Some(WallMeterReading { wh, avg_watts, note: args.wall_meter_note.as_deref() })
    } else {
        None
    };

    let (json_text, seal_hash) = build_evidence_json(
        now,
        &descriptor,
        &host,
        &profile,
        &tier_name,
        pairs,
        &manifest_name,
        &manifest_sha256,
        wall_s,
        peak_rss_gb,
        energy_report.as_ref(),
        wall_meter.as_ref(),
        &stages,
        &artifacts,
        verdict,
        &reason,
    );

    if let Some(out_path) = &args.out {
        if let Some(parent) = out_path.parent()
            && !parent.as_os_str().is_empty()
        {
            let _ = fs::create_dir_all(parent);
        }
        if let Err(e) = fs::write(out_path, &json_text) {
            eprintln!("bench: writing {}: {e}", out_path.display());
            return ExitCode::FAILURE;
        }
    }

    // Print crisp summary card.
    println!();
    println!("bmb bench: {} — {reason}", verdict.name());
    println!("  Host:     {} ({} GiB, backend: {})", host.cpu, host.memory_gib, host.gpu_backend);
    println!("  Profile:  {} [{}]", profile.id, profile.status);
    println!("  Tier:     {tier_name}");
    println!(
        "  Time:     {:.2} s{}",
        wall_s,
        peak_rss_gb.map_or_else(String::new, |r| format!("  (peak RSS {:.2} GB)", r))
    );
    if let Some(wall) = &wall_meter {
        println!("  Energy:   {} Wh (avg {:.1} W, wall-meter, user attached)", wall.wh, wall.avg_watts);
    } else if let Some(e) = &energy_report {
        let peak_note = match (e.peak_watts, e.gpu_peak_watts) {
            (Some(p), _) => format!(", peak {p:.1} W"),
            (None, Some(gp)) => format!(", GPU peak {gp:.1} W"),
            (None, None) => String::new(),
        };
        println!(
            "  Energy:   {:.3} Wh (avg {:.1} W{peak_note}, {})",
            e.wh, e.avg_watts, e.source
        );
    }
    if !stages.is_empty() {
        let stage_line: Vec<String> = stages
            .iter()
            .map(|s| format!("{} {:.2}s", s.name, s.wall_s))
            .collect();
        println!("  Stages:   {}", stage_line.join(" · "));
    }
    println!("  Seal:     {}…", &seal_hash[..16]);
    if let Some(out_path) = &args.out {
        println!("  Evidence: {}", out_path.display());
    }

    if own_workdir && !args.keep_work && verdict == Verdict::Pass {
        let _ = fs::remove_dir_all(&workdir);
    }

    if verdict == report::Verdict::Pass {
        crate::exit_status::Status::Ok.into()
    } else {
        crate::exit_status::Status::Runtime.into()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_invalid_manifest_rows() {
        let hash = "A".repeat(64);
        let row = format!("x\t{hash}\t0");
        assert_eq!(parse_manifest(&row).unwrap()["x"].sha256, hash.to_ascii_lowercase());
        for (bad, reason) in [
            (row.clone(), "duplicate artifact"),
            (format!("y\t{hash}a\t1"), "SHA-256"),
            (format!("y\t{}\t1", &hash[..63]), "SHA-256"),
            (format!("y\t{}z\t1", &hash[..63]), "SHA-256"),
            (format!("y\t{hash}\t-1"), "bad count"),
            (format!("y\t{hash}\t18446744073709551616"), "bad count"),
            (format!("\t{hash}\t1"), "empty artifact"),
            (format!("y\t{hash}"), "3 tab columns"),
            (format!("y\t{hash}\t1\textra"), "3 tab columns"),
        ] {
            let err = parse_manifest(&format!("# comment\n{row}\n{bad}")).err().unwrap();
            assert!(err.contains("line 3:") && err.contains(reason), "{err}");
        }
    }

    #[test]
    fn rejects_empty_manifests() {
        for text in ["", "\n# comment\nartifact\tsha256\tcount\n"] {
            assert!(parse_manifest(text).err().unwrap().contains("empty manifest"));
        }
    }

    #[test]
    fn committed_digest_manifests_parse() {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference");
        let mut checked = 0;
        for entry in fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.to_string_lossy().ends_with(".digest.tsv") {
                parse_manifest(&fs::read_to_string(&path).unwrap())
                    .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
                checked += 1;
            }
        }
        assert!(checked > 0);
    }

    // Two synthetic readings in the `powermetrics --samplers cpu_power,gpu_power`
    // "Combined Power" line format that the sampler parses.
    const POWERMETRICS: &str = include_str!("../tests/fixtures/powermetrics-apple-silicon.txt");

    #[test]
    fn powermetrics_capture_records_soc_telemetry_in_evidence() {
        let energy = crate::energy::powermetrics_report(&[], POWERMETRICS).unwrap();
        assert_eq!(energy.samples, 2);
        assert_eq!(energy.peak_watts, Some(0.812));
        assert!(energy.wh > 0.0);

        let descriptor = Descriptor::parse(SAREK_GERMLINE).unwrap();
        let host = host::probe();
        let profile = doctor::resolve_profile("auto", &host).unwrap();
        let (json, _) = build_evidence_json(
            0, &descriptor, &host, &profile, "quick-synthetic-v1", None,
            "quick-synthetic-v1.digest.tsv", &verify::sha256_hex(QUICK_MANIFEST.as_bytes()),
            0.5, None, Some(&energy), None, &[], &[], Verdict::Pass, "test",
        );
        assert!(json.contains("\n  \"energy_source_class\": \"soc-telemetry\","));
        assert!(json.contains("\n    \"energy\": {\n      \"source\": \"macos:powermetrics\","));
    }

    #[test]
    fn wall_meter_keeps_powermetrics_as_secondary_telemetry() {
        let energy = crate::energy::powermetrics_report(&[], POWERMETRICS).unwrap();
        let wall = WallMeterReading { wh: 0.001, avg_watts: 7.2, note: None };
        let (class, json) = energy_evidence(Some(&energy), Some(&wall));
        let mut secondary = telemetry_fields(&energy);
        secondary.push(("energy_source_class", Json::str("soc-telemetry")));
        assert_eq!(class, Some("wall-meter"));
        assert_eq!(json, Json::obj(vec![
            ("source", Json::str("external wall meter")),
            ("attached", Json::str("user")),
            ("wh", Json::PreciseNum(0.001)),
            ("avg_watts", Json::PreciseNum(7.2)),
            ("telemetry", Json::obj(secondary)),
        ]));
    }

    #[test]
    fn unknown_source_is_omitted_from_evidence() {
        let energy = crate::energy::integrate_samples(&[(1.0, 2.0)], "unknown").unwrap();
        assert_eq!(energy.source_class(), None);
        assert_eq!(energy_evidence(Some(&energy), None), (None, Json::Null));
    }
}
