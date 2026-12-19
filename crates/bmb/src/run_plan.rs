use std::path::{Path, PathBuf};
use std::process::ExitCode;

use crate::doctor::{FitEntry, FitTiming, HardwareProfile};
use crate::exit_status::{Error, Status};
use crate::run_summary::{Device, Run, bytes_json, path_json, with_suffix};
use crate::verify::report::Json;

pub(crate) const FLAG: &str = "plan";
const JSON_FLAG: &str = "json";
const SCHEMA: &str = "bmb.plan/1";

#[derive(clap::Args)]
pub(crate) struct Options {
    /// Validate inputs and print the execution plan without writing files.
    #[arg(long = FLAG, conflicts_with = "samplesheet")]
    pub plan: bool,
    /// Emit the execution plan as JSON.
    #[arg(long = JSON_FLAG, requires = FLAG)]
    json: bool,
}

pub(crate) struct Plan<'a> {
    pub caller: &'static str,
    pub device: Device,
    pub profile: Option<&'a str>,
    pub stages: Vec<&'static str>,
    pub outputs: Vec<PathBuf>,
    pub fit: Option<&'a FitEntry>,
    pub timing: Option<&'a FitTiming>,
}

impl Options {
    pub fn print(&self, run: &Run, plan: &Plan<'_>) {
        if self.json {
            let json = run.report(vec![
                ("schema", Json::str(SCHEMA)),
                ("status", Json::str("ready")),
                ("exit_code", Json::Int(Status::Ok as i64)),
                ("pipeline", Json::str("germline")),
                ("caller", Json::str(plan.caller)),
                ("backend", Json::str(plan.device.backend)),
                ("device", Json::str(&plan.device.name)),
                ("profile", Json::opt_str(plan.profile)),
                (
                    "stages",
                    Json::Arr(plan.stages.iter().map(|s| Json::str(*s)).collect()),
                ),
                (
                    "outputs",
                    Json::Arr(plan.outputs.iter().map(|path| path_json(path)).collect()),
                ),
                (
                    "estimated_peak_rss_bytes",
                    bytes_json(plan.fit.and_then(|fit| fit.peak_rss_bytes)),
                ),
                (
                    "fit",
                    plan.fit.map_or(Json::Null, |fit| {
                        Json::obj(vec![
                            ("input_class", Json::str(&fit.tier)),
                            ("rating", Json::str(&fit.rating)),
                            ("note", Json::str(&fit.note)),
                        ])
                    }),
                ),
                (
                    "time_estimate",
                    plan.timing.map_or_else(
                        || Json::str("no estimate"),
                        |timing| {
                            Json::obj(vec![
                                ("seconds", Json::Int(timing.seconds as i64)),
                                ("machine", Json::str(&timing.machine)),
                                ("input_class", Json::str(&timing.input)),
                            ])
                        },
                    ),
                ),
            ]);
            print!("{}", json.render());
        } else {
            println!(
                "germline ready ({}, {} on {})",
                plan.caller, plan.device.backend, plan.device.name
            );
            println!("Requested: {}; observed: not run; verification: not run (scope: none)", run.execution.requested);
            if let Some(reason) = run.execution.fallback {
                println!("Fallback: {reason}");
            }
            if let Some(profile) = plan.profile {
                println!("Profile: {profile}");
            }
            println!("Stages: {}", plan.stages.join(", "));
            println!("Outputs:");
            for path in &plan.outputs {
                println!("  {}", path.display());
            }
            if let Some(fit) = plan.fit
                && let Some(bytes) = fit.peak_rss_bytes
            {
                println!("Estimated peak RSS: {bytes} bytes ({})", fit.tier);
            } else {
                println!("Estimated peak RSS: no estimate");
            }
            match plan.timing {
                Some(timing) => println!(
                    "Time estimate: {} s on {} for {}",
                    timing.seconds, timing.machine, timing.input
                ),
                None => println!("Time: no estimate"),
            }
        }
    }

    pub fn fail(&self, run: &Run, error: Error) -> ExitCode {
        let status = if error.status == Status::Runtime {
            Status::Environment
        } else {
            error.status
        };
        if self.json {
            print!(
                "{}",
                run.report(vec![
                    ("schema", Json::str(SCHEMA)),
                    ("status", Json::str("failed")),
                    ("exit_code", Json::Int(status as i64)),
                    ("error", Json::str(error.message)),
                ])
                .render()
            );
        } else {
            eprintln!("germline plan: {}", error.message);
        }
        status.into()
    }
}

/// A plan may target a new directory. Catch non-directories blocking its path
/// without creating directories or testing writes.
pub(crate) fn check_output_path(path: &Path) -> Result<(), Error> {
    for ancestor in path.ancestors().take_while(|p| !p.as_os_str().is_empty()) {
        match ancestor.metadata() {
            Ok(meta) if meta.is_dir() => return Ok(()),
            Ok(_) => {
                return Err(Error::input(format!(
                    "{} is not a directory",
                    ancestor.display()
                )));
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
            Err(e) => return Err(Error::input(format!("{}: {e}", ancestor.display()))),
        }
    }
    Ok(())
}

pub(crate) fn fit<'a>(
    selected: Option<&'a HardwareProfile>,
    fallback: &'a HardwareProfile,
    preflight: &crate::pipeline::Preflight,
    args: &crate::pipeline::Args,
) -> Option<&'a FitEntry> {
    let profile = selected.unwrap_or(fallback);
    let genomic_bases = preflight.reference_bases?;
    if args.resume_from.is_some() {
        return None;
    }
    let tier = if genomic_bases <= 65_536 && preflight.fastq_bytes <= 1 << 20 {
        "quick"
    } else if args.wes && genomic_bases >= 2_800_000_000 {
        "exome"
    } else {
        return None;
    };
    profile.fit_for(tier)
}

pub(crate) fn apply_profile(profile: &HardwareProfile) -> Result<Option<ExitCode>, Error> {
    // Apply only absent variables, in a child process, before any worker
    // threads can read them. The child writes the summary and its exit code
    // passes through to the caller.
    if std::env::var_os("BMB_PROFILE_APPLIED").is_some() {
        return Ok(None);
    }
    let missing: Vec<_> = profile
        .env
        .iter()
        .filter(|(key, _)| std::env::var_os(key).is_none())
        .collect();
    if missing.is_empty() {
        return Ok(None);
    }
    let exe = std::env::current_exe().map_err(Error::environment)?;
    let status = std::process::Command::new(exe)
        .args(std::env::args_os().skip(1))
        .env("BMB_PROFILE_APPLIED", &profile.id)
        .envs(missing.into_iter().map(|(k, v)| (k, v)))
        .status()
        .map_err(Error::environment)?;
    Ok(Some(ExitCode::from(
        status.code().unwrap_or(1).clamp(0, 255) as u8,
    )))
}

pub(crate) fn gatk(
    options: &Options,
    run: &mut crate::run_summary::Run,
    args: crate::pipeline::Args,
    profile: Option<&HardwareProfile>,
    no_summary: bool,
) -> Result<Option<ExitCode>, Error> {
    check_output_path(&args.outdir)?;
    let preflight = crate::pipeline::preflight(&args, run, options.plan).map_err(Error::input)?;
    if let Some(memory) = bmb_mem::effective_memory_bytes()
        && preflight.minimum_index_bytes > memory
    {
        return Err(Error::environment(format!(
            "the BWA BWT alone needs {} bytes, more than the effective memory limit of {memory} bytes",
            preflight.minimum_index_bytes
        )));
    }
    if options.plan {
        let builtins = crate::doctor::builtin_profiles();
        let fallback = if preflight.device.backend == "cpu" {
            builtins.iter().find(|p| p.id == "cpu-workstation")
        } else {
            crate::doctor::select_profile(&crate::verify::host::probe(), &builtins)
        }
        .expect("built-in CPU profile");
        let fit = fit(
            profile.filter(|p| {
                p.backend == preflight.device.backend
                    || (p.backend == "none" && preflight.device.backend == "cpu")
            }),
            fallback,
            &preflight,
            &args,
        );
        // Time rows describe measured input classes on a named machine.
        // Values from other host models and modes would imply false precision.
        let timing = fit.and_then(|fit| fit.timing.as_ref()).filter(|timing| {
            args.alignments == crate::pipeline::Alignments::None
                && !args.reports
                && !args.write_intermediates
                && !args.emit_gvcf
                && !args.save_mapped
                && (preflight.device.backend != "cpu" || args.threads == 16)
                && timing.machine == crate::verify::host::cpu_model()
        });
        let mut outputs = preflight.outputs;
        if !no_summary {
            outputs.push(args.outdir.join(crate::run_summary::FILE_NAME));
        }
        options.print(run, &Plan {
            caller: "gatk",
            device: preflight.device,
            profile: run.profile.as_deref(),
            stages: preflight.stages,
            outputs,
            fit,
            timing,
        });
        return Ok(Some(Status::Ok.into()));
    }
    run.device = Some(Device::cpu());
    let result = crate::pipeline::run_with_stages(args, &mut run.stages);
    result?;
    Ok(None)
}

pub(crate) fn deepvariant(
    options: &Options,
    run: &mut crate::run_summary::Run,
    cfg: &bmb_dv::DvConfig,
    prefix: &str,
    outdir: &Path,
    no_summary: bool,
) -> Result<Option<ExitCode>, Error> {
    use crate::run_summary::readable_file;
    run.inputs(cfg.fastq1.iter().chain(&cfg.fastq2).chain([&cfg.ref_fasta]));
    run.inputs(cfg.targets.iter());
    run.inputs(cfg.index_cache.iter().filter(|path| path.exists()));
    crate::pipeline::check_identifier("--sample", &cfg.sample).map_err(Error::input)?;
    crate::pipeline::check_identifier("--prefix", prefix).map_err(Error::input)?;
    if cfg.fastq1.len() != cfg.fastq2.len() || cfg.fastq1.is_empty() {
        return Err(Error::input("give one --fastq1 and one --fastq2 per lane"));
    }
    for path in cfg.fastq1.iter().chain(&cfg.fastq2).chain([&cfg.ref_fasta]) {
        readable_file(path).map_err(Error::input)?;
    }
    let target_bed = if let Some(targets_path) = &cfg.targets {
        readable_file(targets_path).map_err(Error::input)?;
        Some(bmb_dv::bed::TargetBed::from_file(targets_path).map_err(Error::input)?)
    } else {
        None
    };
    check_output_path(outdir)?;
    if cfg.out_gvcf.is_none() {
        let stale_candidates = [
            outdir.join(format!("{prefix}.deepvariant.g.vcf.gz")),
            outdir.join(format!("{prefix}.deepvariant.g.vcf.gz.tbi")),
        ];
        let stale: Vec<&PathBuf> = stale_candidates.iter().filter(|p| p.exists()).collect();
        if !stale.is_empty() {
            return Err(Error::input(format!(
                "{} holds an earlier run's outputs that this run would not replace: {}. Use another --outdir, or remove them first",
                outdir.display(),
                stale
                    .iter()
                    .map(|p| p.display().to_string())
                    .collect::<Vec<_>>()
                    .join(", ")
            )));
        }
    }
    let fai = with_suffix(&cfg.ref_fasta, ".fai");
    run.inputs([&fai]);
    let contents = std::fs::read_to_string(&fai)
        .map_err(|e| Error::input(format!("{}: {e}", fai.display())))?;
    let summary = bmb_dv::index::classify_fai(&contents)
        .map_err(|e| Error::input(format!("{}: {e}", fai.display())))?;
    if let Some(bed) = &target_bed {
        let called_set: std::collections::HashSet<&str> =
            summary.called.names.iter().map(String::as_str).collect();
        let called_contigs: Vec<(&str, u32)> = contents
            .lines()
            .filter_map(|line| {
                let mut cols = line.split('\t');
                let name = cols.next()?;
                let len: u32 = cols.next()?.parse().ok()?;
                called_set.contains(name).then_some((name, len))
            })
            .collect();
        if !bed.intersects_any_contig(&called_contigs) {
            return Err(Error::input(format!(
                "{}: target BED has no intervals intersecting any called contig in {} (check contig naming, e.g. 'chr1' vs '1')",
                cfg.targets.as_ref().unwrap().display(),
                fai.display()
            )));
        }
    }
    if options.plan && !options.json {
        for (label, group) in [
            ("Called", &summary.called),
            ("Excluded ALT/HLA", &summary.alt_hla),
            ("Dropped non-primary", &summary.dropped),
        ] {
            println!("{label}: {} contigs ({} bp) {}", group.names.len(), group.bp,
                group.names.join(", "));
        }
    }
    for warning in &summary.warnings {
        eprintln!("DeepVariant warning: {warning}");
    }
    run.contigs = Some(summary);
    let device = bmb_gpu::dv::dv_is_available()
        .then(Device::gpu)
        .flatten()
        .ok_or_else(|| {
            run.execution.fallback = Some("gpu-unavailable");
            Error::environment(
                "DeepVariant requires an available CUDA or Metal device and a matching build",
            )
        })?;
    run.execution.planned = Some(device.backend);
    let models = bmb_dv::ModelPaths::resolve_for_mode(cfg.model_dir.as_deref(), cfg.wes)
        .map_err(Error::environment)?;
    let mut model_files: Vec<&PathBuf> = Vec::with_capacity(3);
    if let Some(sm) = &models.sm_weights {
        model_files.push(sm);
    }
    model_files.push(&models.inc_weights);
    model_files.push(&models.schedule);
    run.inputs(model_files.iter().copied());
    for path in model_files {
        readable_file(path).map_err(Error::environment)?;
    }
    if options.plan {
        let mut tbi = cfg.out_vcf.as_os_str().to_owned();
        tbi.push(".tbi");
        let mut outputs = vec![cfg.out_vcf.clone(), tbi.into()];
        if let Some(gvcf) = &cfg.out_gvcf {
            let mut gvcf_tbi = gvcf.as_os_str().to_owned();
            gvcf_tbi.push(".tbi");
            outputs.push(gvcf.clone());
            outputs.push(gvcf_tbi.into());
        }
        if cfg.keep_spill {
            outputs.push(cfg.spill_dir.clone());
        }
        if !no_summary {
            outputs.push(outdir.join(crate::run_summary::FILE_NAME));
        }
        options.print(run, &Plan {
            caller: "deepvariant",
            device,
            profile: None,
            stages: vec![
                "minimizer-index",
                "alignment",
                "model-initialization",
                "calling",
            ],
            outputs,
            fit: None,
            timing: None,
        });
        return Ok(Some(Status::Ok.into()));
    }
    run.device = Some(device);
    bmb_dv::run_germline_dv_with_models(cfg, models, |stage, elapsed| match elapsed {
        Some(wall) => run.stages.record(stage, wall),
        None => run.stages.begin(stage),
    })?;
    Ok(None)
}

#[test]
fn deepvariant_cli_checks_contigs_before_device() {
    use clap::Parser;
    use std::fs;

    if bmb_gpu::dv::dv_is_available() {
        return;
    }
    let dir = std::env::temp_dir().join(format!("bmb-dv-plan-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let fasta = dir.join("tiny.fa");
    let fai = with_suffix(&fasta, ".fai");
    let reads = dir.join("reads.fq");
    let out = dir.join("out");
    fs::write(&reads, "@r\nA\n+\nI\n").unwrap();
    let invoke = |extra: &[&str]| {
        let args = [
            "bmb", "germline", "--caller", "deepvariant", "--sample", "test",
            "--prefix", "test", "--fastq1", reads.to_str().unwrap(),
            "--fastq2", reads.to_str().unwrap(), "--reference", fasta.to_str().unwrap(),
            "--outdir", out.to_str().unwrap(),
        ];
        let cli = crate::Cli::try_parse_from(args.into_iter().chain(extra.iter().copied())).unwrap();
        let crate::Command::Germline(args) = cli.command else { panic!() };
        args.run()
    };
    fs::write(&fasta, ">23\nA\n").unwrap();
    fs::write(&fai, "23\t1\t4\t1\t2\n").unwrap();
    assert_eq!(invoke(&["--plan"]), ExitCode::from(3));
    fs::write(&fasta, ">23\nA\n>1\nC\n").unwrap();
    fs::write(&fai, "23\t1\t4\t1\t2\n1\t1\t9\t1\t2\n").unwrap();
    assert_eq!(invoke(&["--plan", "--json"]), ExitCode::from(4));
    assert!(!out.exists());
    assert_eq!(invoke(&[]), ExitCode::from(4));
    let report: serde_json::Value = serde_json::from_slice(
        &fs::read(out.join("run.json")).unwrap(),
    ).unwrap();
    assert_eq!(report["requested_backend"], "gpu");
    assert_eq!(report["fallback_reason"], "gpu-unavailable");
    assert_eq!(report.get("observed_backend"), Some(&serde_json::Value::Null));
    assert_eq!(report["verification"], "not-run");
    assert_eq!(report["contigs"]["dropped"]["names"][0], "23");
    assert_eq!(report["contigs"]["grch38_length_mismatches"][0], "1");
    fs::remove_dir_all(dir).unwrap();
}
