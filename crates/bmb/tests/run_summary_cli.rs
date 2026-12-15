use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use serde_json::Value;

struct Scratch(PathBuf);

impl Scratch {
    fn new() -> Self {
        let path = std::env::temp_dir().join(format!("bmb-run-summary-cli-{}", std::process::id()));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn bmb() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_bmb"));
    command
        .env_remove("BMB_STOP_AFTER")
        .env_remove("BMB_GPU_SEED")
        .env("BMB_GPU", "0")
        .env("BMB_GPU_RESCUE", "0")
        .env("BMB_GPU_EXTEND", "0");
    command
}

fn expect_code(output: &Output, code: i32) {
    assert_eq!(
        output.status.code(),
        Some(code),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn read_summary(outdir: &Path) -> Value {
    serde_json::from_slice(&fs::read(outdir.join("run.json")).unwrap()).unwrap()
}

#[test]
fn germline_summary_and_plan_use_the_quick_fixture() {
    let scratch = Scratch::new();
    let bench = scratch.0.join("bench");
    let output = bmb()
        .args([
            "bench",
            "--tier",
            "quick",
            "--threads",
            "2",
            "--profile",
            "cpu-workstation",
            "--workdir",
        ])
        .arg(&bench)
        .env("BMB_MACHINE_ID_FILE", scratch.0.join("machine-id"))
        .output()
        .unwrap();
    expect_code(&output, 0);
    let run_dir = bench.join("run");
    let report = read_summary(&run_dir);
    assert_eq!(report["schema"], "bmb.run/1");
    assert_eq!(report["status"], "ok");
    assert_eq!(report["pipeline"], "germline");
    assert_eq!(report["caller"], "gatk");
    assert_eq!(report["track"], "reference-parity");
    assert_eq!(report["verification"], "not-run");
    assert_eq!(report["exit_code"], 0);
    assert_eq!(report["profile"], "cpu-workstation");
    assert_eq!(report["backend"], "cpu");
    assert_eq!(report["requested_backend"], "cpu");
    assert_eq!(report["planned_backend"], "cpu");
    assert_eq!(report["observed_backend"], "cpu");
    assert_eq!(report["fallback_reason"], Value::Null);
    assert_eq!(report["verification_scope"], "none");
    assert_eq!(report["bmb_version"], env!("CARGO_PKG_VERSION"));
    assert!(
        report["argv"]
            .as_array()
            .unwrap()
            .iter()
            .any(|a| a == "run")
    );
    assert!(report["error"].is_null());
    assert!(report["failing_stage"].is_null());
    assert!(report["wall_seconds"].as_f64().unwrap() > 0.0);
    assert!(report["peak_rss_bytes"].as_u64().unwrap() > 0);
    assert!(report["started_utc"].as_str().unwrap().ends_with('Z'));
    assert!(report["finished_utc"].as_str().unwrap().ends_with('Z'));
    assert!(report["outputs"].as_array().unwrap().iter().any(|entry| {
        entry["path"]
            .as_str()
            .unwrap()
            .ends_with(".haplotypecaller.vcf.gz")
            && entry["bytes"].as_u64().unwrap() > 0
    }));
    let timings = fs::read_to_string(run_dir.join("stages.tsv")).unwrap();
    let expected: Vec<_> = timings
        .lines()
        .skip(1)
        .filter(|row| !row.starts_with("TOTAL\t"))
        .map(|row| {
            let mut cols = row.split('\t');
            (
                cols.next().unwrap(),
                cols.next().unwrap().parse::<f64>().unwrap(),
            )
        })
        .collect();
    let actual: Vec<_> = report["stages"]
        .as_array()
        .unwrap()
        .iter()
        .map(|stage| {
            (
                stage["name"].as_str().unwrap(),
                stage["seconds"].as_f64().unwrap(),
            )
        })
        .collect();
    assert_eq!(actual, expected);

    let fixture = bench.join("fixture");
    let inputs = report["inputs"].as_array().unwrap();
    let path_for = |ends: &str| {
        inputs
            .iter()
            .find_map(|entry| {
                let path = entry["path"].as_str().unwrap();
                path.ends_with(ends).then(|| {
                    assert!(entry["bytes"].as_u64().unwrap() > 0);
                    PathBuf::from(path)
                })
            })
            .unwrap_or_else(|| panic!("missing {ends} in {}", report["inputs"]))
    };
    let argv = report["argv"].as_array().unwrap();
    let arg_path = |flag: &str| {
        let index = argv.iter().position(|arg| arg == flag).unwrap();
        PathBuf::from(argv[index + 1].as_str().unwrap())
    };
    let r1 = arg_path("--fastq1");
    let r2 = arg_path("--fastq2");
    let bed = arg_path("--targets");
    let reference = arg_path("--reference");
    assert!(reference.starts_with(&fixture));
    assert_eq!(reference, Path::new(report["reference"].as_str().unwrap()));
    path_for(".tbi");

    let germline = |out: &Path, read: &Path, targets: &Path| {
        let mut command = bmb();
        command
            .arg("germline")
            .arg("--fastq1")
            .arg(read)
            .arg("--fastq2")
            .arg(&r2)
            .arg("--reference")
            .arg(&reference)
            .arg("--targets")
            .arg(targets)
            .arg("--outdir")
            .arg(out)
            .args([
                "--sample",
                "QUICK_S1",
                "--prefix",
                "S1",
                "--threads",
                "2",
                "--profile",
                "cpu-workstation",
            ]);
        command
    };
    let planned = scratch.0.join("planned");
    let output = germline(&planned, &r1, &bed)
        .env_remove("BMB_GPU_EXTEND")
        .env_remove("BMB_PROFILE_APPLIED")
        .args(["--plan", "--json"])
        .output()
        .unwrap();
    expect_code(&output, 0);
    let plan: Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(plan["status"], "ready");
    assert_eq!(plan["profile"], "cpu-workstation");
    assert_eq!(plan["backend"], "cpu");
    assert_eq!(plan["requested_backend"], "cpu");
    assert_eq!(plan["planned_backend"], "cpu");
    assert_eq!(plan.get("observed_backend"), Some(&Value::Null));
    assert_eq!(plan["verification"], "not-run");
    assert_eq!(plan["verification_scope"], "none");
    assert_eq!(plan["stages"][0], "prep");
    assert_eq!(plan["time_estimate"], "no estimate");
    assert!(plan["estimated_peak_rss_bytes"].as_u64().unwrap() > 0);
    assert!(
        plan["outputs"]
            .as_array()
            .unwrap()
            .iter()
            .any(|p| p.as_str().unwrap().ends_with("/run.json"))
    );
    assert!(!planned.exists());

    if !cfg!(any(feature = "cuda", feature = "metal", feature = "hip")) {
        let cmd = germline(&planned, &r1, &bed);
        let args: Vec<_> = cmd.get_args().take_while(|a| *a != "--profile").collect();
        let output = bmb().args(args).args(["--profile", "auto", "--plan", "--json"])
            .output().unwrap();
        expect_code(&output, 0);
        let auto: Value = serde_json::from_slice(&output.stdout).unwrap();
        assert_eq!(auto["requested_backend"], "auto");
        assert_eq!(auto["planned_backend"], "cpu");
        assert_eq!(auto["fallback_reason"], "cpu-only-build");
        assert_eq!(auto.get("observed_backend"), Some(&Value::Null));
    }

    // The alignment gate hands the resume path /dev/null for read-group
    // metadata and reads the real data from the previously written chunks.
    let output = germline(&run_dir, Path::new("/dev/null"), &bed)
        .args(["--resume-from", "align", "--plan", "--json"])
        .output()
        .unwrap();
    expect_code(&output, 0);
    let align_plan: Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(align_plan["stages"], serde_json::json!(["index", "align"]));
    assert_eq!(read_summary(&run_dir), report);

    let bad_bed = scratch.0.join("invalid.bed");
    fs::write(&bad_bed, "chr1\t2\tnot-a-coordinate\n").unwrap();
    let output = germline(&planned, &r1, &bad_bed)
        .args(["--plan", "--json"])
        .output()
        .unwrap();
    expect_code(&output, 3);
    let plan: Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(plan["status"], "failed");
    assert_eq!(plan.get("planned_backend"), Some(&Value::Null));
    assert_eq!(plan.get("observed_backend"), Some(&Value::Null));
    assert_eq!(plan["verification"], "not-run");
    assert!(plan["error"].as_str().unwrap().contains("BED"));
    assert!(!planned.exists());

    let missing = scratch.0.join("missing.fastq.gz");
    let failed = scratch.0.join("failed");
    fs::create_dir(&failed).unwrap();
    fs::write(failed.join("stages.tsv"), "stale").unwrap();
    let output = germline(&failed, &missing, &bed).output().unwrap();
    expect_code(&output, 3);
    let report = read_summary(&failed);
    assert_eq!(report["status"], "failed");
    assert_eq!(report.get("observed_backend"), Some(&Value::Null));
    assert_eq!(report["verification"], "not-run");
    assert_eq!(report["verification_scope"], "none");
    assert_eq!(report["exit_code"], 3);
    assert_eq!(report["failing_stage"], "input-validation");
    assert!(
        report["error"]
            .as_str()
            .unwrap()
            .contains("missing.fastq.gz")
    );
    assert_eq!(report["stages"], serde_json::json!([]));
    assert_eq!(report["outputs"], serde_json::json!([]));
    assert!(report["inputs"].as_array().unwrap().iter().any(|entry| {
        entry["path"]
            .as_str()
            .unwrap()
            .ends_with("missing.fastq.gz")
            && entry["bytes"].is_null()
    }));

    let disabled_failure = scratch.0.join("disabled-failure");
    let output = germline(&disabled_failure, &missing, &bed)
        .arg("--no-run-json")
        .output()
        .unwrap();
    expect_code(&output, 3);
    assert!(!disabled_failure.exists());

    let disabled = scratch.0.join("disabled");
    let output = germline(&disabled, &r1, &bed)
        .arg("--no-run-json")
        .output()
        .unwrap();
    expect_code(&output, 0);
    assert!(!disabled.join("run.json").exists());
    assert!(disabled.join("stages.tsv").is_file());
    assert_eq!(
        fs::read(disabled.join("S1.haplotypecaller.vcf.gz")).unwrap(),
        fs::read(run_dir.join("S1.haplotypecaller.vcf.gz")).unwrap(),
    );

    let bwt = path_for(".bwt");
    fs::write(bwt, "bad index").unwrap();
    let runtime = scratch.0.join("runtime-failure");
    let output = germline(&runtime, &r1, &bed).output().unwrap();
    expect_code(&output, 1);
    let report = read_summary(&runtime);
    assert_eq!(report["status"], "failed");
    assert_eq!(report["failing_stage"], "index");
    assert_eq!(report["stages"][0]["name"], "prep");
}

#[test]
fn rna_missing_inputs_are_classified_and_summarized() {
    let scratch = std::env::temp_dir().join(format!("bmb-rna-summary-cli-{}", std::process::id()));
    fs::create_dir(&scratch).unwrap();
    let scratch = Scratch(scratch);
    for (pipeline, args) in [
        (
            "rnaseq",
            vec![
                "--sample",
                "S",
                "--r1",
                "missing-r1",
                "--r2",
                "missing-r2",
                "--genome-dir",
                "star",
                "--fasta",
                "reference",
                "--gtf",
                "genes",
            ],
        ),
        (
            "rnavar",
            vec![
                "--sample",
                "S",
                "--bam",
                "missing-bam",
                "--fasta",
                "reference",
            ],
        ),
        (
            "scrnaseq",
            vec![
                "--cdna",
                "missing-cdna",
                "--cb-umi",
                "missing-umi",
                "--genome-dir",
                "star",
                "--gtf",
                "genes",
                "--whitelist",
                "barcodes",
            ],
        ),
    ] {
        let outdir = scratch.0.join(pipeline);
        let result = bmb()
            .arg(pipeline)
            .args(args)
            .arg("--outdir")
            .arg(&outdir)
            .current_dir(&scratch.0)
            .output()
            .unwrap();
        expect_code(&result, 3);
        let report = read_summary(&outdir);
        assert_eq!(report["pipeline"], pipeline);
        assert_eq!(report["status"], "failed");
        assert_eq!(report["failing_stage"], "input-validation");
    }
}
