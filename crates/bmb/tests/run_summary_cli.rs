use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use serde_json::Value;

use std::sync::atomic::{AtomicUsize, Ordering};

struct Scratch(PathBuf);

static SCRATCH_COUNTER: AtomicUsize = AtomicUsize::new(0);

impl Scratch {
    fn new() -> Self {
        let count = SCRATCH_COUNTER.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "bmb-run-summary-cli-{}-{count}",
            std::process::id()
        ));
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

#[test]
fn deepvariant_flags_rejected_outside_deepvariant() {
    let scratch = Scratch::new();
    let r1 = scratch.0.join("r1.fastq.gz");
    let r2 = scratch.0.join("r2.fastq.gz");
    let bed = scratch.0.join("targets.bed");
    let reference = scratch.0.join("reference");
    let model_dir = scratch.0.join("models");
    let dv_index_cache = scratch.0.join("dv_cache.bin");

    let base_germline = |out: &Path| {
        let mut cmd = bmb();
        cmd.arg("germline")
            .arg("--fastq1")
            .arg(&r1)
            .arg("--fastq2")
            .arg(&r2)
            .arg("--reference")
            .arg(&reference)
            .arg("--targets")
            .arg(&bed)
            .arg("--outdir")
            .arg(out)
            .args(["--sample", "S", "--prefix", "S"]);
        cmd
    };

    // 1. Default --caller gatk with --model-dir
    let out_model = scratch.0.join("out-model-dir");
    let output = base_germline(&out_model)
        .arg("--model-dir")
        .arg(&model_dir)
        .output()
        .unwrap();
    expect_code(&output, 3);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("--model-dir"));
    assert!(stderr.contains("--caller gatk"));
    let report = read_summary(&out_model);
    assert_eq!(report["status"], "failed");
    assert_eq!(report["exit_code"], 3);
    assert_eq!(report["failing_stage"], "input-validation");
    assert_eq!(report["outputs"], serde_json::json!([]));
    assert!(report["error"].as_str().unwrap().contains("--model-dir"));
    assert!(!out_model.join("S.haplotypecaller.vcf.gz").exists());
    assert!(!out_model.join("stages.tsv").exists());

    // 2. Default --caller gatk with --dv-index-cache
    let out_cache = scratch.0.join("out-dv-cache");
    let output = base_germline(&out_cache)
        .arg("--dv-index-cache")
        .arg(&dv_index_cache)
        .output()
        .unwrap();
    expect_code(&output, 3);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("--dv-index-cache"));
    assert!(stderr.contains("--caller gatk"));
    let report = read_summary(&out_cache);
    assert_eq!(report["status"], "failed");
    assert_eq!(report["exit_code"], 3);
    assert_eq!(report["failing_stage"], "input-validation");
    assert_eq!(report["outputs"], serde_json::json!([]));
    assert!(report["error"].as_str().unwrap().contains("--dv-index-cache"));
    assert!(!out_cache.join("S.haplotypecaller.vcf.gz").exists());
    assert!(!out_cache.join("stages.tsv").exists());

    // 3. Default --caller gatk with both flags together
    let out_both = scratch.0.join("out-both");
    let output = base_germline(&out_both)
        .arg("--model-dir")
        .arg(&model_dir)
        .arg("--dv-index-cache")
        .arg(&dv_index_cache)
        .output()
        .unwrap();
    expect_code(&output, 3);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("--model-dir"));
    assert!(stderr.contains("--dv-index-cache"));
    assert!(stderr.contains("--caller gatk"));
    let report = read_summary(&out_both);
    assert_eq!(report["status"], "failed");
    assert_eq!(report["exit_code"], 3);
    assert_eq!(report["failing_stage"], "input-validation");
    assert_eq!(report["outputs"], serde_json::json!([]));
    let err_str = report["error"].as_str().unwrap();
    assert!(err_str.contains("--model-dir"));
    assert!(err_str.contains("--dv-index-cache"));
    assert!(!out_both.join("S.haplotypecaller.vcf.gz").exists());
    assert!(!out_both.join("stages.tsv").exists());

    // 4. Default --caller gatk with --no-run-json
    let out_no_summary = scratch.0.join("out-no-summary");
    let output = base_germline(&out_no_summary)
        .arg("--model-dir")
        .arg(&model_dir)
        .arg("--no-run-json")
        .output()
        .unwrap();
    expect_code(&output, 3);
    assert!(!out_no_summary.exists());

    // 5. --plan --json with invalid combinations (side-effect-free)
    let planned_model = scratch.0.join("planned-model");
    let output = base_germline(&planned_model)
        .arg("--model-dir")
        .arg(&model_dir)
        .args(["--plan", "--json"])
        .output()
        .unwrap();
    expect_code(&output, 3);
    let plan: Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(plan["status"], "failed");
    assert_eq!(plan["exit_code"], 3);
    assert!(plan["error"].as_str().unwrap().contains("--model-dir"));
    assert!(!planned_model.exists());

    let planned_cache = scratch.0.join("planned-cache");
    let output = base_germline(&planned_cache)
        .arg("--dv-index-cache")
        .arg(&dv_index_cache)
        .args(["--plan", "--json"])
        .output()
        .unwrap();
    expect_code(&output, 3);
    let plan: Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(plan["status"], "failed");
    assert_eq!(plan["exit_code"], 3);
    assert!(plan["error"].as_str().unwrap().contains("--dv-index-cache"));
    assert!(!planned_cache.exists());

    let planned_both = scratch.0.join("planned-both");
    let output = base_germline(&planned_both)
        .arg("--model-dir")
        .arg(&model_dir)
        .arg("--dv-index-cache")
        .arg(&dv_index_cache)
        .args(["--plan", "--json"])
        .output()
        .unwrap();
    expect_code(&output, 3);
    let plan: Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(plan["status"], "failed");
    assert_eq!(plan["exit_code"], 3);
    assert!(plan["error"].as_str().unwrap().contains("--model-dir"));
    assert!(plan["error"].as_str().unwrap().contains("--dv-index-cache"));
    assert!(!planned_both.exists());

    // 6. Explicit --caller gatk with either flag
    let out_explicit_model = scratch.0.join("out-explicit-model");
    let output = base_germline(&out_explicit_model)
        .args(["--caller", "gatk"])
        .arg("--model-dir")
        .arg(&model_dir)
        .output()
        .unwrap();
    expect_code(&output, 3);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("--model-dir"));
    assert!(stderr.contains("--caller gatk"));

    let out_explicit_cache = scratch.0.join("out-explicit-cache");
    let output = base_germline(&out_explicit_cache)
        .args(["--caller", "gatk"])
        .arg("--dv-index-cache")
        .arg(&dv_index_cache)
        .output()
        .unwrap();
    expect_code(&output, 3);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("--dv-index-cache"));
    assert!(stderr.contains("--caller gatk"));

    // 7. --samplesheet with either flag (rejected before heavy work)
    let somatic_cmd = |out: &Path| {
        let mut cmd = bmb();
        cmd.arg("germline")
            .arg("--samplesheet")
            .arg(scratch.0.join("samplesheet.csv"))
            .arg("--reference")
            .arg(&reference)
            .arg("--germline-resource")
            .arg(scratch.0.join("germline_resource.vcf.gz"))
            .arg("--panel-of-normals")
            .arg(scratch.0.join("pon.vcf.gz"))
            .arg("--pileup-resource")
            .arg(scratch.0.join("pileup.vcf.gz"))
            .arg("--outdir")
            .arg(out);
        cmd
    };

    let out_somatic_model = scratch.0.join("out-somatic-model");
    let output = somatic_cmd(&out_somatic_model)
        .arg("--model-dir")
        .arg(&model_dir)
        .output()
        .unwrap();
    expect_code(&output, 3);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("--model-dir"));
    assert!(stderr.contains("--samplesheet"));
    assert!(!out_somatic_model.exists());

    let out_somatic_cache = scratch.0.join("out-somatic-cache");
    let output = somatic_cmd(&out_somatic_cache)
        .arg("--dv-index-cache")
        .arg(&dv_index_cache)
        .output()
        .unwrap();
    expect_code(&output, 3);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("--dv-index-cache"));
    assert!(stderr.contains("--samplesheet"));
    assert!(!out_somatic_cache.exists());

    // 8. Valid --caller deepvariant with --model-dir / --dv-index-cache is unchanged
    let dv_r1 = scratch.0.join("dv_r1.fastq.gz");
    let dv_r2 = scratch.0.join("dv_r2.fastq.gz");
    let dv_ref = scratch.0.join("dv_ref.fasta");
    fs::write(&dv_r1, b"").unwrap();
    fs::write(&dv_r2, b"").unwrap();
    // Supply an indexed primary contig so the plan reaches device/model preflight.
    fs::write(&dv_ref, b">chr1\nA\n").unwrap();
    fs::write(scratch.0.join("dv_ref.fasta.fai"), b"chr1\t1\t6\t1\t2\n").unwrap();
    let out_dv = scratch.0.join("out-dv");
    let output = bmb()
        .arg("germline")
        .args(["--caller", "deepvariant"])
        .arg("--fastq1")
        .arg(&dv_r1)
        .arg("--fastq2")
        .arg(&dv_r2)
        .arg("--reference")
        .arg(&dv_ref)
        .arg("--outdir")
        .arg(&out_dv)
        .args(["--sample", "S", "--prefix", "S"])
        .arg("--model-dir")
        .arg(&model_dir)
        .arg("--dv-index-cache")
        .arg(&dv_index_cache)
        .args(["--plan", "--json"])
        .output()
        .unwrap();
    // No models are installed in this scratch directory, even on GPU hosts.
    expect_code(&output, 4);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!stderr.contains("unsupported option"));
}

#[test]
fn pcr_filter_rejects_reference_parity_plans() {
    let output = bmb()
        .args([
            "germline",
            "--caller",
            "gatk",
            "--fastq1",
            "r1",
            "--fastq2",
            "r2",
            "--sample",
            "HG003",
            "--prefix",
            "HG003",
            "--reference",
            "ref",
            "--targets",
            "targets",
            "--outdir",
            "out",
            "--plan",
            "--dv-pcr-filter",
        ])
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert!(
        String::from_utf8_lossy(&output.stderr)
            .contains("--dv-pcr-filter requires --caller deepvariant"),
        "{output:?}"
    );
}

#[test]
fn deepvariant_plan_supports_wes_targets_and_emit_gvcf() {
    let scratch = Scratch::new();
    let r1 = scratch.0.join("r1.fastq.gz");
    let r2 = scratch.0.join("r2.fastq.gz");
    let fasta = scratch.0.join("ref.fasta");
    let fai = scratch.0.join("ref.fasta.fai");
    let good_bed = scratch.0.join("targets.bed");
    let bad_bed = scratch.0.join("bad.bed");
    let empty_bed = scratch.0.join("empty.bed");
    let mismatch_bed = scratch.0.join("mismatch.bed");
    let wes_models = scratch.0.join("wes_models");
    let out_dir = scratch.0.join("out");

    fs::write(&r1, b"").unwrap();
    fs::write(&r2, b"").unwrap();
    fs::write(&fasta, b">chr1\nACGTACGTACGT\n").unwrap();
    fs::write(&fai, b"chr1\t12\t6\t12\t13\n").unwrap();
    fs::write(&good_bed, b"# header\nchr1\t2\t10\texon1\n").unwrap();
    fs::write(&bad_bed, b"chr1\t10\t5\n").unwrap();
    fs::write(&empty_bed, b"# comments only\ntrack name=empty\n").unwrap();
    fs::write(&mismatch_bed, b"1\t2\t10\n").unwrap();
    fs::create_dir_all(&wes_models).unwrap();
    fs::write(wes_models.join(bmb_dv::WES_INC_WEIGHTS_FILE), b"dummy").unwrap();
    fs::write(wes_models.join(bmb_dv::WES_SCHEDULE_FILE), b"CONV 1 0 0 2 2 0\n").unwrap();

    let base_cmd = || {
        let mut c = bmb();
        c.args(["germline", "--caller", "deepvariant"])
            .arg("--fastq1")
            .arg(&r1)
            .arg("--fastq2")
            .arg(&r2)
            .arg("--reference")
            .arg(&fasta)
            .arg("--outdir")
            .arg(&out_dir)
            .args(["--sample", "HG002", "--prefix", "HG002"])
            .arg("--model-dir")
            .arg(&wes_models)
            .env("BMB_DV_ALLOW_CUSTOM_MODELS", "1");
        c
    };

    // 1. Malformed BED fails with input exit code 3 before device/model checks.
    let bad = base_cmd()
        .arg("--targets")
        .arg(&bad_bed)
        .args(["--wes", "--emit-gvcf", "--plan", "--json"])
        .output()
        .unwrap();
    expect_code(&bad, 3);
    let bad_json: Value = serde_json::from_slice(&bad.stdout).unwrap();
    assert!(
        bad_json["error"]
            .as_str()
            .is_some_and(|e| e.contains("invalid BED interval")),
        "{bad_json}"
    );

    // 2. Unsupported flags (e.g. --reports) remain strictly rejected.
    let unsup = base_cmd()
        .arg("--targets")
        .arg(&good_bed)
        .args(["--wes", "--emit-gvcf", "--reports", "--plan", "--json"])
        .output()
        .unwrap();
    expect_code(&unsup, 3);
    let unsup_json: Value = serde_json::from_slice(&unsup.stdout).unwrap();
    assert!(
        unsup_json["error"]
            .as_str()
            .is_some_and(|e| e.contains("--reports")),
        "{unsup_json}"
    );

    // 2b. Comments-only BED and non-overlapping chromosome naming BED fail with exit code 3 before device checks.
    for (bed_path, needle) in [
        (&empty_bed, "no callable intervals"),
        (&mismatch_bed, "no intervals intersecting"),
    ] {
        let res = base_cmd()
            .arg("--targets")
            .arg(bed_path)
            .args(["--wes", "--emit-gvcf", "--plan", "--json"])
            .output()
            .unwrap();
        expect_code(&res, 3);
        let j: Value = serde_json::from_slice(&res.stdout).unwrap();
        assert!(
            j["error"].as_str().is_some_and(|e| e.contains(needle)),
            "expected {needle:?} in {j}"
        );
    }

    // 2c. WGS-only --dv-pcr-filter is rejected in --wes mode with exit code 3.
    let pcr_wes = base_cmd()
        .arg("--targets")
        .arg(&good_bed)
        .args(["--wes", "--dv-pcr-filter", "--plan", "--json"])
        .output()
        .unwrap();
    expect_code(&pcr_wes, 3);
    let pcr_json: Value = serde_json::from_slice(&pcr_wes.stdout).unwrap();
    assert!(
        pcr_json["error"]
            .as_str()
            .is_some_and(|e| e.contains("--dv-pcr-filter") && e.contains("--wes")),
        "{pcr_json}"
    );

    // 2d. --emit-gvcf without --targets is accepted cleanly (WGS gVCF mode).
    let wgs_models = scratch.0.join("wgs_models");
    fs::create_dir_all(&wgs_models).unwrap();
    fs::write(wgs_models.join(bmb_dv::SM_WEIGHTS_FILE), b"dummy").unwrap();
    fs::write(wgs_models.join(bmb_dv::INC_WEIGHTS_FILE), b"dummy").unwrap();
    fs::write(wgs_models.join(bmb_dv::SCHEDULE_FILE), b"CONV 1 0 0 2 2 0\n").unwrap();
    let mut wgs_gvcf_cmd = bmb();
    let wgs_gvcf = wgs_gvcf_cmd
        .args(["germline", "--caller", "deepvariant", "--emit-gvcf", "--plan", "--json"])
        .arg("--fastq1")
        .arg(&r1)
        .arg("--fastq2")
        .arg(&r2)
        .arg("--reference")
        .arg(&fasta)
        .arg("--outdir")
        .arg(&out_dir)
        .args(["--sample", "HG002", "--prefix", "HG002"])
        .arg("--model-dir")
        .arg(&wgs_models)
        .env("BMB_DV_ALLOW_CUSTOM_MODELS", "1")
        .output()
        .unwrap();
    let wgs_code = wgs_gvcf.status.code().unwrap_or(-1);
    assert!(
        wgs_code == 0 || wgs_code == 4,
        "WGS --emit-gvcf without --targets must succeed (0) or report gpu-unavailable (4), got {wgs_code}: {}",
        String::from_utf8_lossy(&wgs_gvcf.stdout)
    );

    // 2e. Reusing an --outdir holding a prior gVCF without --emit-gvcf fails with exit code 3
    //     before device checks (preserving the output-directory reuse guarantee).
    let stale_out = scratch.0.join("stale_gvcf_out");
    fs::create_dir_all(&stale_out).unwrap();
    fs::write(stale_out.join("HG002.deepvariant.g.vcf.gz"), b"old_gvcf").unwrap();
    fs::write(stale_out.join("HG002.deepvariant.g.vcf.gz.tbi"), b"old_tbi").unwrap();
    let stale_res = bmb()
        .args(["germline", "--caller", "deepvariant", "--wes", "--plan", "--json"])
        .arg("--targets")
        .arg(&good_bed)
        .arg("--fastq1")
        .arg(&r1)
        .arg("--fastq2")
        .arg(&r2)
        .arg("--reference")
        .arg(&fasta)
        .arg("--outdir")
        .arg(&stale_out)
        .args(["--sample", "HG002", "--prefix", "HG002"])
        .arg("--model-dir")
        .arg(&wes_models)
        .env("BMB_DV_ALLOW_CUSTOM_MODELS", "1")
        .output()
        .unwrap();
    expect_code(&stale_res, 3);
    let stale_json: Value = serde_json::from_slice(&stale_res.stdout).unwrap();
    assert!(
        stale_json["error"]
            .as_str()
            .is_some_and(|e| e.contains("HG002.deepvariant.g.vcf.gz") && e.contains("would not replace")),
        "{stale_json}"
    );

    // 3. Valid --wes --targets --emit-gvcf --plan --json succeeds on GPU builds (0)
    //    listing both VCF and gVCF + TBI outputs, or reports gpu-unavailable on CPU builds (4).
    let ok = base_cmd()
        .arg("--targets")
        .arg(&good_bed)
        .args(["--wes", "--emit-gvcf", "--plan", "--json"])
        .output()
        .unwrap();
    let code = ok.status.code().unwrap_or(-1);
    let plan_json: Value = serde_json::from_slice(&ok.stdout).unwrap();
    if code == 0 {
        assert_eq!(plan_json["status"], "ready");
        assert_eq!(plan_json["caller"], "deepvariant");
        let outputs: Vec<&str> = plan_json["outputs"]
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|v| v.as_str())
            .collect();
        for suffix in [
            "HG002.deepvariant.vcf.gz",
            "HG002.deepvariant.vcf.gz.tbi",
            "HG002.deepvariant.g.vcf.gz",
            "HG002.deepvariant.g.vcf.gz.tbi",
        ] {
            assert!(
                outputs.iter().any(|p| p.ends_with(suffix)),
                "missing planned output {suffix} in {outputs:?}"
            );
        }
    } else {
        assert_eq!(code, 4, "expected exit 0 or 4, got {code}: {plan_json}");
        assert_eq!(plan_json["fallback_reason"], "gpu-unavailable");
        // Without --plan, CPU-only build writes run.json recording targets.bed in inputs.
        let run_out = base_cmd()
            .arg("--targets")
            .arg(&good_bed)
            .args(["--wes", "--emit-gvcf"])
            .output()
            .unwrap();
        expect_code(&run_out, 4);
        let summary: Value =
            serde_json::from_slice(&fs::read(out_dir.join("run.json")).unwrap()).unwrap();
        let inputs: Vec<&str> = summary["inputs"]
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|v| v["path"].as_str())
            .collect();
        assert!(
            inputs.iter().any(|p| p.ends_with("targets.bed")),
            "expected targets.bed in run.json inputs: {inputs:?}"
        );
        return;
    }
    assert!(!out_dir.exists(), "--plan must not create outdir");
}
