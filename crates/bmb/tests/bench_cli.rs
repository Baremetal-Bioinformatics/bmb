//! Run the no-download smoke benchmark and validate its sealed evidence.

#[path = "../../../test-support/fixtures.rs"]
mod fixture;

use std::io::ErrorKind;
use std::path::Path;
use std::process::Command;

#[test]
fn quick_bench_writes_v2_evidence_that_passes_the_checker() {
    let has_python3 = match Command::new("python3").arg("--version").output() {
        Ok(out) => {
            assert!(out.status.success(), "python3 --version failed");
            true
        }
        Err(err) if err.kind() == ErrorKind::NotFound => false,
        Err(err) => panic!("running python3: {err}"),
    };
    if !fixture::check(
        has_python3,
        "python3 on PATH for scripts/check_evidence.py integration test",
    ) {
        return;
    }

    let dir = std::env::temp_dir().join(format!("bmb-bench-cli-{}", std::process::id()));
    std::fs::create_dir(&dir).unwrap();
    let report = dir.join("evidence.json");
    let bench = Command::new(env!("CARGO_BIN_EXE_bmb"))
        .args([
            "bench", "--tier", "quick", "--threads", "2",
            "--wall-meter-wh", "0.0000125", "--wall-meter-note", "external meter sample", "--out",
        ])
        .arg(&report)
        .arg("--workdir")
        .arg(dir.join("work"))
        .env("BMB_MACHINE_ID_FILE", dir.join("machine-id"))
        .output()
        .unwrap();
    assert!(
        bench.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&bench.stdout),
        String::from_utf8_lossy(&bench.stderr)
    );

    let checker = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../scripts/check_evidence.py");
    let checked = Command::new("python3")
        .arg(checker)
        .arg("--allow-debug")
        .arg(&report)
        .output()
        .unwrap();
    assert!(checked.status.success(), "{}", String::from_utf8_lossy(&checked.stderr));

    let wall_meter = Command::new("python3")
        .args(["-c", r#"
import json, math, sys
with open(sys.argv[1], encoding="utf-8") as f:
    record = json.load(f)
metrics = record["metrics"]
energy = metrics["energy"]
assert record["energy_source_class"] == "wall-meter"
assert energy["attached"] == "user"
assert energy["note"] == "external meter sample"
assert energy["wh"] == 0.0000125
assert math.isclose(energy["avg_watts"], energy["wh"] * 3600 / metrics["wall_s"])
assert "telemetry" not in energy
"#])
        .arg(&report)
        .output()
        .unwrap();
    assert!(wall_meter.status.success(), "{}", String::from_utf8_lossy(&wall_meter.stderr));
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn bench_rejects_invalid_wall_meter_values_before_starting() {
    let work = std::env::temp_dir().join(format!("bmb-bench-invalid-meter-{}", std::process::id()));
    for value in ["0", "-1", "NaN", "inf", "-inf", "1e400"] {
        let bench = Command::new(env!("CARGO_BIN_EXE_bmb"))
            .args(["bench", "--wall-meter-wh", value, "--workdir"])
            .arg(&work)
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&bench.stderr);
        assert!(!bench.status.success(), "accepted {value}");
        assert!(stderr.contains("expected a positive finite number of Watt-hours"), "{stderr}");
        assert!(!work.exists(), "started a benchmark for {value}");
    }
}

#[test]
fn malformed_manifest_fails_before_pipeline_launch() {
    let dir = std::env::temp_dir().join(format!("bmb-bench-manifest-{}", std::process::id()));
    std::fs::create_dir(&dir).unwrap();
    std::fs::write(dir.join("bad.tsv"), "# comment\nx\tbad\t1\n").unwrap();
    let bench = Command::new(env!("CARGO_BIN_EXE_bmb"))
        .current_dir(&dir)
        .args([
            "bench", "--tier", "manifest", "--manifest", "bad.tsv",
            "--fastq1", "missing.R1", "--fastq2", "missing.R2",
            "--reference", "missing.ref", "--targets", "missing.bed",
            "--workdir", "work", "--out", "evidence.json",
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&bench.stderr);
    assert!(!bench.status.success());
    assert!(stderr.contains("manifest line 2: expected SHA-256"), "{stderr}");
    assert!(!dir.join("work/bmb-run.log").exists());
    assert!(!dir.join("evidence.json").exists());
    std::fs::remove_dir_all(dir).unwrap();
}
