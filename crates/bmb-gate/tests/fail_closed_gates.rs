//! Regression tests for fail-closed shell and Python gate scripts.
#[path = "../../../test-support/fixtures.rs"]
mod fixture;

use std::io::ErrorKind;
use std::path::{Path, PathBuf};
use std::process::Command;

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .parent()
        .unwrap()
        .to_path_buf()
}

const MODIFIED_SCRIPTS: &[&str] = &[
    "scripts/gate_cmp.sh",
    "scripts/full_exome.sh",
    "scripts/preprocessing_gates.sh",
    "scripts/wgs30_resume_gate.sh",
    "scripts/fused_spark_gate.sh",
    "scripts/qc_run_gate.sh",
    "scripts/qc_bam_gate.sh",
    "scripts/qc_reads_gate.sh",
    "scripts/nfcore/dropin_run.sh",
    "scripts/somatic_chain_gate.sh",
    "scripts/somatic_filter_gate.sh",
    "scripts/somatic_boundary1_gate.sh",
    "scripts/somatic_mutect2_regions_gate.sh",
    "scripts/goldens/exome_golden.sh",
    "scripts/goldens/genome_golden.sh",
];

const NO_PROCSUB_CMP_SCRIPTS: &[&str] = &[
    "scripts/qc_run_gate.sh",
    "scripts/qc_bam_gate.sh",
    "scripts/qc_reads_gate.sh",
    "scripts/preprocessing_gates.sh",
    "scripts/nfcore/dropin_run.sh",
    "scripts/somatic_chain_gate.sh",
    "scripts/somatic_filter_gate.sh",
    "scripts/somatic_boundary1_gate.sh",
    "scripts/somatic_mutect2_regions_gate.sh",
    "scripts/goldens/exome_golden.sh",
    "scripts/goldens/genome_golden.sh",
];

#[test]
fn modified_shell_scripts_pass_bash_syntax_check() {
    let root = repo_root();
    for rel in MODIFIED_SCRIPTS {
        let path = root.join(rel);
        let out = Command::new("bash")
            .args(["-n", path.to_str().unwrap()])
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "bash -n failed on {rel}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
}

#[test]
fn gate_scripts_do_not_mask_producer_crashes_with_process_substitution() {
    let root = repo_root();
    for rel in NO_PROCSUB_CMP_SCRIPTS {
        let text = std::fs::read_to_string(root.join(rel)).unwrap();
        for (idx, line) in text.lines().enumerate() {
            let trimmed = line.trim_start();
            if trimmed.starts_with('#') {
                continue;
            }
            assert!(
                !line.contains("cmp -s <(")
                    && !line.contains("diff <(")
                    && !line.contains("paste -d '\\n' <("),
                "{rel}:{} still uses process substitution for comparison: {line}",
                idx + 1
            );
        }
    }
}

#[test]
fn gate_cmp_helpers_fail_closed_on_crashes_and_corrupt_inputs() {
    let root = repo_root();
    let helper = root.join("scripts/gate_cmp.sh");
    let script = r#"
set -uo pipefail
source "$1"
tmp=$(mktemp -d "${TMPDIR:-/tmp}/gate-cmp-test.XXXXXX")
trap 'rm -rf "$tmp"' EXIT

# 1. same_gz: identical valid gzip passes, differing fails.
printf 'alpha\nbeta\n' | gzip -c > "$tmp/g1.gz"
printf 'alpha\nbeta\n' | gzip -c > "$tmp/g2.gz"
printf 'alpha\ngamma\n' | gzip -c > "$tmp/g3.gz"
same_gz "$tmp/g1.gz" "$tmp/g2.gz" || { echo "identical gz should pass" >&2; exit 1; }
! same_gz "$tmp/g1.gz" "$tmp/g3.gz" || { echo "differing gz should fail" >&2; exit 1; }

# 2. same_gz: two corrupt or empty files must FAIL (not empty == empty).
printf 'not-a-gzip-stream' > "$tmp/bad1.gz"
printf 'not-a-gzip-stream' > "$tmp/bad2.gz"
: > "$tmp/empty1.gz"
: > "$tmp/empty2.gz"
! same_gz "$tmp/bad1.gz" "$tmp/bad2.gz" 2>/dev/null || { echo "corrupt gz pair must fail" >&2; exit 1; }
! same_gz "$tmp/empty1.gz" "$tmp/empty2.gz" 2>/dev/null || { echo "empty gz pair must fail" >&2; exit 1; }
! same_gz "$tmp/missing1.gz" "$tmp/missing2.gz" 2>/dev/null || { echo "missing gz pair must fail" >&2; exit 1; }

# 3. same_gz: crashed gzip binary on PATH must FAIL.
mkdir -p "$tmp/badbin"
printf '#!/usr/bin/env bash\nexit 137\n' > "$tmp/badbin/gzip"
chmod +x "$tmp/badbin/gzip"
! PATH="$tmp/badbin:$PATH" same_gz "$tmp/g1.gz" "$tmp/g2.gz" 2>/dev/null \
  || { echo "crashed gzip decoder must fail" >&2; exit 1; }

# 4. same_transformed: failing normalizer or empty output must FAIL.
printf 'row1\nrow2\n' > "$tmp/f1"
printf 'row1\nrow2\n' > "$tmp/f2"
printf 'row1\nrow3\n' > "$tmp/f3"
good_norm() { cat "$1"; }
fail_norm() { return 1; }
empty_norm() { return 0; }
same_transformed "$tmp/f1" "$tmp/f2" good_norm || { echo "matching transform should pass" >&2; exit 1; }
! same_transformed "$tmp/f1" "$tmp/f3" good_norm || { echo "differing transform should fail" >&2; exit 1; }
! same_transformed "$tmp/f1" "$tmp/f2" fail_norm || { echo "failing normalizer must fail" >&2; exit 1; }
! same_transformed "$tmp/f1" "$tmp/f2" empty_norm || { echo "empty normalizer output must fail" >&2; exit 1; }

# 5. same_md_metrics: drops lines 2 and 4; rejects differing, empty, or missing files.
printf 'L1\nCMD_A\nL3\nTIME_A\nL5\n' > "$tmp/m1"
printf 'L1\nCMD_B\nL3\nTIME_B\nL5\n' > "$tmp/m2"
printf 'L1\nCMD_B\nL3\nTIME_B\nDIFF\n' > "$tmp/m3"
printf 'L1\nCMD_A\n' > "$tmp/m_short"
same_md_metrics "$tmp/m1" "$tmp/m2" || { echo "metrics differing only on lines 2,4 should pass" >&2; exit 1; }
! same_md_metrics "$tmp/m1" "$tmp/m3" || { echo "metrics differing on line 5 must fail" >&2; exit 1; }
! same_md_metrics "$tmp/missing1" "$tmp/missing2" 2>/dev/null || { echo "missing metrics must fail" >&2; exit 1; }
: > "$tmp/m_empty"
! same_md_metrics "$tmp/m_empty" "$tmp/m_empty" || { echo "empty metrics must fail" >&2; exit 1; }

# 6. same_fastqc_zip: corrupt zip archives on both sides must FAIL.
printf 'not-a-zip' > "$tmp/z1.zip"
printf 'not-a-zip' > "$tmp/z2.zip"
! same_fastqc_zip "$tmp/z1.zip" "$tmp/z2.zip" 2>/dev/null || { echo "corrupt zips must fail" >&2; exit 1; }
"#;
    let out = Command::new("bash")
        .args(["-c", script, "--", helper.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "gate_cmp.sh regression test failed:\nstdout: {}\nstderr: {}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
}

#[test]
fn preprocessing_gates_tracks_gate_failures() {
    let root = repo_root();
    let preproc = root.join("scripts/preprocessing_gates.sh");
    let script = r#"
set -euo pipefail
source "$1"
tmp=$(mktemp -d "${TMPDIR:-/tmp}/preproc-gate-test.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
OUT=$tmp
G=$tmp/gates.txt
: > "$G"
gate_fail=0
# Define gate via the same implementation in preprocessing_gates by invoking a mock run?
# Directly source and verify preprocessing_gates sets gate_fail > 0 when a gate fails.
GOLD=$tmp/gold
BIN=$tmp/bin
P=SAMPLE
mkdir -p "$GOLD/work/aa/bb" "$GOLD/results/preprocessing/mapped/$P" \
  "$GOLD/results/preprocessing/markduplicates/$P" \
  "$GOLD/results/preprocessing/recal_table/$P" \
  "$GOLD/results/preprocessing/recalibrated/$P" \
  "$GOLD/results/reports" "$OUT/prep" "$OUT/mapped" "$BIN"
printf '#!/usr/bin/env bash\nexit 1\n' > "$BIN/bmb"
chmod +x "$BIN/bmb"
echo 'fastp' > "$GOLD/work/aa/bb/.command.sh"
touch "$GOLD/work/aa/bb/0001.SAMPLE_R1.fastp.fastq.gz" "$GOLD/work/aa/bb/0001.SAMPLE_R2.fastp.fastq.gz"
touch "$OUT/mapped/$P.0001.bam"
touch "$OUT/$P.md.metrics" "$GOLD/results/reports/SAMPLE.md.bam.metrics"
preprocessing_gates
(( gate_fail > 0 )) || { echo "expected gate_fail > 0, got $gate_fail" >&2; exit 1; }
grep -q '^FAIL ' "$G" || { echo "expected FAIL entries in $G" >&2; exit 1; }
"#;
    let out = Command::new("bash")
        .args(["-c", script, "--", preproc.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "preprocessing_gates failure tracking failed:\nstdout: {}\nstderr: {}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
}

#[test]
fn preprocessing_gates_multilane_handles_relative_out_and_spaces() {
    let root = repo_root();
    let preproc = root.join("scripts/preprocessing_gates.sh");
    let script = r#"
set -euo pipefail
source "$1"
work=$(mktemp -d "${TMPDIR:-/tmp}/preproc-rel-test.XXXXXX") || exit 1
trap 'rm -rf "${work:?}"' EXIT
cd "$work"

export TMPDIR="$work/tmp"
mkdir -p "$TMPDIR"

# Relative OUT path and golden task dirs containing spaces.
OUT="rel out"
GOLD="$work/gold dir"
BIN="$work/bin"
P="SAMPLE"
G="$OUT/gates.txt"
mkdir -p \
  "$GOLD/work/lane 1/task" \
  "$GOLD/work/lane 2/task" \
  "$GOLD/results/preprocessing/mapped/$P" \
  "$GOLD/results/preprocessing/markduplicates/$P" \
  "$GOLD/results/preprocessing/recal_table/$P" \
  "$GOLD/results/preprocessing/recalibrated/$P" \
  "$GOLD/results/reports" \
  "$OUT/prep" "$OUT/mapped" "$BIN"

# Mock bmb binary: for gate-chunks, verify every symlink resolves (test -f),
# contents match golden, and no extra .fastp.fastq.gz files exist in ours.
cat > "$BIN/bmb" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
if [[ ${1:-} == dev && ${2:-} == gate-chunks ]]; then
  shift 2
  ours="" golden=""
  while (( $# )); do
    case $1 in
      --ours) ours=$2; shift 2 ;;
      --golden) golden=$2; shift 2 ;;
      *) shift ;;
    esac
  done
  for g in "$golden"/*.fastp.fastq.gz; do
    base=$(basename "$g")
    [[ -f $ours/$base ]] || { echo "missing or dangling symlink: $ours/$base" >&2; exit 1; }
    cmp -s "$ours/$base" "$g" || { echo "mismatch: $base" >&2; exit 1; }
  done
  for o in "$ours"/*.fastp.fastq.gz; do
    [[ -e $o || -L $o ]] || continue
    [[ -f $o ]] || { echo "dangling symlink: $o" >&2; exit 1; }
    base=$(basename "$o")
    [[ -f $golden/$base ]] || { echo "extra in ours: $base" >&2; exit 1; }
  done
  exit 0
fi
exit 0
EOF
chmod +x "$BIN/bmb"

for lane in 1 2; do
  dir="$GOLD/work/lane $lane/task"
  echo "fastp" > "$dir/.command.sh"
  for mate in 1 2; do
    f="0001.${P}-L${lane}_R${mate}.fastp.fastq.gz"
    printf 'lane %s mate %s\n' "$lane" "$mate" > "$dir/$f"
    cp "$dir/$f" "$OUT/prep/$f"
  done
done
touch "$OUT/mapped/$P.0001.bam"
printf 'L1\nCMD_A\nL3\nTIME_A\nL5\n' > "$OUT/$P.md.metrics"
printf 'L1\nCMD_B\nL3\nTIME_B\nL5\n' > "$GOLD/results/reports/$P.md.bam.metrics"

PREP_TASK_COMMANDS="$GOLD/work/lane 1/task/.command.sh
$GOLD/work/lane 2/task/.command.sh"
GOLD_METRICS="$GOLD/results/reports/$P.md.bam.metrics"

: > "$G"
preprocessing_gates
[[ $gate_fail -eq 0 ]] || { echo "expected gate_fail=0 for valid relative multi-lane OUT, got $gate_fail"; cat "$G"; exit 1; }
[[ $(grep -c '^PASS prep_chunks_' "$G") -eq 2 ]] || { echo "expected 2 PASS prep_chunks rows"; cat "$G"; exit 1; }
# Staging directory must have been cleaned up.
if compgen -G "$TMPDIR/prep-chunks.*" > /dev/null; then
  echo "leaked prep-chunks temp dir in $TMPDIR" >&2
  exit 1
fi

# Injecting an unexpected extra chunk in relative OUT/prep must fail.
printf 'extra\n' > "$OUT/prep/0099.${P}-EXTRA_R1.fastp.fastq.gz"
: > "$G"
preprocessing_gates
(( gate_fail > 0 )) || { echo "expected gate_fail > 0 for extra chunk"; cat "$G"; exit 1; }
grep -q '^FAIL prep_chunks_1 ' "$G" || { echo "expected FAIL prep_chunks_1"; cat "$G"; exit 1; }
"#;
    let out = Command::new("bash")
        .args(["-c", script, "--", preproc.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "multi-lane relative OUT preprocessing_gates test failed:\nstdout: {}\nstderr: {}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
}

#[test]
fn rnaseq_val_compare_python_unit_tests_pass() {
    let has_python3 = match Command::new("python3").arg("--version").output() {
        Ok(out) => out.status.success(),
        Err(err) if err.kind() == ErrorKind::NotFound => false,
        Err(err) => panic!("running python3: {err}"),
    };
    if !fixture::check(
        has_python3,
        "python3 on PATH for scripts/test_rnaseq_val_compare.py",
    ) {
        return;
    }
    let root = repo_root();
    let out = Command::new("python3")
        .args([
            "-m",
            "unittest",
            "discover",
            "-s",
            root.join("scripts").to_str().unwrap(),
            "-p",
            "test_rnaseq_val_compare.py",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "test_rnaseq_val_compare.py failed:\nstdout: {}\nstderr: {}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
}
