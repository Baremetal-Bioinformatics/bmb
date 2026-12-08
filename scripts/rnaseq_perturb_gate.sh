#!/usr/bin/env bash
# Gate `nomics rnaseq` against nf-core/rnaseq 3.27.0 on the cases made by
# scripts/rnaseq_perturb_cases.sh. No reference tool is run here.
#
#   scripts/rnaseq_perturb_gate.sh [CASES_DIR]      NOMICS=path/to/nomics, NOMICS_ARGS="--no-gpu" etc.
#   default CASES_DIR=~/omics/runs/rnaseq-perturb
#   FASTQC_DUP_V110_DIR defaults to CASES_DIR/fastqc-dup-v1.1.0, with one report directory per case.
#   The committed exact-output pins are selected by the case name.
#
# Per case, file by file with scripts/rnaseq_val_compare.py (bytes, gzip-decoded bytes, FastQC zip
# members, BAM record streams, or a docs/GATES.md normalization):
#   1. the reference against itself: t1a vs t1b. A file that differs between two identical
#      single-thread reference runs is not gated (reported as unstable).
#   2. nomics against t1a. Every stable golden file nomics writes must match or have its measured
#      residual pinned. The trimmed FastQC reports and RSeQC endpoint are checked regardless of
#      repeat stability. Golden files nomics
#      does not write are counted as not written, never as passes.
#   3. nomics against d1 (default STAR threads), reported only.
#   4. fastqc-dup-v1.1.0 checks exact duplication module and summary line bytes separately.
set -uo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
bin=${NOMICS:-$REPO/target/release/nomics}
C=${1:-$HOME/omics/runs/rnaseq-perturb}
UR=${UR:-$HOME/omics/data/rnaseq}
OUT=${GATE_OUT:-$C/gate-$(date +%Y%m%d-%H%M%S)}
FASTQC_DUP=${FASTQC_DUP_V110_DIR:-$C/fastqc-dup-v1.1.0}
mkdir -p "$OUT"
cmpy() { python3 -I "$REPO/scripts/rnaseq_val_compare.py" "$@"; }
pass=0 fail=0
while IFS=$'\t' read -r name sample f1 f2 strand <&3; do
  # The unaltered input is covered by the standalone tier0 golden comparison.
  [ "$name" = same ] && continue
  G=$C/$name
  for r in t1a t1b d1; do [ -f "$G/$r/DONE" ] || { echo "FAIL $name  (reference run $r missing)"; fail=$((fail + 1)); continue 2; }; done
  o=$OUT/$name; mkdir -p "$o"
  # shellcheck disable=SC2086
  if ! /usr/bin/time -v -o "$o/time.txt" "$bin" rnaseq --sample "$sample" --r1 "$f1" --r2 "$f2" --strandedness "$strand" \
       --genome-dir "$UR/index/star_chr20_22" --fasta "$UR/reference/chr20_22.fa" --gtf "$UR/reference/chr20_22.gtf" \
       --outdir "$o/out" ${NOMICS_ARGS:-} > "$o/run.log" 2>&1; then
    echo "FAIL $name  (nomics failed: $(tail -n 1 "$o/run.log"))"; fail=$((fail + 1)); continue
  fi
  dup_table="$o/fastqc-dup-v1.1.0.tsv"
  if ! cmpy "$FASTQC_DUP/$name" "$o/out/fastqc/trim" --fastqc-dup-v1.1.0 > "$dup_table"; then
    echo "FAIL $name fastqc-dup-v1.1.0 ($dup_table)"
    cat "$dup_table"
    exit 1
  fi
  echo "PASS $name fastqc-dup-v1.1.0 ($dup_table)"
  if ! cmpy "$G/t1a/results" "$G/t1b/results" --reference-repeat > "$o/t1a-vs-t1b.tsv" 2> "$o/t1a-vs-t1b.log"; then
    echo "FAIL $name  (repeat comparison failed)"; fail=$((fail + 1)); continue
  fi
  awk -F'\t' 'NR > 1 && !/^#/ {print ($1 == "DIFF" || $1 == "MISSING" ? "DIFF" : "SAME") " ./" $3}' "$o/t1a-vs-t1b.tsv" > "$o/stability.txt"
  pins="$REPO/docs/validation/rnaseq-residuals/$name.tsv"
  if ! cmpy "$G/t1a/results" "$o/out" --r1r2 "$o/stability.txt" --nomics "$bin" \
       --accepted-residuals "$pins" > "$o/vs-t1a.tsv" 2> "$o/vs-t1a.log"; then
    echo "FAIL $name  (golden comparison failed)"
    awk -F'\t' '$1 == "DIFF" {print}' "$o/vs-t1a.tsv"
    cat "$o/vs-t1a.log"
    fail=$((fail + 1)); continue
  fi
  if ! cmpy "$G/d1/results" "$o/out" > "$o/vs-d1.tsv" 2> "$o/vs-d1.log"; then
    echo "FAIL $name  (default-thread comparison failed)"; fail=$((fail + 1)); continue
  fi
  read -r stable unstable compared matched residuals missing extra < <(awk -F'\t' '
    NR == 1 || /^#/ {next}
    $1 == "EXTRA" {x++; next}
    $2 != "SAME" {u++; next}
    {s++}
    $1 == "MISSING" {m++; next}
    {c++}
    $1 == "residual" {r++; next}
    {k++}
    END {print s+0, u+0, c+0, k+0, r+0, m+0, x+0}' "$o/vs-t1a.tsv")
  d1match=$(awk -F'\t' 'NR > 1 && !/^#/ && $1 != "DIFF" && $1 != "MISSING" && $1 != "EXTRA"' "$o/vs-d1.tsv" | wc -l | tr -d ' ')
  detail="$matched/$compared stable golden files match t1a; $residuals with pinned residuals; $unstable unstable between t1a and t1b; $missing stable files not written; $extra extra; vs d1: $d1match match"
  pass=$((pass + 1))
  echo "PASS $name  ($detail)"
done 3< "$C/cases.tsv"
echo "rnaseq perturbation gate: $pass pass, $fail fail (tables in $OUT)"
(( fail == 0 && pass > 0 ))
