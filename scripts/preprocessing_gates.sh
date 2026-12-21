# Shared by full_exome.sh and somatic_run_gate.sh. Same comparators and normalizations.
_PREPROC_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# shellcheck source=scripts/gate_cmp.sh
. "$_PREPROC_DIR/gate_cmp.sh"

preprocessing_gates() {
gate_fail=0
gate() {
  local name=$1; shift
  : "${gate_fail:=0}"
  if "$@" > "$OUT/gate_$name.log" 2>&1; then
    echo "PASS $name" >> "$G"
  else
    echo "FAIL $name (see gate_$name.log)" >> "$G"
    gate_fail=$((gate_fail + 1))
  fi
}
# One fastp task per lane: gate each task's chunks.
local prep_dirs=() f d
if [ -n "${PREP_TASK_COMMANDS:-}" ]; then
  while IFS= read -r f; do
    [ -n "$f" ] || continue
    d=$(dirname "$f")
    [ "$(find "$d" -maxdepth 1 -name '*.fastp.fastq.gz' | wc -l)" -ge 2 ] && [ ! -e "$d/BWAIndex" ] || continue
    prep_dirs+=("$d")
  done <<< "$PREP_TASK_COMMANDS"
else
  for f in "$GOLD"/work/*/*/.command.sh; do
    [ -f "$f" ] || continue
    grep -q 'fastp' "$f" || continue
    d=$(dirname "$f")
    [ "$(find "$d" -maxdepth 1 -name '*.fastp.fastq.gz' | wc -l)" -ge 2 ] && [ ! -e "$d/BWAIndex" ] || continue
    prep_dirs+=("$d")
  done
fi
if [ "${#prep_dirs[@]}" -eq 0 ]; then
  echo "FAIL prep_chunks (no golden fastp tasks found)" >> "$G"
  gate_fail=$((gate_fail + 1))
elif [ "${#prep_dirs[@]}" -eq 1 ]; then
  gate "prep_chunks_1" "$BIN/bmb" dev gate-chunks --ours "$OUT/prep" --golden "${prep_dirs[0]}"
else
  local prep_abs lane_rc=0
  prep_abs=$(cd "$OUT/prep" && pwd)
  (
    prep_stage=$(mktemp -d "${TMPDIR:-/tmp}/prep-chunks.XXXXXX") || exit 1
    trap 'rm -rf "${prep_stage:?}"' EXIT INT TERM
    sub_fail=0
    for i in "${!prep_dirs[@]}"; do
      n=$((i + 1))
      lane_dir="$prep_stage/lane_$n"
      mkdir -p "$lane_dir"
      for c in "$prep_abs"/*.fastp.fastq.gz; do
        [ -e "$c" ] || continue
        base=$(basename "$c")
        in_other=0
        for j in "${!prep_dirs[@]}"; do
          [ "$j" -eq "$i" ] && continue
          if [ -e "${prep_dirs[$j]}/$base" ]; then
            in_other=1
            break
          fi
        done
        [ "$in_other" -eq 0 ] && ln -s "$c" "$lane_dir/$base"
      done
      if "$BIN/bmb" dev gate-chunks --ours "$lane_dir" --golden "${prep_dirs[$i]}" > "$OUT/gate_prep_chunks_$n.log" 2>&1; then
        echo "PASS prep_chunks_$n" >> "$G"
      else
        echo "FAIL prep_chunks_$n (see gate_prep_chunks_$n.log)" >> "$G"
        sub_fail=$((sub_fail + 1))
      fi
    done
    [ "$sub_fail" -gt 125 ] && sub_fail=125
    exit "$sub_fail"
  ) || lane_rc=$?
  gate_fail=$((gate_fail + lane_rc))
fi
for b in "$OUT"/mapped/$P[.-]*.bam; do
  name=$(basename "$b")
  gold=$GOLD/results/preprocessing/mapped/$P/$name
  [ -e "$gold" ] || gold=$(find "$GOLD/work" -name "$name" -type f | head -1)
  gate "mapped_${name%.bam}" "$BIN/bmb" dev gate-bam --ours "$b" --golden "$gold"
done
gate md_bam "$BIN/bmb" dev gate-bam --ours "$OUT/$P.md.bam" --golden "$GOLD/results/preprocessing/markduplicates/$P/$P.md.bam"
gold_metrics=${GOLD_METRICS:-$(find "$GOLD/results/reports" -name '*.md.bam.metrics' | head -1)}
gate md_metrics same_md_metrics --diff "$OUT/$P.md.metrics" "$gold_metrics"
gate recal_table "$BIN/bmb" dev gate-report --ours "$OUT/$P.recal.table" --golden "$GOLD/results/preprocessing/recal_table/$P/$P.recal.table"
gate recal_bam "$BIN/bmb" dev gate-bam --ours "$OUT/$P.recal.bam" --golden "$GOLD/results/preprocessing/recalibrated/$P/$P.recal.bam"
}
