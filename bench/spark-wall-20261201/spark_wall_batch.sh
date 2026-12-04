#!/usr/bin/env bash
# #94 phase 1: back-to-back bench batches on the Spark, timed so wall energy can be
# integrated afterwards from Home Assistant (sensor.pdu_outlet_power,
# ~67 s updates). Writes UTC timestamps to $LOG; nothing is sealed with wall energy here.
#
# Run detached under the heavy-job lock, e.g.:
#   nohup timeout 4h flock ${NOMICS_LOCK:-$HOME/.cache/uni-rnaseq-resource.lock} \
#     bash ~/omics/new_omics/spark_wall_batch.sh > ~/omics/logs/94-wall.out 2>&1 &
#
# Env (defaults are the paths used for #106's end-to-end check; set the tier1 ones):
#   NOMICS   nomics binary            (~/omics/new_omics/target/release/nomics)
#   T0DIR    fetched tier0 dir        (~/omics/data/fetch-e2e)
#   T1_FQ1, T1_FQ2, T1_REF, T1_BED    tier1 inputs (required for the tier1 batch)
#   T1_EXTRA  the tier1 golden's --sample/--prefix/--read-group-ds flags (unquoted)
#   WINDOW   seconds per batch        (900)   IDLE seconds of idle before/after (300)
set -euo pipefail
T1_EXTRA=${T1_EXTRA:-}
NOMICS=${NOMICS:-$HOME/omics/new_omics/target/release/nomics}
REPO=${REPO:-$HOME/omics/new_omics}
T0DIR=${T0DIR:-$HOME/omics/data/fetch-e2e}
WINDOW=${WINDOW:-900}; IDLE=${IDLE:-300}
OUT=${OUT:-$HOME/omics/runs/94-wall-$(date -u +%Y%m%dT%H%M%SZ)}
LOG=$OUT/timeline.tsv
mkdir -p "$OUT"
now() { date -u +%Y-%m-%dT%H:%M:%S.%3NZ; }
mark() { printf '%s\t%s\n' "$(now)" "$*" >> "$LOG"; }
printf 'utc\tevent\n' > "$LOG"
mark "host $(uname -n | sha256sum | cut -c1-8) nomics $("$NOMICS" --version 2>&1 | head -1) commit $(git -C "$REPO" rev-parse --short HEAD)"

batch() { # name, then the bench args
  local name=$1; shift
  mark "idle_start $name"; sleep "$IDLE"; mark "idle_end $name"
  mark "batch_start $name"
  local n=0 fail=0 t0=$SECONDS
  while (( SECONDS - t0 < WINDOW )); do
    n=$((n+1)); local ev="$OUT/$name-$n.json"
    if "$NOMICS" bench "$@" --energy --out "$ev" > "$OUT/$name-$n.log" 2>&1; then
      mark "run_ok $name $n"
    else
      mark "run_fail $name $n"; fail=$((fail+1))
    fi
    [[ $name == quick ]] && rm -f "$ev"  # thousands of these; keep logs only for failures
    [[ $name == quick && $fail == 0 ]] && rm -f "$OUT/$name-$n.log"
  done
  mark "batch_end $name runs=$n failed=$fail"
}

batch quick --tier quick
batch tier0 --tier manifest --manifest "$REPO/reference/tier0-wes-20261008-r1.digest.tsv" \
  --fastq1 "$T0DIR/tier0_1.fastq.gz" --fastq2 "$T0DIR/tier0_2.fastq.gz" \
  --reference "$T0DIR/GATK.GRCh38" --targets "$T0DIR/Agilent_v7.bed" \
  --sample HG002_HG002_WES --prefix HG002_WES \
  --read-group-ds "$HOME/omics/ref/GATK.GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta"
if [[ -n "${T1_FQ1:-}" ]]; then
  WINDOW=${T1_WINDOW:-1800} batch tier1 --tier manifest --manifest "$REPO/reference/tier1-wes-20261008-r1.digest.tsv" \
    --fastq1 "$T1_FQ1" --fastq2 "$T1_FQ2" --reference "$T1_REF" --targets "$T1_BED" $T1_EXTRA
fi
mark "idle_start tail"; sleep "$IDLE"; mark "idle_end tail"
mark done
