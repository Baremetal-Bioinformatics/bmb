#!/usr/bin/env bash
# Short timing lane v2: resume one wgs30 stage from a frozen KEEP=1 run, on an APFS clone.
# Usage: env <knobs> bash studio_lane.sh <stage: align|markdup|hc> <arm worktree name> <outdir>
#   align:   NOMICS_ALIGN_CHUNKS=1,2,3 (1-based list) is required
#   markdup: NOMICS_STOP_AFTER=bqsr gives the markdup-only lane (HC skipped)
# Env: FROZEN (default ~/omics/runs/screen-20261202/f0-main-keep), NOMICS_THREADS (36), SA (2),
#      POWER=1, KEEP=1 (keep bulk outputs), FULL_DIGEST=1 (also a full --no-cache digest of the run).
# Never builds: the arm's binary must already exist in ~/omics/build/scr-<arm>.
#
# Gate (v2, after the 2026-12-03 review):
#  - provenance: every output the resumed stages produce is deleted from the clone before the run
#    and must be recreated (mtime after the lane start); stages.tsv must list exactly the expected
#    stages; for align, the log must list exactly the selected chunks;
#  - upstream inputs are made read-only and must be unchanged (mode and mtime) after the run;
#  - every regenerated file is compared (cmp) with the frozen run's file. If all are byte-identical,
#    digests.tsv is assembled from frozen rows (identical bytes imply identical digests). Otherwise
#    (v2.1) the run gets a full uncached digest, and each differing file's normalised digest row must
#    equal the frozen row: BAM and metrics headers embed the command line (outdir, binary path,
#    --resume-from), so byte identity is impossible there; the digests' normalisation is the gate.
#    Either way the assembled digests must pass the golden (41/41, verdict PASS);
#  - rc 0, zero GPU failure lines, and a GPU warm-up for align.
set -euo pipefail
stage=${1:?align|markdup|hc} arm=${2:?arm} OUT=${3:?outdir}
O=$HOME/omics
FROZEN=${FROZEN:-$O/runs/screen-20261202/f0-main-keep}
REPO=$HOME/src/nomics-wt/$arm
BIN=$O/build/scr-$arm/release/nomics
REF=$O/ref/GATK.GRCh38; BUNDLE=$REF/Annotation/GATKBundle; DBSNP=$BUNDLE/dbsnp_146.hg38.vcf.gz
P=HG002_WGS30; FQ=$O/data/wgs30/SRR14724532
BED=$REF/Annotation/intervals/wgs_calling_regions_noseconds.hg38.bed
GOLDEN=$REPO/reference/wgs30-x86-r1.digest.tsv
RG_DS=/data/omics/ref/GATK.GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
SA=${SA:-2}; THREADS=${NOMICS_THREADS:-$(sysctl -n hw.ncpu)}
[[ -x $BIN ]] || { echo "no binary $BIN" >&2; exit 2; }
[[ -e $OUT ]] && { echo "$OUT exists" >&2; exit 2; }
[[ -s $FROZEN/digests.tsv ]] || { echo "frozen run incomplete: $FROZEN" >&2; exit 2; }
now() { perl -MTime::HiRes=time -e 'printf "%.6f\n", time'; }

# Outputs (paths relative to the run dir), digest rows, and stages per lane.
outputs=() rows=() stages_expected=()
case $stage in
  align)
    [[ -n ${NOMICS_ALIGN_CHUNKS:-} ]] || { echo "align lane needs NOMICS_ALIGN_CHUNKS" >&2; exit 2; }
    chunks=()
    IFS=, read -ra cs <<< "$NOMICS_ALIGN_CHUNKS"
    for c in "${cs[@]}"; do
      n=$(printf %04d "$c"); chunks+=("$n")
      outputs+=("mapped/$P.$n.bam"); rows+=("mapped/$P.$n.bam")
    done
    stages_expected=(align) ;;
  markdup)
    outputs=("$P.md.bam" "$P.md.metrics" "$P.recal.table" "$P.recal.bam")
    rows=(md_bam md_metrics recal_table recal_bam)
    stages_expected=(markdup bqsr)
    if [[ ${NOMICS_STOP_AFTER:-} != bqsr ]]; then
      outputs+=("$P.haplotypecaller.vcf.gz"); rows+=(vcf); stages_expected+=(haplotypecaller)
    fi ;;
  hc)
    outputs=("$P.haplotypecaller.vcf.gz"); rows=(vcf); stages_expected=(haplotypecaller) ;;
  *) echo "unknown stage $stage" >&2; exit 2 ;;
esac

cp -cR "$FROZEN" "$OUT"            # APFS clone: instant, shares blocks with the frozen run
rm -f "$OUT"/{summary.txt,digests.tsv,digest-compare.txt,digest.log,time.txt,power.txt,stages.tsv,gate.txt}
mv "$OUT/run.log" "$OUT/frozen-run.log" 2>/dev/null || true
for f in "${outputs[@]}"; do rm -f "$OUT/$f" "$OUT/$f.gen"; done
# Upstream inputs: every remaining digested file that this lane must not touch.
upstream=()
while IFS= read -r f; do
  rel=${f#"$OUT"/}
  skip=0; for o in "${outputs[@]}"; do [[ $rel == "$o" ]] && skip=1; done
  [[ $skip == 0 ]] && upstream+=("$rel")
done < <(find "$OUT/prep" "$OUT/mapped" "$OUT" -maxdepth 1 -type f \
           \( -name '*.fastq.gz' -o -name '*.bam' -o -name '*.metrics' -o -name '*.table' -o -name '*.vcf.gz' \) | sort -u)
for f in "${upstream[@]}"; do chmod a-w "$OUT/$f"; done
snap() { for f in "${upstream[@]}"; do stat -f '%Sp %Fm %z %N' "$OUT/$f"; done; }
snap > "$OUT/upstream.before"
{ echo "commit $(git -C "$REPO" rev-parse --short HEAD) lane $stage frozen $(basename "$FROZEN") gate v2"
  env | grep -E '^NOMICS_' | sort || true; } > "$OUT/config.txt"

pm_pid=
if [[ ${POWER:-0} == 1 ]]; then
  sudo -n /usr/bin/powermetrics --samplers cpu_power,gpu_power,thermal -i 1000 -b 1 > "$OUT/power.txt" 2>/dev/null &
  pm_pid=$!
fi
t0=$(now); start=$(date +%s)
set +e
/usr/bin/time -l -o "$OUT/time.txt" "$BIN" run \
  --fastq1 "${FQ}_1.fastq.gz" --fastq2 "${FQ}_2.fastq.gz" \
  --reference "$REF" --targets "$BED" --outdir "$OUT" \
  --dbsnp "$DBSNP" --known-sites "$DBSNP" \
  --known-sites "$BUNDLE/beta/Homo_sapiens_assembly38.known_indels.vcf.gz" \
  --known-sites "$BUNDLE/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz" \
  --known-sites-cache "$O/cache/known_sites.GATK.GRCh38.nks" \
  --dense-sa-cache "$O/cache/sa$SA.GATK.GRCh38.nsa" --dense-sa-interval "$SA" \
  --read-group-ds "$RG_DS" --sample HG002_$P --prefix $P --threads "$THREADS" \
  --write-intermediates --scatter-order "$REPO/reference/wgs30-x86-r1.scatter-order.txt" \
  --resume-from "$stage" > "$OUT/run.log" 2>&1
rc=$?
set -e
wall=$(( $(date +%s) - start ))
if [[ -n $pm_pid ]]; then kill -TERM "$pm_pid" 2>/dev/null || true; wait "$pm_pid" 2>/dev/null || true; fi
peak=$(awk '/maximum resident set size/ {printf "%.1f", $1 / 1e9}' "$OUT/time.txt" 2>/dev/null || echo NA)

fail=()
# GPU health.
fallbacks=$(grep -c -E 'GPU FALLBACK|(GPU (extension|mate rescue|seed search|seed retry pass)|fused extension) failed|WARNING: GPU (warm-up|seed search|seed retry)' "$OUT/run.log" || true)
[[ $fallbacks != 0 ]] && fail+=("gpu-fallbacks=$fallbacks")
if [[ $stage == align && $(grep -c 'gpu: warmed' "$OUT/run.log" || true) -eq 0 ]]; then fail+=(no-warmup); fi
[[ $rc -ne 0 ]] && fail+=("rc=$rc")
# Provenance: stages and chunks.
got_stages=$(awk 'NR>1 && $1!="TOTAL" && $1!="index" {print $1}' "$OUT/stages.tsv" 2>/dev/null | tr '\n' ' ' || true)
[[ "$got_stages" == "${stages_expected[*]} " ]] || fail+=("stages=[$got_stages]")
if [[ $stage == align ]]; then
  got_chunks=$(grep -oE 'align-only L1 chunk [0-9]{4}:' "$OUT/run.log" | awk '{print $4}' | tr -d : | tr '\n' ' ' || true)
  [[ "$got_chunks" == "${chunks[*]} " ]] || fail+=("chunks=[$got_chunks]")
fi
# Provenance: outputs recreated after the start, and byte-identical to the frozen run.
bytes=same differ=()
for i in "${!outputs[@]}"; do
  f=${outputs[$i]}
  if [[ ! -f $OUT/$f ]]; then fail+=("missing:$f"); bytes=DIFFERS; continue; fi
  m=$(stat -f %Fm "$OUT/$f")
  awk -v m="$m" -v t="$t0" 'BEGIN { exit !(m > t) }' || fail+=("stale:$f")
  if ! cmp -s "$OUT/$f" "$FROZEN/$f"; then differ+=("${rows[$i]}"); bytes=DIFFERS; fi
done
# Upstream untouched.
snap > "$OUT/upstream.after"
cmp -s "$OUT/upstream.before" "$OUT/upstream.after" || fail+=(upstream-changed)

# Digests: identical bytes => the frozen row. Otherwise (or FULL_DIGEST=1) a full uncached digest.
dig_ok=1
if [[ $bytes == same && ${FULL_DIGEST:-0} != 1 ]]; then
  cp "$FROZEN/digests.tsv" "$OUT/digests.tsv"
  echo "digest: assembled from frozen rows (regenerated files byte-identical: ${rows[*]})" > "$OUT/digest.log"
else
  "$BIN" dev digest --no-cache --run-dir "$OUT" --prefix $P --output "$OUT/digests.tsv" > "$OUT/digest.log" 2>&1 || dig_ok=0
fi
[[ $dig_ok == 1 ]] || fail+=(digest-error)
# Byte-differing outputs must still match the frozen run's normalised digest rows.
if [[ ${#differ[@]} -gt 0 ]]; then
  for r in "${differ[@]}"; do
    ours=$(awk -F'\t' -v r="$r" '$1==r {print $2}' "$OUT/digests.tsv")
    theirs=$(awk -F'\t' -v r="$r" '$1==r {print $2}' "$FROZEN/digests.tsv")
    [[ -n $ours && $ours == "$theirs" ]] || fail+=("digest:$r")
  done
  bytes="normalised(${differ[*]})"
fi
"$BIN" dev digest-compare --ours "$OUT/digests.tsv" --golden "$GOLDEN" > "$OUT/digest-compare.txt" 2>&1 || true
pass=$(grep -c '^PASS' "$OUT/digest-compare.txt" || true)
bad=$(grep -v -E '^(PASS|verdict)' "$OUT/digest-compare.txt" | grep -c . || true)
verdict=$(grep -o 'verdict: [A-Z]*' "$OUT/digest-compare.txt" || echo 'verdict: NONE')
[[ $bad -ne 0 || $pass -ne 41 ]] && fail+=("digests=$pass/41")
[[ $verdict != 'verdict: PASS' ]] && fail+=("$verdict")
same=$(cmp -s "$OUT/digests.tsv" "$FROZEN/digests.tsv" && echo same || echo DIFFERS)
[[ $same != same ]] && fail+=(vs-frozen)

stages=$(tr '\n' ' ' < "$OUT/stages.tsv" 2>/dev/null || true)
echo "lane $stage $arm | rc $rc | wall ${wall}s | peak ${peak} GB | $pass/41 $verdict | bytes $bytes | vs-frozen $same | fallbacks $fallbacks | $stages" | tee "$OUT/summary.txt"
if [[ ${#fail[@]} -eq 0 ]]; then gate=PASS; else gate="FAIL ${fail[*]}"; fi
echo "gate $gate" | tee -a "$OUT/summary.txt"
# Rewritten outputs are new blocks; drop them after a PASS (logs, digests and stage times stay).
if [[ $gate == PASS && ${KEEP:-0} != 1 ]]; then
  chmod -R u+w "$OUT"
  rm -rf "$OUT/mapped" "$OUT/prep" "$OUT/spill"
  find "$OUT" -maxdepth 1 \( -name '*.bam' -o -name '*.bam.gen' -o -name '*.nspill' \) -type f -delete
fi
[[ $gate == PASS ]]
