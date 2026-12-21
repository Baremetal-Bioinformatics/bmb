#!/usr/bin/env bash
# End-to-end bmb run on the Spark: raw FASTQ pair -> VCF in one process,
# then every stage boundary gated against the sarek 3.10.0 reference run.
#
#   scripts/full_exome.sh [tier1|tier1joint|tier0|tier0nv|wgs20|wgs30|matrix|matrixwgs] [output-dir]   (on the Spark, under nohup)
#
# matrix: a sample-matrix exome; MATRIX_FQ1, MATRIX_FQ2, MATRIX_GOLD, MATRIX_BED, MATRIX_PREFIX and
# MATRIX_SAMPLE come from scripts/goldens/exome_golden.sh (MATRIX_SCATTER_ORDER when sarek scattered).
# matrixwgs: a sample-matrix genome, gated by digest against MATRIX_DIGEST (the golden run's
# manifest) with that run's MATRIX_SCATTER_ORDER; set by scripts/goldens/genome_golden.sh.
#
# Build first (from ~/omics/new_omics):
#   cargo build --release --features cuda -p bmb
set -euo pipefail
tier=${1:-tier1}
REPO=$(cd "$(dirname "$0")/.." && pwd)
BIN=${BMB_BIN_DIR:-$REPO/target/release}
REF=$HOME/omics/ref/GATK.GRCh38
BUNDLE=$REF/Annotation/GATKBundle
DBSNP=$BUNDLE/dbsnp_146.hg38.vcf.gz
GOLD=$HOME/omics/runs/$tier-wes-20261008-r1
BED=$HOME/omics/data/Agilent_v7.bed
P=HG002_WES
SAMPLE=
SCATTER_ORDER=
RG_DS=
GOLD_VCF=
GOLD_JOINT=
GOLD_DIGEST=
case $tier in
  tier1) FQ1=$HOME/omics/data/fastq/SRR14724482_1.fastq.gz; FQ2=$HOME/omics/data/fastq/SRR14724482_2.fastq.gz ;;
  # sarek --joint_germline: --emit-gvcf, then GenotypeGVCFs. Upstream stages gate against tier1;
  # the gVCF and joint VCF against the x86 joint golden (its gVCF matches the ARM one record for record).
  tier1joint) FQ1=$HOME/omics/data/fastq/SRR14724482_1.fastq.gz; FQ2=$HOME/omics/data/fastq/SRR14724482_2.fastq.gz
         GOLD=$HOME/omics/runs/tier1-wes-20261008-r1; GOLD_JOINT=$HOME/omics/runs/tier1-joint-x86-20261016/r1 ;;
  tier0) FQ1=$HOME/omics/data/tier0/tier0_1.fastq.gz; FQ2=$HOME/omics/data/tier0/tier0_2.fastq.gz ;;
  # tier0 with NovaSeq-style names in two lanes: poly-G trimming, optical duplicates, per-lane read groups.
  tier0nv) FQ1=($HOME/omics/data/tier0nv/tier0nv_L{1,2}_1.fastq.gz); FQ2=($HOME/omics/data/tier0nv/tier0nv_L{1,2}_2.fastq.gz)
         GOLD=$HOME/omics/runs/tier0nv-wes-20261012-r1 ;;
  wgs20) FQ1=$HOME/omics/data/wgs_chr20/HG002_WGS_chr20_1.fastq.gz; FQ2=$HOME/omics/data/wgs_chr20/HG002_WGS_chr20_2.fastq.gz
         GOLD=$HOME/omics/runs/wgs20-20261010-r1; BED=$REF/Annotation/intervals/wgs_calling_regions_noseconds.hg38.bed; P=HG002_WGS20
         SCATTER_ORDER=$REPO/reference/wgs20-20261010-r1.scatter-order.txt ;;
  wgs20x86) FQ1=$HOME/omics/data/wgs_chr20/HG002_WGS_chr20_1.fastq.gz; FQ2=$HOME/omics/data/wgs_chr20/HG002_WGS_chr20_2.fastq.gz
         GOLD=$HOME/omics/runs/wgs20-x86-r1; BED=$REF/Annotation/intervals/wgs_calling_regions_noseconds.hg38.bed; P=HG002_WGS20
         SCATTER_ORDER=$REPO/reference/wgs20-x86-r1.scatter-order.txt
         RG_DS=/data/omics/ref/GATK.GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta ;;
  # 30x slice: the first 1/12 of the raw 30x pairs, whole-genome intervals; ~12 min. Golden from x86
  # sarek with HaplotypeCaller in ARM-equivalent Java mode (reference/cloud-hcjava.config).
  wgs30s) FQ1=$HOME/omics/data/wgs30_slice/wgs30s_1.fastq.gz; FQ2=$HOME/omics/data/wgs30_slice/wgs30s_2.fastq.gz
         GOLD=$HOME/omics/runs/wgs30s-x86-20261014-r1; BED=$REF/Annotation/intervals/wgs_calling_regions_noseconds.hg38.bed; P=HG002_WGS30S
         SCATTER_ORDER=$REPO/reference/wgs30s-x86-20261014-r1.scatter-order.txt
         RG_DS=/data/omics/ref/GATK.GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta ;;
  # 30x whole genome; golden VCF is the Java-mode HaplotypeCaller merge (docs/REFERENCE-VARIABILITY.md).
  wgs30) FQ1=$HOME/omics/data/sra_wgs/fastq/SRR14724532_1.fastq.gz; FQ2=$HOME/omics/data/sra_wgs/fastq/SRR14724532_2.fastq.gz
         GOLD=$HOME/omics/runs/wgs30-x86-r1; BED=$REF/Annotation/intervals/wgs_calling_regions_noseconds.hg38.bed; P=HG002_WGS30
         SCATTER_ORDER=$REPO/reference/wgs30-x86-r1.scatter-order.txt
         RG_DS=/data/omics/ref/GATK.GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
         GOLD_VCF=$HOME/omics/runs/wgs30-x86-hcjava/HG002_WGS30.haplotypecaller.vcf.gz
         GOLD_DIGEST=$REPO/reference/wgs30-x86-r1.digest.tsv ;;
  matrix) FQ1=$MATRIX_FQ1; FQ2=$MATRIX_FQ2; GOLD=$MATRIX_GOLD; BED=$MATRIX_BED; P=$MATRIX_PREFIX
         SAMPLE=$MATRIX_SAMPLE; SCATTER_ORDER=${MATRIX_SCATTER_ORDER:-} ;;
  matrixwgs) FQ1=$MATRIX_FQ1; FQ2=$MATRIX_FQ2; BED=$REF/Annotation/intervals/wgs_calling_regions_noseconds.hg38.bed
         P=$MATRIX_PREFIX; SAMPLE=$MATRIX_SAMPLE; SCATTER_ORDER=$MATRIX_SCATTER_ORDER; GOLD_DIGEST=$MATRIX_DIGEST ;;
esac
SAMPLE=${SAMPLE:-HG002_$P}
OUT=${2:-$HOME/omics/runs/bmb-full-$tier-$(date +%Y%m%d-%H%M)}
mkdir -p "$OUT"
echo "== run: raw FASTQs -> VCF" >&2
# BMB_CPU_ONLY=1: no GPU seeding (builds without --features cuda).
# BMB_RUN_EXTRA: extra `bmb run` flags, e.g. --spill-prep.
GPU_ENV=(BMB_GPU_SEED=1); [ -n "${BMB_CPU_ONLY:-}" ] && GPU_ENV=()
# One --fastq1/--fastq2 pair per lane (FQ1/FQ2 may be arrays).
# The stage-boundary artifacts (fastp chunk FASTQs, chunk BAMs, md.bam, recal.bam)
# are written for the full gate (`--write-intermediates`). BMB_NO_INTERMEDIATES=1
# runs the default fused VCF-only hot path and gates the final VCF against the golden.
WRITE_INTERMEDIATES=(--write-intermediates); [ -n "${BMB_NO_INTERMEDIATES:-}" ] && WRITE_INTERMEDIATES=()
# Free page cache first so the index and GPU buffers get 2 MiB pages: a
# fragmented run once took 500 s instead of 345 s (BMB_NO_EVICT=1 skips).
# Then compact memory where allowed (needs a sudoers rule allowing `tee /proc/sys/vm/compact_memory`;
# skipped otherwise): eviction frees pages but does not defragment them.
[ -n "${BMB_NO_EVICT:-}" ] || { python3 "$REPO/scripts/evict_caches.py" "$HOME/omics/data" "$HOME/omics/ref" "$HOME/omics/cache" "$HOME/omics/runs"; sync; echo 1 | sudo -n /usr/bin/tee /proc/sys/vm/compact_memory > /dev/null 2>&1 || true; sleep 10; }
RUN_EXTRA=()
if [ -n "${BMB_RUN_EXTRA:-}" ]; then
  # Word-split on IFS (spaces, tabs, newlines) without globbing so `emit_gvcf`
  # inspects the exact argument array passed to `bmb run`.
  set -f
  # shellcheck disable=SC2206
  RUN_EXTRA=($BMB_RUN_EXTRA)
  set +f
fi
FQ_ARGS=(); for i in "${!FQ1[@]}"; do FQ_ARGS+=(--fastq1 "${FQ1[$i]}" --fastq2 "${FQ2[$i]}"); done
env "${GPU_ENV[@]}" "$BIN/bmb" run \
  "${FQ_ARGS[@]}" --reference "$REF" --targets "$BED" --outdir "$OUT" \
  --dbsnp "$DBSNP" --known-sites "$DBSNP" \
  --known-sites "$BUNDLE/beta/Homo_sapiens_assembly38.known_indels.vcf.gz" \
  --known-sites "$BUNDLE/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz" \
  --known-sites-cache "$HOME/omics/cache/known_sites.GATK.GRCh38.nks" \
  --dense-sa-cache "$HOME/omics/cache/sa${BMB_SA_INTERVAL:-2}.GRCh38.nsa" --dense-sa-interval "${BMB_SA_INTERVAL:-2}" \
  ${SCATTER_ORDER:+--scatter-order "$SCATTER_ORDER"} ${RG_DS:+--read-group-ds "$RG_DS"} \
  --sample "$SAMPLE" --prefix $P --threads 20 ${WRITE_INTERMEDIATES[@]+"${WRITE_INTERMEDIATES[@]}"} ${GOLD_JOINT:+--emit-gvcf} ${RUN_EXTRA[@]+"${RUN_EXTRA[@]}"} \
  > "$OUT/run.log" 2>&1
GOLD_VCF=${GOLD_VCF:-}
[ -n "$GOLD_VCF" ] || [ -n "$GOLD_JOINT" ] || [ -n "$GOLD_DIGEST" ] || GOLD_VCF=$(ls "$GOLD"/results/variant_calling/haplotypecaller/$P/$P.haplotypecaller.vcf.gz)

# Timing is only comparable with the index and GPU buffers on 2 MiB pages.
TIMING_NOTE=
grep -m1 "index: " "$OUT/run.log" | grep -qvE "index: ([0-9.]+) GB, \1 GB on" && TIMING_NOTE="TIMING SUSPECT: $(grep -m1 'index: ' "$OUT/run.log")"
grep -q "on 2 MiB pages (memory fragmented" "$OUT/run.log" && TIMING_NOTE="$TIMING_NOTE; GPU buffers on small pages"
grep -qE "GPU FALLBACK|GPU warm-up failed" "$OUT/run.log" && TIMING_NOTE="$TIMING_NOTE; $(grep -m1 -oE "GPU FALLBACK:[^(]*|GPU warm-up failed" "$OUT/run.log")"
[ -n "$TIMING_NOTE" ] && echo "$TIMING_NOTE" | tee "$OUT/timing_suspect.txt"
# ---- gates (not timed) ----
G=$OUT/gates.txt
: > "$G"
if [ -n "${BMB_NO_INTERMEDIATES:-}" ]; then
  LOG=$OUT/gate-final.log
  : > "$LOG"
  rc=0
  gate_final() {
    local name=$1; shift
    if "$@" >> "$LOG" 2>&1; then
      echo "PASS $name" >> "$G"
    else
      echo "FAIL $name" >> "$G"
      rc=1
    fi
  }
  emit_gvcf=0
  for arg in ${RUN_EXTRA[@]+"${RUN_EXTRA[@]}"}; do
    [ "$arg" = "--emit-gvcf" ] && emit_gvcf=1
  done
  if [ -n "$GOLD_JOINT" ]; then
    gate_final gvcf "$BIN/bmb" dev gate-gvcf --ours "$OUT/$P.haplotypecaller.g.vcf.gz" --golden "$GOLD_JOINT/$P/$P.haplotypecaller.g.vcf.gz"
    gate_final joint_vcf "$BIN/bmb" dev gate-vcf --ours "$OUT/joint_variant_calling/joint_germline.vcf.gz" --golden "$GOLD_JOINT/joint_variant_calling/joint_germline.vcf.gz"
  elif [ -n "$GOLD_VCF" ] && [ "$emit_gvcf" -eq 0 ] && { [ -f "$GOLD_VCF" ] || [ -z "$GOLD_DIGEST" ]; }; then
    gate_final vcf "$BIN/bmb" dev gate-vcf --ours "$OUT/$P.haplotypecaller.vcf.gz" --golden "$GOLD_VCF"
  elif [ -n "$GOLD_DIGEST" ]; then
    # Digest-only tier (e.g. matrixwgs), or wgs30 without the sarek golden VCF on
    # disk: compare the normalized final variant digest row(s), matching the mode
    # that this invocation actually ran.
    gold_final_manifest=$OUT/golden-final.digest.tsv
    if [ ! -f "$GOLD_DIGEST" ]; then
      echo "FAIL vcf (golden digest manifest missing: $GOLD_DIGEST)" >> "$G"
      rc=1
    elif [ "$emit_gvcf" -eq 1 ]; then
      if ! awk -F '\t' 'NR == 1 || $1 == "gvcf" || $1 == "joint_vcf"' "$GOLD_DIGEST" > "$gold_final_manifest" 2>> "$LOG"; then
        echo "FAIL gvcf (could not prepare golden digest manifest; see $LOG)" >> "$G"
        rc=1
      elif [ "$(wc -l < "$gold_final_manifest")" -lt 3 ]; then
        echo "FAIL gvcf (no gvcf/joint_vcf rows in $GOLD_DIGEST)" >> "$G"
        rc=1
      elif "$BIN/bmb" dev digest --gvcf "$OUT/$P.haplotypecaller.g.vcf.gz" --joint-vcf "$OUT/joint_variant_calling/joint_germline.vcf.gz" --prefix "$P" --final-only --output "$OUT/digests.tsv" --no-cache >> "$LOG" 2>&1; then
        if "$BIN/bmb" dev digest-compare --ours "$OUT/digests.tsv" --golden "$gold_final_manifest" >> "$LOG" 2>&1; then
          echo "PASS gvcf" >> "$G"
          echo "PASS joint_vcf" >> "$G"
        else
          echo "FAIL gvcf (digest mismatch; see $LOG)" >> "$G"
          rc=1
        fi
      else
        echo "FAIL gvcf (digest generation failed; see $LOG)" >> "$G"
        rc=1
      fi
    elif ! awk -F '\t' 'NR == 1 || $1 == "vcf"' "$GOLD_DIGEST" > "$gold_final_manifest" 2>> "$LOG"; then
      echo "FAIL vcf (could not prepare golden digest manifest; see $LOG)" >> "$G"
      rc=1
    elif [ "$(wc -l < "$gold_final_manifest")" -lt 2 ]; then
      echo "FAIL vcf (no vcf row in $GOLD_DIGEST)" >> "$G"
      rc=1
    elif "$BIN/bmb" dev digest --vcf "$OUT/$P.haplotypecaller.vcf.gz" --prefix "$P" --final-only --output "$OUT/digests.tsv" --no-cache >> "$LOG" 2>&1; then
      if "$BIN/bmb" dev digest-compare --ours "$OUT/digests.tsv" --golden "$gold_final_manifest" >> "$LOG" 2>&1; then
        echo "PASS vcf" >> "$G"
      else
        echo "FAIL vcf (digest mismatch; see $LOG)" >> "$G"
        rc=1
      fi
    else
      echo "FAIL vcf (digest generation failed; see $LOG)" >> "$G"
      rc=1
    fi
  else
    echo "FAIL vcf (no golden VCF configured for tier $tier)" >> "$G"
    rc=1
  fi
  if [ "$rc" -eq 0 ]; then
    echo "verdict: PASS" >> "$G"
  else
    echo "verdict: FAIL" >> "$G"
  fi
  echo "== $OUT"; column -t "$OUT/stages.tsv"; cat "$G"
  exit "$rc"
fi
if [ -n "$GOLD_DIGEST" ]; then
  # Whole-genome BAMs do not fit in memory for gate-bam: compare streaming
  # digests (same normalizations) against the golden run's manifest.
  "$BIN/bmb" dev digest --run-dir "$OUT" --prefix $P --output "$OUT/digests.tsv" --no-cache > "$OUT/digest.log" 2>&1
  # digest-compare exits 1 on any FAIL; print output before propagating its exit code.
  rc=0
  "$BIN/bmb" dev digest-compare --ours "$OUT/digests.tsv" --golden "$GOLD_DIGEST" > "$G" 2>&1 || rc=$?
  echo "== $OUT"; column -t "$OUT/stages.tsv"; cat "$G"
  exit "$rc"
fi
. "$REPO/scripts/preprocessing_gates.sh"
preprocessing_gates
if [ -n "$GOLD_JOINT" ]; then
  gate gvcf "$BIN/bmb" dev gate-gvcf --ours "$OUT/$P.haplotypecaller.g.vcf.gz" --golden "$GOLD_JOINT/$P/$P.haplotypecaller.g.vcf.gz"
  gate joint_vcf "$BIN/bmb" dev gate-vcf --ours "$OUT/joint_variant_calling/joint_germline.vcf.gz" --golden "$GOLD_JOINT/joint_variant_calling/joint_germline.vcf.gz"
else
  gate vcf "$BIN/bmb" dev gate-vcf --ours "$OUT/$P.haplotypecaller.vcf.gz" --golden "$GOLD_VCF"
fi

echo "== $OUT"; column -t "$OUT/stages.tsv"; cat "$G"
[ "$gate_fail" -eq 0 ] || exit 1
