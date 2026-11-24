#!/usr/bin/env bash
# Qualify an Apple Silicon germline run against its independent Sarek manifest.
#   scripts/mac_germline.sh tier0|wgs20 cpu|metal [output-dir]
# Each WGS20 arm streams the original chromosome-20 slice on a 24 GiB Mac.
# NOMICS_FASTQ_DIR / NOMICS_BED override the tier's standard fixture paths.
set -euo pipefail
tier=${1:?expected tier0 or wgs20}
shift
arm=${1:?expected cpu or metal}
REPO=$(cd "$(dirname "$0")/.." && pwd)
REF=$HOME/omics/ref/GATK.GRCh38
BUNDLE=$REF/Annotation/GATKBundle
DBSNP=$BUNDLE/dbsnp_146.hg38.vcf.gz
extra=()
case $tier in
  tier0)
    P=HG002_WES
    interval=0
    stem=tier0
    fqdir=$HOME/omics/data/tier0
    bed=$HOME/omics/data/Agilent_v7.bed
    golden=$REPO/reference/tier0-wes-20261008-r1.digest.tsv
    sarek=${NOMICS_FIXTURES:-$HOME/omics-fixtures}/sarek-tier0/r1
    ;;
  wgs20)
    P=HG002_WGS20
    interval=4
    stem=HG002_WGS_chr20
    fqdir=$HOME/omics/data/wgs_chr20
    bed=$REF/Annotation/intervals/wgs_calling_regions_noseconds.hg38.bed
    golden=$REPO/reference/wgs20-20261010-r1.digest.tsv
    sarek=$HOME/omics/runs/wgs20-20261010-r1
    extra=(--spill-prep --scatter-order "$REPO/reference/wgs20-20261010-r1.scatter-order.txt")
    if [[ $arm == metal ]]; then
      export NOMICS_BATCH_INFLIGHT=${NOMICS_BATCH_INFLIGHT:-1}
      export NOMICS_GPU_EXTEND_LANES=${NOMICS_GPU_EXTEND_LANES:-3}
      export NOMICS_GPU_EXTEND_READS=${NOMICS_GPU_EXTEND_READS:-8192}
      export NOMICS_RESCUE_LAUNCH_MB=${NOMICS_RESCUE_LAUNCH_MB:-64}
    fi
    ;;
  *) echo "expected tier0 or wgs20" >&2; exit 2 ;;
esac
fqdir=${NOMICS_FASTQ_DIR:-$fqdir}
bed=${NOMICS_BED:-$bed}
# bwa's @RG DS is the reference path as the golden run saw it; set NOMICS_RG_DS
# when gating against a manifest generated on another host.
RG_DS=${NOMICS_RG_DS:-${NOMICS_REF:-$HOME/omics/ref/GATK.GRCh38}/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta}
case $arm in
  cpu) FEATURES=(); GPU_ENV=(-u NOMICS_GPU_SEED NOMICS_GPU_EXTEND=0) ;;
  metal) FEATURES=(--features metal); GPU_ENV=(NOMICS_GPU_SEED=1 NOMICS_GPU_EXTEND="${NOMICS_GPU_EXTEND:-fused}") ;;
  *) echo "arm must be cpu or metal, not $arm" >&2; exit 2 ;;
esac
OUT=${2:-$HOME/omics/runs/mac-$tier-$arm-$(date +%Y%m%d-%H%M)}
THREADS=${NOMICS_THREADS:-$(sysctl -n hw.ncpu)}
SAVE_OUTPUT_AS_BAM=${SAVE_OUTPUT_AS_BAM:-true}
CACHE=$HOME/omics/cache
SA_INTERVAL=${NOMICS_DENSE_SA_INTERVAL:-$interval}
mkdir -p "$OUT" "$CACHE"

export CARGO_TARGET_DIR=${NOMICS_BUILD_DIR:-$HOME/omics/build/$arm}
cargo build --manifest-path "$REPO/Cargo.toml" --release -q -p nomics ${FEATURES[@]+"${FEATURES[@]}"}
BIN=$CARGO_TARGET_DIR/release/nomics

echo "== $arm: $tier FASTQ -> VCF, $THREADS threads -> $OUT" >&2
start=$(date +%s)
/usr/bin/time -l -o "$OUT/time.txt" env ${GPU_ENV[@]+"${GPU_ENV[@]}"} "$BIN" run \
  --fastq1 "$fqdir/${stem}_1.fastq.gz" --fastq2 "$fqdir/${stem}_2.fastq.gz" \
  --reference "$REF" --targets "$bed" --outdir "$OUT" \
  --dbsnp "$DBSNP" --known-sites "$DBSNP" \
  --known-sites "$BUNDLE/beta/Homo_sapiens_assembly38.known_indels.vcf.gz" \
  --known-sites "$BUNDLE/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz" \
  --known-sites-cache "$CACHE/known_sites.GATK.GRCh38.nks" \
  --dense-sa-cache "$CACHE/sa${SA_INTERVAL}.GATK.GRCh38.nsa" --dense-sa-interval "$SA_INTERVAL" \
  --read-group-ds "$RG_DS" --sample HG002_$P --prefix $P --threads "$THREADS" --write-intermediates \
  --save-output-as-bam "$SAVE_OUTPUT_AS_BAM" ${extra[@]+"${extra[@]}"} ${RUN_EXTRA:-} \
  > "$OUT/run.log" 2>&1
wall=$(( $(date +%s) - start ))
peak=$(awk '/maximum resident set size/ {printf "%.1f", $1 / 1e9}' "$OUT/time.txt")
echo "== $arm: wall ${wall}s, peak RSS ${peak} GB" | tee "$OUT/summary.txt" >&2

"$BIN" dev digest --run-dir "$OUT" --prefix $P --output "$OUT/digests.tsv" > "$OUT/digest.log" 2>&1
if [[ $SAVE_OUTPUT_AS_BAM == false ]]; then
  # The two CRAMs have their own gates below. Require every other digest.
  awk -F '\t' '$1 != "md_bam" && $1 != "recal_bam"' "$golden" > "$OUT/golden-cram-mode.tsv"
  golden=$OUT/golden-cram-mode.tsv
fi
"$BIN" dev digest-compare --ours "$OUT/digests.tsv" --golden "$golden" \
  | tee "$OUT/digest-compare.txt" | tail -3

if [[ $SAVE_OUTPUT_AS_BAM == false ]]; then
  RC=${CRAM_REFERENCE:-$HOME/omics/ref-cram/$tier}
  G=${GOLDEN:-$sarek}/results/preprocessing
  for kind in md recal; do
    sub=$([[ $kind == md ]] && echo markduplicates || echo recalibrated)
    OURS=$OUT/preprocessing/$sub/$P/$P.$kind.cram BASELINE=0 NOMICS=$BIN \
      "$REPO/scripts/cram_gate.sh" "$G/$sub/$P/$P.$kind.bam" "$REF/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta" \
      "$RC/$P.$kind.cram" "sarek-$kind" "$OUT/cram-gate-$kind" | tee "$OUT/cram-gate-$kind.txt" | grep -E '^(PASS|FAIL|==)'
  done
fi
