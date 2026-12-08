#!/usr/bin/env bash
# Spark. Usage: scripts/build_rnavar_goldens.sh SPLIT_GOLDENS NEW_OUTPUT_DIR
set -euo pipefail
source "$(dirname "$0")/rnavar_oracle_common.sh"
sg=$(cd "${1:?give the standalone oracle directory}" && pwd)
mkdir -p "${2:?give a new directory under ~/omics/tmp}"
out=$(cd "$2" && pwd)
rna_lock

cd "$out"
mkdir ref tier0 chr20 whole
ref=$sg/ref/chr20_22.fa
bed=$out/ref/chr20_22.exons.bed
cp "$RUNS/rnavar-goldens/ref/chr20_22.exons.bed" "$bed"
add_rg "$sg/tier0/r1.bam" tier0 "$out/tier0/input.split.rg.bam"
for r in r1 r2; do
    chain "$out/tier0/$r" "$out/tier0/input.split.rg.bam" "$ref" "$bed"
    echo "Built tier0 split-resume $r"
done

# Stock is the hand-run 20-thread STAR/MarkDuplicates input. Its valid read
# group is retained even for the unrestricted split so the CLI can run HC.
split "$STOCK/tier0.md.bam" "$ref" "$out/whole/tier0.split.bam" > whole/snc.log 2>&1
echo "Built unrestricted tier0 split"

# This is the full NA12716_20M chr20 slice from the earlier performance run,
# at its original depth. The same BAM and BED are used on both sides.
chr20_ref=$sg/ref/GRCh38.primary_assembly.genome.fa
cp "$CHR20_CASE/chr20.exons.bed" chr20/exons.bed
split "$CHR20_CASE/chr20.md.bam" "$chr20_ref" "$out/chr20/chr20.split.bam" \
    -L "$out/chr20/exons.bed" > chr20/snc.log 2>&1
chain "$out/chr20" "$out/chr20/chr20.split.bam" "$chr20_ref" "$out/chr20/exons.bed"
echo "Built interval-aware NA12716_20M chr20 chain"
