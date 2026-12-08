#!/usr/bin/env bash
# Spark. Usage: scripts/build_splitncigar_goldens.sh NEW_OUTPUT_DIR
set -euo pipefail
source "$(dirname "$0")/rnavar_oracle_common.sh"
out=${1:?give a new directory under ~/omics/tmp}
mkdir -p "$out"
out=$(cd "$out" && pwd)
rna_lock

mkdir "$out/ref" "$out/tier0" "$out/m20"
ln -s "$UR/reference/chr20_22.fa" "$out/ref/chr20_22.fa"
ln -s "$UR/reference/GRCh38.primary_assembly.genome.fa" "$out/ref/GRCh38.primary_assembly.genome.fa"
ln -s "$UR/reference/GRCh38.primary_assembly.genome.fa.fai" "$out/ref/GRCh38.primary_assembly.genome.fa.fai"
cd "$out"
st faidx "$out/ref/chr20_22.fa"
for name in chr20_22 GRCh38.primary_assembly.genome; do
    gatk CreateSequenceDictionary -R "$out/ref/$name.fa" -O "$out/ref/$name.dict" > "ref/$name.log" 2>&1
done
for r in r1 r2; do
    split "$T0_MD" "$out/ref/chr20_22.fa" "$out/tier0/$r.bam" > "tier0/$r.log" 2>&1
    echo "Built standalone tier0 $r"
done
GATK_HEAP=32g split "$M20_MD" "$out/ref/GRCh38.primary_assembly.genome.fa" "$out/m20/r1.bam" > m20/r1.log 2>&1
echo "Built standalone NA12716_20M"
