#!/usr/bin/env bash
# Spark. Usage: rnavar_oq_gate.sh SPLIT_GOLDENS RNAVAR_GOLDENS NEW_OUTPUT_DIR
set -euo pipefail
source "$(dirname "$0")/rnavar_gate_common.sh"
sg=$(realpath "${1:?give the standalone oracle directory}")
vg=$(realpath "${2:?give the RNA variant oracle directory}")
mkdir -p "${3:?give a new directory under ~/omics/tmp}"
out=$(realpath "$3")
rna_lock
cd "$out"

st view --no-PG -h -@ 8 "$vg/tier0/input.split.rg.bam" |
    python3 "$GATE_SCRIPTS/rnavar_oq_fixture.py" > input.oq.sam
st view --no-PG -@ 8 -b -o "$out/input.oq.bam" "$out/input.oq.sam"
rm input.oq.sam
st index -@ 8 "$out/input.oq.bam"

ref=$sg/ref/chr20_22.fa
bed=$vg/ref/chr20_22.exons.bed
args=(-I "$out/input.oq.bam" -R "$ref" -L "$bed" --disable-sequence-dictionary-validation true)
known=(--known-sites "$MILLS" --known-sites "$DBSNP")
gatk BaseRecalibrator "${args[@]}" "${known[@]}" --use-original-qualities \
    -O "$out/recal.table" > bqsr.log 2>&1
gatk BaseRecalibrator "${args[@]}" "${known[@]}" \
    -O "$out/qual-only.table" > qual-only.log 2>&1
distinct_tables() {
    local status=0
    cmp -s "$out/recal.table" "$out/qual-only.table" || status=$?
    [[ $status == 1 ]]
}
check 'GATK table changes when original qualities are used' distinct_tables
gatk ApplyBQSR "${args[@]}" --use-original-qualities --add-output-sam-program-record \
    --bqsr-recal-file "$out/recal.table" -O "$out/recal.bam" > apply.log 2>&1

measure nomics "$BIN" rnavar --sample tier0 --fasta "$ref" "${known[@]}" --dbsnp "$DBSNP" \
    --threads "$THREADS" --intervals "$bed" --split-bam "$out/input.oq.bam" \
    --known-sites-cache "$out/tier0.cache" --outdir "$out/nomics/out"
pre=$out/nomics/out/preprocessing/tier0
check 'OQ recal.table bytes' cmp -s "$out/recal.table" "$pre/tier0.recal.table"
bam_compare 'OQ recal.bam' "$out/recal.bam" "$pre/tier0.recal.bam" exact raw_digest
bai_compare "$pre/tier0.recal.bam"
echo "OQ-RESULT $((fail > 0))"
(( fail == 0 ))
