#!/usr/bin/env bash
# Spark. Usage: scripts/rnavar_perturb_gate.sh SPLIT_GOLDENS RNAVAR_GOLDENS PERTURB_GOLDENS NEW_OUTPUT_DIR
set -euo pipefail
source "$(dirname "$0")/rnavar_gate_common.sh"
sg=$(cd "${1:?give the standalone oracle directory}" && pwd)
vg=$(cd "${2:?give the RNA variant oracle directory}" && pwd)
pg=$(cd "${3:?give the perturbation oracle directory}" && pwd)
mkdir -p "${4:?give a directory under ~/omics/tmp}"
out=$(cd "$4" && pwd)
rna_lock
cd "$out"

ref=$sg/ref/chr20_22.fa
rv=(--fasta "$ref" --intervals "$vg/ref/chr20_22.exons.bed" --known-sites "$MILLS" --known-sites "$DBSNP"
    --dbsnp "$DBSNP" --known-sites-cache "$out/tier0.cache" --threads "$THREADS")
pass=0 case_fail=0
case_result() {
    if (( fail == start )); then
        pass=$((pass + 1))
        echo "PASS case $1"
    else
        case_fail=$((case_fail + 1))
        echo "FAIL case $1"
    fi
}
while IFS=$'\t' read -r name input args; do
    start=$fail
    read -r -a flags <<< "$args"
    measure "$name" "$BIN" split-n-cigar -I "$input" -R "$ref" -O "$name/out.bam" \
        --threads "$THREADS" "${flags[@]}"
    bam_compare "$name repeat" "$pg/$name/r1.bam" "$pg/$name/r2.bam"
    standalone_compare "$name" "$pg/$name/r1" "$name/out"
    case_result "$name"
done < "$pg/snc.tsv"

for name in chain_na11832 chain_sub50 vf_alt; do
    start=$fail
    sample=tier0
    case $name in
        chain_na11832) sample=na11832; resume=(--split-bam "$pg/in/na11832.split.rg.bam");;
        chain_sub50) resume=(--bam "$pg/in/sub50.md.rg.bam" --save-split-bam);;
        vf_alt) resume=(--split-bam "$vg/tier0/input.split.rg.bam" --cluster-size 2 --cluster-window 20 --fs-filter 20 --qd-filter 5);;
    esac
    measure "$name" "$BIN" rnavar "${rv[@]}" "${resume[@]}" --sample "$sample" --outdir "$name/out"
    reference_chain_repeat "$pg/$name"
    chain_compare "$name" "$pg/$name/r1" "$name/out" "$sample"
    if [[ $name == chain_sub50 ]]; then
        split=$name/out/preprocessing/tier0/tier0.splitncigarreads.bam
        bam_compare "$name interval-filtered split" "$pg/$name/r1/tier0.split.bam" "$split"
        bam_compare "$name interval-filtered split repeat" "$pg/$name/r1/tier0.split.bam" "$pg/$name/r2/tier0.split.bam"
        bai_compare "$split"
    fi
    case_result "$name"
done

fq=$HOME/omics/data/rnaseq_tier0
for arm in gpu cpu; do
    start=$fail
    flags=()
    [[ $arm == gpu ]] || flags=(--no-gpu)
    name=e2e_t1-$arm
    measure "$name" "$BIN" rnavar "${rv[@]}" --sample tier0 --r1 "$fq/tier0_1.fastq.gz" \
        --r2 "$fq/tier0_2.fastq.gz" --genome-dir "$UR/index/star_chr20_22" --gtf "$UR/reference/chr20_22.gtf" \
        --outdir "$name/out" --save-split-bam "${flags[@]}"
    chain_compare "$name" "$pg/e2e_t1/r1" "$name/out" tier0 star-missing
    p=$name/out/preprocessing/tier0/tier0
    bam_compare "$name markdup" "$pg/e2e_t1/r1/tier0.md.bam" "$p.md.bam" star-missing
    bam_compare "$name split" "$pg/e2e_t1/r1/tier0.split.bam" "$p.splitncigarreads.bam" star-missing
    bai_compare "$p.md.bam"
    bai_compare "$p.splitncigarreads.bam"
    case_result "$name"
done
echo "rnavar perturbation gate: $pass/10 pass (8 altered inputs + 2 unaltered tier0 E2E arms), $case_fail fail"
(( pass == 10 && case_fail == 0 ))
