#!/usr/bin/env bash
# Spark. Usage: scripts/rnavar_gate.sh SPLIT_GOLDENS RNAVAR_GOLDENS PERTURB_GOLDENS NEW_OUTPUT_DIR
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
fullref=$sg/ref/GRCh38.primary_assembly.genome.fa
bed=$vg/ref/chr20_22.exons.bed
known=(--known-sites "$MILLS" --known-sites "$DBSNP" --dbsnp "$DBSNP")
rv=(--sample tier0 --fasta "$ref" "${known[@]}" --known-sites-cache "$out/tier0.cache" --threads "$THREADS")
interval=(--intervals "$bed" --save-split-bam)
fq=$HOME/omics/data/rnaseq_tier0
star=(--r1 "$fq/tier0_1.fastq.gz" --r2 "$fq/tier0_2.fastq.gz"
      --genome-dir "$UR/index/star_chr20_22" --gtf "$UR/reference/chr20_22.gtf")
prefix=out/preprocessing/tier0/tier0

measure rv-split "$BIN" rnavar "${rv[@]}" --intervals "$bed" --split-bam "$vg/tier0/input.split.rg.bam" --outdir rv-split/out
chain_compare rv-split "$vg/tier0/r1" rv-split/out tier0
reference_chain_repeat "$vg/tier0"

measure rv-bam "$BIN" rnavar "${rv[@]}" "${interval[@]}" --bam "$STOCK/tier0.md.bam" --outdir rv-bam/out
chain_compare rv-bam "$pg/stock" rv-bam/out tier0
bam_compare 'rv-bam split' "$pg/stock/tier0.split.bam" "rv-bam/$prefix.splitncigarreads.bam"
bai_compare "rv-bam/$prefix.splitncigarreads.bam"

for arm in gpu cpu; do
    flags=()
    [[ $arm == gpu ]] || flags=(--no-gpu)
    n=rv-fq-$arm
    d=$pg/e2e_t1/r1
    measure "$n" "$BIN" rnavar "${rv[@]}" "${interval[@]}" "${star[@]}" "${flags[@]}" --outdir "$n/out"
    chain_compare "$n" "$d" "$n/out" tier0 star-missing
    bam_compare "$n markdup" "$d/tier0.md.bam" "$n/$prefix.md.bam" star-missing
    bam_compare "$n split" "$d/tier0.split.bam" "$n/$prefix.splitncigarreads.bam" star-missing
    bai_compare "$n/$prefix.md.bam"
    bai_compare "$n/$prefix.splitncigarreads.bam"
done
for f in tier0.md.bam tier0.split.bam; do
    bam_compare "FASTQ GATK repeat $f" "$pg/e2e_t1/r1/$f" "$pg/e2e_t1/r2/$f" star-repeat
done
reference_chain_repeat "$pg/e2e_t1" star-repeat
echo "TIER0-RESULT $((fail > 0))"

measure whole "$BIN" rnavar "${rv[@]}" --bam "$STOCK/tier0.md.bam" --skip-bqsr --save-split-bam --outdir whole/out
bam_compare 'whole-input rnavar split' "$vg/whole/tier0.split.bam" "whole/$prefix.splitncigarreads.bam"
bai_compare "whole/$prefix.splitncigarreads.bam"

measure chr20 "$BIN" rnavar --sample NA12716_20M --fasta "$fullref" "${known[@]}" --threads "$THREADS" \
    --bam "$CHR20_CASE/chr20.md.bam" --intervals "$vg/chr20/exons.bed" --known-sites-cache "$out/chr20.cache" \
    --save-split-bam --outdir chr20/out
chain_compare 'NA12716_20M chr20' "$vg/chr20" chr20/out NA12716_20M
split=chr20/out/preprocessing/NA12716_20M/NA12716_20M.splitncigarreads.bam
bam_compare 'NA12716_20M chr20 split' "$vg/chr20/chr20.split.bam" "$split"
bai_compare "$split"

bam_compare 'standalone tier0 GATK repeat' "$sg/tier0/r1.bam" "$sg/tier0/r2.bam"
for name in tier0 m20; do
    input=$T0_MD
    fasta=$ref
    if [[ $name == m20 ]]; then
        input=$M20_MD
        fasta=$fullref
    fi
    measure "snc-$name" "$BIN" split-n-cigar -I "$input" -R "$fasta" -O "snc-$name/out.bam" --threads "$THREADS"
    standalone_compare "snc-$name" "$sg/$name/r1" "snc-$name/out"
done

repo=$(cd "$GATE_SCRIPTS/.." && pwd)
measure germline "$BIN" verify --against "$repo/reference/tier0-wes-20261008-r1.digest.tsv" \
    --fastq1 "$HOME/omics/data/tier0/tier0_1.fastq.gz" --fastq2 "$HOME/omics/data/tier0/tier0_2.fastq.gz" \
    --targets "$HOME/omics/data/Agilent_v7.bed" --read-group-ds "$GATK_REF/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta" \
    --reference "$GATK_REF" --offline --device cuda --outdir germline/out
check 'germline tier0 41/41' grep -F 'verify: PASS (41/41 artifacts' germline/run.log
echo "GATES-RESULT $((fail > 0))"
(( fail == 0 ))
