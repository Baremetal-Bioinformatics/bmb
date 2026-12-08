#!/usr/bin/env bash
# Spark. Usage: scripts/rnavar_perturb_cases.sh SPLIT_GOLDENS RNAVAR_GOLDENS NEW_OUTPUT_DIR
# Produce the ten perturbation arms plus a stock BAM-resume reference.
set -euo pipefail
source "$(dirname "$0")/rnavar_oracle_common.sh"
sg=$(cd "${1:?give the standalone oracle directory}" && pwd)
vg=$(cd "${2:?give the RNA variant oracle directory}" && pwd)
mkdir -p "${3:?give a new directory under ~/omics/tmp}"
out=$(cd "$3" && pwd)
rna_lock
cd "$out"
mkdir in stock
ref=$sg/ref/chr20_22.fa
BED=$vg/ref/chr20_22.exons.bed
na=$RUNS/rnaseq-cohort-tier0/r1/results/star_salmon/NA11832.markdup.sorted.bam
fq=$HOME/omics/data/rnaseq_tier0
st view -@ 8 -b -s 7.5 -o "$out/in/tier0.sub50.bam" "$T0_MD"
{
    printf 'snc_na11832\t%s\t\n' "$na"
    printf 'snc_sub50\t%s\t\n' "$out/in/tier0.sub50.bam"
    printf 'snc_overhang\t%s\t--max-mismatches-in-overhang 0 --max-bases-in-overhang 10\n' "$T0_MD"
    printf 'snc_flags\t%s\t--refactor-cigar-string --skip-mapping-quality-transform --process-secondary-alignments\n' "$T0_MD"
    printf 'snc_nofix\t%s\t--do-not-fix-overhangs\n' "$T0_MD"
} > snc.tsv

while IFS=$'\t' read -r name input args; do
    mkdir "$name"
    read -r -a flags <<< "$args"
    for r in r1 r2; do
        split "$input" "$ref" "$out/$name/$r.bam" "${flags[@]}" > "$name/$r.log" 2>&1
    done
    echo "Built $name"
done < snc.tsv

add_rg "$out/snc_na11832/r1.bam" na11832 "$out/in/na11832.split.rg.bam"
# The changed template subset exercises rnavar --bam's interval filter.
add_rg "$out/in/tier0.sub50.bam" tier0 "$out/in/sub50.md.rg.bam"
for r in r1 r2; do
    chain "$out/chain_na11832/$r" "$out/in/na11832.split.rg.bam" "$ref" "$BED"
    d=$out/chain_sub50/$r
    mkdir -p "$d"
    split "$out/in/sub50.md.rg.bam" "$ref" "$d/tier0.split.bam" -L "$BED" > "$d/snc.log" 2>&1
    chain "$d" "$d/tier0.split.bam" "$ref" "$BED"
    chain "$out/vf_alt/$r" "$vg/tier0/input.split.rg.bam" "$ref" "$BED" \
        --filter-expression 'FS > 20.0' --filter-expression 'QD < 5.0' \
        --filter-name FS --filter-name QD --cluster-size 2 --cluster-window-size 20
    echo "Built perturbation chains $r"
done

for r in r1 r2; do
    d=$out/e2e_t1/$r
    mkdir -p "$d"
    container "$STAR_IMAGE" STAR --runThreadN 1 --genomeDir "$UR/index/star_chr20_22" \
        --readFilesIn "$fq/tier0_1.fastq.gz" "$fq/tier0_2.fastq.gz" --readFilesCommand zcat \
        --outFileNamePrefix "$d/tier0." --outSAMtype BAM Unsorted \
        --outSAMattrRGline ID:tier0 SM:tier0 PL:illumina --sjdbGTFfile "$UR/reference/chr20_22.gtf" \
        --twopassMode Basic > "$d/star.log" 2>&1
    st sort -@ 20 -o "$d/tier0.sorted.bam" "$d/tier0.Aligned.out.bam" > "$d/sort.log" 2>&1
    gatk MarkDuplicates --INPUT "$d/tier0.sorted.bam" --OUTPUT "$d/tier0.md.bam" \
        --METRICS_FILE "$d/tier0.md.metrics.txt" --ASSUME_SORTED true --VALIDATION_STRINGENCY LENIENT \
        --CREATE_INDEX true > "$d/md.log" 2>&1
    split "$d/tier0.md.bam" "$ref" "$d/tier0.split.bam" -L "$BED" > "$d/snc.log" 2>&1
    chain "$d" "$d/tier0.split.bam" "$ref" "$BED"
    echo "Built interval-aware tier0 FASTQ $r"
done
d=$out/stock
split "$STOCK/tier0.md.bam" "$ref" "$d/tier0.split.bam" -L "$BED" > "$d/snc.log" 2>&1
chain "$d" "$d/tier0.split.bam" "$ref" "$BED"
echo "Built interval-aware tier0 stock BAM case"
