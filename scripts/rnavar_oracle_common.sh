#!/usr/bin/env bash
# Shared inputs and commands for the Spark RNA variant reproduction scripts.
export LC_ALL=C
RUNS=$HOME/omics/runs
UR=${UR:-$HOME/omics/data/rnaseq}
GATK_REF=$HOME/omics/ref/GATK.GRCh38
BUNDLE=$GATK_REF/Annotation/GATKBundle
MILLS=$BUNDLE/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz
DBSNP=$BUNDLE/dbsnp_146.hg38.vcf.gz
T0_MD=$RUNS/rnaseq-tier0/t1/results/star_salmon/TIER0.markdup.sorted.bam
M20_MD=$RUNS/expr-decision/rnaseq-r1/results/star_salmon/NA12716_20M.markdup.sorted.bam
STOCK=$RUNS/rnavar-goldens/tier0_e2e/stock
CHR20_CASE=$RUNS/rnavar-goldens/m20/chr20_gate
GATK_IMAGE=local/gatk4-arm64:4.6.2.0
SAMTOOLS_IMAGE=community.wave.seqera.io/library/htslib_samtools:1.24--1523e39b702f9721
STAR_IMAGE=community.wave.seqera.io/library/htslib_samtools_star_gawk:79184b9cb2bfb7f7

# Hold one lock around the entire invocation. The wrappers do not acquire it
# again when a gate sources the comparison functions below.
rna_lock() {
    exec 9>"${NOMICS_LOCK:-$HOME/.cache/nomics-resource.lock}"
    flock 9
}
container() {
    local img=$1
    shift
    docker run --rm --pull never -u "$(id -u):$(id -g)" -v "$HOME:$HOME" -w "$PWD" "$img" "$@" < /dev/null
}
st() { container "$SAMTOOLS_IMAGE" samtools "$@"; }
gatk() { container "$GATK_IMAGE" gatk --java-options "-Xmx${GATK_HEAP:-16g} -XX:-UsePerfData" "$@"; }
split() {
    local input=$1 ref=$2 output=$3
    shift 3
    gatk SplitNCigarReads -I "$input" -R "$ref" -O "$output" --create-output-bam-index true "$@"
}
chain() {
    local dir=$1 input=$2 ref=$3 bed=$4
    shift 4
    mkdir -p "$dir"
    local args=(-R "$ref" -L "$bed" --disable-sequence-dictionary-validation true)
    if (( $# == 0 )); then
        set -- --filter-expression 'FS > 30.0' --filter-expression 'QD < 2.0' \
            --filter-name FS --filter-name QD --cluster-size 3 --cluster-window-size 35
    fi
    gatk BaseRecalibrator "${args[@]}" -I "$input" --use-original-qualities \
        --known-sites "$MILLS" --known-sites "$DBSNP" -O "$dir/recal.table" > "$dir/bqsr.log" 2>&1
    gatk ApplyBQSR "${args[@]}" -I "$input" --use-original-qualities true --add-output-sam-program-record true \
        --bqsr-recal-file "$dir/recal.table" -O "$dir/recal.bam" > "$dir/apply.log" 2>&1
    gatk HaplotypeCaller "${args[@]}" -I "$dir/recal.bam" --dont-use-soft-clipped-bases \
        --standard-min-confidence-threshold-for-calling 20 --dbsnp "$DBSNP" \
        --create-output-variant-index true -O "$dir/hc.vcf.gz" > "$dir/hc.log" 2>&1
    gatk VariantFiltration -R "$ref" -V "$dir/hc.vcf.gz" "$@" -O "$dir/filtered.vcf.gz" > "$dir/vf.log" 2>&1
}
add_rg() {
    st addreplacerg -@ 8 -r "ID:$2\tSM:$2\tPL:illumina" -m overwrite_all -o "$3" "$1"
    st index -@ 8 "$3"
}
