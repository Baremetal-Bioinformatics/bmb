#!/usr/bin/env bash
# Spark. Usage: rnavar_star_sort_gate.sh NEW_OUTPUT_DIR
# Measure sorter effects with the oracle STAR build. Record differences as evidence.
set -euo pipefail
script_dir=$(cd "$(dirname "$0")" && pwd)
source "$script_dir/rnavar_oracle_common.sh"
mkdir -p "${1:?give a new directory under ~/omics/tmp}"
out=$(realpath "$1")
rna_lock
cd "$out"

star() { container "$STAR_IMAGE" STAR "$@"; }
star --version
st --version | head -1
gatk --version

compare_bams() {
    local label=$1 left=$2 right=$3
    shift 3
    st view -@ 8 "$left" "$@" > left.sam
    st view -@ 8 "$right" "$@" > right.sam
    python3 "$script_dir/rnavar_star_sort_compare.py" "$label" left.sam right.sam
    rm left.sam right.sam
}

sort_case() (
    local name=$1 sample=$2 index=$3 gtf=$4 threads=$5 r1=$6 r2=$7
    shift 7
    mkdir "$name"
    cd "$name"
    local here=$PWD
    # One alignment run emits both BAMs, avoiding independent STAR tie-order changes.
    star --runThreadN "$threads" --genomeDir "$index" --readFilesIn "$r1" "$r2" \
        --readFilesCommand zcat --outFileNamePrefix "$here/star." \
        --outSAMtype BAM Unsorted SortedByCoordinate \
        --outSAMattrRGline "ID:$sample" "SM:$sample" PL:illumina --sjdbGTFfile "$gtf" \
        --twopassMode Basic > star.log 2>&1
    # Stock rnavar passes STAR's sorted BAM through samtools sort before MarkDuplicates.
    st sort -@ 20 -T "$here/oracle.tmp" -o "$here/oracle.bam" "$here/star.Aligned.out.bam" > oracle-sort.log 2>&1
    st sort -@ 20 -T "$here/stock.tmp" -o "$here/stock.bam" "$here/star.Aligned.sortedByCoord.out.bam" > stock-sort.log 2>&1
    if (( $# > 0 )); then
        for bam in oracle star.Aligned.sortedByCoord.out stock; do
            st index -@ 8 "$here/$bam.bam"
        done
    fi
    compare_bams "$name:STAR-vs-oracle" "$here/oracle.bam" "$here/star.Aligned.sortedByCoord.out.bam" "$@"
    compare_bams "$name:stock-resort-vs-oracle" "$here/oracle.bam" "$here/stock.bam" "$@"
    for arm in oracle star.Aligned.sortedByCoord.out stock; do
        gatk MarkDuplicates --INPUT "$here/$arm.bam" --OUTPUT "$here/$arm.md.bam" \
            --METRICS_FILE "$here/$arm.md.metrics.txt" --ASSUME_SORTED true \
            --VALIDATION_STRINGENCY LENIENT --CREATE_INDEX true --TMP_DIR "$here" > "$arm.md.log" 2>&1
    done
    compare_bams "$name:direct-STAR-markdup-vs-oracle" "$here/oracle.md.bam" "$here/star.Aligned.sortedByCoord.out.md.bam" "$@"
    compare_bams "$name:stock-resort-markdup-vs-oracle" "$here/oracle.md.bam" "$here/stock.md.bam" "$@"
)

t0=$HOME/omics/data/rnaseq_tier0
na=$UR/samples/ERR188140_20M
subset=$UR/index/star_chr20_22
gtf=$UR/reference/chr20_22.gtf
overhang=$(awk '$1 == "sjdbOverhang" {print $2}' "$subset/genomeParameters.txt")
printf 'star_chr20_22 sjdbOverhang=%s; stock default read_length=150 gives 149\n' "$overhang"
mkdir overhang
if star --runThreadN 1 --genomeDir "$subset" --readFilesIn "$t0/tier0_1.fastq.gz" "$t0/tier0_2.fastq.gz" \
    --readFilesCommand zcat --outFileNamePrefix "$out/overhang/star." --outSAMtype BAM SortedByCoordinate \
    --sjdbGTFfile "$gtf" --sjdbOverhang 149 --twopassMode Basic --readMapNumber 1 > overhang/stock.log 2>&1; then
    echo 'Stock default --sjdbOverhang 149 accepted by the prebuilt index'
else
    echo 'Stock default --sjdbOverhang 149 failed with the prebuilt index'
    grep -i 'sjdbOverhang' overhang/stock.log
fi
sort_case tier0 tier0 "$subset" "$gtf" 1 "$t0/tier0_1.fastq.gz" "$t0/tier0_2.fastq.gz"
sort_case na12716-chr20 NA12716_20M "$UR/index/star_full" "$UR/reference/gencode.v49.primary_assembly.annotation.gtf" \
    12 "$na/ERR188140_20M_1.fastq.gz" "$na/ERR188140_20M_2.fastq.gz" chr20
