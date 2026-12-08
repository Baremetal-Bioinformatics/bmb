#!/usr/bin/env bash
# Spark, from the committed tree synced to NOMICS_SPARK_DIR.
# Usage: rnaseq_spark_gate.sh OUT_DIR FASTQC_SOURCE STOCK_PERTURB_TRIM TESTED_COMMIT
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "${1:?give a new output directory under ~/omics/tmp}"
out=$(realpath "$1")
fastqc=${2:?give the pinned FastQC-Rust source and release build directory}
perturb_trim=${3:?give the stock trimmed perturbation FASTQs directory}
commit=${4:?give the commit synced to Spark}
export PATH="$HOME/.cargo/bin:/usr/local/cuda/bin:$PATH"
export TMPDIR="$out/tmp"
mkdir -p "$TMPDIR"
UR=${UR:-$HOME/omics/data/rnaseq}
export UR
gold=$HOME/omics/runs
perturb=$HOME/omics/val-rnaseq/perturb/rnaseq
bin=$repo/target/release/nomics
qc=$repo/target/release/examples/rnaseq_qc_dev
pins=$repo/docs/validation/rnaseq-residuals
declare -A status

run_gate() {
    local gate=$1
    shift
    if "$@" > "$out/$gate.log" 2>&1; then
        status[$gate]=PASS
    else
        status[$gate]=FAIL
    fi
    printf '%s\t%s\t%s\n' "$gate" "${status[$gate]}" "$commit" | tee -a "$out/summary.tsv"
}

fastqc_oracle() {
    local case_name=$1
    shift
    "$repo/scripts/rnaseq_fastqc_dup_oracle.sh" run "$fastqc" "$out/fastqc/$case_name" "$@"
}

rnaseq() {
    local case_name=$1 sample=$2 genome=$3 fasta=$4 gtf=$5
    shift 5
    "$bin" rnaseq --sample "$sample" --genome-dir "$UR/index/$genome" \
        --fasta "$UR/reference/$fasta" --gtf "$UR/reference/$gtf" \
        --outdir "$out/$case_name/out" --threads 20 --gpu "$@"
}

compare() { python3 -I "$repo/scripts/rnaseq_val_compare.py" "$@"; }

seeded() {
    local case_name=$1 sample=$2 results=$3 annotation=$4
    "$repo/scripts/rnaseq_rseqc_saturation_gate.sh" "$qc" \
        "$results/star_salmon/$sample.markdup.sorted.bam" \
        "$out/$annotation/filtered.gtf" "$out/$annotation/filtered.bed" \
        "$sample" "$out/seeded/$case_name" 0 -4294967297
}

cd "$repo"
exec 8>"${NOMICS_LOCK:-$HOME/.cache/nomics-resource.lock}"
flock 8
printf 'gate\tresult\tcommit\n' > "$out/summary.tsv"
[[ $(git -C "$fastqc" rev-parse HEAD) == 4ec92636f07cb4d7e2045f052e10a8e955eb288c ]]
"$fastqc/target/release/fastqc" --version
sha256sum "$fastqc/target/release/fastqc"
rustc --version
nice -n 19 cargo build --release --locked -j 6 -p nomics --features cuda
nice -n 19 cargo build --release --locked -j 6 -p nomics-rnaseq-qc --example rnaseq_qc_dev
run_gate rng-tests cargo test --locked -j 6 -p nomics-rnaseq-qc cpython_
run_gate rust-residual-test cargo test --locked -j 6 -p nomics-rnaseq-qc --example rnaseq_qc_dev
run_gate python-tests python3 -m unittest discover -s scripts -p test_rnaseq_val_compare.py
run_gate fastqc-oracle-tier0 fastqc_oracle tier0 "$gold"/rnaseq-tier0/t1/work/c1/ae39346c739c4d84ddcec071e710a6/*_val_[12].fq.gz
run_gate fastqc-oracle-na12716 fastqc_oracle na12716 "$gold"/expr-decision/rnaseq-r1/work/2b/aba7a3a0f9e44d7a6bdeb2bdd8edeb/*_val_[12].fq.gz
for case_name in odd rev trunc75 na11832; do
    run_gate "fastqc-oracle-$case_name" fastqc_oracle "$case_name" "$perturb_trim/$case_name/"*_val_[12].fq.gz
done

t0_fq=$HOME/omics/data/rnaseq_tier0
na_fq=$UR/samples/ERR188140_20M
run_gate run-tier0 rnaseq tier0 TIER0 star_chr20_22 chr20_22.fa chr20_22.gtf \
    --r1 "$t0_fq/tier0_1.fastq.gz" --r2 "$t0_fq/tier0_2.fastq.gz" --emit-star-bams
run_gate tier0 compare "$gold/rnaseq-tier0/t1/results" "$out/tier0/out" \
    --nomics "$bin" --accepted-residuals "$pins/tier0.tsv"
run_gate fastqc-tier0 compare "$out/fastqc/tier0" "$out/tier0/out/fastqc/trim" --fastqc-dup-v1.1.0

run_gate run-na12716 rnaseq na12716 NA12716_20M star_full GRCh38.primary_assembly.genome.fa \
    gencode.v49.primary_assembly.annotation.gtf \
    --r1 "$na_fq/ERR188140_20M_1.fastq.gz" --r2 "$na_fq/ERR188140_20M_2.fastq.gz"
run_gate na12716 compare "$gold/expr-decision/rnaseq-r1/results" "$out/na12716/out" \
    --r1r2 "$gold/expr-decision/rnaseq.diff.txt" --accepted-residuals "$pins/na12716.tsv"
run_gate fastqc-na12716 compare "$out/fastqc/na12716" "$out/na12716/out/fastqc/trim" --fastqc-dup-v1.1.0

run_gate perturb env NOMICS="$bin" NOMICS_ARGS="--threads 20 --gpu" GATE_OUT="$out/perturb" \
    FASTQC_DUP_V110_DIR="$out/fastqc" bash "$repo/scripts/rnaseq_perturb_gate.sh" "$perturb"

run_gate annotation-tier0 "$qc" ref-prep "$UR/reference/chr20_22.gtf" "$UR/reference/chr20_22.fa" "$out/chr20_22"
run_gate annotation-na12716 "$qc" ref-prep "$UR/reference/gencode.v49.primary_assembly.annotation.gtf" \
    "$UR/reference/GRCh38.primary_assembly.genome.fa" "$out/full"
run_gate seeded-tier0 seeded tier0 TIER0 "$out/tier0/out" chr20_22
run_gate seeded-na12716 seeded na12716 NA12716_20M "$out/na12716/out" full
while IFS=$'\t' read -r case_name sample _; do
    [[ $case_name != same ]] || continue
    run_gate "seeded-$case_name" seeded "$case_name" "$sample" "$out/perturb/$case_name/out" chr20_22
done < "$perturb/cases.tsv"

! grep -q $'\tFAIL\t' "$out/summary.tsv"
