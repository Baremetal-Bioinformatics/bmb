#!/usr/bin/env bash
# Comparison functions used by the starter and perturbation gates.
GATE_SCRIPTS=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$GATE_SCRIPTS/rnavar_oracle_common.sh"
BIN=${NOMICS:-$GATE_SCRIPTS/../target/release/nomics}
THREADS=${NOMICS_THREADS:-20}
fail=0

measure() {
    local dir=$1
    shift
    mkdir -p "$dir"
    /usr/bin/time -v -o "$dir/time.txt" "$@" > "$dir/run.log" 2>&1 || {
        tail -n 10 "$dir/run.log" >&2
        return 1
    }
}
check() {
    local name=$1
    shift
    if "$@"; then
        echo "PASS $name"
    else
        echo "FAIL $name"
        fail=$((fail + 1))
    fi
}
hash_equal() {
    local digest=$1 left right
    left=$("$digest" "$2") && right=$("$digest" "$3") || return 1
    if [[ "$left" != "$right" ]]; then
        printf '%s  %s\n%s  %s\n' "$left" "$2" "$right" "$3" >&2
        return 1
    fi
}
sam_digest() { st view -@ 8 "$1" | sha256sum; }
raw_digest() { python3 "$GATE_SCRIPTS/rnavar_bam_gate.py" digest "$1"; }
vcf_digest() { gzip -dc "$1" | sed '/^##GATKCommandLine=/d' | sha256sum; }
bam_header_compare() {
    python3 "$GATE_SCRIPTS/rnavar_bam_gate.py" header "$@"
}
bam_compare() {
    local label=$1 golden=$2 actual=$3 mode=${4:-exact} digest=${5:-sam_digest}
    local count
    count=$(st view -@ 8 -c "$golden")
    if (( count == 0 )); then
        echo "Empty BAM oracle $golden" >&2
        exit 1
    fi
    check "$label records ($count, $digest)" hash_equal "$digest" "$golden" "$actual"
    check "$label header ($mode, except @PG)" bam_header_compare "$mode" "$golden" "$actual"
}
bai_compare() {
    local bam=$1
    st index -@ 8 -o "$bam.samtools.bai" "$bam"
    check "$bam published BAI" cmp -s "$bam.samtools.bai" "$bam.bai"
}
chain_compare() {
    local label=$1 golden=$2 actual=$3 sample=$4 mode=${5:-exact}
    local pre=$actual/preprocessing/$sample call=$actual/variant_calling/$sample
    check "$label recal.table" cmp -s "$golden/recal.table" "$pre/$sample.recal.table"
    bam_compare "$label recal.bam" "$golden/recal.bam" "$pre/$sample.recal.bam" "$mode" raw_digest
    bai_compare "$pre/$sample.recal.bam"
    check "$label HaplotypeCaller VCF" hash_equal vcf_digest \
        "$golden/hc.vcf.gz" "$call/$sample.haplotypecaller.vcf.gz"
    check "$label filtered VCF" hash_equal vcf_digest \
        "$golden/filtered.vcf.gz" "$call/$sample.haplotypecaller.filtered.vcf.gz"
}
reference_chain_repeat() {
    local d=$1 mode=${2:-exact}
    check "$d recal.table repeat" cmp -s "$d/r1/recal.table" "$d/r2/recal.table"
    bam_compare "$d recal.bam repeat" "$d/r1/recal.bam" "$d/r2/recal.bam" "$mode" raw_digest
    for vcf in hc filtered; do
        check "$d $vcf VCF repeat" hash_equal vcf_digest "$d/r1/$vcf.vcf.gz" "$d/r2/$vcf.vcf.gz"
    done
}
standalone_compare() {
    local name=$1 golden=$2 out=$3
    bam_compare "$name" "$golden.bam" "$out.bam"
    "$BIN" dev htsjdk-index --input "$golden.bam" --output "$out.golden.bai"
    check "$name htsjdk BAI side 1" cmp -s "$golden.bai" "$out.golden.bai"
    "$BIN" dev htsjdk-index --input "$out.bam" --output "$out.reindex.bai"
    check "$name htsjdk BAI side 2" cmp -s "$out.bai" "$out.reindex.bai"
}
