#!/usr/bin/env bash
# Replay the stock RSeQC 5.0.4 script on the same BAM for each requested seed.
# Usage: rnaseq_rseqc_saturation_gate.sh QC_DEV BAM GTF BED SAMPLE OUT SEED [SEED ...]
set -euo pipefail
if (( $# < 7 )); then
    sed -n '2,3p' "$0" >&2
    exit 2
fi
script_dir=$(cd "$(dirname "$0")" && pwd)
qc=$1 bam=$(realpath "$2") gtf=$(realpath "$3") bed=$(realpath "$4") sample=$5 out=$6
shift 6
image=${RSEQC_IMAGE:-community.wave.seqera.io/library/rseqc_r-base:b5592e512678ccd4}
for seed; do
    work=$out/$seed
    mkdir -p "$work/reference"
    docker run --rm --user "$(id -u):$(id -g)" -w /work \
        -v "$(realpath "$work/reference"):/work" -v "$bam:/input.bam:ro" -v "$bed:/reference.bed:ro" \
        -v "$script_dir/rnaseq_rseqc_seed.py:/seed.py:ro" "$image" \
        python /seed.py "$seed" /opt/conda/bin/junction_saturation.py \
        -i /input.bam -r /reference.bed -o "$sample" > "$work/reference.log" 2>&1
    "$qc" bam-qc "$bam" "$gtf" "$bed" "$sample" "$work/nomics" \
        --saturation-seed "$seed" > "$work/nomics.log" 2>&1
    stem=$sample.junctionSaturation
    plot=$work/reference/${stem}_plot.r
    cmp "$plot" "$work/nomics/rseqc/junction_saturation/rscript/${stem}_plot.r"
    python3 - "$plot" > "$work/reference/${stem}_summary.txt" <<'PY'
import re
import sys
from pathlib import Path

vectors = dict(re.findall(r"^([xyzw])=c\(([\d,]+)\)$", Path(sys.argv[1]).read_text(), re.M))
assert vectors["x"].split(",") == [str(i) for i in range(5, 101, 5)]
print("percent\tknown\tall\tnovel")
for row in zip(*(vectors[k].split(",") for k in "xyzw"), strict=True):
    print(*row, sep="\t")
PY
    cmp "$work/reference/${stem}_summary.txt" "$work/nomics/rseqc/junction_saturation/${stem}_summary.txt"
    echo "PASS $sample seed $seed: exact R script and all 20 TSV points"
done
