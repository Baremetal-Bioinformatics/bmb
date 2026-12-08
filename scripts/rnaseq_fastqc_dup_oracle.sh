#!/usr/bin/env bash
# Build FastQC-Rust 1.1.0, then generate reports on a stock Trim Galore pair.
#   rnaseq_fastqc_dup_oracle.sh build SOURCE_DIR
#   rnaseq_fastqc_dup_oracle.sh run SOURCE_DIR REPORT_DIR R1_val_1.fq.gz R2_val_2.fq.gz
set -euo pipefail

tag=v1.1.0
commit=4ec92636f07cb4d7e2045f052e10a8e955eb288c

if [[ ${1:-} == build && $# == 2 ]]; then
  if [[ ! -d $2/.git ]]; then
    git clone --branch "$tag" --depth 1 https://github.com/ewels/FastQC-Rust.git "$2"
  fi
  if [[ $(git -C "$2" rev-parse HEAD) != "$commit" || -n $(git -C "$2" status --porcelain) ]]; then
    echo "Expected a clean FastQC-Rust $tag checkout at $commit in $2" >&2
    exit 1
  fi
  (cd "$2" && nice -n 19 cargo +1.99.1 build --release --locked --bin fastqc --jobs 6)
elif [[ ${1:-} == run && $# == 5 ]]; then
  mkdir -p "$3"
  "$2/target/release/fastqc" -t 8 --extract -o "$3" "$4" "$5"
else
  sed -n '2,4p' "$0" >&2
  exit 2
fi
