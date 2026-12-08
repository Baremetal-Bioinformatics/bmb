#!/usr/bin/env python3
"""Audit stock trimmed FastQC reports against nomics without changing the gate.

Build upstream FastQC-Rust v1.1.0 with `cargo build --release --locked`, then
run `fastqc -t 8 --extract -o STOCK_DIR READ1_val_1.fq.gz READ2_val_2.fq.gz`
on Trim Galore's own trimmed FASTQs. Compare STOCK_DIR to nomics' fastqc/trim.
STOCK_DIR may also be an nf-core fastqc/trim directory containing ZIP files.
"""

import argparse
from pathlib import Path
import struct
import zipfile


MODULE = b">>Sequence Duplication Levels\t"
MEMBERS = ("fastqc_data.txt", "summary.txt")


def reports(root):
    result = {}
    for path in sorted(root.glob("*_fastqc")):
        result[path.name] = tuple((path / name).read_bytes() for name in MEMBERS)
    for path in sorted(root.glob("*_fastqc.zip")):
        if path.stem in result:
            continue
        with zipfile.ZipFile(path) as archive:
            names = {Path(name).name: name for name in archive.namelist()}
            result[path.stem] = tuple(archive.read(names[name]) for name in MEMBERS)
    return result


def split_module(report):
    start = report.index(MODULE)
    end = report.index(b">>END_MODULE\n", start) + len(b">>END_MODULE\n")
    return report[start:end], report[:start] + report[end:]


def duplication_values(module):
    rows = {}
    for line in module.splitlines()[1:-1]:
        label, *values = line.split(b"\t")
        if label.startswith(b"#") and label != b"#Total Deduplicated Percentage":
            continue
        rows[label] = values
    return rows


def ulps(a, b):
    to_uint = lambda v: struct.unpack(">Q", struct.pack(">d", float(v)))[0]
    return abs(to_uint(a) - to_uint(b))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stock", type=Path)
    parser.add_argument("nomics", type=Path)
    args = parser.parse_args()
    stock, ours = reports(args.stock), reports(args.nomics)
    if not stock or stock.keys() != ours.keys():
        parser.error(f"report names differ or are empty: stock={sorted(stock)}, nomics={sorted(ours)}")
    exact = True
    for name in stock:
        stock_data, stock_summary = stock[name]
        ours_data, ours_summary = ours[name]
        left, stock_other = split_module(stock_data)
        right, ours_other = split_module(ours_data)
        print(f"{name}: duplication={'exact' if left == right else 'DIFF'}; "
              f"other data={'exact' if stock_other == ours_other else 'DIFF'}; "
              f"summary={'exact' if stock_summary == ours_summary else 'DIFF'}")
        exact &= stock[name] == ours[name]
        lv, rv = duplication_values(left), duplication_values(right)
        if lv.keys() != rv.keys() or any(len(lv[k]) != len(rv[k]) for k in lv):
            print("  duplication row labels or column counts differ")
            continue
        for label in lv:
            for i, (a, b) in enumerate(zip(lv[label], rv[label]), 1):
                if a != b:
                    print(f"  {label.decode()} field {i}: stock={a.decode()} nomics={b.decode()} "
                          f"({ulps(a, b)} ULP)")
    return 0 if exact else 1


if __name__ == "__main__":
    raise SystemExit(main())
