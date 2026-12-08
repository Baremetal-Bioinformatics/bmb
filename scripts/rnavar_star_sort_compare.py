#!/usr/bin/env python3
"""Compare coordinate-sorted SAM streams, with duplicate flags measured per record."""
from collections import Counter
from itertools import groupby, zip_longest
import sys


def coordinate(record):
    return record.split(b"\t", 4)[2:4]


def duplicate_records(records):
    duplicates = Counter()
    for record in records:
        name, flag, rest = record.split(b"\t", 2)
        flag = int(flag)
        if flag & 0x400:
            duplicates[(name, flag & ~0x400, rest)] += 1
    return duplicates


def compare(ours, stock):
    stats = Counter(records=0, positional_differences=0, coordinates_reordered=0,
                    record_multiset_changes=0, ours_duplicates=0, stock_duplicates=0,
                    lost_duplicate_flags=0, gained_duplicate_flags=0)
    left_all = groupby(ours, coordinate)
    right_all = groupby(stock, coordinate)
    for (lkey, lrows), (rkey, rrows) in zip_longest(left_all, right_all, fillvalue=(None, ())):
        if lkey != rkey:
            raise ValueError(f"coordinate groups differ: {lkey!r} versus {rkey!r}")
        left = list(lrows)
        right = list(rrows)
        if len(left) != len(right):
            raise ValueError(f"unequal record counts at {lkey!r}: {len(left)} versus {len(right)}")
        stats["records"] += len(left)
        before = duplicate_records(left)
        after = duplicate_records(right)
        stats["ours_duplicates"] += before.total()
        stats["stock_duplicates"] += after.total()
        if left == right:
            continue
        stats["positional_differences"] += sum(a != b for a, b in zip(left, right, strict=True))
        left_records, right_records = Counter(left), Counter(right)
        stats["coordinates_reordered"] += left_records == right_records
        stats["record_multiset_changes"] += (left_records - right_records).total()
        stats["lost_duplicate_flags"] += (before - after).total()
        stats["gained_duplicate_flags"] += (after - before).total()
    if not stats["records"]:
        raise ValueError("empty SAM streams")
    return stats


def main():
    label, ours, stock = sys.argv[1:]
    with open(ours, "rb") as left, open(stock, "rb") as right:
        stats = compare(left, right)
    print(label, *(f"{key}={value}" for key, value in stats.items()), sep="\t")


if __name__ == "__main__":
    main()
