#!/usr/bin/env python3
"""Compare BAM headers or hash their raw, uncompressed record stream."""

import argparse
import difflib
import gzip
import hashlib
import re
import struct
import sys

STAR = b"@CO\tuser command line: STAR "
PREFIX = re.compile(rb"( --outFileNamePrefix )[^\s]+(?= )")


def bam_header(bam):
    def read(size):
        value = bam.read(size)
        if len(value) != size:
            raise ValueError("truncated BAM header")
        return value

    def uint32():
        return struct.unpack("<I", read(4))[0]

    if read(4) != b"BAM\x01":
        raise ValueError("expected BAM magic")
    text = read(uint32())
    refs = [(read(uint32()), uint32()) for _ in range(uint32())]
    return text, refs


def gate_header(golden, actual, mode):
    with gzip.open(golden, "rb") as left, gzip.open(actual, "rb") as right:
        lt, lr = bam_header(left)
        rt, rr = bam_header(right)
    left = [line for line in lt.splitlines(keepends=True) if not line.startswith(b"@PG\t")]
    right = [line for line in rt.splitlines(keepends=True) if not line.startswith(b"@PG\t")]
    valid = True
    if mode != "exact":
        lc = [line for line in left if line.startswith(STAR)]
        rc = [line for line in right if line.startswith(STAR)]
        if mode == "star-missing":
            valid = len(lc) == 1 and not rc
            if valid:
                left.remove(lc[0])
        else:
            valid = len(lc) == len(rc) == 1
            if valid:
                lnorm, ln = PREFIX.subn(rb"\1<PREFIX>", lc[0])
                rnorm, rn = PREFIX.subn(rb"\1<PREFIX>", rc[0])
                valid = ln == rn == 1 and lc[0] != rc[0]
                left[left.index(lc[0])] = lnorm
                right[right.index(rc[0])] = rnorm
    if not valid:
        print(f"unexpected STAR command-line comment count or content ({mode})", file=sys.stderr)
    if lr != rr:
        print("BAM binary reference dictionaries differ", file=sys.stderr)
    if left != right:
        sys.stderr.buffer.writelines(difflib.diff_bytes(
            difflib.unified_diff, left, right,
            fromfile=golden.encode(), tofile=actual.encode(),
        ))
    return valid and lr == rr and left == right


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    header = sub.add_parser("header")
    header.add_argument("mode", choices=["exact", "star-missing", "star-repeat"])
    header.add_argument("golden")
    header.add_argument("actual")
    digest = sub.add_parser("digest")
    digest.add_argument("bam")
    args = parser.parse_args()
    if args.command == "header":
        return 0 if gate_header(args.golden, args.actual, args.mode) else 1
    with gzip.open(args.bam, "rb") as bam:
        bam_header(bam)
        records = hashlib.sha256()
        while chunk := bam.read(1 << 20):
            records.update(chunk)
        if records.digest() == hashlib.sha256(b"").digest():
            raise ValueError("BAM has no records")
        print(records.hexdigest())
        return 0


if __name__ == "__main__":
    sys.exit(main())
