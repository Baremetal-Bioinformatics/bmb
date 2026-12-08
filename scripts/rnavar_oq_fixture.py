#!/usr/bin/env python3
"""Append distinct OQ qualities to a deterministic subset of split SAM reads."""
import sys

QUALITY_TO_OQ = bytes(ord("I") if value == ord("5") else ord("5") for value in range(256))


def alter_qualities(source, target):
    records = eligible = altered = 0
    for line in source:
        if line.startswith(b"@"):
            target.write(line)
            continue
        records += 1
        fields = line.rstrip(b"\n").split(b"\t")
        qual = fields[10]
        if any(tag.startswith(b"OQ:") for tag in fields[11:]):
            raise ValueError("expected an OQ-free split BAM")
        if not int(fields[1]) & 0xF04 and qual != b"*":
            eligible += 1
            if eligible % 19 == 1:
                oq = qual.translate(QUALITY_TO_OQ)
                target.write(line.rstrip(b"\n") + b"\tOQ:Z:" + oq + b"\n")
                altered += 1
                continue
        target.write(line)
    return records, eligible, altered


def main():
    records, eligible, altered = alter_qualities(sys.stdin.buffer, sys.stdout.buffer)
    if not 0 < altered < eligible:
        raise SystemExit("expected a non-empty proper subset of eligible reads to carry OQ")
    print(f"OQ fixture: {records} records, {eligible} eligible, {altered} altered", file=sys.stderr)


if __name__ == "__main__":
    main()
