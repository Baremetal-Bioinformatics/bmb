#!/usr/bin/env python3
"""Print the CPython shuffle and randrange vectors tested in rseqc.rs."""
import platform
import random


def main():
    if platform.python_implementation() != "CPython":
        raise SystemExit("Run this generator with CPython")
    bounds = (2**32 + 1, 2**40 + 1, 2**63 + 1, 2**64 - 1, 33)
    for seed in (-4294967297, 123456789012345678901234567890):
        shuffled = list(range(16))
        random.Random(seed).shuffle(shuffled)
        rng = random.Random(seed)
        print(seed, shuffled, [rng.randrange(bound) for bound in bounds])


if __name__ == "__main__":
    main()
