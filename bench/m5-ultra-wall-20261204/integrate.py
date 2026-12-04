#!/usr/bin/env python3
"""Integrate PDU outlet power over each wgs30 run window (timeline.tsv; all times UTC epoch seconds).

outlet.tsv: epoch_s<TAB>watts, every Home Assistant state row for the outlet (about one per 67 s).
timeline.tsv: run<TAB>start_epoch<TAB>end_epoch (run.log birth .. time.txt write, i.e. the nomics process).
Prints sample-and-hold and trapezoid Wh per run and the mean of the harness runs."""
import os

here = os.path.dirname(os.path.abspath(__file__))
def rows(name):
    for line in open(os.path.join(here, name)):
        if line.strip() and not line.startswith(("#", "epoch", "run")):
            yield line.rstrip("\n").split("\t")

pts = sorted((float(r[0]), float(r[1])) for r in rows("outlet.tsv"))

def hold(a, b):  # each reading holds until the next
    e = 0.0
    for (t0, w0), (t1, _) in zip(pts, pts[1:] + [(1e12, 0.0)]):
        lo, hi = max(a, t0), min(b, t1)
        if hi > lo:
            e += w0 * (hi - lo)
    return e / 3600

def interp(t):
    for (t0, w0), (t1, w1) in zip(pts, pts[1:]):
        if t0 <= t <= t1:
            return w0 if t1 == t0 else w0 + (w1 - w0) * (t - t0) / (t1 - t0)
    raise ValueError(f"t={t} outside the outlet readings")

def trap(a, b, step=1.0):
    e, t = 0.0, a
    while t < b:
        d = min(step, b - t)
        e += (interp(t) + interp(t + d)) / 2 * d
        t += d
    return e / 3600

print("run\tseconds\tsamples\tWh_hold\tWh_trap\tavg_W_trap")
harness = []
for run, a, b in rows("timeline.tsv"):
    a, b = float(a), float(b)
    n = sum(1 for t, _ in pts if a <= t <= b)
    h, tr = hold(a, b), trap(a, b)
    print(f"{run}\t{b - a:.0f}\t{n}\t{h:.2f}\t{tr:.2f}\t{tr * 3600 / (b - a):.1f}")
    if run.startswith("w") and "bench" not in run:
        harness.append(tr)
if harness:
    print(f"harness mean (trapezoid)\t\t\t\t{sum(harness) / len(harness):.2f}")
