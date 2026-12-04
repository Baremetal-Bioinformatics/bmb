# M5 Ultra wall energy, 2026-12-04

Whole-box energy for the three `main` @ `8424b87` wgs30 Metal runs in `bench/metal.md`, and the batch mean attached to the sealed record `community/evidence/2026-12-04-apple-m5-ultra-512g-metal-wgs30-wall.json`.

**Method.** The Mac Studio's PDU outlet reports power to Home Assistant about every 67 s (`outlet.tsv`, every state row, epoch seconds UTC). A wgs30 run lasts about 27 min, so each run window holds 24–25 readings. Each window runs from the `nomics run` log's creation to the write of its `/usr/bin/time` report (`timeline.tsv`). `integrate.py` interpolates linearly between readings and integrates each window with the trapezoid rule. Sample-and-hold is printed alongside. The output is in `integrate.out`.

| Run | Wall time (s) | Readings | Wh (trapezoid) | Wh (hold) | Average W |
|---|---:|---:|---:|---:|---:|
| w1 | 1,635 | 25 | 128.17 | 128.21 | 282 |
| w2 | 1,596 | 24 | 127.85 | 126.39 | 288 |
| w3 | 1,607 | 24 | 131.57 | 130.14 | 295 |
| mean of w1–w3 | | | **129.20** | | |
| w4 (sealed bench run) | 1,603 | 62 | 130.50 | 129.19 | 293 |
| c1 (CPU arm, no Metal) | 4,288 | 65 | 223.39 | 222.84 | 188 |

The sealed record is a fourth run of the same build and inputs (`nomics bench --tier manifest`). The outlet value has to be supplied before a run starts, so that record carries the mean of w1–w3 through `--wall-meter-wh`, and its note says so. This follows the DGX Spark records in `bench/spark-wall-20261201`. Integrated afterwards, w4's own window gives 130.5 Wh, 1% above the value it carries. Home Assistant polled the outlet about every 10 s for part of w4, which explains its 62 readings.

`c1` is the CPU-only run of the same commit (built without `--features metal`), run right after w4 on the same machine and inputs (`bench/metal.md`). It is one run, with no sealed record.

Idle draw is about 20–25 W and is included: this is the `wall-meter` class, the whole box.

**SoC telemetry, for comparison.** Each harness run also logged `powermetrics` (CPU + GPU + ANE, 1 s). The 1 s samples sum to 79.0, 79.0 and 79.1 Wh. The sealed w4 record's own `powermetrics` telemetry reads 82.9 Wh. Wall energy is about 1.6× SoC energy. The two classes are not comparable: SoC telemetry leaves out memory, storage, fans and power-supply losses.

**Uncertainty.** The meter is accurate to about ±5%. Trapezoid and sample-and-hold differ by up to 1.2% per run. A 67 s reading at a window edge can straddle a power step (idle ↔ ~330 W), which matters more than the integration rule.
