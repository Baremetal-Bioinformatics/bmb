# DGX Spark wall energy, 2026-12-01 (#94)

Whole-box energy per run for the three Spark records in `community/evidence/2026-12-01-*-wall.json`.

**Method.** The Spark's PDU outlet reports power to Home Assistant about every 67 s, too coarse for one 81 s tier0 run. So each tier ran back to back for a fixed window (15 min quick and tier0, 30 min tier1, every run gated 41/41), with 5 min idle between windows (`spark_wall_batch.sh`, `timeline.tsv`). Outlet power (`ha-outlet13-20261201.tsv`) is integrated over each window and divided by its run count (`integrate.py`, output in `integrate.out`). The sealed records are three later runs of the same build (f133eba) and inputs, with that batch mean attached through `nomics bench --wall-meter-wh`; each record's note says so.

| Tier | Window | Runs | Window avg | Wh per run (trapezoid) | GPU-only Wh per run (nvidia-smi) |
|---|---|---:|---:|---:|---:|
| quick | 15.0 min | 1,209 | 45 W | 0.0094 | 0.001 |
| tier0 | 15.3 min | 11 | 71 W | 1.66 | 0.27 |
| tier1 | 35.7 min | 6 | 138 W | 13.73 | 3.38 |

Idle is about 27 W and is included: this is the `wall-meter` class, the whole box.

**Uncertainty.** Sample-and-hold and trapezoid integration differ by 1.4% (tier0) and 0.7% (tier1). The larger error is at window edges, where one 67 s sample can straddle a power step: about ±7% for tier0 and ±4% for tier1. tier1's power swings between about 55 W and 190 W across stages, so its samples alias against the 356 s run period; six runs and 32 samples average this out only partly.

**Known artefact.** `avg_watts` in a record is `wh / wall_s` of that record's run. For quick this reads 84 W, because a quick run's wall time (0.41 s) is shorter than the batch's per-run interval (0.74 s, which includes process start-up). Treat quick's wall energy as a smoke-test figure; the tier is unranked.
