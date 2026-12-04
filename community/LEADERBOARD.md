# Community Hardware Leaderboard

Generated automatically by `scripts/build_board.py` from SHA-256-sealed
`community/evidence/*.json` files. Every row passed `scripts/check_evidence.py`.
Ranked levels are gated and reproduced. Counts show independent results (one for a singleton).

## Pipeline Benchmarks (`sarek-3.10.0-germline`)

| Tier | Machine | Backend | RAM | Profile | Wall (s) | Peak RSS | Energy | Gate | Class level | Seal |
|---|---|---|---:|---|---:|---:|---:|---|---|---|
| `quick-synthetic-v1` | Apple M4 Pro | `metal` | 24 GiB | `apple-metal-compact` | 0.13 | 0.21 GB | — | 41/41 PASS | smoke test, unranked | `fd147c2261` |
| `quick-synthetic-v1` | Apple M5 Ultra | `metal` | 512 GiB | `apple-metal-ultra` | 0.16 | 0.94 GB | — | 41/41 PASS | smoke test, unranked | `4e48eb61ea` |
| `quick-synthetic-v1` | NVIDIA GB10 | `cuda` | 121 GiB | `nvidia-spark-gb10` | 0.41 | 0.53 GB | 0.009 Wh (84 W, wall-meter) | 41/41 PASS | smoke test, unranked | `7f6274c9dd` |
| `tier0-wes-20261008-r1` | Apple M5 Ultra | `metal` | 512 GiB | `apple-metal-ultra` | 35.30 | 24.70 GB | 0.139 Wh (14 W, soc-telemetry) | 41/41 PASS | gated (n=1) | `b6053b6ce0` |
| `tier0-wes-20261008-r1` | Apple M4 Pro | `metal` | 24 GiB | `apple-metal-compact` | 49.78 | 7.00 GB | — | 41/41 PASS | gated (n=1) | `69bb625f80` |
| `tier0-wes-20261008-r1` | NVIDIA GB10 | `cuda` | 121 GiB | `nvidia-spark-gb10` | 81.41 | 23.30 GB | 1.660 Wh (73 W, wall-meter) | 41/41 PASS | gated (n=1) | `c120344a1c` |
| `tier1-wes-20261008-r1` | NVIDIA GB10 | `cuda` | 121 GiB | `nvidia-spark-gb10` | 328.33 | 70.72 GB | 13.730 Wh (151 W, wall-meter) | 41/41 PASS | gated (n=1) | `842458eed3` |
| `wgs30-x86-r1` | Apple M5 Ultra | `metal` | 512 GiB | `apple-metal-ultra` | 1602.93 | 159.08 GB | 129.200 Wh (290 W, wall-meter) | 41/41 PASS | gated (n=1) | `3a40fd05a0` |

## Hardware Probes

| CPU | GPU | Backend | RAM | OS | Profile | Zero-Copy GPU | Seal |
|---|---|---|---:|---|---|---:|---|
| Cortex-X925 | NVIDIA GB10 | `cuda` | 121 GiB | Ubuntu 24.04.5 LTS | `nvidia-spark-gb10` | 156.9 GiB/s | `dcf5cbd7ff` |
| Apple M5 Ultra | Apple M5 Ultra | `metal` | 512 GiB | macOS 27.2 (26B123) | `apple-metal-ultra` | 603.4 GiB/s | `def33f25d3` |
| Apple M4 Pro | Apple M4 Pro | `metal` | 24 GiB | macOS 27.3 (26C5047e) | `apple-metal-compact` | 145.4 GiB/s | `96aa8963bb` |
