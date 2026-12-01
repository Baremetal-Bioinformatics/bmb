# Community Hardware Leaderboard

Generated automatically by `scripts/build_board.py` from SHA-256-sealed
`community/evidence/*.json` files. Every row passed `scripts/check_evidence.py`.

## Pipeline Benchmarks (`sarek-3.10.0-germline`)

| Tier | Machine | Backend | RAM | Profile | Wall (s) | Peak RSS | Energy | Gate | Seal |
|---|---|---|---:|---|---:|---:|---:|---|---|
| `quick-synthetic-v1` | Apple M4 Pro | `metal` | 24 GiB | `apple-metal-compact` | 0.13 | 0.21 GB | — | smoke test, unranked | `fd147c2261` |
| `quick-synthetic-v1` | NVIDIA GB10 | `cuda` | 121 GiB | `nvidia-spark-gb10` | 0.34 | 0.51 GB | 0.001 Wh (8 W, gpu-only) | smoke test, unranked | `2103cc1b22` |
| `tier0-wes-20261008-r1` | Apple M4 Pro | `metal` | 24 GiB | `apple-metal-compact` | 49.78 | 7.00 GB | — | 41/41 PASS | `69bb625f80` |
| `tier0-wes-20261008-r1` | NVIDIA GB10 | `cuda` | 121 GiB | `nvidia-spark-gb10` | 102.65 | 23.53 GB | 0.328 Wh (12 W, gpu-only) | 41/41 PASS | `3faa9bc8b3` |
| `tier1-wes-20261008-r1` | NVIDIA GB10 | `cuda` | 121 GiB | `nvidia-spark-gb10` | 431.71 | 70.75 GB | 3.888 Wh (32 W, gpu-only) | 41/41 PASS | `694def3cf6` |

## Hardware Probes

| CPU | GPU | Backend | RAM | OS | Profile | Zero-Copy GPU | Seal |
|---|---|---|---:|---|---|---:|---|
| Cortex-X925 | NVIDIA GB10 | `cuda` | 121 GiB | Ubuntu 24.04.5 LTS | `nvidia-spark-gb10` | 156.9 GiB/s | `dcf5cbd7ff` |
| Apple M4 Pro | Apple M4 Pro | `metal` | 24 GiB | macOS 27.3 (26C5047e) | `apple-metal-compact` | 145.4 GiB/s | `96aa8963bb` |
