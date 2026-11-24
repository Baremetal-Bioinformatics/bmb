# Verified Community Hardware Leaderboard

Generated automatically by `scripts/build_board.py` from SHA-256-sealed
`community/evidence/*.json` files. Every row passed `scripts/check_evidence.py`.

## Pipeline Benchmarks (`nomics-evidence/1`)

| Tier | Machine | Backend | RAM | Profile | Wall (s) | Peak RSS | Energy | Gate | Seal |
|---|---|---|---:|---|---:|---:|---:|---|---|
| `quick-synthetic-v1` | Apple M4 Pro | `metal` | 24 GiB | `apple-metal-compact` | 0.13 | 0.21 GB | — | 41/41 PASS | `2690c6988c` |
| `tier0-wes-20261008-r1` | Apple M4 Pro | `metal` | 24 GiB | `apple-metal-compact` | 49.78 | 7.00 GB | — | 41/41 PASS | `cefabaf1a9` |

## Hardware Probes (`nomics-doctor/1`)

| CPU | GPU | Backend | RAM | OS | Profile | Zero-Copy GPU | Seal |
|---|---|---|---:|---|---|---:|---|
| Apple M4 Pro | Apple M4 Pro | `metal` | 24 GiB | macOS 27.3 (26C5047e) | `apple-metal-compact` | 145.4 GiB/s | `7a8ccf9c7f` |
