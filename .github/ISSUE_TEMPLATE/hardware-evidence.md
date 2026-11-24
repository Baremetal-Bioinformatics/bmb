---
name: Hardware profile or benchmark evidence
about: Share a `nomics doctor` probe, tuned hardware profile, or verified benchmark run
title: "[hardware] <chip / GPU> (<RAM> GiB) — <workload>"
labels: ["hardware-evidence"]
---

### Hardware & Build
- **Machine / Chip:** (e.g. Apple M4 Pro 24 GiB, M5 Max Mac Studio 128 GiB, DGX Spark GB10, AMD Strix Halo)
- **OS & Backend:** (e.g. macOS 15.x `--features metal`, Ubuntu 24.04 `--features cuda` / `hip` / CPU)
- **nomics commit:** (from `nomics doctor`)

### `nomics doctor` Output
Paste the output of `target/release/nomics doctor` (or attach the sealed `--json` file):

```text

```

### Optional: Verified Run (`verify.json` or manifest gate)
- **Workload:** (`tier0`, `exome`, `wgs20`, `wgs30`, or custom slice)
- **Gate verdict:** (`PASS` / artifact counts)
- **Wall time & peak RSS:**
- **Energy (optional):** (`powermetrics` / `nvidia-smi` / `rocm-smi` Wh)
- **Notes / suggested profile tweaks:**

> **Note:** GitHub issues are public. Never attach patient data, private workflows, or credentials.
