# Community Hardware Profiles & Verified Evidence

`nomics` treats hardware configurations and benchmark claims the same way it treats pipeline
outputs: **declarative, reproducible, and gated by exactness.**

No unverified timing ever enters the hardware board. Every submitted result carries a
tamper-evident SHA-256 seal (`report_sha256`, produced by `nomics` itself) linking the exact
hardware probe, binary commit, active profile knobs, and a `PASS` gate verdict.

## What lives here

| Path | Format | Purpose |
|---|---|---|
| `crates/nomics/profiles/*.tsv` | `nomics-profile/1` | Built-in hardware tuning profiles selected automatically by `nomics doctor`, `nomics run --profile auto`, and `nomics bench` |
| `crates/nomics/descriptors/*.tsv` | `nomics-descriptor/1` | Pinned reference pipeline definitions used by `nomics verify` and `nomics bench` |
| `reference/quick-synthetic-v1.digest.tsv` | Digest manifest | Canonical 41-artifact gate for the zero-download `nomics bench --tier quick` synthetic mini-genome |
| `community/evidence/*.json` | `nomics-doctor/1`, `nomics-verify/1`, `nomics-evidence/1` | Sealed community hardware probes, verification reports, and timed benchmark evidence |
| `community/benchmarks.json` & `community/LEADERBOARD.md` | Generated board | Auto-generated from verified `community/evidence/*.json` files via `scripts/build_board.py` |
| `scripts/check_evidence.py` | Validator | Verifies SHA-256 seals, schema compliance, and `PASS` verdicts in CI and locally |

## Quick start (zero external downloads, < 30 seconds)

```bash
# Apple Silicon (Metal):
cargo build --release -p nomics --features metal

# NVIDIA CUDA (DGX Spark / Linux):
cargo build --release -p nomics --features cuda

# AMD ROCm / HIP (RDNA wave32):
cargo build --release -p nomics --features hip
```

### 1. Probe your machine & inspect the recommended profile
```bash
target/release/nomics doctor
target/release/nomics doctor --list-profiles
```

### 2. Run the zero-download end-to-end pipeline benchmark & exactness gate
```bash
target/release/nomics bench --tier quick --out community/evidence/my-machine-quick.json
```
This generates a deterministic 32 KiB mini-genome + BWA index + 3,200 paired reads on the
fly, runs the full `nomics run` pipeline (prep → BWA-MEM → MarkDuplicates → BQSR →
HaplotypeCaller), gates all **41/41 stage artifacts** (including all 14 planted SNPs & indels),
and writes a SHA-256-sealed `nomics-evidence/1` report.

### 3. Run real datasets with auto-selected hardware profiles
```bash
target/release/nomics run --profile auto \
  --fastq1 R1.fastq.gz --fastq2 R2.fastq.gz \
  --reference /path/to/GATK.GRCh38 --targets targets.bed \
  --sample SAMPLE --prefix SAMPLE --outdir out/
```
Or benchmark any committed tier manifest (`tier0`, `wgs20`, `wgs30`) natively on macOS or Linux
with no Docker required:
```bash
target/release/nomics bench --tier manifest \
  --manifest reference/tier0-wes-20261008-r1.digest.tsv \
  --fastq1 tier0_1.fastq.gz --fastq2 tier0_2.fastq.gz \
  --reference /path/to/GATK.GRCh38 --targets Agilent_v7.bed \
  --out community/evidence/my-machine-tier0.json
```

### 4. Validate seals and rebuild the leaderboard before opening a PR
```bash
python3 scripts/check_evidence.py community/evidence/*.json
python3 scripts/build_board.py
```
