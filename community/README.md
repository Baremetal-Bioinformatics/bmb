# Community Hardware Profiles & Gated Evidence

`nomics` treats hardware configurations and benchmark claims the same way it treats pipeline
outputs: **declarative, reproducible, and gated by exactness.**

Benchmark rows report a `PASS` exactness gate and self-reported timings. The
`report_sha256` seal is the SHA-256 of the canonical JSON rendering with that
field set to the empty string. The seal is tamper-evident, not proof of execution.

## What lives here

| Path | Format | Purpose |
|---|---|---|
| `crates/nomics/profiles/*.tsv` | `nomics-profile/1` | Built-in hardware tuning profiles selected automatically by `nomics doctor`, `nomics run --profile auto`, and `nomics bench` |
| `crates/nomics/descriptors/*.tsv` | `nomics-descriptor/1` | Pinned reference pipeline definitions used by `nomics verify` and `nomics bench` |
| `reference/quick-synthetic-v1.digest.tsv` | Digest manifest | Canonical 41-artifact gate for the zero-download `nomics bench --tier quick` synthetic mini-genome |
| `community/evidence/*.json` | `nomics-doctor/2`, `nomics-evidence/2` | Sealed community hardware probes and timed benchmark evidence |
| `community/benchmarks.json` & `community/LEADERBOARD.md` | Generated board | Built from accepted v2 records via `scripts/build_board.py`, with benchmarks and hardware classes under `pipelines` |
| `community/provenance.json` | Maintained JSON object | Introducing PR author and optional maintainer re-run attestation by benchmark filename |
| `scripts/check_evidence.py` | Validator | Verifies SHA-256 seals, schema compliance, and `PASS` verdicts in CI and locally |
| `scripts/migrate_evidence.py` | Migration | Upgrades sealed v1 bench and doctor records to v2 in place and recalculates the seal |

## Evidence identity

| Field | Meaning |
|---|---|
| `pipeline` | Descriptor ID, currently `sarek-3.10.0-germline` |
| `descriptor_sha256` | SHA-256 of the embedded pipeline descriptor |
| `reference_identity` | SHA-256 of the golden output digest manifest, or `null` for a hardware probe |
| `tier` | Benchmark manifest stem, or `null` for a hardware probe |
| `hardware_class` | `chip_model` (GPU model if present, otherwise CPU model), `memory_tier_gib` (probed whole GiB), and `backend` (`metal`, `cuda`, `hip`, or `none`) |
| `profile.id`, `profile.sha256` | Selected profile ID and SHA-256 of its TSV |
| `energy_source_class` | `wall-meter`, `soc-telemetry`, `package-telemetry`, `gpu-only`, or `null` without a measurement |
| `machine_fingerprint` | Salted SHA-256 of a random per-install ID stored in `~/.config/nomics/machine-id`, or `unavailable` when it can be neither read nor created |

The fingerprint reads no hardware identifier: it hashes 32 random bytes that
nomics writes once per install, so it cannot be linked to a serial number or
platform UUID. Evidence carries only the hash. Like every field it is
self-reported. The board requires v2 records. To upgrade an archived bench or doctor record, run
`python3 scripts/migrate_evidence.py <file.json> [...]`. The migration retains
the original measurements and artifact digests and uses `migrated-from-v1` for
unknown fingerprints or hashes.

## Energy measurements

Compare energy only within the same `energy_source_class`. Use `wall-meter` as
the headline class for energy consumption measured at the wall.

| Class | Measurement |
|---|---|
| `wall-meter` | External meter reading supplied with `--wall-meter-wh` for the timed run |
| `soc-telemetry` | macOS `powermetrics` SoC telemetry |
| `package-telemetry` | Linux CPU package RAPL, optionally combined with GPU telemetry. The `+rapl` source and per-sensor fields identify the combined reading. Coverage is limited to the listed sensors. |
| `gpu-only` | Linux NVIDIA `nvidia-smi` or AMD GPU `hwmon` power telemetry |

Use `--energy` to sample telemetry. On macOS, run `sudo -v` from the same
terminal first to authorize `powermetrics` sampling. Choose a run long enough
to collect samples.

To record a wall-meter reading, pass the measured Watt-hours with
`--wall-meter-wh` and optionally describe the measurement with `--wall-meter-note`.
Nomics marks the main energy block with `"attached": "user"` and derives average
watts from the benchmark's `wall_s`. When `--energy` also collects telemetry,
the report stores it separately under `metrics.energy.telemetry` with its own
source and class.

## Gated and reproduced results

A **gated** benchmark has a valid seal and every output passes its reference gate.
The board groups these records by pipeline, descriptor hash, reference manifest
hash, tier, and hardware class. Quick runs remain **smoke test, unranked**.
Hardware probes have no benchmark level.

CI or a maintainer records the GitHub login of the PR author who added each
benchmark to the public evidence repository. The builder reads this local
sidecar offline. Omit a filename when its author is unknown. For example:

```json
{
  "original.json": {"account": "submitter"},
  "repeat.json": {"account": "maintainer", "rerun_of": "original.json"}
}
```

Setting `rerun_of` attests that a maintainer repeated that specific benchmark on
maintainer-owned hardware. The board labels it `maintainer-rerun`. Both records
need known authors and distinct seals. For all other pairs, both GitHub logins
(case-insensitive) and both known machine fingerprints must differ.
`unavailable` and `migrated-from-v1` are unknown fingerprints.

**Reproduced (n=k)** requires at least two pairwise-independent results. Class
`n` is the largest such set, with a baseline of one. Every member, including
unattributed or repeated runs, participates in the following agreement checks:

- All named artifact output digests must match across the entire group.
- Each wall time must fall within ±15% of the group median, inclusive. Wall
  spread gives the minimum and maximum seconds. For even counts, the median
  averages the middle two readings.
- Each measured energy in Wh must fall within ±20% of its own source-class
  median, inclusive. The energy count is the number of readings. A singleton
  supplies a measurement only. Missing energy contributes no reading.

Any disagreement keeps the entire class gated. The board lists the affected
files and metrics. When digest sets differ, it flags every member because the
comparison alone cannot establish which output is correct.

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
and writes a SHA-256-sealed `nomics-evidence/2` report.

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
