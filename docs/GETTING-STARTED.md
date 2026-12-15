# Getting started

This guide takes you from installation to your first germline VCF. The build takes a
few minutes and the smoke test takes seconds. The reference download (12 GB) and the first
run, which also builds an index cache, take longer.

1. [Install or build `bmb`](#1-build-bmb)
2. [Check the machine](#2-check-the-machine) with `bmb doctor`
3. [Run the smoke test](#3-run-the-smoke-test) with `bmb bench --tier quick`
4. [Get the reference](#4-get-the-reference)
5. [Call variants on your sample](#5-call-variants-on-your-sample)
6. [Check the result against sarek](#6-check-the-result-against-sarek)

Then: [other pipelines](#other-pipelines), [native DeepVariant](#native-deepvariant-track-2),
[troubleshooting](#troubleshooting) and [getting help](#getting-help).

## 1. Build `bmb`

For Linux x86-64, Linux arm64 and Apple Silicon, you can [install a v0.1.0 archive](RELEASE-0.1.md)
and put the executable on your PATH. Then continue with [the machine check](#2-check-the-machine).
The Linux downloads are CPU-only. Build from source for CUDA or HIP.

To build from source, you need Rust ([rustup](https://rustup.rs)). The repository pins its toolchain in
`rust-toolchain.toml`, and rustup installs that version on the first build. A GPU
build also needs your platform's GPU toolkit:

| Machine | Build flag | Status | Also needs |
|---|---|---|---|
| Any x86-64 or arm64 machine | none | Exact | nothing else |
| NVIDIA DGX Spark | `--features cuda` | Exact, primary platform | CUDA toolkit with `nvcc` |
| Apple Silicon Mac | `--features metal` | Experimental | macOS 15 or later, Xcode with the Metal toolchain |
| AMD RDNA GPU | `--features hip` | Experimental, gated on exomes | ROCm with `hipcc`; see [HIP.md](HIP.md) |
| NVIDIA discrete GPU, 24 GiB+ VRAM | `--features cuda` | Experimental, native DeepVariant only | CUDA toolkit; build with `BMB_CUDA_ARCH` set to your card (e.g. `sm_89`) |

```bash
git clone https://github.com/Baremetal-Bioinformatics/bmb
cd bmb
cargo build --release -p bmb                     # CPU only
cargo build --release -p bmb --features cuda     # NVIDIA
cargo build --release -p bmb --features metal    # Apple Silicon
cargo build --release -p bmb --features hip      # AMD
```

Run one of the build lines. The binary is `target/release/bmb`. The examples below call it
`bmb`, so put it on your `PATH`:

```bash
export PATH="$PWD/target/release:$PATH"
```

## 2. Check the machine

```bash
bmb doctor
```

`doctor` probes the CPU, GPU and memory, and runs the self-checks that exactness
depends on. It then recommends a hardware profile and says which workloads fit. On a
24 GiB M4 Pro with a CPU-only build, the output ends like this:

```text
Recommended Profile: cpu-workstation [verified]
  Title:    Portable CPU (x86-64 / arm64, no GPU)
  Env:      BMB_GPU_EXTEND=0 BMB_GPU_RESCUE=0
  Flags:    --dense-sa-interval 0

Workload Fit
  [OK]    quick   Synthetic mini-gate (<15 s)
  [OK]    tier0   Chr20 exome slice (~12.5 s on M4 Pro CPU, 41/41 PASS)
  [FITS]  exome   Full HG002 exome (11m33s on M4 Max CPU, 18/18 PASS)
  [FITS]  wgs20   Full 30x chr20 slice (41/41 PASS)
  [FITS]  wgs30   Full 30x WGS (2h49m on M4 Max CPU; 4h46m on x86-64 CPU; 64+ GiB recommended)
```

`[OK]` means the workload is recommended on this machine. `[FITS]` means it can run but
may be slow or need the compact settings in [RUNNING.md](RUNNING.md#apple-silicon-metal).
If you built with a GPU feature and `doctor` reports `GPU: none active`, see
[troubleshooting](#troubleshooting). `bmb doctor --list-profiles` shows every built-in
profile. Run `bmb selftest` too after changing machines or toolchains. It checks for
a known compiler miscompilation and that the GPU reads host memory in place.

## 3. Run the smoke test

```bash
bmb bench --tier quick
```

This needs no downloads. It generates a 32 KiB synthetic mini-genome, runs all five
germline stages (prep, align, markdup, BQSR, HaplotypeCaller), and checks all 41
artifacts against committed reference digests:

```text
bmb bench: PASS — 41/41 artifacts identical; 14 VCF records
  Profile:  cpu-workstation [verified]
  Tier:     quick-synthetic-v1
  Time:     0.85 s  (peak RSS 0.11 GB)
```

`PASS` means all five stages reproduced the committed digests on the synthetic genome.
It is a smoke test, not proof on real data; step 6 checks real reads. If you see anything
other than `PASS`, stop here and [open an issue](#getting-help) with the output.

## 4. Get the reference

The germline pipeline uses the iGenomes `GATK.GRCh38` bundle, which is the reference
sarek uses. Fetch the 15 files listed in [the GRCh38 manifest](../reference/fetch-grch38.tsv)
(12.4 GB) with `curl` available on your PATH.

```bash
bmb fetch reference --dest /path/to/GATK.GRCh38
```

The command checks byte counts and MD5s as it goes. Rerun it to resume an interrupted
download. Add `--plan` to see the files and remaining bytes before downloading, or
`--reuse /path/to/existing/GATK.GRCh38` to use files from a copy you already have.
The destination defaults to `./GATK.GRCh38`.

If you use the AWS CLI, run this from a checkout with the same manifest. No AWS
account is needed. The BWA index for `bmb` omits the `.alt` sidecar from the bucket.
If an earlier sync included that sidecar, pass the old directory to `--reuse` and
choose a fresh destination.

```bash
includes=()
while IFS=$'\t' read -r path _; do
  [[ -z "$path" || "$path" == \#* ]] || includes+=(--include "$path")
done < reference/fetch-grch38.tsv
aws s3 sync --no-sign-request \
  s3://ngi-igenomes/igenomes/Homo_sapiens/GATK/GRCh38/ /path/to/GATK.GRCh38/ \
  --exclude '*' "${includes[@]}"
```

The somatic pipeline also needs the gnomAD and panel-of-normals resources; see
[pipelines/somatic.md](pipelines/somatic.md). Other GRCh38 builds and other genomes are
not supported.

You also need a targets BED, the file sarek gets as `--intervals`:

- **Whole genome:** `/path/to/GATK.GRCh38/Annotation/intervals/wgs_calling_regions_noseconds.hg38.bed`
- **Exome:** your capture kit's target BED. The published exome results use
  Agilent SureSelect v7:
  `aws s3 cp --no-sign-request s3://ngi-igenomes/test-data/sarek/Agilent_v7.bed .`

No data to hand? Use the public HG002 exome from ENA,
[SRR14724482](https://www.ebi.ac.uk/ena/browser/view/SRR14724482) (md5s in
[REPRODUCE.md](../REPRODUCE.md#1-inputs)), with `Agilent_v7.bed`. Its VCF has 42,358
records.

## 5. Call variants on your sample

```bash
bmb germline --profile auto \
  --fastq1 sample_R1.fastq.gz --fastq2 sample_R2.fastq.gz \
  --reference /path/to/GATK.GRCh38 \
  --targets /path/to/targets.bed \
  --sample PATIENT1_S1 --prefix S1 \
  --outdir out/
```

The VCF is `out/S1.haplotypecaller.vcf.gz`, and the wall time of each stage is in
`out/stages.tsv`.

- `--profile auto` applies the profile `doctor` picked. Explicit flags and environment
  variables still win.
- `--sample` is the VCF sample name and read-group `SM`, the same value as sarek's
  `<patient>_<sample>`. `--prefix` is the file prefix and library name (sarek's
  samplesheet `sample`). Both are required.
- For several lanes, repeat `--fastq1`/`--fastq2` once per lane, in samplesheet order,
  and name them with `--lane`.
- With most GPU profiles, the first run builds a dense suffix-array cache under
  `--outdir`. Pass `--dense-sa-cache /path/to/sa2.GRCh38.nsa` to build it once and reuse
  it across runs.

By default, `bmb germline` runs the fused path: FASTQ in, VCF out, and no intermediate
BAM or CRAM files. The VCF records are identical to sarek's. Add `--alignments cram`
(or `bam`) to keep alignments, `--emit-gvcf` for a GVCF, and `--reports` for sarek's
QC reports. [pipelines/germline.md](pipelines/germline.md) covers inputs, outputs and
every mode. [RUNNING.md](RUNNING.md) covers tuning and smaller machines.

How long it takes depends on the machine. A 30× genome took 51 min 43 s on a DGX Spark
and 25 min 34 s on a Mac Studio M5 Ultra (experimental Metal), one clean run each. Peak
memory was 77 GB on the Spark and 169 GB on the M5 Ultra, whose profile trades memory for
speed. A 24 GiB Mac has run the chr20 exome slice and the 30× chr20 slice end to end
with the `apple-metal-compact` profile. A full exome from FASTQ has not been measured
there. All measurements are in [RESULTS.md](../RESULTS.md).

## 6. Check the result against sarek

You don't have to trust our tables. `bmb verify` runs pinned nf-core/sarek 3.10.0 and
`bmb` side by side on a slice of your own reads. It compares every artifact and writes
a sealed `verify.json`. It needs Linux, Docker and about 20 GB of free disk:

```bash
bmb verify fetch      # once, with network
bmb verify --fastq1 R1.fastq.gz --fastq2 R2.fastq.gz \
  --reference /path/to/GATK.GRCh38 --targets targets.bed --outdir verify-out/
```

For a whole genome, replace `--targets` with `--wgs`. It takes one lane of reads. It
exits 0 on PASS, 1 on FAIL (and shows the first record that differs), and 2 when no
real comparison was possible. On a Mac, or anywhere without Docker,
`bmb verify --against <manifest>` checks a run of the published samples against
committed digests instead. See [VERIFY.md](VERIFY.md) and
[REPRODUCE.md](../REPRODUCE.md).

## Other pipelines

The same binary runs four more pipelines. Each guide covers its inputs, references,
commands, outputs and limits:

| Pipeline | Command | Reproduces | Status | Guide |
|---|---|---|---|---|
| Germline variant calling | `bmb germline` | nf-core/sarek 3.10.0 | Exact (Track 1); GIAB-gated, not exact (Track 2) | [pipelines/germline.md](pipelines/germline.md) |
| Bulk RNA-seq | `bmb rnaseq` | nf-core/rnaseq 3.27.0 (`star_salmon`) | Gated, with documented residuals | [pipelines/rnaseq.md](pipelines/rnaseq.md) |
| Somatic tumour-normal | `bmb somatic` | nf-core/sarek 3.10.0 Mutect2 chain | BAM chain exact on two pairs; FASTQ pair mode experimental | [pipelines/somatic.md](pipelines/somatic.md) |
| Single-cell RNA-seq | `bmb scrnaseq` | nf-core/scrnaseq 4.2.0 (STARsolo) | Exact on one dataset (PBMC 1k v3) | [pipelines/scrnaseq.md](pipelines/scrnaseq.md) |
| RNA variant calling | `bmb rnavar` | STAR 2.7.11b + GATK 4.6.2.0 | Gated against a hand-run GATK chain; stock nf-core/rnavar run outstanding | [pipelines/rnavar.md](pipelines/rnavar.md) |

Germline Track 1 is exact on the DGX Spark and on CPU; Metal and HIP are experimental,
and HIP is gated on exomes. The other four pipelines are gated on the DGX Spark only.
[STATUS.md](STATUS.md) shows exactly what is gated where.

## Native DeepVariant (Track 2)

`bmb germline --caller deepvariant` is a second, faster germline mode: a GPU aligner and
a native implementation of DeepVariant 1.10.0. It is **not** record-identical to sarek.
Instead it is held to GIAB truth benchmarks and to bit-identical repeat runs (see
[ADR-0001](adr/0001-two-gate-native-pipelines.md)). It needs a CUDA or Metal build and
Google's DeepVariant 1.10.0 WGS weights, which you export once:

```bash
# Needs Python 3.9+, numpy, h5py and tensorflow. Checks each file's SHA-256.
python3 scripts/export_dv110_models.py --download --outdir ~/.cache/bmb/models/dv110

bmb germline --caller deepvariant \
  --fastq1 sample_R1.fastq.gz --fastq2 sample_R2.fastq.gz \
  --reference /path/to/GATK.GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta \
  --sample PATIENT1_S1 --prefix S1 --outdir out-dv/
```

The first run builds a 15.8 GiB minimizer index and caches it under `~/.cache/bmb/index/`.
Later runs reuse it. Details are in [pipelines/germline.md](pipelines/germline.md#native-deepvariant-track-2).

## Troubleshooting

| Symptom | Fix |
|---|---|
| Metal build fails: Metal toolchain missing | `xcodebuild -downloadComponent MetalToolchain`, then rebuild |
| CUDA build can't find `nvcc` | Set `BMB_NVCC=/path/to/nvcc`. The default is `/usr/local/cuda/bin/nvcc` |
| CUDA kernels fail to load on a non-Spark GPU | Set `BMB_CUDA_ARCH` to your card's architecture (default `sm_121`, the GB10) and rebuild |
| `doctor` says `This binary was built without Metal` (or CUDA, HIP) | Rebuild with the matching `--features` flag |
| A run runs out of memory | Use `--profile auto` (or `apple-metal-compact` on a small Mac). It also accepts `--spill-prep` and `--dense-sa-interval 0`. See [RUNNING.md](RUNNING.md#apple-silicon-metal) |
| `selftest` reports a miscompiled sum | You are on a toolchain with a known SVE bug. Build with the pinned toolchain from `rust-toolchain.toml` |
| `bench` or `verify` reports FAIL | Don't trust that build's output. Open an issue with the full report |

## Getting help

- Questions, bugs and hardware reports go in
  [GitHub issues](https://github.com/Baremetal-Bioinformatics/bmb/issues). Include the
  output of `bmb doctor` and the command you ran.
- Ran the smoke test on hardware we haven't listed? Write the sealed evidence with
  `bmb bench --tier quick --out evidence.json` and submit it as described in
  [community/README.md](../community/README.md).
- GitHub issues are public. Never post patient data, private workflows, credentials or
  proprietary files.

`bmb` is research software. It is not clinically validated.
