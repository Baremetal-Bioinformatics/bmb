# nomics

[![ci](https://github.com/Baremetal-Bioinformatics/nomics/actions/workflows/ci.yml/badge.svg)](https://github.com/Baremetal-Bioinformatics/nomics/actions/workflows/ci.yml)

**Exact genomics, straight on the metal.**

nomics runs the nf-core/sarek 3.10.0 germline pipeline, FASTQ to VCF, as one Rust process on
a desktop unified-memory machine, and gets the same records as sarek at every stage. A 30×
human genome takes an hour on an NVIDIA DGX Spark, where sarek takes eleven and a half. No
Nextflow, no JVM, no containers, and no external bioinformatics or compression libraries.

| HG002, FASTQ → VCF | sarek 3.10.0 | nomics | Same records as sarek? |
|---|---:|---:|---|
| 30× genome, DGX Spark (CUDA) | 11 h 24 min | **1 h 00 min** | 41/41 artifacts, all 4,773,797 VCF records |
| Exome, DGX Spark (CUDA) | 1 h 08 min | **4 min 58 s** | 18/18 artifacts |
| 30× genome, Apple M5 Ultra (Metal) | | **26 min 47 s** | 41/41 artifacts, all 4,773,797 VCF records |
| 30× genome, Apple M4 Max (Metal) | | **1 h 17 min** | 41/41 artifacts |

Great science. Less machinery. Measurements, dates and the other platforms are in
[RESULTS.md](RESULTS.md).

## Quick start

You need Rust ([rustup](https://rustup.rs) picks up the pinned toolchain) and, for a GPU
build, your platform's GPU toolkit.

```bash
git clone https://github.com/Baremetal-Bioinformatics/nomics
cd nomics
cargo build --release -p nomics --features cuda   # or metal, hip, or no flag for CPU only
target/release/nomics doctor
target/release/nomics bench --tier quick
```

| Hardware | Build flag | Also needs |
|---|---|---|
| NVIDIA DGX Spark, CUDA (primary) | `--features cuda` | CUDA toolkit (`nvcc`); builds for `sm_121`, override with `NOMICS_CUDA_ARCH` |
| Apple Silicon, Metal (experimental) | `--features metal` | macOS 15+ with Xcode's Metal toolchain |
| AMD RDNA, HIP/ROCm (experimental) | `--features hip` | ROCm with `hipcc`; see [docs/HIP.md](docs/HIP.md) |
| Any x86-64 or arm64 CPU | none | nothing else |

`nomics doctor` probes your CPU, GPU and memory and picks a hardware profile.
`nomics bench --tier quick` is a smoke test: in under 20 seconds, with nothing to download,
it runs a synthetic mini-genome through the whole pipeline and checks all 41 artifacts
against their reference digests. It tells you the build works; it is not a benchmark.

### Run a sample

```bash
target/release/nomics run --profile auto \
  --fastq1 sample_R1.fastq.gz --fastq2 sample_R2.fastq.gz \
  --reference /path/to/GATK.GRCh38 \
  --targets wgs_calling_regions_noseconds.hg38.bed \
  --sample S1 --prefix S1 --outdir out/
```

`--reference` is a directory laid out like iGenomes `GATK.GRCh38`, and `--targets` is the
BED that sarek gets as `--intervals`. `--profile auto` applies the profile `doctor` chose.
GVCF, CRAM and QC-report output, manual tuning, and running on smaller Macs are covered in
[docs/RUNNING.md](docs/RUNNING.md). `nomics run --help` lists every option.

## Check it on your own reads

Don't trust our tables. `nomics verify` runs pinned sarek 3.10.0 and nomics side by side on
a slice of your FASTQs and reports whether every artifact is identical, in a SHA-256-sealed
`verify.json`. It needs Linux, Docker and the iGenomes `GATK.GRCh38` directory.

```bash
target/release/nomics verify fetch
target/release/nomics verify --fastq1 R1.fastq.gz --fastq2 R2.fastq.gz \
  --reference /path/to/GATK.GRCh38 --targets targets.bed --outdir verify-out/
```

It exits 0 on PASS, 1 on FAIL (showing the first differing record) and 2 when no real
comparison was possible. Details: [docs/VERIFY.md](docs/VERIFY.md).

## What it covers

Single-sample germline (VCF, GVCF, BAM or CRAM output) is exact on every test tier up to a
30× genome, on eleven datasets from seven individuals across three exome kits and four
instruments. Exome joint genotyping, multi-lane input and sarek's default QC reports are
exact too. Tumour-normal (Mutect2), Apple Silicon, AMD GPUs and RNA-seq counting are
experimental. The match is to sarek on arm64 or in GATK's Java mode; sarek's default x86
build (Intel GKL) calls about 2% of 30× sites differently from both.

nomics is research software. It is not clinically validated, and matching sarek is a claim
of equivalence, not of accuracy. The full status table and what is not supported:
[docs/STATUS.md](docs/STATUS.md).

## How exactness is earned

The reference tools' source code is the spec, bugs included. Every stage boundary (trimmed
reads, aligned chunks, duplicate marks, recalibration table, recalibrated BAM, VCF) has a
written gate, and every GPU kernel has a CPU twin that must agree with it bit for bit.

| Read more | |
|---|---|
| [docs/OVERVIEW.md](docs/OVERVIEW.md) | Why exact reproduction matters, in brief, and a map of the repository |
| [docs/METHODOLOGY.md](docs/METHODOLOGY.md) | How the promise is defined, checked and kept |
| [docs/GATES.md](docs/GATES.md) | The comparison and every normalization, per artifact |
| [docs/REFERENCE-VARIABILITY.md](docs/REFERENCE-VARIABILITY.md) | Where sarek itself is not reproducible |
| [docs/LEARNINGS.md](docs/LEARNINGS.md) | Bugs and quirks that gating everything turned up |
| [RESULTS.md](RESULTS.md) · [REPRODUCE.md](REPRODUCE.md) | Measurements and how to rerun them |

## Share your hardware's results

Got an M-series Mac, a DGX Spark or an AMD RDNA box? Run `nomics doctor` and
`nomics bench --tier quick`, then submit the sealed evidence JSON as described in
[community/README.md](community/README.md). GitHub issues are public: never post patient
data, private workflows or credentials.

## License

GPL-3.0-only (see [LICENSE](LICENSE)). nomics contains no code copied from BWA, GATK or
htslib, but nomics-align reproduces BWA's algorithms closely enough that we license it, and
the whole project, under BWA's license. Third-party notices: [THIRD_PARTY.md](THIRD_PARTY.md).

nomics is not affiliated with nf-core, the Broad Institute or NVIDIA.
