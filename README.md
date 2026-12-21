# bmb

[![ci](https://github.com/Baremetal-Bioinformatics/bmb/actions/workflows/ci.yml/badge.svg)](https://github.com/Baremetal-Bioinformatics/bmb/actions/workflows/ci.yml)

**Exact genomics, straight on the metal.**

`bmb` (Baremetal Bioinformatics) rebuilds trusted reference genomics pipelines—germline variant calling, bulk RNA-seq, somatic tumour-normal, single-cell RNA-seq, and RNA variant calling—from scratch as one Rust binary for desktop unified-memory machines. No Nextflow, no JVM, no containers, and no external bioinformatics or compression libraries.

## Products (one CLI)

| Product | Command | Reference target | Headline result | Status |
|---|---|---|---|---|
| **Germline Variant Calling (exact)** | `bmb germline` *(alias: `run`)* | `nf-core/sarek 3.10.0` (arm64 / Java PairHMM) | **51 min 43 s** fused 30× WGS on DGX Spark (**13.2×** vs 11 h 24 min sarek); **25 min 34 s** fused on Mac Studio M5 Ultra | **Exact** (41/41, 11 datasets, 14 synthetic edge cases) |
| **Germline DeepVariant (native)** | `bmb germline --caller deepvariant` | GIAB v4.2.1 truth (Track 2, [ADR-0001](docs/adr/0001-two-gate-native-pipelines.md)) | **4 min 48 s** 30× WGS on Mac Studio M5 Ultra (Metal FP16, 5.3× vs exact `bmb`); **12 min 54 s** on DGX Spark (CUDA FP8, 4.0× vs exact `bmb`); **F1 0.9960** HG002 30× (SNP `0.9962` / Indel `0.9950`), **0.9940** HG001 20× (both samples are in [DeepVariant's training data](RESULTS.md#training-overlap); held-out HG003 scores **0.9958** at 30× PCR-free, but **0.9838** at 20× from a PCR-plus library, with weak indels); discrete NVIDIA VRAM staging (`24+ GiB`, FP8/FP16) | **Systems-gated; science gate open** (chr20 2× bit-identical CUDA & Metal; discrete == unified FP8) |
| **Long-read germline (native)** | `bmb longread` | GIAB v4.2.1 truth (Track 2) | Held-out HG003 `chr20`: **F1 0.9987** from PacBio HiFi in 57 s, **0.9764** from Nanopore R10.4.1 in about 95 s, on Mac Studio M5 Ultra. Nanopore indels are weak (`0.8301`), as they are with [Google's own caller](RESULTS.md#upstream-comparison) | **Experimental** (BAM input; `chr20` only) |
| **Bulk RNA-seq** | `bmb rnaseq` | `nf-core/rnaseq 3.27.0` (`star_salmon`) | **2 min 50 s** for GM12878 (93M pairs) on a Mac Studio M5 Ultra, CPU only, vs 1 h 43 min for stock in a Linux VM on the same Mac; **3 min 30 s** GPU on DGX Spark for NA12716 20M vs 43–45 min | **Gated** (counts and merged tables byte-identical on two samples; [details](docs/validation/rnaseq-mac-studio.md)) |
| **Somatic Tumour-Normal** | `bmb somatic` | `nf-core/sarek 3.10.0` Mutect2 chain | **3 min 55 s** BAM chain (HCC1395), **1 min 15 s** (HCC1143); **17 min 23 s** FASTQ pair (exp.) | **Exact BAM chain** (16/16 on 2 pairs); exp. FASTQ |
| **Somatic DeepSomatic (native)** | `bmb somatic deepsomatic` | SEQC2 HCC1395 truth (Track 2) | Tumour-normal WGS `chr1`: **F1 0.9733**, against 0.9738 for [Google's DeepSomatic](RESULTS.md#upstream-comparison) on the same BAMs | **Experimental** (BAM input; `chr1` only) |
| **Single-Cell RNA-seq** | `bmb scrnaseq` | `nf-core/scrnaseq 4.2.0` (`STAR_ALIGN` / STARsolo) | **3 min 37 s** GPU (cold index) / **5 min 11 s** CPU (warm index) on PBMC 1k v3 | **Exact** (10/10 `Solo.out` files, 126,092 junctions) |
| **RNA Variant Calling** | `bmb rnavar`, `bmb split-n-cigar` | STAR 2.7.11b + GATK 4.6.2.0 oracle | **5 min 33 s** GPU vs **6 min 19 s** CPU on NA12716 20M (1.14×); `SplitNCigarReads` 72.5 s (65M reads) | **Gated** vs GATK oracle (stock `nf-core/rnavar` open) |

Great science. Less machinery. Full measurements, dates, and platforms: [RESULTS.md](RESULTS.md) · [docs/STATUS.md](docs/STATUS.md) · [baremetalbio.dev](https://baremetalbio.dev/).

[Roadmap to v1.0](docs/ROADMAP.md)

## Quick start

[Download v0.2.0](https://github.com/Baremetal-Bioinformatics/bmb/releases/tag/v0.2.0)
for Linux x86-64 or arm64 (CPU) or Apple Silicon (experimental Metal).
[Check the archive and run the smoke test](docs/RELEASE-0.2.md) without a Rust installation.
Coming from v0.1.0? Read [what changes](docs/RELEASE-0.2.md#upgrading-from-v010): some RNA results do.

The full walkthrough, from build to first VCF, is [docs/GETTING-STARTED.md](docs/GETTING-STARTED.md). Each pipeline has a guide in [docs/pipelines/](docs/README.md#use-bmb), and every page is indexed in [docs/README.md](docs/README.md).

To build from source, you need Rust ([rustup](https://rustup.rs) picks up the pinned toolchain) and, for a GPU build, your platform's GPU toolkit.

```bash
git clone https://github.com/Baremetal-Bioinformatics/bmb
cd bmb
cargo build --release -p bmb --features cuda   # or metal, hip, or no flag for CPU only
target/release/bmb doctor
target/release/bmb bench --tier quick
```

| Hardware | Build flag | Also needs |
|---|---|---|
| NVIDIA DGX Spark, CUDA (primary) | `--features cuda` | CUDA toolkit (`nvcc`); builds for `sm_121`, override with `BMB_CUDA_ARCH` |
| NVIDIA discrete PCIe GPU, CUDA (exp., Track 2) | `--features cuda` | `24+ GiB` VRAM for GRCh38 `--caller deepvariant` (FP8 `sm_89+`, FP16 `sm_75..sm_86`); set `BMB_CUDA_ARCH` |
| Apple Silicon, Metal (experimental) | `--features metal` | macOS 15+ with Xcode's Metal toolchain |
| AMD RDNA, HIP/ROCm (experimental) | `--features hip` | ROCm with `hipcc`; see [docs/HIP.md](docs/HIP.md) |
| Any x86-64 or arm64 CPU | none | nothing else |

`bmb doctor` probes your CPU, GPU, and unified memory and picks a hardware profile.
`bmb bench --tier quick` is a zero-download smoke test: in under 20 seconds, it runs a synthetic mini-genome through all five germline stages and checks all 41 artifacts against committed reference digests.

### Run a germline sample

```bash
target/release/bmb germline --profile auto \
  --fastq1 sample_R1.fastq.gz --fastq2 sample_R2.fastq.gz \
  --reference /path/to/GATK.GRCh38 \
  --targets wgs_calling_regions_noseconds.hg38.bed \
  --sample S1 --prefix S1 --outdir out/
```

`--reference` is a directory laid out like iGenomes `GATK.GRCh38`, and `--targets` is the BED that sarek gets as `--intervals`. `--profile auto` applies the profile `doctor` chose. By default `bmb germline` runs the fused FASTQ → VCF path with no intermediate BAM/CRAM files (`ApplyBQSR` streams on the fly into HaplotypeCaller). Pass `--alignments bam|cram`, `--write-intermediates`, `--emit-gvcf`, or `--reports` when needed; see [docs/RUNNING.md](docs/RUNNING.md) or `bmb germline --help`.

For Track 2 native GPU minimizer alignment + DeepVariant 1.10.0 calling (requires `--features cuda` or `--features metal` and external DeepVariant 1.10.0 WGS weights exported once with `scripts/export_dv110_models.py`):

```bash
# One-time export & SHA-256 verification of Google DeepVariant 1.10.0 WGS weights
# (requires Python 3.9+, numpy, h5py, and tensorflow)
python3 scripts/export_dv110_models.py --download --outdir ~/.cache/bmb/models/dv110

target/release/bmb germline --caller deepvariant \
  --fastq1 sample_R1.fastq.gz --fastq2 sample_R2.fastq.gz \
  --reference /path/to/Homo_sapiens_assembly38.fasta \
  --model-dir ~/.cache/bmb/models/dv110 \
  --sample S1 --prefix S1 --outdir out/
```

See [docs/adr/0001-two-gate-native-pipelines.md](docs/adr/0001-two-gate-native-pipelines.md) and [RESULTS.md](RESULTS.md#native-deepvariant-germline-calling---caller-deepvariant) for the two-gate contract, GIAB truth evaluations, and disclosures.

## Check it on your own reads

Don't trust our tables. `bmb verify` runs pinned `nf-core/sarek 3.10.0` and `bmb` side by side on a slice of your FASTQs and reports whether every artifact is identical in a SHA-256-sealed `verify.json`. It needs Linux, Docker, and the iGenomes `GATK.GRCh38` directory.

```bash
target/release/bmb verify fetch
target/release/bmb verify --fastq1 R1.fastq.gz --fastq2 R2.fastq.gz \
  --reference /path/to/GATK.GRCh38 --targets targets.bed --outdir verify-out/
```

It exits 0 on PASS, 1 on FAIL (showing the first differing record), and 2 when no real comparison was possible. Details: [docs/VERIFY.md](docs/VERIFY.md).

## How exactness is earned (the tooling behind the products)

The reference tools' source code is the spec, bugs included. Every stage boundary has a written gate, and every GPU kernel has a bit-exact portable CPU twin.

| Read more | |
|---|---|
| [docs/README.md](docs/README.md) | Documentation index: getting started, pipeline guides, methodology |
| [docs/STATUS.md](docs/STATUS.md) | What is exact, what is experimental, and what is not supported |
| [docs/KNOWLEDGE.md](docs/KNOWLEDGE.md) | Compact knowledge base: exactness invariants, source gotchas, platform rules |
| [docs/OVERVIEW.md](docs/OVERVIEW.md) | Why exact reproduction matters and repository crate map |
| [docs/METHODOLOGY.md](docs/METHODOLOGY.md) | Source-as-spec and stage-boundary gating methodology |
| [docs/RUNNING.md](docs/RUNNING.md) | Output modes, tuning, and hardware profiles |
| [docs/GATES.md](docs/GATES.md) | Per-artifact diagnostic gates and normalizations |
| [docs/adr/0001-two-gate-native-pipelines.md](docs/adr/0001-two-gate-native-pipelines.md) | Two-track contract: exact reference parity vs. science-gated native pipelines |
| [RESULTS.md](RESULTS.md) · [REPRODUCE.md](REPRODUCE.md) | Measurements and how to rerun them |

## Share your hardware's results

Got an M-series Mac, a DGX Spark, or an AMD RDNA box? Run `bmb doctor` and `bmb bench --tier quick`, then submit the sealed evidence JSON as described in [community/README.md](community/README.md). GitHub issues are public: never post patient data, private workflows, or credentials.

## License

GPL-3.0-only (see [LICENSE](LICENSE)). `bmb` contains no code copied from BWA, GATK, STAR, Salmon, or htslib, but `bmb-align` reproduces BWA's algorithms closely enough that we license it, and the whole project, under BWA's license. Third-party notices: [THIRD_PARTY.md](THIRD_PARTY.md).

`bmb` is research software, not clinically validated, and is not affiliated with nf-core, the Broad Institute, Apple, NVIDIA, or AMD.
