# ADR-0001: Two First-Class Execution Tracks (Exact Parity and Science-Gated Native Pipelines)

- **Status:** Accepted
- **Date:** 2026-12-09
- **Amended:** 2026-12-16. The science gate listed HG001 and HG004 as held-out samples. Both are in
  [DeepVariant 1.10's WGS training data](https://github.com/google/deepvariant/blob/r1.10/docs/deepvariant-details-training-data.md),
  as is HG002. The gate now requires HG003 and a separate `chr20–22` score, which that training
  excludes. Both are now in [RESULTS](../../RESULTS.md#training-overlap). The gate stays open while
  the PCR-plus indel errors are investigated.
- **Context:** `bmb` germline, somatic, and RNA-seq pipelines (`bmb run`)

## Context

`bmb` began under a single contract: bit- or record-exact reproduction of pinned `nf-core` reference pipelines (`sarek 3.10.0` / BWA-MEM 0.7.19 / GATK 4.6.2.0 / STAR 2.7.11b / Salmon 2.7.0). That exact-parity track remains essential for drop-in regulatory/clinical migration and automated diff-based regression gates.

However, exact parity to 2012-era algorithms imposes hard physical floors on modern unified-memory and Tensor-Core silicon (for example, BWA-MEM SMEM random DRAM lookups and GATK Java FP64 PairHMM leave Blackwell Tensor Cores at 0% utilization and cap 30× WGS on 1× DGX Spark at ~51 min). Modern native architectures — starting with a clean-room GPU minimizer aligner paired with Google DeepVariant 1.10.0 (`bmb run --caller deepvariant`) — run 5–6× faster than our own fused exact path on the same silicon while targeting modern DeepVariant GIAB accuracy gated on matched references.

Treating science-gated native pipelines as ad-hoc exceptions creates friction in reviews and obscures what is and is not guaranteed for each mode.

## Decision

`bmb` supports **two first-class, explicitly declared execution tracks**, with zero silent crossover between them:

### Track 1: Exact Reference Parity (default `bmb run`)
- **Contract:** Exact inputs → record-identical final outputs against pinned reference tools (`docs/GATES.md`, `docs/REFERENCE-SPEC.md`).
- **Source of truth:** Reference tool source code (bugs, tie-breaks, and RNG streams included) and frozen golden manifests (`bmb verify`).
- **Flag:** Default (`--caller gatk` for germline).

### Track 2: Science-Gated Native Pipelines (e.g., `bmb run --caller deepvariant`)
- **Contract (Two-Gate Discipline):**
  1. **Science Gate:** Evaluated against community biological truth benchmarks (GIAB v4.2.1 `rtg vcfeval` across HG002 plus at least one sample held out from the model's training data; for DeepVariant 1.10 WGS that is HG003, not HG001 or HG004) on matched references and disclosed command lines. Accuracy claims must compare like-for-like references (e.g., primary/no-ALT vs ALT-aware) and never hide precision, recall, or reference differences. Report `chr20–22` separately, and say which samples and regions the model was trained on.
  2. **Systems Gate:** Deterministic output across repeated runs on the same hardware, strict input/cache/model validation, zero `unsafe` outside permitted crates, clean macOS/non-CUDA builds, and explicit rejection of unsupported CLI flags.
- **Labeling:** CLI help and VCF headers explicitly identify the native caller and model weights (e.g. `##source=bmb-dv` rather than mimicking upstream DeepVariant's own `##source=` string). Never claim "bit-exact" or "full upstream parity" where aligner inputs, quantization, or RNG differ.

### GPU Memory Rule Refinement
- **Unified-memory hosts (`pageable_memory_access == true` via hardware-unified `integrated || pageableMemoryAccessUsesHostPageTables`, e.g., NVIDIA DGX Spark GB10, GH200 ATS, Apple Silicon Metal, AMD APU HIP):** Multi-gigabyte streaming buffers and indexes (FASTA/FM-index, minimizer index, read rings, alignment scratch) continue to come strictly from `bmb_mem::HostBuf` (2 MiB aligned, `MADV_HUGEPAGE`, read in place by the GPU; never `cudaHostRegister`, never large `cudaMalloc` for index or streaming data).
- **Discrete PCIe GPUs (no hardware-unified pageable host access, including open-kernel-module HMM hosts; e.g., NVIDIA L4, RTX 3090/4090/5090, RTX PRO 6000, L40S, A100, H100):** Because discrete GPUs have physically separate VRAM and cannot dereference pageable host pointers coherently without faulting or PCIe page-fault migration, Track 2 (`bmb germline --caller deepvariant`) uploads the static read-only dual-scale minimizer index (~15.8 GiB on GRCh38, `BMBDVIX4`) and bounded per-chunk alignment staging/scratch (~0.9 GiB) into discrete VRAM once inside a Pass-1 `DvAlignSession` (`bmb_dv_align_session`, with `cudaMemGetInfo` preflight; requires 24+ GiB VRAM) and releases them deterministically on drop before Pass 2 (`bmb_dv_align_session_destroy`). This path is gated strictly on discrete PCIe detection (or explicit `BMB_DV_DISCRETE_VRAM=1` override) so hardware-unified hosts remain 100% zero-copy.
- **Neural inference engine budget (all GPUs):** Fixed-size neural-network weights, `cublasLt` workspaces, liveness-pooled CUDA Graph / Metal `MPSGraph` activation buffers, and small double-buffered inference staging slots stay strictly under `< 512 MiB` total per engine on both FP8 (`sm_89+`) and FP16 (`sm_75..sm_86`) paths.

## Consequences
- Both tracks are first-class citizens in `docs/KNOWLEDGE.md` and `docs/STATUS.md`.
- Every native caller added under Track 2 must define its Science Gate (truth sets + matched reference baselines) and Systems Gate (determinism + validation + tests) before merge.
- Exact-parity pipelines are unaffected: default `bmb run` remains strictly record-identical, and shared crates (`bmb-io`, `bmb-mem`) must not regress memory or timing on exact paths.
