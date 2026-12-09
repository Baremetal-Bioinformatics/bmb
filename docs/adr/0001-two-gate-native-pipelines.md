# ADR-0001: Two First-Class Execution Tracks (Exact Parity and Science-Gated Native Pipelines)

- **Status:** Accepted
- **Date:** 2026-12-09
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
  1. **Science Gate:** Evaluated against community biological truth benchmarks (GIAB v4.2.1 `rtg vcfeval` across HG002 plus held-out GIAB samples such as HG001/HG003/HG004) on matched references and disclosed command lines. Accuracy claims must compare like-for-like references (e.g., primary/no-ALT vs ALT-aware) and never hide precision, recall, or reference differences.
  2. **Systems Gate:** Deterministic output across repeated runs on the same hardware, strict input/cache/model validation, zero `unsafe` outside permitted crates, clean macOS/non-CUDA builds, and explicit rejection of unsupported CLI flags.
- **Labeling:** CLI help and VCF headers explicitly identify the native caller and model weights (e.g. `##source=bmb-dv` rather than mimicking upstream DeepVariant's own `##source=` string). Never claim "bit-exact" or "full upstream parity" where aligner inputs, quantization, or RNG differ.

### GPU Memory Rule Refinement
- Multi-gigabyte streaming buffers and indexes (FASTA/FM-index, minimizer index, read rings, alignment scratch) continue to come strictly from `bmb_mem::HostBuf` (2 MiB aligned, `MADV_HUGEPAGE`, read in place by the GPU; never `cudaHostRegister`).
- Fixed-size neural-network weights, `cublasLt` workspaces, CUDA Graph / Metal `MPSGraph` activation buffers, and small double-buffered inference staging slots (`< 512 MiB` total per engine) may use device `cudaMalloc` / `cudaMallocHost` or Metal shared/graph buffers when required for Tensor-Core / Apple Silicon GPU graph execution.

## Consequences
- Both tracks are first-class citizens in `docs/KNOWLEDGE.md` and `docs/STATUS.md`.
- Every native caller added under Track 2 must define its Science Gate (truth sets + matched reference baselines) and Systems Gate (determinism + validation + tests) before merge.
- Exact-parity pipelines are unaffected: default `bmb run` remains strictly record-identical, and shared crates (`bmb-io`, `bmb-mem`) must not regress memory or timing on exact paths.
