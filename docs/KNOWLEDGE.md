# bmb Knowledge Base

Compact reference of durable engineering facts: what actually governs exact outputs, what is diagnostic-only, source-as-spec gotchas, and unified-memory/GPU rules. Detailed per-tool specs live in [spec/](spec/) and full boundary normalizations in [GATES.md](GATES.md).

---

## 1. Execution Model & Parity Contract

**Default goal:** exact inputs → exact final outputs at maximum speed on the host silicon.

- **`bmb run` (default, `--alignments none`)**: fused FASTQ → VCF/GVCF hot path (records identical; headers identical except `##GATKCommandLine`, per [GATES.md](GATES.md)). Writes no chunk FASTQs, no chunk BAMs, no `md.bam`/`md.cram`, and no `recal.bam`/`recal.cram`. On whole genomes (`> 16 GiB` gzipped FASTQ or `--spill-prep`), uses transient fast block-compressed internal `.nspill` streams (with raw fallback; deleted immediately after consumption), builds BQSR tables during MarkDuplicates pass 2, and streams `ApplyBQSR` on the fly directly into HaplotypeCaller's `GroupCollector`.
- **Published alignments vs. diagnostic / verification modes**:
  - `--alignments bam|cram` publishes `md` and `recal` alignments (plus metrics and recalibration table). `--alignments bam` (or `--alignments cram --keep-bams` on streamed/WGS runs) leaves BAM checkpoints for `--resume-from`; in-memory CRAM writes CRAMs directly without BAM checkpoints, and streamed CRAM removes internal `.nspill` streams once their downstream consumer completes.
  - `--write-intermediates` materializes every stage-boundary artifact (chunk FASTQs, chunk BAMs, `md.bam`, `recal.bam`, metrics, recalibration table) for debugging.
  - `bmb verify` runs pinned `nf-core/sarek 3.10.0` (or checks a manifest) and compares every artifact against [GATES.md](GATES.md).

### What affects final germline VCF vs what is diagnostic-only

| Must preserve for bit-exact final VCF/GVCF | Zero effect on final VCF (diagnostic / compat only) |
|---|---|
| `fastp` 12-chunk membership & order (resets BWA `-K` insert-size stats and tie-break hashes) | Writing `prep/*.fastq.gz`, `mapped/*.bam`, `md.{bam,cram}`, `recal.{bam,cram}`, `.bai`/`.crai`/`.tbi` |
| BWA 0.7.19 seeding, chaining, 58 GCC-13.3 FMA sites, unstable introsort & 9-key B-tree | `samtools merge` clock-seeded `@RG`/`@PG` suffix mangling (`CramMerge`) and 4 CRAM `TagMode`s |
| Picard 4.6.2.0 duplicate scoring, tie-breaks, and `i16` optical-coordinate wrap | `htsjdk`-exact zlib level-2 BGZF compression and `htsjdk` vs `samtools` vs `mosdepth` index coalescing |
| GATK `BaseRecalibrator` table math & `GatherBQSRReports` float-sum group order | Writing `md.metrics`, `recal.table`, `<outdir>/intervals/` BEDs |
| GATK `ApplyBQSR` unpadded `--intervals` filter, quality recalibration, multi-group overlap duplication & `(contig, pos, strand)` merge tie-break | `bmb-qc` / `bmb-rnaseq-qc` report cloning (`--reports`: fake `fastp` argv, `vcftools` heap-bug / `-nan`, `samtools stats` ring-buffer quirk) |
| GATK `HaplotypeCaller` interval-group boundaries & per-group `JavaRandom` stream | Nextflow drop-in shims (`crates/bmb/src/shim/`) |

---

## 2. Source-as-Spec Gotchas

The reference tools' source code is the specification, bugs included. Each item below caused real diffs before being pinned from source:

### Preprocessing & Alignment (fastp 1.1.0, BWA-MEM 0.7.19)
- **Chunking is part of the spec:** sarek runs `fastp --thread 12 --split_by_lines 200000000` even with trimming off; fastp splits per worker thread (12 chunks), and BWA `-K 100000000` restarts at every chunk.
- **BWA aligns across random bases where FASTA has `N`:** `bwa index` fills non-ACGT bases with `lrand48() & 3` (`srand48(11)`), and `bwa mem` never reads the N mask. Always use the built index, never raw FASTA.
- **Compiler & libm coupling:** GCC 13.3 on arm64 fuses multiply-adds at 58 sites (`mul_add` in Rust, read from disassembly). BWA pairing requires glibc-exact `log`/`exp`/`erfc` (ported so macOS matches Linux bit-for-bit).
- **Non-total sort & B-tree shape:** chain filtering uses an unstable introsort over non-total comparators and a 9-key B-tree; stdlib substitutes change ties.
- **Dense SA interval 2 is the sweet spot:** interval 1 halves chaining time but grows the index to ~38 GB and regresses end-to-end under huge-page fragmentation.

### MarkDuplicates & BQSR (GATK 4.6.2.0 / Picard / htsjdk 4.2.0)
- **16-bit optical coordinate wrap:** Picard in GATK 4.6.2.0 stores tile `x`/`y` as signed `short` (`PhysicalLocationShort`), wrapping NovaSeq 6000 coordinates `> 32,767` negative (fixed upstream in Picard 3.5.0 / GATK 4.7.0.0). SRA-renamed reads fail name parsing and keep `tile/x/y = -1`.
- **ApplyBQSR filters tighter than HC:** ApplyBQSR uses unpadded `--intervals` (dropping reads strictly in HC's `±100 bp` padding), and in multi-group WGS a read overlapping two groups is emitted twice by `samtools merge` in `merge_order`. Fused `open_recalibrated_stream` reproduces both without writing `recal.bam` or rewriting `@RG`/`@PG` tags (HC only checks `RG` tag presence).
- **Integer-only sharding:** BQSR `TableBuilder` accumulates `u64` counts only; all floating point runs after merging shards in fixed order, making dynamic sharding and building the tables during markdup pass 2 bit-exact. Passing rewritten-batch record offsets eliminates the serial `add_stream` record-start scan (~60 s on the consumer thread on M5 Ultra), yielding a 29.3 s median MarkDuplicates-stage saving in paired M5 Ultra markdup-only lane runs (pass 2 down to the 77.8 s separate-pass floor; not a standalone end-to-end measurement).
- **Java arithmetic quirks:** `Math.round(+Inf)` saturates to `i32::MAX` (empty quantization bin → Q93); quality prior truncates toward zero.

### Variant Calling & Joint Genotyping (GATK 4.6.2.0)
- **Shared RNG stream:** HC and Mutect2 draw from one fixed-seed `java.util.Random` per interval group for both reservoir downsampling and `QD > 35` Gaussian jitter (`30 + 3·nextGaussian()`). Traversal cannot cross an unresolved draw without draining.
- **x86 vs arm64 divergence:** GATK's default x86 Intel GKL PairHMM/SW differs from arm64/Java mode at **93,882 / 4,773,796** 30× sites (~2%). Turning off GKL and HotSpot `-XX:-UseLibmIntrinsic` makes x86 and arm64 match 100%; `bmb` ports Java `StrictMath` (fdlibm) throughout.
- **GenomicsDB & bcftools quirks:** `GenotypeGVCFs` visits contigs in lexicographical order (`chr1, chr10..19, chr2..`) while consuming QD jitter draws; `bcftools sort` re-parses INFO floats as `f32` (`3.20` → `3.2`).
- **Somatic Mutect2 & PairHMM notes:** under sarek defaults, Mutect2 uses the same seeded `Random(47382911)` and deterministic EM/Brent filtering (`CalculateContamination`, `LearnReadOrientationModel`, `FilterMutectCalls`); sarek aligns tumour samples with BWA `-B 3` (normal uses `-B 4`). GATK 4.6.2.0's PairHMM `hapStartIndex` prefix reuse is dead code (`recacheReadValues = true`; ~59% of cells sit in shared equal-length haplotype prefixes).
- **GATK 4.0.12.0 (UKB) determinism:** on one HG002 `wgs30s` slice (140.3M `-ERC GVCF` records) on one AVX2 host/JVM, r1 vs r2 had 0 symmetric-difference lines in both Java and GKL AVX2 modes despite `System.identityHashCode` HashSet iteration (fixed in 4.1.4.0 #6195), while Java vs GKL differed at ~900 records (~0.0006%). Because the probe compared per-chromosome sets of headerless records, this establishes headerless record-set equality only (not record order, multiplicities, or full headers) on one slice/host/JVM (AVX-512 unverified) — evidence rather than proof, so run every future 4.0.12.0 golden twice (`r1`/`r2`) to verify determinism before trusting it.

### RNA-seq & Single-Cell (STAR 2.7.11b, Salmon 2.7.0, STARsolo)
- **Zero-BAM fusion works cleanly:** `bmb rnaseq` streams STAR transcriptome alignments straight into in-memory Salmon and fans out MarkDuplicates into BAM+BAI+samtools stats+bigWig+RSeQC+dupRadar+featureCounts in one pass.
- **Reference variability:** multi-threaded STAR output order can shift primary alignments; RSeQC saturation is unseeded; StringTie 3.0.3 is non-deterministic across threads (last-digit TPM drift); Salmon 2.7.0 (Rust rewrite, deterministic since 2.6.0) produces byte-identical `quant.sf` even on reordered STAR transcriptome BAMs (`fld.gz` differs only in gzip level; decompressed bytes identical).
- **STARsolo / `nf-core/scrnaseq 4.2.0` pins:** mixes STAR 2.7.11b (`genomeGenerate`) with STAR 2.7.10b (`STAR_ALIGN`, no arm64 bioconda package — built from source on Spark); `Solo.out` count matrices are deterministic across runs, and `.gz` leaves must be compared decompressed (GNU gzip embeds mtime).

### DeepVariant Native Pipeline (`bmb run --caller deepvariant`, Track 2 / ADR-0001)

- **Never pick a cuBLASLt plan by timing it.** Timing candidates at startup changed HG002 calls between runs on the same RTX PRO 6000. Take the first working plan in heuristic order, and compare the full decompressed VCF digest as well as GIAB counts.
- **Dual-scale `BMBDVIX4` GPU repeat-rescue alignment (`align.rs`, `dv_minalign.{cu,metal}`):** Tier-1 `k=21/w=11` minimizer lookup (`DV_TOPK=16`, learned & frozen chunk-0 BWA insert-size model, multi-anchor rescue up to 8 competitive anchors/end) queues unresolved/repeat-blind mates for a Tier-2 compacted `k=51/w=7` repeat-rescue probe in shared host memory. CUDA and Metal kernels remain 100% lockstep bit-identical across paired-record digests.
- **Paired MAPQ calibration invariants:** Never early-exit mate rescue when two weak seeded repeat pairs tie (`sub_p_sc >= best_p_sc && n_p_sub >= 2`) before visiting stronger unpaired anchors (drops proper pairs and adds hundreds of FNs). Keep exact rescued/non-primary/tied `winning_sub` and Stage 1a `n_valid - n_u <= 1`; avoid per-locus `winning_occ`/`unseen_fraction` penalties that suppress REF vs ALT depth asymmetrically on het repeat sites.
- **Local realigner & caller fidelity (`prep.rs`, `call.rs`):**
  - `variant_reads_hot_positions` must group `SOFT_CLIP` alleles under a single canonical key (matching upstream `"SOFT_CLIP"`) rather than by clipped sequence; otherwise varying-length soft clips around `16–50 bp` insertions never reach `count >= 2` to open a window.
  - Subtract leading soft-clip length (`lead_clip`) from `est_p` in `realign_window` so large leading-clipped reads hit the ungapped/SW search window, use step-1 `min_k..=max_k` in De Bruijn assembly, and cancel adjacent `I+D` / `D+I` ops in `compose_read_to_ref` so compound-het STR reads do not double-count depth or corrupt anchor alleles.
  - Small Model features include low-BQ reads (`BQ < 10`) in REF/ALT tallies and zero VAF context across `1000 bp` partition boundaries; keep `QUAL` / `GQ` unclipped to upstream caps (`1.25e-10`).
- **ADR-0001 GIAB v4.2.1 `chr1–22` verification:** On 30× HG002 (`SRR14724532`, `3,890,524` truth variants), `bmb run --caller deepvariant` achieves **F1 = 0.9960** on both backends — **Metal M5 Ultra**: `31,076` PASS errors (`FP=7,604, FN=23,472, Prec=0.9980, Rec=0.9940`, `@ Q4: 30,922`) in **`288.4 s` (`4 min 48 s`; Pass 1 `150.9 s` [GPU `136.6 s`], Pass 2 `130.6 s` [GPU `121.5 s`, `26,269 img/s`])**, down from `640.3 s` pre-optimization (`2.22×` faster) and `43,003` baseline errors (`F1 = 0.9945`); **CUDA GB10**: `30,953` PASS errors (`FP=7,525, FN=23,428, Prec=0.9981, Rec=0.9940`, `@ Q4: 30,748, Prec=0.9985, Rec=0.9936`) in **`774.2 s` (`12 min 54 s`; Pass 1 `441.3 s` [GPU `431.4 s`], Pass 2 `325.7 s` [GPU `308.0 s`, `10,360 img/s`])**, down from `1,195.2 s` (`1.54×` faster). The aligner and realigner changes, tuned on HG002, also help on **HG001 20×** (CUDA: `56,419 -> 44,649` PASS / `43,948` @ Q4 errors, `F1 0.9924 -> 0.9940/0.9941`) with 100% bit-identical 2× `chr20` determinism on both CUDA and Metal. Neither sample is held out from the model: DeepVariant 1.10's WGS training set has 17 HG002 and 11 HG001 replicates ([Google's table](https://github.com/google/deepvariant/blob/r1.10/docs/deepvariant-details-training-data.md)). HG003 and `chr20–22` are excluded from its training, so only those measure held-out model accuracy.

---

## 3. Platform & Unified-Memory Rules

### NVIDIA DGX Spark (GB10, 128 GB unified memory, CUDA)
- **`HostBuf` rule:** every large streaming buffer and index comes from `bmb_mem::HostBuf` (2 MiB aligned, `MADV_HUGEPAGE` before first touch; `mlock` the BWA/minimizer index). On unified-memory GPUs (e.g. GB10, GH200 ATS), the GPU reads host memory in place at ~154 GiB/s — never `cudaHostRegister` (15× slower) and never large `cudaMalloc` for streaming/index buffers (fragments system RAM into 4 KiB pages). On discrete PCIe GPUs without hardware-unified pageable access, Track 2 Pass-1 `DvAlignSession` stages the read-only minimizer index and bounded chunk scratch in VRAM and releases them before Pass 2. Fixed-size neural-network weights, `cublasLt` workspaces, and CUDA Graph captured activations (`< 512 MiB` total, e.g. `dv_infer.cu`) may use device `cudaMalloc` and small double-buffered `cudaMallocHost` staging slots on all GPUs (see [ADR-0001](adr/0001-two-gate-native-pipelines.md)).
- **Huge-page fragmentation dominates:** GPU seeding drops ~7× on 4 KiB pages (+300–400 s at 30×). Runs log 2 MiB residency and flag `timing_suspect.txt` below 90%.
- **Random-lookup ceiling:** FM-index seeding saturates GB10's memory fabric at ~2.6 G random requests/s; staying bit-exact to BWA fixes the lookup count.
- **Stream priority & arbitration:** unified-memory GPU traffic raises CPU latency even below bandwidth ceiling; put fused extension on a high-priority stream so it doesn't queue behind seeding.
- **Hybrid GPU PairHMM:** FP64 PairHMM alone loses to 20 CPU cores; dynamic CPU+GPU split wins (14.1 s vs 21.1 s CPU).

### Apple Silicon (Metal)
- **No FP64 in Metal:** integer kernels (seeding, fused extension, warp-wavefront mate rescue) run on GPU via `newBufferWithBytesNoCopy`; PairHMM stays on CPU.
- **Saturation flips by chip:** M4 Max is GPU-bound at 30× (stealing extension lanes & 25% of mate rescue back to CPU helps); M5 Ultra (80-core GPU, 512 GB) wants `RESCUE_SHARE=1.0` and `FOLLOW_CHUNKS=3` to prevent startup GPU starvation.
- **Measurement:** `BMB_TIMING=1` adds ~15% overhead to Metal alignment due to contended counters; keep it off for timed runs. On macOS APFS lane clones, clones get new inodes so never reuse digest caches on mtime/inode alone — delete resumed-stage outputs before running, verify recreation, and `chmod a-w` upstream inputs.

### CPU & Portability
- **Compiler pin (`rust-toolchain.toml`, 1.99.1):** rustc 1.98.1 (LLVM 22.1.8) miscompiled a signed-byte filtered sum under 256-bit SVE on Graviton3; `bmb selftest` verifies it at startup.
- **Memory-tiered HC overlap:** file-backed HC defaults to 4 concurrent groups at `≥ 256 GiB` effective RAM and 2 below (`BMB_HC_OVERLAP_DEPTH` overrides). Single-group exomes stream per contig at `≤ 32 GiB` (`BMB_HC_PER_CONTIG`).

---

## 4. Reference Appendices

| Need | Where |
|---|---|
| Running, flags & hardware tuning | [RUNNING.md](RUNNING.md) |
| Diagnostic verification (`bmb verify`) | [VERIFY.md](VERIFY.md) |
| Per-artifact boundary normalizations | [GATES.md](GATES.md) |
| Reference non-determinism measurements | [REFERENCE-VARIABILITY.md](REFERENCE-VARIABILITY.md) |
| Detailed per-tool source specifications | [spec/](spec/) |
| Measured benchmarks & hardware evidence | [../RESULTS.md](../RESULTS.md), [../bench/](../bench/) |
