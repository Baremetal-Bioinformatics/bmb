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

---

## 3. Platform & Unified-Memory Rules

### NVIDIA DGX Spark (GB10, 128 GB unified memory, CUDA)
- **`HostBuf` rule:** every large streaming buffer and index comes from `bmb_mem::HostBuf` (2 MiB aligned, `MADV_HUGEPAGE` before first touch; `mlock` the BWA/minimizer index). GPU reads host memory in place at ~154 GiB/s. Never `cudaHostRegister` (15× slower) and never large `cudaMalloc` for streaming/index buffers (fragments system RAM into 4 KiB pages). Fixed-size neural-network weights, `cublasLt` workspaces, and CUDA Graph captured activations (`< 512 MiB` total, e.g. `dv_infer.cu`) may use device `cudaMalloc` and small double-buffered `cudaMallocHost` staging slots (see [ADR-0001](adr/0001-two-gate-native-pipelines.md)).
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
