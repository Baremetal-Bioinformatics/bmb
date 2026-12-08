# Overview

Why nomics reproduces a reference pipeline exactly instead of approximating it, how that is
achieved in brief, and where things live in this repository.

## Why exact reproduction matters

- **Speed without changing the output you validated.** A faster pipeline whose output
  differs from the reference means a new concordance study before anyone can switch.
  nomics reproduces sarek 3.10.0's output at every stage boundary, within a stated scope:
  the reference bundle, configurations and inputs in [RESULTS.md](../RESULTS.md), and the
  sarek configuration in [STATUS.md](STATUS.md#which-sarek). `nomics verify` produces that
  comparison on your own data as reviewable evidence. A migration can then rest on a
  documented equivalence check, but how much revalidation it needs is still your
  laboratory's decision.
- **Equivalence, not accuracy.** Matching sarek says nothing about which caller is closer to
  the truth. Where another pipeline disagrees with nomics, it disagrees with sarek too:
  that is a difference from the reference, not evidence of an error in either.
- **One box, one binary, no wasted intermediates.** The reference index and working buffers
  live in unified memory, where CPU and GPU read them in place. By default `nomics run` takes
  FASTQ straight to VCF with no intermediate BAM/CRAM writes: `ApplyBQSR` runs on the fly
  inside HaplotypeCaller's read stream.
- **Stage-boundary verification on demand.** `--alignments bam|cram` publishes duplicate-marked
  and recalibrated alignments; `--write-intermediates` materializes all stage-boundary artifacts
  (trimmed reads, aligned chunks, duplicate-marked BAM, recalibration table, recalibrated BAM,
  VCF) for debugging; and `nomics verify` compares them against pinned sarek under
  [GATES.md](GATES.md).

## How exactness is achieved

The compact engineering reference is [KNOWLEDGE.md](KNOWLEDGE.md); the full process is in
[METHODOLOGY.md](METHODOLOGY.md).

1. **The reference tools' source code is the spec**, bugs included. Tie-breaks, rounding,
   random-number use and float formatting are read from BWA, GATK, htsjdk and samtools source
   and confirmed against real outputs, never assumed. The per-tool specifications are in
   [spec/](spec/).
2. **Measure the reference before gating against it.** Several reference outputs are not
   stable from run to run (`@PG` header order, `samtools merge`'s random ID suffixes, the
   VCF's command-line header). The exome goldens were run twice; the gate is whatever is
   stable, and the rest is documented in
   [REFERENCE-VARIABILITY.md](REFERENCE-VARIABILITY.md).
3. **Gate every boundary on a ladder of inputs:** a small exome slice, the full exome, a
   chromosome-20 slice, 1/12 of a genome, then the whole 30× genome. Then widen it: other
   individuals, exome kits, instruments and depths, each with its own reference runs.
4. **Write it fresh.** No bioinformatics or compression libraries; nomics has its own
   inflate, a zlib-exact deflate, BAM/CRAM/VCF codecs and indexers. Every GPU kernel has a
   CPU version, and the two must agree exactly.
5. **GPU paths are judged against our own saturated CPU path** and ship only when they beat
   it; the end-to-end numbers in the README are against sarek.

What we learned along the way, from reference tools that do not reproduce themselves to
memory fragmentation that costs more than a kernel rewrite saves, is in
[LEARNINGS.md](LEARNINGS.md).

## Repository map

| Path | What it holds |
|---|---|
| `crates/nomics` | the `nomics` binary: `run` (FASTQ → VCF) and per-stage commands |
| `crates/nomics-prep`, `-align`, `-markdup`, `-bqsr`, `-hc`, `-joint` | one crate per sarek stage |
| `crates/nomics-io` | BGZF, inflate/deflate, BAM, CRAM, VCF, indexes |
| `crates/nomics-gpu`, `-mem`, `-simd` | CUDA/HIP/Metal kernels behind a C ABI, huge-page buffers, NEON kernels |
| `crates/nomics-gate` | the comparison tools behind every gate |
| `crates/nomics-qc` | sarek's default QC reports (`nomics run --reports`) |
| `crates/nomics-somatic` | the Mutect2 tumour-normal chain |
| `crates/nomics-quant`, `-count`, `-solo` | experimental RNA-seq and single-cell ports |
| `docs/` | methodology, gates, per-tool specs, design notes, research |
| `bench/` | measured results per stage |
| `community/` | hardware evidence registry, sealed benchmark reports and generated leaderboard |
| `packaging/` | release guide and Homebrew formula template |
| `reference/` | how the sarek goldens were produced, oracles, samplesheets |
| `scripts/` | gate and benchmark drivers |
