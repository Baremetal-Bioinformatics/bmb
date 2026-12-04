# Running nomics

The [README](../README.md#quick-start) gets a build working. This page covers the options you
reach for next: output formats, tuning by hand, and fitting runs onto smaller machines.
`nomics run --help` is the complete list.

## Inputs

- `--reference` is a directory laid out like iGenomes `GATK.GRCh38`. dbSNP and the BQSR
  known sites are found inside it unless you pass `--dbsnp` or `--known-sites`.
- `--targets` is the BED that sarek gets as `--intervals`: the calling regions for a genome,
  or the capture kit's targets for an exome.
- `--sample` is the read-group `SM` and VCF sample name (sarek's `<patient>_<sample>`), and
  `--prefix` is the published file prefix and library name (sarek's samplesheet `sample`).
  Both are required.
- Multi-lane input: repeat `--fastq1`/`--fastq2` once per lane, with `--lane` names in
  samplesheet order.

## Outputs that mirror sarek options

| nomics | sarek | Effect |
|---|---|---|
| `--emit-gvcf` | `--joint_germline` | GVCF with reference-confidence blocks, for `nomics joint` |
| `--save-output-as-bam false` | default (no `--save_output_as_bam`) | CRAM instead of BAM for the duplicate-marked and recalibrated files |
| `--save-mapped false` | default (no `--save_mapped`) | Don't publish the per-chunk sorted BAMs |
| `--reports` (`--wes` for exomes) | default QC | fastp, FastQC text, samtools stats, mosdepth, bcftools and vcftools reports in sarek's layout; BAM output and a whole run only |

nomics defaults to BAM output and published chunk BAMs, which is the configuration the
headline runs were measured in.

## Hardware profiles

`--profile auto` applies the profile `nomics doctor` selects; `nomics doctor --list-profiles`
shows the built-in ones (`crates/nomics/profiles/`). A profile only fills in defaults:
explicit flags and environment variables win.

With a profile and no `--dense-sa-cache`, the dense suffix-array cache is built under
`--outdir` on first use. To build it once and share it across runs, pass a fixed path:

```bash
target/release/nomics run --profile auto --dense-sa-cache /path/to/sa2.GRCh38.nsa ...
```

## Tuning by hand

### File-backed HaplotypeCaller

File-backed HaplotypeCaller runs up to four interval groups at once on hosts with
at least 256 GiB of effective memory and up to two otherwise. On Linux this
is bounded by the detected cgroup memory limit. The cgroup v1 probe also uses
the inherited limit from `memory.stat`. Cgroup v2 exposes limits only for visible
ancestors. If a cgroup v2 ancestor with a memory limit is hidden, set
`NOMICS_HC_OVERLAP_DEPTH` to a positive integer to override the RAM-based default.
HaplotypeCaller logs the selected depth and reason. `NOMICS_HC_OVERLAP=0` forces
depth 1, with read-ahead.
`NOMICS_HC_GROUP_THREADS` sets the worker budget per group and defaults to
`--threads`. `NOMICS_TIMING=1` logs per-group times and process CPU use.

- **Call inputs** hold a BAM record set per active group, with one completed input
  read ahead. Each active group also holds its own traversal and calling state.
- **Collector buffers** hold BAM records already encountered for later groups.
  Groups with overlapping padded intervals can retain copies of the same reads.
  The depth limits active calls, so the collector can still accumulate records
  for several groups.
- **Results** from completed calls wait for earlier groups before they are added to
  the output record vector. A slow early group can leave several later results
  buffered. Multi-group VCF and gVCF open the destination after all groups succeed.

On wgs30, measured peak RSS was 87 GB at depth 2 and about 138 GB at depth 4.
The measurements include the inputs, collector buffers, and results above.

The Smith–Waterman dump (`NOMICS_DUMP_SW`) writes calls in the order they acquire
the dump lock. The global cap (`NOMICS_DUMP_SW_MAX`, default 2,000,000) therefore
makes both the captured subset and its order schedule-dependent. The PairHMM dump
(`NOMICS_DUMP_PAIRHMM`) writes complete batches in the order they acquire its dump
lock. For ordered HC captures, set depth 1 and one worker per group. Select the CPU
PairHMM so that GPU-routed batches do not bypass the CPU dump hook.

```bash
NOMICS_HC_OVERLAP_DEPTH=1 NOMICS_HC_GROUP_THREADS=1 NOMICS_GPU=0 \
  NOMICS_DUMP_SW=sw.bin NOMICS_DUMP_PAIRHMM=pairhmm.bin \
  target/release/nomics hc --threads 1 ...
```

### DGX Spark (CUDA)

The published Spark runs turn on GPU seeding with a dense suffix array sampled every two
positions, which is what the `nvidia-spark-gb10` profile sets:

```bash
NOMICS_GPU_SEED=1 target/release/nomics run \
  --fastq1 sample_R1.fastq.gz --fastq2 sample_R2.fastq.gz \
  --reference /path/to/GATK.GRCh38 \
  --targets wgs_calling_regions_noseconds.hg38.bed \
  --dense-sa-cache /path/to/sa2.GRCh38.nsa --dense-sa-interval 2 \
  --sample HG002 --prefix HG002 --outdir out/
```

CUDA builds look for `nvcc` at `/usr/local/cuda/bin/nvcc` (override with `NOMICS_NVCC`) and
compile kernels for `sm_121`, the GB10 (override with `NOMICS_CUDA_ARCH`).

### Apple Silicon (Metal)

Build with `--features metal`. If the Metal toolchain component is missing, install it with
`xcodebuild -downloadComponent MetalToolchain`. For Metal alignment set
`NOMICS_GPU_SEED=1 NOMICS_GPU_EXTEND=fused`.

On a memory-constrained Mac:

- `--dense-sa-interval 0` uses BWA's original suffix array and needs no dense cache.
- `--spill-prep` aligns from chunks written to disk instead of memory (automatic when the
  gzipped FASTQs total over 16 GiB).
- On hosts with at most 32 GiB, a single-group HaplotypeCaller run reads its BAM one contig
  at a time: same bytes, lower peak memory. `NOMICS_HC_PER_CONTIG=1` or `=0` overrides it.

The `apple-metal-compact` profile sets all of these. Measurements on a 24 GB M4 Pro are in
[bench/metal.md](../bench/metal.md#m4-pro-on-macos-273).

### AMD RDNA (HIP/ROCm)

Build with `--features hip`; `NOMICS_HIPCC` and `NOMICS_HIP_ARCH` (default `gfx1150`)
select the compiler and target. Packages, defaults and measurements are in [HIP.md](HIP.md).

## Startup checks

`nomics selftest` checks the premises a run depends on: that this binary was not
miscompiled by a known compiler bug (rustc 1.98.1 under 256-bit SVE gets one sum wrong),
that host buffers are huge-page backed, and that the GPU reads them in place. Run it after
changing toolchains or machines.

## Reproducing the published numbers

Generating your own sarek goldens and gating against them is described in
[REPRODUCE.md](../REPRODUCE.md).
