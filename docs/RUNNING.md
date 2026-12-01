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
