# Running bmb

The [README](../README.md#quick-start) gets a build working. This page covers the options you
reach for next: output formats, tuning by hand, and fitting runs onto smaller machines.
`bmb run --help` is the complete list.

## Inputs

- `--reference` is a directory laid out like iGenomes `GATK.GRCh38`. dbSNP and the BQSR
  known sites are found inside it unless you pass `--dbsnp` or `--known-sites`.
  It may instead be a FASTA file with `.fai` and `.dict` beside it; then `--dbsnp` and
  `--known-sites` are required, and `--bwa-index` names the BWA index prefix if it isn't
  at `<fasta>.64` or `<fasta>`. Only the iGenomes GRCh38 files are supported either way; see
  [the germline guide](pipelines/germline.md#flat-fasta-reference).
- `--targets` is the BED that sarek gets as `--intervals`: the calling regions for a genome,
  or the capture kit's targets for an exome.
- `--sample` is the read-group `SM` and VCF sample name (sarek's `<patient>_<sample>`), and
  `--prefix` is the published file prefix and library name (sarek's samplesheet `sample`).
  Both are required.
- Multi-lane input: repeat `--fastq1`/`--fastq2` once per lane, with `--lane` names in
  samplesheet order.

## Output modes

By default, `bmb run` runs the **fused VCF-only hot path** (`--alignments none`): exact
FASTQ → VCF/GVCF output with no intermediate chunk FASTQs, chunk BAMs, `md` or `recal`
alignment files. On whole genomes (`> 16 GiB` gzipped FASTQ or `--spill-prep`), MarkDuplicates
writes a transient internal `.nspill` stream (deleted after HaplotypeCaller), builds BQSR
tables in pass 2, and streams `ApplyBQSR` on the fly directly into HaplotypeCaller.

Opt in to published alignment files or diagnostic stage-boundary artifacts when needed:

| bmb | sarek | Effect |
|---|---|---|
| *(default)* `--alignments none` | — | Fused FASTQ → VCF only; no intermediate alignment files |
| `--alignments bam` (or `--save-output-as-bam true`) | `--save_output_as_bam` | Publish `md.bam`, `recal.bam`, metrics and recalibration table |
| `--alignments cram` (or `--save-output-as-bam false`) | default (no `--save_output_as_bam`) | Publish CRAM instead of BAM for duplicate-marked and recalibrated alignments |
| `--save-mapped true` | `--save_mapped` | Publish per-chunk sorted BAMs in `mapped/` |
| `--write-intermediates` | diagnostic / gate mode | Publish all stage-boundary artifacts (chunk FASTQs, chunk BAMs, `md.bam`, `recal.bam`, metrics, recalibration table). Rejected with `--alignments none` |
| `--emit-gvcf` | `--joint_germline` | GVCF with reference-confidence blocks and single-sample `joint_germline.vcf.gz` |
| `--reports` (`--wes` for exomes) | default QC | fastp, FastQC text, samtools stats, mosdepth, bcftools and vcftools reports in sarek's layout (fused in-flight across all alignment modes; whole run only). With `--alignments none` or `bam` the alignment reports are the ones sarek writes with `--save_output_as_bam` (`.bam.stats`, BAM semantics); CRAM-mode report parity is not yet gated on a full tier ([GATES.md](GATES.md)) |

## Hardware profiles

`--profile auto` applies the profile `bmb doctor` selects; `bmb doctor --list-profiles`
shows the built-in ones (`crates/bmb/profiles/`). A profile only fills in defaults:
explicit flags and environment variables win.

With a profile and no `--dense-sa-cache`, the dense suffix-array cache is built under
`--outdir` on first use. To build it once and share it across runs, pass a fixed path:

```bash
target/release/bmb run --profile auto --dense-sa-cache /path/to/sa2.GRCh38.nsa ...
```

## Tuning by hand

### File-backed HaplotypeCaller

File-backed HaplotypeCaller runs up to four interval groups at once on hosts with
at least 256 GiB of effective memory and up to two otherwise. On Linux this
is bounded by the detected cgroup memory limit. The cgroup v1 probe also uses
the inherited limit from `memory.stat`. Cgroup v2 exposes limits only for visible
ancestors. If a cgroup v2 ancestor with a memory limit is hidden, set
`BMB_HC_OVERLAP_DEPTH` to a positive integer to override the RAM-based default.
HaplotypeCaller logs the selected depth and reason. `BMB_HC_OVERLAP=0` forces
depth 1, with read-ahead.
`BMB_HC_GROUP_THREADS` sets the worker budget per group and defaults to
`--threads`. `BMB_TIMING=1` logs per-group times and process CPU use.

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

The Smith–Waterman dump (`BMB_DUMP_SW`) writes calls in the order they acquire
the dump lock. The global cap (`BMB_DUMP_SW_MAX`, default 2,000,000) therefore
makes both the captured subset and its order schedule-dependent. The PairHMM dump
(`BMB_DUMP_PAIRHMM`) writes complete batches in the order they acquire its dump
lock. For ordered HC captures, set depth 1 and one worker per group. Select the CPU
PairHMM so that GPU-routed batches do not bypass the CPU dump hook.

```bash
BMB_HC_OVERLAP_DEPTH=1 BMB_HC_GROUP_THREADS=1 BMB_GPU=0 \
  BMB_DUMP_SW=sw.bin BMB_DUMP_PAIRHMM=pairhmm.bin \
  target/release/bmb hc --threads 1 ...
```

### DGX Spark (CUDA)

The published Spark runs turn on GPU seeding with a dense suffix array sampled every two
positions, which is what the `nvidia-spark-gb10` profile sets:

```bash
BMB_GPU_SEED=1 target/release/bmb run \
  --fastq1 sample_R1.fastq.gz --fastq2 sample_R2.fastq.gz \
  --reference /path/to/GATK.GRCh38 \
  --targets wgs_calling_regions_noseconds.hg38.bed \
  --dense-sa-cache /path/to/sa2.GRCh38.nsa --dense-sa-interval 2 \
  --sample HG002 --prefix HG002 --outdir out/
```

CUDA builds look for `nvcc` at `/usr/local/cuda/bin/nvcc` (override with `BMB_NVCC`) and
compile kernels for `sm_121`, the GB10 (override with `BMB_CUDA_ARCH`).

### Apple Silicon (Metal)

Build with `--features metal`. If the Metal toolchain component is missing, install it with
`xcodebuild -downloadComponent MetalToolchain`. For Metal alignment set
`BMB_GPU_SEED=1 BMB_GPU_EXTEND=fused`.

On a memory-constrained Mac:

- `--dense-sa-interval 0` uses BWA's original suffix array and needs no dense cache.
- `--spill-prep` aligns from chunks written to disk instead of memory (automatic when the
  gzipped FASTQs total over 16 GiB).
- On hosts with at most 32 GiB, a single-group HaplotypeCaller run reads its BAM one contig
  at a time: same bytes, lower peak memory. `BMB_HC_PER_CONTIG=1` or `=0` overrides it.

The `apple-metal-compact` profile sets all of these. Measurements on a 24 GB M4 Pro are in
[bench/metal.md](../bench/metal.md#m4-pro-on-macos-273).

### AMD RDNA (HIP/ROCm)

Build with `--features hip`; `BMB_HIPCC` and `BMB_HIP_ARCH` (default `gfx1150`)
select the compiler and target. Packages, defaults and measurements are in [HIP.md](HIP.md).

## Startup checks

`bmb selftest` checks the premises a run depends on: that this binary was not
miscompiled by a known compiler bug (rustc 1.98.1 under 256-bit SVE gets one sum wrong),
that host buffers are huge-page backed, and that the GPU reads them in place. Run it after
changing toolchains or machines.

## Reproducing the published numbers

Generating your own sarek goldens and gating against them is described in
[REPRODUCE.md](../REPRODUCE.md).
