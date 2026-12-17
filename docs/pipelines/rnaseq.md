# Bulk RNA-seq (`bmb rnaseq`)

`bmb rnaseq` reproduces nf-core/rnaseq 3.27.0 with `--aligner star_salmon` (GENCODE mode, BBSplit
skipped) in one process. It runs Trim Galore 2.3.0 with FastQC, STAR 2.7.11b two-pass alignment with
`TranscriptomeSAM`, Salmon 2.7.0, tximport, Picard 3.5.0 MarkDuplicates, samtools 1.24, UCSC
bigWig, RSeQC 5.0.4, dupRadar 1.38.0 and featureCounts 2.1.1. No BAM is written between stages.

Status: **gated on DGX Spark and Apple Silicon (M5 Ultra), with documented residuals.** "Matches"
means a published file is byte-identical to the reference's file, or identical under a normalization written in
[GATES.md](../GATES.md) (for example, gzip decoded, or command-line provenance removed). BAMs are
compared by records and header.

Commands below assume `bmb` is on your `PATH`, for example `target/release/bmb` from
[Getting started](../GETTING-STARTED.md).

## What you need

- **Hardware.** Gated on a Mac Studio (M5 Ultra) with Metal and CPU STAR seeding, and on NVIDIA
  DGX Spark with CUDA and CPU seeding. The Spark gates ran on an earlier build, and the CUDA path
  has not been rerun since. GPU seeding needs a `--features metal` or `--features cuda` build.
  Other builds run STAR on the CPU.
- **Reads.** Paired-end FASTQs (`.fastq` or `.fastq.gz`). Single-end samples are rejected.
- **Samplesheet (optional).** The nf-core/rnaseq CSV with columns `sample,fastq_1,fastq_2,strandedness`.
  Rows that share a `sample` are lanes; they are concatenated in row order and must agree on
  strandedness. Strandedness is `auto`, `unstranded`, `forward` or `reverse`.
- **Reference.** A genome FASTA, a GTF (either may be gzipped) and a STAR 2.7.11b genome index.
  `bmb` filters the GTF and derives the gene BED itself, as nf-core/rnaseq does.
  It does not build STAR indexes. The gated runs used the GRCh38 primary-assembly FASTA, the
  GENCODE v49 primary-assembly GTF, and an index built by stock STAR 2.7.11b
  (`--runMode genomeGenerate`) from those two files with `--sjdbOverhang 100`.
  The full `genomeGenerate` command line is not published yet. The simplest way to get a
  matching index is to let nf-core/rnaseq 3.27.0 build it once from the same FASTA and GTF.
  On GRCh38 the index is about 30 GB on disk ([STAR spec](../spec/star.md)).
- **Memory.** On 20 million read pairs the in-memory run peaked at 62.4 GiB (CPU) and 63.9 GiB
  (GPU) on the Mac Studio. With 93 million pairs, where spill is on, it peaked at 54.4 GiB (CPU)
  and 57.8 GiB (GPU). `--spill` brought the 20-million-pair GPU run on the Spark to 43.1 GiB.
  Spill turns on automatically when a sample's FASTQs exceed 4 GiB. Scratch files go to the system temporary directory (`TMPDIR`).

## Run it

One sample:

```bash
bmb rnaseq \
  --sample S1 \
  --r1 /path/to/S1_R1.fastq.gz --r2 /path/to/S1_R2.fastq.gz \
  --genome-dir /path/to/star_2.7.11b_index \
  --fasta /path/to/GRCh38.primary_assembly.genome.fa \
  --gtf /path/to/gencode.v49.primary_assembly.annotation.gtf \
  --outdir /path/to/rnaseq-out
```

A cohort from an nf-core samplesheet (each row carries its own strandedness, so `--sample`,
`--r1`, `--r2` and `--strandedness` are not used):

```bash
bmb rnaseq \
  --samplesheet /path/to/samplesheet.csv \
  --genome-dir /path/to/star_2.7.11b_index \
  --fasta /path/to/GRCh38.primary_assembly.genome.fa \
  --gtf /path/to/gencode.v49.primary_assembly.annotation.gtf \
  --outdir /path/to/rnaseq-out
```

Common variants:

| Flag | Effect |
|---|---|
| `--strandedness reverse` | Set the protocol in single-sample mode (default `auto`, see below) |
| `--no-gpu` | CPU STAR seeding in a GPU build. Output is identical to the GPU path |
| `--spill` / `--no-spill` | Force disk spill to bound memory, or keep everything in memory |
| `--skip-qc` | Skip FastQC, featureCounts, bigWig, RSeQC and dupRadar |
| `--emit-star-bams` | Also publish STAR's unsorted genomic and transcriptome BAMs |
| `--threads N`, `--batch-size N` | Worker threads; read pairs per STAR batch |

`auto` uses nf-core's rule: forward or reverse when at least 80% of Salmon's uniquely mapped pairs
point that way, otherwise unstranded. nf-core measures this on a sample of 1 million reads and `bmb`
on all of them, so a library within sampling error of 80% can come out differently. Set the protocol
if you know it.

## Outputs

The layout follows nf-core/rnaseq's `star_salmon` results tree:

```text
rnaseq-out/
  fastqc/raw/, fastqc/trim/       fastqc_data.txt and summary.txt of each report, in a folder and a zip
  trimgalore/                     *_trimming_report.txt
  star_salmon/
    log/<sample>.Log.final.out, <sample>.SJ.out.tab
    <sample>/quant.sf, quant.genes.sf, lib_format_counts.json, aux_info/
    <sample>/cmd_info.json, aux_info/meta_info.json
    <sample>/libParams/flenDist.txt, logs/salmon_quant.log
    salmon.merged.*.tsv           all ten gene and transcript tables (tximport)
    salmon.merged.{gene,transcript}.SummarizedExperiment.rds
    <sample>.markdup.sorted.bam, .bai
    picard_metrics/               MarkDuplicates metrics
    samtools_stats/               stats, flagstat, idxstats
    bigwig/, rseqc/, dupradar/, featurecounts/
```

The Salmon reports record the staged filenames, fragment-length distribution, alignment
and quantification counts, and run timing and peak memory. The two RDS files contain the
merged assays and sample and feature metadata. In single-sample mode, sample metadata
uses the read paths as given and keeps the requested strandedness, including `auto`.
The RDS files need plain ASCII tables and text gene IDs. If yours differ, `bmb` prints a
warning and leaves those files out. All other outputs are still written.

Trimmed FASTQs stay in memory and are not published. StringTie and the MultiQC report are not
produced, nor are FastQC's HTML pages and images or the PDF plots. To make the MultiQC report
yourself, run MultiQC on the output folder with nf-core/rnaseq's own `multiqc_config.yml`.

Salmon runs alongside the BAM and QC steps. If it fails, the command fails too, but BAM and QC
files that were already finished stay in the output folder.

## Check it

- **The gate.** Each output's reference, rule and evidence is in
  [GATES.md: RNA-seq end-to-end](../GATES.md#rna-seq-end-to-end-nf-corernaseq-3270---aligner-star_salmon).
  `--spill` against in-memory parity is in
  [RNA-seq spill parity](../GATES.md#rna-seq-spill-parity).
- **The reference runs.** Pipeline revision, profile, container images and inputs are in
  [RNA-GOLDENS.md](../../reference/RNA-GOLDENS.md). The latest gate results are in
  [rnaseq-final-spark.md](../validation/rnaseq-final-spark.md).
- **Your own data.** Run nf-core/rnaseq 3.27.0 with the same settings, then compare the two trees
  file by file. Every golden file gets a verdict row (`bytes`, `gz-bytes`, `records`, `DIFF`,
  `MISSING`), and BAM records are read through `samtools`:

```bash
python3 -I scripts/rnaseq_val_compare.py /path/to/nfcore/results /path/to/rnaseq-out > table.tsv
```

Run STAR at one thread in the reference (`STAR_ALIGN` with one CPU) if you want to compare
order-dependent outputs. With more threads, the reference's own BAM record order and primary
alignments change from run to run. `bmb bench` and `bmb verify` cover germline only today.

## Limits and known residuals

- **dupRadar fit.** The two printed coefficients differ from the 8th significant digit on, about
  as much as they do between two reference runs on GM12878. The reference's
  values depend on R's glibc math and OpenBLAS's threaded reduction order; the port uses portable
  math. Measured residuals are pinned in [rnaseq-residuals](../validation/rnaseq-residuals/), and
  the trace is in [RNA-seq exactness diagnostics](../GATES.md#rna-seq-exactness-diagnostics).
- **Trimmed FastQC duplication levels.** Printed percentages can differ in the last digits. The
  reference's fastqc-rust 1.0.1 varies across its own runs here.
- **RSeQC junction saturation.** The reference shuffles without a seed. The 100% endpoint matches
  exactly; the 19 partial points differ. Seeded replays of the stock script match all 20 points.
- **Multi-threaded STAR.** The reference breaks multi-mapper ties by worker completion order, so
  its BAM differs between its own runs. `bmb` CPU and GPU runs are record-identical to each other,
  and match single-thread STAR record for record on tier0 (a 460,325-pair chr20–22 test set).
- **Command lines.** featureCounts' comment line records the stock six-CPU command (`-T 6`) and
  is compared after path-only normalization. `aux_info/fld.gz` matches after decompression only.
- **Platform math.** Salmon and tximport call the system `exp` and `ln`, so the byte comparisons
  depend on the platform's libm.
- **Scope.** Paired-end reads only. Gated on GRCh38 with GENCODE v49. A single 12-thread cohort
  reference run matched 77 of 104 files, including all ten merged tables; multi-threaded STAR order
  limits that comparison.

## Measured

On one Mac Studio (M5 Ultra), with input files not cached, against stock nf-core/rnaseq on the same
machine:

- **GM12878, 93 million pairs: 170 s on the CPU, 160 s with the GPU,** against 6,184–6,273 s.
- **NA12716, 20 million pairs: 36.3 s on the CPU, 34.3 s with the GPU,** against 1,921–1,956 s,
  or 870 s for stock with its reference files ready-made and no host file share (24×).

Stock ran its containers in a Linux VM, one sample at a time. What that means for the comparison,
and every output file, is in [rnaseq-mac-studio.md](../validation/rnaseq-mac-studio.md).

On one DGX Spark with an earlier build, NA12716 at 20 million read pairs, against 43–45 minutes for
the nf-core reference:

- **210.4 s GPU / 255.3 s CPU**, warm-cache medians, measured before the review fixes.
- **260.9 s GPU / 291.4 s CPU** with inputs evicted, one run per arm after the review fixes. This
  rerun matched 42 of 43 reference-stable files; the dupRadar fit is the remaining difference.

Full tables, cache states and peak memory: [RESULTS.md](../../RESULTS.md#rna-seq-nf-corernaseq-3270---aligner-star_salmon).
Status of every product: [STATUS.md](../STATUS.md).
