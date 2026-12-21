# Somatic tumour-normal (`bmb somatic`, `bmb germline --samplesheet`)

`bmb` reproduces nf-core/sarek 3.10.0's Mutect2 tumour-normal chain with GATK 4.6.2.0: Mutect2 per
scatter group, MergeVcfs, MergeMutectStats, GetPileupSummaries, CalculateContamination,
LearnReadOrientationModel and FilterMutectCalls. There are two entry points. `bmb somatic chain`
starts from the two recalibrated BAMs. `bmb germline --samplesheet` starts from FASTQs and runs
sarek's preprocessing for both samples first.

Status: **the BAM chain is exact on two pairs (16 of 16 comparisons each). FASTQ pair mode is
experimental: gated on one pair, in one run.** "Matches" means the 16 chain comparisons pass:
per-group and merged VCF records and headers (apart from `##GATKCommandLine`), stats, F1R2
archives, the orientation-priors archive, pileup, contamination and segmentation tables, and the
filtered VCF with its filtering statistics. In pair mode, each sample must also match sarek at its
17 preprocessing boundaries.

This page is about the Mutect2 chain. `bmb` also has a native GPU caller that does not aim to match
sarek: see [DeepSomatic](#deepsomatic) at the end.

Commands below assume `bmb` is on your `PATH`, for example `target/release/bmb` from
[Getting started](../GETTING-STARTED.md).

## What you need

- **Hardware.** Gated on NVIDIA DGX Spark. A chr21 smoke gate also passed on an Apple Silicon Metal
  build ([bench/metal.md](../../bench/metal.md)). The BAM chain peaked at 5–6 GiB. FASTQ pair mode
  peaked at 54.4 GiB on an exome pair (88.5 million normal read pairs) with `--spill-prep`; an
  earlier attempt that kept that normal's reads in memory was stopped at 115 GiB.
- **Reference.** The iGenomes `GATK.GRCh38` bundle ([where to get it](../../REPRODUCE.md#1-inputs)).
  `somatic chain --reference` takes the FASTA
  file, with its `.fai` and `.dict` beside it
  (`Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta`). Pair mode's `--reference` takes the
  bundle directory, as `bmb germline` does.
- **Resources.** As sarek uses them, from the bundle's `Annotation/GATKBundle/`:
  `af-only-gnomad.hg38.vcf.gz` as both germline and pileup resource, and `1000g_pon.hg38.vcf.gz` as
  the panel of normals. The germline and pileup resources must carry `INFO/AF`.
- **For the BAM chain.** Tumour and normal recalibrated BAMs (sarek's `preprocessing/recalibrated/`)
  with different `SM` values and the reference's sequence dictionary. One BED per scatter group,
  with the file stem as the group name, matching the groups sarek's Mutect2 tasks received. Groups
  must not overlap. Pair mode splits the target BED into these groups itself and writes them to
  `intervals/`; on HCC1395 they were identical to sarek's, names and bytes.
  There is no standalone command for these yet. For a chain-only run, reuse the BEDs from a
  pair-mode run's `intervals/`, or the ones sarek's Mutect2 tasks received.
- **For pair mode.** A sarek samplesheet with exactly the columns
  `patient,sex,status,sample,lane,fastq_1,fastq_2`: one patient, one normal (`status` 0) and one
  tumour (`status` 1), `sex` `XX`, `XY` or `NA`, lanes in order. Plus the target BED that sarek gets
  as `--intervals`. Identifiers use ASCII letters, digits, `_`, `-` and `.`.

## Run it

The BAM chain:

```bash
REF=/path/to/GATK.GRCh38
bmb somatic chain \
  --tumour /path/to/tumour.recal.bam --normal /path/to/normal.recal.bam \
  --reference "$REF/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta" \
  --intervals-dir /path/to/scatter_beds \
  --panel-of-normals "$REF/Annotation/GATKBundle/1000g_pon.hg38.vcf.gz" \
  --germline-resource "$REF/Annotation/GATKBundle/af-only-gnomad.hg38.vcf.gz" \
  --pileup-resource "$REF/Annotation/GATKBundle/af-only-gnomad.hg38.vcf.gz" \
  --outdir /path/to/somatic-out
```

Instead of `--intervals-dir`, repeat `--intervals` once per group BED. `--outdir` must not exist
and its parent must. Other options: `--orientation-order` (below), `--tumour-label` and
`--normal-label` (publication names; they never change the BAM `SM`), `--keep-intermediates` to
keep per-group work files, and `--threads`.

FASTQ pair mode (experimental):

```bash
REF=/path/to/GATK.GRCh38
bmb germline --samplesheet /path/to/samplesheet.csv \
  --reference "$REF" --targets /path/to/targets.bed \
  --germline-resource "$REF/Annotation/GATKBundle/af-only-gnomad.hg38.vcf.gz" \
  --panel-of-normals "$REF/Annotation/GATKBundle/1000g_pon.hg38.vcf.gz" \
  --pileup-resource "$REF/Annotation/GATKBundle/af-only-gnomad.hg38.vcf.gz" \
  --outdir /path/to/pair-out
```

Pair mode aligns the normal with BWA mismatch penalty 4 and the tumour with 3, as sarek does. It
runs Mutect2 and never HaplotypeCaller. To match a particular sarek run, pass its recorded orders:
`--orientation-order` for LearnReadOrientationModel, and `--scatter-order` or
`--normal-scatter-order` / `--tumour-scatter-order` for the BQSR gather and merge orders.
`--write-intermediates` also publishes `md.bam`; `--save-mapped true` publishes the chunk BAMs.
`--spill-prep` aligns from disk instead of memory; it turns on by itself when the gzipped FASTQs
total over 16 GiB, and the gated exome pair used it explicitly.

## Outputs

The BAM chain publishes sarek's Mutect2 layout. With tumour label `T` and normal label `N`:

```text
somatic-out/
  variant_calling/mutect2/
    T_vs_N/T_vs_N.mutect2.vcf.gz, .vcf.gz.stats
    T_vs_N/T_vs_N.mutect2.artifactprior.tar.gz
    T_vs_N/T_vs_N.mutect2.contamination.table, T_vs_N.mutect2.segmentation.table
    T_vs_N/T_vs_N.mutect2.filtered.vcf.gz, .filtered.vcf.gz.filteringStats.tsv
    T/T.mutect2.pileups.table
    N/N.mutect2.pileups.table
  chain-timings.tsv
  work/                          with --keep-intermediates only
```

Pair mode writes the same `variant_calling/mutect2/` tree under `results/`, beside
`results/preprocessing/recalibrated/<sample>/` (`.recal.bam`, `.recal.bai`),
`results/preprocessing/recal_table/<sample>/`, `results/reports/markduplicates/<sample>/`, the scatter
BEDs in `intervals/`, and `stages.tsv`. Neither mode writes `.tbi` indexes for the Mutect2 VCFs.

## Check it

- **The gates.** [Single-command somatic chain](../GATES.md#single-command-somatic-chain),
  [second pair from BAMs](../GATES.md#second-somatic-pair-starting-from-bams) and
  [tumour-normal FASTQ orchestration](../GATES.md#tumour-normal-fastq-orchestration-bmb-run---samplesheet)
  in GATES.md give the comparisons, normalizations and runs.
- **Design and scope.** [somatic-run-design.md](../spec/somatic-run-design.md) covers pair-mode
  identity rules, publication and what is not produced. [mutect2.md](../spec/mutect2.md) and
  [mutect2-filtering.md](../spec/mutect2-filtering.md) are the caller and filter specifications.
- **Against your own sarek run.** `scripts/somatic_chain_gate.sh` makes the 16 comparisons and
  `scripts/somatic_run_gate.sh` adds each sample's preprocessing boundaries for pair mode. Both read
  a harvested golden layout (the scatter BEDs and each sarek task's directory and command), not a
  raw sarek results folder; [second pair from BAMs](../GATES.md#second-somatic-pair-starting-from-bams)
  describes the harvest step and the variables the scripts take. Both expect a fresh output
  directory.

## Limits and known residuals

- **One tumour, one matched normal.** No tumour-only Mutect2, no other Mutect2 modes, GRCh38 iGenomes
  bundle only.
- **Orientation order.** sarek feeds the F1R2 archives to LearnReadOrientationModel in the order its
  tasks finished. Without `--orientation-order`, `bmb` uses the interval-group order, and the
  priors table can then differ from sarek's in its last digits. The filtered VCF does not.
- **Pair mode is experimental.** Gated on HCC1395 in one run. Preprocessing is serial, normal then
  tumour. Output is BAM only; there is no pair resume and no CRAM input to the chain.
- **Not produced in pair mode.** The merged `sorted.bam`, `md.bai`, `.tbi` files, QC reports other
  than MarkDuplicates metrics, and Nextflow provenance. The `.recal.bai` is built by an htsjdk-style
  writer, so it differs from sarek's `.bam.bai`; it is not one of the gated outputs.
- **Individual tools.** `bmb somatic --help` also lists each GATK step as its own subcommand. The
  Mutect2 stage subcommands are marked experimental there.

## Measured

On one DGX Spark at 20 threads:

- **BAM chain: 4 min 04 s on the HCC1395 exome pair and 1 min 19 s on HCC1143**, 16 of 16 on both
  (2026-11-16, [GATES.md](../GATES.md#single-command-somatic-chain)).
- **FASTQ pair mode: 17 min 23 s on HCC1395**, peak 54.4 GiB: normal 372 s, tumour 446 s, chain
  225 s (2026-11-16).

[RESULTS.md](../../RESULTS.md) covers the other products. Status of every product:
[STATUS.md](../STATUS.md).

## DeepSomatic

`bmb somatic deepsomatic` runs Google's DeepSomatic 1.10.0 models on aligned Illumina BAMs. It is a
separate Track 2 caller ([ADR-0001](../adr/0001-two-gate-native-pipelines.md)): it is scored
against truth sets, not matched to sarek. Status: **experimental**.

It needs a GPU build of `bmb`, coordinate-sorted and indexed BAMs, a FASTA with its `.fai`, and the
exported models. Export each model once:

```bash
uv run --python 3.12 --with tensorflow --with h5py --with numpy \
  python3 scripts/export_dv110_models.py --model-type deepsomatic_wgs --download \
  --outdir ~/.cache/bmb/models/ds110_wgs
```

| Data | `--model-type` | Folder under `~/.cache/bmb/models/` |
|---|---|---|
| Whole genome, tumour and normal | `deepsomatic_wgs` | `ds110_wgs` |
| Exome, tumour and normal | `deepsomatic_wes` | `ds110_wes` |
| Whole genome, tumour only | `deepsomatic_wgs_tumor_only` | `ds110_wgs_tumor_only` |
| Exome, tumour only | `deepsomatic_wes_tumor_only` | `ds110_wes_tumor_only` |

```bash
# Tumour and matched normal
bmb somatic deepsomatic \
  --tumor-bam /path/to/tumour.bam --normal-bam /path/to/normal.bam \
  --reference /path/to/GRCh38.fasta --output /path/to/somatic.vcf.gz

# Tumour only: needs population allele frequencies; the panel-of-normals filter is optional
bmb somatic deepsomatic --tumor-only \
  --tumor-bam /path/to/tumour.bam --population-vcf /path/to/population.vcf.gz \
  --pon-filter /path/to/pon.vcf.gz \
  --reference /path/to/GRCh38.fasta --output /path/to/somatic.vcf.gz
```

Add `--wes` for exomes and `--targets` to limit calling to a BED file.

Limits:

- **Little tested.** One cell line (HCC1395), `chr1`, Metal. The CUDA path has not been run.
- **Tumour-only is much less accurate.** Whole-genome F1 is 0.7224 with a panel-of-normals filter,
  against 0.9733 with a matched normal. Without the filter, precision falls to about 0.31.
- **Illumina BAM input only.** There is no FASTQ input and no long-read somatic calling.

Scores, and a comparison with Google's own DeepSomatic, are in
[RESULTS.md](../../RESULTS.md#native-somatic-calling-bmb-somatic-deepsomatic).
