# RNA variant calling (`bmb rnavar`, `bmb split-n-cigar`)

`bmb rnavar` runs nf-core/rnavar 1.3.0's short-variant chain in one process: STAR 2.7.11b two-pass
alignment, coordinate sort and MarkDuplicates, then GATK 4.6.2.0 SplitNCigarReads,
BaseRecalibrator and ApplyBQSR, HaplotypeCaller and VariantFiltration. `bmb split-n-cigar` is GATK
4.6.2.0 SplitNCigarReads on its own, for any coordinate-sorted RNA-seq BAM.

Status: **gated on DGX Spark against a hand-run STAR, samtools and GATK 4.6.2.0 chain; a stock
nf-core/rnavar 1.3.0 run is still outstanding.** "Matches" means BAM records are identical in file
order and headers are identical apart from `@PG` lines and STAR's `@CO` command line, the
recalibration table is byte-identical, and VCF records and headers are identical apart from
`##GATKCommandLine`. Standalone SplitNCigarReads matches GATK record for record, and its index
matches htsjdk's.

Commands below assume `bmb` is on your `PATH`, for example `target/release/bmb` from
[Getting started](../GETTING-STARTED.md).

## What you need

- **Hardware.** Gated on NVIDIA DGX Spark. GPU STAR seeding needs a `--features cuda` build;
  HaplotypeCaller uses CPU PairHMM unless you pass `--hc-gpu`. No other platform has been gated
  for this pipeline yet.
- **Input, one of:** FASTQs (`--r1`, plus `--r2` for paired-end; plain or gzipped), a
  coordinate-sorted MarkDuplicates BAM (`--bam`), or a BAM already through SplitNCigarReads
  (`--split-bam`). One sample per run.
- **Reference.** A genome FASTA, a GTF, and for FASTQ input a STAR 2.7.11b genome index (the same
  kind `bmb rnaseq` uses). The gated full-depth run used the GRCh38 primary-assembly FASTA, GENCODE
  v49, and an index built with `sjdbOverhang=100`. See [rnaseq.md](rnaseq.md#what-you-need) for how
  to get a matching index.
- **Known sites.** BQSR runs only when you pass `--known-sites` (repeatable). The gate used the
  GRCh38 Mills and 1000G gold-standard indels and dbSNP 146 from the iGenomes GATK bundle
  ([where to get it](../../REPRODUCE.md#1-inputs)), with dbSNP 146 also passed as `--dbsnp` for
  rsIDs. `--known-sites-cache PATH` writes a binary cache on first use and reuses it
  while the VCFs and contigs are unchanged.
- **Memory.** Full GRCh38 at 20 million read pairs peaked at about 50 GiB. Standalone
  `split-n-cigar` on 65 million records peaked at 34.5 GiB. `split-n-cigar` needs `<reference>.fai`.

## Run it

From FASTQs:

```bash
bmb rnavar \
  --sample S1 \
  --r1 /path/to/S1_R1.fastq.gz --r2 /path/to/S1_R2.fastq.gz \
  --genome-dir /path/to/star_2.7.11b_index \
  --fasta /path/to/GRCh38.primary_assembly.genome.fa \
  --gtf /path/to/gencode.v49.primary_assembly.annotation.gtf \
  --known-sites /path/to/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz \
  --known-sites /path/to/dbsnp_146.hg38.vcf.gz \
  --dbsnp /path/to/dbsnp_146.hg38.vcf.gz \
  --outdir /path/to/rnavar-out
```

Resume from an existing MarkDuplicates BAM (skips STAR and MarkDuplicates):

```bash
bmb rnavar --sample S1 --bam /path/to/S1.md.bam \
  --fasta /path/to/genome.fa --gtf /path/to/genes.gtf \
  --known-sites /path/to/known.vcf.gz --outdir /path/to/rnavar-out
```

Targets: `--intervals BED` wins. Otherwise the GTF's exons are merged in BAM dictionary order.
With neither, whole contigs are used.

| Flag | Effect |
|---|---|
| `--split-bam BAM` | Resume after SplitNCigarReads |
| `--skip-bqsr`, `--skip-variant-filtration` | Leave out BQSR, or emit only the raw HaplotypeCaller VCF |
| `--save-split-bam` | Also publish the SplitNCigarReads BAM and index |
| `--call-conf`, `--cluster-size`, `--cluster-window`, `--fs-filter`, `--qd-filter` | Calling and filter thresholds (defaults are nf-core/rnavar's: 20, 3, 35, 30, 2) |
| `--no-gpu`, `--hc-gpu` | CPU STAR seeding; opt in to GPU PairHMM |
| `--seq-platform`, `--threads` | `@RG PL` value (default `illumina`); worker threads (default 20) |

Standalone SplitNCigarReads:

```bash
bmb split-n-cigar -I /path/to/S1.md.bam -R /path/to/genome.fa -O /path/to/S1.split.bam
```

It also takes these options (`--refactor-cigar-string`,
`--skip-mapping-quality-transform`, `--do-not-fix-overhangs`, `--process-secondary-alignments`,
`--max-mismatches-in-overhang`, `--max-bases-in-overhang`, `--max-reads-in-memory`). It writes an
htsjdk `.bai` unless you pass `--no-index`.

## Outputs

`bmb rnavar` uses nf-core/rnavar's `preprocessing/` and `variant_calling/` layout:

```text
rnavar-out/
  preprocessing/S1/
    S1.Log.final.out, S1.SJ.out.tab               FASTQ input only
    S1.md.bam, S1.md.bam.bai, S1.md.metrics.txt   FASTQ input only
    S1.exons.bed or S1.contigs.bed                when --intervals is not given
    S1.splitncigarreads.bam, .bam.bai             with --save-split-bam
    S1.recal.table, S1.recal.bam, .bam.bai        when BQSR runs
  variant_calling/S1/
    S1.haplotypecaller.vcf.gz, .tbi
    S1.haplotypecaller.filtered.vcf.gz, .tbi      unless --skip-variant-filtration
```

## Check it

- **The gates.** [RNA variant calling](../GATES.md#rna-seq-variant-calling-with-bmb-rnavar) and
  [standalone SplitNCigarReads](../GATES.md#rna-seq-variant-preprocessing-with-standalone-splitncigarreads)
  in GATES.md give each boundary's rule and evidence.
- **The oracle.** How the reference chain was built, with container digests and the scripts that
  regenerate it (`scripts/build_splitncigar_goldens.sh`, `scripts/build_rnavar_goldens.sh`,
  `scripts/rnavar_gate.sh`), is in [rnavar.md: golden provenance](../spec/rnavar.md#4-golden-provenance).
  The latest gate run is in [rnavar-final-spark.md](../validation/rnavar-final-spark.md).
- **Your own data.** Run GATK 4.6.2.0 on the same BAM and compare SAM text in file order, and VCFs
  without the GATK command lines:

```bash
cmp <(samtools view gatk.split.bam) <(samtools view S1.split.bam)
cmp <(gzip -dc gatk.filtered.vcf.gz | grep -v '^##GATKCommandLine') \
    <(gzip -dc S1.haplotypecaller.filtered.vcf.gz | grep -v '^##GATKCommandLine')
```

## Limits and known residuals

- **No stock nf-core/rnavar run yet.** The oracle corresponds to nf-core/rnavar 1.3.0 with
  `--skip_intervallisttools`, an exon BED, BQSR on and ordinary VCF output. The stock default
  scatters into 25 interval shards and merges them; `bmb` traverses one unsplit BED, so the stock
  scatter and merge outputs are outside the gate.
- **STAR `@CO` header.** From FASTQs, the reference BAM headers carry STAR's `@CO user command
  line` and `bmb`'s do not. Every BAM record, the recalibration table and every VCF record match.
- **STAR sort order.** Stock rnavar sorts STAR's coordinate-sorted BAM again with samtools; the
  oracle sorts STAR's unsorted BAM. On the NA12716 chr20 slice the stock order still differed at
  tied positions, and four records changed duplicate status. This is a stock-parity residual.
- **`sjdbOverhang`.** Stock rnavar's default `read_length=150` passes `--sjdbOverhang 149`, which
  STAR rejects with an index built at 100. `bmb` takes the overhang from the index.
- **Stricter input checks.** The whole FASTA is validated on load, where GATK checks only the
  windows it reads. An `OQ` tag whose length differs from the read is rejected.
- **Standalone `@PG`.** GATK writes two SplitNCigarReads `@PG` lines and `bmb` writes one.
- **Full depth is a parity check.** GATK comparisons cover tier0 (a chr20–22 test set) and the
  NA12716 chr20 slice. The
  full GRCh38 run checks that CPU and GPU STAR give byte-identical outputs.

## Measured

On one DGX Spark, NA12716 at 20 million read pairs, full GRCh38, 20 threads, CPU PairHMM:

- **333.1 s with GPU STAR seeding against 379.5 s on CPU** (medians of three runs each, 1.14×). All
  six runs produced byte-identical BAMs, recalibration tables and VCFs (44,070 filtered records).
- **72.5 s** for standalone `split-n-cigar` on the same sample's 64,956,240 records.

Per-run tables: [RESULTS.md](../../RESULTS.md#rna-seq-variant-preprocessing-and-calling). Status of
every product: [STATUS.md](../STATUS.md).
