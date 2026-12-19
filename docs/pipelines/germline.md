# Germline variant calling (`bmb germline`)

`bmb germline` (alias `bmb run`) takes paired FASTQs to a VCF in one process. It has two
modes:

- **Track 1, the default, is exact.** It reproduces nf-core/sarek 3.10.0's germline path
  (fastp 1.1.0, BWA-MEM 0.7.19, MarkDuplicates, BQSR and HaplotypeCaller from GATK
  4.6.2.0) and writes VCF records identical to sarek's. It is exact on every test tier
  up to a 30× genome and on eleven datasets from seven individuals.
- **Track 2, `--caller deepvariant`, is fast but not exact.** It pairs a GPU aligner with
  a native implementation of DeepVariant 1.10.0. It is held to GIAB truth benchmarks and
  to bit-identical repeat runs instead of to sarek
  ([ADR-0001](../adr/0001-two-gate-native-pipelines.md)).

New to `bmb`? Start with [GETTING-STARTED.md](../GETTING-STARTED.md).

## What you need

- **A build for your machine.** Track 1 runs on every platform: CUDA (DGX Spark, the
  primary platform), Metal and HIP (both experimental), and CPU only. Track 2 needs a
  CUDA or Metal build.
- **Paired FASTQs**, gzip or BGZF, one pair per lane.
- **The iGenomes `GATK.GRCh38` reference directory.** See
  [Getting started, step 4](../GETTING-STARTED.md#4-get-the-reference). dbSNP and the
  BQSR known sites are read from inside it unless you pass `--dbsnp` or `--known-sites`.
  A flat FASTA also works; see [Flat FASTA reference](#flat-fasta-reference).
- **A targets BED**, the file sarek gets as `--intervals`. For a genome that is
  `Annotation/intervals/wgs_calling_regions_noseconds.hg38.bed` from the bundle. For an
  exome it is your capture kit's targets.
- **Memory:** a 30× genome peaked at 77 GB on the DGX Spark in the default mode, and at
  169 GB on a Mac Studio M5 Ultra, whose profile trades memory for speed. A 24 GiB Mac has
  run the chr20 exome slice and the 30× chr20 slice end to end with the
  `apple-metal-compact` profile; a full exome from FASTQ has not been measured there.
  Run `bmb doctor` for what fits your machine.

## Run it

```bash
bmb germline --profile auto \
  --fastq1 sample_R1.fastq.gz --fastq2 sample_R2.fastq.gz \
  --reference /path/to/GATK.GRCh38 \
  --targets /path/to/targets.bed \
  --sample PATIENT1_S1 --prefix S1 \
  --outdir out/
```

`--sample` is the VCF sample name and read-group `SM` (sarek's `<patient>_<sample>`).
`--prefix` is the file prefix and library name (sarek's samplesheet `sample`). Both are
required, and there is no default identity.

Common variants:

```bash
# Several lanes: one --fastq1/--fastq2 pair per lane, in samplesheet order.
bmb germline --profile auto \
  --fastq1 L1_R1.fastq.gz --fastq2 L1_R2.fastq.gz --lane L1 \
  --fastq1 L2_R1.fastq.gz --fastq2 L2_R2.fastq.gz --lane L2 \
  --reference /path/to/GATK.GRCh38 --targets targets.bed \
  --sample PATIENT1_S1 --prefix S1 --outdir out/

# Keep alignments as CRAM (sarek's default output), and emit a GVCF.
bmb germline ... --alignments cram --emit-gvcf

# sarek's default QC reports; add --wes for an exome.
bmb germline ... --reports --wes
```

| Flag | sarek equivalent | Effect |
|---|---|---|
| *(default)* `--alignments none` | none | Fused FASTQ → VCF. No intermediate alignment files |
| `--alignments cram` | default | Publish `md.cram` and `recal.cram` |
| `--alignments bam` | `--save_output_as_bam` | Publish `md.bam` and `recal.bam` |
| `--save-mapped true` | `--save_mapped` | Publish the per-chunk sorted BAMs in `mapped/` |
| `--emit-gvcf` | `--joint_germline` | GVCF with reference-confidence blocks, plus a single-sample `joint_germline.vcf.gz` |
| `--reports` (with `--wes` for exomes) | default QC | fastp, FastQC text, samtools stats, mosdepth, bcftools and vcftools reports in sarek's layout |
| `--write-intermediates` | none | Every stage-boundary artifact, for debugging and gating. Rejected with `--alignments none`, which publishes no `md.bam` or `recal.bam` |

[RUNNING.md](../RUNNING.md) covers hardware profiles, hand tuning and smaller machines.
`bmb germline --help` lists every flag.

## Flat FASTA reference

`--reference` may name a FASTA file instead of the iGenomes directory. Then:

- `<name>.fai` and the sequence dictionary `<stem>.dict` (GATK's naming: `genome.fa` →
  `genome.dict`) must sit beside the FASTA.
- The BWA index is found at `<fasta>.64.*`, then `<fasta>.*`. Pass `--bwa-index <prefix>`
  for an index elsewhere. `bmb` doesn't build BWA indexes, and stops if the index has an
  `.alt` file (no ALT-aware alignment).
- `--dbsnp` and at least one `--known-sites` are required: there is no bundle to take them
  from. To match a directory run, pass the bundle's three files in sarek's order: dbSNP,
  `beta/Homo_sapiens_assembly38.known_indels.vcf.gz`,
  `Mills_and_1000G_gold_standard.indels.hg38.vcf.gz`.

```bash
bmb germline --profile auto \
  --fastq1 sample_R1.fastq.gz --fastq2 sample_R2.fastq.gz \
  --reference /data/ref/genome.fa --bwa-index /data/ref/bwa/genome.fa \
  --dbsnp /data/ref/dbsnp.vcf.gz \
  --known-sites /data/ref/dbsnp.vcf.gz --known-sites /data/ref/known_indels.vcf.gz \
  --targets targets.bed --sample PATIENT1_S1 --prefix S1 --outdir out/ --plan
```

For both layouts, preflight checks the FASTA header positions and sequence boundaries,
then compares ordered names and lengths in the FASTA index, dictionary and selected
BWA `.ann`, including cumulative BWA offsets. Resume steps only check the files
they consume. These checks cannot detect a base substitution or a different binary
index with the same metadata. Verify file digests against a trusted manifest for that.

The layout changes only where the files are read from. With the same iGenomes GRCh38 files
renamed into a flat layout, the VCF is byte-identical to a directory run; a synthetic
fixture test checks this. Any other FASTA, GRCh38 build or species is untested: the run
is not exact and not gated, and `bmb verify` still uses the iGenomes directory. The
read-group `DS` and the alignment headers name the FASTA path, so pass `--read-group-ds`
when comparing BAM or CRAM headers with a sarek run.

## Check the run plan

Add `--plan` to the germline command to open its required input files, check sample and prefix names, parse the targets and check the reference layout. The plan uses the same profile and routing as the run. Add `--json` for a `bmb.plan/1` object on stdout. The command creates no output directories, files or caches.

A ready plan lists the stages and expected output locations. Peak RSS is a workload estimate when the selected doctor fit profile has a matching measurement. Timing is reported as “no estimate” when there is no matching measurement. The exit code is 0 for ready, 3 for invalid input, or 4 when a required resource is unavailable. [Exit codes](../EXIT-CODES.md)

The plan and `run.json` keep their existing schema versions and `backend` fields.
Use these additional fields to distinguish intent from execution:

- `requested_backend` records `auto`, a profile backend, or a CPU or GPU request
  from runtime settings. DeepVariant requires `gpu`.
- `planned_backend` records the preflight choice, or `null` before selection.
- `observed_backend` is `null` for plans and when execution is unknown. A GPU name
  such as `metal` means at least one production GPU batch succeeded. Other stages
  can still use the CPU. A completed GATK run with no such batch reports `cpu`.
- `fallback_reason` is normally `null`. It can indicate a CPU-only build,
  an unavailable GPU, a stage or configuration override, or no observed GPU work.
  A small workload can finish without dispatching a GPU batch.
- `verification` stays `not-run` and `verification_scope` is `none`. A completed
  run alone establishes no agreement with a reference run.

## Outputs

Files land directly in `--outdir`:

| File | When |
|---|---|
| `<prefix>.haplotypecaller.vcf.gz` | Track 1, unless `--emit-gvcf` |
| `<prefix>.haplotypecaller.g.vcf.gz` and `joint_variant_calling/joint_germline.vcf.gz` | `--emit-gvcf`, in place of the VCF above |
| `<prefix>.md.cram`, `<prefix>.recal.cram` and their `.crai` | `--alignments cram` |
| `<prefix>.md.bam`, `<prefix>.recal.bam` | `--alignments bam` |
| `reports/` | `--reports`, in sarek's directory layout |
| `mapped/`, `prep/`, `<prefix>.md.metrics`, `<prefix>.recal.table` | `--save-mapped` or `--write-intermediates` |
| `stages.tsv` | Wall time per stage for a completed GATK run |
| `run.json` | Run metadata on success or failure, including inputs and outputs with sizes, stage timings, peak RSS in bytes, selected hardware profile and the exit code. Disable it with `--no-run-json`. |
| `<prefix>.deepvariant.vcf.gz` and `.tbi` | `--caller deepvariant` |

### Reusing an output directory

A run stops with exit code 3, before any work, in these cases. `--plan` reports them too.

- **Another mode's outputs are there.** For example, a default run in a directory that holds
  this prefix's gVCF or CRAMs would leave them beside the new VCF as if they matched it. Use
  another `--outdir`, or remove the files the message lists. Running the same mode again
  replaces its own outputs. `reports/` and `mapped/` aren't checked.
- **`--resume-from hc` with other inputs.** The recalibrated reads were filtered and
  recalibrated for one `--targets` BED, reference and set of known sites. To change the
  targets or known sites, use `--resume-from bqsr`. To change the reference, start from the
  FASTQs. Reads recalibrated by an older `bmb` have no record of their inputs, so they also
  need `--resume-from bqsr`.
- **`--resume-from bqsr` or `hc` after a rerun that failed early.** The reads in the directory
  are still the previous run's. Rerun from the FASTQs, or remove `<prefix>.restarted` to
  resume the previous run.

A resume doesn't read the FASTQs, so it can't tell whether `--fastq1` and `--fastq2` still
name the files the alignments came from.

The VCF header is identical to sarek's apart from `##GATKCommandLine`, which records the
command that ran.

The summary schema is `bmb.run/1`. On failure, the summary records the failing stage and error when the output destination can be written. Output sizes cover files created or updated in the run directory. The summary records `verification: "not-run"`. Use `bmb verify` to establish reference parity.

## Check it

- `bmb bench --tier quick` runs the whole pipeline on a synthetic mini-genome and checks
  41 artifacts against sarek's digests. It takes seconds and needs no downloads.
- `bmb verify` runs pinned sarek 3.10.0 next to `bmb` on a slice of your own reads and
  compares every artifact (Linux and Docker). See [VERIFY.md](../VERIFY.md).
- To reproduce the published runs on the public HG002 data, see
  [REPRODUCE.md](../../REPRODUCE.md). The 30× digest manifest ships in `reference/`, so
  you can check the headline genome without running sarek.

## Native DeepVariant (Track 2)

Export Google's DeepVariant 1.10.0 WGS weights once. The script downloads them, converts
them, and checks each file's SHA-256. `bmb` checks them again at startup.

```bash
# Needs Python 3.9+, numpy, h5py and tensorflow
# (or run it in the google/deepvariant:1.10.0 container).
python3 scripts/export_dv110_models.py --download --outdir ~/.cache/bmb/models/dv110
```

Then run with a FASTA instead of the reference directory, and no targets:

```bash
bmb germline --caller deepvariant \
  --fastq1 sample_R1.fastq.gz --fastq2 sample_R2.fastq.gz \
  --reference /path/to/GATK.GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta \
  --sample PATIENT1_S1 --prefix S1 --outdir out-dv/
```

- `--model-dir` defaults to `$BMB_DV_MODEL_DIR` or `~/.cache/bmb/models/dv110/` (`dv110_wes/` with `--wes`).
- The first run builds a 15.8 GiB minimizer index over the non-ALT GRCh38 contigs and
  caches it under `~/.cache/bmb/index/` (or `--dv-index-cache`). Later runs reuse it.
- The output is a primary-contig `.vcf.gz` with a `.tbi` (plus `.g.vcf.gz` and `.g.vcf.gz.tbi`
  when `--emit-gvcf` is passed). No BAMs are written.
- `--wes` selects the DeepVariant 1.10.0 WES weights (`multiallelic_mode=min`, no Small Model);
  `--targets <bed>` restricts read loading, candidate calling, and gVCF blocks to target intervals.
- `--bwa-mismatch-penalty`, `--reports`, `--wes --dv-pcr-filter`, and the alignment output modes
  are rejected with `--caller deepvariant`. Unsupported flags fail loudly; they are never silently ignored.
- `--dv-pcr-filter` (experimental, off by default) is for PCR-amplified WGS only. It changes `PASS` to
  `PcrHomopolymer` on heterozygous one-base indels with QUAL below 10 in a reference run of eight or
  more of the same base. No record or genotype is removed. The rule was set on HG003 (20×), where F1 on
  Metal went from 0.9838 to 0.9854. On HG004, a held-out but related sample with the same kind of
  library, it went from 0.9828 to 0.9844: precision rose from 0.9831 to 0.9870 and recall fell from
  0.9825 to 0.9818. Scores are for `PASS` calls on chromosomes 1 to 22. Leave it off for PCR-free or
  unknown libraries.
- Discrete NVIDIA GPUs with 24 GiB or more VRAM are experimental, for Track 2 only. They are
  measured on one L4 and, with an earlier build, one RTX PRO 6000 Blackwell ([RESULTS](../../RESULTS.md)),
  and by forcing discrete mode on the DGX Spark. FP8 runs on `sm_89` and newer; older cards from `sm_75` fall back
  to FP16. Track 1 runs on the CPU on those machines.

## Limits

- GRCh38 from the iGenomes GATK bundle only, as a directory or the same files in a
  [flat layout](#flat-fasta-reference). No ALT-aware alignment.
- The match is to sarek 3.10.0 as run on arm64, or on x86 with GATK's Java PairHMM.
  sarek's default x86 configuration (Intel GKL) calls about 2% of 30× records
  differently from both. See [STATUS.md](../STATUS.md#which-sarek) and
  [REFERENCE-VARIABILITY.md](../REFERENCE-VARIABILITY.md).
- Equivalence is not accuracy. Track 1 matching sarek says nothing about which caller is
  closer to the truth. Track 2's accuracy is measured against GIAB, separately.
- Metal and HIP are experimental. CRAM-mode `--reports` parity is not yet gated on a
  full tier ([GATES.md](../GATES.md)).
- Tumour-normal pairs are a separate guide: [somatic.md](somatic.md).

## Measured

One clean run each unless RESULTS.md says otherwise.

| Run | Platform | Wall time |
|---|---|---|
| 30× genome, Track 1 default fused | DGX Spark (CUDA) | 51 min 43 s, 13.2× faster than sarek on the same machine |
| 30× genome, Track 1 default fused | Mac Studio M5 Ultra (Metal, experimental) | 25 min 34 s |
| 30× HG002, Track 2 DeepVariant (warm index cache) | Mac Studio M5 Ultra / DGX Spark | 4 min 48 s / 12 min 54 s, GIAB v4.2.1 F1 0.9960 |

Every figure, with dates, hardware and method: [RESULTS.md](../../RESULTS.md).
What is gated where: [STATUS.md](../STATUS.md).
