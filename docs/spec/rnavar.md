# RNA-seq variant calling specification (`nomics rnavar`)

The tool sources specify the individual stages.
- `nf-core/rnavar` v1.3.0 (`nextflow.config`, `workflows/rnavar.nf`, `conf/modules.config`)
- STAR 2.7.11b (`Parameters.cpp`, `Parameters_samAttributes.cpp`)
- GATK 4.6.2.0 / htsjdk 4.2.0 / Picard 3.4.0:
  - `SplitNCigarReads` (full spec in `docs/spec/split-n-cigar.md`)
  - `BaseRecalibrator` + `ApplyBQSR` (full spec in `docs/spec/bqsr.md`)
  - `HaplotypeCallerEngine.java` + `AssemblyBasedCallerUtils.java` (full base spec in `docs/spec/haplotypecaller.md`)
  - `VariantFiltration.java` + `VariantContext.java` + `VCFEncoder.java`

## 1. End-to-end single-process stages

`nomics rnavar` runs the short-variant chain inside one process. It publishes results under
`<outdir>/preprocessing/<sample>/` and `<outdir>/variant_calling/<sample>/`.

1. **STAR 2.7.11b two-pass alignment** (no Trim Galore, no `TranscriptomeSAM`):
   - Stock STAR defaults (`StarParams::default()`) with `--twopassMode Basic`, `--outSAMattrRGline ID:<sample> SM:<sample> PL:<seq_platform>` (`illumina` by default), `--sjdbGTFfile <gtf>`, and genomic-only BAM encoding (`NH HI AS nM RG`).
   - Uses GB10 CUDA wavefront seeding when built with `--features cuda` (unless `--no-gpu`).
   - Index is dropped immediately after Pass 2 to release ~32 GiB before downstream stages.
2. **Coordinate sort + `MarkDuplicates`**:
   - Parallel in-memory coordinate sort matching `samtools 1.24` (`(tid as u32, pos + 1, reverse_flag, ordinal)`).
   - `nomics_markdup::mark_sets_with_compat(..., MarkdupCompat::Gatk4620)`.
   - Publishes `<sample>.md.bam` and its samtools-layout index while `SplitNCigarReads` runs on the in-memory `RecordSet`.
3. **`SplitNCigarReads`** (`crates/nomics-splitncigar/`):
   - The FASTQ and `--bam` paths select reads overlapping the unpadded targets before both passes. The query uses the aligned span including `N` and the assigned position for placed unmapped reads.
   - `--intervals` takes precedence. With `--gtf` alone, the pipeline extracts exons, drops contigs absent from the BAM header, and writes merged targets in BAM dictionary order. With neither option, the split traverses the whole input and downstream stages use whole-contig targets.
   - The FASTA is normalized to uppercase ACGTN with the same code as standalone `split-n-cigar`. The RNA entry points reject non-IUPAC bases during the eager reference load.
   - Split output writes read groups before program records and comments, as htsjdk does after reading a BAM whose read group was appended by samtools.
   - `md_set` is dropped immediately once `split_set` and the concurrent `md.bam` writer finish.
   - `--save-split-bam` publishes the selected split reads with a samtools-layout index.
4. **`BaseRecalibrator` + `ApplyBQSR`** (`crates/nomics-bqsr/`):
   - The in-memory RNA path uses `--known-sites` and the target intervals. Both passes restore nonempty `OQ` before computing covariates and fall back to `QUAL` when `OQ` is absent or empty.
   - ApplyBQSR writes auxiliary tags and the header in htsjdk order. It takes the last duplicate tag and chooses each scalar integer BAM type by value. It publishes the recalibration table, recalibrated BAM and samtools-layout index.
5. **`HaplotypeCaller`** (`crates/nomics-hc/`):
   - GATK 4.6.2.0 `HaplotypeCaller` with these flags:
     - `--dont-use-soft-clipped-bases`: in `AssemblyBasedCallerUtils.finalizeRegion` (L141), `dontUseSoftClippedBases || !hasWellDefinedFragmentSize(read)` always routes to `ReadClipper.hardClipSoftClippedBases` instead of `revertSoftClippedBases`. Active-region discovery is unchanged.
     - `--standard-min-confidence-threshold-for-calling 20` (default `30.0`): `GenotypingEngine::with_calling_confidence(20.0)`. Active-region discovery uses `min(4.0, stand_call_conf)` = `4.0`, so traversal is unchanged for any `call_conf >= 4.0`.
   - Defaults to CPU PairHMM. `--hc-gpu` opts in to GPU PairHMM.
   - Emits `<sample>.haplotypecaller.vcf.gz` + htsjdk `.tbi`.
6. **`VariantFiltration`** (`crates/nomics-hc/src/variant_filtration.rs`):
   - Runs directly in memory on the `HaplotypeCaller` record vector; emits `<sample>.haplotypecaller.filtered.vcf.gz` + htsjdk `.tbi`.
   - Defaults match `nf-core/rnavar 1.3.0`: `--cluster-size 3`, `--cluster-window-size 35`, `FS > 30.0`, `QD < 2.0`.

## 2. Verified GATK 4.6.2.0 / htsjdk 4.2.0 `VariantFiltration` quirks

Confirmed directly against `VariantFiltration.java:410-510`, `VariantContext.java`, and GATK 4.6.2.0 Tier-0 (`r1 == r2`) and GRCh38 `chr20` goldens:

1. **`areClusteredSNPs` vicinity window**: fetches all SNPs on the same contig within `[pos - window, pos + window]` sorted by start position, then scans `firstIndex` while `snps[firstIndex] <= current.pos && firstIndex + (clusterSize - 1) < snps.len()`, returning `true` if `snps[firstIndex + clusterSize - 1] - snps[firstIndex] < window` (strict `<`). Because `snps[firstIndex + clusterSize - 1] >= current.pos` is not checked, any SNP within `window` to the right of an existing cluster also receives `SnpCluster`.
2. **Spanning deletions (`*`) in `VariantContext.isSNP()`**: htsjdk ignores `Allele.SPAN_DEL` (`*`) when computing variant type, so a multiallelic site like `REF=T, ALT=*,C` is classified as a `SNP` and participates in `SnpCluster` (confirmed on 5 sites on `chr22:15722074-15722103` in Tier 0). A site whose only ALT is `*` is not a SNP.
3. **Missing INFO annotations**: `missingValuesEvaluateAsFailing = false` (default), so records lacking `FS` or `QD` do not trigger those filters. Comparisons use the VCF-formatted numeric values (exact match to reading `HaplotypeCaller`'s VCF).
4. **FILTER column & header ordering**: empty filter sets become `PASS`; non-empty filter sets are deduplicated and sorted lexicographically (`BTreeSet`, e.g., `QD;SnpCluster` matching htsjdk `VCFEncoder`). Header adds `##FILTER=<ID=SnpCluster,...>`, `##FILTER=<ID=FS,Description="FS > 30.0">`, `##FILTER=<ID=QD,Description="QD < 2.0">`, `##GATKCommandLine=<ID=VariantFiltration,...>`, and `##source=VariantFiltration` in htsjdk `TreeSet` order.

## 3. Resume entry points

- `--r1 <R1> [--r2 <R2>] --genome-dir <star_idx>`: full single-process FASTQ → filtered VCF.
- `--bam <sample.md.bam>`: resume at `SplitNCigarReads → BQSR → HaplotypeCaller → VariantFiltration`.
- `--split-bam <sample.split.bam>`: resume at `BQSR → HaplotypeCaller → VariantFiltration`.

## 4. Golden provenance

The oracle uses a hand-run tool chain. For interval traversal it corresponds
to nf-core/rnavar 1.3.0 with an exon BED, `--skip_intervallisttools`, BQSR
enabled, and ordinary VCF output. The gate covers the pre-merge GATK stages.
End-to-end parity with a stock Nextflow run remains open.

- Stock STAR emits `BAM SortedByCoordinate`, then the FASTQ subworkflow
  sends that BAM through samtools sort before Picard MarkDuplicates. The
  hand-run oracle emits `BAM Unsorted` and sorts it with samtools. The
  sorter experiment holds the input alignment stream fixed and measures
  both the direct STAR sort and the stock re-sort.
  [STAR arguments](https://github.com/nf-core/rnavar/blob/1.3.0/conf/modules.config#L117-L141)
  [FASTQ alignment subworkflow](https://github.com/nf-core/rnavar/blob/1.3.0/subworkflows/nf-core/fastq_align_star/main.nf)
- Stock selects Picard 3.4.0, the same version bundled by GATK 4.6.2.0.
  [Picard module pin](https://github.com/nf-core/rnavar/blob/1.3.0/modules/nf-core/picard/markduplicates/main.nf#L4-L8)
  [GATK dependency pin](https://github.com/broadinstitute/gatk/blob/4.6.2.0/build.gradle#L55-L58)

- `nextflow.config:87` sets a default scatter count of 25, and
  `conf/modules.config:198–205` passes it to IntervalListTools. The tool is
  enabled by default and can be removed by `--skip_intervallisttools`.
  [Default](https://github.com/nf-core/rnavar/blob/1.3.0/nextflow.config#L78-L89)
  [Module arguments](https://github.com/nf-core/rnavar/blob/1.3.0/conf/modules.config#L198-L205)
  [Tool selection](https://github.com/nf-core/rnavar/blob/1.3.0/subworkflows/local/utils_nfcore_rnavar_pipeline/main.nf#L339-L351)
- With scatter disabled, `workflows/rnavar.nf:108–115,142–148` supplies
  the one complete exon interval list to SplitNCigarReads.
  `subworkflows/local/splitncigar/main.nf:20–47` runs one SplitNCigarReads
  per supplied interval file and groups the BAMs for SAMTOOLS_MERGE.
  [Workflow](https://github.com/nf-core/rnavar/blob/1.3.0/workflows/rnavar.nf#L108-L148)
  [Split subworkflow](https://github.com/nf-core/rnavar/blob/1.3.0/subworkflows/local/splitncigar/main.nf#L20-L47)
- `workflows/rnavar.nf:155–179` uses the original interval list for BQSR.
  Lines 187–208 dispatch HaplotypeCaller per interval file. Lines 228–235 use
  MergeVcfs for ordinary VCF output. The gate covers one complete BED traversal
  and the pre-merge GATK stage outputs. Parity with the 25-shard default and
  byte parity after stock merge/index steps are open.
  [BQSR and HaplotypeCaller](https://github.com/nf-core/rnavar/blob/1.3.0/workflows/rnavar.nf#L154-L208)
  [MergeVcfs](https://github.com/nf-core/rnavar/blob/1.3.0/workflows/rnavar.nf#L228-L235)

| Golden | Producer and inputs |
|---|---|
| Standalone SplitNCigarReads | [`build_splitncigar_goldens.sh`](../../scripts/build_splitncigar_goldens.sh) runs on the tier0 and NA12716_20M RNA-seq MarkDuplicates BAMs and the matching chr20–22 or primary-assembly GRCh38 FASTA. |
| Split-resume tier0 | [`build_rnavar_goldens.sh`](../../scripts/build_rnavar_goldens.sh) adds `ID:tier0 SM:tier0 PL:illumina` to the tier0 split BAM and runs the RNA calling chain twice against `chr20_22.exons.bed`. |
| OQ-altered split-resume tier0 | [`rnavar_oq_gate.sh`](../../scripts/rnavar_oq_gate.sh) appends distinct, length-matched original qualities to a deterministic subset of the tier0 split records. It runs GATK 4.6.2.0 BaseRecalibrator and ApplyBQSR with `--use-original-qualities`, checks that the QUAL-only control changes the recalibration table, and compares the table and raw recalibrated records against nomics. |
| Unrestricted split | The same maker splits the hand-run 20-thread STAR tier0 MarkDuplicates BAM without `-L`. This BAM already has a read group. |
| NA12716_20M chr20 | The same maker uses the existing unsampled chr20 slice of the NA12716_20M MarkDuplicates BAM and chr20 exon BED from `rnavar-goldens/m20/chr20_gate`. It runs SplitNCigarReads and all downstream stages with that BED. |
| Tier0 FASTQ and stock BAM-resume | [`rnavar_perturb_cases.sh`](../../scripts/rnavar_perturb_cases.sh) makes two single-thread STAR FASTQ oracles and an oracle using the hand-run 20-thread STAR MarkDuplicates BAM. All three use the exon BED for the split and downstream stages. |
| Perturbations | The same maker generates five standalone split cases and three chain cases. The altered `chain_sub50` case samples 50% of templates, adds a read group before splitting and uses `-L` on the BAM input. |

Known sites are GRCh38 Mills/1000G indels and dbSNP 146, with dbSNP 146
also supplying rsIDs. The Spark makers use local images with pulling disabled.

- GATK 4.6.2.0 and htsjdk 4.2.0 use `local/gatk4-arm64:4.6.2.0`
  (`sha256:89067a25b2a4bb1e94cd878908cd4a219e55c89b8fdc3dddd8391edf57c75eb2`).
- samtools/htslib 1.24 use `community.wave.seqera.io/library/htslib_samtools:1.24--1523e39b702f9721`
  (`sha256:d264355f7860e22043f7ac37e26313f3b31052d7e4563635d306a2e75b6c4f99`).
- STAR 2.7.11b uses `community.wave.seqera.io/library/htslib_samtools_star_gawk:79184b9cb2bfb7f7`
  (`sha256:541230b8f2e290600217aba4460956dcc6235796a4b7e48d765c8c8d6349e1fb`).

On Spark, from the repository root after building the CUDA release binary:

```bash
work=$HOME/omics/tmp/rna-final/reproduction
mkdir -p "$work"
scripts/build_splitncigar_goldens.sh "$work/split"
scripts/build_rnavar_goldens.sh "$work/split" "$work/rnavar"
scripts/rnavar_perturb_cases.sh "$work/split" "$work/rnavar" "$work/perturb"
scripts/rnavar_gate.sh "$work/split" "$work/rnavar" "$work/perturb" "$work/gates"
scripts/rnavar_perturb_gate.sh "$work/split" "$work/rnavar" "$work/perturb" "$work/perturb-gates"
scripts/rnavar_oq_gate.sh "$work/split" "$work/rnavar" "$work/oq"
scripts/rnavar_star_sort_gate.sh "$work/star-sort"
```
