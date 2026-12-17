# Gates

What "identical to the reference" means at each stage boundary. A normalization may only appear here with its justification. Nothing else is masked.

| Boundary (golden) | Written by | Gate | Normalization and why |
|---|---|---|---|
| RNA-seq `star_salmon/featurecounts/*.featureCounts.tsv`, `.tsv.summary` | Subread featureCounts 2.1.1 | **bytes** with matching staged filenames; **bytes after path-only provenance normalization** otherwise | The comment embeds quoted argv, and count/summary column headers embed input BAM paths. Only the executable spelling (to `featureCounts`) and the supplied annotation/input/output path tokens may be replaced by agreed staging names; input BAM column headers use those same names. Preserve the version, argument order, all flags and values, quotes, trailing space, annotation columns, counts and every summary row. Do not discard the comment line. No normalization is needed in the five-sample CLI gate, which stages reference basenames. See `docs/FEATURECOUNTS.md`: nf-core's `-p` without `--countReadPairs` counts alignments, and two fixture samples are SE (no `-p`). |
| RNA-seq `star_salmon/featurecounts/*.biotype_counts*_mqc.tsv` | nf-core/rnaseq 3.27.0 custom biotype script | **bytes** | None. All ten fixture files match. |
| `preprocessing/markduplicates/*.md.bam` | GATK MarkDuplicates (htsjdk) | **records + uncompressed stream identical after `@PG` normalization** | The reference itself is not byte-stable. r1 and r2 order the 12 BWA/samtools-sort `@PG` lines differently (task-completion order), and that changes header length. Header blocks span fixed 65,498-byte offsets, so every downstream BGZF block shifts. *Corollary:* our htsjdk-mode writer is byte-exact (both tier1 goldens rewritten identically), so with the reference's own header our compressed bytes equal the golden's. That mode is opt-in (`BMB_BAM_COMPRESSION=htsjdk`). By default md.bam, recal.bam and the per-chunk BAMs use the fast deflater (`bmb_io::deflate::FastDeflater`): same 65,498-byte block cuts, records and uncompressed stream, different (smaller) compressed bytes. |
| `preprocessing/recalibrated/*.recal.bam` | GATK ApplyBQSR (htsjdk) | same as above | Same `@PG` ordering effect. |
| `preprocessing/markduplicates/*.md.cram`, `preprocessing/recalibrated/*.recal.cram` + `.crai` (default sarek, `save_output_as_bam false`) | md: `samtools view -Ch -T <fasta>` (samtools 1.21, CRAM 3.0) in GATK4_MARKDUPLICATES. recal: GATK 4.6.2.0 ApplyBQSR writing CRAM from md.cram (htsjdk 4.2.0, CRAM 3.0); one interval group at tier0, so no `samtools merge` (which would write `version=3.0`) | **decoded records and header equal the reference CRAM's, under each decoder**: htslib (samtools 1.24), htsjdk 5.0.0 (Picard 3.5.0) and htsjdk 4.2.0 (GATK 4.6.2.0's ViewSam in sarek's container). Header normalization: `@SQ UR:` (a path) and all `@PG` lines dropped on both sides, as in the md.bam gate (provenance: ours records bmb, sarek's the tools it ran). Our `.crai` equals `samtools index`'s; htslib region and htsjdk interval queries equal the reference's. Every decoder's exit status is checked and an empty decode fails the gate; each region query's count must also equal the source BAM's. Unplaced slices carry start 0, span 1 (as htslib's CRAM 3.0 writer; with span 0 htslib's `cram_index_query` skips all but the last unplaced slice on a `*` query, which the 30x gate caught). References rebuilt on the tier0 golden by `scripts/cram_reference.sh` (sarek's own containers); gate `scripts/cram_gate.sh <bam> <fasta> <reference.cram> sarek-md\|sarek-recal`. tier0 md (977,738 records) and recal (873,049): all pass, both from `bmb dev bam-to-cram` on the golden BAMs and from `bmb run --save-output-as-bam false` (`SAVE_OUTPUT_AS_BAM=false scripts/mac_tier0.sh`, in-memory and `--spill-prep` streaming paths). | Bytes are not gated (htslib's/htsjdk's codec choices and layout are their own). What we reproduce, from their source: **md** (`bmb_io::cram::TagMode::Htslib`): `RG:Z` of a header read group moves to the RG series; `MD`/`NM` are dropped exactly when htslib's `process_one_read` recomputes the same value (case-insensitive MD, integer NM, kept verbatim on an N-on-N base or an alignment off the contig); other tags keep BAM order; so htslib decodes them as `..., MD, NM, RG` and htsjdk 4 (which does not regenerate) shows no MD/NM. **recal** (`TagMode::HtsjdkSorted`): the same drops (ApplyBQSR read them from md.cram), remaining tags sorted by the 3-byte key as htsjdk's `CompressionHeaderFactory` does. Headers: `M5`/`UR` on every `@SQ` (data, as htslib adds them), plus our own `@PG ID:bmb-cram` line; we write no `@PG` for tools we did not run. Mates: we attach only pairs every decoder rebuilds exactly, htslib attaches by its own rule within its own slices; both decode to the true mate fields whenever TLEN follows BWA's 5'-to-5' convention, which tier0 confirms. **Known divergences where the reference is lossy and we are not:** a start-tie pair whose TLEN breaks the 5' convention (htslib's encoder and decoder break the tie differently), and a `Z` value containing a TAB (invalid SAM; htslib truncates it); both shown in `tests/cram_roundtrip.rs`. `TagMode::Lossless` (decodes to the BAM's own records) stays available via `--profile lossless`. **Multi-group recal** (whole genomes): sarek merges the per-group htsjdk CRAMs with `samtools merge --output-fmt cram,version=3.0`. In CRAM mode each group's header is md.cram's, i.e. md.bam's plus the `@PG` lines `samtools view -Ch` adds, then ApplyBQSR's. Those extra IDs take more of merge's seeded `lrand48` draws, so the `@RG`/`@PG` suffixes (and every record's RG:Z/PG:Z) differ from recal.bam's from the third input on. `bam_translate` also re-appends RG and PG on every record. We reproduce both (`bmb_bqsr::CramMerge`: the seed is recovered from recal.bam's suffixes, and the BAM-mode merge is re-derived and checked; `TagMode::HtsjdkSortedMerged`: PG:Z after the other stored tags). This reproduces how sarek renames IDs; it is not a provenance claim. The header carries the groups' `samtools view` `@PG` lines, which the gate drops. Gated on tier0 split into 3 groups against sarek's chain built from the same run's md.bam and table (`scripts/cram_merge_gate.sh`): streaming, in memory, a resume at HC, and dev mode `--groups 3`. All pass, and the pre-fix writer fails. Its IDs reproduce the 30x cloud reference's `@RG`/`@PG` lists exactly; **Whole genome (30×, 21 interval groups; built on an x86 cloud instance):** the reference is sarek's CRAM-mode chain rebuilt from our gated md.bam (md.cram, ApplyBQSR per group writing CRAM, then `samtools merge --output-fmt cram,version=3.0` in the golden's merge order, seeded with the golden merge's `time(NULL)`). **md.cram passes everything** (703,470,853 records and the header, under htslib and htsjdk 4; M5, `.crai`, regions). recal.cram failed before the multi-group fix above, on exactly those two causes (merge ID suffixes; PG:Z position), with M5, `.crai` and region counts passing; with the fix (608843e, run on the lane 2026-10-25 at 2a03e00) **recal.cram passes everything at 30×**: all 676,643,121 records and the header identical under htslib 1.24 and htsjdk 4.2.0, M5, `.crai` (67,678 slices), 14 region queries and their counts against recal.bam. Every artifact sarek publishes by default is now gated at 30×. |
| fastp chunk FASTQs (`work/*/NNNN.*_R{1,2}.fastp.fastq.gz`, not published) | fastp 1.1.0 | **decompressed content, per chunk** | Intermediate files that decide what BWA sees (chunk membership and order). Compression is fastp's own and not reproduced. `bmb prep`: 24/24 identical at both tiers. fastp's JSON, HTML and log reports have their own rows below (`reports/fastp/**`). |
| `preprocessing/mapped/*.sorted.bam` | samtools merge 1.24 (htslib + libdeflate) | not gated | `samtools merge` appends random hex suffixes to clashing `@RG`/`@PG` IDs (`HG002_WES.L1-128D133E`), so it differs every run. It is only a side output (`--save_mapped`); MarkDuplicates reads the per-chunk BAMs directly. |
| `preprocessing/mapped/*.NNNN.bam` (per chunk) | samtools sort 1.22.1 (libdeflate) | **records** (decompressed stream) | Byte-identical across r1/r2. We do not reproduce libdeflate, so the aligner is gated on records. |
| `preprocessing/recal_table/*.recal.table` | GATK BaseRecalibrator | **bytes** | Byte-identical across r1/r2 at tier1 and tier0. `bmb bqsr` output is byte-identical at both tiers (`bench/bqsr.md`). |
| `variant_calling/haplotypecaller/*.vcf.gz` | GATK HaplotypeCaller (htsjdk) | **records identical; header identical except `##GATKCommandLine`** | `##GATKCommandLine` carries the run date and absolute work-directory paths. HaplotypeCaller writes no `##fileDate`, and `##source` is constant. Records were identical across r1/r2 at both tiers. |
| `variant_calling/haplotypecaller/*.haplotypecaller.g.vcf.gz` | GATK HaplotypeCaller `-ERC GVCF` + GVCFBlockCombiner | **records identical; header identical except `##GATKCommandLine`**, same normalization as VCF above | Joint-germline fixtures: tier0 **251,885/251,885** and full-exome tier1 **1,713,854/1,713,854** records identical, with normalized headers identical and zero mismatches. Tier0 includes 250,733 hom-ref blocks and 1,152 variant records (105 physically phased). Independent reference runs agree except gzip header and `##GATKCommandLine`. `scripts/gvcf_tier0_gate.sh` / `bmb dev gate-gvcf` compare all records and header fields; no block expansion, allele reordering, or annotation masking. See `docs/spec/gvcf.md`. |
| `variant_calling/haplotypecaller/joint_variant_calling/joint_germline.vcf.gz` | GATK GenomicsDBImport + GenotypeGVCFs → `bcftools sort` → GATK MergeVcfs | **records identical; header identical except `##GATKCommandLine`** | Tier1 x86 golden pair (r1 == r2): **42,362/42,362** records identical and the normalized header identical, from the golden gVCF and from bmb' own HC gVCF. `bmb run --emit-gvcf` writes it as `joint_variant_calling/joint_germline.vcf.gz` from the in-memory gVCF (2.0 s of an 866 s FASTQ → joint VCF run). `scripts/full_exome.sh tier1joint` gates it with `bmb dev gate-vcf`; `bmb dev digest` lists it as `joint_vcf`. Standalone: `bmb joint-genotype`. The command line embeds work-directory paths. Float fields carry bcftools' float32/`kputd` re-encoding and are reproduced, not masked. See `docs/spec/joint.md`. |
| `reports/vcftools/**/*.TsTv.qual` | vcftools 0.1.17 `output_TsTv_by_quality` | **bytes except explicitly exempt fields**; tier0 and tier1 pass | Column 5 (`N_Ts_GT_QUAL_THRESHOLD`) is exempt only where bmb's own column 5 is `0`; column 6 (`N_Tv_GT_QUAL_THRESHOLD`) is exempt only where bmb's own column 6 is `0`; column 7 is exempt only where bmb's own column 5 or 6 is `0`. All other fields, all of columns 1–4, the header, row count, separators and newlines remain byte-identical. bmb computes with the invalid boundary element taken as `0.0`, including ordinary double division and six-significant-digit default stream formatting (`0/0` prints `nan`). Why: upstream allocates N+1 elements at [variant_file_output.cpp:3324](https://github.com/vcftools/vcftools/blob/v0.1.17/src/cpp/variant_file_output.cpp#L3324), then reads element N+1 at [3331–3332](https://github.com/vcftools/vcftools/blob/v0.1.17/src/cpp/variant_file_output.cpp#L3331) and [3344](https://github.com/vcftools/vcftools/blob/v0.1.17/src/cpp/variant_file_output.cpp#L3344). These undefined reads expose heap contents only in zero-count fields on the supplied goldens. Five fields exempted on each tier: all five differ on tier0; all five already equal on tier1. `bmb_qc::compare_tstv_qual` implements this asymmetric comparison and returns every exempt field, including equal ones. Evidence and exact coordinates: `docs/spec/qc-vcf.md`. |
| `reports/vcftools/**/*.TsTv.count`, `reports/vcftools/**/*.FILTER.summary`, `reports/bcftools/**/*.bcftools_stats.txt` | vcftools 0.1.17; bcftools 1.23.1 + htslib 1.23.1 | **bytes**; six tier0/tier1 comparisons pass | None, but the vcftools files depend on the architecture sarek ran on: its Ts/Tv ratios go through glibc, which prints a NaN's sign, and 0/0 is `-nan` on x86 and `nan` on arm64 (the four x86 goldens against the arm64 ones). bmb writes the spelling of `--reference-arch`, by default the machine it runs on, so it matches sarek on that machine. For `.TsTv.count`, implement only the source's visible indices 0 through 2×samples−1, treating its invalid maximum-AC write ([3195/3197](https://github.com/vcftools/vcftools/blob/v0.1.17/src/cpp/variant_file_output.cpp#L3195)) as having no effect; this changes no golden byte. bcftools provenance retains its pinned version and the input VCF basename (independent of the output prefix), including the command's two spaces. |
| `reports/mosdepth/**/*.mosdepth.global.dist.txt`, `*.mosdepth.region.dist.txt`, `*.mosdepth.summary.txt` | mosdepth 0.3.14 | **bytes**; all 18 comparisons pass. Wider gate 2026-11-12 (`scripts/qc_bam_gate.sh` on the Spark): every sarek BAM that still has its reports, 130 BAMs in 64 runs, 130 pass (129 have mosdepth reports: 110 in the exome form over five target BEDs, 19 in the genome form up to 30x) | None. Same BAMs as sarek; BED targets for exomes, windows with `--no-per-base --fast-mode` for genomes. Retain all rounding, histogram, contig-inclusion and summary quirks documented in `docs/spec/qc-mosdepth.md`. |
| `reports/mosdepth/**/*.per-base.bed.gz`, `*.regions.bed.gz` | mosdepth 0.3.14 via hts-nim/htslib | **decompressed bytes + identical uncompressed BGZF block-size sequence**; all 10 comparisons pass; and in every BAM of the wider gate (see the row above) | Decode BGZF only; no text normalization. Each full block has **65,280** uncompressed bytes; lines/newlines may cross blocks; retain the partial final block and standard empty EOF member. Compressed bytes are not reproduced: all 100 sampled tier0 md per-base blocks and all 95 nonempty region blocks match libdeflate level 1 exactly, versus zero matches at zlib levels 1–9. bmb uses its existing `FastDeflater` and the same block cuts; no new compressor or `bmb-io` change. |
| `reports/mosdepth/**/*.bed.gz.csi` | hts-nim BGZI/CSI wrappers + htslib index builder | **hts-nim/htslib layout, two-sided**, as for `.bai`; all 10 gates pass, and both sides in every BAM of the wider gate; CSI payload compared after BGZF decoding | (1) `bmb qc csi` applied to the **golden** BED reproduces the **golden CSI payload**. (2) our CSI is the same builder applied to **our BED** (complete compressed bytes also compared). Report index BGZF block-size sequences separately. Min shift 14; levels from largest BAM-header contig (5 on GRCh38); columns 1/2/3, zero-based BED preset; push after each line; flush before finish; retain metadata bins, khash bin order and compressed-distance compaction. Shared BED block cuts preserve virtual offsets within corresponding boundaries, but do **not** ensure identical index shapes: htslib compacts a bin into an existing parent when its **compressed byte span <65536**. WGS20 md/recal first cross-file payload difference: byte **79402**, chr1 `n_bin`, ours **32**, golden **34**; payload sizes **380010 / 380634**. Thus cross-file CSI block-size and within-block-field sequences can differ, even though (1) and (2) are exact. This is the stated two-sided gate, not a field exemption; see `docs/spec/qc-mosdepth.md`. |
| `reports/fastqc/**/*_fastqc.zip` members `fastqc_data.txt`, `summary.txt` | FastQC 0.12.1, default raw FASTQ per mate | **bytes**. Wider gate 2026-11-12 (`scripts/qc_reads_gate.sh` on the Spark): every sarek samplesheet row whose FASTQs are still on disk, 60 of 95 rows, in 56 runs (exomes of seven samples, 14 synthetic sets, a tumour-normal pair, one 20x genome), both mates, both files: 240 of 240 identical. The 35 rows not run: 31 whose FASTQs are gone or were staged on another machine (the three matrix genomes, the x86 and CI runs) and 4 with no reports (two failed runs and a directory that holds only a samplesheet). Two of the x86 runs were then gated from the Spark's own copies of their FASTQs: the HG002 30x genome (355.8 M pairs) and its slice, both mates, both files identical, and all three fastp files identical under the rows below | None. Retain the staged input basename (`--input-name`), module order/status, all numbers, tabs and final newline. Images, HTML, `.fo` and ZIP framing are outside this boundary. See `docs/spec/qc-fastqc.md`. |
| `reports/fastp/**/*.fastp.json` | fastp 1.1.0, `--thread 12` | **bytes except the number at `duplication.rate`**. Wider gate 2026-11-12 (`scripts/qc_reads_gate.sh` on the Spark, the 60 rows of the FastQC row above): 47 of 60 identical with nothing exempted, 13 identical but for that number; the 30x genome and its slice, against x86 goldens, identical but for that number (0.0495891 against 0.049589) | The number is replaced by a fixed token on both sides; every other byte counts, including the command line, whitespace, key order, every histogram and curve, and the final brace with no newline. No tolerance. Why: fastp's duplicate filter sets one bit in each of two Bloom planes with two separate atomic updates (`duplicate.cpp:154-166`), so two of its 12 workers that meet the same unseen pair can each win one plane and neither counts a duplicate. The reference does not reproduce the number itself: the two runs of the same exome report 0.0902664 and 0.0902662 (HG001), 0.0977926 and 0.0977925 (HG002). bmb counts in FASTQ pair order, which is what fastp does with one worker: two `--thread 1` runs of fastp 1.1.0 on the HG002 exome give the same JSON as each other and as `bmb prep --fastp-threads 1`, byte for byte, rate 0.0977929 (`scripts/fastp_thread1_check.sh`). In all 13 rows that differ, the bmb rate is the higher one, by at most 0.000001, as lost duplicates predict. The command line is not exempt: the gate passes fastp's own. See `docs/spec/qc-fastp-report.md`. |
| `reports/fastp/**/*.fastp.html` | fastp 1.1.0 | **bytes except the two timestamps and the duplication rate**. Wider gate 2026-11-12 (`scripts/qc_reads_gate.sh` on the Spark, the 60 rows of the FastQC row above): 60 of 60 | Exempt: the text between `<title>fastp report at ` and ` </title>`, the text between the footer's `fastp 1.1.0, at ` and ` </div>`, and the number in the summary row `duplication rate:` (the `%` stays). The timestamps are wall clock; the rate is the JSON row's race. Every other byte counts, plot data included. No tolerance. |
| `reports/fastp/**/*.fastp.log` | fastp 1.1.0 | **bytes except the duplication rate and the elapsed seconds**. Wider gate 2026-11-12 (`scripts/qc_reads_gate.sh` on the Spark, the 60 rows of the FastQC row above): 14 of 60 identical with nothing exempted, 46 identical but for those two numbers | Exempt: the number on `Duplication rate: N%` and the integer in `fastp v1.1.0, time used: N seconds`. Every other byte counts, including blank lines, report paths, the command and its trailing space. The file gated is the task's log; what the shim prints to its own stderr is not part of it. No tolerance. |
| `reports/samtools/**/*.{md,recal}.bam.stats` | samtools 1.24 + htslib 1.24 `stats --threads 1 --reference REF INPUT.bam` | **bytes**; all six tier0/wgs20/tier1 md/recal comparisons pass. Wider gate 2026-11-12 (`scripts/qc_bam_gate.sh` on the Spark): every sarek BAM that still has its reports, 130 BAMs in 64 runs, 130 pass (79 distinct report contents) | None. Version, command basenames (overridable), comments, all sections and floating-point formatting are reproduced. The global `--reference` decoder option does not activate stats’ `-r/--ref-seq` mode: for BAM it opens no FASTA, emits no MPC, and estimates GC-depth from reads. Supplementary records, per-bin insert halving/trimming, the coverage ring’s shortened full flush and byte-count resize copies, and GC-depth’s final-bin round/sort/output mismatch follow the pinned source. CRAM is not gated. See `docs/spec/qc-bam-stats.md`; `tests/bam_stats_goldens.rs` invokes the release CLI and literal `cmp`. |
| `reports/markduplicates/*.md.bam.metrics` | Picard `MetricsFile` | **bytes except lines 2 and 4** | Line 2 is `# <command line>` (lists `--INPUT` in task-completion order); line 4 is `# Started on: <wall clock>`. Everything else (metrics row, all histogram rows) must match byte for byte. |
| `*.md.bai`, `*.recal.bai` (Picard naming: `x.bam` -> `x.bai`) | htsjdk `BAMIndexer` (MarkDuplicates `--CREATE_INDEX true`, ApplyBQSR default) | **htsjdk layout, two-sided** | The index holds virtual offsets into its own BAM, so it can only equal the golden byte for byte when the BAM does, and the BAM differs in `@PG` (above). The gate is therefore: (1) `bmb_io::htsjdk_index` applied to the *golden* BAM reproduces the *golden* index byte for byte, and (2) our index is that layout applied to *our* BAM. (1) holds for tier0 `md.bai` (1,620,120 B) and `recal.bai` (1,130,784 B). The layout is htsjdk 4.2.0's, not samtools': chunks coalesce only within the same or the next block address, linear-index gaps take the last earlier value, a metadata pseudo-bin 37450 and the no-coordinate count are written, and the last record of a BAM ends at `(last block, length)` because `BAMIndexer.finish` runs before the BAM is closed. The layout depends on the BAM's block payload sizes, which both compression modes share; only block addresses differ. `samtools index` of the same BAM differs (1,604,512 B). `bmb dev htsjdk-index`. |
| `*.vcf.gz.tbi`, `*.g.vcf.gz.tbi` | htsjdk `TabixIndexCreator` (GATK `--create-output-variant-index`, default true) | **htsjdk layout, two-sided**, as for `.bai` | Same two-sided gate. (1) holds for tier0 `haplotypecaller.vcf.gz.tbi`, tier0 and tier1 `g.vcf.gz.tbi` (548,349 B and 585,150 B, the latter over all contigs). TBI payload BGZF-compressed with htsjdk's level-2 deflater. Differs from `BAMIndexer` in one place: GATK's VCF writer flushes the stream before `finalizeIndex`, so the last feature ends at the next block address. `tabix -p vcf` of the same file differs. |
| `*.artifactprior.tar.gz` (somatic orientation model, S1-r1 tumour sample) | GATK 4.6.2.0 LearnReadOrientationModel | **ordered archive member names + exact member bytes**; both original scatter inputs, chr17 then chr1, pass | Decode tar/gzip envelope only: timestamps, ownership and compressor bytes are incidental and excluded. No prior-table normalization. One `./HCC1395_HCC1395_WES.orientation_priors` leaf, 15,642 bytes / 64 rows. Reversed input order changes floating low bits and is tested separately, never sorted away. Single-output-sample collector layout; unsupported filesystem-dependent multi-sample/member orders fail explicitly. See `docs/spec/mutect2-filtering.md` §1.5. |

## RNA-seq spill parity

Compare every output file from `bmb rnaseq --spill` and `--no-spill` byte for byte,
including the compressed BAM and its index. In `star_salmon/log/<sample>.Log.final.out`,
replace only the value of `Mapping speed, Million of reads per hour` with a fixed token
before comparing. It depends on measured wall time. Preserve every other byte.
Gated on the 42-pair synthetic fixture (68/69 byte-exact + `Log.final.out` 0 diffs) and on
`NA12716_20M` (GRCh38, 20M pairs, Spark CUDA build: **63/63 files byte-exact** including the
2.7 GB compressed `markdup.sorted.bam` and 2.7 MB `.bai`, plus `Log.final.out` 0 diffs; peak
RSS 43.1 GiB vs 64.0 GiB in-memory).

## Malformed input

The gates above are for well-formed input. On malformed input bmb may stop where the reference does not. Each such case is listed here, with what the reference does. Behaviour was checked against the pinned binaries and source on 2026-11-13.

| Input | Reference (pinned) | bmb |
|---|---|---|
| A FASTQ record whose quality line is not the length of its sequence (shorter or longer; LF or CRLF; any header) | fastp 1.1.0 prints `ERROR: sequence and quality have different length`, treats the record as the end of the file (`fastqreader.cpp` L329-339 returns NULL) and **exits 0**, so it writes the reads before it and silently drops the rest. bwa 0.7.19 does the same with no message (`kseq.h` L213 returns -2 and `bseq_read` stops as at EOF). | `bmb prep` (and so `bmb run`) fails with an `InvalidData` error naming the record. It used to panic when poly-G trimming was on (#37). The aligner's reader already refused the record. Silently truncating a sample is not reproduced. |
| R1 and R2 records with different names after bwa's normalization (first word, minus one trailing `/<digit>`) | fastp 1.1.0 does not compare mate names and passes the pair through. bwa 0.7.19 stops with `[mem_sam_pe] paired reads have different names: "a", "b"` and exits 1 (`bwamem_pair.c` L386, L416), for every pair that reaches it, mapped or not. | The aligner fails with the same message on the same pairs (`bmb_align::mem::read_batch`) (#33). Prep does not check, as fastp does not: a mismatched pair that fastp filters out never reaches bwa, and the reference completes. |
| An interval BED record whose end is not after its start (empty or reversed), with a negative start, or reaching past its contig's end | GATK 4.6.2.0 HaplotypeCaller and Mutect2 turn each record into a `GenomeLoc` and validate it on the reference (`GenomeLocParser.validateGenomeLoc`), and **exit 2** with `A USER ERROR has occurred: Badly formed genome unclippedLoc: Parameters to GenomeLocParser are incorrect:...` before writing output. Reproduced on the Spark for the past-the-end record (`...coordinates 114364328-114364329 exceed the contig size (114364328)`) and the empty record; the reversed record is inferred from the same check. | The shared interval parser (`bmb_hc::reads::Intervals::from_bed`, used by HaplotypeCaller and Mutect2) fails with an `InvalidData` error that names the BED path, line number and record, using GATK's wording for the reason (#54). It used to take a reversed record as an empty range and clip a past-the-end record to the contig, and exit 0. The exit status is bmb' usual 1, not GATK's 2. |

## The `reports/` tree of a run

`bmb run --reports` writes the reports above at sarek's paths, from the run's own reads,
BAMs and VCF. `scripts/qc_run_gate.sh GOLDEN_RUN OUTDIR` accounts for every file under the
golden's `results/reports`: it is compared under its row above, or it is one of FastQC's
rendered pages (`*_fastqc.html`, and the images inside the zip), which are not reproduced, or
it is reported missing. A file of ours with no golden counterpart fails the gate too. FastQC's
two text files are written in the directory FastQC makes with `--extract`
(`reports/fastqc/<sample>-<lane>/<sample>-<lane>_N_fastqc/`), not as a zip. The fastp command
line, the staged FASTQ names and the 12-thread insert-size sample are sarek's, written by
bmb; nothing is read from the golden.

Spark, 2026-11-12, each with the tier's own gates passing with the flag on:

| Tier | Report files compared | Out of scope |
|---|---|---|
| tier0 exome | 26 of 26 | 2 FastQC pages |
| tier0nv, two lanes | 31 of 31 | 4 |
| tier1 exome | 26 of 26 | 2 |
| tier1 exome in GVCF mode (`--emit-gvcf`, against a `--joint_germline` run) | 22 of 22: no VCF reports on either side | 2 |
| wgs20 (chr20 genome, streamed stages) | 22 of 22 | 2 |
| wgs30s (30x slice, against an x86 run: `--reference-arch x86_64`) | 22 of 22 | 2 |
| wgs30 (HG002 30x genome, 41 of 41 main gates with the flag on) | 18 of 18 against the x86 run; the 4 VCF reports against the reference tools, see below | 2 |

The 30x golden's four VCF reports were made from its default-x86 (GKL) VCF, which is not the
VCF bmb matches (`docs/REFERENCE-VARIABILITY.md`), so they cannot be compared. Instead
sarek's own vcftools 0.1.17 and bcftools 1.23.1 containers were run on the Java-mode reference
VCF: the reports of the bmb run's VCF are identical to theirs in every byte, all four.

`--reports` now runs fused in-flight across `--alignments none`, `--alignments bam`, and `--alignments cram` (in CRAM mode emitting `.cram.stats` and `.md.cram.metrics` with htslib CRAM-decoded `NM`/padding semantics); `--resume-from` and `BMB_STOP_AFTER=bqsr` are refused (they skip FASTQ or HaplotypeCaller and would leave reports incomplete). The Spark golden table above was run in BAM mode; full-tier CRAM golden gating on Spark is not yet recorded here. In GVCF mode no bcftools or vcftools report is written, as in sarek.

## Somatic pileup gathering and contamination (sarek 3.10.0, GATK 4.6.2.0)

| Boundary (S1-r1 golden) | Written by | Gate | Normalization and evidence |
|---|---|---|---|
| `gps-chr21/{HCC1395_WES,HCC1395BL_WES}.chr21.pileups.table` | GATK 4.6.2.0 GetPileupSummaries from BAM + resource VCF + BED | **bytes; both cmp pass** | None. Tumour 3,084 rows; normal 3,115. All 11 ordered read-filter counts and processed totals match GATK logs. Full recalibrated BAMs, 2026-11-12 (`scripts/somatic_boundary1_gate.sh` on the Spark): the four per-group tables (tumour 50,034 and 194,263 rows, normal 50,384 and 195,763) are identical and the read-filter counts equal GATK's logs; the gathered, contamination, segmentation and orientation-prior files computed from those tables are identical too. See `docs/spec/mutect2-filtering.md` §2.4. |
| `GATHERPILEUPSUMMARIES_TUMOR-HCC1395_WES/HCC1395_WES.mutect2.pileups.table` | GatherPileupSummaries | **bytes; cmp passes** | None. 244,297 rows. Both per-group inputs in recorded argument order; actual GRCh38 sequence dictionary. |
| `GATHERPILEUPSUMMARIES_NORMAL-HCC1395BL_WES/HCC1395BL_WES.mutect2.pileups.table` | GatherPileupSummaries | **bytes; cmp passes** | None. 246,147 rows; same gather contract. |
| `CALCULATECONTAMINATION-HCC1395_WES_vs_HCC1395BL_WES/*.contamination.table` | CalculateContamination, matched normal | **bytes; cmp passes** | None. Entire 86-byte table, including Java-formatted estimate and standard error. |
| `CALCULATECONTAMINATION-HCC1395_WES_vs_HCC1395BL_WES/*.segmentation.table` | CalculateContamination `--tumor-segmentation` | **bytes; cmp passes** | None. Entire 1,855-byte table, 42 rows, inclusive boundaries, Java HashMap contig order and exact MAF doubles. |

`crates/bmb-somatic/tests/contamination_goldens.rs` runs literal `cmp` on all
four files and skips with a message if the golden directory is absent. Both
published reference runs agreed. Synthetic no-normal and empty-input cases have
no golden. Numerical Java oracles and remaining validation limits are in
`docs/spec/mutect2-filtering.md` §3.6. That test starts from the golden per-group
tables; BAM counting is covered by the first row. None of this implies performance
relative to any reference tool.

Beyond the one golden (2026-11-12): CalculateContamination and LearnReadOrientationModel fit a
model to their input, so both are also compared with GATK 4.6.2.0 on inputs the ports were
not developed on (`scripts/somatic_boundary1_cases.sh make`, then `gate`). Contamination:
eight row subsets of the gathered tables, estimates from 0.001 to 0.062 and 2 to 42 segments;
contamination and segmentation tables identical in all eight. Orientation: each scatter
archive alone and both orders; all four identical, and GATK's own two orders differ from
each other, as the port's do.

## RNA-seq alignment quantification (nf-core/rnaseq 3.27.0)

| Boundary | Reference | Gate | Normalization and why |
|---|---|---|---|
| `star_salmon/<sample>/quant.sf`, `quant.genes.sf` | Salmon 2.7.0 deterministic alignment mode | **bytes: 6/6 samples, both files** | None. Five original ISR/SR samples plus the human IU fixture; flags follow each sample's recorded command. A on the human fixture also resolves to IU and matches the IU golden. |
| `lib_format_counts.json`, `aux_info/ambig_info.tsv`, `aux_info/{expected_bias,observed_bias,observed_bias_3p}.gz` | Same | **bytes: 6/6 samples** | None, including compressed bytes of all three bias files. |
| `aux_info/fld.gz` | Same | **decompressed bytes: 6/6 samples** | Decode gzip only. Both files contain the identical little-endian i32 expected fragment-length histogram. The reference uses zlib-rs level 6, while bmb-io's fresh compressor implements zlib-fast levels 1–3 (level 3 here). Compressed differences and first byte offsets are retained in `docs/research/pipelines/bmb-quant.md`; no histogram bins are changed or rounded by the gate. |
| `aux_info/meta_info.json` | Same | **not emitted / not gated** | Timings/RSS vary; explicitly outside this task's requested gate. |

Source ledger, all twelve explicit library types plus A, incompatible priors, mixed paired/single-end fixture commands, and human IU validation: [bmb-quant](research/pipelines/bmb-quant.md).

## Single-cell oracle counting (nf-core/scrnaseq 4.2.0)

| Boundary | Reference | Gate | Normalization and why |
|---|---|---|---|
| `Solo.out/Barcodes.stats`, `Gene/{Features.stats,Summary.csv,UMIperCellSorted.txt}` | STAR 2.7.10b, PBMC 1k v3 | **bytes: all four identical** | None. |
| `Solo.out/Gene/{raw,filtered}/{matrix.mtx,barcodes.tsv,features.tsv}` | Same | **bytes: all six identical** | For nf-core's gzipped published leaves, decompress gzip only: gzip headers contain mtimes. No sorting, rounding, or content masking. |

The counting milestone consumes an oracle BAM with raw CR/CY/UR/UY and lowercase
gx gene evidence. Corrected CB/UB are not counting inputs. The original ordered
features.tsv is an explicitly authorized input until GTF derivation is implemented.
Source ledger, exact input contract, measurements, and test command: [SOLO-COUNT.md](SOLO-COUNT.md).

## Test oracles (verification only)

Some gates compare intermediate state that the reference never writes. For those we run an **oracle**: the reference tool built from its pinned
source, reproducing the golden outputs, optionally instrumented to dump internal state. Oracles are test fixtures in the same category as the
samtools calls in `reference/compare_runs.sh`; nothing in `bmb` links, calls or ships them.

- **bwa 0.7.19 oracle** (`reference/oracle/`, built at `~/omics/oracle/bwa-0.7.19` with the golden binary's flags). Reproduces all tier0 chunk
  BAMs record-identically after the golden's `samtools sort`. Stage dumps (SMEMs, chains, regions, pairing) gate `bmb-align` per read.

## FilterMutectCalls (sarek 3.10.0, GATK 4.6.2.0)

| Boundary (golden) | Written by | Gate | Normalization and evidence |
|---|---|---|---|
| `*.mutect2.filtered.vcf.gz.filteringStats.tsv` | GATK 4.6.2.0 FilterMutectCalls | **bytes** | None. S1-r1 (HCC1395 tumour-normal exomes): all 1,900 bytes. The file prints the learned log priors to 17 digits, so it is the sharpest check on the learning arithmetic. |
| `*.mutect2.filtered.vcf.gz` | GATK 4.6.2.0 FilterMutectCalls (htsjdk) | **records identical; header identical except `##GATKCommandLine`** | The existing rule for GATK VCFs. S1-r1: 6,351 of 6,351 records, 2,024 PASS, every INFO and FORMAT field compared. Compressed bytes and the `.tbi` are not gated; bmb writes valid BGZF and no index yet. |

One golden is one learned model, so the port is also gated on 17 inputs it was not developed
on: subsets of the golden's raw calls (alternate records, thirds, contig ranges, random 70%
samples, the first 500) and altered contamination estimates (0.02, 0.1, 0.3), each filtered
by GATK 4.6.2.0 in sarek's container (`scripts/somatic_filter_cases.sh`), then compared
under the two rows above (`scripts/somatic_filter_gate.sh`): 17 of 17 pass, 2026-11-12. The
first five of these found a real difference: the port matched the golden in every byte, but
on two subsets ten and two of the 21 log priors differed from GATK's in the last digits,
because `pow`, `log10`, `log1p` and `expm1` came from the platform's libm where GATK uses
Java's. GATK itself gave the same bytes on four runs of each. The port now uses the
workspace's Java-exact routines throughout, and the twelve later cases, made after the fix,
passed first time. See `docs/spec/mutect2-filtering.md` §9.3 to §9.5.

Limits: one tumour-normal pair and sarek's default options. Tumour-only and mitochondrial
modes, several tumour samples and custom thresholds are not supported: the command has no
options for them and they have no golden.
GATK multiplies three error terms in the order of a HashMap keyed by enum identity hashes;
all six orders give the golden's bytes, but an order that changed a printed digit can be
constructed, so this is a possible, unobserved source of reference variability
(`docs/REFERENCE-VARIABILITY.md`).

## Mutect2 caller, first stage: reads, activity and assembly regions (GATK 4.6.2.0)

`bmb somatic mutect2-regions`. The goldens are GATK's own Mutect2 on one-contig slices of
the HCC1395 tumour-normal exomes with sarek's arguments (`scripts/somatic_mutect2_slice.sh`);
on chr21 and chr22 the slice run's calls are the full sarek run's calls there (38 and 134
records). All comparisons are exact: no tolerance, sorting or deduplication.

| Boundary (chr21 slice) | Reference | Gate | Evidence |
|---|---|---|---|
| Assembly regions | `m2-chr21/oracle/regions.igv`, GATK 4.6.2.0 | Entire file bytes | 7,167 regions in traversal order, 699 active, including markers, sizes and formatting. |
| Callable sites | `m2-chr21/r1/*.vcf.gz.stats` | Entire file bytes | 35 bytes, `callable\t1230643.0`. |
| Read-filter summary | `m2-chr21/r1/gatk.log` | All twelve count/name lines, their trailing spaces and order, then the filtered/processed totals | Extract only the log prefix on the first line; no count/content normalization. 1,025,272 filtered of 3,023,196 processed. |
| Raw activity | `MutectRegions.java`, unmodified jar evaluator | Entire `dump.activity.tsv` bytes | All 1,493,217 traversed loci, including zeros and gaps. |
| Region read assignment | Same harness, unmodified region iterator | Entire `dump.reads.tsv` bytes | 4,180,613 ordered assignments, including inactive regions. Original SAM flags, sample, name, start and CIGAR; no flag reconstruction. |
| Read payload at next-stage callback | Same harness after the source's `cleanOverlappingReadPairs` | Entire `dump.prepared.bin` bytes | In region/read order: big-endian u32 length, then bases, BQ, BI, BD (length bytes each). No numeric tolerance. This is before assembly or unmarked-duplicate removal. |


The first three rows are gated on five contigs (`scripts/somatic_mutect2_regions_gate.sh`,
2026-11-12): chr21, on which the port was developed (7,167 regions, 699 active), and chr22
(13,815 regions, 1,170 active; 2,689,447 callable) and chr19 (34,338 regions, 3,386 active;
6,845,249 callable), made afterwards, and chr20 (15,433; 1,367 active) and chr13 (11,531;
1,166 active), made after the second stage; all identical. With the final stage they were
run on the held-out chr11 (35,007 regions, 3,219 active) and chr17 (an intact GATK file: see
the final stage), also identical. The last three rows are internal state
dumped from the unmodified GATK jar by `reference/oracle/mutect2/MutectRegions.java` and are
gated on chr21 only (`reference/oracle/mutect2/VERIFICATION.md`); the integration test
`mutect2_regions_goldens.rs` compares them when `BMB_M2_ORACLE_PREFIX` is set. Only sarek's
tumour-normal form is supported.

## Mutect2 caller, second stage: assembly and haplotypes (GATK 4.6.2.0)

No normalization or tolerance. The command is
`bmb somatic mutect2-haplotypes`; source/limits are in `docs/spec/mutect2.md` §12.

| Boundary | Oracle | Gate | Scope |
|---|---|---|---|
| Finalized assembly reads/reference | `MutectAssembly.java`, qualified local JDK 17 and unmodified GATK 4.6.2.0 jar | Entire ordered `R`, `REF`, `D` rows by bytes, including BQ/BI/BD | Every assembled chr21 active region. Shared-read edits remain stage-one behavior. |
| Untrimmed and trimmed assembly results | Same jar harness | Entire internal `.assembly.tsv` by bytes; reference state, bases, CIGAR, genomic span, alignment offset, Java score text, k-mer size and list order | chr21; no-variation exits included. |
| Artificial haplotype BAM records | Original sarek Mutect2 `oracle/haplotypes.bam` | Contig, position, CIGAR, bases, `HC:i`, `RG:Z`, `CR:Z`, in file order; no field tolerance | chr21 **3,160**, chr22 **6,883**, chr19 **19,219** records, all exact; and on two contigs made after the port was finished, chr20 **7,802** and chr13 **5,244**, all exact (2026-11-12). `ArtificialHaplotypes.java` rejects any unexpected tag. Biological realigned reads depend on later stages and are not projected. |

`reference/oracle/mutect2/run_assembly_oracle.sh OUTDIR` qualifies the JVM on
chr21 VCF/stats/regions first, then generates the assembly dump and independent
adaptive-pruner fixtures. `BMB_M2_ASSEMBLY_ORACLE=.../assembly.assembly.tsv bash
scripts/somatic_mutect2_haplotypes_gate.sh OUTDIR` performs the CLI comparisons.
The integration test is `mutect2_haplotypes_goldens.rs`, with
`BMB_M2_ASSEMBLY_GOLDENS` and `BMB_M2_REFERENCE` overrides. Missing contig
goldens skip with a message; absent internal oracle skips only that comparison.
The results and remaining limits are recorded in the appended stage-two
verification record. The first-stage gate passes on the same five contigs. The
HaplotypeCaller code this stage shares was parametrized, not changed: the tier0 germline
run still passes 41 of 41 digests on this branch.

## Mutect2 caller, third stage: likelihoods and realigned reads (GATK 4.6.2.0)

Exact gates. They cover the
fixed sarek 3.10.0 tumour-normal/default GATK 4.6.2.0 Java
`LOGLESS_CACHING` path. No numerical tolerance or rounding. The record gate compares a
projection of the BAM records, not BAM bytes: tags are taken by name and integer tags by
value, because the port writes no BAM at this stage. When this stage was accepted the XA tag was
left out, because genotyping sets it; since the final stage the projection includes it. Beyond the five contigs the port was developed on (1,337,133
records), it was run on two made afterwards, 2026-11-12: chr16 (526,456 records) and chr12
(537,627), all identical, with the first two stages passing there too (14,892 and 19,179
haplotype records).

| Boundary | Gate | Evidence / scope |
|---|---|---|
| PairHMM inputs and all pre-genotyping likelihood adjustments | Byte-identical ordered dump: region traversal ordinal, trimmed padded span, stub count; ordered haplotypes; sorted header sample list (including empty samples); reads in matrix order with name/flag/start/CIGAR/bases/BQ/BI/BD/GCP; complete raw log10, capped log10, retained log10 and ln matrices, each value as its raw binary64 hexadecimal bits; realigned read coordinates and optional HC tag | `reference/oracle/mutect2/MutectLikelihoods.java` against unmodified jar, qualified local JDK 17; public-engine consistency assertion; chr21. `BMB_M2_LIKELIHOODS_ORACLE` supplies the dump to the integration test and gate script. |
| Realigned biological records, file order | Every non-artificial BAM record: name, flags, reference, 1-based position, MAPQ, CIGAR, mate reference/position, TLEN, bases, base qualities and every tag (XA included since the final stage). Tags are sorted by name, integers compared by SAM integer value rather than BAM storage width; floats remain raw bits. No coordinate or record sorting is applied to the golden. | `scripts/somatic_mutect2_likelihoods_gate.sh OUTDIR`; five contigs chr21/22/19/20/13. AR/CR/HC/BI/BD/PG/RG/AS/XS/MC/MD/MQ/NM/SA included wherever present. PG/RG IDs are translated by the source-defined header merge, not normalized. AR/CR are attached inside `callMutations`, but their span values are already fixed here and included. XA depends on the called alleles; it is compared since the final stage. |
| Shared HaplotypeCaller regression | Existing HC tests and 41/41 tier0 stage digests unchanged | `cargo test --release -p bmb-somatic -p bmb-io -p bmb-hc`; `scripts/mac_tier0.sh cpu OUTDIR`, with `BMB_RG_DS` set to the reference path of the golden run. |

`bmb somatic mutect2-likelihoods` produces boundary projections, not a somatic VCF or
BAM; the VCF is the final stage's. Verification
commands, counts, timings and limitations are appended to
`reference/oracle/mutect2/VERIFICATION.md`; no stage-three gate is claimed on a
missing/skipped fixture. The integration test checks all five available
contigs, printing an explicit skip for absent golden directories; override the
root with `BMB_M2_LIKELIHOODS_GOLDENS` and reference with `BMB_M2_REFERENCE`.

## Mutect2 caller, final stage: raw VCF, stats and f1r2 archive (GATK 4.6.2.0)

`bmb somatic mutect2` takes the tumour and normal BAMs, the reference, the intervals, the
panel of normals and the germline resource, as sarek 3.10.0 runs GATK4_MUTECT2 for a
tumour-normal pair, and writes the raw VCF, `<output>.stats` and, with `--f1r2-tar-gz`, the
f1r2 archive, all from one pass over the reads. Goldens: GATK's own Mutect2 on one-contig
slices of the HCC1395 exome pair (`scripts/somatic_mutect2_slice.sh`).

| Output | Reference | Rule | Normalization |
|---|---|---|---|
| `*.mutect2.vcf.gz` records | GATK 4.6.2.0 Mutect2 | **every record, every byte** of the decompressed text | None |
| `*.mutect2.vcf.gz` header | same | **every line, in order, except `##GATKCommandLine`** | The existing rule for GATK VCFs. Compressed bytes are not gated; no `.tbi` is written yet. |
| `*.mutect2.vcf.gz.stats` | same | **bytes** | None |
| `*.f1r2.tar.gz` member names | same | **the set of three names**, `./` prefix included | Member order: GATK writes the members in the order its temporary directory lists them, which differs between machines (`docs/REFERENCE-VARIABILITY.md`). bmb always writes `ref_histogram`, `alt_histogram`, `alt_table`. The tar and gzip envelopes are not gated. |
| `ref_histogram`, `alt_table` in the archive | same | **bytes** | None |
| `alt_histogram` in the archive | same | **every value under its column label; every other line and the line endings by bytes** | Column order: GATK's 384 data columns come in a hash-map order that changes with the command line (`docs/REFERENCE-VARIABILITY.md`). The label set must be equal; rows are not sorted. |
| Orientation priors learned from the archive | `bmb somatic learn-read-orientation-model` on GATK's archive | **bytes** of the priors archive | None. A check that the archive rule above loses nothing that LearnReadOrientationModel reads. |
| Realigned reads with their `XA` tags | GATK's `--bam-output` | The third stage's record projection, now with every tag | As in the third stage; `XA` is no longer left out. |

`scripts/somatic_mutect2_gate.sh [CONTIG ...]` runs the command once per contig and applies
the first seven rows; a contig without a golden fails. The last row is
`scripts/somatic_mutect2_likelihoods_gate.sh`.

Results, 2026-11-13, from a build of the merged branch on the Spark. The port was developed
against seven contigs; chr17 and chr11 were made beforehand, kept off the machine the port
was written on, and run once it was finished.

| Contig | VCF records | Header, stats | f1r2 archive, priors | Reads with tags |
|---|---|---|---|---|
| chr17 (held out) | 305 of 305 | identical | identical | 534,667 identical |
| chr11 (held out) | 306 of 306 | identical | identical | 496,871 identical |
| chr21 | 38 of 38 | identical | identical | 95,695 identical |
| chr22 | 134 of 134 | identical | identical | 262,031 identical |
| chr19 | 335 of 335 | identical | identical | 563,178 identical |
| chr20 | 144 of 144 | identical | identical | 250,879 identical |
| chr13 | 97 of 97 | identical | identical | 165,350 identical |
| chr16 | 449 of 449 | identical | identical | 526,456 identical |
| chr12 | 337 of 337 | identical | identical | 537,627 identical |

2,145 records in all. The held-out pair passed on its first run, and the earlier stages'
gates pass on all nine from the same build (assembly regions, stats and filter counts;
haplotype records, 16,719 and 15,612 on the held-out pair).
Three runs of chr17 give the same VCF (decompressed bytes). The archive from the combined command and from
`bmb somatic mutect2-f1r2` alone are the same bytes on both held-out contigs. The HaplotypeCaller code the caller shares is unchanged in output: tier0 passes 41 of
41 digests on this branch.

One golden was wrong, not the port: GATK's `--assembly-region-out` file for chr17 was missing
18,881 bytes in the middle. A second GATK run wrote the whole file, which equals the port's
(`docs/REFERENCE-VARIABILITY.md`); the intact file is the golden now.

Limits. One tumour and one named normal with sarek's default arguments; no other mode
is supported, and flow-order read groups are refused. Where GATK's output order comes from the
iteration order of a Java hash map, the port reproduces that order for the cases the source
makes deterministic and refuses the one it cannot: a hash bin that Java would turn into a
tree (nine or more colliding allele keys), whose order can depend on identity hashes. No
golden reaches it; the most alleles in one record is five (`docs/spec/mutect2.md` §16). The
traversal is streamed (`docs/spec/mutect2.md` §17). On the Spark at tree `ad5e95a`
(2026-11-14) a one-chromosome slice peaks at 0.15 GiB (chr19) to 0.20 GiB (chr17), the
three-chromosome slice at 0.26 GiB, and the two scatter groups of the whole pair at 0.6 and
0.4 GiB (1,797 s and 415 s). These are measurements of this pair, not a ceiling: memory
follows local depth, as in GATK. Before streaming, a run held all reads of its intervals,
10.9 GiB (chr11) to 12.5 GiB (chr19) for one chromosome. The scatter-and-merge of sarek's
two interval groups has its own commands, below, and the whole pair passes through them:
`scripts/somatic_chain_gate.sh`, 16 of 16 identical (6,351 records, 2,024 PASS), run as the
last step of `scripts/somatic_mutect2_accept.sh`. That acceptance also runs every caller
gate on the ten slices and repeats three of them; the two internal chr21 checks need the
Java oracle dumps and are reported as skipped without them.

### Merging the scatter groups (GATK 4.6.2.0 MergeVcfs, MergeMutectStats)

sarek runs Mutect2 once per interval group and merges: `bmb somatic merge-vcfs` and
`bmb somatic merge-mutect-stats`.

| Output | Reference | Rule | Normalization |
|---|---|---|---|
| `*.mutect2.vcf.gz` (merged) | GATK 4.6.2.0 MergeVcfs (Picard) | **every decompressed byte**, header included | None: given the inputs in sarek's order even `##GATKCommandLine` is GATK's, because the first input's line is kept. Compressed bytes are not gated; no `.tbi` is written. |
| `*.mutect2.vcf.gz.stats` (merged) | GATK 4.6.2.0 MergeMutectStats | **bytes** | None |

Evidence, 2026-11-13. The golden (test `merge_goldens`): the two groups of the HCC1395 pair,
6,351 records, and `callable` 1.20404485E8. Beyond it, GATK was run on three sets of inputs
the commands were not written against (`scripts/somatic_merge_cases.sh`, on the Spark): the
nine slice VCFs in a scrambled order (2,145 records), two of them, and three with a
records-free VCF among them; VCF and stats identical in all three.

Scope: the commands are exact for Mutect2's scatter outputs and refuse the rest. The inputs'
headers must be equal but for `##GATKCommandLine` (Picard merges differing headers by rules
that are not ported), the sequence dictionary must list the header's contigs, and two inputs
may not have a record at the same position (Picard keeps both; in which order is not
confirmed, and disjoint interval groups cannot produce it). Only the `callable` statistic is
summed.

Internal boundaries used while porting (fragment grouping, the somatic evidence matrices and
LODs, unrounded annotation values, phase sets) have their own exact dumps against the
unmodified GATK jar on chr21, recorded in `reference/oracle/mutect2/VERIFICATION.md`; the
diagnostic command `bmb somatic mutect2-genotyping` writes them.

### Single-command somatic chain

`CHAIN_ONE=1 scripts/somatic_chain_gate.sh RUN OUT` runs `bmb somatic chain`
once from the two recalibrated BAMs, retaining work files for comparison. It
reads orientation input order from the golden task's `.command.sh`; golden
intermediates are comparison targets only. On the two-group HCC1395 exome pair,
acceptance remains **16 identical, 0 differ**. VCF records and headers excluding
`##GATKCommandLine`, stats/table bytes and orientation member bytes use the
existing chain normalizations. The pileup aggregate checks all per-group and
gathered tables plus contamination/segmentation and per-step read-filter counts
extracted from the chain's labeled stderr. No new output normalization is introduced.

Run on the gate machine under its resource lock, with a fresh OUT directory:

```sh
flock "$BMB_LOCK" env CHAIN_ONE=1 BMB="$PWD/target/release/bmb" bash scripts/somatic_chain_gate.sh "$HOME/omics/runs/somatic/S1-r1" /tmp/somatic-chain-one
```

Local optional differential test: `lockf -k /tmp/bmb-heavy.lock /usr/bin/time -l
cargo test --release -p bmb --test somatic_chain -- --nocapture`. It skips
explicitly if `m2-multi` or the reference is absent. This is orchestration
validation, not a replacement for the 16-comparison reference gate.

Spark, tree `ea9403f`, 2026-11-14: `CHAIN_ONE=1` on the whole HCC1395 pair gives 16 of
16 comparisons identical (6,351 records, 2,024 PASS) from one invocation, 41 min 28 s,
peak 0.65 GiB.

#### Parallel execution (2026-11-15)

The chain runs the contigs of every interval group, and the pileup passes, through one
pool of `--threads` workers (default: the available cores). A planning pass records each
contig's draws from the downsampling random stream through the real read path; a serial
replay gives each contig its starting state; an ordered sink rebuilds each group's VCF,
stats, f1r2 archive and pileup tables (`docs/spec/mutect2.md`). The gate is the same
16 comparisons. Two further checks:

- `scripts/somatic_chain_determinism.py` and `scripts/somatic_chain_contig_fixture.py`
  (Mac fixtures): every published file and kept intermediate, compressed bytes included,
  identical at 1, 4 and all threads, twice each, and to the binary of `882d6f0`. They fail
  on zero files, zero records or zero generator calls.
- `BMB_CONTIG_SELF_CHECK=1` reruns the serial caller inside the chain and compares the
  compressed VCF, stats, f1r2 archive and both pileup tables of every group byte for byte.

The chain prints each group's read-filter counts once, summed over its contigs, under the
lines `chain: calling and collecting pileups for <group>` and
`chain: pileup <sample>.<group>`; the gate reads GetPileupSummaries' counts from there and
compares them with GATK's log. A first version without those lines gave 15 of 16 with
every output file identical.

Spark, 20 threads, `CHAIN_ONE=1`, trees `a41a2fd` and the integration tree `23a4272`
(main with PRs 64, 66, 67 and 68):

| Pair | Serial, one command | Parallel | Comparisons | Peak RSS |
|---|---|---|---|---|
| HCC1395 | 41 min 28 s (`ea9403f`, 2026-11-14) | 5 min 17 s | 16 of 16 | 5.6 GiB |
| HCC1143 | 24 min 57 s (`882d6f0`, the same day) | 4 min 03 s, 3 min 58 s | 16 of 16 both times | 5.0 GiB, 5.2 GiB |

Self-check on HCC1143, twice: PASS for both groups (15 contigs with 2,975 generator calls,
11 contigs with 1,375), 16 of 16. The caller's summed read-filter summaries are identical
to the serial run's. On the integration tree the ten-slice acceptance
(`ACCEPT_NO_CHAIN=1 scripts/somatic_mutect2_accept.sh`, with the Java oracle dumps
configured) has 0 failed steps and 0 skipped checks, and the interval perturbation gate
again compares 1,353 records in 44 cases identical, with the one known malformed control
differing (issue 54). The largest contig now bounds the wall time: chr1's caller took
220 s (HCC1143) and 285 s (HCC1395).

2026-11-16, tree `2b8b80c`: the per-locus panel-of-normals lookup keeps a cursor instead
of rescanning the contig's sorted spans at every position (the same boolean). The serial
caller on chr1 alone gives a VCF, f1r2 archive, stats and read-filter summary
byte-identical to main `4f7031a` on both pairs: 200 s to 47 s on HCC1143 (activity and
region finding 166 s to 14 s) and 260 s to 179 s on HCC1395 (110 s to 37 s). `CHAIN_ONE=1`
at 20 threads, 16 of 16 on both: HCC1143 1 min 19 s (4 min 01 s on `4f7031a` the same
day), HCC1395 4 min 04 s (5 min 17 s). On the Mac the chr21 regions golden with the Java
oracle's per-locus activity dump passes. Measured the same day: the same contig's caller
takes 41.5 s pinned to a Cortex-A725 core and 19.6 s on a Cortex-X925 core.

### Second somatic pair, starting from BAMs

`scripts/goldens/somatic_bam_golden.sh ARTIFACT_DIR` produces `S2-r1` from the
HCC1143 tumour/normal BAMs already under `$HOME/omics/data/somatic2/hcc1143`.
It starts at `variant_calling`, uses Mutect2, the tier1 reference and somatic
resources (which must already exist), and Broad's generic exome intervals.
It needs GNU/Linux tools, Nextflow and the existing reference containers; it
neither downloads reads nor runs alignment. The default 150 GB free-space
threshold is a conservative allowance for conversion, scatter outputs and copied
goldens, not a measured peak; use `MIN_FREE_GB` to change it (allow more for repeats).
`run_sarek.sh` takes the resource lock; the runner must not take it again.

Runner parameters: `PAIR_ID=S2`, `PATIENT=HCC1143`, `TUMOUR_SAMPLE=tumor`,
`NORMAL_SAMPLE=normal`, `SEX=XX`, `TUMOUR_BAM`, `NORMAL_BAM`, `TUMOUR_BAI`,
`NORMAL_BAI`, `INTERVALS` (Picard `.interval_list` or BED), `REF`, `DICT`, `BUNDLE`,
`DATA` (generated inputs), `RUN_ROOT` and `RUNS=r1` (or `RUNS="r1 r2"`). BAM index
defaults replace `.bam` with `.bai`. The samplesheet names deliberately give
`--normal-sample HCC1143_normal`, matching the existing BAM SM. The
[3.10.0 usage documentation](https://github.com/nf-core/sarek/blob/3.10.0/docs/usage.md#start-with-variant-calling---step-variant_calling)
and [input schema](https://github.com/nf-core/sarek/blob/3.10.0/assets/schema_input.json)
confirm BAM/BAI input and status 0/1. The
[Mutect2 configuration](https://github.com/nf-core/sarek/blob/3.10.0/conf/modules/mutect2.config)
confirms the patient/sample normal SM construction and sample-based output prefixes.
Whether this entry point converts BAM to CRAM despite `save_output_as_bam` remains
unverified: inspect each harvested `MUTECT2_PAIRED-*/INPUTS` and `.command.sh`.
Do not assume a CRAM conversion preserves all BAM records without measurement.

The preparation helper converts Picard starts to zero-based BED starts and checks
bounds, reference-dictionary order and non-overlap; it never sorts or merges the
input silently. `inputs.md5` records the inputs/resources. Large BAM digests are
cached beside each BAM as `.md5.json`, invalidated by size, nanosecond mtime/ctime
or inode changes. Remove that sidecar to force rehashing. Repeats run both the
published-boundary comparison and the unpublished scatter VCF/f1r2 comparison;
DIFF/FAIL rows remain in the reports and must be reviewed. The runner preserves
both work trees and refuses to delete/retry an unsuccessful existing run.
`SOMATIC BAM GOLDEN DONE` signals successful orchestration, not an exactness result.

`scripts/goldens/somatic_harvest.sh RUN [--force]` promotes completed tasks under
`BAM_VARIANT_CALLING_SOMATIC_MUTECT2`, in trace order. Duplicate process/tag names
get `.2`, `.3`, etc. It copies regular task files, writes `TASK` and symlink
`INPUTS`, dereferences the staged Mutect2 BEDs and hashes the resulting tree.
`SHA256SUMS` covers every file except itself, with `./` paths. Existing goldens
are protected unless `--force` is given; multiple trace files are rejected rather
than choosing a run silently. Keep one intended trace in `results/pipeline_info`.

The two gates accept `TUMOUR_SAMPLE`/`NORMAL_SAMPLE` as sarek publication labels,
`NORMAL_SM` as the normal BAM SM, and `TUMOUR_BAM`/`NORMAL_BAM` as explicit inputs.
`TUMOUR_DIR`/`NORMAL_DIR` optionally override recalibrated sample directories when
using default BAM locations. Defaults retain HCC1395 paths and SM. The chain's
single-command mode derives SM directly from the BAM; `NORMAL_SM` controls the
step-by-step Mutect2 command. Both modes compare against the same golden and use
the existing normalizations. Use fresh gate output directories.

On the gate machine, from the repository root, set `BMB_LOCK` to the existing
shared resource lock used by `reference/run_sarek.sh` before running these commands:

```sh
: "${BMB_LOCK:?Set BMB_LOCK to the existing shared resource lock}"
export BMB_LOCK
mkdir -p "$HOME/.cache"
# Optionally prefix RUNS="r1 r2" for the variability measurement.
bash scripts/goldens/somatic_bam_golden.sh "$HOME/omics/runs/somatic/S2-artifacts"

export TUMOUR_SAMPLE=tumor NORMAL_SAMPLE=normal NORMAL_SM=HCC1143_normal
export TUMOUR_BAM="$HOME/omics/data/somatic2/hcc1143/hcc1143_T_clean.bam"
export NORMAL_BAM="$HOME/omics/data/somatic2/hcc1143/hcc1143_N_clean.bam"
export BMB="$PWD/target/release/bmb"
flock "$BMB_LOCK" bash scripts/somatic_chain_gate.sh "$HOME/omics/runs/somatic/S2-r1" /tmp/somatic-S2-steps
flock "$BMB_LOCK" env CHAIN_ONE=1 bash scripts/somatic_chain_gate.sh "$HOME/omics/runs/somatic/S2-r1" /tmp/somatic-S2-one
```

Local script validation: `python3 -I scripts/goldens/tests/somatic_scripts_test.py`.
The mock covers trace order, excluded failed tasks, CRAM input provenance, BED
copying, checksums and overwrite protection; preparation checks conversion and
invalid intervals plus checksum caching. The default-command comparison captures
14 step-by-step, 8 boundary-1 and 1 single-command invocation against the starting
revision using a failing stub binary and the local S1 goldens (no computation).
GNU time is removed in both test copies; a test-only `mapfile -t` compatibility
function supports the Mac's Bash 3. This is argument equivalence, not a numerical
gate. The local S1 copy has no `work/` tree or execution trace, so a real-run
harvest comparison could not be performed here.

**On the Spark, 2026-11-15** (scripts at `ad43f2a`, bmb built from `ea9403f`):

- The harvest, run on the first pair's sarek run, reproduces every data file of the
  hand-made `S1-r1/golden`; only the order of lines in `INPUTS` differs, and Nextflow's
  `.command.begin`, `.command.run`, `.command.trace` and `.exitcode` are now kept too.
- Reference run `S2-r1` (one sarek pass, 21 minutes; GATK's two Mutect2 groups took 17 min
  1 s and 19 min 40 s): sarek hands Mutect2 the BAMs themselves, with no CRAM conversion.
  2,552 raw records, 421 PASS; contamination estimated at 0.0227, so the contamination
  filter is exercised, which HCC1395 at about 99 % purity does not do. The repeat run
  (`S2-r2`) agrees with r1 at every level the gates use (`docs/REFERENCE-VARIABILITY.md`).
- Integration (tree `426bdc8`: main with the dangling-tail fix and these scripts): the
  one-command gate passes on both pairs, 16 of 16 each; tier0 and tier1 18 of 18; 178 tests
  pass with overflow checks on.
- Step-by-step gate: **16 of 16 identical** (per-group records 1,344 and 1,208, headers,
  stats and f1r2 archives; merged VCF and stats; orientation priors; the 14 pileup,
  contamination and segmentation comparisons; filtered VCF and filtering statistics).
  bmb Mutect2 took 769 s and 504 s, peaks 0.6 and 0.4 GiB.
- `CHAIN_ONE=1` gate: **16 of 16 identical** from one `bmb somatic chain` invocation,
  24 min 52 s, peak 0.60 GiB.

### Mutect2 interval perturbation gate

`scripts/somatic_mutect2_interval_cases.sh <slice-name-or-directory> <out-dir>` selects
at most three contigs in dictionary order. It scans both BAMs with samtools, excluding
unmapped, secondary, supplementary, duplicate and QC-failed reads and MAPQ below 20,
and finds the largest group sharing one alignment start **within the source BED**, per
sample and contig (ties: lowest coordinate, then sample name). `manifest.json` records
these peaks and counts. A count above 50 targets the default downsampler limit; a lower
count must be reported as a coverage limitation, not claimed to exercise downsampling.
The maker requires a GATK golden named `*.mutect2.<slice>.vcf.gz`, preferring
`r1/`, then `oracle/` (the `multi` layout), then the slice root. Missing or ambiguous
goldens fail clearly; bmb outputs are never discovered recursively. Only golden
records whose POS is in the source BED and a selected contig are eligible.

The baseline combines the 40 kb deep-pile windows with call-rich **4 kb** windows.
Per contig, greedily choose the golden-POS-centred window covering the most remaining
records, breaking ties by lowest start, until 32 records are covered or 32 windows
have been selected (or all records are covered). Also select the 4 kb window containing
the most indel records and the one containing the most multiallelic records, with the
same tie break. Union windows before clipping original source BED records; retain
original BED overlaps. This bounds the coordinate span by 176 kb per contig (528 kb
for three contigs), before window overlap, while targeting a few dozen records on
slices that have them. `manifest.json` records the golden path, eligible counts,
window union and call anchors. Each description repeats the selection rule.

The deterministic set is: baseline; reversed records; shuffled records (seed 4620);
each record split into abutting halves or pieces overlapping by 1 or 50 bp (overlap
clamped for short records); the union merged across gaps up to 300 bp; pairs around each
peak with exact gaps of 1, 50, 100 and 300 bp; boundaries immediately before and after
the peak; the first two and last two bases of each contig; one-base and two-base covered
intervals; duplicate records; and malformed empty and past-contig-end BED controls.
For a multi-contig slice, two additional cases put the deep-cut intervals directly across
contig transitions, in dictionary and reversed contig order. Each case has `intervals.bed`
and a one-line `description.txt`. The maker refuses to replace an existing manifest.

Additional call-centred cases select one anchor per contig, preferring indels, then
multiallelic records, then lowest POS (the indel-span case instead uses the lowest
deletion POS):

| Cases | Placement and expected GATK behaviour |
|---|---|
| `call-edge--1`, `call-edge-+0`, `call-edge-+1` | Rightmost included base one before, at, or one after call POS. Activity, assembly and output clipping can change/drop the edge call. |
| `call-indel-span` | Right edge after a deletion anchor but before the final REF base; emit the full overlapping event or change/drop it after reassembly. Omitted only if no deletion exists. |
| `call-tiny-1`, `call-tiny-2` | Call POS in a one/two-base target; padded reads may support a call, but activity/assembly may be insufficient. |
| `call-padding-inside-99`, `call-padding-inside-101` | Call 99/101 bp inside the left edge, around the default 100 bp assembly padding distance; target call can change with assembly context. |
| `call-padding-outside-99`, `call-padding-outside-101` | Call 99/101 bp outside the left edge; padded reads can contribute, but the outside anchor is not an output target. |
| `call-padding-overlap` | Two intervals leave a one-base gap at call POS; their 100 bp padded regions overlap across it. GATK can omit the excluded anchor or emit an overlapping event. |

These expectations explain possible changes from the full-slice golden, **not**
exceptions to equality: bmb must match the GATK run on the very same altered BED.

`scripts/somatic_mutect2_interval_gate.sh <cases-dir>` runs GATK 4.6.2.0 Mutect2 with
sarek's tumour-normal arguments and then bmb for each case. A pass requires ordered
VCF records and header lines (excluding only `##GATKCommandLine`) to match by bytes,
`.stats` to match by bytes, and the f1r2 archive to pass `somatic_f1r2_cmp.py` under the
existing member/column rules above. No record sorting or additional tolerance is used.
A GATK interval user-error rejection requires bmb to exit nonzero too; crashes,
missing prerequisites and lock failures do not establish paired rejection. Accepted
malformed controls are compared normally. Paired rejection establishes exit behaviour,
not equality of diagnostic wording. Each failure gets a second GATK invocation; its
outcome and reference-to-reference comparison are reported without masking the original
failure. First differing records/header lines/stats offsets and archive diagnostics are
retained in the case logs. A repeat difference requires investigation under
`docs/REFERENCE-VARIABILITY.md`, and still fails this gate.

Every case prints the number of VCF records compared (and each tool's count).
An otherwise identical zero-record comparison is `PASS (empty)`, counted separately;
headers, stats and f1r2 are still checked. The set fails unless **baseline is selected
and nonempty and at least four valid cases contain records in both tools**. Four
requires evidence beyond baseline, while allowing intentional tiny/edge cases to be
empty. Malformed controls do not contribute to that threshold. Subsets obey the same
rule; use `M2_INTERVAL_CASES=baseline,reversed,shuffled,call-padding-inside-99` for a
records smoke, or select other cases knowing an insufficient subset will fail.
The final line reports cases, cases with records, total reference records compared,
empty passes, paired rejections and failures (including set-level coverage failures).

Reference results, including interval rejections, are cached with a signature of the
BED bytes, arguments and source file metadata (size and nanosecond mtime); any intentional
in-place input replacement preserving both metadata values requires removing the case's
`gatk/signature.txt`. bmb always reruns. `M2_INTERVAL_CASES` selects a comma-separated subset.
`BMB`, `JAVA` (including an executable docker wrapper),
`GATK_JAR`, `SAMTOOLS` (maker), and `BMB_M2_REFERENCE` override local defaults as in
the oracle scripts. All indexes must already exist. Scripts never build or index inputs.
Temporary files are output-local: an in-output `TMPDIR` is honoured; a system/external
`TMPDIR` falls back to `<cases-dir>/tmp`. Container wrappers must mount the reference,
slice, jar and output at their host absolute paths and set their working directory there.
Every GATK and bmb invocation takes `lockf -k /tmp/bmb-heavy.lock` on macOS; on Linux
it takes an output-local flock. On the gate machine additionally hold the shared resource
lock around the whole maker/gate sequence. Allow roughly 15–30 minutes per slice for the
full set (estimate, not a measured performance result); failing cases take extra reference
runs. A pass applies only to the generated windows, samples and recorded peak counts.

Local smoke, 2026-11-14, base `ad5e95a`: release build passed on the 24 GiB Mac;
`M2_INTERVAL_CASES=contig-edges,tiny-1,tiny-2` on chr21 passed all three comparisons
against the existing GATK 4.6.2.0 jar and Homebrew JDK 17, serialized under the Mac lock.
All three VCFs have zero records; callable stats are respectively 0, 1 and 2, and the
headers, stats and normalized f1r2 archive contents match. The maker was also run on
`multi` (peaks: chr13 160, chr21 148, chr22 108 eligible reads).

Full sets on the Spark, 2026-11-14, bmb built from `ad5e95a`, scripts at `8015f58`
(chr21 took 42 s and `multi` 71 s for all cases, GATK included):

| Slice | Valid cases | Identical to GATK | Malformed controls |
|---|---:|---:|---|
| chr21 | 16 | 16 (header, stats, f1r2; 0 records in every case) | `invalid-empty`: both reject. `invalid-beyond-contig`: **GATK rejects, bmb accepts** |
| multi | 18 | 18 | the same |

**What this run does and does not show.** Every case has zero VCF records, in GATK and in
bmb: the windows were chosen around the deepest alignment-start piles, and no somatic
call falls in them. The comparisons that carry information are the callable-site counts
(1 to 14,512 sites) and the f1r2 archive contents, which depend on the traversal, the read
filters and the downsampler. So the run supports the streamed traversal and downsampling
under reversed and shuffled order, abutting and overlapping splits, merged gaps, gaps of 1
to 300 bases, cuts beside the deepest pile, contig edges, tiny intervals, duplicates, the
contig change and non-dictionary contig order. It says nothing yet about assembly,
genotyping or annotation under those perturbations. This historical row is not a records gate; the revised call-window selection and
non-empty rule above address that coverage gap, but require a fresh gate-machine run.

Full-set commands on the gate machine, from `~/omics/new_omics`, using the same
container image as the acceptance script (fresh output directory on every run):

```bash
cd ~/omics/new_omics
export INTERVAL_OUT=$HOME/omics/runs/somatic/interval-calls-$(date +%Y%m%d-%H%M%S)
mkdir -p "$INTERVAL_OUT/bin"
cat > "$INTERVAL_OUT/bin/java" <<'WRAPPER'
#!/usr/bin/env bash
exec docker run --rm -i -u "$(id -u):$(id -g)" \
  -v "$HOME/omics:$HOME/omics" -w "$PWD" \
  community.wave.seqera.io/library/gatk4_htslib_samtools:6fd46722be032bdd \
  "${0##*/}" "$@"
WRAPPER
cp "$INTERVAL_OUT/bin/java" "$INTERVAL_OUT/bin/samtools"
chmod +x "$INTERVAL_OUT/bin/"*
export JAVA=$INTERVAL_OUT/bin/java SAMTOOLS=$INTERVAL_OUT/bin/samtools
export GATK_JAR=$HOME/omics/oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar
export BMB=$PWD/target/release/bmb
unset M2_INTERVAL_CASES
# Run from a persistent shell: allow 15–30 minutes per slice, 45–90 total.
timeout 2h flock "$BMB_LOCK" bash -c '
  cargo build --release -p bmb --target-dir target || exit
  status=0
  for slice in chr17 chr21 multi; do
    out=$INTERVAL_OUT/$slice
    scripts/somatic_mutect2_interval_cases.sh "$slice" "$out" > "$INTERVAL_OUT/$slice-maker.log" || exit
    scripts/somatic_mutect2_interval_gate.sh "$out" > "$INTERVAL_OUT/$slice-gate.log" 2>&1
    rc=$?
    cat "$INTERVAL_OUT/$slice-gate.log"
    echo "$rc" > "$INTERVAL_OUT/$slice-exit.txt"
    (( rc == 0 )) || status=1
  done
  exit "$status"
'
```

The estimates are budgets, not measured revised gate-machine times. The known
past-contig-end failure should leave the overall command nonzero; it does not stop
the loop from collecting all three slices.

**Revised gate, on the Spark, 2026-11-14**, bmb built from `ad5e95a`, scripts at
`80ef03c`:

| Slice | Cases | Cases with records | Total records compared | Empty passes | Paired rejections | Failures | Elapsed |
|---|---:|---:|---:|---:|---:|---:|---|
| chr17 | 29 | 20 | 309 | 7 | 1 | 1 | 8 min 17 s |
| chr21 | 29 | 11 | 259 | 16 | 1 | 1 | 5 min 9 s |
| multi | 31 | 13 | 785 | 16 | 1 | 1 | 14 min 46 s |

Every case that produced a VCF matches GATK in records, header, stats and f1r2 contents:
1,353 records in 44 cases. On chr17 that includes a boundary at a call and one base after
it, a call alone in a one-base and a two-base interval, a boundary inside an indel's span,
and a call 99 and 101 bases inside an interval edge; the cases that put the call outside
the interval or outside its padding are empty in both tools, as they should be. The one
failure in each slice is the malformed control below.

Open difference, so the gate exits non-zero: an interval that ends past the contig is
accepted by bmb, which reads nothing for it and exits 0, where GATK stops with
`Badly formed genome unclippedLoc … exceed the contig size` (exit 2, same on a repeat).
It comes from the shared interval parser, not from the streamed traversal (issue 54).

## Release qualification and fixture evidence

Tests keep their optional local-fixture behavior in public CI. Set
`BMB_REQUIRE_FIXTURES=1` to fail a converted fixture comparison when its input,
reference oracle, or tool is unavailable. Existing explicit-configuration errors
and comparison assertions remain errors. `BMB_FIXTURE_LOG=/path/fixtures.tsv`
records decisions as tab-separated target-qualified test name, crate, `executed`/`skipped`, and
fixture description, with one append write per record across threads and test
processes. Backslash, tab and newline characters in fields are escaped. A test
with several fixture comparison groups can produce several records. `executed`
means the fixture check admitted the comparison, not that the comparison passed.

On the self-hosted Linux gate machine, with all fixture/oracle variables configured:

```sh
BMB_QUALIFY_ENV=/path/to/qualify.env scripts/qualify.sh /path/to/qualification-evidence
python3 -I scripts/qualify_summary.py /path/to/qualification-evidence/fixtures.tsv --require-all
```

`BMB_QUALIFY_ENV` names a file of `VAR=value` lines kept on the gate machine, outside
the repository: where its fixtures and oracles are, `TMPDIR`, the Cargo features and the
test profile. `scripts/qualify.env.example` lists every variable a run with no skipped
decision needs. The script reads the file before it builds, exports its variables, and
records the file's sha256 and the test profile in `report.txt`; it still sets the fixture
requirement itself. Without the variable the caller's environment is used as before.

The thin entry point builds the release CLI first, runs
`cargo test --workspace --no-fail-fast` with strict fixture policy and logging,
then summarizes the evidence even after test failures. It retains build/test
logs and a report with SHA, dirty status, toolchain, host/CPU, feature flags,
counts and exit codes. `BMB_QUALIFY_FEATURES` selects additional Cargo features;
the default is the workspace's default features. `TMPDIR` controls temporary
storage; builds use this checkout's `target/`. Take the gate machine's resource
lock around the entry point. The summary rejects malformed logs, zero executed
comparisons, and (with `--require-all`) any skipped decision.

A pass requires successful build, tests, and summary. It is evidence for the
fixture-backed comparisons actually reached in that run, under the existing
normalizations; it does not prove every pipeline stage or GPU parity. Ignored
tests remain ignored and require separate explicit campaigns.
There are currently two boundary exceptions: the missing-gzip skip in
`bmb-io/src/inflate/checks.rs` and missing-error-order-golden skip in
`bmb-somatic/src/filtering.rs` are not instrumented, because this task excludes
changes to those source directories. They must be accounted for separately;
a green qualification run alone cannot attest those comparisons executed.

Three things a qualification environment must get right, each found by a failing run:

- The Mutect2 goldens take over an hour each in an unoptimized debug build. Set
  `CARGO_PROFILE_DEV_OPT_LEVEL=2`; overflow checks and debug assertions stay on.
- A containerised `featureCounts` must start the program under the wrapper's own path
  (`exec -a`): featureCounts writes `argv[0]` into its table header and the oracle test
  compares that header.
- `BMB_CLOUD_RECAL_GATE` needs the header dump of a 30x CRAM gate run whose own header
  was still the BAM-mode merge. A dump from a run that already wrote the merged header
  fails the ID comparison.

**Gate machine, 2026-11-15, tree `20bc366`, CUDA build:** `scripts/qualify.sh` exits 0.
Build, tests and summary all succeed: 506 tests passed, none failed, 18 ignored; 74
fixture decisions executed, none skipped (32 distinct tests; a test with several
comparison groups records several). The first run with fixtures required, 2026-11-14,
had 36 executed and 10 skipped. Reaching zero took three fixtures copied from the Mac
(rnaseq-test, salmon-iu, starsolo-pbmc1k), a Subread 2.1.1 executable, the 30x header
dump, a golden VCF with its dbSNP file, and four Java dumps from the unmodified GATK jar
(`reference/oracle/mutect2/run_oracle.sh`, `run_assembly_oracle.sh`,
`run_likelihood_oracle.sh`, and `run_calls_oracle.sh` on seven chromosome slices); each
dump script reproduces GATK's own output before it dumps. One test changed:
`batch_boundaries_do_not_change_the_store_or_tallies` now honours
`BMB_RNASEQ_FIXTURE`. The two uninstrumented boundary exceptions above still stand.

The hosted workflow `.github/workflows/ci.yml` runs only in the public repository
or by manual dispatch. Hosted runs marked `skipped` on private main are by design;
the private repository's qualification evidence comes from the self-hosted gate
machine.

## Tumour-normal FASTQ orchestration (`bmb run --samplesheet`)

**Spark, 2026-11-15, tree `a6c33a0`:** the HCC1395 pair from FASTQ passes: both samples 17 of 17
preprocessing comparisons, scatter groups identical, chain 16 of 16; 58 min 23 s, peak
59.5 GiB (`docs/spec/somatic-run-design.md`). **Integration tree `23a4272`, same day** (main
with the parallel chain and GPU scoring at penalty 3): the same gate passes in 21 min 10 s,
peak 53.5 GiB; the chain's share fell from 2,512 s to 326 s. **Integration tree `aebef9a`,
2026-11-16** (main with the panel-of-normals cursor, the chain scheduling changes and the
parallel BAM index): the same gate passes in 17 min 23 s, peak 54.4 GiB (normal 372 s, tumour
446 s, chain 225 s; 21 min 19 s on main the same day). Pair mode's `.bai` is built by
`write_bai_htsjdk_threads`; on sarek's two recalibrated BAMs of this pair (13.0 and 14.6 GB) the
parallel index is byte-identical to the serial one and takes 10 to 12 s at 20 threads against
84 to 87 s. That index is not one of the gate's comparisons: sarek publishes a `.bam.bai`
written by a different tool, and the two differ. `scripts/somatic_run_gate.sh RUN_DIR OUT_DIR`
runs the pair from RUN_DIR/samplesheet.csv, using its params.yaml target BED and
reference DS, per-sample recorded BQSR gather/merge orders and seeds, and recorded
LearnReadOrientationModel order. Use a fresh OUT_DIR. It retains all intermediates.
The gate honors `BMB`, `REF`, `TMPDIR`, `BMB_THREADS`, `DENSE_SA_CACHE`,
`BMB_SA_INTERVAL` and `TARGETS`. Missing prerequisite fixture directories print
SKIP and exit 77; `BMB_REQUIRE_FIXTURES=1` makes that exit 1 via fixture_policy.sh.
No missing comparison produces a successful exit.

Each sample uses `scripts/preprocessing_gates.sh`, shared with `full_exome.sh`:
fastp chunk contents for every lane, all 12 mapped chunks per lane, MarkDuplicates
BAM and metrics, recalibration report and recalibrated BAM. The existing BAM,
report and metrics normalizations above are unchanged. Sample-specific task and
metrics lookup avoids accidentally comparing a tumour to the normal. Counts are
required, and every recorded verdict must PASS. Scatter BED names and complete
bytes must also equal RUN_DIR/golden/intervals.

`CHAIN_PRODUCED=.../results CHAIN_WORK=.../work/chain CHAIN_LOG=.../run.log`
tells `somatic_chain_gate.sh` to compare already-produced outputs without executing
any chain tool. It uses the CHAIN_ONE comparisons and required count (16 for the
two-group reference): per-group VCF records/header, stats, f1r2; merged VCF
records/header and stats; prior archive contents; all pileup/filter-count,
contamination and segmentation checks; filtered records/header and filtering
statistics. Missing/corrupt VCFs, empty/missing read-filter logs and failed archive
extraction are failures. All pipeline stage times and `/usr/bin/time -v` peak RSS
are printed before comparisons.

On the Mac, `lockf -k /tmp/bmb-heavy.lock bash scripts/somatic_run_plumbing.sh
/tmp/NEW-DIRECTORY` uses installed samtools only to create 2,000 paired FASTQs per
sample from the existing chr21 BAM slices, around chr21:10400001-10500000. It runs
the pair, two independent single-sample runs (including HC), then the standalone
BAM chain. It compares deterministic files byte for byte and applies only the
existing BAM/metrics normalizations to provenance-dependent files. **This is an
orchestration test, not a reference gate**; BAM-derived FASTQs have recalibrated
qualities and are not a replacement for original raw FASTQs.

Local scatter validation re-split the concatenated reference groups, in chr1 then
chr17 order: 296,453 records, both names and all bytes matched. The original full
target BED was not present locally; the gate-machine comparison additionally
verifies that actual input BED. Results and commands: `docs/spec/somatic-run-report.md`.

### BWA tumour mismatch penalty (B=3), Mac fixture

`~/omics-fixtures/bwa-b3-tier0` contains two unchanged fastp chunks, BWA
0.7.19-r1273 `-K 100000000 -Y -B 3 -R ... -t 20` SAM output, and its
coordinate-sorted BAM. `README` records provenance. Run:

```
lockf -k /tmp/bmb-heavy.lock /usr/bin/time -l scripts/mac_bwa_b3_gate.sh
```

The script builds only this checkout's `target/`, runs both chunks on NEON, on
the portable striped-SW path (`bmb-align/portable`) and on Metal (seeding, fused
seed extension and mate rescue), compares SAM record bytes literally in emission
order (only headers omitted), then uses existing `bmb dev gate-bam` normalization
for sorted BAMs. No new normalization is introduced. The CPU paths ask for GPU
extension too and must fall back with the same records; the Metal path fails unless
its log shows the scoring kernels ran and none fell back. `PATHS="neon portable"`
limits the run to the CPU paths. Timings and peak RSS are in `target/b3-validation/`.
Missing inputs fail this script; it has no silent skip. The B=4 regression is
`scripts/mac_tier0.sh cpu` with `BMB_BUILD_DIR=$PWD/target` and the golden's
`BMB_RG_DS`, under the same lock. Neither gate substitutes for the full
pair run on the gate machine.

2026-11-15 result: both chunks PASS on both CPU paths (81,773 / 81,821
records each), B=4 Mac tier0 41/41 PASS. Full commands, RSS, source audit and
remaining gate-machine work: `docs/strategy/bwa-mismatch-penalty-validation.md`.

2026-11-15, GPU scoring at B=3: both chunks PASS on NEON, portable and Metal (fused
extension and mate rescue on the GPU, no fallback). On the gate machine (CUDA build,
tree `42fb5d3`), the HCC1395 tumour exome alone to BQSR, gated against sarek's run with
`scripts/preprocessing_gates.sh`: fused extension twice, two-pass extension once and the
CPU route once (`BMB_GPU_EXTEND=0 BMB_GPU_RESCUE=0`), each 17 of 17, no fallback.
At the default penalty tier0nv 31 of 31 and tier1 18 of 18.

## RNA-seq end-to-end (`nf-core/rnaseq 3.27.0`, `--aligner star_salmon`)

Single-process `bmb rnaseq` (`--sample` single-sample or `--samplesheet` multi-sample cohort,
`--gpu`/`--no-gpu`, `--spill`/`--no-spill`, auto-spill above 4 GiB total gzipped input FASTQ).
Authoritative source specs: `docs/spec/{star,trimgalore,rnaseq-postalign,rnaseq-qc-and-merge}.md`,
`docs/research/pipelines/bmb-quant.md`, `docs/FEATURECOUNTS.md`. See
[RNA golden provenance](../reference/RNA-GOLDENS.md) for the inputs and images.

| Boundary | Reference | Gate | Normalization and evidence |
|---|---|---|---|
| `trimgalore/*_val_{1,2}.fq.gz`, `*_trimming_report.txt` | Trim Galore 2.3.0 (Rust), `--cores 4 --paired` | **decompressed FASTQ bytes + report text bytes** | Decompress gzip only for `val_1`/`val_2` (in-memory during fused `bmb rnaseq`). `NA12716_20M` (20M pairs): 100% byte-exact on decompressed trimmed reads and both `.txt` reports. |
| `fastqc/{raw,trim}/*_fastqc.zip` members `fastqc_data.txt` and `summary.txt`, also written to `*_fastqc/` | FastQC 0.12.1 (raw), Trim Galore 2.3.0 with fastqc-rust 1.0.1 (trim) | **decoded member bytes** | Compare both members, including duplication levels and module statuses. Residual variation is confined to printed percentages in the trimmed `Sequence Duplication Levels` module. Across ten tier0 references the total ends in `…182`, `…183` or `…184`. On `na11832` the port differs by the last digit in nine table rows and the stock default-thread run differs in five of those rows from `t1a`. The new audit found up to 4 ULP in the tier0 and perturbation group, and 28 ULP (2e-13 percentage points) on NA12716 versus 12 ULP between its stock repeats. The strict comparison reports these differences. [Trim Galore dependency lock](https://github.com/FelixKrueger/TrimGalore/blob/v2.3.0/Cargo.lock#L504-L508), [upstream determinism fix](https://github.com/ewels/FastQC-Rust/releases/tag/v1.1.0). The pinned 1.0.1 residual is accepted. The separate `fastqc-dup-v1.1.0` check compares both trimmed mates' complete duplication modules and their per-module `summary.txt` lines byte for byte. [Oracle provenance and commands](../reference/RNA-GOLDENS.md#trimmed-fastqc-duplication-oracle). |
| Reference prep (`filtered.gtf`, `genome.transcripts.fa`, `filtered.bed`) | `CUSTOM_GTFFILTER`, `MAKE_TRANSCRIPTS_FASTA`, `EAUTILS_GTF2BED` | **bytes: 3/3** | None. GENCODE v49 GRCh38 and `chr20_22` both byte-exact (serial and Rayon-parallel `prepare_reference_parallel`). |
| `star_salmon/log/<sample>.SJ.out.tab`, `<sample>.Log.final.out` | STAR 2.7.11b `--twopassMode Basic --quantMode TranscriptomeSAM` | **`SJ.out.tab` bytes; `Log.final.out` bytes except timestamps and `Mapping speed`** | `rnaseq-tier0/t1` (single-thread STAR oracle): pass-1 and final `SJ.out.tab` byte-exact, `Log.final.out` 0 diffs. `NA12716_20M` (`star_full`, 215,926 SJs): `SJ.out.tab` byte-exact, `Log.final.out` 0 diffs. GB10 GPU wavefront seeding verified 0 per-hit mismatches vs CPU across 9.07M `tier0` queries (`--verify-gpu`). |
| STAR genomic & transcriptome BAMs (`Aligned.out.bam`, `Aligned.toTranscriptome.out.bam`) | STAR 2.7.11b | **records + tags identical** (exact record order against `STAR --runThreadN 1`) | `rnaseq-tier0/t1`: 2,088,581/2,088,581 genomic records and 7,010,812/7,010,812 transcriptome records identical (including every `0x100` `mt19937(0)` primary bit). On multi-threaded `rnaseq-r1` (`NA12716_20M`), STAR's multi-threaded RNG tie-breaks multi-mappers by worker completion order (`r1 != r2`), while bmb CPU == GPU is record-for-record identical across all 53,855,380 records. |
| `star_salmon/<sample>/quant.sf`, `quant.genes.sf`, `lib_format_counts.json`, `aux_info/{ambig_info.tsv,expected_bias.gz,observed_bias*.gz,fld.gz}` | Salmon 2.7.0 `-a` | **bytes** (`fld.gz` decompressed bytes) | Same rule as the alignment-quantification table above; holds identically via zero-BAM in-memory `bmb-quant::intake` on `tier0`, `NA12716_20M`, and the 2-sample cohort. |
| `star_salmon/<sample>/cmd_info.json`, `libParams/flenDist.txt` | Salmon 2.7.0 `-a` | **bytes** | Compare the staged names and every fragment-length probability. The command record matches on GM12878_REP1, NA12716_20M and the human IU subset. On macOS 12 of the 1,001 probabilities differ on each full sample, by at most 2 parts in 10¹⁵. |
| `star_salmon/<sample>/aux_info/meta_info.json`, `logs/salmon_quant.log` | Salmon 2.7.0 `-a` | **bytes after masking run measurements** | Mask only `start_time`, `end_time`, `total_time_seconds` and `peak_rss_kb` in the JSON and the start and end timestamps in the log. GM12878_REP1, NA12716_20M and the human IU subset match both rules. |
| `star_salmon/salmon.merged.{gene,transcript}.SummarizedExperiment.rds` | R 4.3.3 and SummarizedExperiment | **gzip-decoded bytes** | Compare the complete R objects, including assay types, row and column order and metadata. Both decoded objects match for GM12878_REP1, NA12716_20M and a two-sample table (`crates/bmb-rnaseq-qc/tests/data/two-samples`). Stock's repeated gzip streams match each other and differ from bmb's. |
| `star_salmon/salmon.merged.*.tsv` (all 10 gene + transcript tables) | `tximport` (R 4.3.3 on aarch64) | **bytes: 10/10** | None. Reproduces R aarch64 `LDOUBLE` (`DoubleDouble`) accumulation and `formatReal` formatting. Verified 10/10 byte-exact on `tier0`, `NA12716_20M`, and the 2-sample cohort (`TIER0` + `NA11832`, nf-core sample column order). |
| `star_salmon/<sample>.markdup.sorted.bam`, `picard_metrics/<sample>.markdup.sorted.metrics.txt` | Picard 3.5.0 MarkDuplicates (`MarkdupCompat::Picard350`) | **records and header identical after command-line normalization. Metrics bytes except command-line/timestamp lines** | Remove only the `CL:` fields from `@PG` and STAR’s command-line `@CO`. Compare all remaining header bytes, including `@HD` without `GO:none`, `@SQ`, `@RG`, and the `samtools` and `samtools.1` IDs, parents, versions and order. Reject a primary mapped alignment with a mapped mate if its `RG` is missing or unresolved. This profile is used by both RNA-seq markdup paths. |
| `star_salmon/<sample>.markdup.sorted.bam.bai` | `samtools 1.24 index` (htslib 1.24 `BAI\x01`) | **htslib 1.24 layout, two-sided** | `bmb dev samtools-bai` on golden `NA12716_20M.markdup.sorted.bam` reproduces the golden 2,722,680-byte `.bai` byte-for-byte; streaming `StreamBaiBuilder` matches `build_from_bam` byte-for-byte. |
| `star_salmon/samtools_stats/*.{stats,flagstat,idxstats}` | `samtools 1.24` | **bytes** | None. Verified byte-exact on both `.sorted.bam` and `.markdup.sorted.bam` (with exact match against `t1` and golden BAMs). |
| `star_salmon/bigwig/<sample>.bigWig` | UCSC `bedGraphToBigWig` v4 (Kent) | **bytes** | None. Reproduces Kent `f32` `sum_squares` widening and exact `bbiCalcResScalesAndSizes` / `bbiWriteZoomLevels` zoom-level selection. Verified byte-exact on `NA12716_20M.bigWig` (91.8 MB), `TIER0.bigWig` (3.1 MB), and sparse `NA11832.bigWig` (1.1 MB). |
| Deterministic `star_salmon/rseqc/**` outputs | RSeQC 5.0.4 | **bytes** | Compare BAM-dependent files against the matching single-thread STAR golden or the same input BAM. |
| `junction_saturation/*junctionSaturation_summary.txt` and `rscript/*junctionSaturation_plot.r` | RSeQC 5.0.4 | **all 20 points against seeded reference replay and the 100% endpoint against the unseeded golden** | RSeQC 5.0.4 `junction_saturation.py:82–83` calls `ParseBAM.saturation_junction`. `qcmodule/SAM.py:3949–3973` appends occurrences in BAM record and CIGAR order and calls module-level `random.shuffle`. The port uses CPython 3.13.15 integer seeding, MT19937 and the `getrandbits` rejection sampler, with seed 0 by default. The stock script runs unmodified after a wrapper calls `random.seed(k)`. The full plot and all 20 TSV rows matched on tier0, NA12716_20M, odd pairs, reverse stranded, trunc75 and NA11832 at seeds 0 and −4294967297, with the same bmb markdup BAM on both sides. [Spark results and commands](validation/rnaseq-final-spark.md) The 19 partial-depth points remain subject to the stock run’s unseeded shuffle. Strict comparison reports their differences and verifies the exact 100% endpoint independently. |
| `star_salmon/dupradar/**` | dupRadar 1.38.0, R 4.4.3 with OpenBLAS 0.3.34 | **bytes, including both printed coefficients** | The constant-RPK oracle keeps the intercept and emits `NA` for the slope. The port now computes its starting mean with the inverse link and pins `libm` to 0.2.16. The strict gate still reports the coefficient residuals. The first divergence and the isolated backend experiment are recorded below. |
| `star_salmon/featurecounts/*.featureCounts.{tsv,tsv.summary}`, `*.biotype_counts*_mqc.tsv` | Subread featureCounts 2.1.1 and nf-core biotype script | **bytes with path-only normalization of the command line** | The fused report records the stock module’s six-CPU `process_medium` command (`-T 6`) independently of the bmb worker count. All other command fields, rows, counts and summary remain in the gate. |

### RNA-seq exactness diagnostics

The FastQC-Rust v1.1.0 source build uses Java HashMap bucket order for the
floating-point accumulation of corrected duplication counts. The stock v1.0.1
build iterates a process-randomized Rust HashMap, which changes summation order.
On the stock trimmed FASTQs for tier0, odd, reverse-stranded, trunc75, NA11832
and NA12716_20M, all 12 duplication modules and their 12 `summary.txt` status
lines match v1.1.0 byte for byte.
The full v1.1.0 data members differ in the FastQC version and Basic Statistics
fields, and on tier0 and odd in the formatting of overrepresented-sequence
percentages. The strict golden comparison remains against v1.0.1 and reports
the changing percentages. Reproduce the audit with
`scripts/rnaseq_fastqc_audit.py STOCK_TRIM_REPORTS BMB_FASTQC_TRIM`.
[FastQC-Rust 1.1.0](https://github.com/ewels/FastQC-Rust/releases/tag/v1.1.0)

The dupRadar scripts rebuild the exact fit inputs from integer counts and
lengths, then trace the actual R 4.4.3 `glm.fit` using `sprintf("%a")` and the
Rust implementation using the corresponding IEEE-754 bits. Raw RPK and
response vectors agree. The first portable divergence is `log10(RPK)`, with
19 of 1,346 tier0 values changed (first at row 14, R `3fea7ce8371601e8`, Rust
`3fea7ce8371601e9`). The counts for odd, reverse, NA11832 and NA12716_20M are
32, 33, 34 and 547 respectively. Matching Spark's glibc in the diagnostic
removed every difference through `w` at iteration one after the initial mean
fix. Before that fix, even with glibc, 85 initial tier0 means differed.

The first tier0 QR intercept is `c00396e1683ec5bf` with the golden OpenBLAS
and `c00396e1683ec614` with reference Netlib BLAS. The glibc diagnostic with
the Rust QR also gives `c00396e1683ec614`. On NA12716_20M, changing only
`OPENBLAS_NUM_THREADS` from the image default to 1 changes the first QR
intercept from `c003a5873fae3dcc` to `c003a5873fae3cb7` and the printed
slope from `3.90407472609461` to `3.90407472609462`. Matching the stock
coefficient bytes requires the golden math and the selected OpenBLAS
reduction order, including the threaded large-input path. The remaining
portable-math and QR differences are reported as strict residuals, with no
tolerance. [Probe commands and trace digests](../reference/RNA-GOLDENS.md#dupradar-fit-probe)

The portable Rust traces were byte-identical across Linux and macOS at all
five inputs under Rust 1.99.1. Both coefficient lines still differ from the
stock output for tier0 and NA12716_20M. The NA12716_20M golden gives
`0.00148134262264021`, `3.90407472609461` and the port gives
`0.00148134262264022`, `3.90407472609463`.

Salmon quantification in `bmb-quant` calls the system implementation of
`exp`, `ln` and `ln_1p` in fragment weighting and inference. The tximport
length correction in `tximport.rs:340,350` calls system `ln` and `exp`
around `DoubleDouble` accumulation. This is a platform dependency of the
byte comparisons. The gate compares the resulting files byte for byte.

The [per-input residual lists](validation/rnaseq-residuals/) contain only
the measured dupRadar coefficients and FastQC-Rust 1.0.1 duplication lines.
Each tab-separated row carries the golden relative path (with
`!fastqc_data.txt` for a ZIP member), one positive, 1-based line number, and
the exact bmb bytes in hex, including the line ending. The gate prints
`ACCEPTED RESIDUAL` for differences that match those pins and fails on
changed pins or other gated differences. It checks the trimmed FastQC reports
and the RSeQC plot structure and 100% endpoints even when the originals
differ between stock repeats. The seeded gate checks every saturation point.

The standalone `rnaseq_qc_dev bam-qc --golden-star-salmon DIR` gate is strict
by default. Its optional `--accepted-residuals FILE.tsv` uses the same line
and bytes columns with paths relative to `star_salmon`, and its exact
saturation endpoint check is always enforced.

The [Spark RNA-seq validation](validation/rnaseq-final-spark.md)
found 53/57 matching tier0 files before these fixes, plus a two-sided BAI pass.
The rerun matches 54/58 directly, including 2,088,581 markdup records and the
header after command-line normalization. The BAI is a 55th match under its two-sided gate. The
remaining strict file differences are FastQC, dupRadar, and the unseeded plot.
The independent validation found 41/43 matching stable NA12716 files. The
review-fix rerun matches 42/43, with the dupRadar fit as the remaining stable
difference. The tightened NA12716 header comparison passes. The unseeded
partial saturation points differ in both samples and the 100% endpoint matches
in both. The prior CPU and GPU runs match on 64 output files by bytes, including
the 53,855,380-record markdup BAM, and on the normalized STAR log. The 12-thread
cohort reference was run once, with 77/104 matching files and all ten merged
tables matching. Multi-threaded STAR order and primary-alignment variability
limits comparisons against that cohort run.

## Single-cell end-to-end (`nf-core/scrnaseq 4.2.0`, STARsolo)

Single-process `bmb scrnaseq` (multi-lane 10x v3 `--cdna`/`--cb-umi` FASTQs → STAR 2.7.11b two-pass alignment → zero-BAM in-memory `bmb-solo::SoloStream` counting + CellRanger2.2 cell calling).

| Boundary | Reference | Gate | Normalization and evidence |
|---|---|---|---|
| `Barcodes.stats`, `Gene/{Features.stats,Summary.csv,UMIperCellSorted.txt}`, `Gene/{raw,filtered}/{matrix.mtx,barcodes.tsv,features.tsv}` | STARsolo **2.7.10b** arm64 source build, PBMC 1k v3 (66,601,887 reads, 2 lanes, GRCh38) | **bytes: 10/10** | The `solo/s1` and `s2` oracles use the nf-core STAR_ALIGN command and a STAR 2.7.11b index. Both bmb CPU and GPU matched all ten files in the independent validation (1,119 cells, 10,473,444 UMIs, 34,520,418 counted reads). |
| `SJ.out.tab`, `Log.final.out` | Same | **`SJ.out.tab` bytes; `Log.final.out` bytes except timestamps and `Mapping speed`** | **126,092/126,092 junctions byte-exact** and **0 diffs** in `Log.final.out` on both CPU and GB10 GPU runs. |

## RNA-seq variant preprocessing with standalone `SplitNCigarReads`

The reference is standalone GATK 4.6.2.0. The golden inputs, maker and images
are recorded in [Golden provenance](spec/rnavar.md#4-golden-provenance).

| Boundary | Reference | Gate | Evidence |
|---|---|---|---|
| Split BAM | GATK 4.6.2.0 `SplitNCigarReads` | **SAM text in file order. Header except `@PG`.** | Tier0 has 2,237,688 records, and NA12716_20M has 64,956,240. Tier0 reference repeats agree. The reference writes two SplitNCigarReads `@PG` lines. Bmb writes one. |
| Standalone split BAI | htsjdk 4.2.0 `BAMIndexer` | **htsjdk layout, two-sided** | `bmb dev htsjdk-index` reproduces the golden BAI for its own BAM (200,488 B tier0, 3,957,608 B NA12716_20M) and the bmb BAI for its own BAM. |

## RNA-seq variant calling with `bmb rnavar`

The oracle is a hand-run STAR 2.7.11b, samtools and GATK 4.6.2.0 chain.
Its interval traversal corresponds to nf-core/rnavar 1.3.0 with `--skip_intervallisttools`, an exon BED, BQSR enabled and ordinary VCF output. A stock Nextflow run remains outstanding. [Golden provenance and commands](spec/rnavar.md#4-golden-provenance).

| Boundary | Reference | Gate | Evidence |
|---|---|---|---|
| MarkDuplicates BAM from FASTQs | STAR 2.7.11b one-thread output, samtools sort and GATK 4.6.2.0 MarkDuplicates | **SAM text in file order. Header compared except `@PG` and the FASTQ comment below.** | Both tier0 STAR arms match 2,006,846 records. The `@HD` line agrees. The FASTQ `@CO` residual is listed below. |
| Saved split BAM | GATK 4.6.2.0 `SplitNCigarReads --intervals` | **SAM text in file order. Header compared except `@PG` and the FASTQ comment below.** | Tier0 `--bam` and both FASTQ arms match all 1,232,291 records. The earlier unrestricted split produced 2,147,733 records on the same inputs. The FASTQ `@CO` residual carries forward. |
| Recalibration table | GATK 4.6.2.0 `BaseRecalibrator --use-original-qualities` | **Bytes** | Tier0 `--split-bam`, `--bam` and both FASTQ arms match. The separate OQ gate adds distinct OQ tags to 37,259 of 2,237,688 split records. Its table matches by bytes and differs from the GATK QUAL-only control. The ApplyBQSR arm matches all 1,256,062 raw recalibrated records. [Spark results and commands](validation/rnavar-final-spark.md) |
| Recalibrated BAM | GATK 4.6.2.0 `ApplyBQSR --use-original-qualities` | **Raw BAM record bytes in file order. Header compared except `@PG` and the FASTQ comment below.** | Tier0 `--split-bam` matches all 1,256,062 records and `@RG` placement. Tier0 `--bam` and both FASTQ arms match all 1,217,496 records. The FASTQ `@CO` residual carries forward. |
| Published `*.bam.bai` | samtools 1.24 `index` | **Bytes against samtools indexing the same BAM** | Tier0 checks the published MarkDuplicates, saved split and recalibrated BAM indexes. Index offsets depend on that BAM's BGZF layout. |
| HaplotypeCaller and filtered VCFs | GATK 4.6.2.0 HC with `--dont-use-soft-clipped-bases --standard-min-confidence-threshold-for-calling 20`, then VariantFiltration at SNP cluster 3/35, FS > 30 and QD < 2 | **Records and headers except `##GATKCommandLine`.** | Both tier0 VCFs match all 2,208 records from `--split-bam` or all 2,200 from `--bam` and from each FASTQ arm against its matching STAR oracle. |
| Whole-input `rnavar --bam` | Unrestricted GATK 4.6.2.0 SplitNCigarReads on the same tier0 MarkDuplicates input | **SAM text in file order, header except `@PG`, and same-BAM BAI** | All 2,147,733 saved split records match with neither `--intervals` nor `--gtf`. |
| Full-depth NA12716_20M chr20 | GATK 4.6.2.0 on the same chr20 MarkDuplicates slice and exon BED throughout | **Split and recalibrated BAMs, same-BAM BAIs, recalibration table, HC and filtered VCFs under the rules above** | 892,067 split records, 888,961 raw recalibrated records and both 1,110-record VCFs match, with 989 filtered VCF records marked PASS. |
| Full GRCh38 NA12716_20M FASTQ chain | Bmb CPU and GPU STAR runs | **Bytes across both backends.** | All six runs agree on markdup and recalibrated BAMs, BAIs and recalibration tables. Round-two verification also hashed the retained compressed VCFs and TBI files directly. All four hashes agree across the six runs. The filtered VCF has 44,070 records and 38,269 PASS. |

**Residuals.** The FASTQ BAM header gate requires exactly one STAR
`@CO user command line: STAR ...` line in the reference and zero such lines
in bmb. It then compares every other line and the binary reference
dictionary, with the stated `@PG` exception. The repeat oracle gate requires
the STAR comments to differ only in `--outFileNamePrefix`. The original eight
failures are available as [header diffs](spec/rnavar-header-diffs.txt).
The one-thread STAR oracle fixes input order for the end-to-end comparison.
The earlier 20-thread FASTQ oracle differed at `chr22:39318485` after STAR
changed the order of tied alignments before duplicate marking.

Stock rnavar 1.3.0 feeds STAR's coordinate-sorted BAM through samtools sort
before Picard MarkDuplicates. In the isolated STAR 2.7.11b sorter experiment,
the direct STAR BAM differed from the oracle at 1,340,657 of 2,006,846 tier0
positions. The stock re-sort then matched all tier0 records in order, before
and after MarkDuplicates. On NA12716_20M chr20, direct STAR differed at
247,584 of 736,938 positions. The stock re-sort still differed at 101,305 of
those positions both before and after MarkDuplicates. Both STAR-sorted arms
changed four duplicate flags relative to the oracle. This order and
duplicate-selection difference remains a stock-parity residual.

The `star_chr20_22` index was generated with `sjdbOverhang=100`. Stock's
default `read_length=150` supplies `--sjdbOverhang 149` to STAR. STAR rejects
that value with the prebuilt index. The sorter comparison used the index
value so both sorters received the same alignments.
[Sorter counts and reproduction commands](validation/rnavar-final-spark.md)

MarkDuplicates and SplitNCigarReads record comparisons use SAM text, which
does not encode widths of BAM scalar integers or the BAM bin field. The
ApplyBQSR gate hashes the uncompressed record stream, including record lengths,
bins, auxiliary types and integer widths. BAI equality is checked against the
same BAM and VCF equality against decompressed VCF with GATK command lines omitted.

The RNA entry points validate the entire FASTA during load. GATK validates
only the indexed reference windows it fetches, so an invalid base outside
every fetched window can trigger an earlier error in bmb. ApplyBQSR
preserves legacy BAM `H` tags. htsjdk decodes those tags as byte arrays and
would serialize them as `B` tags. The RNA fixture comparisons do not cover
that tag conversion.
Bmb also rejects a nonempty `OQ` whose length differs from the read length.
GATK 4.6.2.0's original-quality accessor decodes the tag without this length
check. The OQ parity fixture uses valid, length-matched qualities.

Stock interval scatter is a residual. The v1.3.0 default is 25
(`nextflow.config:87`). SplitNCigarReads runs per shard before SAMTOOLS_MERGE
(`subworkflows/local/splitncigar/main.nf:20–47`), and HaplotypeCaller runs per
shard before MergeVcfs (`workflows/rnavar.nf:187–208,228–235`). Bmb and the
hand-run oracle traverse one unsplit exon BED. Stock scatter and its downstream
merge/index outputs are outside this gate. [Tagged source and configuration](spec/rnavar.md#4-golden-provenance).

The previous FASTQ perturbation oracle split the whole input. Its two arms
differed in recalibrated BAM records, including mate positions affected by
off-target splitting, while the recalibration table and VCFs agreed. The
committed maker now uses the same interval-aware split traversal as the gate.

On Spark with Rust 1.99.1, the regenerated oracles passed
`scripts/rnavar_gate.sh` with `TIER0-RESULT 0` and `GATES-RESULT 0`. The
germline digest check returned 41/41. The separate
`scripts/rnavar_perturb_gate.sh` passed eight altered inputs and two
unaltered tier0 FASTQ arms (CPU and GPU). The interval-filtered half-template
BAM produced 651,383 saved split records.
