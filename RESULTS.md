# Results

Every number on this page comes from a run whose outputs were gated identical to sarek
3.10.0 — either final VCF record-identical in the default fused mode (`--alignments none`),
or identical at every stage boundary (`--write-intermediates`: 41 artifacts for a 30× genome,
18 for an exome) — unless it says otherwise. Hardware: one NVIDIA DGX Spark (GB10 GPU, 10
Cortex-X925 + 10 Cortex-A725 cores, 128 GB unified memory). Timings are on HG002, GRCh38
(iGenomes GATK bundle); [nine more datasets](#exactness-across-samples) pass the same gates.

The sarek timings come from runs that also published sarek's chunk, duplicate-marked and
recalibrated BAMs (`save_mapped`, `save_output_as_bam` in `reference/params.*.yaml`). The
default fused bmb run writes only the VCF. With the same artifacts written
(`--write-intermediates`), bmb is 11.3× faster than sarek at 30× and 13.8× on the exome.

## Headline

| FASTQ → VCF | sarek 3.10.0 | bmb (default fused) | bmb vs sarek |
|---|---:|---:|---:|
| 30× whole genome (350M pairs) | 11 h 24 min (41,044 s) | **51 min 43 s (3,103 s)** | **13.2×** |
| Whole exome, Agilent v7 (40.9M pairs) | 1 h 08 min (4,107 / 4,134 s) | **4 min 08 s (248 s)** | **16.6×** |

- **Identical output.** Default fused `bmb run` (`--alignments none`, publishing no
  intermediate BAM, CRAM, or FASTQ artifacts; temporary WGS prep chunks and `.nspill`
  streams are removed as soon as consumed): 4,773,797/4,773,797 30× VCF records identical
  (232 MB final VCF + `stages.tsv` on disk) and 42,358/42,358 exome VCF records identical
  (2.3 MB final VCF + `stages.tsv` on disk). With
  `--write-intermediates`: 41/41 artifacts at 30× (703M mapped records, 3,619 s after reboot)
  and 18/18 on the exome (306 / 290 s in the 2026-10-23 bake-off).
- **Which sarek.** The goldens are sarek on arm64 and, for the 30× genome, sarek on x86 with
  HaplotypeCaller in Java mode, which matches arm64 record for record. sarek's default x86
  configuration (Intel GKL) differs in about 2% of 30× records
  ([docs/REFERENCE-VARIABILITY.md](docs/REFERENCE-VARIABILITY.md)).
- **Same box, one job at a time,** page caches evicted between runs. The sarek times are from
  the 2026-10-17/18 and 2026-10-23 bake-offs. The default fused bmb times are from
  2026-12-07 (30×: 3,103.4 s, zero `timing_suspect` warnings after `drop_caches` +
  `compact_memory`, 21.7/21.7 GB index and all GPU buffers on 2 MiB pages; the earlier
  2026-12-06 fused run on fragmented GPU pages took 3,170.2 s, prior diagnostic runs on
  fragmented memory took 3,869–4,024 s, and the clean post-reboot diagnostic run on
  2026-10-27 took 3,619 s) and 2026-12-06 (exome: 248.2 s).
- **Peak memory** at 30×: bmb 77.3 GB in the 2026-12-07 fused run (76.9 GB on 2026-12-06,
  72.5 GB in 2026-10-23, 77 GB in 2026-10-27).

### Where the 30× run goes (default fused VCF-only, 2026-12-07)

| Stage | bmb (fused) | prior diagnostic (2026-10-27) | runs on |
|---|---:|---:|---|
| Prep (fastp filtering and chunking) | 285 s | 323 s | CPU, overlapped with alignment |
| Alignment (BWA-MEM + sort) | 2,072 s | 2,172 s | GPU seeding, extension and mate rescue; CPU for the rest |
| MarkDuplicates (+ in-flight BQSR tables) | 246 s | 286 s | CPU |
| BQSR (WGS stream setup; tables in markdup, ApplyBQSR in HC) | **0.13 s** | 201 s | CPU, streamed on the fly into HaplotypeCaller (298 s apply busy time across 8 threads, hidden behind HC; in-memory exome records BQSR separately: 14.1 s) |
| HaplotypeCaller (+ on-the-fly ApplyBQSR) | **766 s** | 938 s | CPU, with a share of PairHMM on the GPU |
| **Total** | **3,103 s** | **3,619 s** | 232 MB final VCF (+ `stages.tsv`); 4,773,797/4,773,797 records identical |

Stage times overlap slightly (prep with alignment), so they do not sum exactly to the total.
Alignment is now 67% of the run. Its main remaining limit is the FM-index lookups BWA's
algorithm requires, which bmb must reproduce one for one (see [docs/LEARNINGS.md](docs/LEARNINGS.md)).

## Exactness across samples

The timings above are HG002. The same gates were then run on nine more inputs
(2026-11-05 to 11-09), each against its own pair of sarek 3.10.0 runs, r1 and r2, made on the
same Spark. Every artifact matched on every sample.

| | Sample | Data | Gates | VCF records |
|---|---|---|---|---:|
| E1 | HG001 | exome, Agilent v7, NovaSeq 6000 | 18/18 | 42,189 |
| E2 | HG003 | exome, IDT xGen, NovaSeq 6000 | 18/18 | 22,436 |
| E3 | HG004 | exome, IDT xGen, HiSeq 4000 (2×150) | 18/18 | 22,151 |
| E4 | HG005 | exome, Agilent v7, HiSeq 4000 (2×150) | 18/18 | 39,285 |
| E5 | HCC1395BL | exome, Agilent v6 + UTR, HiSeq 1500 (2×126), 88.5M pairs | 18/18 | 137,147 |
| E6 | HG006 | exome, IDT xGen, NovaSeq 6000 | 18/18 | 22,388 |
| G1 | HG002 | genome, 10×, NovaSeq X | 41/41 against r1, 41/41 against r2 | 4,283,337 |
| G2 | HG001 | genome, 20×, PCR-free, NovaSeq 6000 | 41/41 against r1, 41/41 against r2 | 4,680,788 |
| G3 | HG003 | genome, 20×, PCR library, NovaSeq 6000 | 41/41 against r1, 41/41 against r2 | 4,635,128 |

- **What the rows add to HG002:** six more individuals, two more exome kits, three more
  instruments, two more read lengths (2×150 and 2×126), a PCR genome library, and 10× and 20×
  depths.
- **Instrument read names.** E1–E4, E6, G2 and G3 keep the sequencer's read names, so
  MarkDuplicates' optical-duplicate detection is on, and on the NovaSeq 6000 samples so is
  fastp's poly-G trimming. Reads downloaded from SRA are renamed and switch both off; HG002
  had only exercised them on a small two-lane fixture.
- **sarek against itself.** For the exomes, r1 and r2 agree at every gated boundary. For the
  genomes they differ in one artifact, the recalibrated BAM, whose read-group IDs carry
  `samtools merge`'s clock-seeded suffixes. bmb matched each run from that run's own
  recorded scatter order ([docs/REFERENCE-VARIABILITY.md](docs/REFERENCE-VARIABILITY.md)).
- **One bug found.** HG006 was the first input with optical-duplicate coordinates above
  32,767. Picard keeps them as 16-bit values, so they wrap and change which duplicate is kept;
  bmb had not reproduced that. It does now ([docs/LEARNINGS.md](docs/LEARNINGS.md)). The
  HG002 results were unaffected: its SRA read names keep optical detection off.

The data plan, sources and md5s are in
[docs/strategy/sample-matrix.md](docs/strategy/sample-matrix.md).

**Synthetic edge cases.** Fourteen generated read sets aim at inputs real samples rarely
contain: homopolymer indels, long indels, fragments shorter than the reads, N runs,
duplicates around Picard's pixel distance, chimeras, unmapped mates, contig edges, quality
extremes, read lengths from 1 to 151, pileups of 3,000–8,000×, clustered variants, fully
overlapping mates, and coordinates past 16 bits. Each went through sarek twice and passes
18/18, with 435 to 690 VCF records apiece (2026-11-11). The reads are a function of a table
row, so any failure is a ready reproducer
([docs/strategy/fuzz-goldens.md](docs/strategy/fuzz-goldens.md)).

## Repeatability

Twenty full HG002 30× runs were queued back to back on one build (2026-11-09/10), each gated
41/41 by digest, with internal region checks on (`BMB_DIAG=regions`). The first stopped
when the disk filled. The other nineteen were clean: every artifact identical, no GPU
fallback.

| Runs | Configuration | Pipeline wall time |
|---:|---|---:|
| 13 | default | 3,869–3,948 s (64.5–65.8 min) |
| 1 | default, right after 739 GB of old runs were moved to network storage | 5,639 s |
| 5 | seed extension on the CPU (`BMB_GPU_EXTEND=0`) | 4,909–4,959 s |

The Spark had been up for eleven days when the runs began. So about 65 minutes is what a
machine in ordinary use gives for a diagnostic 41/41 run; the 3,619 s diagnostic figure is
the best post-reboot 41/41 run.

Peak disk at 30× is 288 GB in the run directory, with the gate's intermediates kept
(2026-11-11). Each chunk's uncompressed spill is deleted once that chunk has aligned; before
that change the same run would have peaked near 500 GB.

## How it got here

The 30× genome, FASTQ → VCF, as the work progressed. Every row through 2026-10-27 is 41/41
diagnostic identical; the 2026-12-06/07 default fused rows gate the final VCF
(4,773,797/4,773,797 records identical).

| Date | Wall time | What changed |
|---|---:|---|
| 2026-10-11 | 9,994 s (2 h 47 min) | First whole-genome run, every stage streamed through disk |
| 2026-10-13/14 | 7,135 s | GPU mate rescue; prep overlapped with alignment |
| 2026-10-16 | 6,467 s | Parallel GVCF, NEON Smith-Waterman, mimalloc |
| 2026-10-20 | 5,240 s | Fused GPU seed extension (kernel v3, priority stream), 2.6× faster seed kernel |
| 2026-10-22 | 4,572 s | Alignment pipeline restructured: persistent engines, asynchronous GPU work, faster region merge, compact seeds |
| 2026-10-23 | 4,003 s | Three batches in flight, faster BAM compression; first run after a reboot |
| 2026-10-25 | 3,818 s | BQSR tables built during duplicate marking; fused extension the default |
| 2026-10-27 | 3,619 s (60.3 min) | Mate-rescue kernel 2.2× faster, seed-kernel trims, two-pass seeding (41/41 diagnostic, clean post-reboot) |
| 2026-12-06 | 3,170 s (52 min 50 s) | Default fused VCF-only (`--alignments none`): `ApplyBQSR` streamed on the fly into HaplotypeCaller, publishing no intermediate BAM, CRAM, or FASTQ artifacts (232 MB final VCF + `stages.tsv` on disk, 4,773,797/4,773,797 records identical; fragmented GPU pages) |
| 2026-12-07 | **3,103 s (51 min 43 s)** | Clean zero-fragmentation fused VCF-only (`drop_caches` + `compact_memory`, 100% 2 MiB hugepages, exact `CoordMerger` + conditional HC drain; 232 MB final VCF + `stages.tsv`, 4,773,797/4,773,797 records identical) |

The exome went from 785 s (2026-10-09, separate commands per stage) to 704 s as one process
the same day, then 459/462 s (10-17/18 bake-off), 379 s (10-19), 298 s (10-23, diagnostic
18/18 mean of two runs), and **248 s (4 min 08 s)** in default fused VCF-only mode (2026-12-06,
2.3 MB final VCF + `stages.tsv` on disk, 42,358/42,358 records identical).

## Other platforms

| Platform | 30× FASTQ → VCF | Exome |
|---|---:|---:|
| DGX Spark, CUDA (default fused) | **51 min 43 s (3,103 s)** *(diagnostic 41/41: 1 h 00 min)* | **4 min 08 s (248 s)** *(diagnostic 18/18: 4 min 58 s)* |
| Apple M5 Ultra (36 cores, 80-core GPU, 512 GB), Metal (default fused) | **25 min 34 s (1,534 s)** *(diagnostic 41/41: 26 min 47 s, median of 3; 129 Wh at the wall)* | **2 min 31 s (151 s)** *(diagnostic 41/41: 2 min 44 s)* |
| Apple M5 Ultra, CPU only | 1 h 11 min (4,288 s, diagnostic 41/41, one run; 223 Wh at the wall) | |
| Apple M4 Max (16 cores, 40-core GPU), Metal | 1 h 17 min (4,592 s, diagnostic 41/41) | 5 min 20 s (320 s, diagnostic 41/41) |
| Apple M4 Max, CPU only | 2 h 49 min (10,161 s, diagnostic 41/41) | 11 min 33 s (693 s, diagnostic 41/41) |

Every run on every platform matched the same sarek goldens at its mode's gate — final VCF
(plus 26/26 QC reports where `--reports` ran) in default fused mode, and all 41 or 18
stage-boundary artifacts in `--write-intermediates` diagnostic mode. The M5 Ultra default fused
runs are from 2026-12-08 at `09f3d3e` (single clean run per tier, zero GPU fallbacks: 30× WGS
`1,534.5 s` / `231 MB` final VCF, `168.8 GB` RSS, `4,773,797/4,773,797` VCF records identical,
`78.1 Wh` elapsed-integrated SoC telemetry across 1,461 samples / 1,534.6 s vs `82.9–83.0 Wh`
on the three `8424b87` diagnostic runs under the same elapsed-time integration; full exome `151.4 s` / `2.3 MB` final VCF, `42,358/42,358` VCF records
identical; fused `--reports --wes` on `tier0` 26/26 PASS with `0.002 s` post-stage tail). The
M5 Ultra diagnostic 41/41 median (`1,607 s`, `129 Wh` wall meter vs `4,288 s` / `223 Wh`
CPU-only) is from 2026-12-04 at `8424b87`, with a sealed evidence record in
[community/evidence](community/evidence/2026-12-04-apple-m5-ultra-512g-metal-wgs30-wall.json);
method, per-run numbers, and 24 GiB M4 Pro fused runs (`wgs20` in `345.1 s`, `tier0 --reports`
26/26 PASS) are in [bench/metal.md](bench/metal.md).

Metal is experimental: seed search, mate rescue and seed extension run on the GPU;
PairHMM stays on the CPU, since Metal has no double precision
([bench/metal.md](bench/metal.md)).

## Caveats

- **Memory state moves times by 5–10%.** On a machine that has been up for a while, the
  index and GPU buffers may not get 2 MiB pages; a diagnostic 41/41 30× run then takes
  3,869–4,024 s, still with identical output ([Repeatability](#repeatability)). The best
  diagnostic 41/41 numbers above are from runs right after a boot; the 2026-12-07 default
  fused 30× run (3,103 s) ran with clean 2 MiB hugepages after `drop_caches` +
  `compact_memory` (vs 3,170 s on 2026-12-06 with fragmented GPU pages).
  [REPRODUCE.md](REPRODUCE.md) explains how runs flag this.
- **Single runs in the timeline.** Each row of "How it got here" is one 30× run, an hour
  each; chunk-level and exome measurements are repeated. Differences under ~30 s are not
  claimed.
- **Seven individuals, one reference, one pipeline version.** The gates cover HG002 (exome
  and 30× genome) and the nine datasets above, all on GRCh38 against sarek 3.10.0. All are
  Illumina short reads, and the only genome above 20× is HG002.
- **What is not compared:** `samtools merge`'s side output (`mapped/*.sorted.bam`), whose
  read-group suffixes are random in the reference itself, and FastQC's rendered pages and
  images ([docs/GATES.md](docs/GATES.md)). The timings above are of runs without the QC
  reports. `bmb run --reports` now fuses `samtools stats` and `mosdepth` directly into the
  live MarkDuplicates and BQSR/HaplotypeCaller streams (working even in default `--alignments
  none` with zero BAM/CRAM files): on `tier1` exome (2026-12-06), fused `--reports --wes`
  takes **348.5 s** against **248.2 s** without (`reports` post-stage `0.038 s`, 26/26 QC
  reports identical; previously 373 s vs 278 s with post-run BAM re-reads, and +370 s at 30×).

Per-stage detail: [bench/](bench/). Design notes behind each step of the timeline:
[docs/strategy/](docs/strategy/).

---

## RNA-seq (`nf-core/rnaseq 3.27.0`, `--aligner star_salmon`)

### Mac Studio, two full samples (2026-12-17)

`bmb` and stock nf-core/rnaseq on the same M5 Ultra (36 cores, 512 GB), one sample at a time, with
input files dropped from the cache before each run.

| Sample | nf-core/rnaseq | `bmb`, CPU | `bmb`, GPU (Metal) | Faster (CPU) |
|---|---:|---:|---:|---:|
| GM12878_REP1, 93.1M pairs | 6,184–6,273 s | **170 s** | **160 s** | about 36× |
| NA12716, 20M pairs | 1,921–1,956 s | **36.3 s** | **34.3 s** | about 53× |

Salmon's quantification, all ten merged tables, featureCounts and STAR's junctions are
byte-identical to stock's on both samples. Files that depend on duplicate marking differ by a few
reads, as they do between stock's own runs.

- `bmb` times are medians of three runs. Stock's are one run each with STAR at 12 and 36 cores.
- **The fairest figure is 24×, on NA12716:** stock took 870 s with its reference files ready-made
  and every file on the disk of the Linux VM it runs in. The table's 1,921–1,956 s includes about
  860 s of one-off reference preparation and a slow host file share. GM12878 has no such run yet.
- On a DGX Spark, without a VM, an earlier build was 9–10× faster than stock (below).
- This is the time for one sample. In processor time `bmb` used 3.7× less on GM12878.
- dupRadar, which can be skipped, took 42% of stock's time on GM12878.

[All runs, the file-by-file comparison and the commands](docs/validation/rnaseq-mac-studio.md)

### DGX Spark, earlier build

Single-process `bmb rnaseq` on the same NVIDIA DGX Spark (GB10 GPU, 20 ARM cores, 128 GB unified memory): raw FASTQs → Trim Galore 2.3.0 + raw/post-trim FastQC → STAR 2.7.11b two-pass + `TranscriptomeSAM` (GB10 CUDA wavefront seeding, in-place THP index) → zero-BAM Salmon 2.7.0 VBEM → `tximport` (all 10 merged TSVs) → Picard 3.5.0 MarkDuplicates → single resident BAM + `samtools 1.24` `.bai`/stats/flagstat/idxstats + UCSC `bigWig` + RSeQC 5.0.4 (7 modules) + `dupRadar 1.38.0` + `featureCounts 2.1.1` biotype QC.

The [Spark RNA-seq validation](docs/validation/rnaseq-final-spark.md)
recorded the following results on the rebased implementation before the review fixes.
Reference comparisons use the [RNA golden ledger](reference/RNA-GOLDENS.md).

| Dataset | Page cache | CPU wall | GB10 GPU wall | Peak RSS | Comparison |
|---|---|---:|---:|---|---|
| Tier0, 460,325 pairs | Warm after a warm-up | 10.0 s | 9.7–9.8 s | | |
| Tier0 | Inputs evicted | 12.0 s | 11.8 s | CPU 5.7 GiB, GPU 8.0 GiB | 53/57 files matched the single-thread golden under the gates, with an additional two-sided BAI pass. All 2,088,581 markdup records matched. |
| NA12716, 20 million pairs | Warm after a warm-up | 255.3 s median | 210.4 s median | CPU 61.4 GiB, GPU 64.1 GiB | 41/43 stable files matched the golden. The two differences were the dupRadar fit and featureCounts command line. |
| NA12716 | Inputs evicted | 277.4 s median | 239.1 s median | CPU 61.5 GiB, GPU 64.0–64.1 GiB | 1.16× GPU speedup over CPU in this cache state, compared with 1.21× warm. |
| NA12716 `--spill` | Inputs evicted | | 238.5 s | GPU 43.1 GiB | 63 files byte-identical to the in-memory run, plus the normalized STAR log. |
| TIER0 and NA11832 cohort | Inputs evicted | | 99.0 s | GPU 7.3 GiB | 77/104 matched a single 12-thread stock run, including all ten merged tables. |

The review-fix rerun used one sample per arm on the same Spark. “Evicted” applies
to the FASTQs, reference and STAR index. Warm tier0 runs followed a completed
run on the same inputs. These are validation timings and the workspace tests ran
concurrently.

| Dataset | Cache state | CPU wall / peak RSS | GB10 GPU wall / peak RSS |
|---|---|---:|---:|
| Tier0 | Warm | 10.23 s / 5.6 GiB | 10.04 s / 8.0 GiB |
| Tier0 | Inputs evicted | 12.08 s / 5.7 GiB | 11.95 s / 8.0 GiB |
| NA12716 | Inputs evicted | 291.44 s / 61.5 GiB | 260.93 s / 64.0 GiB |

Against the single-thread tier0 golden, 54 of 58 published counterpart files
matched under the content gates. The two-sided BAI comparison adds one match.
All 2,088,581 markdup records and the non-provenance header matched. The three
remaining file differences are the unseeded saturation plot, the printed
dupRadar coefficients and a trimmed FastQC report. On each bmb markdup
BAM, the seeded RSeQC 5.0.4 replay matched the exact plot script and all 20
TSV rows at seeds 0 and −4294967297. The six inputs were tier0, NA12716_20M,
odd pairs, reverse stranded, trunc75 and NA11832. All six stock 100% endpoints
also matched. [Spark gate results and commands](docs/validation/rnaseq-final-spark.md)

On NA12716, 42 of the 43 reference-stable files matched. The remaining stable
difference is the dupRadar fit. The CPU and GPU runs had 64 byte-identical
files plus the normalized STAR log, including identical BAMs with 53,855,380
records. When compared directly with the 12-thread stock BAM, the record order
and primary alignments can differ, while the non-provenance header matches.

## Single-cell RNA-seq (STARsolo)

The PBMC 1k v3 golden was produced by a STAR **2.7.10b** arm64 source build
using the nf-core/scrnaseq 4.2.0 STAR_ALIGN command and a STAR **2.7.11b** index.
Independent validation matched all ten `Solo.out` files, 126,092 junctions in
`SJ.out.tab`, and the normalized `Log.final.out` on both backends. The GPU
run took 216.6 s at 38.4 GiB and read the index from disk (24.6 s). The CPU
run took 310.8 s at 37.2 GiB with a cached index (1.9 s). Each arm ran once.
These runs were on the DGX Spark.

On a Mac Studio (M5 Ultra, cached inputs, 2026-12-17) the same data took **99.1 s** on the CPU and
**91.7 s** with Metal, against 166 s on the CPU for the previous build. The two builds wrote
identical files.

---

## RNA-seq variant preprocessing and calling

The standalone and end-to-end comparisons use the [RNA variant gates](docs/GATES.md#rna-seq-variant-preprocessing-with-standalone-splitncigarreads)
and the [hand-run STAR/GATK oracle](docs/spec/rnavar.md#4-golden-provenance).
A stock nf-core/rnavar 1.3.0 run remains outstanding.

Standalone SplitNCigarReads on DGX Spark with 20 threads and no explicit
page-cache eviction. Both BAM record streams match GATK in file order, and
both sides of the htsjdk BAI gate pass.

| Dataset | Records | Wall time | Peak RSS |
|---|---:|---:|---:|
| Tier0 | 2,237,688 | 6.73 s | 1.91 GiB |
| NA12716_20M | 64,956,240 | 72.47 s | 34.49 GiB |

Tier0 on DGX Spark (20 threads). These runs were made without explicit page-cache eviction.
The known-sites cache already existed.

| Input | Wall time | Peak RSS | Comparison |
|---|---:|---:|---|
| `--split-bam` | 3.63 s | 1.88 GiB | 1,256,062 recalibrated records and both 2,208-record VCFs match GATK, including BAM tag order. |
| `--bam` | 7.88 s | 1.68 GiB | 1,232,291 split records, 1,217,496 recalibrated records and both 2,200-record VCFs match the interval-aware GATK chain. |
| FASTQ, GPU STAR | 13.54 s | 4.83 GiB | BAM records, recalibration table and both 2,200-record VCFs match the interval-aware one-thread STAR/GATK oracle. The BAM headers carry the documented STAR command-line residual. |
| FASTQ, CPU STAR | 13.52 s | 4.19 GiB | Same comparison as the GPU run. |

NA12716_20M uses the paired ERR188140 20M FASTQs, `star_full`, the GRCh38
primary-assembly FASTA, GENCODE v49 and the same Mills/dbSNP 146 known sites as
the prior review. Both arms use 20 threads and CPU PairHMM. The CPU arm adds
`--no-gpu` to disable CUDA STAR seeding.

For each arm, the timing driver pre-read the STAR index, FASTQs, FASTA, GTF,
and known-sites cache, then measured a new `bmb rnavar` process with
`/usr/bin/time -v`. The test order was GPU, CPU, CPU, GPU, GPU, CPU. The Spark resource lock covered all six runs. The STAR index load time is
reported alongside wall time to make the effect of filesystem caching visible.

| Run | STAR backend | Wall time | Peak RSS | STAR index load |
|---|---|---:|---:|---:|
| 1 | GPU | 351.70 s | 49.81 GiB | 6.09 s |
| 2 | CPU | 398.18 s | 49.44 GiB | 9.89 s |
| 3 | CPU | 379.46 s | 49.27 GiB | 2.16 s |
| 4 | GPU | 333.14 s | 49.58 GiB | 2.34 s |
| 5 | GPU | 323.45 s | 49.91 GiB | 2.33 s |
| 6 | CPU | 375.21 s | 49.16 GiB | 2.33 s |

On a Mac Studio (M5 Ultra, CPU, cached inputs, 2026-12-17) the same run took **194.9 s**, against
232.2 s for the previous build, with identical files.

On the Spark, the GPU STAR median was **333.14 s** against **379.46 s** on CPU STAR
(**1.14×** end to end). The interval-aware split processed 41,283,314 input
records and emitted 51,766,294. All six runs produced byte-identical markdup
and recalibrated BAMs, BAIs and recalibration tables. A follow-up SHA-256
check on the retained files confirmed equality of both compressed VCFs and
both TBI indexes across the six runs. The filtered VCF has 44,070 records and
38,269 PASS. [Per-run VCF and TBI SHA-256 digests](docs/validation/rnavar-na12716-vcf-tbi-sha256.txt)
This full-depth benchmark measures CPU/GPU parity. The GATK comparisons use
the RNA variant tier0 and NA12716_20M chr20 chains and the standalone split goldens.

The CUDA release binary was built with Rust 1.99.1 from a development commit that
predates the last round of review changes. Those later changes have separate parity
results.

---

## Native DeepVariant germline calling (`--caller deepvariant`)

Track 2 ([ADR-0001](docs/adr/0001-two-gate-native-pipelines.md)) pairs a clean-room dual-scale GPU
minimizer aligner (`bmb-dv`, `k=21/w=11` primary + `k=51/w=7` repeat rescue, learned chunk-0 BWA
insert-size model) and local De Bruijn realigner with DeepVariant 1.10.0 Small Model MLP +
Inception-v3 inference on NVIDIA CUDA (FP8-E4M3 CUDA Graph on `sm_89+`, FP16 fallback on
`sm_75..sm_86`) and Apple Silicon Metal 3.1 (FP16 `MPSGraph`). Unlike Track 1 (`--caller gatk`),
this mode does **not** claim record parity with `sarek 3.10.0` or stock DeepVariant; it is gated on
GIAB v4.2.1 biological truth (`rtg-tools 3.12.1 vcfeval`) and bit-identical repeatability across
runs.

### Verified GIAB v4.2.1 `chr1–22` measurements

All runs stream `FASTQ → .vcf.gz + .vcf.gz.tbi` (no BAM written) over the 25 primary contigs
(`chr1–22`, `chrX`, `chrY`, `chrM`) against the 2,580 non-ALT GRCh38 contigs
(`Homo_sapiens_assembly38.fasta`, excluding `*_alt` and `HLA-*` alternative-locus contigs while
retaining primary, unlocalized, unplaced, EBV, and `*_decoy` contigs) using DeepVariant 1.10.0 WGS
weights exported and SHA-256-verified via `scripts/export_dv110_models.py`.

| Sample & depth | Platform & backend | Wall time (E2E, warm index cache) | GIAB v4.2.1 Overall (P / R / **F1**) | SNPs **F1** | Indels **F1** | Total errors (FP + FN) | Repeatability / notes |
|---|---|---:|---|---:|---:|---:|---|
| **HG002 30×** (`SRR14724532`, `711.6M` reads) | 1× Apple Mac Studio M5 Ultra (Metal 3.1 + FP16 `MPSGraph`, `batch=256`) | **4 min 48 s** (`288.4 s`: P1 `150.9 s` + P2 `130.6 s`) | `0.9980 / 0.9940 /` **`0.9960`** (`3,867,052` TP; `@ Q4: 30,922` err) | **`0.9962`** | **`0.9950`** | `31,076` (`7,604` + `23,472`) | `-27.8%` errors vs initial `0.9945` (`43,053`); `chr20` 2× bit-identical; `26,269 img/s` Pass 2 |
| **HG002 30×** (`SRR14724532`, `711.6M` reads) | 1× NVIDIA DGX Spark (CUDA FP8-E4M3 Graph, `batch=256`) | **12 min 54 s** (`774.2 s`: P1 `441.3 s` + P2 `325.7 s`) | `0.9981 / 0.9940 /` **`0.9960`** (`3,867,096` TP; `@ Q4: 30,748` err) | **`0.9962`** | **`0.9950`** | `30,953` (`7,525` + `23,428`) | `-28.0%` errors vs initial `0.9945` (`43,003`); `chr20` 2× bit-identical; `10,360 img/s` Pass 2 |
| **HG001 20×** (NovaSeq PCR-free, `481.5M` reads) | 1× NVIDIA DGX Spark (CUDA FP8-E4M3 Graph, `batch=256`) | **9 min 15 s** (`555.1 s`: P1 `229.9 s` + P2 `318.0 s`) | `0.9955 / 0.9925 /` **`0.9940`** (`0.9941` @ Q4; `3,693,944` TP) | **`0.9947`** | **`0.9891`** | `44,649` (`16,582` + `28,067`) | `-20.9%` errors vs initial `0.9924` (`56,419`); female (XX) sample that `bmb` was not tuned on, though it is in [DeepVariant's training data](#training-overlap) |

- **Matching alignment and candidate counts (CUDA vs. Metal):** On 30× HG002, CUDA FP8 and Metal
  FP16 keep the exact same count of `MQ >= 5` reads (`660,334,858`; `99.07%` mapped, `97.05%` proper
  pairs), generate the exact same count of candidate examples (`8,937,659`, with `3,191,090` hard
  Inception-v3 examples after Small Model triage), and reach **`0.9960`** Overall GIAB F1
  (`0.9962` SNP, `0.9950` Indel), with minor FP8 vs. FP16 quantization differences on individual
  calls (`3,867,096` vs. `3,867,052` TP; `30,953` vs. `31,076` total errors).
- **Same-hardware wall-time comparison (30× HG002, Track 2 DeepVariant vs. Track 1 exact):**
  - **Apple Mac Studio M5 Ultra:** `4 min 48 s` (`288 s`) vs. `25 min 34 s` (`1,534 s`) fused exact
    `bmb germline` (**`5.3×` faster** on the same machine, different caller/index policy).
    The v0.2.0 code (2026-12-17) takes `265–267 s` over four runs, against `286.2 s` for the build just
    before its DeepVariant changes, with a byte-identical VCF. Input files were cached in both cases.
  - **NVIDIA DGX Spark:** `12 min 54 s` (`774 s`) vs. `51 min 43 s` (`3,103 s`) fused exact
    `bmb germline` (**`4.0×` faster**) and vs. `11 h 24 min` (`41,044 s`) `nf-core/sarek 3.10.0`
    (**`53×` faster**, different caller/index policy).
- **Discrete NVIDIA PCIe GPUs (experimental):** On discrete PCIe GPUs without hardware-unified
  pageable host access (`sm_75..sm_121`, including open-kernel-module HMM hosts), `DvAlignSession`
  uploads the `15.83 GiB` `BMBDVIX4` index and `~0.9 GiB` chunk scratch into VRAM once during Pass 1
  and releases them before Pass 2 (`24+ GiB` VRAM required for full GRCh38). Inference selects
  FP8-E4M3 on `sm_89+` (`357.1 MiB / 512 MiB` budget at `batch=256`) and FP16 on `sm_75..sm_86`
  (`506.8 MiB / 512 MiB` at `batch=256`, with automatic batch halving if needed). Verified on GB10
  via forced `BMB_DV_DISCRETE_VRAM=1` (`chr20` VCF byte-identical to unified FP8) and
  `BMB_DV_DISCRETE_VRAM=1 BMB_DV_FP16=1` (`109,282` `chr20` calls, matching Metal FP16).
- **Measured on a physical discrete card (2026-12-12):** HG002 30× on one NVIDIA RTX PRO 6000
  Blackwell Server Edition (cloud VM, 16 Xeon Platinum 8559C cores, SMT off, 256 GiB RAM, warm index).
  Medians of three interleaved runs per row. Every timed run gave the same decompressed VCF. The
  timings come from an earlier development build: since then the 8-thread worker split went from six
  preparation workers and two renderers to seven and one, and the alignment kernels changed.

  | Pinned CPU cores | Total | Alignment | Calling | Mean GPU use |
  |---:|---:|---:|---:|---:|
  | 4 | 2,448.0 s | 1,636.5 s | 773.4 s | 8.5% |
  | 8 | 1,304.4 s | 845.9 s | 428.8 s | 16.4% |
  | 16 | **746.8 s** | 452.6 s | 267.8 s | 27.4% |

  The GPU mostly waited for the CPU, so core count set the speed. Peak sampled VRAM was 17.3 GiB.
  F1 `0.9960` (SNP `0.9962`, non-SNP `0.9950`), from 7,526 false positives and 23,429 misses.
  Before this test the caller chose each cuBLASLt algorithm by timing it at startup, and two runs on
  this card gave different VCFs. It now takes the first plan that runs, in the library's own ranking.
  Between the two builds the GIAB counts were the same, but each had two `PASS` variants the other
  lacked and one shared variant had a different genotype.
- **Measured on an NVIDIA L4 (2026-12-17):** HG002 30× on a Colab VM with one 24 GB L4, 12 virtual
  Xeon cores at 2.2 GHz and 52 GB of RAM, with a ready-made index. One timed run per row.

  | Build | Total | Alignment | Calling | F1 | False positives | Misses |
  |---|---:|---:|---:|---:|---:|---:|
  | Before (`52b95d5`) | 3,107 s | 1,969 s | 1,014 s | `0.9960` | 7,513 | 23,428 |
  | After (`bfafaa1`) | **2,892 s** | 1,785 s | 990 s | `0.9960` | 7,514 | 23,428 |
  | After, with `--dv-pcr-filter` | 2,911 s | 1,791 s | 999 s | `0.9960` | 7,503 | 23,704 |

  The CPU set the speed here too: the GPU was busy for at most 12 of the 48 minutes. Peak sampled VRAM was
  17,330 MiB. A second run of the new build, which also built the index, gave the same decompressed
  VCF. Nine `PASS` variants were unique to the new build and 15 to the old one, and three shared
  ones had a different genotype. The filter run shows why to leave `--dv-pcr-filter` off for
  PCR-free libraries like this one: non-SNP F1 fell from `0.9950` to `0.9948`.
- **Disclosures:**
  - **Warm index cache:** Reported wall times use a prebuilt `15.83 GiB` versioned dual-scale
    minimizer index cache (`BMBDVIX4`, keyed by FASTA SHA-256 under `$XDG_CACHE_HOME/bmb/index/` or
    `~/.cache/bmb/index/`); the first run on a new reference builds and caches it from FASTA.
  - **Contig scope:** The minimizer index covers the 2,580 non-ALT GRCh38 contigs (excluding
    `*_alt` and `HLA-*` alternative-locus contigs); variant calling and output VCF emission cover
    the 25 primary contigs (`chr1–22`, `chrX`, `chrY`, `chrM`).
  - **Output format:** `bmb-dv` writes `.vcf.gz` + `.vcf.gz.tbi` (`##source=bmb-dv`,
    `GT:GQ:DP:AD:VAF:PL`, `PASS`/`RefCall`/`LowQual`/`NoCall`) and does not emit an aligned BAM/CRAM.
  - <a id="training-overlap"></a>**Training overlap:** HG002 and HG001 are both in the DeepVariant
    1.10 WGS training set ([Google's table](https://github.com/google/deepvariant/blob/r1.10/docs/deepvariant-details-training-data.md)
    lists 17 HG002 and 11 HG001 replicates). We have not checked whether these exact FASTQs were
    among them. The F1 scores above are therefore not held-out model accuracy. `bmb`'s own aligner
    and realigner were tuned on HG002 only, so HG001 does test that tuning. Google keeps HG003
    and `chr20–22` out of training, so those are scored separately in the next table. Earlier
    versions of this page called HG001 held-out.

    | Sample, library and depth | In training set | F1 `chr1–22` | F1 `chr20–22` | SNP F1 | Non-SNP F1 |
    |---|---|---:|---:|---:|---:|
    | HG002, PCR-free, 30× | yes | 0.9960 | 0.9958 | 0.9962 | 0.9950 |
    | HG001, PCR-free, 20× | yes | 0.9939 | 0.9936 | 0.9946 | 0.9890 |
    | HG003, PCR-free, 30× | **no** | **0.9958** | 0.9958 | 0.9959 | 0.9953 |
    | HG003, PCR-free, 20× | **no** | 0.9934 | 0.9937 | 0.9941 | 0.9888 |
    | HG003, PCR-plus, 20× | **no** | **0.9838** | 0.9837 | 0.9930 | **0.9245** |
    | HG004, PCR-plus, 20× | yes | 0.9828 | 0.9823 | 0.9925 | 0.9205 |

    One M5 Ultra (Metal), commit `dcb4123`, scored from one run each, 2026-12-11 (HG003 PCR-free: 12-16),
    GIAB v4.2.1, `rtg vcfeval` 3.12.1, all PASS calls. SNP and non-SNP scores are for `chr1–22`. HG003
    reads are Google's `HG003.novaseq.pcr-free.{20x,30x}` and `pcr-plus.20x`. On PCR-free reads,
    HG003 scores within 0.0005 of the trained-on sample at the same depth, and `chr20–22` within
    0.0003 of the full set. The 30× HG003 run took 5 min 4 s and peaked at 73.8 GB.
  - **PCR-amplified libraries:** at 20×, HG003's non-SNP F1 is 0.9888 from a PCR-free library and 0.9245
    from a PCR-plus one. Most of the loss is false one-base indels in homopolymers of eight bases
    or more. HG004, which is in the training set, drops the same way. Google's own DeepVariant
    scores the same on these reads on `chr20` ([comparison](#upstream-comparison)), so the loss
    there comes from the model, not from `bmb`. Use PCR-free libraries with `--caller deepvariant`
    if indels matter.
  - **HG001 depth:** HG001 was evaluated at 20× depth (`32.3%` fewer reads than 30× HG002), where
    sensitivity is naturally lower (`0.9925` vs. `0.9940`).
  - **Wall-meter energy:** An earlier `578 s` DGX Spark `BMBDVIX3` run (`0.9945` F1) drew `25.2 Wh`
    AC wall energy (`157 W` mean, inline PDU, `±1–2 Wh`); wall-meter energy has not yet been
    re-recorded for the `774 s` `BMBDVIX4` `0.9960` F1 run.

```bash
# GIAB v4.2.1 evaluation command (rtg-tools 3.12.1)
java -Xmx16g -jar RTG.jar vcfeval \
  -t grch38.sdf \
  -b HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
  -e HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
  -c <calls.vcf.gz> --output-mode=split -T 16 -o <eval_dir>
```

### <a id="upstream-comparison"></a>Compared with Google's DeepVariant and DeepSomatic 1.10.0

On 2026-12-21 we ran Google's release containers on three datasets where `bmb` makes many indel
errors, plus one tumour-normal pair, and scored both sets of calls with the same script. **Overall F1
matches to within 0.0005 on all four.** The low Nanopore and PCR-plus indel scores are therefore
the model's, not something `bmb` adds. The largest gap is somatic indels, where Google finds three
more of the 133 true indels.

| Test | Caller | F1 all | F1 SNP | F1 indel | TP / FP / FN, all | TP / FP / FN, indel |
|---|---|---:|---:|---:|---:|---:|
| Nanopore R10.4.1, HG003 40×, `chr20` | `bmb` | 0.9764 | 0.9982 | 0.8301 | 78,955 / 1,975 / 1,839 | 8,890 / 1,901 / 1,738 |
| | Google | 0.9764 | 0.9982 | 0.8301 | 78,951 / 1,968 / 1,843 | 8,885 / 1,894 / 1,743 |
| Nanopore R10.4.1, HG002 50×, `chr20` | `bmb` | 0.9805 | 0.9990 | 0.8603 | 81,079 / 1,718 / 1,510 | 9,778 / 1,697 / 1,478 |
| | Google | 0.9805 | 0.9990 | 0.8606 | 81,068 / 1,697 / 1,521 | 9,768 / 1,677 / 1,488 |
| Illumina PCR-plus, HG003 20×, `chr20` | `bmb` | 0.9853 | 0.9949 | 0.9198 | 79,713 / 1,295 / 1,081 | 9,972 / 1,084 / 656 |
| | Google | 0.9853 | 0.9947 | 0.9200 | 79,660 / 1,251 / 1,134 | 9,966 / 1,072 / 662 |
| HCC1395 tumour-normal WGS, `chr1` | `bmb` | 0.9733 | 0.9760 | 0.9071 | 3,433 / 48 / 140 | 122 / 14 / 11 |
| | Google | 0.9738 | 0.9761 | 0.9158 | 3,436 / 48 / 137 | 125 / 15 / 8 |

**What this does not show.** It covers one chromosome per dataset, not `chr1–22`. PacBio HiFi and
tumour-only calling were not compared. The scores match; the call sets are not identical, and we
do not claim they are. HG002 is in the Nanopore model's training data; HG003 is held out. HCC1395
`chr1` is held out, but the cell line is in the DeepSomatic training data.

**Method.**

- **Google:** `google/deepvariant@sha256:962e5a83b1d76aae6990625d47102785f791603f2138aa1fa9aa4fb6a2eecbe6`
  and `google/deepsomatic@sha256:6cd98c41781cdc1a2916d8029bedef70a57b87d41f933bd4cf259c80f291e27b`,
  default settings, on a 32-vCPU cloud machine (AWS m7i.8xlarge), with the GRCh38 no-alt analysis
  set as reference. `--model_type` was `ONT_R104`, `WGS` and, for DeepSomatic, `WGS`.
- **`bmb`:** commit `97c0b9a` on an M5 Ultra (Metal) for Nanopore and HCC1395. The PCR-plus calls
  are the saved 2026-12-11 whole-genome calls that score 0.9838 in the
  [table above](#training-overlap), restricted to `chr20`. They were not rerun on `97c0b9a`.
- **Input:** the Nanopore and HCC1395 BAMs are Google's case-study files, byte-identical for both
  callers. For PCR-plus, Google's caller read Google's BWA alignment of the reads, while `bmb`
  aligned the same reads itself, so that row compares the two pipelines from alignment onward.
- **Scoring:** `rtg vcfeval` 3.12.1, all PASS calls. Truth is GIAB v4.2.1 for HG002 and HG003, and
  SEQC2 v1.2.1 in its high-confidence regions for HCC1395, scored with `--squash-ploidy`. A
  variant counts as a SNP when REF and every ALT are one base long, and as an indel otherwise.
- **Speed is not compared.** Google's containers took 459 s, 383 s, 226 s and 1,642 s in table
  order, but on a CPU-only cloud machine. `bmb` ran on a different computer with a GPU.

```bash
# Google, with <reads>, <model_type> and <region> per row
run_deepvariant --model_type=<model_type> --ref=GRCh38_no_alt.fa --reads=<reads.bam> \
  --regions=<region> --output_vcf=out.vcf.gz --num_shards=32
run_deepsomatic --model_type=WGS --ref=GRCh38_no_alt.fa --reads_tumor=<tumor.bam> \
  --reads_normal=<normal.bam> --regions=chr1 --output_vcf=out.vcf.gz --num_shards=32
```

## Native long-read calling (`bmb longread`)

`bmb longread` runs DeepVariant 1.10.0's PacBio HiFi and Nanopore R10.4.1 models on an aligned BAM,
phasing the reads itself. Results are for GIAB v4.2.1 `chr20` on one M5 Ultra (Metal), scored with
`rtg vcfeval` 3.12.1.

| Reads | F1 all | F1 SNP | F1 indel | Wall time |
|---|---:|---:|---:|---:|
| PacBio HiFi, HG003 (held out) | 0.9987 | 0.9996 | 0.9922 | 57 s |
| PacBio HiFi, HG002 | 0.9991 | 0.9997 | 0.9949 | 59–60 s |
| Nanopore R10.4.1, HG003 40× (held out) | 0.9764 | 0.9982 | 0.8301 | about 95 s |
| Nanopore R10.4.1, HG002 50× | 0.9805 | 0.9990 | 0.8603 | 126–130 s |

PacBio figures are from [PR #66](https://github.com/Baremetal-Bioinformatics/bmb/pull/66) and Nanopore from
[PR #69](https://github.com/Baremetal-Bioinformatics/bmb/pull/69); repeat runs gave identical records.
Google's caller gets the [same Nanopore scores](#upstream-comparison) and has not been run on the PacBio reads.
Other chromosomes and CUDA have not been tested. [Usage and limits](docs/pipelines/longread.md).

## Native somatic calling (`bmb somatic deepsomatic`)

`bmb somatic deepsomatic` runs DeepSomatic 1.10.0's models on aligned Illumina BAMs. Results are for
HCC1395 `chr1` against SEQC2 v1.2.1 truth, on one M5 Ultra (Metal).

| Mode | F1 all | F1 SNV | F1 indel | Source |
|---|---:|---:|---:|---|
| Whole genome, tumour and normal | 0.9733 | 0.9760 | 0.9071 | [comparison above](#upstream-comparison) |
| Whole genome, tumour only, `--pon-filter` | 0.7224 | 0.7479 | 0.3448 | [PR #68](https://github.com/Baremetal-Bioinformatics/bmb/pull/68) |
| Exome, tumour and normal | 0.9589 | 0.9606 | 0.9231 | [PR #63](https://github.com/Baremetal-Bioinformatics/bmb/pull/63) |

The exome row rests on 152 true variants, seven of them indels. For tumour-only whole genome, Google
publishes F1 0.7480 for SNVs and 0.3741 for indels, scored with a different tool (`som.py`); we have
not rerun it. Other chromosomes, other tumours and CUDA have not been tested.
[Usage and limits](docs/pipelines/somatic.md#deepsomatic).
