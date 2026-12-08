# Scope: an exact BWA 0.7.17 + GATK 4.0.12.0 port (UK Biobank deCODE profile)

Sources: `port-gatk-4.0.12-diff.md` (GATK, Picard, htsjdk and GKL internals) and
`port-ukb-pipeline-and-goldens.md` (pipeline steps, BWA, goldens), both 2026-10-17.

## Why BWA 0.7.17 + GATK 4.0.12.0

A 2026-10-17 production-version survey found no validated-production lock-in on our current
GATK 4.6.2.0 / BWA 0.7.19 target, and most large locked-in cohorts run closed DRAGEN 3.x
(chiefly 3.7.8 at UKB, All of Us, Genomics England, and PRECISE), which cannot be ported
bit-exactly without source. Among open-source GATK pipelines, observed pins clustered on:

- **BWA 0.7.17 + GATK 4.0.12.0 (+ Picard 2.18–2.20, samtools 1.9):** the UK Biobank 500k WGS
  GATK release (deCODE and Sanger centres — the largest open-source WGS run on record; BWA
  0.7.17 also appears in FDA-approved F1LCDx and UW CPD). Chosen first because it stays on the
  GATK 4 codebase (an auditable diff from 4.6.2.0), with the caveat that UKB is a research
  cohort pin (single-sample gVCF boundary; joint calling used GraphTyper), not a clinical
  validation.
- **BWA 0.7.15 + GATK 3.x (+ Picard 2.4.1, samtools 1.3.1):** the FE/CCDG/TOPMed standard and
  the clinical GATK pins that publish versions (e.g. GATK 3.5/3.6/3.8), deferred until a buyer
  names a minor version because GATK 3 is a separate codebase.

Survey confidence is low-to-moderate (~15 pipelines publish exact versions; most clinical labs
publish none), so confirm a buyer's validated version before committing to the port.

## What would be ported

The UK Biobank 500k WGS deCODE profile (247,522 samples). The single-sample gVCF is the
GATK boundary; cohort calling is GraphTyper, not GATK.

1. `bwa mem` 0.7.17, `-K 100000000 -Y`, alt-aware against GRCh38 + alts + decoys + HLA
   (no bwa-postalt).
2. samblaster 0.1.24 `-a --addMateTags`, which adds mate tags only (no duplicate marking).
3. samtools 1.9 sort.
4. Picard MarkDuplicates 2.20.3 in queryname mode, per read group.
5. GATK 4.0.12.0 BaseRecalibrator and ApplyBQSR, with FE 4-bin quality binning
   (SQQ 10/20/30) on the BAM fed to HaplotypeCaller.
6. GATK 4.0.12.0 `HaplotypeCaller -ERC GVCF`, scattered by chromosome.

The Sanger profile is blocked: its scatter interval list is not public, and output depends on
the scatter boundaries.

## Two findings that change the decision

1. **4.0.12.0's HaplotypeCaller has latent non-determinism by construction.** `SeqVertex`
   hashes by `System.identityHashCode`, and graph code iterates HashSets of vertices; GATK fixed
   this in 4.1.4.0 (#6195). A follow-up `wgs30s` probe (see [KNOWLEDGE.md](../KNOWLEDGE.md))
   measured 0 symmetric-difference lines between `r1` and `r2` across 140.3M `-ERC GVCF` records
   in both Java and GKL AVX2 modes on one HG002 slice and one AVX2 host/JVM (while Java vs GKL
   differed at ~900 records, ~0.0006%). Because `scripts/cloud/gatk4012_determinism.sh` compares
   per-chromosome sets of headerless records, that establishes headerless record-set equality
   only (not record order, multiplicities, or full headers) on one slice/host/JVM (AVX-512
   unverified) — evidence rather than proof. Every future 4.0.12.0 golden (and full 30× /
   AVX-512 runs) must still be run twice (`r1`/`r2`) before trusting it; if a wider dataset or
   host shows non-trivial drift, the target should move to 4.1.4.0 or later.
2. **Production UKB gVCFs were almost certainly computed in GKL mode on x86** (AVX PairHMM in
   float with a double fallback, FTZ, M and X columns summed separately). A Java-mode port
   matches a run nobody shipped. Matching what labs actually hold means porting GKL 0.8.6's
   PairHMM too. That looks feasible by construction, but it is a second numeric model to
   maintain, and GKL 0.8.6 and 0.8.11 already differ from each other (a hard-coded LN10).

Most of the HaplotypeCaller we ported was rewritten after 4.0.12.0, so the delta is a large
partial re-port rather than a patch:
- haplotype path finding;
- likelihood capping;
- which reads feed PL, AD and annotations;
- window padding;
- left-align and realign;
- overlapping-pair handling;
- the old exact AF calculator, which also drives isActive (about 1,500 lines deleted by 4.6.2.0);
- ExcessHet's old mid-p value;
- rank sums over deletions;
- NON_REF GT and PL rules;
- `qualToErrorProbLog10` arithmetic.

These carry over:
- the gVCF annotation set, GQ bands, PCR indel model, downsampling and its RNG seed;
- kmer sizes, read filters, Smith-Waterman parameters and the Java PairHMM;
- the BQSR covariates, quantizer and report format;
- the SQQ binning in ApplyBQSR;
- MarkDuplicates' duplicate-flagging logic.

## Effort

Engineer-days are for a person working without our agent workflow; see the calibration note
below.

| Component | Low | High | Notes |
|---|---:|---:|---|
| HaplotypeCaller deltas (Java mode), incl. the old exact AF calculator | 45 | 95 | Most of the cost; some spots may be unmatchable (finding 1) |
| BQSR deltas: empirical-quality posterior, known-site masking | 4 | 8 | |
| GenotypeGVCFs / GVCF writer deltas | 4 | 8 | Only if per-sample GenotypeGVCFs is in scope |
| htsjdk 2.18 output formatting (VCF encoder, headers) | 3 | 8 | |
| Picard MarkDuplicates, queryname input (2.18/2.20 semantics) | 6 | 17 | Our port takes coordinate-sorted input only |
| BWA 0.7.17 mode (MQ tag, `@HD`, `@PG`) | 1 | 1 | Engine unchanged |
| Alt-aware alignment (`.alt` loading, `AH:*` headers, gating) | 4 | 10 | Logic mostly present in nomics-align, disabled |
| samblaster mate tags (possible duplicate MC tags), samtools 1.9 sort and merge order, raw FASTQ entry, CRAM gated on records | 8 | 20 | |
| **Java-mode subtotal** | **75** | **167** | |
| GKL 0.8.6 PairHMM (float/double fallback, FTZ, column order) | 16 | 33 | Needed to match x86 production output |
| Goldens: x86 drivers, r1/r2 pairs on wgs30s then 30×, a GKL re-run, arm64 cross-check | 5.5 | 12 | Plus about $65–100 of cloud compute |
| **Total (Java mode + GKL + goldens)** | **~97** | **~212** | Roughly 5–10 engineer-months |

Calibration: the existing exact sarek germline port (fastp through HaplotypeCaller, GVCF and
joint calling) took about nine calendar days with this repo's agent workflow (worker pool,
oracle dumps, gates). These tables are written in conventional engineer-days, so treat them
as an upper bound on calendar time with the same workflow. The relative sizes are the
reliable part: HaplotypeCaller dominates, and GKL is a meaningful add-on.

## Recommendation

Do not start the port yet. In order:

1. **Keep the `r1`/`r2` determinism gate on every future 4.0.12.0 golden.** The initial HG002
   `wgs30s` probe is done (0 headerless record-set diffs in both Java and GKL AVX2 modes on one
   AVX2 host/JVM; AVX-512 unverified, and record order/multiplicities/headers were not checked by
   that script; see [KNOWLEDGE.md](../KNOWLEDGE.md)). Because #6195 remains unfixed in 4.0.12.0,
   every future 4.0.12.0 golden (including 30× and AVX-512 if targeted) must still be run twice
   (`r1`/`r2`) before trusting it; if a target dataset shows non-trivial drift, retarget to
   4.1.4.0+ before spending port effort.
2. **Ask labs which version they validated** (the cheapest way to raise
   confidence). A named buyer version beats UK Biobank as a proxy, because UKB is a research
   pin.
3. **If the answer is still 4.0.x or 4.1.x, port HaplotypeCaller's deltas first,** gated on
   the gVCF from a golden recal.bam. HC is the long pole and the riskiest piece. BQSR,
   MarkDuplicates and BWA are comparatively cheap and can follow.
