# Status

What bmb reproduces today, how far each piece has been gated, and what it does not do.
Measurements behind these rows are in [RESULTS.md](../RESULTS.md).

## Pipelines

| Pipeline | Status |
|---|---|
| sarek germline, single sample (VCF, GVCF, CRAM or BAM output) | **Exact** on all test tiers up to a 30× genome, and on eleven datasets from seven individuals |
| Native germline DeepVariant (`bmb germline --caller deepvariant`, Track 2 [ADR-0001](adr/0001-two-gate-native-pipelines.md)) | **Systems-gated; science gate open** (non-exact): clean-room dual-scale (`k=21/51`) GPU minimizer aligner + local De Bruijn realigner + DeepVariant 1.10.0 Small Model MLP + Inception-v3 on CUDA (FP8-E4M3 Graph on `sm_89+`, FP16 fallback on `sm_75..sm_86`, discrete `24+ GiB` VRAM staging) and Metal 3.1 (FP16 `MPSGraph`). 30× HG002 in **4 min 48 s** on M5 Ultra / **12 min 54 s** on DGX Spark — **F1 0.9960** GIAB v4.2.1 `chr1–22` (SNPs `0.9962`, Indels `0.9950`, `-28%` errors vs initial `0.9945`; `chr20` 2× bit-identical on CUDA & Metal, discrete == unified FP8); 20× HG001, which `bmb` was not tuned on, in **9 min 15 s** (**F1 0.9940** / `0.9941` @ Q4, `-21%` errors). HG001 and HG002 are both in [DeepVariant's training data](../RESULTS.md#training-overlap), so neither score is held-out model accuracy; HG003, which is outside it, scores **0.9958** at 30× PCR-free, but **0.9838** at 20× from a PCR-plus library (SNPs `0.9930`, non-SNPs `0.9245`); on `chr20` of that library Google's own DeepVariant [scores the same](../RESULTS.md#upstream-comparison). Outputs `.vcf.gz` + `.tbi` (`##source=bmb-dv`, primary contigs); requires DeepVariant 1.10.0 WGS weights exported via `scripts/export_dv110_models.py` |
| Native long-read germline (`bmb longread`: DeepVariant 1.10.0 PacBio HiFi and Nanopore R10.4.1 models, BAM input, Track 2) | **Experimental**: tested on GIAB HG002 and HG003 `chr20` only, on Metal only. Held-out HG003 scores F1 **0.9987** (PacBio) and **0.9764** (Nanopore, indels `0.8301`). Nanopore scores [match Google's DeepVariant](../RESULTS.md#upstream-comparison); PacBio has not been compared. See [limits](pipelines/longread.md#limits) |
| Native somatic (`bmb somatic deepsomatic`: DeepSomatic 1.10.0 Illumina models, BAM input, Track 2) | **Experimental**: tested on HCC1395 `chr1` only, on Metal only. Whole-genome tumour-normal F1 **0.9733**, against **0.9738** for [Google's DeepSomatic](../RESULTS.md#upstream-comparison) on the same BAMs. Tumour-only whole genome scores `0.7224` with a panel-of-normals filter. See [limits](pipelines/somatic.md#deepsomatic) |
| sarek `--joint_germline` (GenotypeGVCFs) | **Exact**, exome |
| Multi-lane input with optical duplicates | **Exact** |
| sarek's default QC reports (`bmb run --reports`): fastp, FastQC data, samtools stats, mosdepth, bcftools, vcftools | **Exact** but for FastQC's rendered pages; `samtools stats` and `mosdepth` fuse directly into live MarkDuplicates and BQSR/HC streams across `none`, `bam`, and `cram` alignment modes (Spark tier gates verified on `none` and `bam` modes; CRAM report parity verified in CRAM-decode unit/pipeline tests, with full-tier Spark CRAM report gating open per [GATES.md](GATES.md)) |
| sarek tumour-normal (`bmb somatic chain`, individual tools; experimental `bmb run --samplesheet`) | BAM chain **exact** on two pairs (16 comparisons each); default `somatic chain` fuses intermediates in memory with bounded RNG permits and zero `work/` disk round-trips (`--keep-intermediates` restores the file-backed path). FASTQ to filtered VCF: gated on one pair and one run (HCC1395), where both samples are identical to sarek at every preprocessing boundary and the 16 chain comparisons pass. The tumour is aligned with BWA's mismatch penalty 3, as sarek does. `--samplesheet` pair mode skips `md.bam` unless `--write-intermediates` is set. With the default archive order the orientation-priors table can differ from sarek's in its last digits; the filtered VCF does not. Serial normal then tumour preprocessing; BAM output; no pair resume. See [design and limitations](spec/somatic-run-design.md). |
| nf-core/rnaseq (`bmb rnaseq`: Trim Galore 2.3.0, STAR 2.7.11b GPU/CPU, zero-BAM Salmon 2.7.0, tximport, Picard 3.5.0 MarkDuplicates, bigWig, RSeQC, dupRadar, featureCounts) | Gated with documented residuals ([GATES.md](GATES.md)) on DGX Spark and Apple Silicon. On an M5 Ultra, GM12878 (93M pairs) takes 170 s CPU / 160 s Metal and NA12716_20M 36.3 s / 34.3 s, with quantification, merged tables, featureCounts and junctions byte-identical to stock on both ([rnaseq-mac-studio.md](validation/rnaseq-mac-studio.md)). On DGX Spark, an earlier build matches 42/43 reference-stable files on NA12716_20M and measured 210.4 s GPU / 255.3 s CPU vs 43–45 min reference ([RESULTS.md](../RESULTS.md)); the CUDA path has not been rerun on the current build; `--spill` mode matches in-memory across 63 output files |
| nf-core/scrnaseq (`bmb scrnaseq`: STAR 2.7.11b alignment core + STARsolo counting) | **Exact** on PBMC 1k v3 against the standalone STAR 2.7.10b arm64 oracle (10/10 counting files, 126,092 junctions, normalized STAR log; DGX Spark 216.6 s GPU / 310.8 s CPU; M5 Ultra 91.7 s GPU / 99.1 s CPU) |
| RNA variant calling (`bmb split-n-cigar`, `bmb rnavar`) | **Exact** GATK 4.6.2.0 `SplitNCigarReads` (64.96M records, both BAI sides); `bmb rnavar` matches GATK BAM/recal/VCF records on tier0 (2,200 VCF records) and the NA12716 chr20 slice (documented STAR `@CO` command-line header residual), and matches CPU vs GPU across full GRCh38 NA12716_20M (DGX Spark 333.1 s GPU / 379.5 s CPU medians; M5 Ultra 194.9 s CPU; [RESULTS.md](../RESULTS.md)) |

## Platforms

| Platform | Status |
|---|---|
| NVIDIA DGX Spark (GB10, CUDA) | **Primary platform**; the headline numbers |
| NVIDIA discrete PCIe GPUs (CUDA, `sm_75..sm_121`) | Experimental (Track 2 `--caller deepvariant`): automatic Pass-1 VRAM staging (`24+ GiB` VRAM for GRCh38 `BMBDVIX4`), FP8 on `sm_89+` / FP16 fallback on `sm_75..sm_86`; validated via forced discrete/FP16 modes on GB10 (byte-identical FP8 vs unified), and measured on one physical RTX PRO 6000 Blackwell (HG002 30×, 746.8 s with 16 CPU cores, F1 `0.9960`, on an earlier development build) and one L4 (HG002 30×, 2,892 s with 12 virtual CPU cores, F1 `0.9960`, 16.9 GiB peak VRAM). Track 1 exact runs on portable CPU |
| Apple Silicon (Metal) | Experimental: exact germline (`4,773,797` VCF records in 25 min 34 s fused default / 231 MB output and 2 min 31 s fused exome on an M5 Ultra; 41/41 sealed diagnostic median 26 min 47 s, 129 Wh wall meter; 1 h 17 min 41/41 on an M4 Max); native `--caller deepvariant` in **4 min 48 s** (30× HG002, F1 `0.9960`, SNP `0.9962`, Indel `0.9950`) on M5 Ultra; on a 24 GB M4 Pro, 345 s fused `wgs20` (41/41 diagnostic exact, no end-to-end Metal gain over CPU on diagnostic `wgs20`), and fused `--reports --wes` passes 26/26 on M5 Ultra and M4 Pro ([bench/metal.md](../bench/metal.md)) |
| AMD GPUs (HIP/ROCm, RDNA) | Experimental: exact (41/41, exome) on a Radeon 890M iGPU; 1.08× over the CPU-only build at the medians of three runs per arm ([HIP.md](HIP.md)) |
| x86-64, CPU only | Exact at 30× (4 h 46 min, [research/x86-lane-r1](research/x86-lane-r1/)); no GPU path |

## Which sarek

The match is to sarek 3.10.0 as run on arm64, and to sarek on x86 with GATK's Java PairHMM
and Smith-Waterman and HotSpot's libm intrinsics turned off; those two agree record for
record. sarek's default x86 configuration (Intel GKL) calls about 2% of 30× records
differently from both ([REFERENCE-VARIABILITY.md](REFERENCE-VARIABILITY.md)). The reference
bundle is iGenomes `GATK.GRCh38`.

## Not supported

Tumour-normal resume and CRAM input to the somatic chain; Mutect2 modes other than one
tumour with one matched normal; references other than GRCh38 (the iGenomes GATK bundle);
ALT-aware alignment; other versions of the tools above. Design notes, including what could
come next, are in [strategy/](strategy/).

## Equivalence, not accuracy

Matching sarek says nothing about which caller is closer to the truth. Where another
pipeline disagrees with bmb, it disagrees with sarek too: that is a difference from the
reference, not evidence of an error in either. bmb is research software and is not
clinically validated; how much revalidation a migration needs is your laboratory's
decision.
