# Status

What nomics reproduces today, how far each piece has been gated, and what it does not do.
Measurements behind these rows are in [RESULTS.md](../RESULTS.md).

## Pipelines

| Pipeline | Status |
|---|---|
| sarek germline, single sample (VCF, GVCF, CRAM or BAM output) | **Exact** on all test tiers up to a 30× genome, and on eleven datasets from seven individuals |
| sarek `--joint_germline` (GenotypeGVCFs) | **Exact**, exome |
| Multi-lane input with optical duplicates | **Exact** |
| sarek's default QC reports (`nomics run --reports`): fastp, FastQC data, samtools stats, mosdepth, bcftools, vcftools | **Exact** but for FastQC's rendered pages; BAM output only, not yet tuned for speed |
| sarek tumour-normal (`nomics somatic chain`, individual tools; experimental `nomics run --samplesheet`) | BAM chain **exact** on two pairs (16 comparisons each). FASTQ to filtered VCF: gated on one pair and one run (HCC1395), where both samples are identical to sarek at every preprocessing boundary and the 16 chain comparisons pass. The tumour is aligned with BWA's mismatch penalty 3, as sarek does. With the default archive order the orientation-priors table can differ from sarek's in its last digits; the filtered VCF does not. Serial normal then tumour preprocessing; BAM output; no pair resume. See [design and limitations](spec/somatic-run-design.md). |
| nf-core/rnaseq: Salmon, featureCounts | Experimental: exact on test samples, not yet faster than the reference |
| nf-core/scrnaseq: STARsolo counting | Experimental: exact counting from an oracle BAM; no aligner yet |

## Platforms

| Platform | Status |
|---|---|
| NVIDIA DGX Spark (GB10, CUDA) | **Primary platform**; the headline numbers |
| Apple Silicon (Metal) | Experimental: exact (41/41 at 30×), 26 min 47 s on an M5 Ultra (sealed evidence), 1 h 17 min on an M4 Max; on a 24 GB M4 Pro, exact but no end-to-end gain over CPU ([bench/metal.md](../bench/metal.md)) |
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
pipeline disagrees with nomics, it disagrees with sarek too: that is a difference from the
reference, not evidence of an error in either. nomics is research software and is not
clinically validated; how much revalidation a migration needs is your laboratory's
decision.
