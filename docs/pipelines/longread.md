# Long-read germline (`bmb longread`)

`bmb longread` calls germline variants from an aligned PacBio HiFi or Nanopore R10.4.1 BAM, using
Google's DeepVariant 1.10.0 models on the GPU. It is a Track 2 caller
([ADR-0001](../adr/0001-two-gate-native-pipelines.md)): it is scored against truth sets and does not
claim to produce the same records as Google's DeepVariant.

Status: **experimental.** Tested on GIAB HG002 and HG003, `chr20` only, on Apple Silicon.

Commands below assume `bmb` is on your `PATH`, for example `target/release/bmb` from
[Getting started](../GETTING-STARTED.md).

## What you need

- **A GPU build** of `bmb`. Results so far are from an M5 Ultra with `--features metal`.
- **An aligned BAM**, coordinate-sorted, with a `.bai` index beside it. `bmb` does not align long reads.
- **The reference FASTA** the BAM was aligned to, with its `.fai`.
- **The model for your data**, exported once from Google's release:

```bash
# PacBio HiFi
uv run --python 3.12 --with tensorflow --with h5py --with numpy \
  python3 scripts/export_dv110_models.py --model-type pacbio --download \
  --outdir ~/.cache/bmb/models/dv110_pacbio

# Nanopore R10.4.1
uv run --python 3.12 --with tensorflow --with h5py --with numpy \
  python3 scripts/export_dv110_models.py --model-type ont --download \
  --outdir ~/.cache/bmb/models/dv110_ont
```

## Run it

```bash
bmb longread --preset pacbio \
  --bam /path/to/sample.bam --reference /path/to/GRCh38.fasta \
  --output /path/to/sample.vcf.gz --emit-gvcf /path/to/sample.g.vcf.gz
```

Use `--preset ont` for Nanopore. Other options:

| Option | Effect |
|---|---|
| `--targets` | Call only inside a BED file |
| `--model-dir` | Read the model from another folder |
| `--sample` | Set the sample name instead of taking it from the BAM |
| `--only-pass` | Write only `PASS` records |
| `--use-bam-hp` | Use the BAM's `HP` tags instead of phasing the reads itself. Leave this off for untagged BAMs: indel accuracy drops |

Output is a VCF, with a `.tbi` index when the name ends in `.vcf.gz`.

## Accuracy

F1 on GIAB v4.2.1 `chr20`. HG003 is the fair test, because Google keeps it out of training.

| Reads | All | SNP | Indel |
|---|---:|---:|---:|
| PacBio HiFi, HG003 | 0.9987 | 0.9996 | 0.9922 |
| Nanopore R10.4.1, HG003 40× | 0.9764 | 0.9982 | **0.8301** |

**Do not rely on Nanopore indels without checking them.** About one in six reported indels is wrong,
and about one in six real ones is missed. Google's own DeepVariant scores the same on this BAM.
[RESULTS.md](../../RESULTS.md#upstream-comparison) has the comparison and the HG002 scores.

## Limits

- Only `chr20` of two samples has been scored, and the CUDA path has not been run.
- PacBio calls have not been compared with Google's DeepVariant.
- Google's cap on reads per region (600 for PacBio, 1,500 for Nanopore) is not applied, so very deep
  regions may be called differently.
- Indels longer than 500 bases are not called, and a site keeps at most eight alternate alleles.
