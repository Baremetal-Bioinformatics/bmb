# Single-cell RNA-seq (`bmb scrnaseq`)

`bmb scrnaseq` reproduces the `STAR_ALIGN` step of nf-core/scrnaseq 4.2.0 for 10x Genomics v3
data: STAR two-pass alignment and STARsolo Gene counting with CellRanger2.2 cell calling, in one
process and without writing a BAM. The reference is STAR 2.7.10b, which nf-core/scrnaseq 4.2.0
aligns with, reading an index built by STAR 2.7.11b.

Status: **exact on one dataset (PBMC 1k v3) on DGX Spark.** "Matches" means all ten STARsolo
counting files are byte-identical to the reference (its gzipped files are decompressed first),
`SJ.out.tab` is byte-identical, and `Log.final.out` is byte-identical apart from timestamps and
the mapping-speed line.

Commands below assume `bmb` is on your `PATH`, for example `target/release/bmb` from
[Getting started](../GETTING-STARTED.md).

## What you need

- **Hardware.** Gated on NVIDIA DGX Spark, with CUDA STAR seeding and with CPU STAR. GPU
  seeding needs a `--features cuda` build; other builds run STAR on the CPU. No other platform has
  been gated for this pipeline yet.
- **Reads.** 10x v3 FASTQs: R1 holds the 16-base cell barcode and 12-base UMI, R2 holds the cDNA.
  For several lanes, give the R2 files and the R1 files in the same lane order.
- **Whitelist.** The 10x Genomics v3 cell-barcode whitelist, plain text or gzip, as the reference
  run used: the one nf-core/scrnaseq 4.2.0 ships for 10x v3 chemistry (Cell Ranger calls it
  `3M-february-2018.txt`).
- **STAR index and GTF.** A STAR 2.7.11b genome index and the GTF it was built from. `bmb
  scrnaseq` passes the GTF straight to STAR and does not filter it, so pass the same filtered GTF
  that nf-core/scrnaseq would use. The gate used GRCh38 with GENCODE v49, the GTF filtered by
  nf-core/scrnaseq 4.2.0, and the index that pipeline built with STAR 2.7.11b.
  The GTF filter and `genomeGenerate` parameters are not published separately yet. Until they
  are, build the index and filtered GTF with nf-core/scrnaseq 4.2.0 itself and reuse them.
- **Memory.** PBMC 1k v3 (66.6 million reads) peaked at 38.4 GiB (GPU) and 37.2 GiB (CPU).
- **Output directory.** `--outdir` must not exist yet.

## Run it

```bash
bmb scrnaseq \
  --cdna /path/to/pbmc_1k_v3_S1_L001_R2_001.fastq.gz /path/to/pbmc_1k_v3_S1_L002_R2_001.fastq.gz \
  --cb-umi /path/to/pbmc_1k_v3_S1_L001_R1_001.fastq.gz /path/to/pbmc_1k_v3_S1_L002_R1_001.fastq.gz \
  --genome-dir /path/to/star_2.7.11b_index \
  --gtf /path/to/genes.filtered.gtf \
  --whitelist /path/to/10x_v3_whitelist.txt.gz \
  --outdir /path/to/solo-out
```

`--cdna` and `--cb-umi` each take all their lanes after one flag, separated by spaces.

Common variants:

| Flag | Effect |
|---|---|
| `--expected-cells N` | Expected cell count for CellRanger2.2 calling (default 1000, as in nf-core's `CellRanger2.2 1000 0.99 10`) |
| `--no-gpu` | CPU STAR seeding in a CUDA build. Output is identical to the GPU path |
| `--threads N` | Worker threads (default: all available) |
| `--batch-size N` | Reads per STAR batch (default 65536 GPU, 16384 CPU) |

## Outputs

`--outdir` takes the place of STARsolo's `Solo.out/`, with STAR's junction table and final log
beside it:

```text
solo-out/
  Barcodes.stats
  Gene/
    Features.stats, Summary.csv, UMIperCellSorted.txt
    raw/matrix.mtx, raw/barcodes.tsv, raw/features.tsv
    filtered/matrix.mtx, filtered/barcodes.tsv, filtered/features.tsv
  SJ.out.tab
  Log.final.out
```

All files are plain text. nf-core/scrnaseq publishes the matrix files gzipped; the content is the
same once decompressed. No aligned BAM is written, and nothing downstream of STARsolo (format
conversions, MultiQC) is produced.

## Check it

- **The gate.** Rules and evidence are in
  [GATES.md: single-cell end-to-end](../GATES.md#single-cell-end-to-end-nf-corescrnaseq-420-starsolo).
  The reference runs, including the STAR 2.7.10b build and replayed command, are in
  [RNA-GOLDENS.md](../../reference/RNA-GOLDENS.md).
- **The counting core.** [SOLO-COUNT.md](../SOLO-COUNT.md) documents the counting algorithm against
  STAR's source, and `bmb solo-count`, which counts from a reference BAM.
- **Your own data.** Run nf-core/scrnaseq 4.2.0 (or its `STAR_ALIGN` command with STAR 2.7.10b) on
  the same inputs, then compare each counting file, decompressing the reference's gzipped files:

```bash
ref=/path/to/reference/Solo.out
ours=/path/to/solo-out
for f in Barcodes.stats Gene/Features.stats Gene/Summary.csv Gene/UMIperCellSorted.txt \
         Gene/raw/{matrix.mtx,barcodes.tsv,features.tsv} \
         Gene/filtered/{matrix.mtx,barcodes.tsv,features.tsv}; do
  if [ -f "$ref/$f.gz" ]; then gzip -dc "$ref/$f.gz" | cmp - "$ours/$f"; else cmp "$ref/$f" "$ours/$f"; fi \
    && echo "PASS $f"
done
```

`bmb bench` and `bmb verify` cover germline only today.

## Limits and known residuals

- **One dataset, one platform.** Gated on PBMC 1k v3 (66.6 million reads, two lanes, GRCh38) on
  DGX Spark. There are no documented residuals on that dataset.
- **One configuration.** 10x v3 only: `CB_UMI_Simple` with a 16-base barcode and 12-base UMI,
  `Gene` features, unique multimappers only, `1MM_multi` barcode correction, `1MM_All` UMI
  collapsing, and CellRanger2.2 cell calling. 10x v2 and v4 chemistries and EmptyDrops_CR are not
  supported yet.
- **The oracle is a replay.** The nf-core alignment task could not obtain an arm64 image for STAR
  2.7.10b. The reference outputs come from a STAR 2.7.10b source build running the nf-core/scrnaseq
  4.2.0 `STAR_ALIGN` command at 12 threads, against the index the pipeline built.
- **Timings are single runs.** No controlled wall-time comparison with stock STAR has been made yet.

## Measured

On one DGX Spark, PBMC 1k v3, one run per arm:

- **216.6 s with GPU seeding** at 38.4 GiB peak. The index was read from disk (24.6 s).
- **310.8 s on CPU** at 37.2 GiB peak, with the index already cached (1.9 s).

Both arms called 1,119 cells and counted 10,473,444 UMIs, identical to the reference. Details:
[RESULTS.md](../../RESULTS.md#single-cell-rna-seq-starsolo). Status of every product:
[STATUS.md](../STATUS.md).
