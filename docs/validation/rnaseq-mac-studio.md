# RNA-seq on a Mac Studio, against stock nf-core/rnaseq

2026-12-17. Two full human samples, run with `bmb rnaseq` and with stock nf-core/rnaseq 3.27.0
on the same Mac Studio (M5 Ultra, 36 cores, 512 GB, macOS 27.2.1). One sample ran at a time.

| Sample | Read pairs | nf-core/rnaseq | `bmb`, CPU | `bmb`, GPU | Faster (CPU) |
|---|---:|---:|---:|---:|---:|
| GM12878_REP1 | 93.1 million | 6,184–6,273 s | 170 s | 160 s | about 36× |
| NA12716_20M | 20 million | 1,921–1,956 s | 36.27 s | 34.25 s | about 53× |

Input files were dropped from the file cache before every run in this table. `bmb` times are the
median of three runs. The two nf-core times are one run each with STAR at 12 cores (the
pipeline's default) and at 36.

## What the comparison includes

- **Stock ran in a virtual machine.** nf-core's tools are Linux containers, so on a Mac they run
  in a Linux VM (Colima, 36 CPUs, 384 GB) and read files through a host share. `bmb` is a native
  Mac program. The host share alone cost stock about 200 s on NA12716 (next section); we have not
  measured it on GM12878, or any other cost of the VM. On a DGX Spark, where the containers run
  natively, an earlier `bmb` build was 9–10× faster on NA12716.
- **It is one sample's turnaround.** With one sample, nf-core kept about 3 of 36 cores busy. A
  lab running many samples at once would use more of them. In processor time, `bmb` used
  5,450 s on GM12878 against stock's 19,900 s (3.7× less), and 1,060 s on NA12716 against
  5,700 s (5.4× less).
- **dupRadar took 42% of stock's time on GM12878.** nf-core can skip it. Other QC
  steps run beside it for the first 6 minutes or so, so without it stock would have taken about
  3,990 s.
- **Reference preparation is included for NA12716.** Stock spent about 860 s there building a
  transcript FASTA and a Salmon index, which it needs to detect strandedness and which a lab
  would build once. The next section has runs without it.
- **Both used a prebuilt STAR index.** Stock skipped BBSplit, StringTie, Qualimap, DESeq2 QC,
  MultiQC and linting, none of which `bmb` runs.
- **`bmb` uses more memory:** 54.4 GiB at peak on GM12878 and 62.4 GiB on NA12716, against
  38 GB for stock's largest single task.

## Stock at its best on this Mac

The fairest figure we have is **24×** on NA12716. These runs gave stock its transcript FASTA and
Salmon index ready-made, then also moved Nextflow and every file onto the VM's own disk, so
nothing crossed the host share. STAR had 12 cores, and no files were cached.

| NA12716_20M, stock nf-core/rnaseq | Wall time | `bmb`, CPU (36.27 s) |
|---|---:|---:|
| As in the table above | 1,921–1,956 s | about 53× |
| Reference files ready-made | 1,072 s | about 30× |
| The same, all files on the VM's disk | 870.4 / 869.9 s | 24× |

The 16 Salmon and featureCounts tables we compared are byte-identical between the last two rows.
We have not repeated this on GM12878.

## All runs

Wall time in seconds, build `6c7225c`, 36 threads.

| Sample | Backend | Files not cached | Files cached | Peak memory |
|---|---|---|---|---:|
| GM12878_REP1 | CPU | 169.5 / 169.8 / 170.6 | 167.8 / 167.9 / 168.0 | 54.4 GiB |
| GM12878_REP1 | GPU (Metal) | 159.0 / 159.7 / 160.1 | 157.4 / 157.7 / 157.8 | 57.8 GiB |
| NA12716_20M | CPU | 35.75 / 36.27 / 36.76 | 34.54 / 34.92 / 35.15 | 62.4 GiB |
| NA12716_20M | GPU (Metal) | 33.63 / 34.25 / 34.59 | 32.53 / 32.56 / 32.81 | 63.9 GiB |

All twelve runs of each sample wrote the same files, CPU and GPU, apart from the times printed in
STAR's log.

## Output

Every file below is byte-identical to both stock runs, on both samples:

- Salmon's `quant.sf`, `quant.genes.sf` and equivalence data, and all ten merged gene and
  transcript tables
- featureCounts' biotype counts
- STAR's splice junctions (`SJ.out.tab`)
- samtools `flagstat` and `idxstats`, and `stats` of the BAM before duplicate marking
- the bigWig files (one for NA12716, three for the stranded GM12878)

The sorted BAMs hold the same records once the duplicate flag is ignored. Which copy of a
duplicated read is kept depends on the order in which STAR's threads finish, so stock's two runs
disagree there too. That one flag accounts for small differences in the files computed from it:

| File | Largest difference, GM12878 | Between stock's own runs |
|---|---|---|
| dupRadar gene table (78,899 genes) | 2 genes, by 1 read | 4 genes, by 1 read |
| dupRadar intercept | 8th significant digit | 8th significant digit |
| RSeQC `bam_stat` | 2 reads | 4 reads |
| RSeQC junction counts (267,802 junctions) | 2 counts, by 1 | 4 counts, by 1 |
| RSeQC read distribution | 4 tags | 5 tags |

Three more files differ for other reasons. RSeQC's saturation curve draws unseeded random samples,
so only its 100% point can match, and it does. RSeQC's inner-distance list names a few
different reads with the same distances. FastQC's duplication percentages on trimmed reads differ in
the last 2–3 of 17 digits.

`bmb` does not write FastQC's HTML pages, the PDF plots, STAR's `Log.out` and `Log.progress.out`,
or Nextflow's `pipeline_info`. The build timed here also lacked Salmon's `meta_info.json`,
`cmd_info.json`, `flenDist.txt` and log, the two SummarizedExperiment `.rds` files, and FastQC's
zip files. They were added later, and take about 1 s. On both samples the R objects and
`cmd_info.json` are identical to stock's, and `meta_info.json` and the log are identical apart from
run times and memory. In `flenDist.txt`, 12 of 1,001 probabilities differ, by at most 2 parts in
10¹⁵.

MultiQC 1.35, with nf-core's settings, builds its FastQC sections from those zip files. On both
samples all of the FastQC data in its report is identical to stock's, apart from the duplication
percentages of trimmed reads described above.

## Other pipelines that share this code

The same build was compared with `main` on the same Mac. Each pair of builds wrote identical files.

| Run | Before | After |
|---|---:|---:|
| `bmb scrnaseq`, PBMC 1k v3, CPU | 166 s | 99 s (GPU: 92 s) |
| `bmb rnavar`, NA12716_20M, CPU | 232 s | 195 s |
| `bmb germline`, HG002 exome, Metal | 161 s | 157 s |
| `bmb germline`, HG002 30× genome, Metal | 1,744 s | 1,671 s |

The first two are two cached runs of each build, and the germline rows are one run each with every
intermediate file written. All germline runs matched 41 of 41 reference artifacts. Peak memory on
the 30× genome was higher after the change, 183 GB against 151 GB.

## Not tested

The CUDA path was not run on this build, because no CUDA machine was available.

## Commands

```bash
# bmb (add --no-gpu for the CPU runs)
bmb rnaseq --sample GM12878_REP1 --r1 R1.fastq.gz --r2 R2.fastq.gz --strandedness reverse \
  --genome-dir star_index --fasta GRCh38.primary_assembly.genome.fa \
  --gtf gencode.v49.primary_assembly.annotation.gtf --outdir out --threads 36

# stock
nextflow run nf-core/rnaseq -r 3.27.0 -profile docker,arm64 --input samplesheet.csv \
  --outdir results --star_index star_index --fasta GRCh38.primary_assembly.genome.fa \
  --gtf gencode.v49.primary_assembly.annotation.gtf --aligner star_salmon --gencode \
  --skip_bbsplit --skip_stringtie --skip_qualimap --skip_deseq2_qc --skip_multiqc --skip_linting

# compare
python3 -I scripts/rnaseq_val_compare.py results out
```

NA12716 ran with `--strandedness auto`, and both programs called it unstranded. Nextflow was
26.04.6, with process limits of 36 CPUs and 360 GB.
