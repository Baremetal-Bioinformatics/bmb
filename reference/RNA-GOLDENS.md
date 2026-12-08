# RNA-seq golden provenance

The bulk goldens were produced on DGX Spark by nf-core/rnaseq 3.27.0
(`a1fcdddd3b`), Nextflow 26.04.6, Docker, `-profile arm64`,
`--aligner star_salmon`, GENCODE mode and BBSplit skipped. The paths below
are relative to the Spark user's home directory. The original samplesheets,
configurations, traces and task commands remain with the runs.

| Golden results | Inputs | Producer settings and artifacts |
|---|---|---|
| `omics/runs/rnaseq-tier0/{t1,r1,r2}/results` | TIER0, 460,325 ERR188140 Geuvadis pairs selected using `chr20_22.qnames`, from `omics/data/rnaseq_tier0/tier0_{1,2}.fastq.gz`. Reference files are `$RNASEQ_DATA/reference/chr20_22.{fa,gtf}` and `$RNASEQ_DATA/index/star_chr20_22` built with STAR 2.7.11b | `tier0.csv`, `rnaseq-params.config` and `spark.config` in the parent directory. `t1.config` sets STAR_ALIGN and STRINGTIE_STRINGTIE to one CPU. `r1` and `r2` use 12 STAR threads. Use `t1` for order- and primary-alignment-dependent outputs. |
| `omics/runs/expr-decision/rnaseq-{r1,r2}/results` | NA12716_20M, 20 million ERR188140 pairs from `$RNASEQ_DATA/samples/ERR188140_20M`. The reference is GRCh38 primary assembly with the GENCODE v49 primary assembly GTF. The index at `$RNASEQ_DATA/index/star_full` was built with STAR 2.7.11b and `sjdbOverhang=100` | `omics/runs/expr-decision/rnaseq.csv` specifies the samples. Both runs use 12 STAR threads. `rnaseq.diff.txt` records which outputs are stable across the pair. |
| `omics/runs/rnaseq-cohort-tier0/r1/results` | TIER0 and NA11832, the first 500,000 ERR188217 pairs from `omics/data/rnaseq_tier0/err188217_500k_{1,2}.fastq.gz`. Both samples use the tier0 FASTA, GTF and index. | `samplesheet.csv` in the parent directory. One reference run at 12 STAR threads. |
| `omics/val-rnaseq/perturb/rnaseq/<case>/{t1a,t1b,d1}/results` | Same subset reference and index as tier0. `same` repeats TIER0, `odd` keeps odd-numbered TIER0 pairs, `rev` requests reverse strandedness, `trunc75` is a TIER0 repeat with identical decoded FASTQs, and `na11832` uses the 500,000 ERR188217 pairs. | `t1a/t1b` use one STAR and StringTie thread and `d1` uses default threads. Input paths and strand are in `cases.tsv`. Maker and gate scripts are in `scripts/rnaseq_perturb_cases.sh` and `scripts/rnaseq_perturb_gate.sh` (see [Spark RNA-seq validation](../docs/validation/rnaseq-final-spark.md)). |
| `omics/runs/expr-decision/solo/{s1,s2}` | 10x PBMC 1k v3, 66,601,887 reads in lanes L001 and L002, R2 cDNA and R1 barcode/UMI. The run uses the 10x v3 whitelist, filtered GENCODE v49 GTF and GRCh38 index from `scrna-r1/work/87/6bfe810075d9ed06ce82b752d77bb7/star` | Standalone **STAR 2.7.10b**, `local/star:2.7.10b-arm64` (image ID `sha256:bdca9f62f859e031d941287dbe6f4bd41f231ad206dd03be420f5a7e60cdedf0`), built from the release tag with `CXXFLAGS_SIMD=""`. The index producer was STAR 2.7.11b. `command.sh` in each run replays the nf-core/scrnaseq 4.2.0 STAR_ALIGN command at 12 threads with `CB_UMI_Simple`, UMI length 12 and `CellRanger2.2 1000 0.99 10`. The nf-core alignment task failed to obtain an arm64 image for STAR 2.7.10b. |

The full-depth ERR188140 completion run has no stock golden. The committed
`crates/nomics/tests/fixtures/rnaseq-spill` data is a synthetic internal fixture
for comparing execution modes.

## Bulk stage images

These tags were recovered from the three bulk golden runs' Nextflow task
launchers. Prefix each tag with `community.wave.seqera.io/library/`. The
perturbation maker reuses the same pipeline revision and profile.

| Producer | Image |
|---|---|
| Raw FastQC 0.12.1 | `fastqc:0.12.1--1707b8e896a1f483` |
| Trim Galore 2.3.0 and post-trim fastqc-rust 1.0.1 | `trim-galore:2.3.0--41c957a42f06d443` |
| STAR 2.7.11b | `htslib_samtools_star_gawk:79184b9cb2bfb7f7` |
| Salmon 2.7.0 | `salmon:2.7.0--fc7f2c14da3dc066` |
| tximport merge | `bioconductor-tximeta_jq:b3a71c30effcaa9d` |
| Picard 3.5.0 | `picard:3.5.0--c4d3ba85b12f70f0` |
| Samtools 1.24 | `htslib_samtools:1.24--1523e39b702f9721` |
| RSeQC 5.0.4 | `rseqc_r-base:b5592e512678ccd4` |
| dupRadar 1.38.0, R 4.4.3, OpenBLAS 0.3.34 | `bioconductor-dupradar:1.38.0--38a3c04661bc2e28` |
| Subread featureCounts 2.1.1 | `subread:2.1.1--6acacf0870c20747` |
| BED coverage | `bedtools:2.31.1--75125a2043340431`, `ucsc-bedclip:482--92dc19e62b3b9b76` |
| BigWig | `ucsc-bedgraphtobigwig:482--4a9b7f41dce6e51b` |
| StringTie | `stringtie:3.0.3--24c354c114f5e82d` |

## Trimmed FastQC duplication oracle

The nf-core post-trim report golden uses fastqc-rust 1.0.1. The separate
`fastqc-dup-v1.1.0` check uses FastQC-Rust v1.1.0 at
`4ec92636f07cb4d7e2045f052e10a8e955eb288c`. Its Java HashMap bucket
order makes the duplication accumulation deterministic. The maker builds
`fastqc` with `cargo +1.99.1 build --release --locked --bin fastqc --jobs 6`
and runs `fastqc -t 8 --extract` on both mates of the stock Trim Galore output.
Both mates must match byte for byte from the `Sequence Duplication Levels`
header through `>>END_MODULE`, and on the complete module line in `summary.txt`.
[FastQC-Rust v1.1.0 release](https://github.com/ewels/FastQC-Rust/releases/tag/v1.1.0)

### Spark input pairs

| Case | Source of `*_val_[12].fq.gz` |
|---|---|
| tier0 | `~/omics/runs/rnaseq-tier0/t1/work/c1/ae39346c739c4d84ddcec071e710a6/` |
| odd, reverse (`rev`), trunc75, NA11832 (`na11832`) | Replay stock Trim Galore on the FASTQs listed in `~/omics/val-rnaseq/perturb/rnaseq/cases.tsv`. |
| NA12716_20M (`na12716`) | `~/omics/runs/expr-decision/rnaseq-r1/work/2b/aba7a3a0f9e44d7a6bdeb2bdd8edeb/` |

To replay trimming, mount the two inputs read-only as `/reads/R1.fastq.gz`
and `/reads/R2.fastq.gz` in the stock image
`community.wave.seqera.io/library/trim-galore@sha256:1bc0166e88742214877e8edf3ed3d5427ede760ace2f97825b609758f174df73`.
In the container's writable scratch directory, stage the pair using the
sample name from `cases.tsv` and reuse the trim arguments from the tier0 `.command.sh`.

```bash
ln -s /reads/R1.fastq.gz "${sample}_trimmed_1.fastq.gz"
ln -s /reads/R2.fastq.gz "${sample}_trimmed_2.fastq.gz"
trim_galore --fastqc_args '-t 8' --cores 4 --paired --gzip \
  "${sample}_trimmed_1.fastq.gz" "${sample}_trimmed_2.fastq.gz"
```

From the Spark checkout, build once and write oracle reports to a subdirectory
for each case. Set `r1` and `r2` to the resulting stock trimmed FASTQs and
`case_name` to the directory key from the table.

```bash
scratch=$HOME/omics/tmp/rna133-r3
scripts/rnaseq_fastqc_dup_oracle.sh build "$scratch/fastqc-source"
scripts/rnaseq_fastqc_dup_oracle.sh run "$scratch/fastqc-source" \
  "$scratch/oracle/$case_name" "$r1" "$r2"
python3 -I scripts/rnaseq_val_compare.py "$scratch/oracle/$case_name" \
  "$nomics_out/fastqc/trim" --fastqc-dup-v1.1.0
```

For the four perturbations, `FASTQC_DUP_V110_DIR="$scratch/oracle"` supplies
those report directories to `scripts/rnaseq_perturb_gate.sh`. The Spark run
stores the oracle reports and trimmed FASTQ hashes under `rna133-r3/oracle/`
and the named gate tables at `rna133-r3/{tier0,perturb/*,na12716}/fastqc-dup-v1.1.0.tsv`.
The Spark AArch64 `fastqc` binary built with Rust 1.99.1 had SHA-256
`281a56160235a3013fc1b8ecc02a74f95c584155b53ea25d6580cf68890229f6`.
The earlier tier0, odd and NA12716_20M audit used the source build and reports
in `~/omics/tmp/rna133-r2/{FastQC-Rust-1.1.0,fastqc}/`.

## dupRadar fit probe

The golden producer digest is
`sha256:580b3f21ef80cf4ec955a3d71f17221177a1d403717a378eef90c812d121a2ea`.
On Spark the image reports Ubuntu 24.04.5 LTS, glibc 2.39
(`libc6:arm64 2.39-0ubuntu8.9`), and R 4.4.3 (`aarch64-conda-linux-gnu`).
`extSoftVersion()` and `La_library()` report
`/opt/conda/lib/libopenblasp-r0.3.34.so`, with LAPACK 3.12.0.
`OPENBLAS_VERBOSE=2` reports `neoversev2`. The reference-BLAS run preloaded
Ubuntu Noble `libblas3:arm64 3.12.0-3build1.1` (Netlib). In that run,
`extSoftVersion()` reports Netlib BLAS and `La_library()` still reports the
OpenBLAS LAPACK library. The fit formula, data and R build are identical across
the three runs.

From the Spark checkout, use each golden's `dupradar/gene_data/*_dupMatrix.txt`:

```bash
image=community.wave.seqera.io/library/bioconductor-dupradar@sha256:580b3f21ef80cf4ec955a3d71f17221177a1d403717a378eef90c812d121a2ea
matrix=$(realpath "$MATRIX")
scratch=$HOME/omics/tmp/rna133-r2
mkdir -p "$scratch"
docker run --rm -v "$PWD/scripts:/probe:ro" -v "$matrix:/matrix:ro" \
  "$image" Rscript /probe/rnaseq_dupradar_probe.R /matrix \
  > "$scratch/r-stock.tsv" 2> "$scratch/r-stock.runtime"
python3 scripts/rnaseq_dupradar_probe.py rust "$matrix" > "$scratch/rust.tsv"
python3 scripts/rnaseq_dupradar_probe.py compare "$scratch/r-stock.tsv" "$scratch/rust.tsv"
```

Repeat the container command with `-e OPENBLAS_NUM_THREADS=1` for the
single-thread run. For Netlib, also mount its `libblas.so.3.12.0` and set
`LD_PRELOAD` to the mounted path. For the glibc diagnostic, add `--system-math`
to the Rust invocation on Spark. Keep the pinned 1.99.1 cargo on `PATH`, and
run the macOS Rust command under `lockf -k /tmp/nomics-heavy.lock`.

Raw R and Rust traces, runtime metadata, golden outputs and per-stage
comparisons are in `~/omics/tmp/rna133-r2/dupradar/` on Spark. Each stock
trace reprints the same coefficients as its golden. The stock trace SHA-256
digests below identify the complete dumps.

| Input | Stock R trace SHA-256 |
|---|---|
| tier0 | `d292a76a8be7ec8a8e072582b2fc6d434f5823af2091dba6ee909590b2a3de9a` |
| odd | `16cd9e5769e88cec98667c263ebc4080917abd5a2f702a8c3b513062380e5401` |
| reverse | `387ca8347970366e1c7f128d64f66e9dd55961d83c59cb48eda315890f8fab9e` |
| NA11832 | `1c5c158b8cae3567db4dcb3f26e7529e554574e662dac206dfa017b4a5bea637` |
| NA12716_20M | `0d041ef8f66f67c00c7e348081dd35e99500e8e4a110da4576edbe02f51fbd34` |
