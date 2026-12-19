# bmb: notes for coding agents

`bmb` is one Rust binary that reimplements five nf-core pipelines (sarek germline and
somatic, rnaseq, scrnaseq, rnavar) to run on one machine without Nextflow or containers.
How closely each matches its reference differs; see below. Read this before running it for a user or
changing its code. People start at [docs/GETTING-STARTED.md](docs/GETTING-STARTED.md);
the full index is [docs/README.md](docs/README.md).

## Say only what has been shown

Each pipeline has a status. Use these words and no stronger ones:

- **exact**: output records identical to the nf-core reference run. Default germline
  (Track 1) is exact against sarek 3.10.0 on the inputs in [docs/STATUS.md](docs/STATUS.md).
- **gated**: checked against truth sets or a reference run within stated limits, not
  identical. `--caller deepvariant` (Track 2) is gated on GIAB benchmarks.
- **experimental**: runs, and has matched on some inputs, but isn't gated like the primary
  platform. Metal and HIP builds, discrete NVIDIA GPUs (Track 2 only) and tumour-normal
  from FASTQ. A result from one of these is "experimental", germline included. Pipelines and
  platforms are listed in [docs/STATUS.md](docs/STATUS.md).

A `bmb` run alone never establishes "exact" for a user's own data (`run.json` records
`"verification": "not-run"`). `bmb verify` runs sarek beside `bmb` on a slice of the user's
reads; a PASS means "identical to sarek on that slice", not on the whole dataset. Don't
write "validated" or "proven".

"Identical to sarek" means sarek 3.10.0 as run on arm64, or on x86 with GATK's Java PairHMM.
sarek's default x86 run (Intel GKL) calls about 2% of 30× records differently, so a
difference from a user's own x86 sarek VCF is expected; see
[docs/STATUS.md](docs/STATUS.md#which-sarek).

## Build and smoke test

```bash
cargo build --release -p bmb                   # CPU only
cargo build --release -p bmb --features cuda   # NVIDIA DGX Spark (needs the CUDA toolkit)
cargo build --release -p bmb --features metal  # Apple silicon (experimental)
cargo build --release -p bmb --features hip    # AMD RDNA (experimental; docs/HIP.md)
export PATH="$PWD/target/release:$PATH"
bmb doctor            # what this machine is, which profile fits, what fits in memory
bmb bench --tier quick   # embedded synthetic run against committed digests; expect PASS
```

Run one build line. On an NVIDIA card other than the Spark's, set `BMB_CUDA_ARCH` (for
example `sm_89`) before building; Track 1 runs on the CPU there, and only
`--caller deepvariant` uses the GPU (experimental).

`bmb doctor --json` gives the same report as JSON. If `bench --tier quick` doesn't say
`PASS`, stop and report its output; nothing else is worth running.

## Running germline for a user

These steps are for the default caller (Track 1). `--caller deepvariant` (Track 2) needs a
CUDA or Metal build and exported model weights, takes a FASTA as `--reference`, supports
`--wes`, `--targets <bed>`, and `--emit-gvcf`, and rejects `--profile`, `--reports`,
`--alignments bam|cram`, `--lane`, and `--wes --dv-pcr-filter`. Use it only when
the user asks for it, follow
[docs/pipelines/germline.md](docs/pipelines/germline.md#native-deepvariant-track-2), and
call the result gated, not exact.

1. **Reference.** `bmb fetch reference --dest /path/to/GATK.GRCh38` downloads the 15
   iGenomes GRCh38 files (12.4 GB) with `curl` and checks their MD5s; `--plan` shows what
   it would fetch, and rerunning resumes. If the user already has an iGenomes `GATK.GRCh38`
   copy, pass it as `--reuse <dir>` with a fresh `--dest` instead of pointing `--reference`
   at it: a full copy includes the BWA index's `.alt` file, and `bmb` has no ALT-aware
   alignment and stops if it finds one. No other genome or GRCh38 build is supported.
   `--reference` may also be the FASTA file itself (`.fai` and `.dict` beside it, BWA
   index at `<fasta>.64`, `<fasta>` or `--bwa-index <prefix>`); then `--dbsnp` and
   `--known-sites` must be given. Use it only for the same iGenomes files in another
   layout; see [docs/pipelines/germline.md](docs/pipelines/germline.md#flat-fasta-reference).
2. **Map the request onto flags.** From a sarek samplesheet row
   (`patient,sample,lane,fastq_1,fastq_2`):
   - `--sample` is `<patient>_<sample>` (VCF sample name, read-group `SM`).
   - `--prefix` is `sample` (file prefix, library `LB`).
   - One `--fastq1 … --fastq2 … --lane <lane>` per row, in samplesheet order.
   - One `bmb germline` run per sample: rows that share `patient` and `sample` are its
     lanes. Don't pass a germline samplesheet to `--samplesheet`; that flag is the
     experimental tumour-normal pair mode and runs Mutect2, not HaplotypeCaller.
   - Allowed characters in `--sample` and `--prefix`: letters, digits, `_`, `-`, `.`, `+`; not starting with
     `-` or `.`. Turn "patient P7, blood" into something like `--sample P7_blood --prefix blood`
     and tell the user what you chose.
   - Germline rows need no `status` column. Tumour-normal pairs are a different pipeline;
     see [docs/pipelines/somatic.md](docs/pipelines/somatic.md).
3. **Targets.** `--targets` is the BED sarek gets as `--intervals`. For a genome, use
   `Annotation/intervals/wgs_calling_regions_noseconds.hg38.bed` from the reference. For an
   exome, use the capture kit's target regions in GRCh38 coordinates, the same file the
   user would give sarek. If the user doesn't know which file their kit uses, ask; don't guess
   between "covered" and "padded" variants, because the calls depend on it.
4. **Flags that change the VCF and flags that don't.** The VCF records depend on the FASTQs
   (lanes in samplesheet order), the reference directory, the targets,
   `--bwa-mismatch-penalty` and the caller. dbSNP and the BQSR known sites are read from the
   reference directory; `--dbsnp` and `--known-sites` replace them and change the records.
   Leave those three flags at their defaults unless the user's sarek run changed them.
   `--sample` only names the sample column.
   - `--emit-gvcf` replaces the VCF. It writes `<prefix>.haplotypecaller.g.vcf.gz` and
     `joint_variant_calling/joint_germline.vcf.gz`, and no `<prefix>.haplotypecaller.vcf.gz`.
   - `--wes` doesn't change the VCF. It makes the `--reports` coverage report per target,
     selects the exome memory estimate in `--plan`, and lets alignment read four prep chunks
     ahead when prep spills to disk, which is faster and holds more memory. Pass it for an
     exome. Don't pass it for a genome.
   - `--alignments`, `--reports` and `--write-intermediates` add outputs.
   - `--read-group-ds` only matters when comparing BAM/CRAM headers with a sarek run.
5. **Plan, then run.** Add `--plan` (and `--json`) to the full command first. It checks
   every input, the reference layout and the names, and prints the stages, outputs and,
   for some inputs, a peak-memory estimate. It writes nothing and exits 0 when ready, 3 for
   bad input and 4 for a missing resource. Then run the same command without `--plan`.
6. **Check memory first.** Compare the plan's `estimated_peak_rss_bytes` with the machine's
   memory. It is `null` for a genome and for an exome without `--wes`; then go by the
   Workload Fit lines of `bmb doctor`. A 30× genome peaked at 77 GB on a DGX Spark. If the
   run won't fit, don't start it. `--profile auto` picks the settings for the machine
   (`apple-metal-compact` on a small Mac); `--spill-prep` and `--dense-sa-interval 0` lower
   memory by hand. See [docs/RUNNING.md](docs/RUNNING.md).

```bash
bmb germline --profile auto \
  --fastq1 R1.fastq.gz --fastq2 R2.fastq.gz \
  --reference /path/to/GATK.GRCh38 --targets targets.bed \
  --sample P7_blood --prefix blood --outdir out/ --plan --json
```

Each pipeline guide in [docs/pipelines/](docs/pipelines/) lists its needs, flags and
outputs: [germline](docs/pipelines/germline.md), [somatic](docs/pipelines/somatic.md),
[rnaseq](docs/pipelines/rnaseq.md), [scrnaseq](docs/pipelines/scrnaseq.md),
[rnavar](docs/pipelines/rnavar.md).

## Reading the result

- The VCF is `<outdir>/<prefix>.haplotypecaller.vcf.gz` (`.g.vcf.gz` with `--emit-gvcf`,
  `<prefix>.deepvariant.vcf.gz` with `--caller deepvariant`). Track 1 writes no `.tbi`.

- Exit codes are in [docs/EXIT-CODES.md](docs/EXIT-CODES.md): 0 ok, 1 runtime failure,
  2 usage, 3 bad input (found before heavy work), 4 environment or resources. `bmb verify`
  uses 0, 1 and 2 as PASS, FAIL and ERROR.
- `<outdir>/run.json` (`bmb.run/1`) records inputs, profile, device, stage times, peak
  RSS, outputs with sizes, `status`, `exit_code` and, on failure, `failing_stage` and
  `error`. It is written once, when the run ends, so an older `run.json` in a reused
  `--outdir` stays until then: use a fresh `--outdir` or check `started_utc`. A run the OS
  kills (out of memory) writes none; with `--profile` that run exits 1.
- A 30× genome took 52 min on a DGX Spark, 26 min on a Mac Studio M5 Ultra (Metal,
  experimental) and 2 h 49 min to 4 h 46 min on CPU only. Run it in the background and
  wait for the process to exit; don't judge completion from files in `--outdir`.

## Checking against the reference

`bmb verify` takes a slice of one lane of the user's reads, runs pinned sarek 3.10.0 in
Docker and `bmb` on that slice, and compares every boundary artifact. It needs Linux,
Docker and about 20 GB of free disk, and `bmb verify fetch` once beforehand. It exits 0 on
PASS, 1 on FAIL and 2 on ERROR (no comparison was possible, or a usage error). See
[docs/VERIFY.md](docs/VERIFY.md).

On a Mac, `bmb verify --against <manifest>` runs, but it only checks the published samples
against committed digests. For a user's own data on a Mac, say that the run used Track 1
(on an experimental Metal build, if so) but wasn't checked against sarek on this data, and
point to `bmb verify` on a Linux machine.

## Changing the code

- **Current GPU priority: Apple Silicon / Metal.** Metal shaders and ObjC++ shims live in
  `crates/bmb-gpu/shim/metal/` behind `crates/bmb-gpu/shim/bmb_gpu.h` and build with
  `--features metal`. Register resident host buffers once via `RegBuf` (`bmb_host_register`)
  rather than re-wrapping per launch. CUDA (`--features cuda`) and HIP (`--features hip`)
  must continue compiling without regressions on portable builds.
- **Required checks before opening a PR:**
  - `cargo test --workspace --locked` must pass. It checks every `bmb` command and flag shown
    in `README.md`, `docs/README.md`, `docs/GETTING-STARTED.md`, `AGENTS.md`, and
    `docs/pipelines/` (`bmb dev cli-flags` prints the full CLI schema as JSON).
  - On Apple Silicon, also run `cargo build --release -p bmb --features metal --locked` and
    `target/release/bmb bench --tier quick` (expect `PASS`). On 24 GiB Macs, serialize heavy
    builds/runs with `lockf -k /tmp/bmb-heavy.lock <cmd>` to avoid OOM from parallel jobs.
- **Style & dependencies:**
  - Don't run `cargo fmt`: the tree isn't rustfmt-clean, and a reformat buries the diff. Match
    the surrounding style by hand.
  - No bioinformatics or compression libraries (htslib, noodles, rust-bio, flate2, …).
    `bmb-io` has its own inflate and a zlib-exact deflate.
  - `unsafe` is denied workspace-wide except in `bmb-mem`, `bmb-gpu` and `bmb-simd`. Every
    NEON kernel keeps a portable twin that must match bit-for-bit.
  - Large streaming buffers and indexes use `bmb_mem::HostBuf`.
- **Two-track contract ([ADR-0001](docs/adr/0001-two-gate-native-pipelines.md)):**
  - **Track 1 (exact parity):** the reference tool's source is the spec, bugs included. Changes
    to Track 1 stages need evidence that outputs are unchanged ([docs/GATES.md](docs/GATES.md),
    [REPRODUCE.md](REPRODUCE.md)).
  - **Track 2 (`--caller deepvariant`):** governed by GIAB science gates plus determinism and
    strict input/flag validation.
  - Any GPU optimization must beat the saturated CPU arm on the same hardware to ship.
- **Autonomous issue workflow:** see [docs/AGENT-FACTORY.md](docs/AGENT-FACTORY.md). Work on a
  dedicated branch, open a **draft PR** referencing `Closes #<issue>`, include exact gate
  commands and outputs in the PR description, and leave merges to a maintainer.
