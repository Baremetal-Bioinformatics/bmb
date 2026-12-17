# Install bmb v0.2.0

[Download v0.2.0](https://github.com/Baremetal-Bioinformatics/bmb/releases/tag/v0.2.0) ·
[Release checklist](https://github.com/Baremetal-Bioinformatics/bmb/issues/28) ·
[v0.1.0 page](https://github.com/Baremetal-Bioinformatics/bmb/blob/v0.1.0/docs/RELEASE-0.1.md)

The archive includes the executable and its smoke test. You can run it without a source checkout or reference download.

## Check a download

Choose the target matching your operating system and CPU. Linux archives use the CPU,
including on machines with NVIDIA hardware.

| Host | Target |
|---|---|
| Linux x86-64 | `x86_64-unknown-linux-gnu` |
| Linux arm64 | `aarch64-unknown-linux-gnu` |
| Apple Silicon macOS | `aarch64-apple-darwin-metal` (experimental Metal) |

Download both `bmb-<tag>-<target>.tar.gz` and its `.tar.gz.sha256` file into an empty
directory. From that directory, set the tag and target to match the files. A manual
branch build uses `dev` as its tag. This example uses the Apple Silicon archive.

```bash
set -e
tag=v0.2.0
target=aarch64-apple-darwin-metal
name="bmb-$tag-$target"
if command -v sha256sum >/dev/null; then
  sha256sum -c "$name.tar.gz.sha256"
else
  shasum -a 256 -c "$name.tar.gz.sha256"
fi
tar -xzf "$name.tar.gz"
"./$name/bmb" doctor --no-bench
"./$name/bmb" bench --tier quick --out evidence.json
```

Stop on any failure. Expect PASS for 41/41 synthetic artifacts. Keep the evidence file
and the doctor output. To use the extracted executable in this shell, run `export PATH="$PWD/$name:$PATH"`.
A quick PASS covers the embedded fixture only. It establishes neither actual GPU use
nor agreement on a user's sample.

## Upgrading from v0.1.0

**RNA results can change.** Two fixes bring `bmb` closer to nf-core and STAR. If you have RNA
results from v0.1.0, rerun them.

- **Strandedness set to `auto`** now follows nf-core's rule: stranded when at least 80% of pairs
  point one way. v0.1.0 used Salmon's own cut-offs, so a library with 70–80% of its pairs pointing
  one way got stranded counts where nf-core gives unstranded ones. This affects `bmb rnaseq`.
- **Splice junctions added to the STAR index** could leave its last entries unwritten, for about one
  index size in ten. On GM12878 (93 million pairs) this changed the count of uniquely mapped pairs by
  3,896. This affects `bmb rnaseq`, `bmb scrnaseq`, and `bmb rnavar` from FASTQ.

**Some germline runs that used to start now stop with exit code 3**, before any work:

- A run in a folder that holds another mode's outputs, such as a default run beside an earlier gVCF.
- `--resume-from hc` with different targets, known sites or reference. Reads recalibrated by v0.1.0
  carry no record of their inputs, so they need `--resume-from bqsr` once.
- Any resume after a rerun that failed early.
- A FASTA, dictionary and BWA index that don't describe the same sequences.
- `--caller deepvariant` without a `.fai` index beside the FASTA.

`--write-intermediates` with `--alignments none`, and DeepVariant-only flags without
`--caller deepvariant`, are now rejected too.

## What's new

**Bulk RNA-seq**
- Much faster. On a Mac Studio (M5 Ultra), 93 million read pairs take
  2 min 50 s on the CPU, against 1 h 43 min for stock nf-core/rnaseq in a Linux VM on the same Mac.
  In the fairest comparison we could run, on a smaller sample, `bmb` was 24× faster. The gene and
  transcript counts are byte-identical ([method and caveats](validation/rnaseq-mac-studio.md)).
- `--gpu` now works on Apple Silicon for the STAR pipelines. The CPU is still the default there.
- More of nf-core's files: Salmon's reports, the two SummarizedExperiment R objects, and FastQC zips
  that MultiQC can read.

**Germline**
- `--reference` accepts a plain FASTA file, with `--bwa-index` for an index kept elsewhere
  ([guide](pipelines/germline.md#flat-fasta-reference)).
- The plan and `run.json` say which backend was asked for, planned and actually used, and why it fell back.
- `--caller deepvariant` lists the contigs it leaves out.
- `--caller deepvariant` is about 7% faster on an M5 Ultra and an NVIDIA L4
  ([measurements](../RESULTS.md#native-deepvariant-germline-calling---caller-deepvariant)). On NVIDIA cards it
  no longer picks GPU routines by timing them, which could change a few calls between runs.
- `--dv-pcr-filter`, off by default, filters out some false indels in PCR-amplified libraries.

**Checks**
- `bmb doctor` reports Metal failures instead of passing over them.
- `bmb bench` checks a digest manifest before it starts the pipeline.

## What to expect

The archive checks above are separate from the [pipeline and platform evidence](STATUS.md).
The primary CUDA measurements require a separate CUDA build. Metal remains experimental
even when a specific output comparison passes.

| Workflow | Reference or method | Evidence boundary |
|---|---|---|
| Germline | sarek 3.10.0 GATK | Exact on named inputs with the documented arm64 or matching Java configuration. Default x86 Intel GKL can differ. |
| Germline | Native DeepVariant | GIAB and systems gates. Requires weights and a GPU build. No CPU archive support for this method. |
| Bulk RNA | STAR/Salmon | Gated paired-end comparisons with [known differences](pipelines/rnaseq.md#limits-and-known-residuals). |
| Somatic | Mutect2 | Exact BAM chain on two pairs. FASTQ pair input remains experimental. |
| Single-cell RNA | STARsolo | Exact counting comparison on PBMC 1k v3 only. |
| RNA variants | STAR and GATK | Gated against the hand-run chain. Stock nf-core/rnavar comparison remains open. |

**CUDA and HIP builds have had less testing than the Mac and CPU ones.** The DGX Spark was offline, so its
germline and RNA-seq gates have not been rerun on this version. Native DeepVariant ran on an NVIDIA L4.
HIP has not been rerun either.

For release qualification, record the archive digest, commit,
actual backend and the [tier0 manifest](../reference/tier0-wes-20261008-r1.digest.tsv)
comparison on each host in [#28](https://github.com/Baremetal-Bioinformatics/bmb/issues/28).
See [verification requirements](VERIFY.md) for the original read-group
description and matching inputs. Never substitute the quick result for tier0.
