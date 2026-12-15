# v0.1 release candidate guide

[Release checklist](https://github.com/Baremetal-Bioinformatics/bmb/issues/27) ·
[Published releases](https://github.com/Baremetal-Bioinformatics/bmb/releases)

These instructions apply once the archive and its matching checksum are available.
Until then, [build from source](GETTING-STARTED.md). No source checkout or reference
download is needed for the archive smoke test.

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
branch build uses `dev` as its tag. The following example uses the planned v0.1.0 name.

```bash
set -e
tag=v0.1.0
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
and the doctor output. The executable can now be copied into a directory on your PATH.
A quick PASS covers the embedded fixture only. It establishes neither actual GPU use
nor agreement on a user's sample.

## What to expect

The archive checks above are separate from the [pipeline and platform evidence](STATUS.md).
The primary CUDA measurements require a separate CUDA build. Metal remains experimental
even when a specific output comparison passes.

| Workflow | Reference or method | Evidence boundary |
|---|---|---|
| Germline | sarek 3.10.0 GATK | Exact on named inputs with the documented arm64 or matching Java configuration. Default x86 Intel GKL can differ. |
| Germline | Native DeepVariant | GIAB and systems gates. Requires weights and a GPU build. No CPU archive support for this method. |
| Bulk RNA | STAR/Salmon | Gated paired-end comparisons with [known differences](pipelines/rnaseq.md). |
| Somatic | Mutect2 | Exact BAM chain on two pairs. FASTQ pair input remains experimental. |
| Single-cell RNA | STARsolo | Exact counting comparison on PBMC 1k v3 only. |
| RNA variants | STAR and GATK | Gated against the hand-run chain. Stock nf-core/rnavar comparison remains open. |

For the separate release qualification, record the archive digest, candidate commit,
actual backend and the [tier0 manifest](../reference/tier0-wes-20261008-r1.digest.tsv)
comparison on each host in [#26](https://github.com/Baremetal-Bioinformatics/bmb/issues/26).
See [verification requirements](VERIFY.md) for the original read-group
description and matching inputs. Never substitute the quick result for tier0.
