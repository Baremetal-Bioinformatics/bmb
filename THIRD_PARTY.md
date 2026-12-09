# Third-party notices

bmb links no bioinformatics or compression library and reproduces the tools below from
their source specifications (with the single small MIT-licensed `hash64` integer-mixing
helper adapted from `minimap2` listed below); its tests also use a few reference files as
oracles. This file lists both.

## Tools whose behavior bmb reproduces

| Tool | Version | License | bmb crate |
|---|---|---|---|
| [BWA](https://github.com/lh3/bwa) | 0.7.19-r1273 | GPL-3.0 | `bmb-align` |
| [samtools / htslib](https://github.com/samtools) | 1.22.1 (sort), 1.24 (merge), 1.21 (CRAM writing) | MIT/Expat | `bmb-align`, `bmb-io` |
| [fastp](https://github.com/OpenGene/fastp) | 1.1.0 | MIT | `bmb-prep` |
| [GATK](https://github.com/broadinstitute/gatk) | 4.6.2.0 | BSD-3-Clause | `bmb-markdup`, `bmb-bqsr`, `bmb-hc`, `bmb-joint` |
| [Picard](https://github.com/broadinstitute/picard) | 3.4.0 (as bundled in GATK) | MIT | `bmb-markdup` |
| [htsjdk](https://github.com/samtools/htsjdk) | 4.2.0 | MIT | `bmb-io` |
| [GenomicsDB](https://github.com/GenomicsDB/GenomicsDB) | as bundled in GATK 4.6.2.0 | MIT | `bmb-joint` |
| [bcftools](https://github.com/samtools/bcftools) | as run by sarek 3.10.0 | MIT/Expat | `bmb-joint` |
| [zlib](https://zlib.net) | deflate output reproduced exactly | zlib | `bmb-io` |
| [Salmon](https://github.com/COMBINE-lab/salmon) (experimental) | 2.7.0 | GPL-3.0 | `bmb-quant` |
| [Subread featureCounts](https://subread.sourceforge.net) (experimental) | 2.1.1 | GPL-3.0 | `bmb-count` |
| [STAR / STARsolo](https://github.com/alexdobin/STAR) (experimental) | 2.7.10b | MIT | `bmb-solo` |
| [DeepVariant](https://github.com/google/deepvariant) (science-gated native mode) | 1.10.0 (pileup/postprocessing spec; external WGS weights) | BSD-3-Clause | `bmb-dv` |
| [minimap2](https://github.com/lh3/minimap2) (short-read minimizer parameters & hash) | `k = 21, w = 11` preset and masked Wang 64-bit hash mixing | MIT | `bmb-dv` |
| [nf-core/sarek](https://github.com/nf-core/sarek), [nf-core/rnaseq](https://github.com/nf-core/rnaseq) | 3.10.0, 3.27.0 | MIT | pipeline structure, `scripts/nfcore/` |

No DeepVariant model weights are redistributed in this repository; run `scripts/export_dv110_models.py --download` to export and SHA-256-verify the official Google DeepVariant 1.10.0 WGS weights for `--model-dir` / `$BMB_DV_MODEL_DIR`.

bmb-align follows BWA's algorithms as written, so it is distributed under BWA's license,
GPL-3.0; the whole project is GPL-3.0-only.

## Files copied into this repository

- `crates/bmb-align/tests/c/`: unmodified files from bwa 0.7.19. `ksort.h`, `ksw.c` and
  `kbtree.h` carry their own license headers (klib, MIT; `kbtree.h` BSD-2-Clause). `ksw.h`
  (klib), `malloc_wrap.h`, `neon_sse.h` and `scalar_sse.h` have no header and are covered by
  bwa's own license, GPL-3.0. Test oracles only; never linked into `bmb`.
- `crates/bmb-count/src/biotypes_header.txt`: unmodified from nf-core/rnaseq 3.27.0
  (MIT); see `crates/bmb-count/THIRD_PARTY.md`.
- `reference/oracle/hc/*.java`: our own test programs that call GATK 4.6.2.0 classes to dump
  internal state. They are run against a GATK jar you supply and are not part of `bmb`.
- `hash64` minimizer integer-mixing helper in `crates/bmb-dv/src/index.rs`,
  `crates/bmb-gpu/shim/dv_minalign.cu`, and `crates/bmb-gpu/shim/metal/dv_minalign.metal`:
  adapted from [minimap2](https://github.com/lh3/minimap2/blob/master/sketch.c) (`hash64`,
  originally based on Thomas Wang's invertible 64-bit integer hash), under the MIT license:

  > The MIT License
  >
  > Copyright (c) 2017-2018 Broad Institute
  > Copyright (c) 2018- Dana-Farber Cancer Institute
  >
  > Permission is hereby granted, free of charge, to any person obtaining a copy of this
  > software and associated documentation files (the "Software"), to deal in the Software
  > without restriction, including without limitation the rights to use, copy, modify,
  > merge, publish, distribute, sublicense, and/or sell copies of the Software, and to
  > permit persons to whom the Software is furnished to do so, subject to the following
  > conditions:
  >
  > The above copyright notice and this permission notice shall be included in all copies
  > or substantial portions of the Software.
  >
  > THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
  > INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A
  > PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
  > HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF
  > CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR
  > THE USE OR OTHER DEALINGS IN THE SOFTWARE.

## Data

Test fixtures under `crates/*/tests/fixtures/` are outputs we generated from the tools above
(for example GATK's quality tables, Java formatting and random-number streams, glibc
`log`/`exp` samples) or from public HG002 data (GIAB; SRA SRR14724482 and SRR14724532).
No reference-pipeline output is redistributed beyond small derived fixtures and digest
manifests (`reference/*.digest.tsv`).

## Rust dependencies

General-purpose crates from crates.io, under their own licenses: clap, rayon, libc, serde,
serde_json, statrs and mimalloc (MIT or MIT/Apache-2.0). `cargo tree` lists the full set.
