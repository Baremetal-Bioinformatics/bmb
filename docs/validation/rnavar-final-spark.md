# RNA variant final review gates on Spark

2026-12-05, DGX Spark, Rust 1.99.1, CUDA release build. The commands ran
from a pre-merge development commit using STAR 2.7.11b,
samtools 1.24, GATK 4.6.2.0, Picard 3.4.0 and htsjdk 4.2.0. The OQ
fixture and new outputs were built in scratch. The existing GATK oracles
were read in place. The tested Rust code and scripts match a later
restacked commit of the same change.

| Gate | Input | Result |
| --- | --- | --- |
| Original-quality BQSR | Tier0 split-resume BAM with 37,259 altered OQ tags out of 2,237,688 records | Pass. The recalibration table matched by bytes and all 1,256,062 recalibrated records matched as uncompressed BAM bytes. The normalized header and same-BAM index checks passed. |
| GATK QUAL-only control | Same altered split BAM, BaseRecalibrator using QUAL | The recalibration table changed. The read-group observation count was 33,375,618 using QUAL and 33,375,932 using OQ. |
| Stock STAR overhang | Tier0 reads, prebuilt `star_chr20_22` index | The index records `sjdbOverhang=100`. rnavar's default `read_length=150` supplies `--sjdbOverhang 149`. STAR rejected the explicit setting because the values differed. |
| Main rnavar gate | Tier0 resume and FASTQ, NA12716 chr20, standalone tier0 and NA12716 | Pass. `TIER0-RESULT 0` and `GATES-RESULT 0`. Standalone SplitNCigarReads matched 2,237,688 tier0 records and 64,956,240 full-depth NA12716 records in order. The NA12716 chr20 chain matched 892,067 split records, 888,961 raw recalibrated records and both 1,110-record VCFs under the published gate rules. |
| rnavar perturbations and FASTQ controls | Eight altered cases and two unaltered tier0 end-to-end arms | Pass. 10/10 arms. The interval-filtered half-template BAM matched 651,383 saved split records. |
| Germline `bmb verify` | Tier0 WES | Pass. 41/41 artifact digests matched, with 1,047 VCF records. |
| Regression tests | OQ fixture maker and STAR comparison counter | Pass. Both Python tests passed. |

The STAR comparison uses one alignment invocation per input to give both
sorters the same alignments. The oracle arm sorts STAR's unsorted BAM with
samtools. The direct STAR arm uses STAR's coordinate-sorted BAM. The stock
sorter arm sends STAR's coordinate-sorted BAM through samtools sort, as the
stock FASTQ subworkflow does. GATK MarkDuplicates runs on each arm. For
tier0, STAR used one thread and the chr20–22 index. For NA12716_20M, STAR
used 12 threads and the full GRCh38 index. The comparison selects chr20
from the full-genome BAMs after sorting and duplicate marking, so mate
information across contigs is available to MarkDuplicates. The sorter
measurements inherit the index's overhang.

| Input | Sort path versus oracle | Records | Different positions before MarkDuplicates | Different positions after MarkDuplicates | Records that changed duplicate status |
| --- | --- | ---: | ---: | ---: | ---: |
| Tier0 | Direct STAR | 2,006,846 | 1,340,657 | 1,340,657 | 0 |
| Tier0 | STAR and samtools re-sort | 2,006,846 | 0 | 0 | 0 |
| NA12716_20M chr20 | Direct STAR | 736,938 | 247,584 | 247,584 | 4 |
| NA12716_20M chr20 | STAR and samtools re-sort | 736,938 | 101,305 | 101,305 | 4 |

At tier0, direct STAR reordered ties at 32,252 coordinates. The SAM record
multisets are identical for each comparison. All three arms marked 195,282
records as duplicates. On NA12716 chr20, the SAM record multisets match
before duplicate marking. Direct STAR reordered ties at 40,258 coordinates
and the samtools re-sort reduced that to 12,371. All three MarkDuplicates
arms marked 47,458 records as duplicates. In each STAR-sorted arm, two
records gained the duplicate flag and two lost it relative to the oracle.

## Commands

The source tree was synced to a checkout on the Spark.
These commands run on Spark from the checkout. The three GATK gates and
the STAR sorter experiment acquire the shared Spark resource lock.

```bash
cd ~/omics/new_omics
out=$HOME/omics/tmp/rna-final/rnavar
oracle=$HOME/omics/tmp/rnavar-oracle
sg=$oracle/split-goldens
vg=$oracle/rnavar-goldens
pg=$oracle/perturb-goldens
export PATH="$HOME/.cargo/bin:/usr/local/cuda/bin:$PATH"
export TMPDIR="$out/test-tmp"
mkdir -p "$TMPDIR"
lock=${BMB_LOCK:-$HOME/.cache/bmb-resource.lock}
flock "$lock" nice -n 19 cargo build --locked --release -j 6 -p bmb --features cuda
scripts/rnavar_oq_gate.sh "$sg" "$vg" "$out/oq"
scripts/rnavar_star_sort_gate.sh "$out/sorter"
scripts/rnavar_gate.sh "$sg" "$vg" "$pg" "$out/gates"
scripts/rnavar_perturb_gate.sh "$sg" "$vg" "$pg" "$out/perturb"
flock "$lock" nice -n 19 cargo test --locked -j 6 --workspace --features bmb/cuda \
  --release --all-targets --no-fail-fast
```

`rnavar_gate.sh` includes `bmb verify --against
reference/tier0-wes-20261008-r1.digest.tsv --offline --device cuda` with the
tier0 germline fixture FASTQs, reference and targets.

The pinned macOS Rust 1.99.1 run also passed all 47 affected-crate tests at
the tested commit with
`lockf -k /tmp/bmb-heavy.lock cargo test --offline --locked -p bmb-markdup -p bmb-rnaseq-qc --all-targets`.
