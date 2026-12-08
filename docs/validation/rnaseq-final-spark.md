# RNA-seq final review gates on Spark

2026-12-05, DGX Spark, Rust 1.99.1, CUDA release build, 20 nomics workers.
The end-to-end results below were produced from
`5089ad4954d124195e1665774f43367783360a08`. The stock goldens were read
in place. FastQC-Rust v1.1.0 ran from the pinned source revision
`4ec92636f07cb4d7e2045f052e10a8e955eb288c` on the stock trimmed FASTQs.

| Gate | Input | Result |
| --- | --- | --- |
| Tier0 content | TIER0, single-thread STAR stock oracle | Pass. 55/58 counterpart files match under the content rules and two-sided BAI check. The trimmed FastQC and dupRadar files match their pins. The unseeded saturation plot matches at the 100% endpoint. All 2,088,581 markdup records and the normalized header match. |
| NA12716 content | NA12716_20M, 12-thread stock repeats | Pass. 42/43 stable counterpart files match directly and the remaining dupRadar file matches its pins. Both trimmed FastQC reports satisfy the pins. The two 53,855,380-record BAMs agree on the normalized header, with differing record streams as observed between stock repeats. |
| Perturbation | Odd pairs | Pass. 54/56 stable counterpart files match and two carry pinned residuals. |
| Perturbation | Reverse stranded | Pass. 56/57 stable counterpart files match and one carries pinned residuals. |
| Perturbation | trunc75 | Pass. 54/55 stable counterpart files match and one carries pinned residuals. |
| Perturbation | NA11832 | Pass. 54/56 stable counterpart files match and two carry pinned residuals. |
| FastQC-Rust 1.1.0 | All six inputs above | Pass. 12/12 complete duplication modules and 12/12 summary status lines matched by bytes. |
| Seeded RSeQC 5.0.4 | All six inputs above, seeds 0 and −4294967297 | Pass. Each of the 12 replays used the same nomics markdup BAM on both sides. Every plot script and all 20 TSV rows matched by bytes. |
| Regression tests | CPython vector tests and Python comparator tests | Pass. Two Rust known-answer tests and four Python tests, including injected output changes. |

The original Spark pass found one standalone QC test still using the old
two-column residual fixture. Commit `6b441439d5c078c64e8ab266914dba5648a2d6f7`
updated the test fixture. Both standalone QC tests passed on Spark at that
commit. The end-to-end gate code and output pins are identical between the
two tested commits.

## Commands

The source tree was synced to `omics/fix-rnaseq` on the Spark.
The Spark driver holds the shared resource lock and runs the content,
perturbation, FastQC and seeded RSeQC gates from the committed scripts.

```bash
cd ~/omics/fix-rnaseq
scripts/rnaseq_spark_gate.sh \
  ~/omics/tmp/rna-final/pr133-5089ad4 \
  ~/omics/tmp/rna133-r3/fastqc-source ~/omics/tmp/rna133-r3/trim \
  5089ad4954d124195e1665774f43367783360a08
cargo test --locked -j 6 -p nomics-rnaseq-qc --example rnaseq_qc_dev
```
