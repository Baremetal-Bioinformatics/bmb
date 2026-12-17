# bmb roadmap · v0.1 to v1.0

December 2026 · [GitHub milestones](https://github.com/Baremetal-Bioinformatics/bmb/milestones) · [v0.2 installation and changes](RELEASE-0.2.md). For what works today,
see [STATUS](STATUS.md) and [measured results](../RESULTS.md).

**By 1.0, a lab should be able to pin a release, tell whether its workload fits, run a cohort,
recover from a failure and audit the outputs without asking a maintainer.** Keep one binary.
Stabilize a named set of workflow, method and hardware combinations. Others can ship as
experimental without inheriting the guarantees of the stable set.

Start with germline and bulk RNA. They have strong demand signals and exercise different
parts of the engine. Make Metal the first expansion target while keeping Spark CUDA and
portable CPU as comparison points. Invest in shared STAR work before another aligner.
The first new assay to investigate is ATAC-seq.

## Release milestones

Each row adds a test to the previous releases. A version describes the product as a whole.
It never turns a result on one dataset into a claim about every input or machine.

| Version | What gets better | Evidence required to close |
|---|---|---|
| **0.1 · Baseline** | A new user can reproduce a published result. | Install each advertised archive on a clean host, run doctor and the quick benchmark, and reproduce a pinned germline fixture. Publish checksums and a status row for each of the five workflows, separating GATK and native DeepVariant. |
| **0.2 · Preflight** | Users know what will run and what will be skipped. | Test explicit FASTA/index inputs outside iGenomes, mismatched indexes, incompatible flags, malformed digest manifests and omitted contigs. Fail invalid inputs before expensive work. Record requested and actual backend, fallback reason and verification scope in machine-readable output. |
| **0.3 · Bulk RNA and Metal** | A Mac user can evaluate the STAR/Salmon path and see where time goes. | Compare two independent paired-end datasets to pinned nf-core/rnaseq. Resolve or bound the dupRadar difference and publish all residuals. Report stage times, peak memory and cold/warm totals. Require real Metal execution and paired CPU measurements before enabling an accelerated path. |
| **0.4 · Cohort operations** | A workflow manager can retry one failed sample safely. | Run a mixed-success samplesheet through an external runner. Interrupt a write, retry, and compare completed outputs to a clean run. Reject stale results after input, model or reference changes. Publish per-sample status, exit codes and a cohort summary. |
| **0.5 · Somatic and native calling** | Users can distinguish BAM input, FASTQ pairs and native germline coverage. | Compare FASTQ through filtered calls on both published tumour-normal pairs, with the BAM boundary checked separately. Publish discrepancies. Rerun DeepVariant truth and determinism gates on each proposed platform, including HG003, which is outside DeepVariant's training data, a separate `chr20–22` score and contig accounting. |
| **0.6 · Single-cell and RNA variants** | Users can see how far the existing RNA comparisons generalize. | Add a second independent STARsolo dataset and compare barcodes, features, matrices and junctions. Run stock nf-core/rnavar on a full sample and report differences separately from the hand-run GATK comparison. Keep unsupported chemistries explicit. |
| **0.7 · Hardware coverage** | Users can choose a machine from measured requirements. | Publish real-device results and out-of-memory behavior for the proposed Metal and Spark profiles, plus one physical discrete CUDA configuration for native calling. Retest HIP on its stated scope. Publish CPU fallback tests. Promote only passing combinations. |
| **0.8 · New assay** | Deliver one additional useful output from a demand-backed workflow. | Select a candidate using the decision below. For ATAC-seq, compare filtered fragments and narrow peaks on two independent datasets against one pinned reference configuration. Publish excluded stages. If no candidate qualifies, document the decision and expand an existing workflow against a requested input instead. |
| **0.9 · Release candidate** | Integrators can test upgrades before committing to 1.0. | Freeze the proposed stable commands, defaults, output layouts, JSON schemas and exit codes. Replay previous fixtures and an interrupted cohort across the upgrade. Publish migration instructions, resource limits and outstanding incompatibilities. |
| **1.0 · Supported release** | A second operator can reproduce and maintain the supported set. | Independently reproduce the release matrix from distributed artifacts. Require passing germline GATK and bulk STAR/Salmon rows on declared hardware, at least one supported Metal row, and no unresolved silent data loss or wrong-result defects in scope. Publish the compatibility, deprecation and upstream-version policies. |

A failed comparison can close an investigation if the discrepancy is published. It cannot
promote the affected combination. If a 1.0 minimum misses its gate, delay 1.0.

## What to rebuild next

Estimate **effective share** as the fraction of target labs' sample runs that a *specific
configuration* could serve. For example, count only runs compatible with the proposed
aligner, library type, outputs and hardware. Count a sample once across overlapping wrappers.
Also report independent lab count so a single large cohort is visible.

The [nf-core FOSDEM 2026 overview, slide 9](https://archive.fosdem.org/2026/events/attachments/HVRAYF-nf-core/slides/266951/fosdem_20_f2zlynn.pdf#page=9)
lists rnaseq, atacseq, ampliseq, sarek, fetchngs and viralrecon among its most used
pipelines. It gives no run denominator or method breakdown. That is a shortlist for
interviews. It cannot establish the share of STAR/Salmon, BWA or any caller across labs.

| Order for investigation | Demand evidence | Expected return and what could change the order |
|---|---|---|
| **1. Sarek and bulk RNA depth** | Both on the shortlist. [A user request](https://github.com/Baremetal-Bioinformatics/bmb/issues/10) identifies reference layout as a barrier. | Existing comparisons make input flexibility and better diagnostics relatively cheap. Measure newly runnable samples, including custom references. Accepting a FASTA alone establishes no species-specific accuracy claim. |
| **2. Shared STAR on Metal** | Bulk RNA signal, with potential reuse in single-cell and RNA variants. Mac-specific volume unknown. | One implementation could help three workflows. Profile each first. Stop if transfer, memory or downstream costs erase the end-to-end gain. |
| **3. ATAC-seq, then reassess ChIP-seq** | ATAC-seq on the shortlist. Demand for this exact configuration and for ChIP-seq remains unknown. | [ATAC-seq](https://nf-co.re/atacseq/latest/) offers a BWA route with duplicate marking. Test reuse before estimating filtering and MACS2 costs. [ChIP-seq](https://nf-co.re/chipseq/docs/output) documents MACS3. Budget separately for version differences and controls. Exclude annotation and differential analysis from the first release. |
| **4. Alternative quantification or long-read mapping** | No comparable local volume yet for alevin-fry or minimap2. | Ask which missing output blocks adoption. A second quantifier can move up if it unlocks substantial volume. Long reads need a new reference suite and profiling before committing to an aligner. |
| **Defer a full fetchngs rebuild** | High nf-core visibility. | Measure download versus local processing time. Prefer accepting existing manifests if network time dominates. |

### Decision at each minor release

1. Collect voluntary aggregate counts for the last 90 days from target labs, including
   workflows outside nf-core. Record the denominator, lab count, source, date and missing
   fields. Use public workflow reports and issues to find candidates. Keep stars, downloads
   and citations separate from run counts.
2. For each candidate, measure the current end-to-end path and a bounded prototype on
   matched inputs and hardware. Estimate annual machine-hours saved per engineering week as
   **eligible annual runs × likely adoption fraction × hours saved per run ÷
   (build weeks + evidence weeks + first-year upkeep weeks)**. Annualize only representative
   periods. Include reference upgrades and each additional hardware gate in upkeep.
3. Publish low, central and high estimates with assumptions. For example, a hypothetical
   12,000 eligible runs × 25% adoption × 0.5 hours saved ÷ 10 weeks yields **150 machine-hours
   per engineering week**. A rarer method saving 3 hours on 2,000 runs at the same adoption
   breaks even at 10 weeks. Compare like hardware or convert to disclosed costs. Track
   operator time and newly enabled workloads separately.
4. Fund a full port only with a pinned comparator, redistributable test inputs or a public
   retrieval recipe, a named maintainer and a credible advantage over the next improvement
   to an existing path. When estimates overlap, run the cheapest experiment that could
   change the choice. Correctness fixes take priority regardless of volume.

## Turning milestones into issues

Use one tracking issue per release and the [agent task template](../.github/ISSUE_TEMPLATE/agent-task.md)
for each independently testable change. Start with the existing public queue.

| Work | Public issues | Completion evidence |
|---|---|---|
| 0.2 input checks | [caller flags](https://github.com/Baremetal-Bioinformatics/bmb/issues/13), [manifests](https://github.com/Baremetal-Bioinformatics/bmb/issues/14), [contigs](https://github.com/Baremetal-Bioinformatics/bmb/issues/15), [reference layout](https://github.com/Baremetal-Bioinformatics/bmb/issues/16) | Portable positive and negative fixtures, including the diagnostic and exit code |
| 0.2 hardware reporting | [worker](https://github.com/Baremetal-Bioinformatics/bmb/issues/17), [doctor](https://github.com/Baremetal-Bioinformatics/bmb/issues/18) | Show a forced failure and a real GPU run before accepting Metal evidence |
| 0.3 Metal experiments | [scratch memory](https://github.com/Baremetal-Bioinformatics/bmb/issues/19), [STAR seeds](https://github.com/Baremetal-Bioinformatics/bmb/issues/20) | Separate before/after measurements, unchanged outputs and fallback coverage for each change |

Follow the [factory workflow](AGENT-FACTORY.md). Use cloud CI for portable checks and
`needs-metal` for the local Mac. Arrange other hardware runs with a maintainer. Keep support
decisions and merges with humans. A draft PR records the commands, results and missing tests.

For each release, attach a table keyed by **workflow × method/version × input scope ×
machine/backend**. Include fixture digests, reference settings, comparator, accepted differences,
measured resources, repeat count, last passing commit and reproduction link. Publish failed
and untested rows too. Keep run-specific verification separate from release evidence.

- **Exact** requires the [reference gates](GATES.md) for the stated scope. Pin the sarek
  execution mode, including the Java versus Intel GKL distinction.
- **Gated** names the comparison and limits. For [native calling](adr/0001-two-gate-native-pipelines.md),
  require precision, recall and F1 on HG002 and on truth outside the model's training data, deterministic repeats and
  strict input, cache, model and flag checks.
- **Experimental** remains visible wherever hardware or input evidence is incomplete.
  Compilation alone cannot promote a GPU. Ship GPU optimizations only after beating the
  saturated CPU on the same machine and inputs.
