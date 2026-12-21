# bmb documentation

Start with [GETTING-STARTED.md](GETTING-STARTED.md). It covers building `bmb`, checking your
machine, a zero-download smoke test, and your first germline VCF.

## Use bmb

| Page | What it covers |
|---|---|
| [GETTING-STARTED.md](GETTING-STARTED.md) | Build, `doctor`, `bench --tier quick`, reference download, first run, troubleshooting |
| [pipelines/germline.md](pipelines/germline.md) | `bmb germline`: exact sarek germline (Track 1) and GIAB-gated native DeepVariant (Track 2) |
| [pipelines/longread.md](pipelines/longread.md) | `bmb longread`: DeepVariant models for PacBio HiFi and Nanopore BAMs (experimental, Track 2) |
| [pipelines/rnaseq.md](pipelines/rnaseq.md) | `bmb rnaseq`: nf-core/rnaseq 3.27.0 `star_salmon` (gated, documented residuals) |
| [pipelines/somatic.md](pipelines/somatic.md) | `bmb somatic`: sarek's Mutect2 tumour-normal chain (BAM chain exact; FASTQ pair mode experimental), and native DeepSomatic (experimental, Track 2) |
| [pipelines/scrnaseq.md](pipelines/scrnaseq.md) | `bmb scrnaseq`: nf-core/scrnaseq 4.2.0 STARsolo (exact on one dataset) |
| [pipelines/rnavar.md](pipelines/rnavar.md) | `bmb rnavar` and `bmb split-n-cigar`: RNA variant calling (gated against a hand-run GATK chain) |
| [RUNNING.md](RUNNING.md) | Germline output modes, hardware profiles, tuning and smaller machines |
| [VERIFY.md](VERIFY.md) | `bmb verify`: run sarek and `bmb` side by side on your own reads |
| [HIP.md](HIP.md) | The experimental AMD ROCm backend |
| [STATUS.md](STATUS.md) | What is exact, gated, experimental or unsupported, by pipeline and platform |
| [ROADMAP.md](ROADMAP.md) | Proposed release milestones and how we prioritize new toolchains |
| [EXIT-CODES.md](EXIT-CODES.md) | Process status codes for CLI orchestration |

## Check the claims

| Page | What it covers |
|---|---|
| [RESULTS.md](../RESULTS.md) | Every measurement, with dates, hardware and method |
| [REPRODUCE.md](../REPRODUCE.md) | Rerun the published results, with or without regenerating sarek goldens |
| [GATES.md](GATES.md) | What "identical" means at each stage boundary, and every normalization |
| [REFERENCE-VARIABILITY.md](REFERENCE-VARIABILITY.md) | How much sarek itself varies between runs and platforms |
| [community/README.md](../community/README.md) | Submit sealed evidence from your own hardware |
| [adr/0001-two-gate-native-pipelines.md](adr/0001-two-gate-native-pipelines.md) | The two-track contract: exact parity and science-gated native pipelines |

## How it is built

| Page | What it covers |
|---|---|
| [OVERVIEW.md](OVERVIEW.md) | Why exact reproduction, and a map of the crates |
| [METHODOLOGY.md](METHODOLOGY.md) | Source as spec, and gating every stage boundary |
| [KNOWLEDGE.md](KNOWLEDGE.md) | Exactness invariants, source gotchas, platform rules |
| [LEARNINGS.md](LEARNINGS.md) | Lessons from reimplementing sarek exactly and making it fast |
| [REFERENCE-SPEC.md](REFERENCE-SPEC.md) | What sarek actually does, behaviour by behaviour |
| [spec/](spec/) | Per-tool specifications: BWA, MarkDuplicates, BQSR, HaplotypeCaller, Mutect2, STAR and more |
| [FEATURECOUNTS.md](FEATURECOUNTS.md) · [SOLO-COUNT.md](SOLO-COUNT.md) | featureCounts and STARsolo counting notes |
| [validation/](validation/) · [research/](research/) · [strategy/](strategy/) | Validation records, research notes and design notes |
| [DIAG.md](DIAG.md) | `BMB_DIAG` memory-corruption diagnostics |
| [AGENT-FACTORY.md](AGENT-FACTORY.md) | Issue-driven coding agent workflow (Claude, Codex, Gemini) and local Metal worker |
