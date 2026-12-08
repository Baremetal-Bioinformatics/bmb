# Trim Galore 2.3.0 Specification

Authoritative source-derived specification for reimplementing **Trim Galore 2.3.0** (as invoked by `nf-core/rnaseq 3.27.0`) from scratch in Rust inside `new_omics`.

All algorithmic details, tie-breaks, formatting widths, edge cases, and upstream bugs below are verified directly against the pinned Trim Galore v2.3.0 Rust source tree and the `nf-core/rnaseq 3.27.0` golden runs (`rnaseq-r1` and `rnaseq-r2`) on the Spark.

---

## 1. Version, Provenance, and Reference Invocation

### 1.1 Upstream Source & Container

| Property | Verified Value |
|---|---|
| Tool & Version | Trim Galore `2.3.0` ("Oxidized Edition" — native Rust rewrite, single binary) |
| Upstream Repository | `https://github.com/FelixKrueger/TrimGalore` |
| Pinned Tag & Commit | Tag `v2.3.0`, commit `c6528e54512e0e388a392d36475291bcbf0eb0dd` (2026-06-27) |
| Cargo Package | `trim-galore = "2.3.0"`, binary `trim_galore`, Rust edition `2024`, MSRV `1.88`, `GPL-3.0-only` |
| Reference Container | `community.wave.seqera.io/library/trim-galore:2.3.0--41c957a42f06d443` (`linux/arm64`) |
| Container Digest | `sha256:1bc0166e88742214877e8edf3ed3d5427ede760ace2f97825b609758f174df73` |
| Container Binary Banner | `Trim Galore v2.3.0` / `unknown — linux/aarch64 — built 2026-06-27T16:19:34Z` (`build.rs:61-71`) |
| `.command.env` Version | `nxf_out_eval_39=2.3.0` |
| External Tools in Container | **None** — no `cutadapt`, no `fastqc`, no `java`, no `perl` in `$PATH`. Both adapter trimming and FastQC are compiled into `/opt/conda/bin/trim_galore`. |
| Bundled FastQC Crate | `fastqc-rust = "=1.0.1"` (`Cargo.toml:42`, checksum `f6543746fca2a17af70ee607cfd035f5345a426072bc45518ebf1e4f1ad1c6ae`) |
| Compression Crates (ref) | `flate2 = "1.1"` (`zlib-rs`), `gzp = "2"` (`deflate_rust`), default gzip level `1` (`src/fastq.rs:28`) |

### 1.2 Reference Command (`nf-core/rnaseq 3.27.0`)

Captured from `~/omics/runs/expr-decision/rnaseq-r1/work/2b/aba7a3a0f9e44d7a6bdeb2bdd8edeb/.command.sh`:

```sh
ln -s ERR188140_20M_1.fastq.gz NA12716_20M_trimmed_1.fastq.gz
ln -s ERR188140_20M_2.fastq.gz NA12716_20M_trimmed_2.fastq.gz
trim_galore \
    --fastqc_args '-t 8' \
    --cores 4 \
    --paired \
    --gzip \
    NA12716_20M_trimmed_1.fastq.gz \
    NA12716_20M_trimmed_2.fastq.gz
```

Observed Spark execution metrics (`.command.trace` on 20M × 75 bp paired-end reads, including post-trim FastQC on both mates):
- Wall time: `73,767 ms` (~73.8 s), peak RSS: `82,440 KiB` (~80.5 MiB)
- Inputs: 20,000,000 pairs (`1,500,000,000 bp` per mate)
- Outputs:
  - `NA12716_20M_trimmed_1_val_1.fq.gz` (`1,643,337,419 B`, 19,819,447 reads)
  - `NA12716_20M_trimmed_2_val_2.fq.gz` (`1,639,752,340 B`, 19,819,447 reads)
  - `NA12716_20M_trimmed_1.fastq.gz_trimming_report.txt` (`3,051 B`) & `.json` (`3,480 B`)
  - `NA12716_20M_trimmed_2.fastq.gz_trimming_report.txt` (`3,408 B`) & `.json` (`3,463 B`)
  - `NA12716_20M_trimmed_1_val_1_fastqc.{zip,html}` & `NA12716_20M_trimmed_2_val_2_fastqc.{zip,html}`

### 1.3 Resolved Effective Parameters for the Reference Command

From `src/cli.rs:38-395`, `src/cli.rs:746-787`, and `src/main.rs:187, 504-629`:

| Parameter | CLI Flag / Default | Effective Value | Source |
|---|---|---|---|
| Quality cutoff | `-q` / `--quality` (default `20`) | `20` | `cli.rs:44-45` |
| Phred offset | `--phred33` (default) / `--phred64` | `33` | `cli.rs:777-779` |
| Error rate | `-e` / `--error_rate` (default `0.1`) | `0.1` | `cli.rs:88-89` |
| Stringency (min overlap) | `--stringency` (default `1`) | `1` | `cli.rs:92-93` |
| Min length | `--length` (default `20`, or `18` if smallRNA) | `20` | `main.rs:504-511` |
| Max length | `--max_length` | `None` | `cli.rs:103-104` |
| Max N filter | `--max_n` | `None` | `cli.rs:109-110` |
| Adapter rounds | `-n` / `--times` (default `1`) | `1` | `cli.rs:326-327` |
| Unpaired rescue lengths | `--length_1` / `--length_2` (default `35`) | `35` / `35` | `cli.rs:224-229` |
| Retain unpaired | `--retain_unpaired` | `false` | `cli.rs:220-221` |
| Adapter(s) | auto-detect on R1 | `Illumina` (`AGATCGGAAGAGC`) | `main.rs:690-703` |
| Poly-G trimming | auto-detect on R1 (unless `--poly_g`/`--no_poly_g`) | `false` (`100 <= 100`) | `main.rs:550-586` |
| Poly-A / NextSeq / RRBS / Trim-N / Clips | all default `false` / `None` | disabled | `cli.rs` |
| Gzip output | `--gzip` is deprecated no-op (`cli.rs:746-750`); output mirrors `input[0]` `.gz` extension unless `--dont_gzip` | `true`, level `1` | `main.rs:187`, `io.rs:19-21`, `fastq.rs:28` |
| Worker threads | `--cores 4` | `4` (routes to `parallel.rs`) | `main.rs:947` |
| FastQC | `--fastqc_args '-t 8'` implies `--fastqc` | `fastqc-rust` with `threads = 8` | `main.rs:1169`, `fastqc.rs:33-102` |

### 1.4 Source Ledger

All line numbers below refer to `FelixKrueger/TrimGalore` tag `v2.3.0` (`c6528e54512e0e388a392d36475291bcbf0eb0dd`):

| Component | Source File & Lines |
|---|---|
| CLI flags, defaults, validation | `src/cli.rs:38-788` |
| Orchestration, auto-detect thresholds, report writing | `src/main.rs:116-1960` |
| Adapter presets, auto-detection, poly-G scan | `src/adapter.rs:10-295` |
| BWA quality trimming, NextSeq, homopolymer poly-A/G | `src/quality.rs:22-174` |
| Myers prefilter, semi-global DP, backtrace | `src/alignment.rs:24-389` |
| Single-read trim pipeline & serial PE/SE loops | `src/trimmer.rs:14-624` |
| Length / max-length / max-N filters | `src/filters.rs:19-144` |
| Parallel worker pool, batching, **unpaired-counter bug** | `src/parallel.rs:33-770` |
| FASTQ parsing, record formatting, `trim_ns`, clipping | `src/fastq.rs:28-582` |
| Output & report file naming | `src/io.rs:19-314` |
| Text (Cutadapt-compatible) & JSON report formatting | `src/report.rs:9-1231` |
| Bundled `fastqc-rust` invocation & flag translation | `src/fastqc.rs:33-102` |

---

## 2. Adapter and Poly-G Auto-Detection

Source: `src/adapter.rs:35-294`, `src/main.rs:549-593, 640-704`.

### 2.1 Input Scanned and Sample Size (Off-by-One Quirk)

When no explicit adapter (`-a`) or preset (`--illumina`, `--nextera`, `--small_rna`, `--stranded_illumina`, `--bgiseq`) is given, `autodetect_adapter()` opens **only the first input file** (R1 in paired-end mode; per-pair R1 when multiple pairs are given on the CLI, `main.rs:426`) and scans sequentially from record 1 up to `MAX_SCAN_READS = 1_000_000` (`adapter.rs:84`).

**Exact loop quirk (`adapter.rs:134-151`)**:
```rust
while let Some(record) = reader.next_record()? {
    reads_scanned += 1;
    if reads_scanned >= max_scan {
        break;
    }
    // ... probe adapters and poly-G on `record.seq` ...
}
```
Because `reads_scanned` is incremented and checked **before** probing `record.seq`:
- On any input with `>= 1,000,000` reads, the loop probes the **first 999,999 reads** and stops on read 1,000,000 without inspecting it, while returning `reads_scanned = 1_000_000`.
- On inputs with `< 1,000,000` reads, all reads are probed and `reads_scanned` equals the total read count.
- (Contrast: the standalone `detect_poly_g()` at `adapter.rs:267-283`—used only when an adapter was explicitly specified—checks `if reads_scanned >= MAX_SCAN_READS { break; }` *after* probing, so it inspects all 1,000,000 reads.)

Our implementation must preserve this exact `reads_scanned` increment-before-break boundary in `autodetect_adapter` so counts and the poly-G threshold match identically.

### 2.2 Probe Set and Matching Rule

Four canonical adapters are probed in fixed index order (`adapter.rs:36-64, 123-128`):

| Index | Preset Name | R1 Probe Sequence | Length | R2 Sequence | Notes |
|---:|---|---|---:|---|---|
| 0 | `Illumina` | `AGATCGGAAGAGC` | 13 bp | `None` (uses R1) | Tie-break & zero-match fallback |
| 1 | `Nextera` | `CTGTCTCTTATA` | 12 bp | `None` (uses R1) | |
| 2 | `smallRNA` | `TGGAATTCTCGG` | 12 bp | `Some("GATCGTCGGACT")` | Lowers default `--length` to `18` (`main.rs:505-507`) |
| 3 | `BGI/DNBSEQ` | `AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA` | 32 bp | `Some("AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG")` | Added in v2.x |

`Stranded Illumina` (`ACTGTCTCTTATA`) is intentionally excluded from auto-detection (`adapter.rs:120-122`).

For each scanned read, each of the 4 adapters is tested independently via exact case-sensitive byte substring match (`contains_subsequence`, `adapter.rs:287-294`):
- `haystack.windows(needle.len()).any(|w| w == needle)`.
- Sequences are **not** uppercased on FASTQ read (`fastq.rs:371, 405`), so matching is strictly uppercase ASCII.
- No mismatches, indels, or partial end-overlaps are allowed during auto-detection.
- A single read containing multiple adapter substrings increments **all** matching counters (no `break`).

### 2.3 Winner Selection, Tie-Breaking, and Fallback

1. **Winner (`adapter.rs:161-170`)**: Maximum count across indices `0..4`. On exact count ties, the **lower index wins** (`i_b.cmp(i_a)`):
   $$\text{Illumina (0)} \succ \text{Nextera (1)} \succ \text{smallRNA (2)} \succ \text{BGI/DNBSEQ (3)}.$$
2. **Zero-match fallback (`adapter.rs:205-209`)**: If all 4 counts are 0, index 0 (`Illumina`, `AGATCGGAAGAGC`) wins by the same tie-break rule.
3. **Suppression (`--consider_already_trimmed T`, `adapter.rs:192-227`)**: If `winner_count <= T` (inclusive), adapter trimming is suppressed (adapter sequence set to `""`, quality trimming still runs).

**Golden Spark verification** (`NA12716_20M_trimmed_1.fastq.gz`, `.command.err`):
```text
Using Illumina adapter for trimming (count: 710). Second best hit was smallRNA (count: 5).
Adapter: Illumina (AGATCGGAAGAGC)
```

### 2.4 Piggybacked Poly-G Auto-Detection

During the same 999,999-read scan (`adapter.rs:148-150, 241-257`), every scanned read is tested with `has_trailing_poly_g(seq, 10)`:
- Returns `true` iff `seq.len() >= 10` and the last 10 bytes are all literal uppercase `b'G'` (strict: zero mismatches allowed).

Activation rule (`main.rs:550-586`):
- `--poly_g` forces `true`; `--no_poly_g` forces `false`.
- Otherwise:
  ```rust
  let threshold = (reads_scanned / 10_000).max(10);
  let poly_g_enabled = poly_g_count > threshold; // STRICT '>'
  ```
- For `reads_scanned = 1_000_000`, `threshold = 100`, so poly-G trimming turns on iff `poly_g_count >= 101`.

**Critical golden boundary observation** (`NA12716_20M_trimmed_1.fastq.gz`, `.command.err`):
```text
Poly-G trimming: not enabled (auto-detection found 100 of 1000000 reads (0.01%) with poly-G tails — below threshold). To force-enable: --poly_g
```
On the actual `NA12716_20M` golden dataset, `poly_g_count == 100 == threshold`! Using `>=` instead of strict `>` (or scanning the 1,000,000th read if it happened to end in 10 Gs) would erroneously enable poly-G trimming on the golden dataset.

---

## 3. Quality Trimming and Per-Read Pipeline Order

Source: `src/quality.rs:22-174`, `src/trimmer.rs:89-288`, `src/fastq.rs:75-137`.

### 3.1 Standard 3'-End Quality Trimming (BWA / Cutadapt Algorithm)

`quality_trim_3prime(qualities: &[u8], cutoff: u8, phred_offset: u8) -> usize` (`quality.rs:22-51`):
- Runs iff `config.quality_cutoff > 0` (`trimmer.rs:92`).
- Returns `new_len` (number of 5' bases to keep); empty input returns `0`.
- Exact algorithm (matches BWA `bwa_trim_read` and Cutadapt `quality_trim_index`):
  ```rust
  let mut max_sum: i64 = 0;
  let mut running_sum: i64 = 0;
  let mut trim_pos = qualities.len();

  for i in (0..qualities.len()).rev() {
      let q = qualities[i].saturating_sub(phred_offset) as i64;
      running_sum += (cutoff as i64) - q;
      if running_sum < 0 {
          break;
      }
      if running_sum > max_sum {
          max_sum = running_sum;
          trim_pos = i;
      }
  }
  if max_sum > 0 { trim_pos } else { qualities.len() }
  ```
- **Tie-breaking**: Strict `>` (`running_sum > max_sum`). A base with `q == cutoff` contributes `0` to `running_sum` and does **not** advance `trim_pos`; ties keep the less aggressive (rightmost) trim position.
- **Early termination**: As soon as `running_sum < 0`, the loop breaks immediately (note: `running_sum == 0` does **not** break).
- **Underflow safety**: `qualities[i].saturating_sub(phred_offset)` clamps any byte `< phred_offset` to `q = 0`.
- **Handling of `N` bases**: `quality_trim_3prime` inspects **only** `record.qual`, never `record.seq`. An `N` base is trimmed or retained strictly according to its Phred quality score.
- Both `record.seq` and `record.qual` are truncated to `trim_pos`, and `quality_trimmed_bp = len_before_quality - record.seq.len()`.

**Golden Spark totals**:
- R1 quality-trimmed bases: `13,585,018 bp` (`0.9%` of `1,500,000,000 bp`)
- R2 quality-trimmed bases: `28,920,127 bp` (`1.9%` of `1,500,000,000 bp`)

### 3.2 NextSeq / 2-Colour Quality Trimming Variant (Not Active in Default Run)

`quality_trim_3prime_nextseq` (`quality.rs:61-96`, activated by `--nextseq <Q>`):
- Identical to `quality_trim_3prime` except when `sequence[i] == b'G'` (uppercase only), `q` is set to `(cutoff as i64) - 1`, so each `G` contributes `+1` (not `+cutoff`) to `running_sum`.

### 3.3 Homopolymer Trimming: Poly-A / Poly-G (Not Active in Default Run)

`homopolymer_trim_index(sequence: &[u8], target_3prime: u8, revcomp: bool) -> usize` (`quality.rs:111-174`):
- If `sequence.len() < 3`, no trimming (`0` for 5', `n` for 3').
- Scans from 3' end (`revcomp == false`, target `b'A'` or `b'G'`) or 5' end (`revcomp == true`, complement `b'T'` or `b'C'`):
  - Match: `score += 1`; mismatch: `score -= 2; errors += 1`.
  - Updates `best_score` and `best_index` iff `score > best_score && errors * 5 <= scanned_len` (strict `>`, max 20% error rate).
  - Ignores trimmed tails/heads strictly shorter than `3 bp`.
- **Asymmetry**: `--poly_a` trims 3' poly-A on R1/SE and 5' poly-T on R2 (`trimmer.rs:197-214`). `--poly_g` (explicit or auto-detected) trims **3' poly-G on BOTH R1 and R2** (`trimmer.rs:227-234`, issue #321).

### 3.4 Exact Per-Read Processing Order

Executed independently on R1 (`is_r2 = false`) and R2 (`is_r2 = true`) in `trim_read()` (`trimmer.rs:89-288`):

1. **Quality trimming** (`trimmer.rs:91-109`): 3' BWA (or NextSeq if `--nextseq`) if `quality_cutoff > 0`. Records `quality_trimmed_bp`.
2. **Adapter trimming** (`trimmer.rs:111-157`): up to `config.times` rounds (default `1`) of best-of-N 3' adapter matching on the post-quality-trimmed sequence.
   - *Checkpoint*: `bp_after_cutadapt = record.seq.len()` (`trimmer.rs:163`). *(See §6.4 for serial vs parallel accounting nuance.)*
3. **RRBS trimming** (`trimmer.rs:165-192`, only if `--rrbs`): non-directional 5' 2 bp clip on `CAA`/`CGA` else 3' 2 bp trim if `had_adapter` (when `len > 2`); directional 3' 2 bp trim on R1/SE if `had_adapter` and `len >= 2` (R2 gets auto `--clip_r2 2` in step 7).
4. **Poly-A / Poly-T trimming** (`trimmer.rs:196-214`, only if `--poly_a` and `!record.is_empty()`).
5. **Poly-G trimming** (`trimmer.rs:226-234`, only if `config.poly_g` and `!record.is_empty()`): 3' poly-G on both R1 and R2.
6. **End N-trimming** (`trimmer.rs:241-243`, only if `config.trim_n && !config.rrbs`): strips all leading and trailing `b'N'` / `b'n'` (`fastq.rs:115-137`).
7. **Fixed clipping** (`trimmer.rs:246-275`):
   - 5' clip (`clip_r1` / `clip_r2`): only applied if `n > 0 && record.seq.len() > n` (**strictly** greater; if `len <= n`, no-op! `fastq.rs:84-93`).
   - 3' clip (`three_prime_clip_r1` / `three_prime_clip_r2`): only applied if `n > 0 && record.seq.len() > n` (`fastq.rs:97-107`).
   - If `--rename`, appends `:clip5:<seq>` / `:clip3:<seq>` to `record.id` (before first `\t` if present, `fastq.rs:148-156`).

---

## 4. Adapter Trimming Algorithm

Source: `src/alignment.rs:24-389`, `src/trimmer.rs:111-157`.

### 4.1 Semi-Global Dynamic Programming Formulation

`find_3prime_adapter(read: &[u8], adapter: &[u8], max_error_rate: f64, min_overlap: usize) -> Option<AdapterMatch>` (`alignment.rs:54-169`):

- Immediate `None` if `read.is_empty() || adapter.is_empty() || min_overlap == 0`.
- Let $n = |\text{read}|$, $m = |\text{adapter}|$.
- DP table `dp[0..=m][0..=n]` (unit-cost edit distance):
  - **Row 0 (free read prefix skip)**: `dp[0][j] = 0` for all $0 \le j \le n$. This allows the adapter to start at **any** position in the read (both internal full matches and 3'-end partial matches).
  - **Column 0 (leading adapter deletions)**: `dp[i][0] = i` for all $1 \le i \le m$.
  - **Recurrence** for $i = 1..m$, $j = 1..n$ (`alignment.rs:89-97`):
    $$\text{cost\_sub} = \begin{cases} 0 & \text{if } \text{adapter}[i-1] = \text{read}[j-1] \\ 1 & \text{otherwise} \end{cases}$$
    $$\text{dp}[i][j] = \min\Big(\text{dp}[i-1][j-1] + \text{cost\_sub},\; \text{dp}[i-1][j] + 1,\; \text{dp}[i][j-1] + 1\Big)$$
- **Character matching & `N` bases**: Strict raw byte equality (`adapter[i-1] == read[j-1]`).
  - There are **no** IUPAC wildcards and **no** case folding.
  - An `N` base in the read mismatches every `A`/`C`/`G`/`T` base in the adapter with edit cost `1`.
  - An `N` base in the adapter only matches literal `N` in the read (cost `0`), and mismatches `A`/`C`/`G`/`T` (cost `1`).

### 4.2 Integer Error Budget

Computed once per call using fixed-point integer scaling (`alignment.rs:110-111, 143, 277-278, 379`):
```rust
let rate_x_million: u64 = (max_error_rate * 1_000_000.0).round() as u64;
let max_errors = ((len as u64 * rate_x_million) / 1_000_000) as usize;
```
For `-e 0.1` (`rate_x_million = 100_000`) and Illumina universal adapter `AGATCGGAAGAGC` ($m = 13$):
- Overlaps `1..=9 bp`: `max_errors = 0` (exact match required)
- Overlaps `10..=13 bp`: `max_errors = 1` (at most 1 substitution, insertion, or deletion)

### 4.3 Backtrace Tie-Break Priority

`backtrace_start(&dp, adapter, read, mut i, mut j) -> usize` (`alignment.rs:177-207`) walks from `(i, j)` back to row `0`, returning the resulting column `j` as `read_start`. At each step while `i > 0`, the **first** matching condition is taken:

1. **Diagonal (match / mismatch)**: if `j > 0 && dp[i][j] == dp[i - 1][j - 1] + cost` $\implies$ `(i - 1, j - 1)`.
2. **Deletion (gap in read)**: else if `dp[i][j] == dp[i - 1][j] + 1` $\implies$ `(i - 1, j)`.
3. **Insertion (gap in adapter)**: else if `j > 0 && dp[i][j] == dp[i][j - 1] + 1` $\implies$ `(i, j - 1)`.

### 4.4 Candidate Selection and Tie-Breaking

Two candidate matches are computed from the same DP matrix:

1. **Full adapter match (`best_full`, `alignment.rs:112-137`)** — scans the last row `dp[m][j]` for `j` in `1..=n` **left-to-right**:
   - Picks the **first (leftmost)** `j` where `dp[m][j] <= max_errors(m)` and immediately `break`s.
   - Recovers `read_start = backtrace_start(&dp, adapter, read, m, j)`.
   - Corrects trailing-deletion error inflation via `natural_end = read_start + m`:
     - `errors = if natural_end <= n && dp[m][natural_end] <= max_errors(m) { dp[m][natural_end].min(dp[m][j]) } else { dp[m][j] }`
     - `read_end = if natural_end <= n && dp[m][natural_end] <= dp[m][j] { natural_end } else { j }`
   - Sets `overlap = m`.
   - *Subtlety 1*: Because `j` scans from `1..=n` with `max_errors(m) >= 1`, an exact match at `read[s..s+m]` is first detected at `j = s + m - 1` (via 1 trailing deletion), whose backtrace recovers `read_start = s`, and the `natural_end` correction restores `errors = 0, read_end = s + m`. Similarly, a match with a leading adapter deletion can trigger at `j = m - 1` with `read_start = 0`.
   - *Subtlety 2*: `best_full` does **not** check `m >= min_overlap` (irrelevant for `--stringency 1`, but noteworthy if `--stringency > m`).
   - *Subtlety 3*: An earlier valid match with 1 error beats a later exact 0-error match (leftmost wins, maximizing trimming).

2. **Partial 3' match (`best_partial`, `alignment.rs:139-154`)** — scans the last column `dp[i][n]` for `i` in `(min_overlap..=m.min(n)).rev()` **top-to-bottom (longest overlap first)**:
   - Picks the **first (longest)** `i` where `dp[i][n] <= max_errors(i)` and immediately `break`s.
   - Recovers `read_start = backtrace_start(&dp, adapter, read, i, n)`.
   - Sets `read_end = n`, `overlap = i`, `errors = dp[i][n]`.
   - With `--stringency 1` (`min_overlap = 1`), any read ending in `b'A'` (the first base of `AGATCGGAAGAGC`) that has no longer/earlier match hits `i = 1, dp[1][n] = 0 <= 0` and trims 1 bp! On `NA12716_20M`, this accounts for `4,531,292` R1 reads and `4,536,741` R2 reads (~22.7% of all reads).

3. **Full vs Partial Tie-Break (`alignment.rs:158-168`)**:
   - If both `best_full` ($f$) and `best_partial` ($p$) exist:
     - If `f.read_start <= p.read_start`, return `f` (smaller `read_start` wins; **full wins ties**).
     - Else return `p`.

4. **Multi-Adapter & Multi-Round Rules (`trimmer.rs:120-155`)**:
   - For each round `0..config.times`:
     - Stop if `record.is_empty()`.
     - Run `find_3prime_adapter` for each non-empty adapter in list order (`adapters_r2` on R2 if non-empty, else `adapters`).
     - Replace `best` iff `m.read_start < prev.read_start` (strictly smaller `read_start` wins; **ties keep the earlier adapter in list order**).
     - If a match `(idx, m)` is found:
       - `trim_len = record.seq.len() - m.read_start` (total bases removed from `m.read_start` to the current 3' end — **includes any bases downstream of an internal adapter match**).
       - `record.truncate(m.read_start)` (truncates both `seq` and `qual`).
       - Record `(idx, trim_len)` in `adapter_matches`.
     - Else `break` (no further rounds).

### 4.5 Myers' Bit-Parallel Conservative Prefilter

Source: `src/alignment.rs:260-389`.
- Runs before DP allocation/fill when `1 <= m <= 64` and `n > 0`.
- Encodes pattern character masks `peq[256]` as `u64`, initializes `pv = m_mask`, `mv = 0`, `score = m`, `min_score = m`, and performs the approximate-matching (free read prefix skip: `ph = (ph << 1) & m_mask`, `mh = (mh << 1) & m_mask`, **no `| 1`**) Myers (1999) / Hyyrö (2001) step for every read byte.
- Can prove no match exists (`return true`, skipping scalar DP) iff **both**:
  1. `min_score > max_errors(m)` (no full match in row `m`), AND
  2. Reconstructing `dp[i][n]` from final `(pv, mv)` starting at `cur = 0` (`dp[0][n] = 0`) finds `cur > max_errors(i)` for every `i` in `min_overlap..=m.min(n)` (no partial match in column `n`).
- Strictly conservative: mathematically equivalent to running the scalar DP on all reads; skips scalar DP on ~60–67% of reads with zero impact on output bytes.

---

## 5. Paired-End Validation and Output Formatting

Source: `src/filters.rs:48-144`, `src/trimmer.rs:407-624`, `src/parallel.rs:448-634`, `src/fastq.rs:53-71, 354-420`, `src/io.rs:146-314`.

### 5.1 Paired-End Filter Order and Drop Condition

For each `(r1, r2)` pair read in lockstep (EOF mismatch between R1 and R2 is a hard error):

1. **`--discard_untrimmed` (`parallel.rs:502`, `trimmer.rs:519`)**:
   - If enabled and `!res_r1.had_adapter && !res_r2.had_adapter`: drop pair (`pairs_removed += 1`, `discarded_untrimmed += 1` on both mates). *(Not active in default run.)*
2. **N-content filter (`--max_n`, `filters.rs:82-86, 130-144`)**:
   - If enabled and either mate is empty OR `n_count > max` (when `max_n >= 1.0`) OR `n_count as f64 / len as f64 > max_frac` (when `max_n < 1.0`): drop entire pair (`TooManyN`, no unpaired rescue). *(Not active in default run.)*
3. **Minimum length filter (`--length 20`, `filters.rs:100-108`)**:
   - `r1_short = r1.len() < length_cutoff` (`< 20`)
   - `r2_short = r2.len() < length_cutoff` (`< 20`)
   - If `r1_short || r2_short`: drop the pair (`TooShort`), and compute rescue flags `r1_ok = r1.len() >= unpaired.r1` (`35`) and `r2_ok = r2.len() >= unpaired.r2` (`35`).
   - Increments `pair_stats.pairs_removed += 1`, `stats_r1.too_short += 1`, `stats_r2.too_short += 1`.
4. **Maximum length filter (`--max_length`, `filters.rs:111-115`)**:
   - If enabled and `r1.len() > max || r2.len() > max`: drop entire pair (`TooLong`). *(Not active in default run.)*
5. **Pass (`filters.rs:117`)**:
   - Write both `r1` and `r2` to `*_val_1.fq[.gz]` and `*_val_2.fq[.gz]`, increment `reads_written += 1` and `total_bp_written += r.seq.len()` on each mate.

### 5.2 Upstream Bug in `--cores > 1` Unpaired Counter Accounting (MUST MATCH)

Compare the serial path (`src/trimmer.rs:580-591`) against the parallel path (`src/parallel.rs:535-545`) when a pair hits `PairFilterResult::TooShort { r1_ok, r2_ok }`:

- **Serial (`--cores 1`)**: Increments `pair_stats.r1_unpaired` / `r2_unpaired` **only** when `unpaired_r1` / `unpaired_r2` writer is `Some` (i.e., `--retain_unpaired` was passed).
- **Parallel (`--cores > 1`, including nf-core/rnaseq's `--cores 4`)**: `classify_paired` unconditionally executes:
  ```rust
  if r1_ok { pair_stats.r1_unpaired += 1; }
  if r2_ok { pair_stats.r2_unpaired += 1; }
  ```
  **even when `--retain_unpaired` is `false`!** No `*_unpaired_{1,2}.fq.gz` files are created or written, yet `pair_stats.r1_unpaired` and `pair_stats.r2_unpaired` are non-zero and are emitted in:
  - `*_2.fastq.gz_trimming_report.txt` (`Unpaired read 1 kept: 108,380` / `Unpaired read 2 kept: 4,517`)
  - Both `*_1` and `*_2` `*_trimming_report.json` (`"r1_unpaired": 108380`, `"r2_unpaired": 4517`).

Our implementation must reproduce this exact counting behavior when emulating `--cores > 1` (and gate it on `retain_unpaired || cores > 1`) so that the text and JSON reports are byte-identical to Trim Galore 2.3.0.

### 5.3 Output Record Formatting & Naming

- **FASTQ record layout (`fastq.rs:53-71`)**:
  ```text
  <id>\n
  <seq>\n
  +\n
  <qual>\n
  ```
  - Line 1 (`id`): preserved verbatim from input line 1 with trailing `\r`/`\n` stripped (retains leading `@` and any space-separated description, e.g., `@ERR188140.72185641 HWI-ST0310R:313:D0GM8ACXX:6:2305:13318:191248/1`).
  - Line 3: **always** bare `+\n`; any read ID or text after `+` in the input FASTQ is discarded (`fastq.rs:373-377`).
  - Line endings: always Unix LF (`\n`).
  - Example verified on the Spark (`NA12716_20M_trimmed_1.fastq.gz` read 1 -> `NA12716_20M_trimmed_1_val_1.fq.gz` read 1):
    - Raw: `...CCACCATCATAG` (75 bp, qual `...CDEDEDDC`) -> trailing `AG` matches `AGATCGGAAGAGC[0..2]` (`overlap=2, errors=0`) -> Trimmed: `...CCACCATCAT` (73 bp, qual `...CDEDED`).
    - Raw read 2: `...ACCAGGAAAAGAAGCAG` (75 bp, trailing 11 bases `#` = Q2) -> quality-trimmed 11 bp -> Trimmed: `...ACCAGG` (64 bp).
- **Output file naming (`io.rs:146-314`)**:
  - Strip suffix in order: `.fastq.gz`, `.fq.gz`, `.fastq`, `.fq` (fallback: strip `.gz` then `file_stem()`).
  - Paired-end outputs: `<stem1>_val_1.fq.gz` and `<stem2>_val_2.fq.gz` (or `.fq` if uncompressed).
  - Report outputs: `<input_basename>_trimming_report.txt` and `<input_basename>_trimming_report.json` (uses full input basename including `.fastq.gz`, NOT the stripped stem!).
- **Compression framing (`parallel.rs:331-381`, `fastq.rs:28`)**:
  - Each 4,096-pair batch is compressed independently into one RFC 1952 gzip member (default level 1) and written in strict batch sequence order `0, 1, 2, ...`.
  - **Decompressed FASTQ gate**: 100% byte-identical decompressed stream (`gzip -dc`) to `NA12716_20M_trimmed_{1,2}_val_{1,2}.fq.gz` (exact records, exact read order). Compressed `.gz` container bytes are not gated because Trim Galore uses `zlib-rs` level 1 multi-member blocks while `nomics-io` uses its own deflate/BGZF encoder.

---

## 6. Trimming Report Outputs (`*.txt` and `*.json`)

Source: `src/report.rs:188-1231`, `src/main.rs:1882-1960`.

### 6.1 Text Reports (`*_trimming_report.txt`)

Written for both R1 and R2 by `write_paired_reports()` (`main.rs:1921-1934`) calling:
1. `write_report_header` (`report.rs:189-300`)
2. `write_cutadapt_compatible_section` (`report.rs:516-652`)
3. `write_run_footer` (`report.rs:655-731`)
4. **R2 only (`idx == 1`)**: `write_pair_validation_stats` (`report.rs:403-457`)

*(Note: `report::write_run_stats` at `report.rs:303-400` is dead code unused by `main.rs`.)*

#### Exact Formatting Rules (`report.rs`)

- **Comma-formatted integers (`format_number`, `report.rs:1220-1231`)**: standard 3-digit comma grouping (`20,000,000`, `1,500,000,000`). Used in `=== Summary ===` and `=== Paired-end validation ===`. **Not** used in `=== Adapter N ===` or `RUN STATISTICS`.
- **Percentages (`percentage`, `report.rs:1212-1218`)**: `if total == 0 { 0.0 } else { part as f64 / total as f64 * 100.0 }`, formatted using Rust's `{:.1}` (half-to-even) in `=== Summary ===` and `RUN STATISTICS`, and `{:.2}` in `=== Paired-end validation ===`.
- **Exact field alignment in `=== Summary ===` (`report.rs:558-609`)**:
  ```text
  Total reads processed:           {:>10}
  Reads with adapters:             {:>10} ({:.1}%)
  Reads written (passing filters): {:>10} ({:.1}%)

  Total basepairs processed:   {:>12} bp
  Quality-trimmed:             {:>12} bp ({:.1}%)
  Total written (filtered):    {:>12} bp ({:.1}%)
  ```
  - **Pre-length-filter Cutadapt semantics**: `Reads written (passing filters)` is `total_reads - discarded_untrimmed` (`20,000,000 (100.0%)` in the golden, **not** `19,819,447`!), and `Total written (filtered)` is `total_bp_after_trim` (`1,472,820,406 bp (98.2%)` for R1, `1,460,901,331 bp (97.4%)` for R2 — **before** paired length filtering!).
- **Exact `=== Adapter 1 ===` section (`report.rs:612-649`)**:
  - `No. of allowed errors:` groups `len in 1..=adapter.len()` by `(len as f64 * error_rate).floor() as usize`, joined by `"; "` (for Illumina 13 bp, `e = 0.1`: `1-9 bp: 0; 10-13 bp: 1`).
  - `Overview of removed sequences` TSV columns: `length\tcount\texpect\tmax.err\terror counts`.
  - Emits one row for every `length >= 1` with `count > 0` in ascending order:
    - `length`: total bases trimmed by adapter removal (`seq_len_before_adapter - m.read_start`, up to read length `75`!).
    - `count`: number of adapter-trim events of that length.
    - `expect`: `total_reads as f64 / 4f64.powi(length as i32)`, formatted `{:.1}`.
    - `max.err`: `(length as f64 * error_rate).floor() as usize` — **computed on `length`, NOT capped at `adapter.len()`** (e.g., at `length = 75`, `max.err = 7`!).
    - `error counts`: literally repeats `count` (single integer, not broken down by 0/1/2 errors).
  - Followed by two blank lines (`writeln!(w)?; writeln!(w)?;`).
- **Exact `RUN STATISTICS` footer (`report.rs:655-731`)**:
  - Unformatted integers, literal `\t` before counts, `{:.1}%` percentages, unconditional emission of all 3 filter lines (`too_short`, `too_long`, `too_many_n`), followed by one trailing blank line.
- **Exact `=== Paired-end validation ===` section (R2 `.txt` only, `report.rs:403-457`)**:
  ```text
  === Paired-end validation ===

  Number of sequence pairs analysed:  {:>10}

  Number of sequence pairs removed because at least one read was shorter than the length cutoff ({:.2}%):
                               {:>10}
  Number of pairs removed for N content ({:.2}%):
                               {:>10}

  Unpaired read 1 kept:        {:>10}
  Unpaired read 2 kept:        {:>10}

  ```
  - The `Unpaired read {1,2} kept:` block is emitted iff `r1_unpaired > 0 || r2_unpaired > 0` (which triggers on `--cores > 1` even without `--retain_unpaired`, §5.2).
  - Note: the percentage for the "shorter than the length cutoff" line uses `stats.pairs_removed` (total removed pairs, not just too-short pairs, `report.rs:418`).

### 6.2 JSON Reports (`*_trimming_report.json`)

Written by `write_json_report()` (`report.rs:755-1041`) using hand-rolled 2-space-indented formatting (no `serde_json` dependency, exact key order, exact spacing, LF line endings):

- Top-level keys in exact order:
  1. `"tool": "Trim Galore"`
  2. `"schema_version": 1`
  3. `"trim_galore_version": "2.3.0"`
  4. `"input_filenames": ["<r1_basename>", "<r2_basename>"]` (single-line array with `", "` separator)
  5. `"mode": "paired-end"` (or `"single-end"`)
  6. `"read_number": 1` (or `2`)
  7. `"command_line": "<space-joined argv>"` (`std::env::args().collect::<Vec<_>>().join(" ")`)
  8. `"parameters"`: `quality_cutoff`, `adapters` (inline array of `{"name": "...", "sequence": "..."}`), `adapters_r2`, `times`, `error_rate`, `stringency`, `length_cutoff`, `max_length`, `phred_encoding`, `trim_n`, `nextseq`, `rrbs`, `non_directional`, `poly_a`, `poly_g`, `clip_r1`, `clip_r2`, `three_prime_clip_r1`, `three_prime_clip_r2`, `max_n`, `discard_untrimmed`, `consider_already_trimmed`.
  9. `"read_processing"`: `total_reads`, `reads_with_adapter`, `reads_written` (**post-pair-filter**: `19819447`), `reads_too_short`, `reads_too_long`, `reads_too_many_n`, `reads_discarded_untrimmed`.
  10. `"basepair_processing"`: `total_bp_processed`, `quality_trimmed_bp`, `total_bp_written` (**post-pair-filter**: `1464948083` for R1, `1459712318` for R2).
  11. `"adapter_trimming"`: array of `{name, sequence, type ("regular 3'"), length, times_trimmed, length_distribution}` where `length_distribution` is a sparse object of `"<len>": <count>` entries for `count > 0` in ascending numeric length order (or `{}` if empty).
  12. `"poly_a_trimming"`: `{reads_trimmed, bases_removed}`.
  13. `"poly_g_trimming"`: `{reads_trimmed, bases_removed}`.
  14. `"rrbs"`: `{trimmed_3prime, trimmed_5prime, r2_clipped_5prime}`.
  15. `"pair_validation"`: `{pairs_analyzed, pairs_removed, pairs_removed_n, pairs_removed_too_long, r1_unpaired, r2_unpaired}` — present in **both** R1 and R2 JSON reports (unlike `.txt`, where it appears only in R2).
  16. `"passthrough"`: `null` (unless `--passthrough` active).

### 6.3 Golden Summary Table (`NA12716_20M`, Spark `rnaseq-r1`)

| Metric | R1 Golden | R2 Golden | Where Reported |
|---|---:|---:|---|
| `total_reads` | `20,000,000` | `20,000,000` | `.txt` & `.json` |
| `reads_with_adapter` | `6,558,832` (`32.8%`) | `6,502,217` (`32.5%`) | `.txt` & `.json` |
| `reads_written` (Cutadapt `.txt`) | `20,000,000` (`100.0%`) | `20,000,000` (`100.0%`) | `.txt` only |
| `reads_written` (post-filter `.json`) | `19,819,447` | `19,819,447` | `.json` only |
| `total_bp_processed` | `1,500,000,000` | `1,500,000,000` | `.txt` & `.json` |
| `quality_trimmed_bp` | `13,585,018` (`0.9%`) | `28,920,127` (`1.9%`) | `.txt` & `.json` |
| `total_bp_after_trim` (Cutadapt `.txt`) | `1,472,820,406` (`98.2%`) | `1,460,901,331` (`97.4%`) | `.txt` only |
| `total_bp_written` (post-filter `.json`) | `1,464,948,083` | `1,459,712,318` | `.json` only |
| `pairs_removed` / `too_short` | `180,553` (`0.9%` / `0.90%`) | `180,553` (`0.9%` / `0.90%`) | `.txt` & `.json` |
| `r1_unpaired` / `r2_unpaired` (parallel bug) | `108,380` / `4,517` | `108,380` / `4,517` | R2 `.txt` & both `.json` |
| Adapter trim len `1` count | `4,531,292` | `4,536,741` | `.txt` & `.json` |
| Adapter trim len `75` count | `1,443` | `110` | `.txt` & `.json` |

### 6.4 Serial vs Parallel Stat Nuance (`total_bp_after_trim`)

- In `src/trimmer.rs:532-533` (`--cores 1`), `total_bp_after_trim` adds `result.bp_after_cutadapt` (captured right after quality + adapter trimming, before RRBS/poly-A/poly-G/N-trim/clipping).
- In `src/parallel.rs:510-511` (`--cores > 1`), `total_bp_after_trim` adds `r1.seq.len()` / `r2.seq.len()` (after RRBS/poly-A/poly-G/N-trim/clipping, before pair length filtering).
- For `nf-core/rnaseq` default runs (no RRBS, no poly-A/G, no trim-N, no fixed clips), both values are identical.

### 6.5 Run-to-Run Variability (`rnaseq-r1` vs `rnaseq-r2` on the Spark)

Verified directly on the Spark:
- `diff -u rnaseq-r1/results/trimgalore/NA12716_20M_trimmed_1.fastq.gz_trimming_report.txt rnaseq-r2/...`: **0 bytes differ (100% byte-identical)**.
- `diff -u rnaseq-r1/results/trimgalore/NA12716_20M_trimmed_2.fastq.gz_trimming_report.txt rnaseq-r2/...`: **0 bytes differ (100% byte-identical)**.
- MultiQC-derived `multiqc_trim_galore.txt`, `trim_galore_adapter_length_plot.txt`, `trim_galore_filtered_reads_plot.txt`, `trim_galore_pair_validation_table.txt`: all **SAME** in `rnaseq.diff.txt`.
- Neither `.txt` nor `.json` contains timestamps, hostnames, or absolute work-directory paths (only input basenames).
- The **only** invocation-dependent metadata field is `"command_line"` in `.json` (raw space-joined `argv`). For `nomics` standalone/fused runs, passing `--command-line` (or normalizing `"command_line"` in the JSON gate when invoked via `nomics`) allows 100% byte-identical `.txt` reports with **no normalization** and 100% byte-identical `.json` reports (or exact match on every key except `"command_line"`).

---

## 7. Post-Trim FastQC Verification

### 7.1 What Trim Galore 2.3.0 Actually Runs

Unlike Perl Trim Galore v0.6.x, Trim Galore 2.3.0 does **not** invoke external Java FastQC 0.12.1. Its container (`community.wave.seqera.io/library/trim-galore:2.3.0--41c957a42f06d443`) contains neither `fastqc` nor `java`.

Instead, when `--fastqc` or `--fastqc_args` is passed (`src/main.rs:1169-1182`, `src/fastqc.rs:33-102`):
- Calls the bundled Rust crate `fastqc-rust = "=1.0.1"` (`ewels/FastQC-Rust`) in-process on `output_r1`, then `output_r2`.
- Translates `--fastqc_args '-t 8'` into `FastQCConfig { threads: 8, quiet: true, output_dir, ..default() }`.
- Emits `##FastQC	0.12.1` format `*_fastqc.zip` and `*_fastqc.html` (PNG images only, no `.svg` unless `--svg` is passed).

### 7.2 Empirical Verification: `nomics-qc` vs Trim Galore 2.3.0 Golden FastQC

We ran our existing `nomics qc fastqc` (which implements Java FastQC 0.12.1 byte-identically; see `docs/spec/qc-fastqc.md`) on the exact Spark golden trimmed files `NA12716_20M_trimmed_1_val_1.fq.gz` and `NA12716_20M_trimmed_2_val_2.fq.gz` and diffed against `NA12716_20M_trimmed_{1,2}_val_{1,2}_fastqc.zip`:

| Output Member | R1 (`val_1`) | R2 (`val_2`) | Notes |
|---|---|---|---|
| `summary.txt` | **0 lines differ** (byte-identical) | **0 lines differ** (byte-identical) | All 11 module statuses match (`PASS`/`WARN`/`FAIL`) |
| `fastqc_data.txt` (10 of 11 modules) | **4,009 / 4,024 lines byte-identical** | **4,015 / 4,029 lines byte-identical** | Basic Stats, Per base qual, Per tile qual, Per seq qual, Per base content, Per seq GC, Per base N, Length dist, Overrepresented seqs, Adapter Content: **0 diffs** |
| `fastqc_data.txt` (`>>Sequence Duplication Levels`) | 15 lines differ at $\le 3.6 \times 10^{-15}$ rel. | 14 lines differ at $\le 1.0 \times 10^{-15}$ rel. | Exact same lines that vary between `rnaseq-r1` and `rnaseq-r2`! |

#### Measured Non-Determinism of `fastqc-rust 1.0.1` (`rnaseq-r1` vs `rnaseq-r2`) vs `nomics-qc`

| Mate & Line | `rnaseq-r1` (`fastqc-rust 1.0.1`) | `rnaseq-r2` (`fastqc-rust 1.0.1`) | `nomics-qc` (Java 0.12.1 exact) |
|---|---|---|---|
| R1 `#Total Deduplicated Percentage` | `54.282763109101296` | `54.28276310910134` | `54.2827631091011` |
| R1 bin `1` | `45.23973931185816` | `45.23973931185819` | `45.23973931185805` |
| R2 `#Total Deduplicated Percentage` | `49.86256066258961` | `49.86256066258964` | `49.86256066258956` |
| R2 bin `1` | `40.38162197303142` | `40.38162197303147` | `40.381621973031415` |

**Root cause**: `fastqc-rust 1.0.1` accumulates `f64` extrapolated duplication counts by iterating a standard Rust `HashMap` (whose SipHash seed is randomized per process), producing non-deterministic ULP-level drift (~$10^{-15}$ relative) between runs — already visible in `rnaseq.diff.txt` as `DIFF ./multiqc/star_salmon/multiqc_report_data/fastqc_trimmed_sequence_duplication_levels_plot.txt`. By contrast, `nomics-qc` replays OpenJDK 17 `java.util.HashMap` iteration order and is 100% deterministic.

**Conclusion**:
- **Zero new FastQC implementation is required.** Existing `nomics-qc` reproduces post-trim FastQC directly.
- **Gate rule**. Both decoded members, `summary.txt` and `fastqc_data.txt`, are compared byte for byte. The gate reports changes to the v1.0.1 duplication percentages as residuals. The upstream v1.1.0 build matches the duplication module and its summary status line for both mates on tier0, odd, reverse-stranded, trunc75, NA11832 and NA12716_20M. See [GATES.md](../GATES.md#rna-seq-exactness-diagnostics).

---

## 8. Implementation Design in `new_omics`

### 8.1 Placement and Module Structure

Place Trim Galore inside the existing `crates/nomics-prep/` crate (which already owns read-prep/filtering, depends only on `nomics-io` and `nomics-mem`, and carries `#![forbid(unsafe_code)]` via workspace lints). No new external dependencies, no bioinformatics crates, and no external compression libraries are needed.

Proposed module tree under `crates/nomics-prep/src/trimgalore/`:

| Module | Responsibility | Est. LoC |
|---|---|---:|
| `trimgalore/mod.rs` | Public `Config`, `Stats`, `PairValidationStats`, `run_paired_files`, `run_paired_streaming`, chunk-parallel pipeline, output/report naming | ~280 |
| `trimgalore/detect.rs` | `autodetect_adapter` (4 probes, 999,999/1,000,000 exact cap quirk, tie-breaks, piggybacked `has_trailing_poly_g`), `detect_poly_g` | ~180 |
| `trimgalore/quality.rs` | `quality_trim_3prime`, `quality_trim_3prime_nextseq`, `homopolymer_trim_index` (poly-A/T, poly-G) | ~180 |
| `trimgalore/align.rs` | Precomputed `CompiledAdapter` (`peq[256]`, `m_mask`, `top_bit`, `rate_x_million`), conservative Myers prefilter, flat-buffer semi-global DP + exact backtrace + full/partial tie-break | ~320 |
| `trimgalore/trim.rs` | `trim_read` (exact 7-step order), `filter_paired_end`, `TrimStats::merge`, `PairValidationStats::merge`, parallel-mode `r{1,2}_unpaired` accounting | ~280 |
| `trimgalore/report.rs` | Byte-exact `*_trimming_report.txt` and `*_trimming_report.json` writers, `format_number`, `write_allowed_errors`, JSON string escaping | ~450 |
| `trimgalore/tests.rs` | Unit tests for every boundary (999,999 cap, `poly_g == threshold`, BWA tie-break, DP backtrace priority, `natural_end` correction, Myers conservativeness fuzzing, report golden formatting, serial-vs-parallel parity) | ~350 |
| **Total** | | **~2,040 LoC** |

### 8.2 Key Performance Optimizations (While Keeping Byte-Identity)

Trim Galore 2.3.0 does several per-read heap allocations that we avoid without changing a single output bit:
1. **Precomputed adapter state (`CompiledAdapter`)**: Build `peq: [u64; 256]`, `m_mask`, `top_bit`, and `rate_x_million` **once** before the read loop instead of zeroing and filling `[0u64; 256]` on every read (`alignment.rs:284-287`).
2. **Flat reusable DP scratch buffer per worker**: Keep one `Vec<u16>` (or `Vec<u32>`) of size `(m + 1) * (max_read_len + 1)` per worker thread instead of allocating `vec![vec![0usize; n + 1]; m + 1]` on every non-short-circuited read (`alignment.rs:84`). For $m = 13, n = 75$, the flat matrix is only `2.1 KiB` (fits in L1 cache, zero heap allocations).
3. **Byte-slice records (`Vec<u8>` arena per batch)**: Store each batch's R1 and R2 records in contiguous byte slabs with offset indices rather than 3 heap-allocated `String`s per record (`FastqRecord` in upstream does 3 `String` allocs per read = 120M allocs for 20M pairs).

### 8.3 Parallelism Strategy (Exact Input Order Preserved)

```text
  [R1 GzReader thread] ──┐
                         ├──> [Batcher: 4096-pair slabs, seq = 0, 1, 2, ...]
  [R2 GzReader thread] ──┘              │
                          round-robin bounded sync_channel(2) per worker
                                        ▼
               ┌────────────┬───────────┴───────────┬────────────┐
               ▼            ▼                       ▼            ▼
          [Worker 0]   [Worker 1]     ...      [Worker N-1]
          (trim_read R1+R2, filter_paired_end, accumulate local TrimStats,
           optional per-batch gzip compress via nomics_io::deflate)
               │            │                       │            │
               └────────────┴───────────┬───────────┴────────────┘
                                        ▼
                [Ordered Collector: BTreeMap<u64, BatchResult>]
                pops expected = 0, 1, 2, ... in strict input order:
                  - merges stats_r1, stats_r2, pair_stats
                  - emits to PairSink (disk gzip writers OR in-memory consumer)
```

- **Determinism**: Because every pair's trimming and filtering is purely independent of other pairs, and batches are reassembled by `seq = 0, 1, 2, ...`, the decompressed output stream and every report counter are **bit-for-bit identical** for any worker count `N >= 1`.
- **Standalone gzip compression**: Each worker compresses its surviving R1 and R2 batch buffers into RFC 1952 gzip members using `nomics_io::deflate` (fast level 1 or configurable), so compression scales linearly across all `N` workers and the collector only does sequential `write_all`.

### 8.4 In-Memory Streaming Interface for Fused `nomics rnaseq`

For standalone `nomics trimgalore`, outputs are written to `*_val_{1,2}.fq.gz`, `*_trimming_report.{txt,json}`, and (with `--fastqc`) `*_val_{1,2}_fastqc/{fastqc_data,summary}.txt`.

For fused `nomics rnaseq`, writing, gzip-compressing, and re-decompressing `3.3 GB` of intermediate `val_{1,2}.fq.gz` (plus re-reading them twice for post-trim FastQC and STAR) is completely avoided via a streaming batch callback:

```rust
pub struct TrimmedBatch {
    pub seq: u64,
    /// Packed surviving R1 and R2 records in exact input order.
    pub r1: RecordSlab,
    pub r2: RecordSlab,
}

pub trait PairBatchSink {
    fn on_batch(&mut self, batch: TrimmedBatch) -> io::Result<()>;
}
```

In fused `nomics rnaseq` mode:
1. **Optional fast auto-detection pass**: When adapter/poly-G are auto-detected, scan the first 999,999 records of R1 via `nomics_io::gzip::GzReader` (~0.25 s on the Spark, ~0 heap memory), then reopen R1 and R2 for the parallel trim pass.
2. **In-memory fan-out in `PairBatchSink::on_batch`**:
   - Feeds surviving `(id, seq, qual)` records directly into R1 and R2 `nomics_qc::fastqc` accumulators (requires exposing a small streaming `FastqcAccumulator::{new, push, render}` wrapper over the existing private `Stats` struct in `crates/nomics-qc/src/fastqc.rs`, ~15 LoC — zero duplication of FastQC logic).
   - Feeds the same surviving `(r1, r2)` slabs directly into the downstream STAR aligner queue in exact input order.
3. **At EOF**: Writes `*_trimming_report.{txt,json}` and trimmed `fastqc_data.txt` + `summary.txt` directly from the merged accumulators — zero intermediate trimmed FASTQ disk I/O unless `--keep-trimmed` is explicitly requested.

### 8.5 Verification Plan (Gates)

Against `~/omics/runs/expr-decision/rnaseq-r1/work/2b/aba7a3a0f9e44d7a6bdeb2bdd8edeb/` (20M pairs, `NA12716_20M`) and `rnaseq-tier0`:

1. **Trimmed FASTQ gate**: `gzip -dc` of R1 and R2 outputs is **100% byte-identical** (`sha256sum` match) to golden `NA12716_20M_trimmed_{1,2}_val_{1,2}.fq.gz`.
2. **Text trimming reports gate**: `NA12716_20M_trimmed_{1,2}.fastq.gz_trimming_report.txt` are **100% byte-identical** (zero normalization).
3. **JSON trimming reports gate**: `NA12716_20M_trimmed_{1,2}.fastq.gz_trimming_report.json` are **100% byte-identical** (matching `"command_line"` when supplied, or normalizing only `"command_line"`).
4. **Post-trim FastQC gate**. Compare `summary.txt` and `fastqc_data.txt` byte for byte after ZIP extraction. The result reports the v1.0.1 printed duplication percentages that differ.
5. **Serial-vs-parallel parity**: `--cores 1` and `--cores 4` produce byte-identical decompressed FASTQ streams and identical stats (with explicit test coverage for the `--cores > 1` `r{1,2}_unpaired` upstream accounting difference).
