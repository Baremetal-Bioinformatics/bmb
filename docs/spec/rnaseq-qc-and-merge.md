# RNA-seq QC, bigWig, Quantification Merge & Reference Prep (`nf-core/rnaseq 3.27.0`, `star_salmon`)

Status: specification (source- and golden-verified; ready for implementation).

This document specifies the exact behavior of the remaining deterministic published
outputs of `nf-core/rnaseq v3.27.0` (`--aligner star_salmon --gencode`) not already
covered by `nomics-quant` (`quant.sf` / `quant.genes.sf`), `nomics-count`
(`featureCounts` + biotype MQCs), `nomics-qc` (`FastQC`, `samtools stats` /
`flagstat` / `idxstats`), or `docs/spec/star.md`:

1. **Reference preparation**: `CUSTOM_GTFFILTER` (filtered GTF), `MAKE_TRANSCRIPTS_FASTA`
   (transcripts FASTA via RSEM), and `EAUTILS_GTF2BED` (BED12 gene model for RSeQC).
2. **Salmon merged TSVs & `tx2gene`**: `CUSTOM_TX2GENE` and `TXIMETA_TXIMPORT`.
3. **Combined bigWig**: `BEDTOOLS_GENOMECOV_COMBINED` + `UCSC_BEDCLIP` +
   `UCSC_BEDGRAPHTOBIGWIG`.
4. **RSeQC 5.0.4** (7 tools) and **dupRadar 1.38.0** (`_dupMatrix.txt`,
   `_intercept_slope.txt`), plus how all BAM-consuming QC/coverage stages fuse into
   **one single resident in-memory sweep** over the markdup alignments.

Every rule below was verified against the pinned container source code and both
golden suites on the Spark:

- **Tier 0** (`~/omics/runs/rnaseq-tier0/{r1,r2,t1}/results/star_salmon/`,
  chr20/21/22, 460k read pairs; `r1`/`r2` multi-thread, `t1` 1-thread).
- **Full GRCh38** (`~/omics/runs/expr-decision/rnaseq-r1/results/star_salmon/`,
  20M read pairs, GRCh38 primary assembly + GENCODE v49).

---

## Pinned tool versions and container sources

| nf-core process | Tool / Package | Container image (linux/arm64) |
|---|---|---|
| `CUSTOM_GTFFILTER` | Python 3.14.5 inline script | Nextflow module script (`work/92/a2d9e3*/.command.sh`) |
| `MAKE_TRANSCRIPTS_FASTA` | RSEM 1.3.3 (`--version` prints `1.3.1`) | `community.wave.seqera.io/library/rsem:1.3.3--f353c5182ff20a6e` |
| `EAUTILS_GTF2BED` | Perl 5.26.2 `gtf2bed` inline script | Nextflow module script (`work/ed/31dba4*/.command.sh`) |
| `CUSTOM_TX2GENE` | Python 3.10.4 inline script | Nextflow module script (`work/08/766f96*/.command.sh`) |
| `TXIMETA_TXIMPORT` | R 4.3.3, `tximport 1.30.0`, `tximeta 1.20.1` | `community.wave.seqera.io/library/bioconductor-tximeta_jq:b3a71c30effcaa9d` |
| `BEDTOOLS_GENOMECOV_COMBINED` | `bedtools 2.31.1` | `community.wave.seqera.io/library/bedtools:2.31.1--75125a2043340431` |
| `UCSC_BEDCLIP` | UCSC `bedClip` (v482) | `community.wave.seqera.io/library/ucsc-bedclip:482--92dc19e62b3b9b76` |
| `UCSC_BEDGRAPHTOBIGWIG` | UCSC `bedGraphToBigWig v2.10` (v482, bbi v4) | `community.wave.seqera.io/library/ucsc-bedgraphtobigwig:482--4a9b7f41dce6e51b` |
| `RSEQC_*` (7 modules) | `RSeQC 5.0.4` (Python 3.13, `bx-python`, `pysam`) | `community.wave.seqera.io/library/rseqc_r-base:b5592e512678ccd4` |
| `DUPRADAR` | `dupRadar 1.38.0`, `Rsubread 2.20.0`, R 4.4.x | `community.wave.seqera.io/library/bioconductor-dupradar:1.38.0--38a3c04661bc2e28` |

---

## Determinism matrix (measured on `rnaseq-tier0/{r1,r2,t1}` and `rnaseq-r1/r2`)

| Published output (`star_salmon/...`) | `r1` vs `r2` | `r1` vs `t1` | Gate / determinism notes |
|---|---:|---:|---|
| `salmon.merged.tx2gene.tsv` | **SAME** | **SAME** | Strict byte gate. Filtered-GTF first-seen order. |
| `salmon.merged.tx2gene_augmented.tsv` | **SAME** | **SAME** | Strict byte gate. `quant.sf` (`@SQ`) order — differs from `tx2gene.tsv`! |
| `salmon.merged.transcript_{counts,tpm,lengths}.tsv` | **SAME** | **SAME** | Strict byte gate. |
| `salmon.merged.gene_{counts,tpm,lengths}.tsv` | **SAME** | **SAME** | Strict byte gate. |
| `salmon.merged.gene_counts_{scaled,length_scaled}.tsv` | **SAME** | **SAME** | Strict byte gate. |
| `bigwig/<sample>.bigWig` | **SAME** | **SAME** | Strict byte gate (or decoded-coverage + summary gate). Includes secondary & dup reads, so 100% invariant to STAR/Picard ties. |
| `dupradar/gene_data/<sample>_dupMatrix.txt` | **SAME** | **SAME** | Strict byte gate. Count-based; invariant to Picard tie choice when tie-mates hit the same gene. |
| `dupradar/intercepts_slope/<sample>_intercept_slope.txt` | **SAME** | **SAME** | Strict byte gate (trailing space on line 1). |
| `rseqc/bam_stat/<sample>.bam_stat.txt` | **SAME** | **SAME** | Strict byte gate on identical markdup BAM; also identical across `r1/r2/t1` on tier0 (minor splice/non-splice swap possible if Picard breaks a tie differently between spliced/unspliced). |
| `rseqc/read_duplication/xls/<sample>.{pos,seq}.DupRate.xls` | **SAME** | **SAME** | Strict byte gate. Ignores duplicate flag; `mapq >= 30` excludes STAR multimappers. |
| `rseqc/read_duplication/rscript/<sample>.DupRate_plot.r` | **SAME** | **SAME** | Strict byte gate. |
| `rseqc/inner_distance/txt/<sample>.inner_distance_freq.txt` | **SAME** | **SAME** | Exact on identical markdup BAM (and identical on tier0 `r1/r2/t1`). |
| `rseqc/inner_distance/txt/<sample>.inner_distance_mean.txt` | **SAME** | **SAME** | Exact on identical markdup BAM (computed from histogram midpoints). |
| `rseqc/inner_distance/rscript/<sample>.inner_distance_plot.r` | **SAME** | **SAME** | Exact on identical markdup BAM. |
| `rseqc/inner_distance/txt/<sample>.inner_distance.txt` | DIFF | DIFF | BAM encounter order + Picard duplicate tie-breaks. Exact on identical BAM. |
| `rseqc/junction_annotation/log/<sample>.junction_annotation.log` | **SAME** | **SAME** | Exact on identical markdup BAM (and tier0 `r1/r2/t1`). |
| `rseqc/junction_annotation/rscript/<sample>.junction_plot.r` | **SAME** | **SAME** | Exact on identical markdup BAM. |
| `rseqc/junction_annotation/{xls,bed}/<sample>.junction.{xls,bed,Interact.bed}` | DIFF | DIFF | **Identical after sorting** across `r1/r2`: rows are emitted in Python `dict` insertion (BAM encounter) order. Exact on identical BAM. |
| `rseqc/infer_experiment/<sample>.infer_experiment.txt` | **SAME** | DIFF (0.0001) | Samples first 200,000 usable reads in BAM order. Exact on identical BAM. |
| `rseqc/read_distribution/<sample>.read_distribution.txt` | **SAME** | DIFF (2 tags) | Skips duplicates; Picard tie choice between reads with different splice/clip counts can shift `Total Tags` by a few tags. Exact on identical BAM. |
| `rseqc/junction_saturation/rscript/<sample>.junctionSaturation_plot.r` | DIFF | DIFF | Calls unseeded `random.shuffle(samSpliceSites)`: 5%–95% points are stochastic; **100% endpoint (`y[-1], z[-1], w[-1]`) is strictly deterministic**. |

---

## 1. Reference preparation (raw FASTA + raw GTF → in-memory / on-disk inputs)

To allow single-process `nomics rnaseq` to accept raw `GRCh38.fa` and raw
`gencode.v49.gtf` directly without external preprocessing, three deterministic
transforms are required.

### 1.1 `CUSTOM_GTFFILTER` (filtered GTF)

Source: `rnaseq-r1/work/92/a2d9e32623ac254090e3e0b8dc547b/.command.sh`
(default invocation: `--skip_transcript_id_check` is `False`).

1. **Tab validation**: reads the first 102,400 bytes of the GTF, splits on `\n`,
   and checks `median(line.count('\t')) == 8` (9 columns).
2. **Contig set from FASTA**: scans lines starting with `>`; extracts the first
   whitespace-delimited token after `>` (`line[1:].split(None, 1)[0]`).
3. **Line-by-line filter** (preserving exact original line bytes and order):
   - Extract `seq_name = line.split('\t')[0]`.
   - Keep the line **iff**:
     1. `seq_name` is in the FASTA contig set (this automatically drops all `#`
        header/comment lines), **AND**
     2. The line matches regex `transcript_id "([^"]+)"` (requires non-empty
        quoted `transcript_id`).
   - **Critical consequence**: all `gene` feature lines (which lack
     `transcript_id "..."`) and all `#` comment lines are **removed** from
     `*.filtered.gtf`. Every downstream stage (`STAR`, `RSEM`, `Salmon`,
     `featureCounts`, `CUSTOM_TX2GENE`, `EAUTILS_GTF2BED`, `dupRadar`) consumes
     the **filtered** GTF.
4. Error if 0 lines remain.

### 1.2 `MAKE_TRANSCRIPTS_FASTA` (`rsem-prepare-reference` → `genome.transcripts.fa`)

Command (`rnaseq-r1/work/30/6bc551903b7e74bbc76d7f6581f891/.command.sh`):

```sh
rsem-prepare-reference --gtf <filtered.gtf> --num-threads 12 rsem/<genome.fa> rsem/genome
cp rsem/genome.transcripts.fa .
```

Internally runs `rsem-extract-reference-transcripts rsem/genome 0 <filtered.gtf> None 0 rsem/<genome.fa>`
(no `--polyA`, so `polyAChoice = 1`, no poly-A tail added).

Verified against golden `genome.transcripts.fa` (509,650 transcripts on GRCh38 +
GENCODE v49):

1. **Exon collection**: parse only lines in `<filtered.gtf>` with `feature == "exon"`,
   requiring `gene_id`, `transcript_id`, `seqname`, `strand` (`+` or `-`), and
   1-based inclusive `[start, end]`. Every unique `transcript_id` with ≥1 exon is
   included (`509,650` transcripts).
2. **Transcript sort order**: sort all transcripts ascending by
   **`(gene_id, transcript_id)` in ASCII (`C` locale) byte order**.
   - Confirmed across all 509,650 transcripts in `rnaseq-r1/work/30/6bc551*/genome.transcripts.fa`
     (first record `>ENST00000373020.9` from `ENSG00000000003.17`, exact match `True`).
3. **Sequence extraction**:
   - For each transcript, sort its exons ascending by genomic `start` coordinate.
   - Extract genomic slice `[start - 1, end)` for each exon and concatenate.
   - Uppercase all bases; map any non-`A/C/G/T` character to `N` (golden alphabet is
     strictly `{A, C, G, N, T}`).
   - If `strand == '-'`, reverse-complement the entire concatenated transcript
     sequence (`A↔T`, `C↔G`, `N→N`).
4. **FASTA formatting**:
   - Header: `><transcript_id>\n` (no description).
   - Sequence: **one single unwrapped line** (`max_seq_lines_per_rec == 1`),
     followed by `\n`.

### 1.3 `EAUTILS_GTF2BED` (BED12 gene model for RSeQC)

Source: `rnaseq-r1/work/ed/31dba4d79eb27dac46c976dd31fdc1/.command.sh` (invoked
with no `-x` flag on `<filtered.gtf>`).

Exact algorithm (including upstream quirks that affect RSeQC):

1. For each line (GTF mode, no `##gff-version` header):
   - Extract `$id` via regex `transcript_id "([^"]+)"`; skip if missing or `chr` empty.
   - If `feature == "exon"` (or `"miRNA"`): append exon record to `exons[id]`; if
     `trans[id]` is not yet set, store **this first exon line** as `trans[id]`.
     *(Quirk: despite the comment `# save lowest start`, `trans[id]` is the first-seen
     exon, which for `-`-strand GENCODE transcripts is the 5'-most / highest coordinate
     exon.)*
   - If `feature == "start_codon"`: `sc[id][0] = start` (1-based; **last line wins**
     if a start codon is split across exons).
   - If `feature == "stop_codon"`: `sc[id][1] = end` (1-based; **last line wins**).
2. Sort transcript IDs by:
   ```text
   trans[a].chr cmp trans[b].chr || trans[a].start <=> trans[b].start || a cmp b
   ```
   (ASCII string compare on `chr` and `id`, numeric compare on `trans[id].start`).
3. For each transcript:
   - Sort `exons[id]` ascending by `exon.start`.
   - `beg = ex[0].start` (1-based), `end = ex[-1].end` (1-based).
   - `(cds, cde) = sc[id]` (each `0` if absent).
   - If `strand == '-'`:
     - Swap `cds` and `cde`.
     - If `cds != 0`: `cds -= 2`.
     - If `cde != 0`: `cde += 2`.
   - If `cds == 0`: `cds = beg`. If `cde == 0`: `cde = end`.
     *(Critical for RSeQC `read_distribution`: non-coding transcripts have neither
     `start_codon` nor `stop_codon`, so `thickStart = txStart` and `thickEnd = txEnd`,
     causing all non-coding exons to be classified as `CDS_Exons`!)*
   - Convert to 0-based BED start: `beg -= 1; cds -= 1;`.
   - `blockCount = len(ex)`.
   - `blockSizes = join(",", ex.end - ex.start + 1) + ","` (trailing comma).
   - `blockStarts = join(",", ex.start - beg - 1) + ","` (trailing comma).
   - Emit 12 tab-separated columns:
     `chr  beg  end  id  0  strand  cds  cde  0  blockCount  blockSizes  blockStarts\n`.

---

## 2. Salmon merged TSVs & `tx2gene` (`CUSTOM_TX2GENE` + `TXIMETA_TXIMPORT`)

### 2.1 `CUSTOM_TX2GENE` → `salmon.merged.tx2gene.tsv`

Source: `rnaseq-r1/work/08/766f9662dece376735d49ee0437822/.command.sh`.

1. **Attribute discovery**: reads the first 100 transcript IDs from the first
   `quants/*/quant.sf`, votes over GTF attributes matching `(\S+) "(.*?)(?<!\\)";`,
   and picks `transcript_id` if it ties for max votes (always `transcript_id` for
   GENCODE).
2. **Attribute parsing** (`parse_attributes`): strips whitespace, splits col 9 on `;`,
   for each token strips whitespace and splits on first `' '` (`split(" ", 1)`),
   removes all `"` characters from the value.
3. **Deduplication and emission**:
   - Header: `transcript_id\tgene_id\tgene_name\n`
   - Scans non-`#` lines of `<filtered.gtf>` in **file order**.
   - Tracks `seen: HashSet<(transcript_id, gene_id)>`.
   - On the first line containing a new `(transcript_id, gene_id)` pair, emits:
     `{transcript_id}\t{gene_id}\t{gene_name_or_gene_id}\n`
     where `gene_name` falls back to `gene_id` if absent on that line.
   - Row count on GRCh38 GENCODE v49: `509,650` data rows + 1 header (`509,651` lines).

### 2.2 `TXIMETA_TXIMPORT` (`tximport 1.30.0`, R 4.3.3)

Source: `rnaseq-r1/work/16/38e73d5a663152727b7e38e173dec6/.command.sh` and
`tximport 1.30.0` namespace (`summarizeToGene`, `makeCountsFromAbundance`,
`replaceMissingLength`).

#### Locale and input ordering
- Sets `Sys.setlocale("LC_COLLATE", "C")` before any sorting.
- Sample files: `list.files("quants", pattern = "quant.sf", recursive = TRUE, full.names = TRUE)`
  → sorted in **C-locale ASCII byte order** by path; sample column names are
  `basename(dirname(fn))`.
- **Important**: inputs are the **decimal-rounded text values from `quant.sf`**
  (`EffectiveLength` 3 dp, `TPM` 6 dp, `NumReads` 3 dp parsed as IEEE-754 `f64`),
  **NOT** Salmon's internal unrounded floating-point estimates! (This is distinct
  from `quant.genes.sf`, which uses unrounded estimates.)
- Transcript row order (`txId`): exact row order of `quant.sf` (= STAR
  `Aligned.toTranscriptome.out.bam` `@SQ` order = `transcriptInfo.tab` order,
  sorted by genomic transcript start).

#### `tx2gene_augmented.tsv`
1. Reads `salmon.merged.tx2gene.tsv` (cols: `tx = transcript_id`, `gene_id`,
   `gene_name`).
2. Finds `extra = setdiff(txId_in_quant_sf, tx_in_tx2gene)` (preserving `quant.sf`
   order). Appends self-mapped rows `(tx, tx, tx)` for each `extra`.
3. **Reorders rows via `match(txId_in_quant_sf, tx)`** — so
   `salmon.merged.tx2gene_augmented.tsv` is in **`quant.sf` order**, NOT
   filtered-GTF order! (Even when `extra` is empty, row order differs from
   `salmon.merged.tx2gene.tsv`!)
4. Header preserves original column names: `transcript_id\tgene_id\tgene_name\n`.

#### Transcript-level merged tables (3 files)
Row order: `quant.sf` order. Header: `tx\tgene_id\t<sample_1>[\t<sample_2>...]\n`.
(Notice column 1 is literally **`tx`**, NOT `transcript_id`, and column 2 is
**`gene_id`**, NOT `gene_name` — from `rowData(se)[, 1:2]`.)

| File | Values |
|---|---|
| `salmon.merged.transcript_counts.tsv` | `NumReads` from `quant.sf` |
| `salmon.merged.transcript_tpm.tsv` | `TPM` from `quant.sf` |
| `salmon.merged.transcript_lengths.tsv` | `EffectiveLength` from `quant.sf` |

#### Gene-level summarization (`tximport::summarizeToGene`)
Let $T$ be transcripts present in `tx2gene` (in `quant.sf` order), $G$ be the
unique `gene_id`s sorted in **C-locale ASCII byte order** (`rowsum(..., reorder=TRUE)`),
and $S$ be samples (`0..n_samples`).

For each gene $g \in G$ and sample $s \in S$, summing over transcripts $t \in g$
in `quant.sf` order (standard `f64` addition):

$$
A_{g,s} = \sum_{t \in g} \text{TPM}_{t,s}, \qquad
C_{g,s} = \sum_{t \in g} \text{NumReads}_{t,s}, \qquad
W_{g,s} = \sum_{t \in g} \bigl(\text{TPM}_{t,s} \cdot \text{EffLen}_{t,s}\bigr)
$$

Gene effective length:

$$
L_{g,s} = \frac{W_{g,s}}{A_{g,s}} \quad (\text{yields } \mathrm{NaN} \text{ when } A_{g,s} = 0)
$$

Missing-length replacement (`replaceMissingLength`):
- Precompute per-transcript cross-sample arithmetic mean
  $\bar{\ell}_t = \frac{1}{|S|} \sum_{s \in S} \text{EffLen}_{t,s}$,
  and per-gene arithmetic mean across its transcripts
  $\bar{L}_g = \frac{1}{|g|} \sum_{t \in g} \bar{\ell}_t$.
- For any gene $g$ with at least one `NaN` in row $L_{g,\cdot}$:
  - If **all** samples in row $g$ are `NaN`: set $L_{g,s} = \bar{L}_g$ for all $s$.
    (For a single sample, this is simply the arithmetic mean of `EffectiveLength`
    of all transcripts belonging to gene $g$.)
  - If **some** samples are non-`NaN` (let $V_g = \{s : \neg\mathrm{is\_nan}(L_{g,s})\}$):
    replace each `NaN` entry with the geometric mean of the valid samples:
    $$L_{g,s} = \exp\!\left(\frac{1}{|V_g|} \sum_{s' \in V_g} \ln(L_{g,s'})\right)$$

Abundance-scaled gene counts (`makeCountsFromAbundance`):
Let $\text{countsSum}_s = \sum_{g \in G} C_{g,s}$ (computed across **all** genes
returned by `summarizeToGene`, *before* stripping any `extra` fake genes!).
- **`scaledTPM`**:
  $$N^{\text{s}}_{g,s} = A_{g,s}, \qquad
    C^{\text{s}}_{g,s} = N^{\text{s}}_{g,s} \cdot \frac{\text{countsSum}_s}{\sum_{g'} N^{\text{s}}_{g',s}}$$
- **`lengthScaledTPM`**:
  $$\mu_g = \frac{1}{|S|} \sum_{s' \in S} L_{g,s'}, \qquad
    N^{\text{ls}}_{g,s} = A_{g,s} \cdot \mu_g, \qquad
    C^{\text{ls}}_{g,s} = N^{\text{ls}}_{g,s} \cdot \frac{\text{countsSum}_s}{\sum_{g'} N^{\text{ls}}_{g',s}}$$
  *(Note the exact order of operations in R: `t(t(newCounts) * (countsSum / newSum))`
  computes the scalar ratio `scale_s = countsSum[s] / newSum[s]` first, then
  multiplies each `newCounts[g, s] * scale_s`.)*

Filtering `extra` and `gene_name` lookup:
- Any gene ID in `transcript_info$extra` is removed from `gi`, `gi.ls`, `gi.s`
  after `summarizeToGene`.
- `gene_name` for each `gene_id` is the **first-seen** `gene_name` in
  `transcript_info$transcript` (which is in `quant.sf` order).

Gene-level merged tables (5 files):
Row order: C-locale sorted `gene_id`. Header: `gene_id\tgene_name\t<sample_1>...\n`.
(`78,899` data rows + 1 header = `78,900` lines on GRCh38 GENCODE v49.)

| File | Matrix |
|---|---|
| `salmon.merged.gene_counts.tsv` | $C_{g,s}$ (`gi$counts`) |
| `salmon.merged.gene_tpm.tsv` | $A_{g,s}$ (`gi$abundance`) |
| `salmon.merged.gene_lengths.tsv` | $L_{g,s}$ (`gi$length`) |
| `salmon.merged.gene_counts_scaled.tsv` | $C^{\text{s}}_{g,s}$ (`gi.s$counts`) |
| `salmon.merged.gene_counts_length_scaled.tsv` | $C^{\text{ls}}_{g,s}$ (`gi.ls$counts`) |

### 2.3 Exact R `write.table` float formatting (`as.character` / `formatReal`)

`write.table(..., sep = "\t", quote = FALSE, row.names = FALSE)` coerces every
numeric column independently element-by-element via R's `StringFromReal` →
`formatReal(x, n=1)` with **`digits = 15` (`DBL_DIG`) and `scipen = 0`**
(verified on R 4.3.3 in the `tximeta` container and R 4.4.x in `dupRadar`):

1. **Special values**: `NaN` and `NA` both print as `NA`; `±Inf` as `Inf`/`-Inf`;
   `0.0` / `-0.0` as `0`.
2. **Significant digits**: round $|x|$ to 15 significant decimal digits (IEEE
   round-to-nearest-even, identical to `snprintf("%.15g")` significand), then
   strip trailing fractional zeros to obtain $1 \le \text{nsig} \le 15$ significant
   digits and base-10 exponent $k = \lfloor \log_{10} |x_{\text{rounded}}| \rfloor$.
3. **Fixed vs scientific width rule** (`scipen = 0`):
   - Fixed width:
     $$\text{left} = \max(k + 1, 1), \qquad
       \text{right} = \max(\text{nsig} - 1 - k, 0), \qquad
       w_F = \text{neg} + \text{left} + (\text{right} > 0 \;?\; 1 + \text{right} : 0)$$
   - Scientific width:
     $$m = \text{nsig} - 1, \qquad
       w_{\text{exp}} = (|k| \ge 100 \;?\; 5 : 4), \qquad
       w_E = \text{neg} + 1 + (m > 0 \;?\; 1 + m : 0) + w_{\text{exp}}$$
   - Use **scientific notation** (`d[.ddd]e±dd`, minimum 2 exponent digits with
     explicit `+`/`-`) **iff $w_F > w_E$** (strictly greater).
   - **Tricky boundary examples** (verified directly in R 4.3.3):
     - `0.0009` ($w_F=6 > w_E=5$) → `9e-04`, **but** `0.00011` ($w_F=7 \le w_E=7$) → `0.00011`!
     - `100000` ($w_F=6 > w_E=5$) → `1e+05`, **but** `100001` ($w_F=6 \le w_E=11$) → `100001` and `1000000.1` ($w_F=9 \le w_E=13$) → `1000000.1`!
     - `1e14` ($w_F=15 > w_E=5$) → `1e+14`, **but** `99999999999999` ($w_F=14 \le w_E=19$) → `99999999999999`!
   - *(Note: standard Rust `{}` / `ryu` or C `%.15g` will NOT match these boundary
     cases! Implement the 20-line `format_r_double(x: f64)` helper above and reuse
     it for `salmon.merged.*.tsv`, `dupRadar`, and `RSeQC` `inner_distance_mean.txt`.)*

---

## 3. Combined bigWig (`star_salmon/bigwig/<sample>.bigWig`)

### 3.1 Exact pipeline commands

From `rnaseq-r1/work/` and `rnaseq-tier0/r1/work/`:

```sh
bedtools genomecov -ibam <sample>.markdup.sorted.bam -split -bg \
    | LC_ALL=C sort --parallel=1 --buffer-size=3G -k1,1 -k2,2n \
    > <sample>.bedGraph

bedClip <sample>.bedGraph <genome.fa.sizes> <sample>.clip.bedGraph

bedGraphToBigWig <sample>.clip.bedGraph <genome.fa.sizes> <sample>.bigWig
```

**There is NO `-scale` flag.** The combined bigWig contains **unscaled integer
per-base alignment depth** (stored as `f32` in the bigWig binary).

### 3.2 Coverage semantics (`bedtools 2.31.1 genomecov -ibam -split -bg` + `bedClip`)

Verified to 0-base discrepancy (`153,411,585` base-depth sum on `TIER0.markdup.sorted.bam`
vs golden `TIER0.bedGraph`):

1. **BAM record filter**:
   - Skip **only** unmapped records (`flag & 0x4 != 0` or `tid < 0`).
   - **INCLUDES** secondary alignments (`0x100`), PCR/optical duplicates (`0x400`),
     supplementary alignments (`0x800`), and all MAPQ values (`0..255`).
   - Because duplicates and secondary hits are all included and addition is
     commutative, the resulting coverage is **100% invariant** to STAR thread
     count, alignment order, and Picard duplicate tie-breaks.
2. **`-split` CIGAR rule**:
   - Walk CIGAR from 0-based `pos`:
     - `M` (0), `=` (7), `X` (8): increment depth by `+1` on `[ref_pos, ref_pos + len)`,
       then `ref_pos += len`.
     - `D` (2) and `N` (3): **`ref_pos += len` WITHOUT incrementing depth!**
       *(Critical: `-split` skips BOTH `N` introns AND `D` deletions! Including `D`
       would add +9,232 spurious base-depth on tier0.)*
     - `I` (1), `S` (4), `H` (5), `P` (6): no reference movement, no depth change.
3. **Run-length encoding (`-bg`)**:
   - Emit maximal contiguous half-open intervals `[start, end)` with **non-zero**
     integer depth `val > 0`. Zero-coverage regions are omitted.
4. **Chromosome & coordinate order**:
   - Contigs are ordered in **C-locale ASCII byte order** (`LC_ALL=C sort -k1,1 -k2,2n`),
     NOT BAM `@SQ` order (`chr1, chr10, chr11, ..., chr2, ...`).
   - Only contigs with ≥1 non-zero interval appear (`92` of `194` GRCh38 contigs on
     `rnaseq-r1`; `3` of `3` on tier0).
5. **`bedClip` (default mode, without `-truncate`)**:
   - **Drops** any interval with `start < 0 || end > chrom_size || start >= end`
     (on valid STAR alignments `clip.bedGraph == bedGraph` byte-for-byte).

### 3.3 In-memory generation & UCSC bigWig v4 binary format

Instead of writing gigabytes of text `.bedGraph` and invoking `sort`/`bedClip`/
`bedGraphToBigWig`, accumulate coverage in memory per contig using a sparse event
array or per-contig difference array (`Vec<i32>` or sorted `(pos, delta)` events,
yielding the exact sorted `(start, end, depth)` bedGraph stream directly in ASCII
contig order) and serialize directly to bigWig v4:

Verified against `TIER0.bigWig` (3.10 MB) and `NA12716_20M.bigWig`:

- **Endianness**: little-endian throughout.
- **64-byte header**:
  - `magic = 0x888FFC26`, `version = 4`, `zoomLevels = 10` (up to `bbiMaxZoomLevels = 10`),
    `chromTreeOffset = 344`, `fullDataOffset`, `fullIndexOffset`, `fieldCount = 0`,
    `definedFieldCount = 0`, `autoSqlOffset = 0`, `totalSummaryOffset = 304`,
    `uncompressBufSize = 32768`, `reserved = 0`.
- **Zoom headers** (`10 × 24 = 240` bytes, immediately at offset 64..304):
  - Each `(reductionLevel: u32, reserved: u32, dataOffset: u64, indexOffset: u64)`.
  - On both tier0 and full GRCh38, reduction levels are
    `160, 640, 2560, 10240, 40960, 163840, 655360, 2621440, 10485760, 41943040`
    (`initialReduction = max(4 * round(avgSpan), 40) * 4`, multiplying by 4 per
    level up to 10 levels while `reduction <= maxChromSize`).
- **40-byte `totalSummary`** (at offset `304`):
  - `(basesCovered: u64, minVal: f64, maxVal: f64, sumData: f64, sumSquares: f64)`.
  - Values are accumulated across every covered base (`basesCovered += end - start`,
    `sumData += (end - start) * val`, `sumSquares += (end - start) * (val * val)`).
- **Chromosome B+ tree** (magic `0x78CA8C91`, at offset `344`):
  - Contains **only contigs with data**, sorted in C-locale ASCII order, assigned
    sequential `chromId = 0..n_chrom-1` (`blockSize = min(256, n_chrom)`,
    `keySize = max_chrom_name_len`, `valSize = 8` for `(chromId: u32, chromSize: u32)`).
- **Full-resolution data blocks** (`fullDataOffset`):
  - Leading `u64` section count (`chromDataCount`).
  - Partition each contig's bedGraph items into sections of up to `itemsPerSlot = 1024`
    items (never crossing contig boundaries).
  - Uncompressed section (`24 + 12 * itemCount` bytes, max `12,312` bytes):
    - 24-byte header: `(chromId: u32, chromStart: u32, chromEnd: u32, itemStep: u32 = 0, itemSpan: u32 = 0, type: u8 = 1 [bedGraph], reserved: u8 = 0, itemCount: u16)`.
    - `itemCount` × 12-byte records: `(start: u32, end: u32, val: f32)`.
  - Each section is zlib-compressed independently with **classic zlib level 6**
    (`78 9c` header; verified `zlib.compress(dec, 6) == raw` on every inspected
    block of `TIER0.bigWig` — achievable byte-for-byte with `nomics-io`'s
    zlib-exact deflater!).
- **Full-resolution R-tree** (`fullIndexOffset`, magic `0x2468ACE0`):
  - `blockSize = 256`, `itemsPerSlot = 1`, `itemCount = sectionCount`.
  - Leaf entries (32 bytes): `(startChrom, startBase, endChrom, endBase, dataOffset: u64, dataSize: u64)`.
  - Internal entries (24 bytes): `(startChrom, startBase, endChrom, endBase, childOffset: u64)`.
- **Zoom levels** (`0..zoomLevels-1`):
  - **Greedy data-anchored windowing** (NOT fixed grid alignment): for `zoom[0]`
    with width `R`, start a window at the first bedGraph item's `start`:
    `[winStart, min(winStart + R, chromSize))`. Split any bedGraph item crossing
    `winEnd` across the boundary, accumulating `(validCount: u32, minVal: f32, maxVal: f32, sumData: f32, sumSquares: f32)`.
    When the next item starts `>= winEnd`, close the current summary record and
    start the next window at that item's `start`.
  - Higher zoom levels `k >= 1` greedily merge `zoom[k-1]` records into windows of
    width `4 * R_{k-1}`.
  - Each zoom level begins with a 4-byte `u32` `zoomCount`, followed by zlib
    level-6 compressed blocks of up to `1024` × 32-byte `<IIIIffff` summary records
    (`1024 * 32 = 32,768` bytes → `uncompressBufSize = 32768`), followed by its
    own R-tree (`blockSize = 256`, `itemsPerSlot = 1024`).
- **Gate recommendation**:
  - Primary gate: **exact decoded per-base `(chrom, start, end, val)` intervals +
    exact `totalSummary`** (guarantees zero coverage discrepancy).
  - Byte-exact gate: achievable with `nomics-io` zlib-exact level 6 + exact Kent
    `bbiWrite` B+/R-tree/zoom layout.

---

## 4. RSeQC 5.0.4 (all 7 modules)

All 7 tools read `<sample>.markdup.sorted.bam`, and 5 of them (`infer_experiment`,
`inner_distance`, `junction_annotation`, `junction_saturation`, `read_distribution`)
also read the `EAUTILS_GTF2BED` BED12 file. Default parameters are used for every
tool (`-q 30` MAPQ cutoff everywhere applicable).

### 4.1 Shared RSeQC CIGAR & interval helpers (including upstream bugs!)

Source: `qcmodule/bam_cigar.py` and `bx.intervals.Intersecter`.

1. **`bam_cigar.fetch_exon(chrom, pos, cigar)` — CONTAINS SOFT-CLIP SHIFT BUG**:
   ```text
   chrom_st = pos  # 0-based
   for (op, len) in cigar:
       M (0): emit (chrom, chrom_st, chrom_st + len); chrom_st += len
       I (1): continue
       D (2): chrom_st += len
       N (3): chrom_st += len
       S (4): chrom_st += len   # <-- UPSTREAM BUG! Shifts coords right by S length!
       other (H, P, =, X): continue
   ```
   Used by: `read_distribution.py`, `read_duplication.py`, and the overlap branch
   of `inner_distance.py`. **Must be reproduced verbatim to match RSeQC 5.0.4!**
2. **`bam_cigar.fetch_intron(chrom, pos, cigar)`**:
   ```text
   chrom_st = pos  # 0-based
   for (op, len) in cigar:
       M (0), D (2): chrom_st += len
       N (3): emit (chrom, chrom_st, chrom_st + len); chrom_st += len
       I (1), S (4), other: continue   # S does NOT advance chrom_st here!
   ```
   Used by: `bam_stat.py`, `inner_distance.py`, `junction_annotation.py`,
   `junction_saturation.py`.
3. **`aligned_read.qlen`** (`pysam` `query_alignment_length`):
   - Equals the sum of CIGAR `M` (0) + `I` (1) + `=` (7) + `X` (8) lengths.
   - Used by `infer_experiment.py` and `inner_distance.py` (ignoring `D` and `N` in
     `infer_experiment`, and ignoring `D` while adding `N` in `inner_distance`).
4. **`bx.intervals.Intersecter.find(q_start, q_end)`**:
   - Matches stored interval `[a, b)` iff **`a < q_end && b > q_start`**.
   - **CRITICAL for point queries `find(mid, mid)`** in `read_distribution.py`:
     matches iff **`a < mid && mid < b`** (strictly open `(a, b)` — points on the
     exact left boundary `mid == a` do **NOT** match!).
   - For `Interval(val - 1, val)` queried with `find(st, st + step)` in
     `inner_distance.py`: matches iff `val - 1 < st + step && val > st`, i.e.,
     **`st < val <= st + step`** (left-open, right-closed `(st, st + step]`).

### 4.2 `bam_stat.py` → `rseqc/bam_stat/<sample>.bam_stat.txt`

Invocation: `bam_stat.py -i <bam>` (`q_cut = 30`).

Sequential cascading filter (each record increments `R_total` and stops at the
first failing branch — **order matters!**):
1. `is_qcfail` (`0x200`) → `R_qc_fail += 1; continue`
2. `is_duplicate` (`0x400`) → `R_duplicate += 1; continue`
3. `is_secondary` (`0x100`) → `R_nonprimary += 1; continue`
4. `is_unmapped` (`0x4`) → `R_unmap += 1; continue`
5. `mapq < 30` → `R_multipleHit += 1; continue`
6. Otherwise (`mapq >= 30`): `R_uniqHit += 1`, and independently increment:
   - `is_read1` (`0x40`) → `R_read1`
   - `is_read2` (`0x80`) → `R_read2`
   - `is_reverse` (`0x10`) → `R_reverse`, else `R_forward`
   - `fetch_intron(pos, cigar).is_empty()` (i.e. no `N` CIGAR op) → `R_nonSplice`,
     else `R_splice`
   - `is_proper_pair` (`0x2`) → `R_properPair`, and if `tid != rnext` →
     `R_pair_diff_chrom`

Exact output format (leading blank line, `"%-40s%d"` labels, **note NO colon on
`"Non primary hits"`**, and label `"Proper-paired reads map to different chrom:"`
is 43 chars > 40 so no space before `%d`):

```text

#==================================================
#All numbers are READ count
#==================================================

Total records:                          <R_total>

QC failed:                              <R_qc_fail>
Optical/PCR duplicate:                  <R_duplicate>
Non primary hits                        <R_nonprimary>
Unmapped reads:                         <R_unmap>
mapq < mapq_cut (non-unique):           <R_multipleHit>

mapq >= mapq_cut (unique):              <R_uniqHit>
Read-1:                                 <R_read1>
Read-2:                                 <R_read2>
Reads map to '+':                       <R_forward>
Reads map to '-':                       <R_reverse>
Non-splice reads:                       <R_nonSplice>
Splice reads:                           <R_splice>
Reads mapped in proper pairs:           <R_properPair>
Proper-paired reads map to different chrom:<R_pair_diff_chrom>
```

### 4.3 `infer_experiment.py` → `rseqc/infer_experiment/<sample>.infer_experiment.txt`

Invocation: `infer_experiment.py -i <bam> -r <filtered.bed>` (`sample_size = 200000`, `q_cut = 30`).

- **Reference index**: from BED12, store full transcript spans `[txStart, txEnd)`
  with `strand` (`'+'` or `'-'`) in per-chrom interval tree (**exact case-sensitive
  `chrom`**, NOT uppercased!).
- **BAM scan**: stop once `usable_count >= 200000`. Skip `qcfail`, `duplicate`,
  `secondary`, `unmapped`, `mapq < 30`.
  - Compute `readStart = pos`, `readEnd = pos + qlen` (does NOT include `D` or `N`!).
  - Query all overlapping transcript strands on `chrom` (`txStart < readEnd && txEnd > readStart`);
    collect unique set `tmp`. If `tmp` is empty, skip (does NOT increment `usable_count`).
  - Increment `usable_count += 1`.
  - If `tmp` has 1 strand (`"+"` or `"-"`): classify into `p_strandness[read_id + map_strand + gene_strand]`
    (for paired reads; `read_id = '1'` if `is_read1`, `'2'` if `is_read2`) or
    `s_strandness[map_strand + gene_strand]` (for single-end).
  - If `tmp` has both `"+"` and `"-"`: key is `... + "+:-"` (or `"-:+"`), which
    contributes to denominator `sum(values)` (i.e. `usable_count`) and therefore
    falls into `other` ("failed to determine").
- **Fractions** (paired-end):
  - `spec1 = (p['1++'] + p['1--'] + p['2+-'] + p['2-+']) / total`
  - `spec2 = (p['1+-'] + p['1-+'] + p['2++'] + p['2--']) / total`
  - `other = max(0.0, 1.0 - spec1 - spec2)`
- **Exact output** (2 leading blank lines, Python `"%.4f"` round-half-to-even):
  ```text


  This is PairEnd Data
  Fraction of reads failed to determine: %.4f
  Fraction of reads explained by "1++,1--,2+-,2-+": %.4f
  Fraction of reads explained by "1+-,1-+,2++,2--": %.4f
  ```
  (Single-end prints `This is SingleEnd Data` with `"++,--"` and `"+-,-+"`.)

### 4.4 `inner_distance.py` → `rseqc/inner_distance/{txt,rscript}/<sample>.*`

Invocation: `inner_distance.py -i <bam> -r <filtered.bed> -o <sample>`
(`sample_size = 1000000`, `low_bound = -250`, `up_bound = 250`, `step = 5`, `q_cut = 30`).

- **Reference structures** (chrom names **uppercased**):
  1. `exon_bitsets[CHROM]`: union of all BED12 exons `[exonStart, exonEnd)`.
  2. `transcript_ranges[CHROM]`: interval tree of `(txStart, txEnd, value = name:chr:st-end)`
     from BED12 — **UPSTREAM BUG**: the **very first BED12 line on every chromosome**
     creates the `Intersecter()` without inserting itself (`if c not in d: d[c] = Intersecter() else: d[c].add_interval(...)`),
     so it is **omitted** from `transcript_ranges`!
- **BAM scan** (stops when `pair_num >= 1,000,000`):
  - Skip `qcfail`, `duplicate`, `secondary`, `unmapped`, `!is_paired`,
    `mate_is_unmapped`, `mapq < 30`.
  - `read1_start = pos`, `read2_start = mpos` (0-based).
  - If `read2_start < read1_start`: `continue` (only process the leftmost mate).
  - If `read2_start == read1_start && is_read1`: `continue` (process read2 only).
  - Increment `pair_num += 1`.
  - If `tid != rnext`: write `<qname>\tNA\tsameChrom=No\n` to `.inner_distance.txt`,
    do NOT add to histogram, `continue`.
  - `splice_intron_size = sum(end - start for fetch_intron(pos, cigar))`.
  - `read1_end = read1_start + qlen + splice_intron_size`.
  - Raw `inner_distance`:
    - If `read2_start >= read1_end`: `inner_distance = read2_start - read1_end`.
    - Else (overlap): collect all 1-based positions `ex_st+1 ..= ex_end` from
      `bam_cigar.fetch_exon(chrom, read1_start, cigar)` (with the `S` shift bug!),
      and set `inner_distance = -count(p in exon_positions where read2_start < p <= read1_end)`.
  - Check common transcript:
    - `g1 = values from transcript_ranges[CHROM].find(read1_end - 1, read1_end)`
    - `g2 = values from transcript_ranges[CHROM].find(read2_start, read2_start + 1)`
    - If `g1 ∩ g2` is empty: emit `<qname>\t<inner_distance>\tsameTranscript=No,dist=genomic\n`,
      record `inner_distance`, `continue`.
  - Else if `inner_distance > 0`:
    - If `CHROM` in `exon_bitsets`: count `size = popcount(exon_bitsets[CHROM] ∩ [read1_end, read2_start))`:
      - `size == inner_distance`: emit `<qname>\t<size>\tsameTranscript=Yes,sameExon=Yes,dist=mRNA\n`, record `size`.
      - `0 < size < inner_distance`: emit `<qname>\t<size>\tsameTranscript=Yes,sameExon=No,dist=mRNA\n`, record `size`.
      - `size == 0`: emit `<qname>\t<inner_distance>\tsameTranscript=Yes,nonExonic=Yes,dist=genomic\n`, record `inner_distance`.
    - Else: emit `<qname>\t<inner_distance>\tunknownChromosome,dist=genomic` (note missing `\n` upstream), record `inner_distance`.
  - Else (`inner_distance <= 0`):
    - Emit `<qname>\t<inner_distance>\treadPairOverlap\n`, record `inner_distance`.
- **Histogram (`<sample>.inner_distance_freq.txt`)**:
  - 100 bins for `st` in `-250, -245, ..., 245`:
    `{st}\t{st+5}\t{count}\n` where `count` is the number of recorded values `v`
    satisfying **`st < v <= st + 5`**! (Values `<= -250` or `> 250` are excluded.)
- **R script (`<sample>.inner_distance_plot.r`) & Summary (`<sample>.inner_distance_mean.txt`)**:
  - Midpoints `m_i = st_i + 2.5` (`-247.5, -242.5, ..., 247.5`) repeated `count_i`
    times form vector `fragsize`.
  - `Mean = mean(fragsize)`, `Median = median(fragsize)`, `sd = sd(fragsize)`
    (sample std dev with $N-1$ denominator), formatted via R's `format_r_double`:
    ```text
    Name	Mean	Median	sd
    <sample>	<Mean>	<Median>	<sd>
    ```

### 4.5 `junction_annotation.py` → `rseqc/junction_annotation/{log,xls,bed,rscript}/<sample>.*`

Invocation: `junction_annotation.py -i <bam> -r <filtered.bed> -o <sample>`
(`min_intron = 50`, `q_cut = 30`).

- **Reference splice sites** (chrom **uppercased**):
  - From BED12, for every consecutive exon pair `(exon_end[i], exon_start[i+1])`,
    insert `exon_end[i]` into `refIntronStarts[CHROM]` and `exon_start[i+1]` into
    `refIntronEnds[CHROM]` — **TWO INDEPENDENT SETS** (not paired!).
- **BAM scan**:
  - Skip `qcfail`, `duplicate`, `secondary`, `unmapped`, `mapq < 30`.
  - Extract `introns = bam_cigar.fetch_intron(CHROM, pos, cigar)` (uppercased `CHROM`).
  - For each `(CHROM, i_st, i_end)` in `introns`:
    - `total_events += 1` (counted **before** `min_intron` filter!).
    - If `i_end - i_st < 50`: `filtered_events += 1; continue`.
    - Increment `splicing_events[(CHROM, i_st, i_end)] += 1` (preserving **first-seen
      BAM insertion order**).
    - Classify using the two independent sets:
      - `i_st ∈ refIntronStarts[CHROM] && i_end ∈ refIntronEnds[CHROM]` → `annotated` (`known`)
      - neither in its set → `complete_novel` (`novel`)
      - exactly one in its set → `partial_novel`
- **Outputs**:
  1. `<sample>.junction.xls`:
     - Header: `chrom\tintron_st(0-based)\tintron_end(1-based)\tread_count\tannotation\n`
     - One row per unique junction in insertion order:
       `{CHROM.replace("CHR", "chr")}\t{i_st}\t{i_end}\t{count}\t {annotation}\n`
       *(Quirks: (a) `CHR`→`chr` leaves all other letters uppercased, e.g. `chrUN_...`;
       (b) literal single space after the 4th tab before `{annotation}`!)*
  2. `<sample>.junction.bed` (BED12 generated from `.junction.xls`, `size = 1`):
     - `start = i_st - 1`, `end = i_end + 1`, `name = annotation`, `score = count`,
       `strand = '.'`, `thick = [start, end]`, `rgb = 205,0,0` (`annotated`) /
       `0,205,0` (`partial_novel`) / `0,0,205` (`complete_novel`),
       `blockCount = 2`, `blockSizes = 1,1`, `blockStarts = 0,{end - 1 - start}`.
  3. `<sample>.junction.Interact.bed` (UCSC interact track):
     - Header: `track type=interact name="Splice junctions" description="Splice junctions detected from <bam_basename>" maxHeightPixels=200:200:50 visibility=full\n`
     - 18-column rows derived deterministically from `.junction.xls` (`value` formatted
       as Python `float(score)` e.g. `1.0`, `source = [start, start+1)`,
       `target = [end-1, end)`).
  4. `<sample>.junction_annotation.log` (stderr captured by nf-core):
     - Exact double-space labels (`Total splicing  Events:\t<n>`,
       `Total splicing  Junctions:\t<n>`), `Known/Partial Novel/Novel/Filtered`.
  5. `<sample>.junction_plot.r`:
     - Event percentages divide by `total_events` (**including `filtered_events`**,
       so percentages can sum to `< 100`), formatted with Python `str(float)` and
       `round()` (banker's rounding) for pie labels.

### 4.6 `junction_saturation.py` → `rseqc/junction_saturation/rscript/<sample>.junctionSaturation_plot.r`

Invocation: `junction_saturation.py -i <bam> -r <filtered.bed> -o <sample>`
(`sample_start = 5`, `sample_end = 100`, `sample_step = 5`, `min_intron = 50`,
`recur = 1`, `q_cut = 30`).

- **Reference set**: `knownSpliceSites = {(CHROM, i_st, i_end)}` — **EXACT PAIRS**
  (NOT independent donor/acceptor sets as in `junction_annotation`!), plus
  `chrom_list` of uppercased chromosomes present in BED12.
- **BAM scan**:
  - Skip reads whose uppercased `CHROM ∉ chrom_list`, or `qcfail`, `duplicate`,
    `secondary`, `unmapped`, `mapq < 30`.
  - Collect every `(CHROM, i_st, i_end)` from `fetch_intron` with `i_end - i_st >= 50`
    into a flat list `samSpliceSites` (with multiplicity).
- **Resampling**:
  - Shuffles `samSpliceSites` with unseeded `random.shuffle` (non-deterministic at
    5%–95%).
  - For `pertl` in `5, 10, ..., 100`: slices `int(N*(pertl-5)/100) .. int(N*pertl/100)`,
    accumulates junction counts, counts `z` (all unique junctions seen so far),
    `y` (known junctions with count `>= recur` = 1), `w` (novel junctions).
  - **Deterministic gate**: at `pertl = 100`, `z[-1]`, `y[-1]`, `w[-1]` are strictly
    deterministic (and `z[-1] == y[-1] + w[-1]`). On tier0: `y[-1] = 7553`,
    `z[-1] = 8418`, `w[-1] = 865` (compared to `7660` known in `junction_annotation`
    due to 107 novel exon-skipping combinations of annotated donor+acceptor!).

### 4.7 `read_distribution.py` → `rseqc/read_distribution/<sample>.read_distribution.txt`

Invocation: `read_distribution.py -i <bam> -r <filtered.bed>`.

- **Reference region construction** (chrom names **uppercased**, all unions and
  subtractions are base-level bitset operations):
  1. Extract raw intervals from BED12:
     - `cds_exon`: for each exon `[b, e)`, skip if `e < cdsStart` or `b > cdsEnd`,
       else emit `[max(b, cdsStart), min(e, cdsEnd))`. (Non-coding transcripts have
       `cdsStart = txStart, cdsEnd = txEnd`, so all their exons land in `cds_exon`.)
     - `utr_5`: on `+` strand, exon parts `< cdsStart`; on `-` strand, exon parts `> cdsEnd`.
     - `utr_3`: on `+` strand, exon parts `> cdsEnd`; on `-` strand, exon parts `< cdsStart`.
     - `intron`: consecutive gaps `[exon_end[i], exon_start[i+1])`.
     - `intergenic_up_{1,5,10}kb`: on `+` strand `[max(txStart - k, 0), txStart)`;
       on `-` strand `[txEnd, txEnd + k)`.
     - `intergenic_down_{1,5,10}kb`: on `+` strand `[txEnd, txEnd + k)`;
       on `-` strand `[max(txStart - k, 0), txStart)`.
  2. Union each of the 10 sets into disjoint merged intervals.
  3. **Purify (subtract higher-priority sets)**:
     - `utr_5 -= cds_exon`
     - `utr_3 -= cds_exon` *(Note: `utr_5` and `utr_3` are NOT subtracted from each other!)*
     - `intron -= (cds_exon ∪ utr_5 ∪ utr_3)`
     - Each of the 6 `intergenic_{up,down}_{1,5,10}kb` sets `-= (cds_exon ∪ utr_5 ∪ utr_3 ∪ intron)`.
     *(Note: `up` and `down` intergenic sets are NOT subtracted from each other!)*
  4. `Total_bases` for each of the 10 groups is the total length of its purified
     merged intervals.
- **BAM scan**:
  - Skip `qcfail`, `duplicate`, `secondary`, `unmapped`.
  - **Does NOT filter by MAPQ** (all primary non-dup mapped reads are included!).
  - `totalReads += 1`.
  - Extract `exons = bam_cigar.fetch_exon(CHROM, pos, cigar)` (with the `S` shift bug!).
  - `totalFrags += len(exons)`.
  - For each exon block `(CHROM, ex_st, ex_end)`:
    - Compute integer midpoint: `mid = ex_st + (ex_end - ex_st) / 2` (floor division).
    - Query membership using **strictly open `(a, b)`** (`a < mid && mid < b`, matching
      `Intersecter.find(mid, mid)`) in exact priority order:
      1. `cds_exon` → `cds_exon_read += 1`
      2. `utr_5 && !utr_3` → `utr_5_read += 1`
      3. `utr_3 && !utr_5` → `utr_3_read += 1`
      4. `utr_5 && utr_3` → `unAssignFrags += 1`
      5. `intron` → `intron_read += 1`
      6. `up_10kb && down_10kb` → `unAssignFrags += 1`
      7. `up_1kb` → increment **all three** `up1kb`, `up5kb`, `up10kb`
      8. `up_5kb` → increment `up5kb`, `up10kb`
      9. `up_10kb` → increment `up10kb`
      10. `down_1kb` → increment **all three** `down1kb`, `down5kb`, `down10kb`
      11. `down_5kb` → increment `down5kb`, `down10kb`
      12. `down_10kb` → increment `down10kb`
      13. else → `unAssignFrags += 1`
- **Exact output format**:
  - Header lines: `"%-30s%d"` for `Total Reads`, `Total Tags`, `Total Assigned Tags`
    (`totalFrags - unAssignFrags`).
  - Divider: 69 `=` characters.
  - Table header: `"%-20s%-20s%-20s%-20s"` (`Group`, `Total_bases`, `Tag_count`, `Tags/Kb` — note trailing spaces to col 80!).
  - 10 rows: `"%-20s%-20d%-20d%-18.2f"` (note trailing spaces to col 78!), where
    **`Tags/Kb = tag_count * 1000.0 / (total_bases + 1)`** (note the **`+ 1`** in
    the denominator!).
  - Closing divider: 69 `=` characters.

### 4.8 `read_duplication.py` → `rseqc/read_duplication/{xls,rscript}/<sample>.*`

Invocation: `read_duplication.py -i <bam> -o <sample>` (`up_bound = 500`, `q_cut = 30`).

- **BAM scan**:
  - Skip **only** `is_unmapped`, `is_qcfail`, `mapq < 30`.
  - **Does NOT skip `is_duplicate` or `is_secondary`** (STAR multimappers have
    `mapq < 30`, so only uniquely mapped primary alignments pass).
  - **Sequence key**: `aligned_read.seq.upper()` (stored BAM orientation, NOT
    reverse-complemented). Increment `seqDup[seq] += 1`.
  - **Mapping key**: exact-case `chrom` + `":"` + `pos` + `":"` + concatenation of
    `"{ex_st}-{ex_end}:"` for each block in `bam_cigar.fetch_exon(chrom, pos, cigar)`
    (with the `S` shift bug!). Increment `posDup[key] += 1`.
- **Outputs**:
  1. `<sample>.seq.DupRate.xls` and `<sample>.pos.DupRate.xls`:
     - Header: `Occurrence\tUniqReadNumber\n`
     - Histogram of multiplicities: for each distinct occurrence count `k` sorted
       ascending, emit `{k}\t{number_of_distinct_keys_with_count_k}\n`.
  2. `<sample>.DupRate_plot.r`: deterministic R script embedding `seq_occ`,
     `seq_uniqRead`, `pos_occ`, `pos_uniqRead` vectors (all occurrences, not
     clamped to `up_bound`; `up_bound` only sets `xlim=c(1,500)` and legend x).

---

## 5. dupRadar 1.38.0 (`star_salmon/dupradar/`)

Source: `rnaseq-r1/work/59/30cf76290861fe2e76b2be6050c9e7/.command.sh` and
`dupRadar 1.38.0` (`analyzeDuprates`, `duprateExpFit`).

### 5.1 Four-way `Rsubread::featureCounts` (2.20.0) counting

`analyzeDuprates(bam, gtf, stranded, paired_end, threads, GTF.featureType = "exon")`
invokes `Rsubread::featureCounts` **4 times** with identical annotation and
read-pairing settings, varying only `(countMultiMappingReads, ignoreDup)`:

| Pass | `countMultiMappingReads` | `ignoreDup` | Matrix columns |
|---|---|---|---|
| `mhdup` | `TRUE` | `FALSE` | `allCountsMulti`, `RPKMulti`, `PKMMulti` |
| `mhnodup` | `TRUE` | `TRUE` | `filteredCountsMulti` |
| `nomhdup` | `FALSE` | `FALSE` | `allCounts`, `RPK`, `RPKM` |
| `nomhnodup` | `FALSE` | `TRUE` | `filteredCounts` |

**Exact `Rsubread::featureCounts` parameters (note differences vs nf-core's
`SUBREAD_FEATURECOUNTS` CLI!):**
- `isGTFAnnotationFile = TRUE`, `GTF.featureType = "exon"`, `GTF.attrType = "gene_id"`
- `useMetaFeatures = TRUE`, `allowMultiOverlap = FALSE`, `minOverlap = 1`, `minMQS = 0`
- `strandSpecific = 0` (`unstranded`), `1` (`forward`), or `2` (`reverse`)
- `isPairedEnd = TRUE` (for PE data), `countReadPairs = TRUE`
- **`requireBothEndsMapped = FALSE`** (unlike `SUBREAD_FEATURECOUNTS -B`!)
- **`countChimericFragments = TRUE`** (unlike `SUBREAD_FEATURECOUNTS -C`!)
- **`primaryOnly = FALSE`** (counts all multi-mapping alignments when `mh = TRUE`,
  with `fraction = FALSE` — integer `+1` per assigned gene per alignment)
- `geneLength` (`width`): union length of all exons belonging to `gene_id` in
  `<filtered.gtf>`, identical to Subread's `Length` column; rows in **first-seen
  GTF `gene_id` order**.

### 5.2 Derived columns & `_dupMatrix.txt`

For each of the 4 passes, let:
$$N_{\text{pass}} = \sum_{r} \text{stat}[r] - \text{stat}[\text{"Unassigned\_Unmapped"}]$$
(total fragments/alignments counted in Subread's summary table minus unmapped —
computed separately for `mhdup` ($N_{\text{mh}}$) and `nomhdup` ($N_{\text{nomh}}$)).

For each gene $g$ with exon-union length $L_g$:
- `dupsPerIdMulti = allCountsMulti - filteredCountsMulti`
- `dupRateMulti = dupsPerIdMulti / allCountsMulti` (`NA` when `allCountsMulti == 0`)
- `RPKMulti = allCountsMulti * (1000.0 / L_g)`
- **`PKMMulti`** *(exact upstream typo — NOT `RPKMMulti`!)* `= RPKMulti * (1e6 / N_mh)`
- `dupsPerId = allCounts - filteredCounts`
- `dupRate = dupsPerId / allCounts` (`NA` when `allCounts == 0`)
- `RPK = allCounts * (1000.0 / L_g)`
- `RPKM = RPK * (1e6 / N_nomh)`

Published file `dupradar/gene_data/<sample>_dupMatrix.txt`:
- Header (14 tab-separated columns):
  ```text
  ID	geneLength	allCountsMulti	filteredCountsMulti	dupRateMulti	dupsPerIdMulti	RPKMulti	PKMMulti	allCounts	filteredCounts	dupRate	dupsPerId	RPK	RPKM
  ```
- Written with R `write.table(..., quote = FALSE, row.names = FALSE, sep = "\t")`
  using `format_r_double` (`0/0` → `NA`).

### 5.3 Binomial logit GLM (`duprateExpFit`) & `_intercept_slope.txt`

1. Filter to genes where `allCounts > 0` (which removes every `dupRate == NA` and
   every `RPK == 0` / `log10(RPK) == -Inf`).
2. Let $x_i = \log_{10}(\text{RPK}_i)$ and $y_i = \text{dupRate}_i \in [0, 1]$.
3. Fit R's standard IRLS logistic regression `glm(y ~ x, family = binomial(link = "logit"))`:
   - Initialize $\mu_i = (y_i + 0.5) / 2$, $\eta_i = \ln(\mu_i / (1 - \mu_i))$.
   - Iterate (up to 25 iterations, stopping when $|\text{dev}_{\text{new}} - \text{dev}_{\text{old}}| / (0.1 + |\text{dev}_{\text{new}}|) < 10^{-8}$):
     - R computes the inverse logit as $e^{\eta_i} / (1 + e^{\eta_i})$ and evaluates its derivative $d_i$ separately, with saturation outside $[-30,30]$.
     - Use row multiplier $d_i / \sqrt{\mu_i(1-\mu_i)}$ (computed by squaring $d_i$, dividing and taking the square root), and working response $z_i = \eta_i + (y_i - \mu_i) / d_i$.
     - Solve the weighted least squares by Householder QR. A rank-deficient slope contributes zero to the iteration and is emitted as `NA`.
     - $\eta_i = \beta_0 + \beta_1 x_i$.
   - Return `intercept = exp(beta_0)`, `slope = exp(beta_1)`.
4. Published file `dupradar/intercepts_slope/<sample>_intercept_slope.txt`:
   ```text
   <sample> - dupRadar Int (duprate at low read counts): <format_r_double(intercept)> 
   <sample> - dupRadar Sl (progression of the duplication rate): <format_r_double(slope)>
   ```
   **Quirk**: line 1 ends with a **literal trailing space** before `\n` (from R's
   `cat(a, b, fill = TRUE, labels = output_prefix)`); line 2 has no trailing space.
5. *(MultiQC-only sidecars in `work/`, not published under `results/star_salmon/dupradar/`)*:
   - `<sample>_dup_intercept_mqc.txt`: general-stats snippet with `sample_name` and `intercept`.
   - `<sample>_duprateExpDensCurve_mqc.txt`: `curve_x = sort(log10(RPK))` dropping `±Inf`,
     subsampled every 10th point (`seq(1, n, 10)`), paired with `100 * logistic(beta_0 + beta_1 * curve_x)`,
     emitting `10^curve_x` and `curve_y` space-separated.

---

## 6. Single-pass in-memory BAM fusion architecture

In `nomics rnaseq`, `STAR` + `MarkDuplicates` already hold the coordinate-sorted,
duplicate-flagged genomic alignments resident in `HostBuf` memory. Instead of
spawning 13 separate tools (`bedtools`, `bedClip`, `bedGraphToBigWig`,
`featureCounts`, 4× `dupRadar/Rsubread`, `samtools stats/flagstat/idxstats`, and
7× `RSeQC`) that re-decompress the BAM 13 times, **every alignment-level consumer
fuses into a single coordinate-ordered sweep** over the in-memory markdup records:

### 6.1 Per-record streaming consumers (zero pair buffering)

In one linear pass over `(tid, pos, flag, mapq, cigar, seq, rnext, mpos, qname)`:

| Consumer | Reads included | Per-record state |
|---|---|---|
| `samtools stats` / `flagstat` / `idxstats` | All records | Fixed counters & histograms (`nomics-qc`) |
| **bigWig coverage** | `mapped` (incl. secondary & dup) | Per-contig diff array / event stream on `M/=/X` (skip `D`, `N`) |
| `RSeQC bam_stat` | All records (cascade filter) | 15 `u64` counters |
| `RSeQC infer_experiment` | First 200k usable (`!qcfail & !dup & !sec & mapped & mapq>=30`) | 2 strand-combo arrays (`[u64; 10]`) + BED12 transcript span tree |
| `RSeQC inner_distance` | First 1M leftmost mates (`!qcfail & !dup & !sec & paired & both_mapped & mapq>=30 & mpos>=pos`) | 100-bin histogram + optional `.inner_distance.txt` buffer + BED12 exon bitset & transcript tree (omitting 1st tx/chrom) |
| `RSeQC junction_annotation` | `!qcfail & !dup & !sec & mapped & mapq>=30` | `IndexMap<(u32, u32, u32), u64>` (insertion order) + 5 `u64` counters |
| `RSeQC junction_saturation` | Same junctions restricted to BED12 chroms | Shares the exact same `fetch_intron` extraction! Expands counts into occurrence IDs at finalization for a seeded shuffle and the full 20-point curve |
| `RSeQC read_distribution` | `!qcfail & !dup & !sec & mapped` (any MAPQ) | 13 `u64` counters + 10 purified BED12 interval arrays (open-interval binary search `(a, b)`) |
| `RSeQC read_duplication` | `mapped & !qcfail & mapq>=30` (incl. dup!) | Hash map on `seq` (hash/bytes) + hash map on `(tid, pos, fetch_exon_blocks)` |

### 6.2 Pair-level exon-counting consumers (fused `nomics-count` pass)

`SUBREAD_FEATURECOUNTS` (with `-B -C -p --countReadPairs`) and `dupRadar` (4×
`Rsubread::featureCounts` with `requireBothEndsMapped = FALSE, countChimericFragments = TRUE`)
both need **mate-pair resolution** (`qname` grouping of coordinate-sorted PE reads)
against the exact same GTF exon-to-gene index (`<filtered.gtf>`):

- Run ONE mate-pairing sweep (matching `nomics-count`'s existing open-mate hash
  table) over the in-memory markdup records:
  - Accumulate `SUBREAD_FEATURECOUNTS` (biotype + gene counts) **and** all 4
    `dupRadar` vectors (`mhdup`, `mhnodup`, `nomhdup`, `nomhnodup`) + their 4
    `Unassigned_*` stat totals simultaneously!
  - Because `bedtools` bigWig + all 7 RSeQC tools + `samtools` stats only inspect
    each record once in coordinate order, they can either share the exact same
    outer loop as `nomics-count` (1 total pass over the markdup BAM in memory!)
    or run in parallel across per-contig / thread-local accumulators (for the
    order-independent consumers: bigWig, `bam_stat`, `read_distribution`,
    `read_duplication`, `junction_annotation` totals, `dupRadar`, `featureCounts`).
  - Only `infer_experiment` (first 200k usable), `inner_distance` (first 1M pairs +
    `.inner_distance.txt` order), and `.junction.xls`/`.bed` row emission order
    depend on coordinate-sorted BAM encounter order — and all three take <1 second
    single-threaded on 40M in-memory records when backed by sorted Vec binary search
    instead of Python `bx-python` trees!

### 6.3 Post-quantification merge (zero BAM reads)

Immediately after `nomics-quant` finishes `quant.sf` for all samples:
- Build `salmon.merged.tx2gene.tsv` directly from the already-parsed filtered GTF
  (or raw GTF + FASTA contig filter).
- Run `tximport` summarization in memory in <50 ms (509k transcripts → 79k genes),
  emitting all 9 remaining `salmon.merged.*.tsv` files with `format_r_double`.
