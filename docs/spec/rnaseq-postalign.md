# Post-Alignment BAM Stages for `nf-core/rnaseq 3.27.0`

Audit and specification of all post-STAR BAM processing and QC stages against the
`nf-core/rnaseq 3.27.0` golden run `~/omics/runs/expr-decision/rnaseq-r1/` on the Spark
(`NA12716_20M`, GRCh38 primary assembly, 194 contigs, 53,855,380 BAM records:
38,848,867 primary + 15,006,513 secondary, 0 supplementary, 0 unmapped).

## Reference tool versions & commands

| Stage | Tool | Exact `nf-core/rnaseq 3.27.0` command (from `.command.sh`) |
|---|---|---|
| Sort | `samtools 1.24` (`htslib 1.24`) | `samtools cat 1/NA12716_20M.Aligned.out.bam \| samtools sort -T NA12716_20M.sorted --threads 6 --reference GRCh38.primary_assembly.genome.fa -o NA12716_20M.sorted.bam -` |
| MarkDuplicates | `Picard 3.5.0` (`htsjdk 5.0.0`) | `picard -Xmx29491M MarkDuplicates --ASSUME_SORTED true --REMOVE_DUPLICATES false --VALIDATION_STRINGENCY LENIENT --TMP_DIR tmp --INPUT NA12716_20M.sorted.bam --OUTPUT NA12716_20M.markdup.sorted.bam --REFERENCE_SEQUENCE GRCh38.primary_assembly.genome.fa --METRICS_FILE NA12716_20M.markdup.sorted.metrics.txt` |
| Index (sorted & markdup) | `samtools 1.24` (`htslib 1.24`) | `samtools index -@ 2 NA12716_20M.{sorted,markdup.sorted}.bam` |
| Stats (sorted & markdup) | `samtools 1.24` (`htslib 1.24`) | `samtools stats --threads 1 --reference GRCh38.primary_assembly.genome.fa NA12716_20M.{sorted,markdup.sorted}.bam > *.stats` |
| Flagstat (sorted & markdup) | `samtools 1.24` (`htslib 1.24`) | `samtools flagstat --threads 1 NA12716_20M.{sorted,markdup.sorted}.bam > *.flagstat` |
| Idxstats (sorted & markdup) | `samtools 1.24` (`htslib 1.24`) | `samtools idxstats --threads 0 NA12716_20M.{sorted,markdup.sorted}.bam > *.idxstats` |

STAR 2.7.11b emits `--outSAMattributes NH HI AS NM MD` and `--outSAMattrRGline 'ID:NA12716_20M' 'SM:NA12716_20M'`
(so every alignment carries `RG:Z:NA12716_20M`, while `@RG` has no `LB:` field, causing Picard to assign
`LIBRARY = "Unknown Library"`).

Salmon 2.7.0 canonicalizes the BAM name and adds each mapped record to the
current group. A change of name closes the group before the reader checks the
batch size. EOF closes the final group. This lets a run of consecutive records
with the same canonical QNAME cross input boundaries as one fragment.
[`salmon-align/src/lib.rs:1055–1084`](https://github.com/COMBINE-lab/salmon/blob/d3be8b31d31242683c01fc5510c48fbd8bc917fb/crates/salmon-align/src/lib.rs#L1055-L1084)

---

## 1. Audit: `nomics-markdup` on `NA12716_20M.sorted.bam` vs Picard 3.5.0

Command tested on the Spark:

```sh
nomics markdup \
  --input .../work/91/220a0053d6ec4dfeb5cbeac47d8e42/NA12716_20M.sorted.bam \
  --output /tmp/postalign_audit/ours.markdup.bam \
  --metrics /tmp/postalign_audit/ours.metrics.txt
```

Runtime: **27.1 s** wall (merge 3.8 s, pass1 4.1 s, select 1.0 s, pass2 re-encode 6.3 s, write 4.9 s)
vs Picard 3.5.0's ~4.5 min.

### 1.1 Measured gate results on `NA12716_20M`

| Surface | Result | Details |
|---|---|---|
| BAM records (53,855,380 records) | **0 / 53,855,380 mismatches** | `nomics dev gate-bam` compares raw uncompressed record bytes; every flag (`0x400`), `bin`, position, CIGAR, seq, qual, aux tag (`MD`, `PG:Z:MarkDuplicates`, `RG`, `NH`, `HI`, `NM`, `AS`), tag sort order `(tag[1], tag[0])`, and integer tag narrowing (`NH:C:3 -> NH:c:3`, `AS:C:144 -> AS:C:144`) matched Picard 3.5.0 byte-for-byte. |
| BAM `@SQ` / binary ref dict | **Identical** | All 194 contigs identical. |
| BAM `@RG` / `@CO` | **Identical** | `@RG ID:NA12716_20M SM:NA12716_20M` and `@CO user command line: STAR ...` identical. |
| BAM `@HD` | **DIFFERS (1 token)** | Golden: `@HD\tVN:1.6\tSO:coordinate`; `nomics`: `@HD\tVN:1.6\tGO:none\tSO:coordinate`. |
| BAM `@PG` | **Metadata-only diff** | `STAR`, `samtools`, `samtools.1` identical; final `MarkDuplicates` line differs only in `VN:` (`Version:3.5.0` vs `Version:0.1.0`) and `CL:`. |
| Metrics file (`.metrics.txt`) | **Byte-identical after `sed '2d;4d'`** | All 10 `DuplicationMetrics` columns (`33387`, `19407740`, `15006513`, `0`, `23289`, `4447593`, `0`, `0.229568`, `35592193`) AND every row of the 4-column `## HISTOGRAM` (`BIN`, `CoverageMult`, `all_sets`, `non_optical_sets`) matched byte-for-byte. Only lines 2 (`# command`) and 4 (`# Started on:`) differed. |
| BGZF compressed framing | **Expected framing diff** | Same `Profile::HTSJDK` uncompressed block size (`isize=65498`), different compressed size (2.7 GiB golden with `--USE_JDK_DEFLATER false` level 5 vs 3.0 GiB `nomics` `FastDeflater`). |

### 1.2 Why spliced RNA-seq features already matched

1. **Spliced CIGAR `N` ops**: `nomics-markdup/src/lib.rs:269-282` (`unclipped_end`) computes reference length over `M(0), D(2), N(3), =(7), X(8)`, matching `htsjdk`'s `Cigar.getReferenceLength()` (`CigarOperator.N.consumesReferenceBases() == true`). Likewise, `Record::encode(BinRule::Htsjdk)` computes BAM `bin` from `[pos, pos + reference_length)` including `N`.
2. **Secondary alignments (`0x100`, 15,006,513 records) and multimappers (`NH`/`HI`)**: Pass 1 skips `flag & 0x904 != 0` (unmapped, secondary, supplementary), so secondary alignments never enter duplicate sets or get `0x400`. `metrics::Accumulator` counts them under `SECONDARY_OR_SUPPLEMENTARY_RDS` (`15006513`). Pass 2 still re-encodes them with `PG:Z:MarkDuplicates`, cleared `DT`, htsjdk tag sort `(tag[1], tag[0])`, and minimal integer widths.
3. **Singletons / dropped unmapped mates (`33,387` records)**: STAR's default `--outSAMunmapped None` drops unmapped mates, leaving paired records with `flag & 0x1 != 0 && flag & 0x8 != 0`. Both Picard and `nomics-markdup` treat these as unpaired fragments (`r2_ref = -1`), yielding `23,289` unpaired duplicates.
4. **Missing `LB:` in `@RG`**: `metrics::Accumulator::new` and `read_group_libraries` both default missing `LB:` to `"Unknown Library"`.
5. **`--ASSUME_SORTED true` tie-break order**: Because `inputs.len() == 1`, `merge_sets` pops records from a 1-element heap without ever invoking `coordinate_cmp_with_flags`, preserving `samtools sort`'s exact tie order at equal `(tid, pos)`.

### 1.3 Root causes of observed and latent differences (required before touching `nomics-markdup`)

Keep germline GATK 4.6.2.0 / Picard 3.4.0 gating intact when adding Picard 3.5.0 / single-input support:

1. **Observed diff — Single-input `@HD` (`GO:none`) and `@PG` order (`crates/nomics-markdup/src/header.rs`)**:
   - **Root cause**: `AbstractMarkDuplicatesCommandLineProgram.openInputs` (Picard `L261-266`, documented in `docs/spec/markdup.md` §1.1–1.2) ONLY constructs `SamFileHeaderMerger` (which calls `setGroupOrder(GroupOrder.none)` and sorts `@PG` by ID) when `inputs.len() > 1`. When `inputs.len() == 1`, Picard clones the single input's `SAMFileHeader`, preserves its `GO` attribute (absent in `NA12716_20M.sorted.bam` -> `@HD\tVN:1.6\tSO:coordinate`), preserves its `@PG` line order (happened to be sorted here only because `"STAR" < "samtools"`), updates `VN` to `1.6`, sets `SO:coordinate`, and appends `@PG ID:MarkDuplicates`.
   - **Fix needed**: Branch on `inputs.len() == 1` in `header::merged_header` (preserve input `GO` if present, omit `GO:none` if absent, preserve `@PG` order without ID-sorting).
2. **Latent diff — Picard 3.5.0 `PhysicalLocation` `short -> int` (`broadinstitute/picard#2034`)**:
   - **Root cause**: `crates/nomics-markdup/src/optical.rs:33-40` wraps `x` and `y` to `i16` (`i32::from(x as i16)`) and stores `tile: i16` to match Picard 3.4.0 (`PhysicalLocationShort`), where NovaSeq 6000 coordinates `> 32767` wrap negative and change both optical duplicate clustering and `ReadEndsMDComparator` tie-breaking. Picard 3.5.0 switched `ReadEnds` to `int` (`i32`) coordinates (`#2034`).
   - **Why unseen on `NA12716_20M`**: Read names are SRA format (`ERR188140.58591211`), which do not match the Illumina 5/7-field parser (`loc == Location::NONE`, `READ_PAIR_OPTICAL_DUPLICATES == 0`).
   - **Fix needed**: Parameterize `nomics-markdup` with a `PicardProfile` / `PhysicalLocationWidth` (`Picard340Short` for germline GATK 4.6.2.0 vs `Picard350Int` for `nf-core/rnaseq 3.27.0` using full `i32` for `tile`, `x`, `y`).
3. **Mapped pairs require a read group.** Picard 3.5.0
   `MarkDuplicates.buildSortedReadEndLists` dereferences `SAMRecord.getReadGroup()`
   when constructing the mate key for a primary mapped read with a mapped mate.
   Missing and unresolved `RG` tags are errors in this profile. The RNA-seq STAR
   command supplies `--outSAMattrRGline`.
4. **Latent diff — Fused in-memory STAR sort + MarkDuplicates (`--ASSUME_SORTED true`)**:
   - In a fused `nomics rnaseq` pipeline (no intermediate `samtools sort`), coordinate sorting STAR records before MarkDuplicates must match `samtools sort`'s tie-breaking order (or normalize record order within equal `(tid, pos)`), because Picard `--ASSUME_SORTED true` trusts and preserves input order.

---

## 2. Audit: `nomics qc bam-stats` (`samtools 1.24 stats`) on RNA-seq BAMs

Tested on the Spark against `results/star_salmon/samtools_stats/NA12716_20M.{sorted,markdup.sorted}.bam.stats`:

| Input BAM | Golden size | Result |
|---|---|---|
| `NA12716_20M.sorted.bam` | 253,256 bytes | **PASS — byte-identical (`cmp`)** |
| `NA12716_20M.markdup.sorted.bam` | 253,277 bytes | **PASS — byte-identical (`cmp`)** |

No changes to `nomics_qc::samtools_stats` are required for `nf-core/rnaseq 3.27.0`.

---

## 3. Implementation & Gates: `samtools 1.24 flagstat` and `idxstats`

Implemented in `crates/nomics-qc/`:

- `crates/nomics-qc/src/samtools_flagstat.rs` (exact port of `samtools 1.24 bam_stat.c`, commit `dc71c7274`):
  - `Flagstat` streaming accumulator: `add(flag, tid, mtid, mapq)`, `add_record_view(&RecordView)`, `add_raw_record(&[u8])`, `merge(&Self)`, `render()`, `render_tsv()`.
  - File helpers: `from_bam(&Path) -> io::Result<Flagstat>`, `write_from_bam(&Path, &Path)`.
  - Preserves exact upstream semantics:
    - `[qc_passed, qc_failed]` indexed by `flag & 0x200 != 0`.
    - `if (flag & 0x100)` secondary `else if (flag & 0x800)` supplementary `else` primary (records with both `0x100 | 0x800` count ONLY as secondary).
    - Paired metrics (`paired`, `read1`, `read2`, `properly_paired`, `with_itself_and_mate_mapped`, `singletons`, `diff_chr`, `diff_chr_mapq5`) apply to **primary** reads only.
    - `properly_paired` requires `0x2 && !0x4`; `singletons` requires `0x8 && !0x4`; `diff_chr` requires `!0x4 && !0x8 && mtid != tid`; `mapQ>=5` checks `mapq >= 5`.
    - `percent(n, total)` prints `"N/A"` when `total == 0`, else `f64::from(n as f32 / total as f32) * 100.0` formatted as `%.2f%%` (matching C's `(float)n / total * 100.0`).
- `crates/nomics-qc/src/samtools_idxstats.rs` (exact port of `samtools 1.24 bam_index.c:231-310` & `htslib 1.24 hts.c:2560-2642,3117-3142`):
  - `Idxstats` streaming accumulator: `new(&Header)`, `from_refs(&[Reference])`, `add(tid, flag)`, `add_record_view(&RecordView)`, `add_raw_record(&[u8])`, `merge(&Self)`, `render()`.
  - File helpers: `from_bam(&Path)`, `write_from_bam(&Path, &Path)`, plus `from_bai(&Header, &Path)` / `from_bai_reader(&Header, R)` reading meta pseudo-bin `37450` and trailing `n_no_coor` directly from `.bai`.
  - Counts every record (primary, secondary, supplementary, duplicate, QC-fail): `tid >= 0` increments `mapped` (`flag & 0x4 == 0`) or `unmapped` (`flag & 0x4 != 0`); `tid == -1` increments `unplaced` (`*\t0\t0\t<unplaced>`).

### Byte-gate results on the Spark (`crates/nomics-qc/tests/flagstat_idxstats_goldens.rs`)

| Input BAM | `flagstat` (`cmp`) | `idxstats` from BAM (`cmp`) | `idxstats` from `.bai` (`cmp`) | Single-pass fused runtime |
|---|---|---|---|---|
| `NA12716_20M.sorted.bam` | **PASS (530 B)** | **PASS (4,202 B)** | n/a | 14.089 s |
| `NA12716_20M.markdup.sorted.bam` | **PASS (542 B)** | **PASS (4,202 B)** | **PASS (4,202 B)** | 14.474 s |

---

## 4. `.bai` Format Analysis: `samtools 1.24 index` vs `nomics_io::htsjdk_index`

`nf-core/rnaseq 3.27.0` runs Picard with `--CREATE_INDEX false` and generates
`results/star_salmon/NA12716_20M.markdup.sorted.bam.bai` (2,722,680 bytes) with
`samtools 1.24 index -@ 2` (`htslib 1.24`, `sam.c:997-1036`, `hts.c:2350-2900`).

`nomics_io::htsjdk_index` reproduces **htsjdk 4.2.0 `BAMIndexer`**, which differs from
`samtools 1.24 index` in five concrete ways (all confirmed against `htslib 1.24` source
and verified on `NA12716_20M.markdup.sorted.bam.bai`):

| Property | `htsjdk 4.2.0` (`nomics_io::htsjdk_index`) | `samtools 1.24 / htslib 1.24` (`hts.c`, `sam.c`) |
|---|---|---|
| Bin serialization order | Sorted ascending `u32` (`BTreeMap`) | **`khash(bin)` slot order** (identity hash, triangular probing, 0.77 load factor rehash with in-place kick-outs, `kh_del` tombstones). In golden `.bai`, 60 of 194 contigs have non-sorted bins (e.g., `chrM`: `[4681, 585, 4682, 37450]`; `chr3`: `[8192, 1, 8194, 9, 10, 12, ...]`). |
| Small-bin compaction | None | `compress_binning` (`hts.c:2464-2499`): bottom-up levels `5..=1`, merges any child bin with `(last.v >> 16) - (first.u >> 16) < 0x10000` (`HTS_MIN_MARKER_DIST`) into its parent bin **only if the parent bin already exists**, deleting the child slot. |
| Chunk coalescing | Adjacent or same BGZF block: `a == b \|\| a + 1 == b` | (1) During `hts_idx_push`, consecutive records in the same `bin` extend a single open span `(save_off, last_off)`; (2) in `compress_binning` (`hts.c:2503-2513`), adjacent chunks merge only when `prev.v >> 16 >= next.u >> 16` (same BGZF block only, NOT `a + 1 == b`). |
| Linear index gap fill | Forward fill (`0 -> n-1`, `0` before first record) | **Backward fill** (`update_loff`, `hts.c:2440-2443`: `for l in (0..n-1).rev() { if lidx[l] == u64::MAX { lidx[l] = lidx[l+1]; } }`). |
| End-of-stream virtual offset | `(last_block_coffset << 16) \| last_block_len` | `(eof_block_coffset << 16) \| 0` — confirmed on golden `.bai`: `ref[193]` meta `off_end = 187941781897216 == (2867764034 - 28) << 16`. |

### What is needed to emit byte-exact `samtools 1.24 index` `.bai`

1. **Core data structure already exists in-repo**: `crates/nomics-qc/src/mosdepth/csi.rs` already implements htslib's exact `khash` (`Bins`), `compress_binning`, and backward `linear` fill for CSI!
2. **To build a `samtools 1.24` BAI writer** (e.g., in `nomics-io` alongside `htsjdk_index.rs`):
   - Fix `min_shift = 14`, `n_lvls = 5` (`n_bins = 37449`, `META_BIN = 37450`).
   - For each record: `beg = pos`, `end = pos + max(1, if flag & 0x4 != 0 { 0 } else { cigar_rlen })` (promoting `CG` long-CIGAR if present; clamping `tid < 0` to `n_no_coor += 1`, else clamping `beg < 0 -> 0`, `end <= 0 -> 1`).
   - Track virtual offsets `(coffset << 16) | uoffset` with exact block-end normalization to `(next_coffset << 16) | 0` (matching `bgzf_tell` / `bgzf.c:266-268`), finishing with `final_offset = (bam_eof_block_coffset << 16)`.
   - Track `(off_beg, off_end)` and `(n_mapped, n_unmapped)` per contig and insert both into `META_BIN = 37450`.
   - Write uncompressed `BAI\x01`, `n_ref: i32`, per-contig `(n_bin: i32, [bin: u32, n_chunk: i32, (u: u64, v: u64)...], n_intv: i32, [ioffset: u64...])`, and trailing `n_no_coor: u64`.
3. **Gate caveat**: Because `.bai` embeds exact BGZF compressed block byte offsets (`coffset`), a `samtools 1.24` BAI writer should be byte-gated by indexing the golden `NA12716_20M.markdup.sorted.bam` and comparing with `cmp` against `NA12716_20M.markdup.sorted.bam.bai`. When indexing a `nomics`-compressed BAM (different deflater), the `.bai` is valid and yields byte-exact `idxstats`, but its `coffset`s naturally match the `nomics` BAM's BGZF blocks rather than Picard's.
