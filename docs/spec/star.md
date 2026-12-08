# STAR 2.7.11b source-derived specification

Target: reproduce, stage-for-stage and record-for-record, the two-pass RNA-seq alignment and transcriptome projection performed by **STAR 2.7.11b** as invoked by `nf-core/rnaseq 3.27.0` (`STAR_ALIGN`), while supporting clean reuse of the same alignment core for `nf-core/scrnaseq 4.2.0` (STARsolo: single-end cDNA read R2, `--twopassMode Basic`, `--outSAMtype BAM SortedByCoordinate`) and `nf-core/rnavar` (STAR 2.7.11b).

Target reference command (captured from `~/omics/runs/expr-decision/rnaseq-r1/work/07/2dbfad6c799459de1dafd3fc62b6b8/.command.sh`):

```bash
STAR \
    --genomeDir star_full \
    --readFilesIn input1/NA12716_20M_trimmed_1_val_1.fq.gz input2/NA12716_20M_trimmed_2_val_2.fq.gz \
    --runThreadN 12 \
    --outFileNamePrefix NA12716_20M. \
    --sjdbGTFfile gencode.v49.primary_assembly.annotation.filtered.gtf \
    --quantMode TranscriptomeSAM \
    --outSAMtype BAM Unsorted \
    --outSAMattributes NH HI AS NM MD \
    --readFilesCommand zcat \
    --twopassMode Basic \
    --runRNGseed 0 \
    --outFilterMultimapNmax 20 \
    --alignSJDBoverhangMin 1 \
    --outSAMstrandField intronMotif \
    --quantTranscriptomeSAMoutput BanSingleEnd \
    --outSAMattrRGline 'ID:NA12716_20M' 'SM:NA12716_20M'
```

Every claim below is tagged **[source]** (file/function/lines at the pinned tag), **[verified]** (confirmed against the live `star_full` index and `NA12716_20M` golden outputs on the Spark), or **[inferred]**.

Pinned source:
* `STAR` = `github.com/alexdobin/STAR` tag `2.7.11b`, commit `b1edc1208d91a53bf40ebae8669f71d50b994851` (`source/VERSION`: `#define STAR_VERSION "2.7.11b"`). All source paths below are relative to `source/`.
* Standard `STAR` binary (NOT `STARlong`): `COMPILE_FOR_LONG_READS` is **not** defined (`Makefile` L105, L145). Thus `MAX_N_EXONS = 20`, `DEF_readSeqLengthMax = 650` (`IncludeDefine.h` L131, L140), and window stitching uses recursive `stitchWindowAligns` (`ReadAlign_stitchPieces.cpp` L321), not `stitchWindowSeeds`.
* Type aliases (`IncludeDefine.h` L47–69): `uint = unsigned long long` (64-bit), `sint = signed long long`, `uint64 = unsigned long long`, `uint32 = unsigned int`, `uint16 = unsigned short`, `uint8 = uint8_t`, `intScore = int` (32-bit), `uintWinBin = unsigned short` (16-bit, `uintWinBinMax = 65535`).

---

## 1. Invocation & effective parameters

### 1.1 Effective parameter table (`parametersDefault`, `Parameters.cpp`) **[source]**

`Parameters::inputParameters()` (`Parameters.cpp` L450–1194) loads defaults from the compiled `parametersDefault` blob, overrides from CLI, then applies derived adjustments in `Parameters.cpp`, `ParametersGenome.cpp`, `Parameters_samAttributes.cpp`, and `Genome_genomeLoad.cpp`.

| Parameter | Default (`parametersDefault`) | Target CLI override / derived effective value | Source lines / notes |
|---|---|---|---|
| `versionGenome` | `2.7.4a` | `2.7.4a` (must match `genomeParameters.txt`) | `parametersDefault` L2; `Genome_genomeLoad.cpp` L76 |
| `runMode` | `alignReads` | `alignReads` | `parametersDefault` L15 |
| `runThreadN` | `1` | `12` (`g_threadChunks.threadBool = true`) | `parametersDefault` L23; `Parameters.cpp` L509 |
| `runRNGseed` | `777` | `0` | `parametersDefault` L31; `ReadAlign.cpp` L11 |
| `genomeLoad` | `NoSharedMemory` | `NoSharedMemory` (required for 2-pass / on-the-fly SJDB) | `parametersDefault` L39; `Parameters.cpp` L810, L1012 |
| `twopassMode` | `None` | `Basic` (`twoPass.yes = true`, `sjdbInsert.pass2 = true`) | `parametersDefault` L756; `Parameters.cpp` L816, L1007 |
| `twopass1readsN` | `-1` (all reads) | `-1` (all reads in Pass 1) | `parametersDefault` L761; `twoPassRunPass1.cpp` L41 |
| `sjdbGTFfile` | `-` | `gencode.v49...filtered.gtf` (**sets `sjdbInsert.pass1 = true`**) | `parametersDefault` L110; `Parameters.cpp` L1003–1006 |
| `sjdbOverhang` | `100` | `100` (inherited from `genomeParameters.txt` if unset on CLI; `sjdbLength = 2*100 + 1 = 201`) | `parametersDefault` L131; `Genome_genomeLoad.cpp` L113–125 |
| `sjdbScore` | `2` | `2` | `parametersDefault` L134; `stitchAlignToTranscript.cpp` L34, L231 |
| `sjdbInsertSave` | `Basic` | `Basic` (writes small tab/info files to `<prefix>_STARgenome/`) | `parametersDefault` L137; `sjdbInsertJunctions.cpp` L70 |
| `limitSjdbInsertNsj` | `1000000` | `1000000` | `parametersDefault` L247; `sjdbInsertJunctions.cpp` L53 |
| `limitIObufferSize` | `30000000 50000000` | `chunkInSizeBytesArray = 15000000`, `chunkInSizeBytes = 14898698`, `chunkOutBAMsizeBytes = 50000000` | `parametersDefault` L232; `Parameters.cpp` L1160–1162 |
| `limitOutSJoneRead` | `1000` | `1000` | `parametersDefault` L238 |
| `limitOutSJcollapsed` | `1000000` | `1000000` (auto-doubles if full) | `parametersDefault` L241; `OutSJ.cpp` L62–66 |
| `readFilesType` | `Fastx` | `Fastx` (`readFilesTypeN = 1`, `readNmates = readNends = 2`) | `parametersDefault` L151; `Parameters_readFilesInit.cpp` L11 |
| `readNameSeparator` | `/` | `'/'` (trims read name at first `/` after trimming at first whitespace) | `parametersDefault` L187; `Parameters.cpp` L1047; `readLoad.cpp` L95–98 |
| `readQualityScoreBase` | `33` | `33` | `parametersDefault` L190 |
| `clipAdapterType` / `clip*` | `Hamming` / all `0` or `-` | No clipping active | `parametersDefault` L195–225 |
| `outSAMtype` | `SAM` | `BAM Unsorted` (`outBAMunsorted = true`, `outSAMbool = false`, `outBAMcoord = false`) | `parametersDefault` L288; `Parameters.cpp` L613–640 |
| `outSAMmode` | `Full` | `Full` | `parametersDefault` L298 |
| `outSAMstrandField` | `None` | `intronMotif` (`outSAMstrandField.type = 1`; **filters non-canonical/ambiguous-strand spliced alignments and auto-appends `XS`**) | `parametersDefault` L304; `Parameters.cpp` L947; `Parameters_samAttributes.cpp` L213–216; `stitchWindowAligns.cpp` L133–135 |
| `outSAMattributes` | `Standard` | `NH HI AS NM MD` → effective `outSAMattrOrder = [NH, HI, AS, NM, MD, RG, XS]` | `parametersDefault` L309; `Parameters_samAttributes.cpp` L56–216 |
| `outSAMattrIHstart` | `1` | `1` (1-based `HI` tag) | `parametersDefault` L346; `ReadAlign_alignBAM.cpp` L296 |
| `outSAMattrRGline` | `-` | `ID:NA12716_20M SM:NA12716_20M` (auto-appends `RG` to both genomic and transcriptome attr orders) | `parametersDefault` L381; `Parameters_readFilesInit.cpp` L65–82; `Parameters_samAttributes.cpp` L201–205 |
| `outSAMunmapped` | `None` | `None` (`within = false`, `keepPairs = false`) | `parametersDefault` L349; `Parameters.cpp` L1063 |
| `outSAMprimaryFlag` | `OneBestScore` | `OneBestScore` | `parametersDefault` L362 |
| `outSAMmapqUnique` | `255` | `255` | `parametersDefault` L372 |
| `outSAMmultNmax` | `-1` (all) | `(uint)-1` | `parametersDefault` L402 |
| `outSAMtlen` | `1` | `1` (leftmost base of left mate to rightmost base of right mate; `+` for left mate, `-` for right mate) | `parametersDefault` L406; `ReadAlign_alignBAM.cpp` L568–570 |
| `outBAMcompression` | `1` | `1` (BGZF zlib level 1) | `parametersDefault` L411; `Parameters.cpp` L639 |
| `outMultimapperOrder` | `Old_2.4` | `Old_2.4` (`random = false`) | `parametersDefault` L282; `Parameters.cpp` L764 |
| `outFilterType` | `Normal` | `Normal` (`outFilterBySJoutStage = 0`) | `parametersDefault` L455; `Parameters.cpp` L1176 |
| `outFilterMultimapScoreRange` | `1` | `1` | `parametersDefault` L460 |
| `outFilterMultimapNmax` | `10` | **`20`** | `parametersDefault` L463 |
| `outFilterMismatchNmax` | `10` | `10` | `parametersDefault` L467 |
| `outFilterMismatchNoverLmax` | `0.3` | `0.3` | `parametersDefault` L470 |
| `outFilterMismatchNoverReadLmax` | `1.0` | `1.0` | `parametersDefault` L473 |
| `outFilterScoreMin` | `0` | `0` | `parametersDefault` L477 |
| `outFilterScoreMinOverLread` | `0.66` | `0.66` | `parametersDefault` L480 |
| `outFilterMatchNmin` | `0` | `0` | `parametersDefault` L483 |
| `outFilterMatchNminOverLread` | `0.66` | `0.66` | `parametersDefault` L486 |
| `outFilterIntronMotifs` | `None` | `None` (note: `outSAMstrandField intronMotif` still drops `sjMotifStrand == 0`!) | `parametersDefault` L489 |
| `outFilterIntronStrands` | `RemoveInconsistentStrands` | `RemoveInconsistentStrands` | `parametersDefault` L495 |
| `outSJtype` | `Standard` | `Standard` (`outSJ.yes = true`) | `parametersDefault` L501 |
| `outSJfilterReads` | `All` | `All` | `parametersDefault` L507 |
| `outSJfilterOverhangMin` | `30 12 12 12` | `[30, 12, 12, 12]` (indexed by `(motif+1)/2`) | `parametersDefault` L512 |
| `outSJfilterCountUniqueMin` | `3 1 1 1` | `[3, 1, 1, 1]` | `parametersDefault` L516 |
| `outSJfilterCountTotalMin` | `3 1 1 1` | `[3, 1, 1, 1]` | `parametersDefault` L521 |
| `outSJfilterDistToOtherSJmin` | `10 0 5 10` | `[10, 0, 5, 10]` | `parametersDefault` L526 |
| `outSJfilterIntronMaxVsReadN` | `50000 100000 200000` | `[50000, 100000, 200000]` | `parametersDefault` L530 |
| `scoreGap` | `0` | `0` | `parametersDefault` L536 |
| `scoreGapNoncan` | `-8` | `-8` | `parametersDefault` L539 |
| `scoreGapGCAG` | `-4` | `-4` | `parametersDefault` L542 |
| `scoreGapATAC` | `-8` | `-8` | `parametersDefault` L545 |
| `scoreGenomicLengthLog2scale` | `-0.25` | `-0.25` | `parametersDefault` L548 |
| `scoreDelOpen` / `scoreDelBase` | `-2` / `-2` | `-2` / `-2` | `parametersDefault` L551–554 |
| `scoreInsOpen` / `scoreInsBase` | `-2` / `-2` | `-2` / `-2` | `parametersDefault` L557–560 |
| `scoreStitchSJshift` | `1` | `1` | `parametersDefault` L563 |
| `seedSearchStartLmax` | `50` | `50` | `parametersDefault` L569 |
| `seedSearchStartLmaxOverLread` | `1.0` | `1.0` | `parametersDefault` L572 |
| `seedSearchLmax` | `0` (off) | `0` | `parametersDefault` L575 |
| `seedMultimapNmax` | `10000` | `10000` | `parametersDefault` L578 |
| `seedPerReadNmax` | `1000` | `1000` | `parametersDefault` L581 |
| `seedPerWindowNmax` | `50` | `50` | `parametersDefault` L584 |
| `seedNoneLociPerWindow` | `10` | `10` (dead code in `ReadAlign_stitchPieces.cpp` L182–184) | `parametersDefault` L587 |
| `seedSplitMin` | `12` | `12` | `parametersDefault` L590 |
| `seedMapMin` | `5` | `5` | `parametersDefault` L593 |
| `maxNsplit` | hardcoded `10` | `10` | `Parameters.cpp` L473 |
| `alignIntronMin` | `21` | `21` | `parametersDefault` L596 |
| `alignIntronMax` | `0` | `0` (effective max ~ `2^16 * 9 = 589824` via window binning) | `parametersDefault` L599; `Genome_genomeLoad.cpp` L382–384 |
| `alignMatesGapMax` | `0` | `0` (same window-binning bound) | `parametersDefault` L602 |
| `alignSJoverhangMin` | `5` | `5` | `parametersDefault` L605 |
| `alignSJDBoverhangMin` | `3` | **`1`** | `parametersDefault` L612 |
| `alignSJstitchMismatchNmax` | `0 -1 0 0` | `[0, INT32_MAX, 0, 0]` (`-1` → `INT32_MAX` at `Parameters.cpp` L729) | `parametersDefault` L608 |
| `alignSplicedMateMapLmin` | `0` | `0` | `parametersDefault` L615 |
| `alignSplicedMateMapLminOverLmate` | `0.66` | `0.66` | `parametersDefault` L618 |
| `alignWindowsPerReadNmax` | `10000` | `10000` | `parametersDefault` L621 |
| `alignTranscriptsPerWindowNmax` | `100` | `100` | `parametersDefault` L624 |
| `alignTranscriptsPerReadNmax` | `10000` | `10000` | `parametersDefault` L627 |
| `alignEndsType` | `Local` | `Local` (`ext[0..1][0..1] = false`) | `parametersDefault` L630; `Parameters.cpp` L966–985 |
| `alignEndsProtrude` | `0 ConcordantPair` | `nBasesMax = 0`, `concordantPair = false` | `parametersDefault` L637; `Parameters.cpp` L1084–1086 |
| `alignSoftClipAtReferenceEnds` | `Yes` | `Yes` (`yes = true`) | `parametersDefault` L644 |
| `alignInsertionFlush` | `None` | `None` (`flushRight = false`) | `parametersDefault` L649 |
| `peOverlapNbasesMin` | `0` | `0` (`peOverlap.yes = false`; dead path) | `parametersDefault` L655 |
| `winAnchorMultimapNmax` | `50` | `50` | `parametersDefault` L663 |
| `winBinNbits` | `16` | `16` (not redefined since `alignIntronMax == alignMatesGapMax == 0`; `winBinChrNbits = 18 - 16 = 2`) | `parametersDefault` L666; `Genome_genomeLoad.cpp` L382–410 |
| `winAnchorDistNbins` | `9` | `9` | `parametersDefault` L669 |
| `winFlankNbins` | `4` | `4` | `parametersDefault` L672 |
| `chimSegmentMin` | `0` | `0` (chimeric detection disabled) | `parametersDefault` L690 |
| `quantMode` | `-` | `TranscriptomeSAM` (`quant.yes = true`, `quant.trSAM.yes = true`, `quant.trSAM.bamYes = true`, `quant.geCount.yes = false`) | `parametersDefault` L735; `Parameters.cpp` L898–938 |
| `quantTranscriptomeBAMcompression` | `1` | `1` | `parametersDefault` L741 |
| `quantTranscriptomeSAMoutput` | `BanSingleEnd_BanIndels_ExtendSoftclip` | **`BanSingleEnd`** (`indel = true`, `softClip = true`, `singleEnd = false`) | `parametersDefault` L748; `Parameters.cpp` L919–922 |

### 1.2 Derived window-binning rule when `alignIntronMax > 0` or `alignMatesGapMax > 0` **[source]**

Relevant for `nf-core/rnavar` or custom runs (`Genome_genomeLoad.cpp` L382–410):
* If `alignIntronMax == 0 && alignMatesGapMax == 0`: keep CLI/default `winBinNbits = 16`, `winFlankNbins = 4`, `winAnchorDistNbins = 9`.
* Otherwise:
  * `winBinNbits = floor(log2(max(max(4, alignIntronMax), alignMatesGapMax == 0 ? 1000 : alignMatesGapMax) / 4) + 0.5)` (integer division by 4 before `log2`), clamped below by `floor(log2(nGenome / 40000 + 1) + 0.5)` and above by `genomeChrBinNbits`.
  * `winFlankNbins = max(alignIntronMax, alignMatesGapMax) / (1 << winBinNbits) + 1`; `winAnchorDistNbins = 2 * winFlankNbins`.
* Always: `winBinChrNbits = gChrBinNbits - winBinNbits` (= `2` here), `winBinN = nGenome / (1 << winBinNbits) + 1` (recomputed after `sjdbInsertJunctions` at `sjdbInsertJunctions.cpp` L101).

### 1.3 Notes for downstream pipeline reuse (`scrnaseq` / `rnavar`) **[source]**

* **`nf-core/scrnaseq 4.2.0` (STARsolo)**: single-end cDNA read (`readNmates = 1`, `readNends = 2` with barcode read in R1), `Lread = readLength[0]` (no spacer base; note the `(Lread - 1)` quirk in §§3.2, 4.5!), `--outSAMtype BAM SortedByCoordinate` (uses `BAMoutput::coordOneAlign` / `bamSortByCoordinate`), `--soloType CB_UMI_Simple`, and `Transcriptome` gene/exon tables feed `nomics-solo`.
* **`nf-core/rnavar`**: paired-end STAR 2.7.11b with `--twopassMode Basic` and typically `--outSAMtype BAM SortedByCoordinate`, no `TranscriptomeSAM`, often `--outSAMattrRGline` and `--outSAMunmapped Within`.

### 1.4 High-level execution flow (`STAR.cpp` L135–312) **[source]**

1. `genomeMain.genomeLoad()` — load `genomeParameters.txt`, `chr*.txt`, `Genome`, `SA`, `SAindex`, `sjdbInfo.txt`.
2. **Startup GTF insertion** (`STAR.cpp` L147–150): because `--sjdbGTFfile` is passed on the CLI, `P.sjdbInsert.pass1 == true`. STAR calls `sjdbInsertJunctions()` **before Pass 1**: it loads `star_full/sjdbList.out.tab` (priority 30), parses `--sjdbGTFfile` (priority 20, writing `exonGeTrInfo.tab`, `geneInfo.tab`, `transcriptInfo.tab`, `exonInfo.tab`, `sjdbList.fromGTF.out.tab` into `<prefix>_STARgenome/`), merges junctions, and inserts any novel GTF junctions into `Genome`, `SA`, `SAi`. For `star_full` + `gencode.v49...filtered.gtf`, 0 new junctions are added (`new junctions=0, old junctions=621870` **[verified]**), **but** `<prefix>_STARgenome/{transcriptInfo,exonInfo,geneInfo,exonGeTrInfo}.tab` are regenerated from the filtered GTF and used in step 4!
3. **Pass 1** (`twoPassRunPass1`, `STAR.cpp` L170): maps all reads against `genomeMain` with SAM/BAM/quant/chimeric/WASP/Solo disabled, collapses splice junctions into `<prefix>_STARpass1/SJ.out.tab`, then calls `sjdbInsertJunctions()` a second time (priority 0 for Pass-1 junctions) to rebuild `Genome`, `SA`, `SAi` with novel discovered junctions (`23,262` new junctions, `9,304,590` new SA entries on `NA12716_20M` **[verified]**), and reopens the input FASTQ streams.
4. **Load `Transcriptome`** (`STAR.cpp` L172–175): loads from `trInfoDir = P.sjdbInsert.outDir` (`<prefix>_STARgenome/`) because `sjdbGTFfile != "-"` (`Transcriptome.cpp` L13).
5. **Write BAM headers** (`samHeaders`, `STAR.cpp` L185).
6. **Pass 2** (`mapThreadsSpawn`, `STAR.cpp` L201): maps all reads with `runThreadN` worker threads, writing `Aligned.out.bam`, `Aligned.toTranscriptome.out.bam`, and collecting `chunkOutSJ` + `statsRA`.
7. **Finalize** (`STAR.cpp` L223–312): close BGZF streams, free genome, collapse and write final `SJ.out.tab` (`outputSJ`), write `Log.final.out` (`g_statsAll.reportFinal`).

---

## 2. Prebuilt index binary format

Verified against `$RNASEQ_DATA/index/star_full` (16 files, built from GRCh38 primary assembly + GENCODE v49 GTF with `--sjdbOverhang 100`) **[verified]**.

### 2.1 Index directory inventory

| File | Format | Size on `star_full` | Written by / read by |
|---|---|---:|---|
| `genomeParameters.txt` | Key-value text | 876 B | `genomeParametersWrite.cpp` / `Genome_genomeLoad.cpp` L34–125 |
| `Genome` | Raw 1-byte/base forward sequence | 3,263,383,838 B | `Genome_genomeGenerate.cpp` L433 / `Genome_genomeLoad.cpp` L315 |
| `SA` | Bit-packed `PackedArray` | 25,352,264,482 B | `Genome_genomeGenerate.cpp` L389 / `Genome_genomeLoad.cpp` L329 |
| `SAindex` | Binary header + `PackedArray` | 1,565,873,619 B | `Genome_genomeGenerate.cpp` L399 / `Genome_genomeLoad.cpp` L144–147, L335 |
| `chrName.txt` | 1 contig name per line (`nChrReal` lines) | 1,997 B (194 lines) | `Genome_genomeGenerate.cpp` L419 / `Genome.cpp` L142 |
| `chrLength.txt` | 1 `uint64` true length per line (`nChrReal` lines) | 1,200 B (194 lines) | `Genome_genomeGenerate.cpp` L421 / `Genome.cpp` L167 |
| `chrStart.txt` | 1 `uint64` padded offset per line (`nChrReal + 1` lines) | 2,132 B (195 lines) | `Genome_genomeGenerate.cpp` L420 / `Genome.cpp` L181 |
| `chrNameLength.txt` | `chrName\tchrLength\n` (not read by STAR align) | 3,197 B (194 lines) | `Genome_genomeGenerate.cpp` L422 |
| `sjdbInfo.txt` | Header + 6-col TSV of SJDB entries | 18,215,828 B (621,871 lines) | `sjdbPrepare.cpp` L196 / `Genome_genomeLoad.cpp` L478 |
| `sjdbList.out.tab` | 4-col TSV of final collapsed junctions | 16,075,878 B (621,870 lines) | `sjdbPrepare.cpp` L197 / `sjdbInsertJunctions.cpp` L17 |
| `sjdbList.fromGTF.out.tab` | 5-col TSV of GTF-extracted junctions | 19,789,359 B (621,899 lines) | `GTF_transcriptGeneSJ.cpp` L160 |
| `geneInfo.tab` | Count + 3-col TSV (`gene_id`, `gene_name`, `gene_type`) | 3,305,840 B (78,900 lines) | `GTF_transcriptGeneSJ.cpp` L55 / `Transcriptome.cpp` L18 |
| `transcriptInfo.tab` | Count + 8-col TSV of sorted transcripts | 34,527,519 B (509,651 lines) | `GTF_transcriptGeneSJ.cpp` L86 / `Transcriptome.cpp` L34 |
| `exonInfo.tab` | Count + 3-col TSV of transcript-relative exons | 54,609,931 B (3,683,355 lines) | `GTF_transcriptGeneSJ.cpp` L88 / `Transcriptome.cpp` L62 |
| `exonGeTrInfo.tab` | Count + 5-col TSV of genomic-sorted exons | 132,162,968 B (3,683,355 lines) | `GTF_transcriptGeneSJ.cpp` L47 / `Transcriptome.cpp` L79, L101 |

### 2.2 `PackedArray` exact bit-packing (`PackedArray.h`, `PackedArray.cpp`) **[source]**

Every entry is an unsigned `wordLength`-bit integer stored little-endian in a contiguous byte array `charArray` without byte alignment between entries (`PackedArray.h` L24–32, `PackedArray.cpp` L8–25):

```
wordCompLength = 64 - wordLength
bitRecMask     = (~0u64) >> wordCompLength      // (1 << wordLength) - 1
lengthByte     = (length - 1) * wordLength / 8 + 8   // exact integer division!
```

* **Read `arr[i]`**: `b = i * wordLength`, `B = b / 8`, `S = b % 8`; load unaligned little-endian `u64` at `charArray + B`, return `(a1 >> S) & bitRecMask` (note: `wordLength <= 57` is required so `S + wordLength <= 64`, always satisfied since `GstrandBit <= 35` → `wordLength <= 38`).
* **Write `arr[i] = x`**: `*u64(charArray + B) = (*u64(charArray + B) & ~(bitRecMask << S)) | (x << S)`.
* Because `lengthByte` adds a full `sizeof(uint) = 8` bytes past the start byte of element `length - 1`, unaligned `u64` reads/writes at `B` never overrun the buffer. The final 8 bytes are zero-initialized (`PackedArray.cpp` L33).

### 2.3 `genomeParameters.txt` (`Genome_genomeLoad.cpp` L34–125) **[source]**

* Lines starting with `###` are comments, **except** `### GstrandBit <N>`, which sets `GstrandBit` directly (`L44–48`). On `star_full`, `GstrandBit = 32` **[verified]**.
* If `GstrandBit` was not specified in `genomeParameters.txt`, it is computed as `max(32, floor(log2(nGenome)) + 1)` (`L151–155`).
* Standard tab-separated `paramName\tvalue` lines populate `versionGenome` (`2.7.4a`), `genomeSAindexNbases` (`14`), `genomeChrBinNbits` (`18`), `genomeSAsparseD` (`1`), `sjdbOverhang` (`100`), `genomeFileSizes` (`<Genome bytes> <SA bytes>`).

### 2.4 `Genome` file and in-memory layout (`Genome_genomeLoad.cpp` L27, L272, L306–323, `Genome.cpp` L209–216) **[source]**

* **Alphabet** (`SequenceFuns.cpp` L131–146, `IncludeDefine.h` L62):
  * `0 = A`, `1 = C`, `2 = G`, `3 = T`, `4 = N` (any non-ACGT FASTA base), `5 = GENOME_spacingChar` (chromosome/junction padding & sentinel).
* **Chromosome bin padding**: each real chromosome `c` (`0 <= c < nChrReal`) begins at `chrStart[c]`, which is an integer multiple of `genomeChrBinNbases = 1 << gChrBinNbits` (`2^18 = 262,144` on `star_full`). Bases `[chrStart[c], chrStart[c] + chrLength[c])` contain the chromosome sequence; `[chrStart[c] + chrLength[c], chrStart[c+1])` are padded with byte `5` (`GENOME_spacingChar`). `chrStart[nChrReal]` (`3,138,387,968` on `star_full`) is the end of real chromosomes **[verified]**.
* **Fast chromosome lookup (`chrBin`)** (`Genome.cpp` L209–216): array of length `chrBinN = chrStart[nChrReal] / genomeChrBinNbases + 1` where `chrBin[g >> gChrBinNbits]` gives the chromosome index `0..nChrReal-1` for any real genomic coordinate `g < chrStart[nChrReal]`.
* **SJDB region appended to `Genome`**: bytes `[sjGstart, nGenome)` where `sjGstart = chrStart[nChrReal]` hold `sjdbN` concatenated junction sequences, each of length `sjdbLength = 2 * sjdbOverhang + 1` (`201` bytes):
  * `[0 .. sjdbOverhang)`: donor flank `G[sjDstart[j] .. sjDstart[j] + sjdbOverhang)`
  * `[sjdbOverhang .. 2*sjdbOverhang)`: acceptor flank `G[sjAstart[j] .. sjAstart[j] + sjdbOverhang)`
  * `[2*sjdbOverhang]`: byte `5` (`GENOME_spacingChar`).
  * Verified on `star_full`: `3,138,387,968 + 621,870 * 201 = 3,263,383,838 == sizeof(Genome)` **[verified]**.
* **Forward-only on disk + sentinel guards in RAM**: `Genome` on disk stores **only the forward strand** (`nGenome` bytes). In memory (`Genome_genomeLoad.cpp` L27, L272, L306, L320–323), STAR allocates `G1` with `L = 200` guard bytes before `G = G1 + 200` and `200` guard bytes after `G + nGenome`, all filled with `K - 1 = 5`.
* **Reverse-complement virtual addressing** (`SuffixArrayFuns.cpp` L20–22, L48, L86, L379; `Genome_genomeGenerate.cpp` L178–182): the reverse complement is **never materialized** during mapping. A `-`-strand suffix at offset `SAstr` (with the strand bit cleared) starts at forward coordinate `pos = nGenome - 1 - SAstr` and walks **backwards** (`G[pos - ii]`) while complementing ACGT (`3 - b`; bases `>= 4` stay unchanged). Note `G1` padding of 200 bytes before `G[0]` allows reading `G[nGenome - SAstr - 16]` safely even when `SAstr` is near `nGenome - 1` (`SuffixArrayFuns.cpp` L379).

### 2.5 `SA` binary layout (`Genome_genomeLoad.cpp` L157–159, `Genome_genomeGenerate.cpp` L183–196, L316) **[source]**

* `SA` is a `PackedArray` with `wordLength = GstrandBit + 1` (`33` bits on `star_full`), `GstrandMask = ~(1u64 << GstrandBit)`.
* `nSA = (nSAbyte * 8) / (GstrandBit + 1)` (`6,146,003,510` on `star_full`; `(6146003509 * 33) / 8 + 8 = 25,352,264,482` bytes **[verified]**).
* Only positions `p` where `G_both[p] < 4` (i.e., A/C/G/T, excluding `N=4` and `spacer=5`) at stride `gSAsparseD` (`1`) are indexed (`Genome_genomeGenerate.cpp` L184–188).
* Each packed entry `v = SA[iSA]` encodes:
  * Bit `GstrandBit` (`v >> GstrandBit`): `0` = `+` strand, `1` = `-` strand.
  * Lower `GstrandBit` bits (`SAstr = v & GstrandMask`):
    * If `+` strand (`dirG == true`): suffix starts at `G[SAstr]` reading forward (`SAstr + 0, SAstr + 1, ...`).
    * If `-` strand (`dirG == false`): suffix starts at `G[nGenome - 1 - SAstr]` reading backward with base complement (`3 - G[nGenome - 1 - SAstr - k]`).
* **Lexicographical order in `SA`**: suffixes are sorted by `0 < 1 < 2 < 3 < 4 < 5` (A < C < G < T < N < spacer). When a suffix reaches `5` on `-` strand, note that `complement(5) = 5` and `complement(4) = 4`.

### 2.6 `SAindex` binary layout (`Genome_genomeLoad.cpp` L143–170, L335; `genomeSAindex.cpp` L8–176) **[source]**

Binary layout on disk:
1. `gSAindexNbases`: `uint64` (8 bytes; `14` on `star_full`).
2. `genomeSAindexStart[0 .. gSAindexNbases]`: `(gSAindexNbases + 1)` `uint64`s (120 bytes for `14`):
   * `genomeSAindexStart[0] = 0`
   * `genomeSAindexStart[k] = genomeSAindexStart[k-1] + 4^k` for `k = 1..gSAindexNbases`.
   * For `14`: `[0, 4, 20, 84, 340, 1364, 5460, 21844, 87380, 349524, 1398100, 5592404, 22369620, 89478484, 357913940]` **[verified]**.
   * `nSAi = genomeSAindexStart[gSAindexNbases]` (`357,913,940`).
3. `SAi.charArray`: `PackedArray` with `wordLength = GstrandBit + 3` (`35` bits on `star_full`), length `nSAi`, byte size `(357913939 * 35) / 8 + 8 = 1,565,873,491` bytes (+ 128 B header = `1,565,873,619` bytes **[verified]**).

**Bit fields of each `SAi[idx]` entry** (`Genome_genomeLoad.cpp` L161–167, `genomeSAindex.cpp` L136–172):
* Bits `[0 .. GstrandBit]` (33 bits): first suffix array index `iSA` whose prefix is `>=` the `k`-mer (for `k = iL + 1`, k-mer integer `indPref` has base 0 in the highest 2 bits and base `iL` in the lowest 2 bits).
* Bit `SAiMarkNbit = GstrandBit + 1` (bit 33, mask `SAiMarkNmaskC`): **set** iff at least one suffix immediately following this `k`-mer in `SA` (before the next present `k`-mer) has a non-ACGT base (`> 3`, i.e., `N` or `spacer=5`) within its first `k` bases. That means the SA range `[iSA1, iSA2]` is contaminated with shorter/N-containing suffixes and cannot skip binary search!
* Bit `SAiMarkAbsentBit = GstrandBit + 2` (bit 34, mask `SAiMarkAbsentMaskC`): **set** iff this `k`-mer does **not** appear in `SA`; in that case the lower bits hold the next present `iSA` (or `nSA` past the last present `k`-mer).

### 2.7 Text index & annotation tables **[source + verified]**

* **`sjdbInfo.txt`** (`sjdbPrepare.cpp` L200, L215; `Genome_genomeLoad.cpp` L487–519):
  * Line 1: `<sjdbN>\t<sjdbOverhang>` (`621870\t100`).
  * Lines `2..sjdbN+1`: `<sjdbStart>\t<sjdbEnd>\t<motif>\t<shiftLeft>\t<shiftRight>\t<strand>` (6 tab-separated integers; `sjdbStart`, `sjdbEnd` are 0-based global genome coordinates of the intron's first and last bases, **left-shifted by `shiftLeft` when `motif == 0`**, unshifted when `motif > 0`).
  * On load (`Genome_genomeLoad.cpp` L513–518):
    ```
    sjDstart[i] = sjdbStart[i] - sjdbOverhang + (sjdbMotif[i] == 0 ? sjdbShiftLeft[i] : 0)
    sjAstart[i] = sjdbEnd[i] + 1              + (sjdbMotif[i] == 0 ? sjdbShiftLeft[i] : 0)
    ```
* **`sjdbList.out.tab`** (`sjdbPrepare.cpp` L217–219): `<chrName>\t<start_1based_unshifted>\t<end_1based_unshifted>\t<+|-|.>`.
* **`sjdbList.fromGTF.out.tab`** (`GTF_transcriptGeneSJ.cpp` L160–170): `<chrName>\t<start_1based>\t<end_1based>\t<+|-|.>\t<comma_sep_1based_gene_indices>`.
* **`geneInfo.tab`** (`GTF_transcriptGeneSJ.cpp` L55–60): line 1 = `nGe`; lines `2..nGe+1` = `<gene_id>\t<gene_name>\t<gene_type>` (in GTF first-appearance order; defaults: `gene_name = gene_id`, `gene_type = MissingGeneType` at `GTF.cpp` L127–133).
* **`transcriptInfo.tab`** (`GTF_transcriptGeneSJ.cpp` L86–111; `Transcriptome.cpp` L35–58):
  * Line 1 = `nTr`.
  * Sorted by `(trStart, trEnd, trId, exStart, exEnd)` (`GTF_transcriptGeneSJ.cpp` L84).
  * Each line: `<trID>\t<trS>\t<trE>\t<trEmax>\t<trStr>\t<trExN>\t<trExI>\t<trGene>` where `trS`, `trE` are 0-based global genomic start/end (inclusive) of the transcript, `trEmax` is the prefix maximum of `trE` over `0..itr` (computed at L105 as `trend = max(trend, prev_trE)` — note the quirk: `trEmax[itr]` is actually `max(trE[0..itr-1])` except `trEmax[0] == trE[0]`!), `trStr` is `1` (`+`), `2` (`-`), `0` (`.`), `trExN` = exon count, `trExI` = starting index into `exonInfo.tab`, `trGene` = 0-based gene index.
* **`exonInfo.tab`** (`GTF_transcriptGeneSJ.cpp` L88–112; `Transcriptome.cpp` L63–72):
  * Line 1 = `nEx`.
  * Each line: `<exStart - trS>\t<exEnd - trS>\t<exLenCum>` (0-based transcript-start-relative inclusive exon start/end, and cumulative exonic length of previous exons in the same transcript).
  * Transcript length (`Transcriptome.cpp` L70–71): `iex1 = trExI[t] + trExN[t] - 1; trLen[t] = exLenCum[iex1] + exSE[2*iex1 + 1] - exSE[2*iex1] + 1`.
* **`exonGeTrInfo.tab`** (`GTF_transcriptGeneSJ.cpp` L45–53): line 1 = `nEx`; lines sorted by `(exStart, exEnd, strand, geneIdx, origTrIdx)`: `<exS>\t<exE>\t<strand>\t<geneIdx>\t<origTrIdx>` (used by `GeneCounts` and `STARsolo GeneFull`, not by `TranscriptomeSAM`).

---

## 3. Pass 1 & seed search

### 3.1 Input parsing & paired-read base encoding (`ReadAlignChunk_processChunks.cpp`, `readLoad.cpp`, `ReadAlign_oneRead.cpp`) **[source]**

* **FASTQ read ID & Illumina QC flag** (`ReadAlignChunk_processChunks.cpp` L111–141):
  * Reads the first whitespace-delimited token of mate 1's `@` header (`readID`, stripping trailing ASCII `< 33`).
  * If there is a second whitespace-delimited token `field2` and `field2.length() >= 3 && field2[1] == ':' && field2[2] == 'Y' && field2[3] == ':'`, sets `readFilter = 'Y'` (sets SAM `0x200` QC-fail flag), else `'N'`.
  * **Name trimming** (`readLoad.cpp` L95–98): trims `readName` at the first occurrence of any character in `readNameSeparatorChar` (`'/'` by default), so `@ERR188140.1/1` → `readName = "@ERR188140.1"`, and BAM QNAME uses `readName + 1` (`"ERR188140.1"`). Note: mate 2's header line is ignored; mate 1's ID is copied to both mates (`ReadAlignChunk_processChunks.cpp` L133–140).
* **Sequence conversion** (`SequenceFuns.cpp` L131–146): `A/a → 0`, `C/c → 1`, `G/g → 2`, `T/t → 3`, everything else → `4`. Raw ASCII sequence is preserved in `Read0[0..1]` for BAM output; raw ASCII quality in `Qual0[0..1]`.
* **Paired-end concatenation (`ReadAlign_oneRead.cpp` L35–72)**:
  * Let `readLength[0] = L1`, `readLength[1] = L2`.
  * `Lread = L1 + L2 + 1` (single-end: `Lread = L1`, `readLength[1] = 0`).
  * `Read1[0]` (length `Lread`) is constructed as:
    ```
    Read1[0][0 .. L1-1]       = Read1_mate0[0 .. L1-1]
    Read1[0][L1]              = MARK_FRAG_SPACER_BASE (11)
    Read1[0][L1+1 .. Lread-1] = revcomp_num(Read1_mate1[0 .. L2-1])
    ```
    where `complementSeqNumbers` (`SequenceFuns.cpp` L4–14) maps `0↔3`, `1↔2`, and leaves `4` and `11` unchanged.
  * `Read1[1]` (length `Lread`) = `complementSeqNumbers(Read1[0])` (same order, not reversed; used during suffix comparisons on the opposite strand).
  * `Read1[2]` (length `Lread`) = `reverse(Read1[1])` = `Read1_mate1 || 11 || revcomp_num(Read1_mate0)` (full reverse complement of `Read1[0]`, used during stitching/scoring on `roStr == 1`).
* **Per-read mismatch ceiling** (`ReadAlign_oneRead.cpp` L78):
  ```
  outFilterMismatchNmaxTotal = min(outFilterMismatchNmax, (uint)(outFilterMismatchNoverReadLmax * (readLength[0] + readLength[1])))
  ```
  With defaults (`10`, `1.0`), this is `min(10, L1 + L2)`.

### 3.2 Read splitting & seed start schedule (`SequenceFuns.cpp` L411–444, `ReadAlign_mapOneRead.cpp` L16–93) **[source]**

1. **`qualitySplit(Read1[0], Lread, maxNsplit=10, seedSplitMin=12, splitR)`**:
   * Scans `Read1[0]` left-to-right, splitting on any base `> 3` (`N = 4` or `MARK_FRAG_SPACER_BASE = 11`).
   * Whenever `r[iR] == 11`, increments `iFrag` (`0` for mate 1, `1` for mate 2).
   * Keeps every contiguous ACGT run of length `>= seedSplitMin` (`12`), up to `maxNsplit` (`10`) runs, recording `splitR[0][ip] = start`, `splitR[1][ip] = len`, `splitR[2][ip] = iFrag`.
   * If `Nsplit == 0`, sets `splitR[1][0] = longest_run_len`, `mapMarker = MARKER_NO_GOOD_PIECES`, `nW = 0` (read unmapped: other).
2. **Effective `seedSearchStartLmax`** (`ReadAlign_mapOneRead.cpp` L41–42):
   ```
   seedSearchStartLmax_eff = min(P.seedSearchStartLmax, (uint)(P.seedSearchStartLmaxOverLread * (Lread - 1)))
   ```
   *(Quirk: for single-end reads, `Lread - 1 = readLength[0] - 1`.)*
3. **Seed search loop** (`ReadAlign_mapOneRead.cpp` L44–93):
   For each good piece `ip = 0..Nsplit-1`:
   * `Nstart = (P.seedSearchStartLmax > 0 && seedSearchStartLmax_eff < splitR[1][ip]) ? (splitR[1][ip] / seedSearchStartLmax_eff + 1) : 1`
   * `Lstart = splitR[1][ip] / Nstart` (integer division).
   * `flagDirMap = true`.
   * For `iDir = 0` (left-to-right, `dirR = true`) then `iDir = 1` (right-to-left, `dirR = false`):
     * For `istart = 0..Nstart-1`:
       * Skip if `!flagDirMap && istart == 0`.
       * `Lmapped = 0`.
       * `while (istart * Lstart + Lmapped + P.seedMapMin < splitR[1][ip])` (strict `<`, default `seedMapMin = 5`):
         * `Shift = (iDir == 0) ? (splitR[0][ip] + istart*Lstart + Lmapped) : (splitR[0][ip] + splitR[1][ip] - istart*Lstart - 1 - Lmapped)`
         * `seedLength = splitR[1][ip] - Lmapped - istart*Lstart`
         * Call `maxMappableLength2strands(Shift, seedLength, iDir, 0, mapGen.nSA - 1, L, splitR[2][ip])`
         * **Source quirk (`L74`)**: `if (iDir == 0 && istart == 0 && Lmapped == 0 && Shift + L == splitR[1][ip]) flagDirMap = false;`
           *(Compares `Shift + L == splitR[1][ip]`, NOT `splitR[0][ip] + splitR[1][ip]`! Thus `flagDirMap` only becomes `false` when `splitR[0][ip] == 0`—i.e., `ip == 0` starting at base 0—and the first forward MMP covers the entire piece; for mate 2 or post-`N` pieces, `Shift > 0` so `flagDirMap` remains `true` and `iDir == 1, istart == 0` is still searched.)*
         * `Lmapped += L`.
   * (`P.seedSearchLmax == 0` by default, so L81–87 is inactive.)

### 3.3 MMP search: `SAindex` lookup + `SA` binary search (`ReadAlign_maxMappableLength2strands.cpp`, `SuffixArrayFuns.cpp`) **[source]**

For `gSAsparseD = 1`, `iDist` runs only for `0` (`ReadAlign_maxMappableLength2strands.cpp` L18–107):

1. **Compute `Lmax`-mer integer `ind1`** (`L23–37`):
   * `Lmax = min(gSAindexNbases, pieceLength)`.
   * If `dirR` (`iDir == 0`): pack `Read1[0][pieceStart .. pieceStart + Lmax - 1]` (2 bits/base, MSB first).
   * If `!dirR` (`iDir == 1`): pack `3 - Read1[0][pieceStart - ii]` for `ii = 0..Lmax-1` (reverse complement walking left).
2. **`SAi` prefix shrink loop** (`L40–49`):
   * Starting at `Lind = Lmax`, read `iSA1 = SAi[genomeSAindexStart[Lind - 1] + ind1]`.
   * While `(iSA1 & SAiMarkAbsentMaskC) != 0` and `Lind > 0`: decrement `Lind`, `ind1 >>= 2`, re-read `iSA1`.
   * *(Note: for any real human genome, all 1-mers A/C/G/T exist so `Lind >= 1`.)*
3. **Upper bound `iSA2`** (`L52–64`):
   * If `genomeSAindexStart[Lind - 1] + ind1 + 1 < genomeSAindexStart[Lind]`:
     * Read `v = SAi[genomeSAindexStart[Lind - 1] + ind1 + 1]`.
     * If `(v & SAiMarkAbsentMaskC) == 0`: `iSA2 = (v & SAiMarkNmask) - 1`, `iSA2good = true`.
     * Else: `iSA2 = nSA - 1`, `iSA2good = false`.
   * Else: `iSA2 = nSA - 1`, `iSA2good = false`.
4. **Three fast/slow paths** (`L73–97`, `iSA1noN = (iSA1 & SAiMarkNmaskC) == 0`):
   * **Path A (`Lind < gSAindexNbases && iSA1noN && iSA2good`)**: the `Lind+1`-mer was absent from `SA` and the `Lind`-mer range has no N/spacer suffixes; no binary search needed: `indStartEnd = [iSA1, iSA2]`, `Nrep = iSA2 - iSA1 + 1`, `maxL = Lind`.
   * **Path B (`iSA1 == iSA2 && iSA1noN && iSA2good`)**: unique hit already; `indStartEnd = [iSA1, iSA1]`, `Nrep = 1`, `maxL = compareSeqToGenome(mapGen, Read1, pieceStart, pieceLength, Lind, iSA1, dirR, compRes)`.
   * **Path C (general SA binary search)**: set initial matched length `maxL = (iSA2good && iSA1noN) ? Lind : 0`, and call `maxMappableLength(mapGen, Read1, pieceStart, pieceLength, iSA1 & SAiMarkNmask, iSA2, dirR, maxL, indStartEnd)`.
5. **`compareSeqToGenome(mapGen, s2, S, N, L, iSA, dirR, compRes)`** (`SuffixArrayFuns.cpp` L10–104):
   * Extracts `SAstr = SA[iSA]`, `dirG = (SAstr >> GstrandBit) == 0`, `SAstr &= GstrandMask`.
   * Compares query bases against genome suffix starting at offset `L` up to `N - 1`. All 4 `(dirR, dirG)` combinations avoid complementing on-the-fly by picking `s2[0]` vs `s2[1]` (`complement`):
     * `(dirR=T, dirG=T)`: compare `s2[0][S + L + ii]` vs `G[SAstr + L + ii]`; `compRes = (s > g)`.
     * `(dirR=T, dirG=F)`: compare `s2[1][S + L + ii]` vs `G[nGenome - 1 - SAstr - L - ii]`; `compRes = !(s > g || g > 3)` (since complementing reverses `0..3` order, while `g > 3` i.e. `N=4, spacer=5` stays `> 3` after complement, so any `s <= 3` is `< g`!).
     * `(dirR=F, dirG=T)`: compare `s2[1][S - L - ii]` vs `G[SAstr + L + ii]`; `compRes = (s > g)`.
     * `(dirR=F, dirG=F)`: compare `s2[0][S - L - ii]` vs `G[nGenome - 1 - SAstr - L - ii]`; `compRes = !(s > g || g > 3)`.
   * Returns `ii + L` at first mismatch (`compRes == true` iff query > genome suffix in SA order), or `N` on exact match (`compRes` untouched).
6. **`maxMappableLength`** (`SuffixArrayFuns.cpp` L133–207) & **`findMultRange`** (`L106–131`):
   * Evaluates `L1 = compare(i1)`, `L2 = compare(i2)`, `L = min(L1, L2)`. Tracks shift history `(i1a, L1a, i1b, L1b)` and `(i2a, L2a, i2b, L2b)` whenever `L3 > L1` or `L3 > L2`.
   * Binary searches `i3 = medianUint2(i1, i2) = i1/2 + i2/2 + (i1%2 + i2%2)/2` while `i1 + 1 < i2`, stopping early if `L3 == N`.
   * If `L3 < N`, picks `(i3, L3) = (L1 > L2) ? (i1, L1) : (i2, L2)` (note `>=` goes to `i2`).
   * Calls `findMultRange` left and right from `i3` to find the exact maximal SA interval `[i1, i2]` where `compare(..., L3, ...) == L3`. Returns `Nrep = i2 - i1 + 1`.

### 3.4 Seed storage (`ReadAlign_storeAligns.cpp`) **[source]**

* If `Nrep > P.seedMultimapNmax` (`10,000`): discard seed (still updates `multNmin` / `multNminL`), return (`L17–20`).
* Otherwise `nA += Nrep`, `rStart = (iDir == 0) ? Shift : (Shift + 1 - L)`.
* Because `#define OPTIM_STOREaligns_SIMPLE` is active (`L27`):
  * Inserts `(rStart, L, iDir, Nrep, SAstart, SAend, iFrag)` into `PC[0..nP-1]` sorted ascending by `rStart`, and for equal `rStart` **descending by `L`** (`L31–44`).
  * Exact duplicate `(rStart, L)` is dropped (`L34`, note `nA` was already incremented at `L23`, which is harmless because `nA` is only checked for `> 0` at `ReadAlign_mapOneRead.cpp` L108–112).
  * Exceeding `seedPerReadNmax` (`1000`) is a fatal error (`L46–51`).

### 3.5 Anchor selection, genomic window binning, and seed assignment (`ReadAlign_stitchPieces.cpp`, `ReadAlign_createExtendWindowsWithAlign.cpp`, `ReadAlign_assignAlignToWindow.cpp`, `sjAlignSplit.cpp`) **[source]**

1. **Coordinate normalization from SA entry `(a1_raw, aDir, aLength, rStart_orig)` to `+`-strand genomic coordinates** (`ReadAlign_stitchPieces.cpp` L53–65, L143–158):
   * `aStr = a1_raw >> GstrandBit`; `a1 = a1_raw & GstrandMask`.
   * Four cases (`revertStrand` is always `false`):
     * `aDir == 0, aStr == 0`: `aStr = 0`, `a1 = a1`, `aRstart = rStart_orig`
     * `aDir == 1, aStr == 0`: `aStr = 1`, `a1 = a1`, `aRstart = Lread - (aLength + rStart_orig)`
     * `aDir == 0, aStr == 1`: `aStr = 1`, `a1 = nGenome - (aLength + a1)`, `aRstart = Lread - (aLength + rStart_orig)`
     * `aDir == 1, aStr == 1`: `aStr = 0`, `a1 = nGenome - (aLength + a1)`, `aRstart = rStart_orig`
   * Note: `aStr == 0` uses `Read1[0]` (`roStr = 0`); `aStr == 1` uses `Read1[2]` (`roStr = 1`), and `aRstart` is in that strand's read coordinates!
2. **SJDB seed splitting (`sjAlignSplit.cpp` L3–15)**:
   * If `a1 >= mapGen.sjGstart`:
     * `sj1 = (a1 - sjGstart) % sjdbLength`.
     * Seed is **kept only if it strictly crosses the splice boundary**: `sj1 < sjdbOverhang && sj1 + aLength > sjdbOverhang` (otherwise discarded, since an identical hit already exists on the main genomic chromosome!).
     * Splits into two genomic sub-seeds sharing `isj = (a1 - sjGstart) / sjdbLength`:
       * Donor: `a1D = sjDstart[isj] + sj1`, `aLengthD = sjdbOverhang - sj1`, `rStartD = aRstart`
       * Acceptor: `a1A = sjAstart[isj]`, `aLengthA = aLength - aLengthD`, `rStartA = aRstart + aLengthD`.
3. **Pass A — Create & merge anchor windows** (`ReadAlign_stitchPieces.cpp` L40–93, `ReadAlign_createExtendWindowsWithAlign.cpp` L7–84):
   * Clear `winBin[0..1][0..winBinN-1]` to `uintWinBinMax` (`65535`).
   * Iterate `iP = 0..nP-1` with `PC[iP][PC_Nrep] <= winAnchorMultimapNmax` (`50`), and `iSA = SAstart..SAend`.
   * For each genomic locus `(a1, aStr)` (for SJDB seeds, both `a1D` and `a1A`), compute `aBin = a1 >> winBinNbits` (`16`, 64 KiB bins).
   * If `winBin[aStr][aBin] == 65535`:
     * Search left up to `winAnchorDistNbins` (`9`) bins for an occupied bin on the **same chromosome** (`chrBin[iBin >> winBinChrNbits] == chrBin[aBin >> winBinChrNbits]`). If found, merge left (`iWin = winBin[aStr][iBin]`, mark bins `iBin+1..aBin` with `iWin`).
     * Search right up to `winAnchorDistNbins` (`9`) bins on the same chromosome. If found, extend to the end of the right window `iWinRight`: if also merged left, `iWin` absorbs `iWinRight` and marks `WC[iWinRight] = {gStart=1, gEnd=0}` (dead); else `iWin = iWinRight` and marks `aBin..iBinRight`.
     * If neither merged, create new window `iWin = nW++` (`WC_Chr`, `WC_Str`, `WC_gStart = WC_gEnd = aBin`). If `nW >= alignWindowsPerReadNmax` (`10000`), clamp `nW = alignWindowsPerReadNmax - 1` and break out of this piece's `iSA` loop.
4. **Flank extension** (`ReadAlign_stitchPieces.cpp` L96–118):
   * For each live window `iWin = 0..nW-1` (`WC_gStart <= WC_gEnd`), extend `WC_gStart` left by up to `winFlankNbins` (`4`) bins and `WC_gEnd` right by up to `winFlankNbins` (`4`) bins, staying on the same chromosome (`chrBin[(wb±1) >> winBinChrNbits] == WC_Chr`), overwriting `winBin[WC_Str][wb] = iWin`. (Note: later windows can overwrite flanks of earlier windows if within `2*winFlankNbins` but `> winAnchorDistNbins`—impossible with default `4` and `9` since `2*4 = 8 < 9`, so flanks never collide under defaults.)
5. **Pass B — Assign all seeds (anchors and non-anchors) to windows** (`ReadAlign_stitchPieces.cpp` L129–185, `ReadAlign_assignAlignToWindow.cpp` L6–130):
   * For every `iP = 0..nP-1` and `iSA = SAstart..SAend`, compute `(a1, aLength, aStr, aRstart, aAnchor = (aNrep <= winAnchorMultimapNmax), sjA)` (splitting SJDB seeds into donor & acceptor with `sjA = isj`, else `sjA = (uint)-1`).
   * Look up `iW = winBin[aStr][a1 >> winBinNbits]`. Return if `iW == 65535` or `(!aAnchor && aLength < WALrec[iW])`.
   * **Collinear overlap deduplication** (`L14–65`): scan `WA[iW][0..nWA[iW]-1]` for an existing seed with same `aFrag`, same `sjA`, same diagonal `a1 + WA_rStart == WA_gStart + aRstart`, and overlapping read interval (`aRstart in [wR, wR+wL)` or `aRstart+aLength in [wR, wR+wL)`). If found: if `aLength > WA_Length`, replace it in-place and re-sort by `aRstart`; either way return.
   * **Window capacity eviction** (`L68–99`): if `nWA[iW] == seedPerWindowNmax` (`50`):
     * Set `WALrec[iW]` to the minimum `WA_Length` among non-anchor seeds (`WA_Anchor != 1`).
     * If all 50 seeds are anchors (`WALrec[iW] == Lread + 1`): set `mapMarker = MARKER_TOO_MANY_ANCHORS_PER_WINDOW`, `nW = 0`, return (**kills all windows for this read**!).
     * Drop all non-anchor seeds with `WA_Length <= WALrec[iW]`.
   * **Insert** (`L101–129`): if `aAnchor || aLength > WALrec[iW]`, insert into `WA[iW]` sorted ascending by `aRstart` (ties keep earlier seed first via strict `<` at L109), and update `WlastAnchor[iW] = max(WlastAnchor[iW], iA)` if `aAnchor`.
   * Before stitching each non-empty window (`ReadAlign_stitchPieces.cpp` L277–279): mark `WA[iW][WlastAnchor[iW]][WA_Anchor] = 2` (last anchor sentinel; note `WlastAnchor` can become stale after eviction/re-insertion in edge cases—port verbatim!).

---

## 4. Seed stitching, extension, splice junction scoring & filtering

### 4.1 Recursive window stitching (`ReadAlign_stitchPieces.cpp` L269–349, `stitchWindowAligns.cpp`) **[source]**

For each non-empty window `iW` (`nWA[iW] > 0`), `stitchWindowAligns(iA=0, nA=nWA[iW], Score=0, ...)` explores subsets of `WA[iW][0..nA-1]` recursively (`stitchWindowAligns.cpp` L310–353):

* At step `iA < nA`:
  * **Branch 1 (include seed `iA`)**:
    * If `trA.nExons == 0`: initialize first exon from `WA[iA]` (`dScore = WA_Length * 1`, `nMatch = WA_Length`).
    * Else: call `dScore = stitchAlignToTranscript(tR2, tG2, WA_rStart, WA_gStart, WA_Length, WA_iFrag, WA_sjA, ...)` on a copy `trAi`.
    * If `dScore > -1000000`: increment `trAi.nUnique` if `WA_Nrep == 1`, `trAi.nAnchor` if `WA_Anchor > 0`, and recurse with `iA + 1`, `Score + dScore`, `tR2 = WA_rStart + WA_Length - 1`, `tG2 = WA_gStart + WA_Length - 1`.
  * **Branch 2 (exclude seed `iA`)**:
    * Executed iff `WA[iA][WA_Anchor] != 2 || trA.nAnchor > 0` (forces every transcript to contain at least one anchor seed!).
* At leaf `iA >= nA`: finalize (extension → filters → genomic-length penalty → deduplication & ranking inside window, §4.4).

### 4.2 Pairwise seed stitching (`stitchAlignToTranscript.cpp`) **[source]**

Given previous transcript `trA` ending at `(rAend, gAend)` and new seed `B` at `(rBstart, gBstart, L, iFragB, sjAB)`:

* Reject if `trA->nExons >= MAX_N_EXONS (20)` (`return -1000010`, L12–13).
* **Case 1: Fast SJDB-split pair** (`L18–34`): `sjAB != -1 && lastExon.sjA == sjAB && lastExon.iFrag == iFragB && rBstart == rAend + 1 && gAend + 1 < gBstart`:
  * If `sjdbMotif[sjAB] == 0` and `(L <= sjdbShiftRight[sjAB] || lastExon.L <= sjdbShiftLeft[sjAB])`: reject (`-1000006`).
  * Append exon `B`, set `canonSJ = sjdbMotif[sjAB]`, `shiftSJ = [sjdbShiftLeft, sjdbShiftRight]`, `sjAnnot = 1`, `sjStr = sjdbStrand[sjAB]`, `nMatch += L`, `Score = L + sjdbScore` (`L + 2`).
* **Case 2: General same-fragment stitching** (`lastExon.iFrag == iFragB`, `L39–351`):
  * Reject if `rBend <= rAend` (`-1000001`) or `gBend <= gAend` (`-1000002`).
  * If `rBstart <= rAend`: clip 5' of `B` by `shift = rAend - rBstart + 1`: `gBstart += shift`, `rBstart = rAend + 1`, `L = rBend - rBstart + 1`.
  * `Score = L` (`+1` per base of trimmed `B`), `gGap = gBstart - gAend - 1`, `rGap = rBstart - rAend - 1` (`>= 0`), `gBstart1 = gBstart - rGap - 1`.
  * **Subcase 2a (`gGap == 0 && rGap == 0`)**: adjacent; merges directly into previous exon (`EX_L += rBend - rAend`).
  * **Subcase 2b (`gGap > 0 && rGap > 0 && rGap == gGap`)** (`L80–93`): gapless mismatch fill across `ii = 1..rGap`:
    * If `G[gAend+ii] < 4 && R[rAend+ii] < 4`: match → `Score += 1, nMatch++`; mismatch → `Score -= 1, nMM++`. (`N` in read or genome contributes `0` to score, `nMatch`, and `nMM`.)
    * Merges into previous exon (`EX_L += rBend - rAend`).
  * **Subcase 2c (`gGap > rGap`: Deletion or Splice Junction)** (`L95–254`):
    * `Del = gGap - rGap`. If `alignIntronMax > 0 && Del > alignIntronMax`: reject (`-1000003`).
    * **Step 1 — Backtrack donor start `jR1`** (`L104–109`): starting from `jR1 = 1, Score1 = 0`, decrement `jR1` while `Score1 + scoreStitchSJshift >= 0 && lastExon.L + jR1 > 1`, subtracting `1` from `Score1` whenever `R[rAend+jR1] != G[gBstart1+jR1] && G[gBstart1+jR1] < 4 && R[rAend+jR1] == G[gAend+jR1]`. (Default `scoreStitchSJshift = 1`.)
    * **Step 2 — Forward scan for optimal splice/del break `jR`** (`L111–156`): from `jR1` while `jR1 < (int)rBend - (int)rAend`:
      * Update running differential score `Score1`: `+1` if `R[rAend+jR1] == G[gAend+jR1] && R[rAend+jR1] != G[gBstart1+jR1]`; `-1` if `R[rAend+jR1] != G[gAend+jR1] && R[rAend+jR1] == G[gBstart1+jR1]`.
      * If `Del >= alignIntronMin` (`21`), detect intron dinucleotide motif at donor `(G[gAend+jR1+1], G[gAend+jR1+2])` and acceptor `(G[gBstart1+jR1-1], G[gBstart1+jR1])`:

        | `jCan` | Intron dinucleotides | Strand (`2 - jCan%2`) | `jPen` (default) | `(jCan+1)/2` bucket |
        |---:|---|---|---:|---:|
        | `1` | `GT / AG` (`2,3 / 0,2`) | `1` (`+`) | `0` | `1` |
        | `2` | `CT / AC` (`1,3 / 0,1`) | `2` (`-`) | `0` | `1` |
        | `3` | `GC / AG` (`2,1 / 0,2`) | `1` (`+`) | `scoreGapGCAG` (`-4`) | `2` |
        | `4` | `CT / GC` (`1,3 / 2,1`) | `2` (`-`) | `scoreGapGCAG` (`-4`) | `2` |
        | `5` | `AT / AC` (`0,3 / 0,1`) | `1` (`+`) | `scoreGapATAC` (`-8`) | `3` |
        | `6` | `GT / AT` (`2,3 / 0,3`) | `2` (`-`) | `scoreGapATAC` (`-8`) | `3` |
        | `0` | Non-canonical | `0` (undef) | `scoreGapNoncan` (`-8`) | `0` |

        *(If `Del < alignIntronMin`, `jCan1 = -1` (deletion), `jPen1 = 0`.)*
      * `Score2 = Score1 + jPen1`. Strictly greater (`maxScore2 < Score2`, ties keep leftmost `jR`!) updates `(maxScore2, jR, jCan, jPen)`.
    * **Step 3 — Repeat shift calculation & left-flush** (`L159–173`):
      * Count left repeat `jjL` (up to `MAX_SJ_REPEAT_SEARCH + 1 = 256`, note `<= 255` loop condition at L160!) where `G[gAend - jjL + jR] == G[gBstart1 - jjL + jR] < 4`, and right repeat `jjR` similarly (`L164`).
      * If `jCan <= 0` (deletion or non-canonical junction): **flush left**: `jR -= jjL; if (lastExon.L + jR < 1) return -1000005; jjR += jjL; jjL = 0;`.
    * **Step 4 — Score bases around junction** (`L177–195`): for `ii = min(1, jR+1) .. max(rGap, jR)` with `g1 = (ii <= jR) ? (gAend+ii) : (gBstart1+ii)`:
      * Ignore if `G[g1] >= 4 || R[rAend+ii] >= 4`.
      * Match: if `1 <= ii <= rGap`, `Score += 1, nMatch++`.
      * Mismatch: `Score -= 1, nMM++`; if `ii < 1 || ii > rGap` (re-evaluated bases inside seed A or B), subtract the previously credited match (`Score -= 1, nMatch--`).
    * **Step 5 — SJDB lookup & gap penalty** (`L198–241`):
      * If `sjdbN > 0`: `binarySearch2(jS = gAend + jR + 1, jE = gBstart1 + jR, sjdbStart, sjdbEnd, sjdbN)`.
      * If found (`sjdbInd >= 0`):
        * `jCan = sjdbMotif[sjdbInd]`. If `jCan == 0`: require `L > sjdbShiftLeft[sjdbInd] && lastExon.L > sjdbShiftLeft[sjdbInd]` (else `-1000006`), shift `jR += sjdbShiftLeft[sjdbInd]`, require `rAend + jR < rBend` (else `-1000006`), set `jjL/jjR` from `sjdbShiftLeft/Right`.
        * Set `sjAnnot = 1`, `sjStr = sjdbStrand[sjdbInd]`, **`Score += sjdbScore` (`+2`)** (note: even if `Del < alignIntronMin`, an annotated SJDB hit becomes a junction!).
      * If not found (`sjdbInd < 0` or `sjdbN == 0`):
        * If `Del >= alignIntronMin`: `Score += scoreGap + jPen`.
        * Else (deletion): `Score += Del * scoreDelBase + scoreDelOpen` (`-2*Del - 2`), `jCan = -1`, `sjAnnot = 0`.
    * **Step 6 — Unannotated strand** (`L247–253`): if `sjAnnot == 0`, `sjStr = (jCan > 0) ? (2 - jCan % 2) : 0`.
  * **Subcase 2d (`rGap > gGap`: Insertion)** (`L255–305`):
    * `Ins = rGap - gGap`, `nIns = 1`.
    * If `gGap == 0`: `jR = 0`.
    * Else if `gGap < 0` (seeds overlap in genome): `jR = 0`, `Score -= (-gGap)`.
    * Else (`gGap > 0`): scan `jR1 = 1..gGap` to maximize `Score1` (strict `>` since `flushRight == false`), then score `ii = 1..gGap` with `r1 = rAend + ii + (ii <= jR ? 0 : Ins)`.
    * `Score += Ins * scoreInsBase + scoreInsOpen` (`-2*Ins - 2`), `jCan = -2`.
  * **Acceptance check** (`L314–316`):
    ```
    (trA->nMM + nMM <= outFilterMismatchNmaxTotal) &&
    (jCan < 0 || (jCan < 7 && nMM <= alignSJstitchMismatchNmax[(jCan + 1) / 2]))
    ```
    With default `alignSJstitchMismatchNmax = [0, INT32_MAX, 0, 0]`: **0 mismatches** are allowed in the stitched gap for non-canonical (`0`), GC/AG (`3,4`), and AT/AC (`5,6`) junctions, while GT/AG (`1,2`) and indels (`<0`) allow any `nMM` up to `outFilterMismatchNmaxTotal`! Note: for annotated junctions found via `binarySearch2` (`jCan = sjdbMotif`), the same mismatch check still applies!
* **Case 3: Cross-mate stitching** (`lastExon.iFrag != iFragB`, `L352–408`):
  * Requires `gBstart + trA->exons[0][EX_R] + alignEndsProtrude.nBasesMax >= trA->exons[0][EX_G] || trA->exons[0][EX_G] < trA->exons[0][EX_R]` (else `-1000008`).
  * If `alignMatesGapMax > 0` and `gBstart > lastExon.G + lastExon.L + alignMatesGapMax`: reject (`-1000004`).
  * `Score = L`.
  * Inner extension of mate A rightward (`dR = +1, dG = +1`, `L_ext = DEF_readSeqLengthMax = 650`, `Lprev = trA->nMatch`, `extendToEnd = ext[iFragA][1]`, `L374–381`).
  * Append exon `B` (`nMatch += L`).
  * Inner extension of mate B leftward (`dR = -1, dG = -1`, `extlen = ext[iFragB][1] ? 650 : gBstart - exons[0].G + exons[0].R`, `Lprev = trA->nMatch`, `L390–400`).
  * Mark `canonSJ[nExons - 1] = -3`, `sjAnnot = 0`, `nExons++`.

### 4.3 Local end extension (`extendAlign.cpp`) **[source]**

With `alignEndsType = Local` (`extendToEnd = false`, `extendAlign.cpp` L59–91):
* Walks `i = 0 .. L - 1` along `(rStart + dR*i, gStart + dG*i)`.
* Stops immediately if `(gStart + dG*i) == (uint)-1` (underflow) or `G[g] == 5` (chr boundary) or `R[r] == 11` (mate spacer).
* Skips (`continue`) if `R[r] > 3 || G[g] > 3` (`N`s incur 0 score and 0 mismatch).
* On match: `nMatch++`, `Score += 1`. If **`Score > trA->maxScore`** (strict `>`, so ties keep the shorter extension!) AND `nMM + nMMprev <= min(pMMmax * double(Lprev + i + 1), double(nMMmax))`, record `(extendL = i + 1, maxScore = Score, nMatch, nMM)`.
* On mismatch: if `nMM + nMMprev >= min(pMMmax * double(Lprev + L), double(nMMmax))`, `break` immediately (early termination); else `nMM++`, `Score -= 1`.
* Returns `extendL > 0`.

**Outer extension order at leaf** (`stitchWindowAligns.cpp` L23–81, `EXTEND_ORDER == 1`):
* If `trA.roStr == 0`: extend **left (start)** first (`vOrder = [0, 1]`), then **right (end)**.
* If `trA.roStr == 1`: extend **right (end)** first (`vOrder = [1, 0]`), then **left (start)**.
* Note `Lprev` passed to outer `extendAlign` is `tR2 - trA.rStart + 1` (span in `Read1`, **not** `trA.nMatch` as in inner mate extension!).

### 4.4 Leaf filters, genomic length penalty, and per-window ranking (`stitchWindowAligns.cpp` L83–307) **[source]**

Executed in this exact order after outer extensions:
1. **Reference-end soft-clip check** (`L83–87`): inactive when `alignSoftClipAtReferenceEnds = Yes`.
2. **Compute `rLength = sum(EX_L)`, `gLength = tG2 + 1 - gStart`** (`L90–94`).
3. **Splice overhang filter** (`L97–108`):
   * For each junction `isj = 0..nExons-2` with `canonSJ[isj] >= 0`:
     * If `sjAnnot[isj] == 1`: reject if
       * `exons[isj].L < alignSJDBoverhangMin` (`1`) AND `(isj == 0 || canonSJ[isj-1] == -3 || (sjAnnot[isj-1] == 0 && canonSJ[isj-1] >= 0))`, OR
       * `exons[isj+1].L < alignSJDBoverhangMin` (`1`) AND `(isj == nExons-2 || canonSJ[isj+1] == -3 || (sjAnnot[isj+1] == 0 && canonSJ[isj+1] >= 0))`.
       * Plus `L108`: if `nExons > 1 && sjAnnot[nExons-2] == 1 && exons[nExons-1].L < alignSJDBoverhangMin`, reject.
     * If `sjAnnot[isj] == 0`: reject if `exons[isj].L < alignSJoverhangMin + shiftSJ[isj][0]` OR `exons[isj+1].L < alignSJoverhangMin + shiftSJ[isj][1]` (`alignSJoverhangMin = 5`).
4. **Intron strand & motif consistency** (`L111–152`):
   * Count `intronMotifs[sjStr[iex]]` over all `canonSJ[iex] >= 0` (`sjN` total junctions).
   * `sjMotifStrand = (m[1] > 0 && m[2] == 0) ? 1 : (m[1] == 0 && m[2] > 0) ? 2 : 0`.
   * If `m[1] > 0 && m[2] > 0 && outFilterIntronStrands == "RemoveInconsistentStrands"`: **reject** (`L130–131`).
   * **Critical for target command (`L133–135`)**: `if (sjN > 0 && sjMotifStrand == 0 && outSAMstrandField.type == 1) return;` — because `--outSAMstrandField intronMotif` sets `type = 1`, **any spliced alignment whose junctions all have undefined strand (e.g., unannotated non-canonical junctions) is dropped!**
   * `outFilterIntronMotifs` (`None` here; `RemoveNoncanonical` drops any `canonSJ == 0`; `RemoveNoncanonicalUnannotated` drops `canonSJ == 0 && sjAnnot == 0`).
5. **Spliced mate minimum mapped length** (`L154–167`):
   * For each mate containing `nsj > 0` splice junctions, let `exl` be the sum of its exon lengths; reject if `exl < alignSplicedMateMapLmin (0)` OR `exl < (uint)(alignSplicedMateMapLminOverLmate * readLength[iFrag])` (`(uint)(0.66 * L_mate)`).
6. **Overlapping-mate consistency** (`L179–219`): for paired-end alignments containing both mates (`exons[0].iFrag != exons[last].iFrag`), let `iexM2` be the first exon after `canonSJ == -3`:
   * Reject if `exons[last].G + exons[last].L <= exons[0].G` (non-positive TLEN).
   * If mate 1 end `> mate 2 start`:
     * Reject protrusion: `exons[0].G > exons[iexM2].G + exons[0].R + nBasesMax` OR `mate1_end > exons[last].G + Lread - exons[last].R + nBasesMax`.
     * Verify that all overlapping splice junctions between mate 1 and mate 2 have identical intron start and end coordinates; reject if inconsistent.
7. **Genomic length log2 penalty** (`L221–225`):
   ```cpp
   Score += int(ceil(log2((double)(exons[nExons-1][EX_G] + exons[nExons-1][EX_L] - exons[0][EX_G]))
                     * scoreGenomicLengthLog2scale - 0.5));
   Score = max(0, Score);
   ```
   *(Double-precision `log2`, `* -0.25 - 0.5`, `ceil`, cast to `int`, clamped at `>= 0`.)*
8. **Per-window deduplication & insertion** (`L245–304`):
   * Candidate is kept only if `Score + outFilterMultimapScoreRange >= wTr[0]->maxScore` (or single-mate within `maxScoreMate[iFrag]`, or chimeric enabled).
   * Deduplicates against existing window transcripts `wTr[0..*nWinTr-1]` using `blocksOverlap(trA, *wTr[iTr])` (`blocksOverlap.cpp` L3–40, exact read+genomic diagonal overlap in bases):
     * `uNew = trA.mappedLength - nOverlap`, `uOld = wTr[iTr]->mappedLength - nOverlap`.
     * If `uNew == 0 && Score < wTr[iTr]->maxScore`: discard new candidate.
     * Else if `uOld == 0`: remove old transcript (even if `Score < old` when `uNew > 0`, or `Score >= old` when `uNew == 0`).
   * Insert sorted **descending by `Score`**, tie-broken **ascending by `gLength`** (`L289`), capped at `alignTranscriptsPerWindowNmax` (`100`).
9. **Best transcript across windows (`ReadAlign_stitchPieces.cpp` L328–330)**:
   * Updates `trBest` if `trAll[iW1][0]->maxScore > trBest->maxScore || (maxScore == trBest->maxScore && gLength < trBest->gLength)` (ties keep earlier window).

### 4.5 Multimapper selection, final read filter, primary flag & MAPQ (`ReadAlign_multMapSelect.cpp`, `ReadAlign_mappedFilter.cpp`, `ReadAlign_alignBAM.cpp`) **[source]**

1. **`multMapSelect()`** (`ReadAlign_multMapSelect.cpp` L8–95):
   * `maxScore = trBest->maxScore`.
   * Collects every `trAll[iW][iTr]` across `iW = 0..nW-1, iTr = 0..nWinTr[iW]-1` with `maxScore_tr + outFilterMultimapScoreRange >= maxScore` (default range = `1`) into `trMult[0..nTr-1]`.
   * If `nTr == 0 || nTr > outFilterMultimapNmax (20)`: returns early (read will be filtered as unmapped).
   * Primary flag selection (`L58–92`, with `--outMultimapperOrder Old_2.4`, `--outSAMprimaryFlag OneBestScore`, `--outSAMmultNmax -1`):
     * If `nTr == 1`: `trMult[0]->primaryFlag = true`.
     * If `nTr > 1`: **`trBest->primaryFlag = true`** (all other `trMult[i]` remain `primaryFlag = false` → BAM `0x100`). **No RNG is called and `trMult` is NOT reordered!**
2. **`mappedFilter()`** (`ReadAlign_mappedFilter.cpp` L3–21):
   Checked in strict priority order (determines `Log.final.out` unmapped category):
   * `unmapType = 0` (`unmappedOther`): `nW == 0`
   * `unmapType = 1` (`unmappedShort`):
     * `trBest->maxScore < outFilterScoreMin (0)` OR
     * `trBest->maxScore < (intScore)(outFilterScoreMinOverLread * (Lread - 1))` OR
     * `trBest->nMatch < outFilterMatchNmin (0)` OR
     * `trBest->nMatch < (uint)(outFilterMatchNminOverLread * (Lread - 1))`
     *(Truncation toward zero of `0.66 * (Lread - 1)`!)*
   * `unmapType = 2` (`unmappedMismatch`):
     * `trBest->nMM > outFilterMismatchNmaxTotal` OR
     * `double(trBest->nMM) / double(trBest->rLength) > outFilterMismatchNoverLmax (0.3)`
   * `unmapType = 3` (`unmappedMulti`): `nTr > outFilterMultimapNmax (20)`
   * Otherwise `unmapType = -1` (mapped!).
3. **MAPQ** (`ReadAlign_alignBAM.cpp` L276–283):
   * `nTrOut == 1` → `outSAMmapqUnique` (`255`)
   * `nTrOut == 2` → `3`
   * `nTrOut == 3 || nTrOut == 4` → `1`
   * `nTrOut >= 5` → `0`
   *(Formula corresponds to `int(-10 * log10(1 - 1/nTrOut))` binned at 1, 2, 3–4, ≥5; applies identically to both genomic and transcriptome BAMs using `nTr` and `nAlignT` respectively!)*
4. **Tags** (`ReadAlign_alignBAM.cpp` L9–45, L290–334):
   * `NH`: integer `nTrOut` (`nTr` genomic, `nAlignT` transcriptome).
   * `HI`: integer `iTrOut + outSAMattrIHstart` (`1`-based: `1..nTrOut`).
   * `AS`: integer `trOut.maxScore` (total paired score including `sjdbScore` and genomic length penalty; same value on both mates).
   * `NM`, `MD` (`samAttrNM_MD`, L9–45): computed **per mate** (`iEx1..iEx2`) against `genOut.G`:
     * Every aligned position where `r1 != g1 || r1 == 4 || g1 == 4` (**`N` in read OR genome counts as a mismatch in `NM` and emits reference base in `MD`!**) increments `nMM`, appends `<matchN><NT(g1)>` to `MD`, resets `matchN = 0`.
     * Across exon gaps inside the mate (`iex < iEx2`):
       * If `canonSJ[iex] < 0`: `nD += gapG` (deletions only; splice junctions `>= 0` are excluded from `NM`).
       * `nI += gapR` (insertions).
       * If `canonSJ[iex] == -1`: appends `<matchN>^<deleted_ref_bases>` to `MD`, resets `matchN = 0`.
     * Trailing `<matchN>` appended to `MD`; `NM = nMM + nI + nD`.
   * `RG`: string `P.outSAMattrRG[readFilesIndex]` (`"NA12716_20M"`).
   * `XS`: char `'+'` if `trOut.sjMotifStrand == 1`, `'-'` if `trOut.sjMotifStrand == 2`; **omitted** if `sjMotifStrand == 0` (unspliced reads).

---

## 5. Two-pass mode & SJDB insertion

### 5.1 Pass-1 execution (`twoPassRunPass1.cpp`) **[source]**

When `--twopassMode Basic`:
1. Copies `genomeMain1 = genomeMain` and `P1 = P` with all outputs disabled except `outSJ` (`P1.outFileNamePrefix = "<prefix>_STARpass1/"`, `P1.outSAMtype[0] = "None"`, `P1.quant.yes = false`, `P1.pCh.segmentMin = 0`, `P1.wasp.yes = false`, `P1.pSolo.yes = false`).
2. Spawns `runThreadN` mapping threads on the input FASTQ streams (`mapThreadsSpawn(P1, RAchunk1)`).
3. Calls `outputSJ(RAchunk1, P1)` to collapse, filter, and write `<prefix>_STARpass1/SJ.out.tab` and `<prefix>_STARpass1/Log.final.out`.
4. Sets `P.twoPass.pass2 = true`, `P.twoPass.pass1sjFile = "<prefix>_STARpass1/SJ.out.tab"`.
5. Calls `sjdbInsertJunctions(P, genomeMain, genomeMain1, sjdbLoci)` to insert novel Pass-1 junctions into `genomeMain`.
6. Closes and reopens the input FASTQ streams for Pass 2 (`P.closeReadsFiles(); P.openReadsFiles();`).

### 5.2 Splice junction collection & `SJ.out.tab` filtering (`ReadAlign_outputTranscriptSJ.cpp`, `OutSJ.cpp`, `outputSJ.cpp`) **[source]**

1. **Per-read recording** (`ReadAlign_outputAlignments.cpp` L76–87, `ReadAlign_outputTranscriptSJ.cpp` L4–56):
   * Runs for every mapped read (`unmapType < 0`) if `outSJfilterReads == "All"` (or `nTr == 1` if `"Unique"`).
   * Iterates all alignments `iTr = 0..nTr-1` and all junctions `canonSJ[iex] >= 0`:
     * `start = exons[iex].G + exons[iex].L` (0-based first base of intron).
     * `gap = exons[iex+1].G - start` (intron length).
     * `overhangLeft = overhangRight = min(exons[iex].L, exons[iex+1].L)`.
     * **Per-read dedup** (`L27–40`): if `(start, gap)` was already recorded for this read (e.g., overlapping mates or multiple multimappers sharing the same junction), does **not** increment counts again; only updates `overhangLeft = overhangRight = max(old, new)`.
     * `motif = canonSJ[iex]`, `strand = (canonSJ == 0) ? 0 : ((canonSJ + 1) % 2 + 1)` (`1` = `+`, `2` = `-`, `0` = undef), `annot = sjAnnot[iex]`.
     * `countUnique = (nTr == 1) ? 1 : 0`; `countMultiple = (nTr == 1) ? 0 : 1`.
2. **Thread-local & global collapse** (`OutSJ.cpp` L15–60, L92–123; `outputSJ.cpp` L20–83):
   * Records are sorted ascending by `(start: u64, gap: u32)` and collapsed by summing `countUnique`, summing `countMultiple`, and taking `max(overhangLeft)`, `max(overhangRight)`.
   * Multi-thread merge in `outputSJ()` is an exact k-way merge over sorted per-thread arrays (`L39–83`), making `allSJ` **100% independent of `runThreadN` and thread scheduling**.
3. **Pass-1 / Pass-2 junction filters** (`outputSJ.cpp` L59–120):
   Let `mIdx = (motif + 1) / 2` (`0` non-can, `1` GT/AG, `2` GC/AG, `3` AT/AC), `total = countUnique + countMultiple`.
   * **Filter Stage 1 (per-junction, `L60–65`)**: junction enters `allSJ` iff `annot > 0` **OR** ALL of:
     1. `countUnique >= outSJfilterCountUniqueMin[mIdx]` (`[3, 1, 1, 1]`) **OR** `total >= outSJfilterCountTotalMin[mIdx]` (`[3, 1, 1, 1]`)
     2. `overhangLeft >= outSJfilterOverhangMin[mIdx]` (`[30, 12, 12, 12]`) AND `overhangRight >= outSJfilterOverhangMin[mIdx]`
     3. `total > outSJfilterIntronMaxVsReadN.size()` (`3`) **OR** `gap <= outSJfilterIntronMaxVsReadN[total - 1]` (`[50000, 100000, 200000]`).
   * **Filter Stage 2 (distance to nearest donor/acceptor in `allSJ`, `L86–120`)**:
     * Annotated junctions (`annot > 0`) **always pass** (`L110–111`), **and** still serve as neighbors that can suppress nearby unannotated junctions!
     * For each junction `ii` in `allSJ` (sorted by donor `start`):
       * `minDistDonor = min(start[ii] - start[ii-1], start[ii+1] - start[ii])` (using `0` before first and `UINT64_MAX` after last).
       * Donor check: `minDistDonor >= outSJfilterDistToOtherSJmin[mIdx]` (`[10, 0, 5, 10]`).
     * Sort all `allSJ` entries by acceptor `acc = start + gap` (note: `qsort` on `uint64` key `acc`):
       * `minDistAcc = min(acc[ii] - acc[ii-1], acc[ii+1] - acc[ii])`.
       * Acceptor check: `minDistAcc >= outSJfilterDistToOtherSJmin[mIdx]`.
     * Unannotated junction passes iff both donor and acceptor checks pass.
4. **`SJ.out.tab` exact output format** (`OutSJ.cpp` L85–90, `outputSJ.cpp` L127–138):
   Sorted ascending by `(global_start, gap)` — i.e., chromosome index order, then 1-based intron start, then 1-based intron end. 9 tab-separated columns, no header:
   1. `chrName`
   2. `intron_start` (1-based: `start - chrStart[chr] + 1`)
   3. `intron_end` (1-based inclusive: `start + gap - chrStart[chr]`)
   4. `strand` (`0` = undef, `1` = `+`, `2` = `-`)
   5. `motif` (`0`..`6` as in §4.2)
   6. `annot` (`0` = unannotated, `1` = annotated in current pass's SJDB)
   7. `countUnique` (number of uniquely mapping reads crossing the junction)
   8. `countMultiple` (number of multi-mapping reads crossing the junction)
   9. `maxOverhang` (`overhangLeft`, which equals max across reads of `min(left_block, right_block)`).

### 5.3 `sjdbInsertJunctions`, `sjdbPrepare`, and `sjdbBuildIndex` (`sjdbInsertJunctions.cpp`, `sjdbPrepare.cpp`, `sjdbBuildIndex.cpp`) **[source]**

1. **Priority hierarchy** (`sjdbInsertJunctions.cpp` L15–44, `GTF_transcriptGeneSJ.cpp` L173):
   * Junctions from prebuilt `genomeDir/sjdbList.out.tab`: `priority = 30`.
   * Junctions from `--sjdbGTFfile`: `priority = 20`.
   * Junctions from `--sjdbFileChrStartEnd`: `priority = 10` (`sjdbLoadFromFiles.cpp`).
   * Junctions from Pass-1 `SJ.out.tab` (`sjdbLoadFromStream.cpp`, reads first 4 columns `chr start end strand`, mapping `'1'/'+' → '+'`, `'2'/'-' → '-'`, else `'.'`): `priority = 0`.
2. **`sjdbPrepare`** (`sjdbPrepare.cpp` L19–223):
   * Converts 1-based `(chr, start, end)` to 0-based global `(sjdbS, sjdbE)`.
   * Computes `sjdbMotif` (`0..6`), left repeat `jjL` (`< 255` where `G[sjdbS-1-jjL] == G[sjdbE-jjL] < 4`), right repeat `jjR` (`< 255` where `G[sjdbS+jjR] == G[sjdbE+1+jjR] < 4`).
   * Temporarily shifts ALL junctions left: `sjdbS -= jjL; sjdbE -= jjL`.
   * **Dedup Pass 1 (within strand)**: sorts by `(sjdbS + strand_offset, sjdbE + strand_offset)` where `+` offset is `0`, `-` is `nGenomeReal`, `.` is `2*nGenomeReal`. Collapses duplicates keeping higher `priority`, else canonical (`motif > 0`) over non-canonical, else smaller `sjdbShiftLeft`.
   * **Dedup Pass 2 (across strands)**: restores canonical junctions (`motif > 0`) back to unshifted `(sjdbS + shiftLeft, sjdbE + shiftLeft)` (leaving `motif == 0` left-shifted!), re-sorts by `(start, end)`, and collapses identical `(start, end)` across opposite strands by: higher `priority` → defined strand over `'.'` → if both non-canonical, keep with strand `0` → canonical over non-canonical or motif matching strand (`motif % 2 == 2 - strand`).
   * Checks `mapGen.sjdbN <= limitSjdbInsertNsj` (`1,000,000`; fatal if exceeded).
   * Builds `Gsj` (length `sjdbN * sjdbLength` forward): for each junction `ii`, copies `sjdbOverhang` donor bases from `G + sjDstart[ii]` + `sjdbOverhang` acceptor bases from `G + sjAstart[ii]` + `GENOME_spacingChar (5)`. Writes `<outDir>/sjdbInfo.txt` and `<outDir>/sjdbList.out.tab`.
3. **`sjdbBuildIndex`** (`sjdbBuildIndex.cpp` L16–332):
   * Appends the reverse complement of `Gsj[0..nGsj-1]` into `Gsj[nGsj .. 2*nGsj - 1]`, plus trailing `5` at `Gsj[2*nGsj]`.
   * For each junction `isj = 0..2*sjdbN - 1` (both strands):
     * Looks up `isj1` in `mapGen1` (pre-insertion SJDB) via `binarySearch2`.
     * If already present (`sjdbInd >= 0`): records new index `oldSJind[sjdbInd] = isj1` and skips suffix insertion.
     * If novel (`sjdbInd < 0`): for each offset `istart = 0..sjdbLength - 1` where `Gsj[isj*sjdbLength + istart] < 4`, calls `suffixArraySearch1(mapGen, seq1, istart, 10000, -1LLU, true, 0, mapGen.nSA - 1, 0)` (`SuffixArrayFuns.cpp` L297–350) to find the insertion index `insPos` in the old `SA` (first `iSA` strictly greater than suffix; `gInsert = -1LLU` places new suffixes after identical old suffixes). Stores `(insPos, isj*sjdbLength + istart)` in `indArray`.
   * Compacts valid entries (`nInd`) and sorts `indArray` with `funCompareUintAndSuffixes` (`funCompareUintAndSuffixes.cpp` L6–40): primary key `insPos`, secondary key lexicographical comparison of `Gsj + offset` until `5`, tertiary key `offset` ascending (fully deterministic!).
   * Updates `nGenome = chrStart[nChrReal] + nGsj`, `nSA += nInd`, checks `GstrandBit1 <= GstrandBit` (fatal if crossing a power-of-2 boundary, e.g. `2^32`).
   * **Merges old `SA` and `indArray` into `SA2`** (`L141–207`):
     * Inserts each new suffix before old `isa == indArray[isj*2]` (`+` strand: `ind1 + chrStart[nChrReal]`; `-` strand: `(ind1 - nGsj) | (1 << GstrandBit)`).
     * Remaps every old `SA[isa]`:
       * `+` strand real chr (`< chrStart[nChrReal]`): unchanged.
       * `+` strand old SJDB: shifted by `(oldSJind[sj1] - sj1) * sjdbLength`.
       * `-` strand real chr (`ind1s = nGenome1 - (ind1 & mask) < chrStart[nChrReal]`): shifted by `+ nGsjNew` (`sjNew * sjdbLength`).
       * `-` strand old SJDB: `ind1s += (oldSJind[sj1] - sj1) * sjdbLength`, then `ind1 = (nGenome - ind1s) | (1 << GstrandBit)`.
   * **Updates `SAi` in-place** (`L213–284`):
     * For each level `iL = 0..gSAindexNbases-1`, walks all `4^(iL+1)` k-mers, shifting existing `iSA` pointers by the cumulative count `iSJ` of newly inserted suffixes preceding them, and filling previously-absent k-mers that now occur in `indArray`.
     * Marks `SAiMarkNmaskC` on the preceding present k-mer for every new suffix containing `N` or `5` within its first `gSAindexNbases` bases (`L262–284`).
   * Copies `Gsj[0..nGsj)` into `G + chrStart[nChrReal]`, updates `SA` to point to `SA2`, and updates `P.winBinN = nGenome / (1 << winBinNbits) + 1`.

---

## 6. Transcriptome projection

### 6.1 Transcriptome database loading (`Transcriptome.cpp` L7–76) **[source]**

* `trInfoDir`: if `--sjdbGTFfile` was supplied at mapping time (`!= "-"`), STAR reads from `P.sjdbInsert.outDir` (`<prefix>_STARgenome/`), **not** `genomeDir` (`Transcriptome.cpp` L13). Otherwise it reads from `genomeDir`.
* Loads `geneInfo.tab`, `transcriptInfo.tab`, and `exonInfo.tab` into flat arrays `trS`, `trE`, `trEmax`, `trStr`, `trExN`, `trExI`, `trGene`, `exSE`, `exLenCum`, `trLen`.

### 6.2 Alignment filtering & genomic-to-transcript projection (`ReadAlign_quantTranscriptome.cpp`, `Transcriptome_quantAlign.cpp`) **[source]**

Called in `ReadAlign::outputAlignments()` (`L51–57`) for every mapped read (`unmapType < 0`). Loops over all genomic alignments `iag = 0..nAlignG - 1` (`trMult[0..nTr-1]`):

1. **`quantTranscriptomeSAMoutput` filter** (`ReadAlign_quantTranscriptome.cpp` L13–63):
   * Target setting `BanSingleEnd` (`indel = true`, `softClip = true`, `singleEnd = false`):
     * **Allows indels** (`L13` skipped).
     * **Bans single-end alignments of PE reads** (`L17–20`): skips `align1` if `readNmates == 2 && align1->exons[0][EX_iFrag] == align1->exons[align1->nExons - 1][EX_iFrag]`.
     * **Allows soft-clips as-is** (`L22` skipped; no soft-clip extension).
   * *(For default RSEM mode `BanSingleEnd_BanIndels_ExtendSoftclip`: also skips `nDel > 0 || nIns > 0`, extends outer/inner soft-clips to full read ends, and skips if `(nMM + nMM1) > min(outFilterMismatchNmaxTotal, (uint)(outFilterMismatchNoverLmax * (Lread - 1)))`.)*
2. **Candidate transcript search (`Transcriptome::quantAlign`, `Transcriptome_quantAlign.cpp` L91–114)**:
   * `tr1 = binarySearch1a(aG.exons[0][EX_G], trS, nTr)` — largest index with `trS[tr1] <= aG.exons[0][EX_G]` (`-1` → return 0).
   * `aGend = aG.exons[aG.nExons - 1][EX_G]` (note: start of last block, not end).
   * Walks **downward** from `tr1` to `0` (`do { --tr1; ... } while (trEmax[tr1] >= aGend && tr1 > 0)`):
     * **Order consequence**: projected transcripts for a given genomic alignment are emitted in **descending `tr1` order** (reverse of `transcriptInfo.tab` order)!
     * If `aGend <= trE[tr1]`, calls `alignToTranscript(...)`. If it returns `1`:
       * `aTall[nAtr].Chr = tr1`
       * `aTall[nAtr].Str = (trStr[tr1] == 1) ? aG.Str : (1 - aG.Str)` (flipped on `-`-strand transcripts!)
       * `++nAtr`.
3. **Exon-by-exon projection (`alignToTranscript`, `Transcriptome_quantAlign.cpp` L5–89)**:
   * Locates first exon of mate 1 via `ex1 = binarySearch1(g1 = aG.exons[0][EX_G] - trS1, exSE1, 2*exN1)` (`serviceFuns.cpp` L192–209, returns rightmost index `<= g1`, or `-1` if out of `[exSE1[0], exSE1[2*exN1-1]]`).
   * If `ex1 >= 2*exN1` return 0. If `ex1 % 2 == 1`: accept iff `exSE1[ex1] == g1` (single-base overlap at exon's last base → `--ex1`), else return 0. Then `ex1 /= 2`.
   * Initializes `aT.nExons = 0`, `aT.primaryFlag = false`. (Note: `aT.maxScore`, `aT.nMM`, etc. are **not** copied from `aG` because transcriptome BAM only writes `NH`, `HI`, `RG`.)
   * Scans every genomic block `iab = 0..aG.nExons - 1`:
     * Rejects (`return 0`) if block extends past exon end: `aG.exons[iab][EX_G] + aG.exons[iab][EX_L] > exSE1[2*ex1 + 1] + trS1 + 1`.
     * If `iab == 0 || aG.canonSJ[iab - 1] < 0`: starts a new transcript block with `EX_R = aG.EX_R`, `EX_G = aG.EX_G - trS1 - exSE1[2*ex1] + exLenCum1[ex1]`, `EX_L = aG.EX_L`, `EX_iFrag = aG.EX_iFrag`, and preserves `canonSJ[iab - 1]` (`-3` mate gap, `-2` insertion, `-1` deletion).
     * Else (`aG.canonSJ[iab - 1] >= 0`, splice junction): **merges adjacent spliced exons** into a single contiguous `M` block (`aT.exons[last][EX_L] += aG.EX_L`)! Thus splice junctions (`N`) disappear from transcriptome CIGARs.
     * Transition after block `iab`:
       * **Splice junction (`canonSJ >= 0`)**: requires exact match to consecutive transcript exons: `block_end == exSE1[2*ex1 + 1] + trS1 + 1 && next_block_start == exSE1[2*(ex1 + 1)] + trS1`; increments `ex1`, else `return 0`.
       * **Insertion (`-2`) / Deletion (`-1`)**: stays on same `ex1` (note: an indel cannot cross an intron because next block checks `exSE1[2*ex1+1]`).
       * **Mate connection (`-3`)** (`L67–74`): `ex1 = binarySearch1(aG.exons[iab+1][EX_G] - trS1, exSE1, 2*exN1)`. **Source quirk**: if `ex1 % 2 == 1`, immediately returns `0` (does **not** check `exSE1[ex1] == g`, unlike mate 1 at L14! Also if `binarySearch1` returns `(uint32)-1`, `(-1) % 2 == 1` so it returns `0`). Otherwise `ex1 /= 2`.
       * **End (`iab == aG.nExons - 1`)**: if `trStr1 == 2` (`-`-strand transcript, `L42–57`), reverses every block's `EX_R = Lread - (EX_R + EX_L)` and `EX_G = trlength - (EX_G + EX_L)`, reverses the `aT.exons` array order, and reverses `aT.canonSJ[0..nExons-2]`! Zeroes `sjAnnot`, `shiftSJ`, `sjStr`, returns `1`.

### 6.3 Primary flag RNG draw (`ReadAlign_quantTranscriptome.cpp` L68–77, `ReadAlign.cpp` L11–12) **[source]**

```cpp
// Constructor per worker thread iChunk = 0..runThreadN-1 (ReadAlign.cpp L11-12):
rngMultOrder.seed(P.runRNGseed * (iChunk + 1));
rngUniformReal0to1 = std::uniform_real_distribution<double>(0.0, 1.0);

// Inside quantTranscriptome() for EVERY mapped read (ReadAlign_quantTranscriptome.cpp L68-70):
if (P.quant.trSAM.bamYes) {
    alignT[int(rngUniformReal0to1(rngMultOrder) * nAlignT)].primaryFlag = true;
    ...
}
```

**Critical exactness details**:
1. With `--runRNGseed 0`, **every** thread seeds `std::mt19937` with `0` (`0 * (iChunk + 1) == 0`).
2. `std::uniform_real_distribution<double>(0.0, 1.0)` on libstdc++ (`std::generate_canonical<double, 53>`) consumes **two** 32-bit `mt19937` outputs (`r0, r1`) per draw: `u = ldexp(double(r0) + ldexp(double(r1), 32), -64)` (clamped if `== 1.0`).
3. The RNG draw executes **unconditionally on every mapped read**, even when `nAlignT == 0` (sets `alignT[0].primaryFlag = true`, which is never emitted) or `nAlignT == 1`!
4. `alignBAM()` is called with `trChrStart = 0` and `outSAMattrOrderQuant = [ATTR_NH, ATTR_HI, ATTR_RG]` (`L72`). Thus transcriptome BAM records carry **only** `NH`, `HI`, `RG` tags (no `AS`, `NM`, `MD`, `XS`) **[verified]**.

---

## 7. Outputs & determinism boundaries

### 7.1 `Aligned.out.bam` (`samHeaders.cpp` L22–107, `ReadAlign_alignBAM.cpp`) **[source + verified]**

* **BGZF compression**: zlib level `outBAMcompression = 1` (htslib `bgzf_open(..., "w1")`).
* **Header** (`samHeaders.cpp` L27–106):
  1. `@HD\tVN:1.4\n` (for `SortedByCoordinate`: `@HD\tVN:1.4\tSO:coordinate\n`).
  2. `@SQ\tSN:<chrName[i]>\tLN:<chrLength[i]>\n` for `i = 0..nChrReal-1` (194 contigs on `star_full`).
  3. `@PG\tID:STAR\tPN:STAR\tVN:2.7.11b\tCL:<commandLineFull>\n` (`commandLineFull` is constructed in `Parameters.cpp` L450–456 in `parArray` definition order with 3-space separators).
  4. `@RG\tID:NA12716_20M\tSM:NA12716_20M\n`.
  5. `@CO\tuser command line: <verbatim argv joined with single spaces>\n`.
  6. Binary reference dictionary (`n_ref` = `nChrReal`, each `(l_name, name\0, l_ref)`).
* **Records** (`ReadAlign_alignBAM.cpp` L186–614):
  * Emitted for every mapped read (`unmapType < 0`), for `iTr = 0..nTr-1`, both mates adjacent (`imate = 0` is the **left** mate in genomic coordinates, `Mate = exons[0][EX_iFrag]`; `imate = 1` is the **right** mate, `Mate = exons[iExMate+1][EX_iFrag]`).
  * `FLAG`:
    * Paired: `0x1`, plus `0x2` if both mates mapped (`nMates == 2`), else `0x8` if single-mate.
    * `0x200` if `readFilter == 'Y'`; `0x100` if `!trOut.primaryFlag`.
    * Strand bits: if `Mate == 0`, `Str * 0x10` and (if `nMates == 2`) `(1 - Str) * 0x20`; if `Mate == 1`, `(1 - Str) * 0x10` and (if `nMates == 2`) `Str * 0x20`.
    * Mate bit: `Mate == 0 ? 0x40 : 0x80`.
  * `refID = trOut.Chr`, `pos = exons[iEx1][EX_G] - chrStart[Chr]` (0-based), `bin = reg2bin(pos, end_pos)` (`BAMfunctions.cpp` L95–104), `MAPQ` per §4.5, `QNAME = readName + 1`.
  * `CIGAR`: leading `S` if `trimL1 > 0`; per-block `M` (skipping 0-length blocks) with inter-block `I` (if `gapR > 0`) followed by `N` (if `canonSJ >= 0 || sjAnnot == 1`) or `D` (if `gapG > 0`); trailing `S` if `trimR1 > 0`.
  * `RNEXT = (nMates > 1) ? trOut.Chr : -1`, `PNEXT = (nMates > 1) ? (other_mate_pos) : -1`.
  * `TLEN` (`outSAMtlen == 1`): `tlen = exons[last].G + exons[last].L - exons[0].G`; `+tlen` for `imate == 0` (left mate), `-tlen` for `imate == 1` (right mate), `0` for single-mate.
  * `SEQ` / `QUAL`: if `Mate == Str`, original `Read0[Mate]` and `Qual0[Mate] - 33`; else reverse-complemented `Read0[Mate]` (`revComplementNucleotides`, preserving IUPAC codes) and reversed `Qual0[Mate] - 33`.
  * **Auxiliary tags** (exact order `[NH, HI, AS, NM, MD, RG, XS]`):
    * Integer tags (`NH`, `HI`, `AS`, `NM`) use **compact BAM integer typing** (`BAMfunctions.h` L44–77): `0..255 → 'C' (u8)`, `256..65535 → 'S' (u16)`, `65536..u32::MAX → 'I' (u32)`, `-127..-1 → 'c' (i8)`, `-32767..-128 → 's' (i16)`, `-2147483647..-32768 → 'i' (i32)`.
    * String tags (`MD`, `RG`) use `'Z'`; char tag (`XS`) uses `'A'` (omitted if `sjMotifStrand == 0`).

### 7.2 `Aligned.toTranscriptome.out.bam` (`samHeaders.cpp` L8–20, `ReadAlign_quantTranscriptome.cpp` L68–77) **[source + verified]**

* **Header**: **no `@HD`, no `@PG`, no `@CO`**! Only `@SQ\tSN:<trID[i]>\tLN:<trLen[i]>\n` for `i = 0..nTr-1` (`509,650` transcripts on `star_full` filtered GTF), followed by `@RG\tID:NA12716_20M\tSM:NA12716_20M\n`, then binary reference dictionary (`n_ref = nTr`).
* **Records**: emitted via the same `alignBAM()` with `trChrStart = 0`, `nTrOut = nAlignT`, `iTrOut = 0..nAlignT-1`, and `outSAMattrOrderQuant = [NH, HI, RG]`.
* Note: for a `-`-strand transcript (`trStr == 2`), `aT.Str = 1 - aG.Str`, `aT.exons` are reversed, and `SEQ`/`QUAL`/`FLAG` are oriented relative to the transcript's `+` (5'→3') strand!

### 7.3 `SJ.out.tab` & `Log.final.out` (`outputSJ.cpp`, `Stats.cpp`) **[source + verified]**

* `SJ.out.tab`: exact 9-column TSV defined in §5.2.
* `Log.final.out` (`Stats.cpp` L99–145): right-aligned label width `w1 = 50` (`setw(50)` including `" |\t"`), fixed precision 2 (`setprecision(2)`).
  * `Average input read length`: integer division `readBases / readN` (sum of both mates' lengths divided by number of pairs).
  * `UNIQUE READS` block (`mappedReadsU`, `mappedBases`, `splicesN[0..6]`, `splicesNsjdb`, `mappedMismatchesN`, `mappedDelN/L`, `mappedInsN/L`): **all computed strictly over uniquely mapped reads (`nTr == 1`)** (`ReadAlign_outputAlignments.cpp` L33–36)!
  * Note `Average mapped length = double(mappedBases) / double(mappedReadsU)`; `Mismatch/Deletion/Insertion rate per base = 100 * count / mappedBases`.

### 7.4 Thread-determinism analysis & exactness strategy **[source + verified]**

| Output | STAR `--runThreadN 1` vs `--runThreadN 1` | STAR `--runThreadN 12` r1 vs r2 | Root cause of 12-thread variability |
|---|---|---|---|
| `_STARpass1/SJ.out.tab` | **byte-identical** | **byte-identical** | Per-read alignment is pure (no RNG with `Old_2.4`); `outputSJ()` merges sorted arrays deterministically. |
| Pass-2 `Genome`/`SA`/`SAi` | **byte-identical** | **byte-identical** | Identical Pass-1 `SJ.out.tab`; `sjdbBuildIndex` sorts `indArray` with total tie-break (`funCompareUintAndSuffixes`). |
| Final `SJ.out.tab` | **byte-identical** | **byte-identical** | Same as Pass 1. |
| `Log.final.out` (excl. timestamps/speed) | **byte-identical** | **byte-identical** (confirmed `SAME` in `multiqc_star.txt` **[verified]**) | Integer sums are associative. |
| `Aligned.out.bam` | **record-identical** (and byte-identical with same BGZF level) | **identical record multiset**, different chunk order | Threads grab ~14.9 MB FASTQ chunks under `mutexInRead` and flush 50 MB BAM buffers under `mutexOutSAM` in completion order (`BAMoutput.cpp` L56–63). Every single record's fields (including `0x100`, `HI`, `AS`, `NM`, `MD`, `XS`) are **100% identical**! |
| `Aligned.toTranscriptome.out.bam` | **record-identical** | **identical records except chunk order & `0x100` primary bit on `nAlignT > 1`** | Each thread seeds its own `mt19937(0)` (`ReadAlign.cpp` L11); which thread draws for which read depends on chunk racing. Every other field (`refID`, `pos`, `MAPQ`, `CIGAR`, `SEQ`, `QUAL`, `NH`, `HI`, `RG`, and alignment order per read) is **100% identical**! |

**How parallel Rust (`nomics-star`) achieves BOTH byte-exactness vs `--runThreadN 1` AND full gate pass vs 12-thread STAR**:
1. **Deterministic parallel chunking**: split the FASTQ pair stream into fixed-count read batches (e.g., 16,384 read pairs per batch). Map every batch in parallel across all CPU cores (and optionally GPU-batch seed search).
2. **Deterministic global RNG schedule for `toTranscriptome` primary bit**: because `quantTranscriptome` consumes **exactly 1** `uniform_real_distribution<double>` draw per mapped read (`unmapType < 0`), once a batch finishes alignment in parallel, a cheap sequential ordered commit step (walking batches in input order `0, 1, 2, ...`) steps a single `mt19937(runRNGseed)` across the mapped reads in input order to assign `primaryFlag`, emits BAM records in input read order, and folds `Stats` + `OutSJ`!
3. **Result**:
   * Against `STAR --runThreadN 1`: **100% record-for-record identical** (in exact read order, including every `0x100` bit on `Aligned.toTranscriptome.out.bam`, exact `SJ.out.tab`, exact `Log.final.out` counts) — while running at full multi-core + GPU speed!
   * Against 12-thread `nf-core/rnaseq` golden (`NA12716_20M`):
     * `SJ.out.tab`: **byte-identical**.
     * `Log.final.out` (excl. timestamps/speed): **byte-identical**.
     * `Aligned.out.bam`: **100% record-identical** after sorting by `(QNAME, HI, FLAG&0xc0)` (same record set, zero field differences).
     * `Aligned.toTranscriptome.out.bam`: **100% record-identical** after sorting by `(QNAME, HI, FLAG&0xc0)` and normalizing `FLAG & ~0x100` (and downstream `nomics-quant` / Salmon alignment mode ignores `0x100` completely!).

---

## 8. Implementation architecture & phased build plan

### 8.1 Crate layout (`crates/nomics-star/`)

Follow workspace rules: fresh Rust code, no bioinformatics/compression crate dependencies (`nomics-io` for FASTQ gzip inflate and BGZF/BAM writing, `nomics-mem::HostBuf` for hugepage-backed 2 MiB-aligned large buffers, `nomics-gpu` for optional CUDA kernels behind `--features cuda`).

```
crates/nomics-star/
├── Cargo.toml
└── src/
    ├── lib.rs              // Public API: StarConfig, StarIndex, StarPipeline, AlignOutputSink
    ├── params.rs           // All STAR 2.7.11b parameters, defaults, derived winBinNbits/attr orders
    ├── packed_array.rs     // Exact STAR PackedArray bit-packing on HostBuf (zero-copy GPU readable)
    ├── index.rs            // Loader for genomeParameters.txt, chr*.txt, Genome (+200B guards), SA, SAindex, sjdbInfo.txt
    ├── gtf.rs              // GTF parser + transcript/exon/gene/junction tables (matches GTF.cpp + GTF_transcriptGeneSJ.cpp)
    ├── seed.rs             // qualitySplit, SeedQuery, SeedResult, CPU MMP search (SAi + SA binary search) + SeedBatcher trait
    ├── window.rs           // Anchor window creation/merging/flanking, sjAlignSplit, WA assignment & eviction
    ├── stitch.rs           // stitchWindowAligns, stitchAlignToTranscript, extendAlign, blocksOverlap, scoring & leaf filters
    ├── filter.rs           // multMapSelect, mappedFilter, primary flag, MAPQ
    ├── sj.rs               // Per-read SJ recording, OutSJ k-way collapse, donor/acceptor distance filters, SJ.out.tab writer
    ├── sjdb_insert.rs      // sjdbPrepare, sjdbBuildIndex (parallel suffixArraySearch1, SA merge, SAi update)
    ├── transcriptome.rs    // Transcriptome tables, quantAlign, alignToTranscript, mt19937 primary draw
    ├── bam.rs              // BAM header + record encoder (compact BAM int tags, NM/MD, XS, RG, reg2bin)
    ├── stats.rs            // Log.final.out counters & exact formatting
    ├── sink.rs             // Output sinks: DiskBamSink, InMemoryQuantSink (fused nomics-quant), CoordSortSink (STARsolo/rnavar)
    └── runner.rs           // Two-pass orchestrator: batch reader -> parallel align/seed -> ordered commit
```

### 8.2 Memory layout & GPU seed batching (`HostBuf` + `SeedBatcher`)

* **Zero-copy unified memory on Spark (GB10)**:
  * `Genome` (~3.27 GB), `SA` (~25.4 GB), and `SAindex` (~1.57 GB) live in `nomics_mem::HostBuf` (2 MiB aligned, `MADV_HUGEPAGE` before first touch). Never `cudaHostRegister`, never large `cudaMalloc`.
  * For Pass 2, `SApass2` (~25.5 GB with headroom for `limitSjdbInsertNsj` novel junctions) is pre-allocated in a single `HostBuf` using STAR's exact tail-aligned layout (`SA` sits at the end of `SApass2`, then Pass-2 merge writes linearly from the front of `SApass2` without allocating a second 25 GB copy!).
* **`SeedBatcher` trait (`seed.rs`)**:
  ```rust
  pub struct SeedQuery {
      pub read_idx: u32,       // index into current batch
      pub piece_start: u16,    // Shift in Read1[0]
      pub piece_len: u16,      // remaining length in split piece
      pub dir_r: bool,         // true = forward (iDir=0), false = reverse (iDir=1)
      pub i_frag: u8,
  }
  pub struct SeedHit {
      pub sa_start: u64,
      pub sa_end: u64,
      pub max_len: u16,
  }
  pub trait SeedBatcher: Send + Sync {
      fn search_batch(&self, index: &StarIndex, reads: &EncodedReadBatch, queries: &[SeedQuery], out: &mut [SeedHit]);
  }
  ```
  * **Why seeding is the ideal GPU target**: `maxMappableLength2strands` (`SAi` lookup + `SA` binary search over 25 GB) accounts for **~65–75% of STAR's mapping time**, is purely read-only over `(G, SA, SAi)`, and is latency-bound on random DRAM accesses (~25–35 random reads per MMP query).
  * **Wavefront batching**: for a batch of 65,536 read pairs (~131k mates), Wave 0 launches all initial `(ip, iDir, istart)` queries simultaneously in one CUDA kernel (`crates/nomics-gpu/shim/star_seed.cu`) reading `HostBuf` pointers in place; queries whose `Lmapped + L + seedMapMin < split_len` advance into Wave 1, Wave 2, ... (typically 2–4 waves finish >99% of reads).
  * **CPU vs GPU equivalence**: `star_seed.cu` executes the exact `SAi` + `maxMappableLength` + `findMultRange` integer loop from §3.3, producing **bit-for-bit identical** `(sa_start, sa_end, max_len)` tuples to `CpuSeedBatcher`—and must beat saturated multi-core CPU `CpuSeedBatcher` on Spark before shipping.

### 8.3 In-memory pipeline fusion (eliminating 14 GB of intermediate BAM I/O)

On `NA12716_20M` (20M read pairs), STAR writes:
* `NA12716_20M.Aligned.out.bam`: **3.98 GB** (BGZF level 1)
* `NA12716_20M.Aligned.toTranscriptome.out.bam`: **10.09 GB** (BGZF level 1)

Via `AlignOutputSink` (`sink.rs`):
* **Fused RNA-seq (`nomics rnaseq`)**:
  * Projected transcriptome alignments (`alignT[0..nAlignT-1]`) stream directly in memory into `nomics-quant` (Salmon alignment-mode equivalence-class / fragment-length / bias accumulator), avoiding **10.09 GB** of BGZF compression, disk write, disk read, and BGZF decompression!
  * Genomic alignments stream directly into coordinate sorting + `nomics-markdup` + `nomics-count` (`featureCounts`) + QC metrics without round-tripping the **3.98 GB** unsorted BAM through disk (while still supporting `--emit-bam` for standalone parity gating).
* **Fused STARsolo (`nomics scrnaseq`)**:
  * Single-end cDNA alignments stream directly into `nomics-solo` gene/exon classification + CB/UMI counting without materializing intermediate unsorted BAMs.

### 8.4 Phased build & verification plan

Each phase is gated against a pinned **STAR 2.7.11b `--runThreadN 1` oracle** built from tag `2.7.11b` on a small chr20/chr22 slice (fast iteration on Mac + Spark) before scaling to full `NA12716_20M` on the Spark:

* **Phase 0 — Oracle & Index Loader (`index.rs`, `packed_array.rs`, `gtf.rs`)**:
  * Build a chr20+chr22 mini-index + 100k-read subset fixture on the Spark (and run STAR 2.7.11b `--runThreadN 1` with target flags).
  * Verify `PackedArray`, `Genome`, `SA`, `SAindex`, `sjdbInfo.txt` loading and GTF parsing (`transcriptInfo.tab`, `exonInfo.tab`, `geneInfo.tab`, `exonGeTrInfo.tab`, `sjdbList.fromGTF.out.tab` **byte-identical** to `<prefix>_STARgenome/`).
* **Phase 1 — CPU Seeding & Window Binning (`seed.rs`, `window.rs`)**:
  * Implement `qualitySplit`, `CpuSeedBatcher` (`maxMappableLength2strands` + `SA` binary search), `storeAligns`, `createExtendWindowsWithAlign`, `sjAlignSplit`, `assignAlignToWindow`.
  * Gate per-read `PC` and `WA` arrays against instrumented STAR 2.7.11b oracle on 10k reads: **100% identical**.
* **Phase 2 — Stitching, Filtering & Single-Pass Genomic BAM (`stitch.rs`, `filter.rs`, `bam.rs`, `stats.rs`)**:
  * Implement `stitchWindowAligns`, `stitchAlignToTranscript`, `extendAlign`, `blocksOverlap`, `multMapSelect`, `mappedFilter`, BAM writer (`NH/HI/AS/NM/MD/RG/XS`), `Log.final.out`.
  * Gate 1-pass `Aligned.out.bam`, `SJ.out.tab`, `Log.final.out` against `--twopassMode None --runThreadN 1` oracle: **100% record-identical**.
* **Phase 3 — Two-Pass SJDB Insertion (`sj.rs`, `sjdb_insert.rs`)**:
  * Implement `OutSJ` collapse/filter, `sjdbPrepare`, `sjdbBuildIndex` (`suffixArraySearch1`, `SA` merge, `SAi` update).
  * Gate Pass-1 `SJ.out.tab`, post-insertion `sjdbInfo.txt` / `sjdbList.out.tab` (**byte-identical**), and full 2-pass `Aligned.out.bam` + final `SJ.out.tab` + `Log.final.out` against `--twopassMode Basic --runThreadN 1` oracle: **100% record-identical**.
* **Phase 4 — Transcriptome Projection & Full 20M Golden Gate (`transcriptome.rs`, `runner.rs`, `sink.rs`)**:
  * Implement `Transcriptome::quantAlign`, `alignToTranscript`, exact `mt19937` draw schedule, `Aligned.toTranscriptome.out.bam` writer.
  * Gate against `--runThreadN 1` oracle: **100% record-identical** on both BAMs, `SJ.out.tab`, `Log.final.out`.
  * Gate on the Spark against full 20M `nf-core/rnaseq` golden (`NA12716_20M`): **byte-identical** `SJ.out.tab` and `Log.final.out` counts, **100% record-identical** genomic BAM (modulo record order) and transcriptome BAM (modulo record order & `0x100`), plus **byte-identical** `quant.sf` when fused directly into `nomics-quant`.
* **Phase 5 — Optional CUDA Seed Batching (`star_seed.cu`) & Pipeline Fusion**:
  * Implement `GpuSeedBatcher` reading `HostBuf` (`Genome`, `SA`, `SAindex`) in place via wavefront batches.
  * Verify **bit-for-bit identical** `SeedHit` output vs `CpuSeedBatcher`, benchmark against saturated 20-core CPU on the Spark, and ship only if GPU beats saturated CPU end-to-end.
