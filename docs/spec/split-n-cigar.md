# GATK 4.6.2.0 `SplitNCigarReads` — Source-Derived Specification

Authoritative source: `broadinstitute/gatk` tag `4.6.2.0`:
- `SplitNCigarReads.java` (333 lines)
- `OverhangFixingManager.java` (512 lines)
- `ReadClipper.java` (576 lines) & `ClippingOp.java` (225 lines)
- `CigarUtils.java` (489 lines) & `CigarBuilder.java` (221 lines)
- `SATagBuilder.java` (296 lines)
- `ReadCoordinateComparator.java` (82 lines)
- `MappingQualityReadTransformer.java` (28 lines) & `NDNCigarReadTransformer.java` (67 lines)

The standalone oracle uses GATK's default htsjdk index. The RNA variant chain publishes a
samtools-layout index. Its golden provenance is recorded in [the rnavar specification](rnavar.md#4-golden-provenance).

---

## 1. CLI & Defaults

| Flag | Default | Meaning |
|---|---|---|
| `-I` / `--input` | required | Coordinate-sorted input BAM |
| `-R` / `--reference` | required | Reference FASTA (+ `.fai`) |
| `-O` / `--output` | required | Output coordinate-sorted BAM |
| `--skip-mapping-quality-transform` | `false` | When `false`, rewrite `MAPQ == 255` → `60` |
| `--refactor-cigar-string` (`-fixNDN`) | `false` | When `true`, collapse `aN bD cN` → `(a+b+c)N` before splitting |
| `--do-not-fix-overhangs` | `false` | When `true`, skip splice recording and overhang soft-clipping |
| `--max-mismatches-in-overhang` | `1` | Clip overhang if mismatches `> 1` or `>= (spanToTest + 1) / 2` |
| `--max-bases-in-overhang` | `40` | Do not clip if `spanToTest > 40` |
| `--max-reads-in-memory` | `150000` | `OverhangFixingManager` priority queue high-water mark (`target = 75000` on flush; `0` on contig change) |
| `--process-secondary-alignments` | `false` | When `false`, secondary reads (`0x100`) are not N-split and not overhang-clipped (still get MQ transform, `MC`/mate repair, and `NM`/`MD`/`NH` removal) |

---

## 2. Two-Pass Architecture (`SplitNCigarReads.traverseReads`)

GATK runs two identical passes over the input BAM:

1. **Pass 1 (`outputToFile = false`)**:
   - Every read goes through pre-filter (`NDNCigarReadTransformer` if enabled) and post-filter (`MappingQualityReadTransformer(255 -> 60)` unless `--skip-mapping-quality-transform`).
   - `splitNCigarRead` splits on `N`, records splices into `OverhangFixingManager`, and enqueues the split family into `waitingReadGroups`.
   - When `waitingReadGroups` drains (`writeReads`), if `!group[0].isSecondaryAlignment() && group[0].hasBeenOverhangClipped()`, record:
     `mateChangedReads[name + "@" + (!isFirstOfPair ? 1 : 0) + "@" + oldStart] = (clippedStart, clippedCigar)`.
     Here `oldStart` is the 1-based start of `group[0]` **after** N-splitting and **before** overhang clipping.
2. **`activateWriting()`**:
   - Flushes all remaining groups in `waitingReadGroups`, clears `splices`, sets `outputToFile = true`.
3. **Pass 2 (`outputToFile = true`)**:
   - Re-reads input BAM identically through pre/post transformers and `splitNCigarRead`.
   - Before N-splitting, `setPredictedMateInformation(read)` looks up `mateChangedReads[name + "@" + (isFirstOfPair ? 1 : 0) + "@" + read.mateStart]`. If present (and `!read.isEmpty() && read.isPaired()`):
     - Sets `read.mateStart = predicted.start` (keeping `mateContig`).
     - If `read` has an `MC` tag, overwrites `MC` with `predicted.cigar`.
   - Note order of `MC` updates (`SplitNCigarReads.java:213-217`):
     1. First, if `read` has `MC`, run `splitNCigarRead` on an artificial read with `MC`'s CIGAR (`emitReads = false`, so it returns `splitReads[0]`'s CIGAR) and overwrite `MC`.
     2. Immediately after, call `setPredictedMateInformation(read)`, which overrides `mateStart` and `MC` if the mate was overhang-clipped in Pass 1.
   - When `waitingReadGroups` drains in Pass 2:
     - Call `repairSupplementaryTags(group)`:
       - Remove tags `NM`, `MD`, `NH` from **every** read in `group` (even unsplit / secondary reads).
       - If `group.len() > 1`: keep `group[0]` as primary (unchanged `0x800` bit), set `0x800` (supplementary) on `group[1..]`, and update `SA:Z` on every read in `group` via `SATagBuilder` (preserving any pre-existing `SA` entries; inserting non-supplementary entries at index 0 and appending supplementary entries at the back; format `contig,pos,strand,cigar,mapQ,*;` since `NM` was just removed).
     - Emit all reads of `group` to the output writer.
4. **Final coordinate sort (`createSAMWriter(OUTPUT, false)`)**:
   - Because `OverhangFixingManager` does not guarantee global coordinate order (reads may shift right when clipped and split segments share `group[0]`'s priority-queue key), GATK uses a sorting SAM/BAM writer (`SAMRecordCoordinateComparator`).
   - Output header keeps `@HD SO:coordinate` and appends the `SplitNCigarReads` `@PG` line.

---

## 3. Splitting Reads at `N` (`SplitNCigarReads.splitNCigarRead` & `splitReadBasedOnCigar`)

- If `!processSecondaryAlignments && read.isSecondaryAlignment()`: enqueue `[read]` directly without splitting.
- Scan `cigarElements` tracking `sectionHasMatch` (true if any `M`, `=`, `X`, `I`, `D` has been seen since `firstCigarIndex`).
- On each `N` at index `i`:
  - If `sectionHasMatch`:
    - Call `splitReadBasedOnCigar(read, firstCigarIndex, i, if emitReads { Some(manager) } else { None })`.
  - Set `firstCigarIndex = i + 1; sectionHasMatch = false`.
- If no `N` produced a segment (`splitReads.is_empty()`): enqueue `[read]` unchanged.
- Otherwise, if `firstCigarIndex < numCigarElements && sectionHasMatch`:
  - Append `splitReadBasedOnCigar(read, firstCigarIndex, numCigarElements, None)`.
- Inside `splitReadBasedOnCigar(read, cigarStartIndex, cigarEndIndex, manager)`:
  - Trim leading `D` (`while op[cigarFirst] == D { cigarFirst += 1 }`) and trailing `D` (`while op[cigarSecond - 1] == D { cigarSecond -= 1 }`).
  - `startRefIndex = read.unclippedStart + countRefBasesAndClips(elements, 0, cigarFirst)` (counts `M/D/N/=/X/S/H`).
  - `stopRefIndex = startRefIndex + countRefBasesAndClips(elements, cigarFirst, cigarSecond) - 1`.
  - If `manager.is_some()`:
    - `splitStart = startRefIndex + countRefBasesAndClips(elements, cigarFirst, cigarEndIndex)` (uses `cigarEndIndex`, NOT `cigarSecond`!).
    - `splitEnd = splitStart + elements[cigarEndIndex].len - 1` (1-based inclusive intron interval).
    - `manager.addSplicePosition(contig, splitStart, splitEnd)`.
  - Return `ReadClipper.softClipToRegionIncludingClippedBases(read, startRefIndex, stopRefIndex)`.

---

## 4. Soft-Clipping & `CigarBuilder` (`ReadClipper` / `ClippingOp` / `CigarUtils`)

- `softClipToRegionIncludingClippedBases(read, refStart, refStop)`:
  - `start = read.unclippedStart` (`alignmentStart - leading_H - leading_S`).
  - `stop = start + countRefBasesAndClips(elements, 0, len) - 1`.
  - If `start <= refStop && stop >= refStart`:
    - `start < refStart && stop > refStop`: soft-clip right tail at `refStop + 1` FIRST, then if `refStart - 1 > leftTailRead.end` return `emptyRead`, else soft-clip left tail up to `refStart - 1`.
    - `start < refStart`: soft-clip left tail up to `refStart - 1`.
    - `stop > refStop`: soft-clip right tail from `refStop + 1`.
    - Otherwise: return `read`.
  - Else: return `emptyRead(read)` (unmapped, MAPQ 0, empty CIGAR/bases/quals, clears all tags except `RG`).
- `getReadIndexForReferenceCoordinate(read.softStart, cigar, refCoord)`:
  - Walks `cigar` advancing `readPos` on `consumesReadBases` (`M/I/S/=/X`) and `refPos` on `consumesReferenceBases || S` (`M/D/N/=/X/S`).
  - When `firstRef <= refCoord < lastRef`: returns `(firstRead + (if consumesReadBases { refCoord - firstRef } else { 0 }), op)`.
  - For left clip (`refStart < 0`): `clipStart = 0`, `clipStop = idx - (if op.consumesReadBases() { 0 } else { 1 })`.
  - For right clip (`refStop < 0`): `clipStart = idx`, `clipStop = read.len - 1`.
- `ClippingOp.applySoftClipBases(read, start, stop)`:
  - If `read.len <= 2`: return unchanged.
  - `myStop = min(stop, start + read.len - 2)` (never soft-clips all bases).
  - `newCigar = CigarUtils.clipCigar(oldCigar, start, myStop + 1, S)` using `CigarBuilder(removeDeletionsAtEnds = true)`:
    - Copies `H` verbatim.
    - Drops zero-width (ref-only: `D`/`N`/`P`) elements sitting right on the clip boundary (`elementStart == start || elementStart == stop`).
    - Replaces clipped read-consuming bases with `S`; merges consecutive identical ops; strips leading/trailing `D` (including `D` adjacent to terminal `I` or clips); shifts `I`+`D` to `D`+`I`.
  - `alignmentStartShift = if start == 0 { CigarUtils.alignmentStartShift(oldCigar, stop + 1) } else { 0 }` (uses `stop + 1`, NOT `myStop + 1`).
  - `newStart = read.start + alignmentStartShift`.

---

## 5. Overhang Fixing (`OverhangFixingManager`)

- **Queue**: `PriorityQueue<Vec<SplitRead>>` ordered by `ReadCoordinateComparator` on `group[0].read`.
  - `waitingReads` counts total `SplitRead`s across all queued groups.
  - Before inserting a new `readGroup`, if `waitingReads >= maxRecordsInMemory` or `encounteredNewContig` (both `topRead` and `firstNewGroup` are mapped and on different contigs):
    - Drain via `writeReads(if encounteredNewContig { 0 } else { maxRecordsInMemory / 2 })`.
  - Apply all active `splices` (in `TreeSet` order: `(contigIdx, start, end)`) to every `SplitRead` in the new `readGroup`, then push `newReadGroup`.
- **Splices (`TreeSet<Splice>`)**:
  - `addSplicePosition(contig, start, end)`: if `doNotFixOverhangs` or already in `splices`, return.
  - Fetch reference bases `ref[start..=end]` (1-based inclusive). GATK's
    `CachingIndexedFastaSequenceFile` uppercases bases and converts ambiguous IUPAC bases to `N`.
  - If `!splices.is_empty()` and existing splices are on a different contig, `splices.clear()`.
  - Apply `fixSplit(splitRead, splice)` to every `SplitRead` currently in `waitingReadGroups`.
  - Insert `splice`; if `splices.len() > 1000` (`MAX_SPLICES_TO_KEEP`), remove the first `splices.len() / 2` (500) smallest splices.
- **`fixSplit(splitRead, splice)`**:
  - Skip if `splitRead.unclippedLoc` (`softStart..softEnd`, set when `!isUnmapped && softStart < softEnd`) is `None` or does not overlap `splice.loc`.
  - Skip if `!processSecondaryReads && splitRead.read.isSecondaryAlignment()`.
  - `readBasesLength = sum(c.len for c in cigar if c.consumesReadBases() && !c.isClipping())`.
  - **Left overhang**: `readLoc.start <= splice.stop && readLoc.start > splice.start && readLoc.stop > splice.stop`:
    - `overhang = splice.stop - read.start + 1`.
    - Test `overhangingBasesMismatch(read.bases, read.start - readLoc.start, readBasesLength, splice.ref, splice.ref.len - overhang, overhang)`.
    - If true: `splitRead.setRead(softClipByReadCoordinates(read, 0, splice.stop - readLoc.start))`.
  - **Right overhang**: `readLoc.stop >= splice.start && readLoc.stop < splice.stop && readLoc.start < splice.start`:
    - `overhang = readLoc.stop - splice.start + 1`.
    - Test `overhangingBasesMismatch(read.bases, read.len - overhang, readBasesLength, splice.ref, 0, read.end - splice.start + 1)`.
    - If true: `splitRead.setRead(softClipByReadCoordinates(read, read.len - overhang, read.len - 1))`.
- **`overhangingBasesMismatch(read, readStart, readLen, ref, refStart, spanToTest)`**:
  - Return `false` if `spanToTest < 1 || spanToTest > maxBasesInOverhang || spanToTest > readLen / 2`.
  - Count `i in 0..spanToTest` where `read[readStart + i] != ref[refStart + i]`; return `true` immediately if `mismatches > maxMismatchesInOverhang`.
  - Finally return `mismatches >= (spanToTest + 1) / 2`.

---

## 6. Note on Reference Determinism & Parallelism

Notice `OverhangFixingManager.java:168` uses `waitingReadGroups.parallelStream().forEach(...)` only to mutate distinct `readGroup`s in place against a single newly added `splice`, and `addReadGroup` iterates `splices` in deterministic `TreeSet` order. The only potential source of tie-break differences in `PriorityQueue` is when two distinct `readGroup`s have identical `ReadCoordinateComparator` keys (same contig, start, strand, name, flag, mapq, mate, tlen), which only affects which one drains first at the 150,000-read high-water mark. We verify `r1` vs `r2` empirically on the Spark before locking the gate in `docs/GATES.md`.

Nomics stores per-contig input and encoded output records in `nomics_mem::HostBuf`.
Its spatial index keeps at most one entry per live group per 16 KiB bin. Draining
a group removes all of its memberships before its queue slot can be reused.
The crate inherits the workspace `unsafe_code = "deny"` lint.
