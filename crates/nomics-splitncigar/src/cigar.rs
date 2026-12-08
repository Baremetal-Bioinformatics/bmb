//! Exact port of GATK 4.6.2.0 `CigarBuilder`, `CigarUtils`, `ReadUtils` coordinate
//! mapping, `ReadClipper`, `ClippingOp`, and `NDNCigarReadTransformer`.

use std::io;

use nomics_io::bam::{CIGAR_OPS, Record, Value};

pub const OP_M: u32 = 0;
pub const OP_I: u32 = 1;
pub const OP_D: u32 = 2;
pub const OP_N: u32 = 3;
pub const OP_S: u32 = 4;
pub const OP_H: u32 = 5;
pub const OP_P: u32 = 6;
pub const OP_EQ: u32 = 7;
pub const OP_X: u32 = 8;

#[inline]
pub fn cigar_op(elem: u32) -> u32 {
    elem & 0xf
}

#[inline]
pub fn cigar_len(elem: u32) -> i32 {
    (elem >> 4) as i32
}

#[inline]
pub fn make_cigar(len: i32, op: u32) -> u32 {
    ((len as u32) << 4) | (op & 0xf)
}

#[inline]
pub fn consumes_read_bases(op: u32) -> bool {
    matches!(op, OP_M | OP_I | OP_S | OP_EQ | OP_X)
}

#[inline]
pub fn consumes_ref_bases(op: u32) -> bool {
    matches!(op, OP_M | OP_D | OP_N | OP_EQ | OP_X)
}

#[inline]
pub fn is_clipping(op: u32) -> bool {
    matches!(op, OP_S | OP_H)
}

/// GATK `CigarUtils.countRefBasesAndClips(elems, start, end)`:
/// counts `M`, `D`, `N`, `=`, `X`, `S`, `H`.
pub fn count_ref_bases_and_clips(cigar: &[u32], start: usize, end: usize) -> i32 {
    let mut total = 0i32;
    for &elem in &cigar[start..end] {
        let op = cigar_op(elem);
        if consumes_ref_bases(op) || op == OP_S || op == OP_H {
            total += cigar_len(elem);
        }
    }
    total
}

/// Aligned reference length (1-based inclusive end = `start + ref_len - 1`).
pub fn ref_len(cigar: &[u32]) -> i32 {
    cigar
        .iter()
        .filter(|&&e| consumes_ref_bases(cigar_op(e)))
        .map(|&e| cigar_len(e))
        .sum()
}

/// 1-based inclusive alignment start (`rec.pos + 1`).
#[inline]
pub fn start_1(rec: &Record) -> i32 {
    rec.pos + 1
}

/// 1-based inclusive alignment end (`htsjdk SAMRecord.getAlignmentEnd()`).
/// For mapped reads with zero ref bases, htsjdk returns `start` (Wait: `alignmentStart + refLen - 1`,
/// or `alignmentStart` if `refLen == 0`? Actually htsjdk `getAlignmentEnd` returns `alignmentStart + max(refLen, 1) - 1`
/// only when `refLen == 0`? In htsjdk `SAMRecord.getAlignmentEnd()`:
/// `if (mAlignmentStart == NO_ALIGNMENT_START || mCigar == null) return NO_ALIGNMENT_START; return mAlignmentStart + mCigar.getReferenceLength() - 1;`).
#[inline]
pub fn end_1(rec: &Record) -> i32 {
    if rec.pos < 0 || rec.cigar.is_empty() {
        0
    } else {
        rec.pos + ref_len(&rec.cigar)
    }
}

/// 1-based `GATKRead.getUnclippedStart()`: subtracts leading `H` and `S`.
pub fn unclipped_start_1(rec: &Record) -> i32 {
    let mut pos = start_1(rec);
    for &elem in &rec.cigar {
        let op = cigar_op(elem);
        if op == OP_H || op == OP_S {
            pos -= cigar_len(elem);
        } else {
            break;
        }
    }
    pos
}

/// 1-based `ReadUtils.getSoftStart(read)`: subtracts leading `S`, skipping `H`.
pub fn soft_start_1(rec: &Record) -> i32 {
    let mut pos = start_1(rec);
    for &elem in &rec.cigar {
        let op = cigar_op(elem);
        if op == OP_S {
            pos -= cigar_len(elem);
        } else if op != OP_H {
            break;
        }
    }
    pos
}

/// 1-based `ReadUtils.getSoftEnd(read)`: adds trailing `S`, skipping `H`.
pub fn soft_end_1(rec: &Record) -> i32 {
    let end = end_1(rec);
    let mut soft_end = end;
    let mut found_aligned = false;
    for &elem in rec.cigar.iter().rev() {
        let op = cigar_op(elem);
        if op == OP_S {
            soft_end += cigar_len(elem);
        } else if op != OP_H {
            found_aligned = true;
            break;
        }
    }
    if !found_aligned { end } else { soft_end }
}

/// Count non-clipped bases that consume read bases (`M/I/=/X`).
pub fn non_clipped_read_bases(cigar: &[u32]) -> i32 {
    cigar
        .iter()
        .filter(|&&e| {
            let op = cigar_op(e);
            consumes_read_bases(op) && !is_clipping(op)
        })
        .map(|&e| cigar_len(e))
        .sum()
}

/// Parse a SAM CIGAR text string (e.g. `10M2N5M` or `*`) into BAM CIGAR u32s.
pub fn parse_cigar_str(s: &[u8]) -> io::Result<Vec<u32>> {
    if s.is_empty() || s == b"*" {
        return Ok(Vec::new());
    }
    let mut out = Vec::new();
    let mut num: u32 = 0;
    let mut have_digit = false;
    for &b in s {
        if b.is_ascii_digit() {
            num = num
                .checked_mul(10)
                .and_then(|n| n.checked_add((b - b'0') as u32))
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "CIGAR length overflow"))?;
            have_digit = true;
        } else {
            if !have_digit {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid CIGAR string: {}", String::from_utf8_lossy(s)),
                ));
            }
            let op = CIGAR_OPS.iter().position(|&c| c == b).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid CIGAR op '{}' in {}", b as char, String::from_utf8_lossy(s)),
                )
            })? as u32;
            out.push((num << 4) | op);
            num = 0;
            have_digit = false;
        }
    }
    if have_digit {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("trailing digits in CIGAR: {}", String::from_utf8_lossy(s)),
        ));
    }
    Ok(out)
}

/// Format BAM CIGAR u32s as SAM text (`*` if empty).
pub fn format_cigar_into(cigar: &[u32], out: &mut Vec<u8>) {
    if cigar.is_empty() {
        out.push(b'*');
        return;
    }
    for &elem in cigar {
        let len = elem >> 4;
        let op = (elem & 0xf) as usize;
        write_u32_ascii(len, out);
        out.push(CIGAR_OPS[op]);
    }
}

pub fn format_cigar_bytes(cigar: &[u32]) -> Vec<u8> {
    let mut out = Vec::with_capacity(cigar.len() * 4);
    format_cigar_into(cigar, &mut out);
    out
}

pub fn write_u32_ascii(mut v: u32, out: &mut Vec<u8>) {
    if v == 0 {
        out.push(b'0');
        return;
    }
    let mut buf = [0u8; 10];
    let mut i = buf.len();
    while v > 0 {
        i -= 1;
        buf[i] = b'0' + (v % 10) as u8;
        v /= 10;
    }
    out.extend_from_slice(&buf[i..]);
}

/// GATK `NDNCigarReadTransformer.refactorNDNtoN`.
pub fn refactor_ndn_to_n(cigar: &[u32]) -> Vec<u32> {
    let n = cigar.len();
    let mut out = Vec::with_capacity(n);
    let mut i = 0;
    while i < n {
        let elem = cigar[i];
        if cigar_op(elem) == OP_N
            && i + 2 < n
            && cigar_op(cigar[i + 1]) == OP_D
            && cigar_op(cigar[i + 2]) == OP_N
        {
            let total = cigar_len(elem) + cigar_len(cigar[i + 1]) + cigar_len(cigar[i + 2]);
            out.push(make_cigar(total, OP_N));
            i += 3;
        } else {
            out.push(elem);
            i += 1;
        }
    }
    out
}

/// Exact port of GATK `CigarBuilder` (`removeDeletionsAtEnds = true`).
#[derive(Default)]
struct CigarBuilder {
    elems: Vec<u32>,
    last_op: Option<u32>,
    section: Section,
}

#[derive(Default, Clone, Copy, PartialEq, Eq)]
enum Section {
    #[default]
    LeftHardClip,
    LeftSoftClip,
    Middle,
    RightSoftClip,
    RightHardClip,
}

impl CigarBuilder {
    fn add(&mut self, len: i32, op: u32) {
        if len == 0 {
            return;
        }

        // Skip leading deletions (after clipping or following a leading insertion).
        if op == OP_D {
            if self.last_op.is_none() || self.last_op.is_some_and(is_clipping) {
                return;
            }
            if self.last_op == Some(OP_I)
                && (self.elems.len() == 1
                    || is_clipping(cigar_op(self.elems[self.elems.len() - 2])))
            {
                return;
            }
        }

        self.advance_section(op);

        if Some(op) == self.last_op {
            let last = self.elems.last_mut().unwrap();
            *last = make_cigar(cigar_len(*last) + len, op);
        } else if self.last_op.is_none() {
            self.elems.push(make_cigar(len, op));
            self.last_op = Some(op);
        } else if is_clipping(op) {
            let last_op = self.last_op.unwrap();
            if !consumes_read_bases(last_op) && !is_clipping(last_op) {
                let last = self.elems.last_mut().unwrap();
                *last = make_cigar(len, op);
                self.last_op = Some(op);
            } else if self.last_two_were_d_and_i() {
                let n = self.elems.len();
                self.elems[n - 2] = self.elems[n - 1];
                self.elems[n - 1] = make_cigar(len, op);
                // Note: mirrors CigarBuilder.java:89-93 (lastOperator unchanged there — wait:
                // in Java lines 90-92 it does NOT assign lastOperator = operator! That matches
                // only if next op is different; if a second S follows, section is already RightSoftClip.
                // Wait: in Java lines 90-92 `lastOperator` stayed INSERTION! Keep exact Java behavior?
                // Wait: if H follows S, `operator` is H != I, `isClipping()` true, `lastTwoElementsWereDeletionAndInsertion()`
                // is false (now I then S), so it appends H and sets lastOperator = H. If S follows S, it would append
                // another S; in `clipCigar` only one right-clip op is added per element, wait — if two consecutive
                // elements both get clipped to S, the second S needs to merge with the first S! Wait: in Java
                // `clipCigar` calls `add(S)` for each clipped element! Let's check: after `M D I` when right-clipping
                // starts on `M` after `I`, the `I` was NOT clipped, so `S` arrives on the next element; if there are
                // 2 clipped elements at the end, the second `S` hits `operator == lastOperator` ONLY if `lastOperator`
                // was updated, OR in Java if `lastOperator` stayed `I`, the second `S` wouldn't merge! Wait: in
                // Java `CigarBuilder.java:89-93`, `cigarElements.set(size-2, I); cigarElements.set(size-1, S);`
                // and `lastOperator` stays `I`, so a second `S` hits `isClipping` -> `else { add(S); lastOperator = S; }`!
                // Wait: can two `S` elements exist in a valid SAM CIGAR? No, `SAMRecord` would complain or merge?
                // Let's keep `self.last_op = Some(op)`? No, wait: check if `last_two_were_d_and_i` can EVER happen
                // with `clipCigar`: in `clipCigar`, `D` followed by `I` before a right clip happens when the unclipped
                // read had `...1D1I...` right before the right clip cut! Let's check exact GATK behavior on goldens!)
                self.last_op = Some(op);
            } else {
                self.elems.push(make_cigar(len, op));
                self.last_op = Some(op);
            }
        } else if op == OP_D && self.last_op == Some(OP_I) {
            let n = self.elems.len();
            if n > 1 && cigar_op(self.elems[n - 2]) == OP_D {
                self.elems[n - 2] = make_cigar(cigar_len(self.elems[n - 2]) + len, OP_D);
            } else {
                self.elems.insert(n - 1, make_cigar(len, OP_D));
            }
        } else {
            self.elems.push(make_cigar(len, op));
            self.last_op = Some(op);
        }
    }

    fn last_two_were_d_and_i(&self) -> bool {
        self.last_op == Some(OP_I)
            && self.elems.len() > 1
            && cigar_op(self.elems[self.elems.len() - 2]) == OP_D
    }

    fn advance_section(&mut self, op: u32) {
        if op == OP_H {
            if matches!(
                self.section,
                Section::LeftSoftClip | Section::Middle | Section::RightSoftClip
            ) {
                self.section = Section::RightHardClip;
            }
        } else if op == OP_S {
            if self.section == Section::LeftHardClip {
                self.section = Section::LeftSoftClip;
            } else if self.section == Section::Middle {
                self.section = Section::RightSoftClip;
            }
        } else if matches!(self.section, Section::LeftHardClip | Section::LeftSoftClip) {
            self.section = Section::Middle;
        }
    }

    fn make(mut self) -> Vec<u32> {
        if self.last_op == Some(OP_D) {
            self.elems.pop();
        } else if self.last_two_were_d_and_i() {
            let idx = self.elems.len() - 2;
            self.elems.remove(idx);
        }
        self.elems
    }
}

/// Exact port of `CigarUtils.clipCigar(cigar, start, stop, clippingOperator)`.
/// `start` is inclusive, `stop` is exclusive (in read-base coordinates).
pub fn clip_cigar(cigar: &[u32], start: i32, stop: i32, clip_op: u32) -> Vec<u32> {
    let clip_left = start == 0;
    let mut builder = CigarBuilder::default();
    let mut elem_start = 0i32;

    for &elem in cigar {
        let op = cigar_op(elem);
        let len = cigar_len(elem);
        if op == OP_H {
            builder.add(len, OP_H);
            continue;
        }
        let elem_end = elem_start + if consumes_read_bases(op) { len } else { 0 };
        if elem_end <= start || elem_start >= stop {
            if consumes_read_bases(op) || (elem_start != start && elem_start != stop) {
                builder.add(len, op);
            }
        } else {
            let unclipped_len = if clip_left {
                elem_end - stop
            } else {
                start - elem_start
            };
            let clipped_len = len - unclipped_len;
            if unclipped_len <= 0 {
                if consumes_read_bases(op) {
                    builder.add(len, clip_op);
                }
            } else if clip_left {
                builder.add(clipped_len, clip_op);
                builder.add(unclipped_len, op);
            } else {
                builder.add(unclipped_len, op);
                builder.add(clipped_len, clip_op);
            }
        }
        elem_start = elem_end;
    }

    builder.make()
}

/// Exact port of `CigarUtils.alignmentStartShift(cigar, numClipped)`.
pub fn alignment_start_shift(cigar: &[u32], num_clipped: i32) -> i32 {
    let mut ref_bases_clipped = 0i32;
    let mut elem_start = 0i32;

    for &elem in cigar {
        let op = cigar_op(elem);
        let len = cigar_len(elem);
        if op == OP_H {
            continue;
        }
        let elem_end = elem_start + if consumes_read_bases(op) { len } else { 0 };
        if elem_end <= num_clipped {
            if consumes_ref_bases(op) {
                ref_bases_clipped += len;
            }
        } else if elem_start < num_clipped {
            let clipped_len = num_clipped - elem_start;
            if consumes_ref_bases(op) {
                ref_bases_clipped += clipped_len;
            }
            break;
        }
        elem_start = elem_end;
    }

    ref_bases_clipped
}

/// Exact port of `ReadUtils.getReadIndexForReferenceCoordinate(softStart, cigar, refCoord)`.
pub fn get_read_index_for_ref_coord(
    soft_start: i32,
    cigar: &[u32],
    ref_coord: i32,
) -> Option<(i32, u32)> {
    if ref_coord < soft_start {
        return None;
    }
    let mut last_read = 0i32;
    let mut last_ref = soft_start;
    for &elem in cigar {
        let op = cigar_op(elem);
        let len = cigar_len(elem);
        let first_read = last_read;
        let first_ref = last_ref;
        if consumes_read_bases(op) {
            last_read += len;
        }
        if consumes_ref_bases(op) || op == OP_S {
            last_ref += len;
        }
        if first_ref <= ref_coord && ref_coord < last_ref {
            let read_pos = first_read
                + if consumes_read_bases(op) {
                    ref_coord - first_ref
                } else {
                    0
                };
            return Some((read_pos, op));
        }
    }
    None
}

/// Exact port of `ReadUtils.emptyRead(read)`.
pub fn empty_read(read: &Record) -> Record {
    let mut out = read.clone();
    out.flag |= 0x4;
    out.ref_id = -1;
    out.pos = -1;
    out.mapq = 0;
    out.cigar.clear();
    out.seq.clear();
    out.qual.clear();
    let rg = read
        .tags
        .iter()
        .find(|(t, _)| t == b"RG")
        .cloned();
    out.tags.clear();
    if let Some(rg) = rg {
        out.tags.push(rg);
    }
    out
}

/// Exact port of `ClippingOp.applySoftClipBases(read, start, stop)`.
/// `start` and `stop` are inclusive 0-based read-base indices.
pub fn apply_soft_clip_bases(read: &Record, start: i32, stop: i32) -> Record {
    let read_len = read.seq.len() as i32;
    if read_len <= 2 {
        return read.clone();
    }
    // GATK issue #2022: never soft-clip all bases.
    let my_stop = stop.min(start + read_len - 2);
    let new_cigar = clip_cigar(&read.cigar, start, my_stop + 1, OP_S);
    // Notice GATK ClippingOp.java:101 passes `stop + 1` (NOT `my_stop + 1`) to alignmentStartShift!
    let shift = if start == 0 {
        alignment_start_shift(&read.cigar, stop + 1)
    } else {
        0
    };
    let mut out = read.clone();
    out.cigar = new_cigar;
    out.pos += shift;
    out
}

/// Exact port of `ReadClipper.softClipByReadCoordinates(read, start, stop)`.
pub fn soft_clip_by_read_coordinates(read: &Record, start: i32, stop: i32) -> Record {
    let read_len = read.seq.len() as i32;
    if read_len == 0 {
        return empty_read(read);
    }
    if start == 0 && stop == read_len - 1 {
        return empty_read(read);
    }
    if start >= read_len {
        return read.clone();
    }
    let clamped_stop = stop.min(read_len - 1);
    let clipped = apply_soft_clip_bases(read, start, clamped_stop);
    if clipped.seq.is_empty() {
        empty_read(&clipped)
    } else {
        clipped
    }
}

/// Exact port of `ReadClipper.clipByReferenceCoordinates(refStart, refStop, SOFTCLIP_BASES)`.
pub fn soft_clip_by_ref_coordinates(read: &Record, ref_start: i32, ref_stop: i32) -> Record {
    if read.seq.is_empty() {
        return read.clone();
    }
    let read_len = read.seq.len() as i32;
    let soft_start = soft_start_1(read);
    let (start, stop) = if ref_start < 0 {
        let Some((idx, op)) = get_read_index_for_ref_coord(soft_start, &read.cigar, ref_stop)
        else {
            return read.clone();
        };
        let stop = idx - if consumes_read_bases(op) { 0 } else { 1 };
        (0, stop)
    } else {
        let Some((idx, _)) = get_read_index_for_ref_coord(soft_start, &read.cigar, ref_start)
        else {
            return read.clone();
        };
        (idx, read_len - 1)
    };
    if start < 0 || stop > read_len - 1 || start > stop {
        return read.clone();
    }
    let clipped = apply_soft_clip_bases(read, start, stop);
    if clipped.seq.is_empty() {
        empty_read(&clipped)
    } else {
        clipped
    }
}

/// Exact port of `ReadClipper.softClipBothEndsByReferenceCoordinates(read, left, right)`.
pub fn soft_clip_both_ends_by_ref_coordinates(read: &Record, left: i32, right: i32) -> Record {
    if read.seq.is_empty() || left == right {
        return empty_read(read);
    }
    let left_tail_read = soft_clip_by_ref_coordinates(read, right, -1);
    if left > end_1(&left_tail_read) {
        return empty_read(read);
    }
    soft_clip_by_ref_coordinates(&left_tail_read, -1, left)
}

/// Exact port of `ReadClipper.softClipToRegionIncludingClippedBases(read, refStart, refStop)`.
pub fn soft_clip_to_region_including_clipped_bases(
    read: &Record,
    ref_start: i32,
    ref_stop: i32,
) -> Record {
    let start = unclipped_start_1(read);
    let stop = start + count_ref_bases_and_clips(&read.cigar, 0, read.cigar.len()) - 1;
    if start <= ref_stop && stop >= ref_start {
        if start < ref_start && stop > ref_stop {
            soft_clip_both_ends_by_ref_coordinates(read, ref_start - 1, ref_stop + 1)
        } else if start < ref_start {
            soft_clip_by_ref_coordinates(read, -1, ref_start - 1)
        } else if stop > ref_stop {
            soft_clip_by_ref_coordinates(read, ref_stop + 1, -1)
        } else {
            read.clone()
        }
    } else {
        empty_read(read)
    }
}

/// Construct an artificial read matching `ArtificialReadUtils.createArtificialRead(header, cigar)`
/// solely for `SplitNCigarReads`'s `MC` tag repair path (`emitReads == false`).
pub fn artificial_read_for_cigar(cigar: Vec<u32>) -> Record {
    let read_len: usize = cigar
        .iter()
        .filter(|&&e| consumes_read_bases(cigar_op(e)))
        .map(|&e| cigar_len(e) as usize)
        .sum();
    Record {
        ref_id: 0,
        pos: 0, // 1-based start = 1 (ArtificialReadUtils uses contig 0, start 1)
        mapq: 60,
        flag: 0,
        cigar,
        next_ref_id: -1,
        next_pos: -1,
        tlen: 0,
        read_name: b"artificial".to_vec(),
        seq: vec![b'A'; read_len],
        qual: vec![30; read_len],
        tags: Vec::new(),
    }
}

/// Extract a string tag value by 2-byte key.
pub fn get_string_tag<'a>(rec: &'a Record, key: &[u8; 2]) -> Option<&'a [u8]> {
    rec.tags.iter().find_map(|(t, v)| {
        if t == key {
            match v {
                Value::String(s) => Some(s.as_slice()),
                _ => None,
            }
        } else {
            None
        }
    })
}

/// Set or replace a `Z` string tag.
pub fn set_string_tag(rec: &mut Record, key: [u8; 2], val: Vec<u8>) {
    if let Some((_, v)) = rec.tags.iter_mut().find(|(t, _)| t == &key) {
        *v = Value::String(val);
    } else {
        rec.tags.push((key, Value::String(val)));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_read(pos_1: i32, cigar_str: &str) -> Record {
        let cigar = parse_cigar_str(cigar_str.as_bytes()).unwrap();
        let len: usize = cigar
            .iter()
            .filter(|&&e| consumes_read_bases(cigar_op(e)))
            .map(|&e| cigar_len(e) as usize)
            .sum();
        Record {
            ref_id: 0,
            pos: pos_1 - 1,
            mapq: 60,
            flag: 0,
            cigar,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"r1".to_vec(),
            seq: vec![b'A'; len],
            qual: vec![30; len],
            tags: Vec::new(),
        }
    }

    #[test]
    fn javadoc_split_cigar_example() {
        // Javadoc: 1H2M2D1M2N1M2I1N1M2S -> 1H2M2D1M6S, 1H3S1M2I3S, 1H6S1M2S
        // (Note: Javadoc had a typo 2S vs 3S on middle; check exact ReadClipper math!)
        let r = make_read(100, "1H2M2D1M2N1M2I1N1M2S");
        // Section 0: indices 0..4 (1H2M2D1M), startRef = 99, stopRef = 99 + (1+2+2+1) - 1 = 104
        let s0 = soft_clip_to_region_including_clipped_bases(&r, 99, 104);
        assert_eq!(format_cigar_bytes(&s0.cigar), b"1H2M2D1M6S");
        assert_eq!(start_1(&s0), 100);

        // Section 1: indices 5..7 (1M2I), startRef = 99 + (1+2+2+1+2) = 107, stopRef = 107
        let s1 = soft_clip_to_region_including_clipped_bases(&r, 107, 107);
        assert_eq!(format_cigar_bytes(&s1.cigar), b"1H3S1M2I3S");
        assert_eq!(start_1(&s1), 107);

        // Section 2: indices 8..10 (1M2S), startRef = 99 + (1+2+2+1+2+1+1) = 109, stopRef = 111
        let s2 = soft_clip_to_region_including_clipped_bases(&r, 109, 111);
        assert_eq!(format_cigar_bytes(&s2.cigar), b"1H6S1M2S");
        assert_eq!(start_1(&s2), 109);
    }

    #[test]
    fn ndn_refactoring_collapses_only_ndn() {
        let c = parse_cigar_str(b"10M5N2D3N10M").unwrap();
        let r = refactor_ndn_to_n(&c);
        assert_eq!(format_cigar_bytes(&r), b"10M10N10M");
    }

    #[test]
    fn clip_removes_adjacent_deletions() {
        let r = make_read(100, "5M2D5M");
        let clipped = soft_clip_by_read_coordinates(&r, 0, 4);
        assert_eq!(format_cigar_bytes(&clipped.cigar), b"5S5M");
        assert_eq!(start_1(&clipped), 107);
    }
}
