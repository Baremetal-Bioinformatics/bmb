//! BAM geometry, including the information lost by Salmon's intermediate RAD.
#[cfg(test)]
#[path = "../../../test-support/fixtures.rs"]
mod fixture;
use std::collections::BTreeMap;
use std::io::{self, BufReader, Read};
use std::path::Path;
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{Receiver, SyncSender, channel, sync_channel};
use std::time::{Duration, Instant};

use bmb_io::bam::{Header, MAX_ALLOC, RecordView, aux_value_len};
use bmb_io::bgzf::{decode_block, read_raw_block};
use bmb_mem::HostArray;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Status {
    Single,
    Left,
    Right,
    Pair,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Hit {
    pub tid: usize,
    pub pos: usize,
    pub forward: bool,
    pub mate_forward: bool,
    pub length: usize,
    pub score: i32,
    pub status: Status,
}

// Grow in 2 MiB HostBuf mappings, without reallocating/copying an ever larger
// placement array. Each fragment is a hit count followed by two u64s per hit:
// tid/pos (u32 each), AS (i32), RAD length (u16), status and strand bits.
// A 20M-fragment, single-placement sample uses ~480 MB, independent of BAM
// record size. Small Vecs only index the mappings or hold one fragment.
const STORE_WORDS: usize = 1 << 18;

/// Target number of BGZF blocks per inflate+parse chunk (~2 MiB uncompressed,
/// fitting inside Cortex-X925's 2 MiB L2 cache while halving chunk overhead).
const BLOCKS_PER_CHUNK: usize = 32;

/// Minimum words between fragment-boundary marks exposed for parallel second-pass
/// scheduling (~2 MiB per Rayon task).
pub(crate) const MARK_STRIDE_WORDS: usize = STORE_WORDS;

#[derive(Default)]
pub(crate) struct Fragments {
    chunks: Vec<HostArray<u64>>,
    words: usize,
    /// Word offsets where appended batches begin; each is a fragment boundary.
    marks: Vec<usize>,
}

/// Encode one fragment's RAD geometry, only after the caller has tallied the
/// original (unsaturated, per-hit status) geometry for FLD and detection.
pub(crate) fn encode(hits: &mut [Hit], words: &mut Vec<u64>) {
    rad_geometry(hits);
    words.push(hits.len() as u64);
    for hit in hits {
        words.push(hit.tid as u64 | ((hit.pos as u64) << 32));
        let status = match hit.status {
            Status::Single => 0,
            Status::Left => 1,
            Status::Right => 2,
            Status::Pair => 3,
        };
        words.push(
            u64::from(hit.score as u32)
                | ((hit.length as u64) << 32)
                | (status << 48)
                | (u64::from(hit.forward) << 50)
                | (u64::from(hit.mate_forward) << 51),
        );
    }
}

impl Fragments {
    /// Append whole encoded fragments, marking a fragment boundary when the
    /// accumulated distance since the previous mark reaches `mark_stride`.
    pub(crate) fn extend_with_stride(
        &mut self,
        mut words: &[u64],
        mark_stride: usize,
    ) -> io::Result<()> {
        if words.is_empty() {
            return Ok(());
        }
        if self
            .marks
            .last()
            .is_none_or(|&last| self.words - last >= mark_stride)
        {
            self.marks.push(self.words);
        }
        while !words.is_empty() {
            let offset = self.words % STORE_WORDS;
            if offset == 0 {
                self.chunks.push(HostArray::zeroed(STORE_WORDS)?);
            }
            let n = words.len().min(STORE_WORDS - offset);
            self.chunks.last_mut().unwrap()[offset..offset + n].copy_from_slice(&words[..n]);
            self.words += n;
            words = &words[n..];
        }
        Ok(())
    }

    #[cfg(test)]
    pub fn push(&mut self, hits: &mut [Hit]) -> io::Result<()> {
        let mut words = Vec::new();
        encode(hits, &mut words);
        self.extend_with_stride(&words, 0)
    }

    /// Word ranges that each start and end on fragment boundaries, in order.
    pub fn ranges(&self) -> Vec<std::ops::Range<usize>> {
        let mut ends = self.marks.iter().skip(1).copied().chain([self.words]);
        self.marks
            .iter()
            .map(|&start| start..ends.next().unwrap())
            .collect()
    }

    #[cfg(test)]
    pub fn visit(&self, visit: impl FnMut(&[Hit])) {
        self.visit_range(0..self.words, visit);
    }

    pub fn visit_range(&self, range: std::ops::Range<usize>, mut visit: impl FnMut(&[Hit])) {
        let mut cursor = WordCursor::new(&self.chunks, range);
        let mut hits = Vec::new();
        while let Some(count) = cursor.next_word() {
            hits.clear();
            for _ in 0..count {
                let a = cursor.next_word().unwrap();
                let b = cursor.next_word().unwrap();
                hits.push(Hit {
                    tid: a as u32 as usize,
                    pos: (a >> 32) as usize,
                    score: b as u32 as i32,
                    length: ((b >> 32) & 0xffff) as usize,
                    status: match (b >> 48) & 3 {
                        0 => Status::Single,
                        1 => Status::Left,
                        2 => Status::Right,
                        _ => Status::Pair,
                    },
                    forward: b & (1 << 50) != 0,
                    mate_forward: b & (1 << 51) != 0,
                });
            }
            visit(&hits);
        }
    }
}

struct WordCursor<'a> {
    chunks: &'a [HostArray<u64>],
    chunk_idx: usize,
    pos: usize,
    end_chunk: usize,
    end_pos: usize,
}

impl<'a> WordCursor<'a> {
    fn new(chunks: &'a [HostArray<u64>], range: std::ops::Range<usize>) -> Self {
        Self {
            chunks,
            chunk_idx: range.start / STORE_WORDS,
            pos: range.start % STORE_WORDS,
            end_chunk: range.end / STORE_WORDS,
            end_pos: range.end % STORE_WORDS,
        }
    }

    #[inline(always)]
    fn next_word(&mut self) -> Option<u64> {
        let limit = if self.chunk_idx == self.end_chunk {
            self.end_pos
        } else {
            STORE_WORDS
        };
        if self.pos < limit {
            let w = self.chunks[self.chunk_idx][self.pos];
            self.pos += 1;
            return Some(w);
        }
        if self.chunk_idx == self.end_chunk {
            return None;
        }
        self.chunk_idx += 1;
        self.pos = 0;
        self.next_word()
    }
}

impl Hit {
    #[inline]
    pub fn format(&self) -> usize {
        if self.status != Status::Pair {
            return if self.forward { 10 } else { 11 };
        }
        let base = if self.forward != self.mate_forward {
            1
        } else {
            7
        };
        base + usize::from(!self.forward)
    }
}

#[derive(Debug)]
pub(crate) struct Alignment {
    pub tid: usize,
    pub pos: i32,
    pub mate_tid: i32,
    pub mate_pos: i32,
    pub flags: u16,
    pub length: usize,
    /// `u32::MAX` means deferred (compute from `raw_start..raw_end` in `decoded`
    /// only if this alignment ends up unconsumed as an orphan/single hit).
    pub span: u32,
    pub raw_start: usize,
    pub raw_end: usize,
    pub score: i32,
    pub has_score: bool,
    pub hi: Option<i32>,
}

// Read AS and HI in one traversal, retaining the first occurrence of each
// tag (including a first occurrence with a non-integer or out-of-range value).
fn alignment_tags(rec: RecordView<'_>) -> (Option<i32>, Option<i32>) {
    fn integer(ty: u8, value: &[u8]) -> Option<i32> {
        match ty {
            b'c' => Some(value[0] as i8 as i32),
            b'C' => Some(value[0] as i32),
            b's' => Some(i16::from_le_bytes(value.try_into().ok()?) as i32),
            b'S' => Some(u16::from_le_bytes(value.try_into().ok()?) as i32),
            b'i' => Some(i32::from_le_bytes(value.try_into().ok()?)),
            b'I' => i32::try_from(u32::from_le_bytes(value.try_into().ok()?)).ok(),
            _ => None,
        }
    }
    let mut values = [None; 2];
    let mut seen = [false; 2];
    let mut bytes = rec.aux().unwrap_or_default();
    while bytes.len() >= 3 {
        let ty = bytes[2];
        let body = &bytes[3..];
        let size = match ty {
            b'A' | b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' | b'f' => 4,
            _ => match aux_value_len(ty, body) {
                Some(n) => n,
                None => break,
            },
        };
        let Some(value) = body.get(..size) else { break };
        let index = match &bytes[..2] {
            b"AS" => Some(0),
            b"HI" => Some(1),
            _ => None,
        };
        if let Some(i) = index {
            if !seen[i] {
                values[i] = integer(ty, value);
                seen[i] = true;
            }
            if seen == [true; 2] {
                break;
            }
        }
        bytes = &body[size..];
    }
    (values[0], values[1])
}

pub(crate) fn placements(
    records: &[Alignment],
    decoded: Option<&[u8]>,
    consumed: &mut Vec<bool>,
    hits: &mut Vec<Hit>,
) {
    consumed.clear();
    consumed.resize(records.len(), false);
    hits.clear();
    // Maintain the earliest index that could still be an unconsumed read-2
    // partner. Every index < first_r2 is already consumed or has flag 64 set,
    // so starting the inner scan at first_r2 visits the exact same candidates
    // in the exact same order, turning O(N^2) into O(N) on adjacent pairs.
    let mut first_r2 = 0usize;
    let mut paired_records = 0usize;
    for (i, a) in records.iter().enumerate() {
        if consumed[i] || a.flags & 64 == 0 || a.mate_tid != a.tid as i32 {
            continue;
        }
        while first_r2 < records.len()
            && (consumed[first_r2] || records[first_r2].flags & 64 != 0)
        {
            first_r2 += 1;
        }
        let mut partner = None;
        for (j, b) in records.iter().enumerate().skip(first_r2) {
            if consumed[j]
                || b.flags & 64 != 0
                || b.tid as i32 != a.mate_tid
                || b.pos != a.mate_pos
                || b.mate_tid != a.tid as i32
                || b.mate_pos != a.pos
            {
                continue;
            }
            if a.hi.is_none() || b.hi.is_none() || a.hi == b.hi {
                partner = Some(j);
                break;
            }
            partner.get_or_insert(j);
        }
        if let Some(j) = partner {
            consumed[i] = true;
            consumed[j] = true;
            paired_records += 2;
            let b = &records[j];
            hits.push(Hit {
                tid: a.tid,
                pos: a.pos.min(b.pos).max(0) as usize,
                forward: a.flags & 16 == 0,
                mate_forward: b.flags & 16 == 0,
                length: a.length.max(b.length),
                score: a.score + b.score,
                status: Status::Pair,
            });
        }
    }
    if paired_records == records.len() {
        return;
    }
    for (i, a) in records.iter().enumerate() {
        if !consumed[i] {
            let span = if a.span == u32::MAX {
                let raw = &decoded.expect("deferred span needs decoded buffer")
                    [a.raw_start..a.raw_end];
                RecordView::new(raw).unwrap().reference_length() as usize
            } else {
                a.span as usize
            };
            hits.push(Hit {
                tid: a.tid,
                pos: a.pos.max(0) as usize,
                forward: a.flags & 16 == 0,
                mate_forward: false,
                length: span.min(u16::MAX as usize - 1),
                score: a.score,
                status: if a.flags & 1 == 0 {
                    Status::Single
                } else if a.flags & 64 != 0 {
                    Status::Left
                } else {
                    Status::Right
                },
            });
        }
    }
}

fn materialize_spans(records: &mut [Alignment], decoded: &[u8]) {
    for a in records {
        if a.span == u32::MAX {
            a.span = RecordView::new(&decoded[a.raw_start..a.raw_end])
                .unwrap()
                .reference_length();
        }
    }
}

#[derive(Debug)]
pub(crate) struct ScoreTags {
    pub records: u64,
    pub tagged: u64,
    pub min: i32,
    pub max: i32,
}

impl Default for ScoreTags {
    fn default() -> Self {
        Self { records: 0, tagged: 0, min: i32::MAX, max: i32::MIN }
    }
}

/// Per-fragment integer tallies taken from the original (pre-RAD) geometry:
/// fragment-length observations for both orientations and library detection.
/// All fields are integer sums, so per-batch tallies merge exactly.
pub(crate) struct Tally {
    pub num_processed: u64,
    pub scores: ScoreTags,
    pub opposite: Vec<u64>,
    pub same: Vec<u64>,
    pub detection: [u64; 12],
}

impl Default for Tally {
    fn default() -> Self {
        Self {
            num_processed: 0,
            scores: ScoreTags::default(),
            opposite: vec![0; crate::fld::MAX + 1],
            same: vec![0; crate::fld::MAX + 1],
            detection: [0; 12],
        }
    }
}

impl Tally {
    #[inline]
    pub(crate) fn add(&mut self, hits: &[Hit], records: &[Alignment]) {
        self.num_processed += 1;
        if !hits.is_empty() {
            self.scores.records += records.len() as u64;
            for record in records.iter().filter(|r| r.has_score) {
                self.scores.tagged += 1;
                self.scores.min = self.scores.min.min(record.score);
                self.scores.max = self.scores.max.max(record.score);
            }
        }
        if hits.len() == 1 && hits[0].status == Status::Pair && hits[0].length > 0 {
            let h = &hits[0];
            let bins = if h.forward != h.mate_forward {
                &mut self.opposite
            } else {
                &mut self.same
            };
            bins[h.length.min(crate::fld::MAX)] += 1;
            self.detection[h.format()] += 1;
        }
    }

    pub(crate) fn merge(&mut self, other: &Tally) {
        self.num_processed += other.num_processed;
        self.scores.records += other.scores.records;
        self.scores.tagged += other.scores.tagged;
        self.scores.min = self.scores.min.min(other.scores.min);
        self.scores.max = self.scores.max.max(other.scores.max);
        for (a, b) in self.opposite.iter_mut().zip(&other.opposite) {
            *a += b;
        }
        for (a, b) in self.same.iter_mut().zip(&other.same) {
            *a += b;
        }
        for (a, b) in self.detection.iter_mut().zip(&other.detection) {
            *a += b;
        }
    }

    /// Zero in place, keeping the histogram allocations for reuse.
    pub(crate) fn clear(&mut self) {
        self.num_processed = 0;
        self.scores = ScoreTags::default();
        self.opposite.fill(0);
        self.same.fill(0);
        self.detection = [0; 12];
    }
}

#[inline]
fn group_name(rec: RecordView<'_>) -> &[u8] {
    fragment_name(rec.read_name())
}

/// Salmon strips a terminal slash plus one character when grouping BAM QNAMEs.
pub fn fragment_name(cname: &[u8]) -> &[u8] {
    if cname.len() > 2 && cname[cname.len() - 2] == b'/' {
        &cname[..cname.len() - 2]
    } else {
        cname
    }
}

/// Sequential BGZF reader used only to parse the BAM header; afterward its
/// remaining uncompressed bytes and underlying reader hand off directly to
/// the parallel BGZF body scanner.
struct HeaderBgzfReader<R> {
    inner: R,
    coffset: u64,
    raw: Vec<u8>,
    buf: Vec<u8>,
    pos: usize,
}

impl<R: Read> HeaderBgzfReader<R> {
    fn new(inner: R) -> Self {
        Self {
            inner,
            coffset: 0,
            raw: Vec::new(),
            buf: Vec::new(),
            pos: 0,
        }
    }

    fn into_parts(mut self) -> (R, u64, Vec<u8>) {
        let leftover = self.buf.split_off(self.pos);
        (self.inner, self.coffset, leftover)
    }
}

impl<R: Read> Read for HeaderBgzfReader<R> {
    fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
        if dst.is_empty() {
            return Ok(0);
        }
        while self.pos == self.buf.len() {
            let block_offset = self.coffset;
            let got = read_raw_block(&mut self.inner, &mut self.raw, block_offset)
                .map_err(io::Error::from)?;
            if !got {
                return Ok(0);
            }
            self.coffset += self.raw.len() as u64;
            self.buf.clear();
            self.pos = 0;
            decode_block(&self.raw, block_offset, &mut self.buf).map_err(io::Error::from)?;
        }
        let n = dst.len().min(self.buf.len() - self.pos);
        dst[..n].copy_from_slice(&self.buf[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

#[derive(Default)]
struct CompressedChunk {
    data: Vec<u8>,
    /// `(start, end, file_coffset)` of each raw BGZF block in `data`.
    blocks: Vec<(usize, usize, u64)>,
    trailing_error: Option<io::Error>,
}

impl CompressedChunk {
    fn clear(&mut self) {
        self.data.clear();
        self.blocks.clear();
        self.trailing_error = None;
    }
}

enum ChunkJob {
    Initial(Vec<u8>),
    Compressed(CompressedChunk),
}

struct SpecParsed {
    start: usize,
    end: usize,
    single_group: bool,
    first_name: Vec<u8>,
    first_records: Vec<Alignment>,
    middle_words: Vec<u64>,
    middle_tally: Tally,
    last_name: Vec<u8>,
    last_records: Vec<Alignment>,
    decoded: Vec<u8>,
    trailing_error: Option<io::Error>,
}

enum ChunkOut {
    Speculated(Box<SpecParsed>),
    Unparsed {
        decoded: Vec<u8>,
        trailing_error: Option<io::Error>,
    },
    Error(io::Error),
}

/// Check whether `data[off..]` begins a plausible, self-consistent BAM record
/// (valid `block_size`, `ref_id`, `pos`, printable NUL-terminated QNAME,
/// CIGAR/SEQ/QUAL bounds, and well-formed aux tag framing). Returns the end
/// offset of the record (`off + 4 + block_size`).
fn check_candidate_record(data: &[u8], off: usize, refs: usize) -> Option<usize> {
    if off + 36 > data.len() {
        return None;
    }
    let size = i32::from_le_bytes(data[off..off + 4].try_into().unwrap());
    let size = usize::try_from(size).ok()?;
    if !(32..=MAX_ALLOC).contains(&size) {
        return None;
    }
    let next = off.checked_add(4 + size)?;
    if next > data.len() {
        return None;
    }
    let rec = &data[off + 4..next];
    let ref_id = i32::from_le_bytes(rec[0..4].try_into().unwrap());
    if ref_id < -1 || (ref_id >= 0 && ref_id as usize >= refs) {
        return None;
    }
    let pos = i32::from_le_bytes(rec[4..8].try_into().unwrap());
    if pos < -1 {
        return None;
    }
    let l_rn = rec[8] as usize;
    if l_rn < 2 {
        return None;
    }
    let n_cig = u16::from_le_bytes([rec[12], rec[13]]) as usize;
    let l_seq = u32::from_le_bytes(rec[16..20].try_into().unwrap()) as usize;
    let mref = i32::from_le_bytes(rec[20..24].try_into().unwrap());
    if mref < -1 || (mref >= 0 && mref as usize >= refs) {
        return None;
    }
    let mpos = i32::from_le_bytes(rec[24..28].try_into().unwrap());
    if mpos < -1 {
        return None;
    }
    let seq_start = 32usize.checked_add(l_rn)?.checked_add(4 * n_cig)?;
    let aux_off = seq_start
        .checked_add(l_seq.div_ceil(2))?
        .checked_add(l_seq)?;
    if aux_off > size {
        return None;
    }
    // SAM QNAME is printable non-whitespace ASCII followed by NUL.
    if rec[32 + l_rn - 1] != 0 {
        return None;
    }
    if !rec[32..32 + l_rn - 1]
        .iter()
        .all(|&b| (33..=126).contains(&b))
    {
        return None;
    }
    // Confirm auxiliary tags frame cleanly to the exact end of the record.
    let mut aux = &rec[aux_off..];
    while !aux.is_empty() {
        if aux.len() < 3 {
            return None;
        }
        let body = &aux[3..];
        let len = aux_value_len(aux[2], body)?;
        aux = body.get(len..)?;
    }
    Some(next)
}

/// Speculatively locate a BAM record boundary near the start of `data`.
/// Correctness never relies on this heuristic: the coordinator mathematically
/// verifies that the exact previous seam plus `data[..start]` lands on `start`
/// before accepting any speculative result.
fn find_speculative_start(data: &[u8], refs: usize) -> Option<usize> {
    if data.len() < 256 {
        return None;
    }
    let search_limit = data.len().min(4096);
    for off in 0..search_limit {
        let Some(mut cur) = check_candidate_record(data, off, refs) else {
            continue;
        };
        let mut count = 1usize;
        while count < 6 && cur < data.len() {
            let Some(next) = check_candidate_record(data, cur, refs) else {
                break;
            };
            cur = next;
            count += 1;
        }
        if count >= 6 {
            return Some(off);
        }
    }
    None
}

#[inline]
fn parse_view_into(
    rec: RecordView<'_>,
    raw_start: usize,
    raw_end: usize,
    refs: usize,
    defer_span: bool,
    records: &mut Vec<Alignment>,
) -> io::Result<()> {
    if rec.flag() & 4 == 0 && rec.ref_id() >= 0 {
        if rec.ref_id() as usize >= refs {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM reference id out of range",
            ));
        }
        let (score, hi) = alignment_tags(rec);
        records.push(Alignment {
            tid: rec.ref_id() as usize,
            pos: rec.pos().max(0),
            mate_tid: if rec.flag() & 8 == 0 {
                rec.mate_ref_id()
            } else {
                -1
            },
            mate_pos: rec.mate_pos(),
            flags: rec.flag(),
            length: rec.tlen().unsigned_abs() as usize,
            span: if defer_span {
                u32::MAX
            } else {
                rec.reference_length()
            },
            raw_start,
            raw_end,
            score: score.unwrap_or(0),
            has_score: score.is_some(),
            hi,
        });
    }
    Ok(())
}

enum SpecOutcome {
    Parsed(Box<SpecParsed>),
    Fallback {
        decoded: Vec<u8>,
        words: Vec<u64>,
        trailing_error: Option<io::Error>,
    },
}

/// Parse all complete records in `decoded[start..]` in-place, returning
/// `SpecOutcome::Fallback` if any framing/record error occurs (forcing exact
/// fallback in the coordinator so mispredictions never cause false errors and
/// true errors are always reported at the exact first record in file order).
fn speculative_parse(
    decoded: Vec<u8>,
    start: usize,
    refs: usize,
    mut middle_words: Vec<u64>,
    trailing_error: Option<io::Error>,
) -> SpecOutcome {
    middle_words.clear();
    let mut middle_tally = Tally::default();
    let mut cur_name: &[u8] = &[];
    let mut have_group = false;
    let mut seen_second_group = false;
    let mut first_name = Vec::new();
    let mut first_records = Vec::new();
    let mut cur_records = Vec::new();
    let mut consumed = Vec::new();
    let mut hits = Vec::new();

    let mut pos = start;
    while pos + 4 <= decoded.len() {
        let size = i32::from_le_bytes(decoded[pos..pos + 4].try_into().unwrap());
        let Ok(size) = usize::try_from(size) else {
            return SpecOutcome::Fallback {
                decoded,
                words: middle_words,
                trailing_error,
            };
        };
        if !(32..=MAX_ALLOC).contains(&size) {
            return SpecOutcome::Fallback {
                decoded,
                words: middle_words,
                trailing_error,
            };
        }
        let rec_start = pos + 4;
        let rec_end = rec_start + size;
        if rec_end > decoded.len() {
            break;
        }
        let raw = &decoded[rec_start..rec_end];
        let Ok(rec) = RecordView::new(raw) else {
            return SpecOutcome::Fallback {
                decoded,
                words: middle_words,
                trailing_error,
            };
        };
        let cname = group_name(rec);
        if have_group && cur_name != cname {
            if !seen_second_group {
                materialize_spans(&mut cur_records, &decoded);
                first_name.extend_from_slice(cur_name);
                std::mem::swap(&mut first_records, &mut cur_records);
                seen_second_group = true;
            } else {
                placements(&cur_records, Some(&decoded), &mut consumed, &mut hits);
                middle_tally.add(&hits, &cur_records);
                encode(&mut hits, &mut middle_words);
                cur_records.clear();
            }
        }
        cur_name = cname;
        have_group = true;
        if parse_view_into(rec, rec_start, rec_end, refs, true, &mut cur_records).is_err() {
            return SpecOutcome::Fallback {
                decoded,
                words: middle_words,
                trailing_error,
            };
        }
        pos = rec_end;
    }

    if !have_group {
        return SpecOutcome::Fallback {
            decoded,
            words: middle_words,
            trailing_error,
        };
    }

    materialize_spans(&mut cur_records, &decoded);
    if !seen_second_group {
        first_name.extend_from_slice(cur_name);
        SpecOutcome::Parsed(Box::new(SpecParsed {
            start,
            end: pos,
            single_group: true,
            first_name,
            first_records: cur_records,
            middle_words,
            middle_tally,
            last_name: Vec::new(),
            last_records: Vec::new(),
            decoded,
            trailing_error,
        }))
    } else {
        let last_name = cur_name.to_vec();
        SpecOutcome::Parsed(Box::new(SpecParsed {
            start,
            end: pos,
            single_group: false,
            first_name,
            first_records,
            middle_words,
            middle_tally,
            last_name,
            last_records: cur_records,
            decoded,
            trailing_error,
        }))
    }
}

/// Verify that walking BAM `block_size` frames across `seam || prefix` lands
/// cleanly at the exact end of `prefix` with all valid `block_size`s.
fn verify_seam_lands_at_end(seam: &[u8], prefix: &[u8]) -> bool {
    let seam_len = seam.len();
    let total = seam_len + prefix.len();
    let byte_at = |i: usize| -> u8 {
        if i < seam_len {
            seam[i]
        } else {
            prefix[i - seam_len]
        }
    };
    let mut p = 0usize;
    while p < total {
        if p + 4 > total {
            return false;
        }
        let size = i32::from_le_bytes([
            byte_at(p),
            byte_at(p + 1),
            byte_at(p + 2),
            byte_at(p + 3),
        ]);
        let Ok(size) = usize::try_from(size) else {
            return false;
        };
        if !(32..=MAX_ALLOC).contains(&size) || p + 4 + size > total {
            return false;
        }
        p += 4 + size;
    }
    true
}

pub(crate) struct MergeState {
    refs: usize,
    mark_stride: usize,
    seam: Vec<u8>,
    carry_name: Vec<u8>,
    carry_records: Vec<Alignment>,
    have_carry: bool,
    consumed: Vec<bool>,
    hits: Vec<Hit>,
    scratch_words: Vec<u64>,
    fragments: Fragments,
    tally: Tally,
}

impl MergeState {
    pub(crate) fn new(refs: usize, mark_stride: usize) -> Self {
        Self {
            refs,
            mark_stride,
            seam: Vec::new(),
            carry_name: Vec::new(),
            carry_records: Vec::new(),
            have_carry: false,
            consumed: Vec::new(),
            hits: Vec::new(),
            scratch_words: Vec::new(),
            fragments: Fragments::default(),
            tally: Tally::default(),
        }
    }

    fn flush_carry(&mut self) -> io::Result<()> {
        if !self.have_carry {
            return Ok(());
        }
        placements(
            &self.carry_records,
            None,
            &mut self.consumed,
            &mut self.hits,
        );
        self.tally.add(&self.hits, &self.carry_records);
        self.scratch_words.clear();
        encode(&mut self.hits, &mut self.scratch_words);
        self.fragments
            .extend_with_stride(&self.scratch_words, self.mark_stride)?;
        self.carry_records.clear();
        self.have_carry = false;
        Ok(())
    }

    pub(crate) fn feed_record(&mut self, raw: &[u8]) -> io::Result<()> {
        let rec = RecordView::new(raw)?;
        let cname = group_name(rec);
        if self.have_carry && self.carry_name.as_slice() != cname {
            self.flush_carry()?;
        }
        if !self.have_carry {
            self.carry_name.clear();
            self.carry_name.extend_from_slice(cname);
            self.have_carry = true;
        }
        parse_view_into(rec, 0, raw.len(), self.refs, false, &mut self.carry_records)
    }

    fn parse_block_size(bytes: &[u8]) -> io::Result<usize> {
        let size = i32::from_le_bytes(bytes[..4].try_into().unwrap());
        usize::try_from(size)
            .ok()
            .filter(|&n| (32..=MAX_ALLOC).contains(&n))
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, format!("bad block_size {size}"))
            })
    }

    /// Feed raw uncompressed BAM bytes sequentially, preserving any trailing
    /// partial record in `self.seam`.
    fn feed_bytes(&mut self, bytes: &[u8]) -> io::Result<()> {
        let mut offset = 0usize;
        if !self.seam.is_empty() {
            if self.seam.len() < 4 {
                let take = (4 - self.seam.len()).min(bytes.len());
                self.seam.extend_from_slice(&bytes[..take]);
                offset += take;
                if self.seam.len() < 4 {
                    return Ok(());
                }
            }
            let size = Self::parse_block_size(&self.seam)?;
            let need = (4 + size).saturating_sub(self.seam.len());
            if bytes.len() - offset < need {
                self.seam.extend_from_slice(&bytes[offset..]);
                return Ok(());
            }
            self.seam.extend_from_slice(&bytes[offset..offset + need]);
            offset += need;
            let rec_buf = std::mem::take(&mut self.seam);
            let res = self.feed_record(&rec_buf[4..4 + size]);
            self.seam = rec_buf;
            self.seam.clear();
            res?;
        }
        while offset + 4 <= bytes.len() {
            let size = Self::parse_block_size(&bytes[offset..offset + 4])?;
            let end = offset + 4 + size;
            if end > bytes.len() {
                break;
            }
            self.feed_record(&bytes[offset + 4..end])?;
            offset = end;
        }
        if offset < bytes.len() {
            self.seam.extend_from_slice(&bytes[offset..]);
        }
        Ok(())
    }

    pub(crate) fn finish(mut self) -> io::Result<(Fragments, Tally)> {
        if !self.seam.is_empty() {
            if self.seam.len() >= 4 {
                Self::parse_block_size(&self.seam)?;
            }
            return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
        }
        self.flush_carry()?;
        Ok((self.fragments, self.tally))
    }
}

/// Read BGZF blocks sequentially from `inner` into chunks of `blocks_per_chunk`
/// raw blocks and feed them to the worker pool.
#[allow(clippy::too_many_arguments)]
fn read_compressed_chunks<R: Read>(
    mut inner: R,
    mut coffset: u64,
    initial: Vec<u8>,
    work: SyncSender<(usize, ChunkJob)>,
    tokens: Receiver<()>,
    free_comp: Receiver<CompressedChunk>,
    abort: &AtomicBool,
    blocks_per_chunk: usize,
) -> Duration {
    let start = Instant::now();
    let mut seq = 0usize;
    if !initial.is_empty() {
        if tokens.recv().is_err() || work.send((seq, ChunkJob::Initial(initial))).is_err() {
            return start.elapsed();
        }
        seq += 1;
    }
    let mut raw = Vec::new();
    let mut chunk = free_comp.try_recv().unwrap_or_default();
    chunk.clear();
    loop {
        if abort.load(Ordering::Relaxed) {
            return start.elapsed();
        }
        let block_offset = coffset;
        match read_raw_block(&mut inner, &mut raw, block_offset) {
            Ok(true) => {
                let start_off = chunk.data.len();
                chunk.data.extend_from_slice(&raw);
                let end_off = chunk.data.len();
                chunk.blocks.push((start_off, end_off, block_offset));
                coffset += raw.len() as u64;
                if chunk.blocks.len() >= blocks_per_chunk {
                    let next = free_comp.try_recv().unwrap_or_default();
                    let full = std::mem::replace(&mut chunk, next);
                    chunk.clear();
                    if tokens.recv().is_err()
                        || work.send((seq, ChunkJob::Compressed(full))).is_err()
                    {
                        return start.elapsed();
                    }
                    seq += 1;
                }
            }
            Ok(false) => break,
            Err(e) => {
                chunk.trailing_error = Some(e.into());
                break;
            }
        }
    }
    if (!chunk.blocks.is_empty() || chunk.trailing_error.is_some()) && tokens.recv().is_ok() {
        let _ = work.send((seq, ChunkJob::Compressed(chunk)));
    }
    start.elapsed()
}

/// One BAM pass: reads the header, runs `on_header(&header)` concurrently on a
/// background thread (e.g. FASTA validation), and runs parallel BGZF inflate +
/// speculative in-place BAM parsing across all cores with exact mathematical
/// seam verification on the coordinator. BAM scan errors take precedence over
/// `on_header` errors.
pub(crate) fn scan_with_header_hook<F>(
    path: &Path,
    on_header: F,
) -> io::Result<(Header, Fragments, Tally)>
where
    F: FnOnce(&Header) -> io::Result<()> + Send,
{
    scan_with_options(path, BLOCKS_PER_CHUNK, MARK_STRIDE_WORDS, on_header)
}

fn scan_with_options<F>(
    path: &Path,
    blocks_per_chunk: usize,
    mark_stride: usize,
    on_header: F,
) -> io::Result<(Header, Fragments, Tally)>
where
    F: FnOnce(&Header) -> io::Result<()> + Send,
{
    let timing = std::env::var_os("BMB_QUANT_INFERENCE_TIMING").is_some();
    let header_start = timing.then(Instant::now);
    let file = BufReader::with_capacity(4 << 20, std::fs::File::open(path)?);
    let mut hdr_reader = HeaderBgzfReader::new(file);
    let header = Header::read(&mut hdr_reader)?;
    let (inner, coffset, initial) = hdr_reader.into_parts();
    if header.refs.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "BAM has no references",
        ));
    }
    let header_text = String::from_utf8_lossy(&header.text);
    if header_text.lines().any(|s| {
        s.starts_with("@HD")
            && s.split('\t').any(|f| f == "SO:coordinate")
            && !s.split('\t').any(|f| f == "GO:query")
    }) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "alignment quantification requires read-name-grouped BAM",
        ));
    }
    let header_elapsed = header_start.map(|t| t.elapsed());

    let threads = std::thread::available_parallelism().map_or(1, usize::from);
    let refs = header.refs.len();
    let inflight = 4 * threads;
    let abort = AtomicBool::new(false);
    let work_time = Mutex::new(Duration::ZERO);
    let mut merge_time = Duration::ZERO;
    let mut chunks_seen = 0usize;
    let mut spec_attempted = 0usize;
    let mut spec_accepted = 0usize;

    let (work_tx, work_rx) = sync_channel::<(usize, ChunkJob)>(2 * threads);
    let work_rx = Mutex::new(work_rx);
    let (free_dec_tx, free_dec_rx) = channel::<Vec<u8>>();
    let (free_words_tx, free_words_rx) = channel::<Vec<u64>>();
    let free_dec_rx = Mutex::new(free_dec_rx);
    let free_words_rx = Mutex::new(free_words_rx);
    let mut state = MergeState::new(refs, mark_stride);
    let mut first_error: Option<io::Error> = None;

    let (reader_time, hook_result) = std::thread::scope(|s| {
        let header_ref = &header;
        let hook_handle = s.spawn(move || on_header(header_ref));

        let (done_tx, done_rx) = channel::<(usize, ChunkOut)>();
        let (token_tx, token_rx) = sync_channel::<()>(inflight);
        for _ in 0..inflight {
            token_tx.send(()).expect("token channel has capacity");
        }
        let (free_comp_tx, free_comp_rx) = channel::<CompressedChunk>();

        let abort = &abort;
        let reader = s.spawn(move || {
            read_compressed_chunks(
                inner,
                coffset,
                initial,
                work_tx,
                token_rx,
                free_comp_rx,
                abort,
                blocks_per_chunk.max(1),
            )
        });

        for _ in 0..threads {
            let done_tx = done_tx.clone();
            let free_comp_tx = free_comp_tx.clone();
            let work_rx = &work_rx;
            let free_dec_rx = &free_dec_rx;
            let free_words_rx = &free_words_rx;
            let work_time = &work_time;
            s.spawn(move || {
                let mut busy = Duration::ZERO;
                loop {
                    let Ok((seq, job)) = work_rx.lock().unwrap().recv() else {
                        break;
                    };
                    let t0 = timing.then(Instant::now);
                    let out = match job {
                        ChunkJob::Initial(decoded) => {
                            let words = free_words_rx
                                .lock()
                                .unwrap()
                                .try_recv()
                                .unwrap_or_default();
                            match speculative_parse(decoded, 0, refs, words, None) {
                                SpecOutcome::Parsed(parsed) => ChunkOut::Speculated(parsed),
                                SpecOutcome::Fallback {
                                    decoded,
                                    words,
                                    trailing_error,
                                } => {
                                    drop(words);
                                    ChunkOut::Unparsed {
                                        decoded,
                                        trailing_error,
                                    }
                                }
                            }
                        }
                        ChunkJob::Compressed(mut comp) => {
                            let mut decoded = free_dec_rx
                                .lock()
                                .unwrap()
                                .try_recv()
                                .unwrap_or_default();
                            decoded.clear();
                            let mut decode_err = None;
                            for &(start, end, blk_off) in &comp.blocks {
                                if let Err(e) =
                                    decode_block(&comp.data[start..end], blk_off, &mut decoded)
                                {
                                    decode_err = Some(io::Error::from(e));
                                    break;
                                }
                            }
                            let trailing_error = comp.trailing_error.take();
                            comp.clear();
                            let _ = free_comp_tx.send(comp);
                            if let Some(e) = decode_err {
                                ChunkOut::Error(e)
                            } else if let Some(spec_start) = find_speculative_start(&decoded, refs)
                            {
                                let words = free_words_rx
                                    .lock()
                                    .unwrap()
                                    .try_recv()
                                    .unwrap_or_default();
                                match speculative_parse(
                                    decoded,
                                    spec_start,
                                    refs,
                                    words,
                                    trailing_error,
                                ) {
                                    SpecOutcome::Parsed(parsed) => ChunkOut::Speculated(parsed),
                                    SpecOutcome::Fallback {
                                        decoded,
                                        words,
                                        trailing_error,
                                    } => {
                                        drop(words);
                                        ChunkOut::Unparsed {
                                            decoded,
                                            trailing_error,
                                        }
                                    }
                                }
                            } else {
                                ChunkOut::Unparsed {
                                    decoded,
                                    trailing_error,
                                }
                            }
                        }
                    };
                    if let Some(t0) = t0 {
                        busy += t0.elapsed();
                    }
                    if done_tx.send((seq, out)).is_err() {
                        break;
                    }
                }
                *work_time.lock().unwrap() += busy;
            });
        }
        drop((done_tx, free_comp_tx));

        let mut pending: BTreeMap<usize, ChunkOut> = BTreeMap::new();
        let mut next = 0usize;
        for (seq, out) in done_rx {
            pending.insert(seq, out);
            while let Some(out) = pending.remove(&next) {
                next += 1;
                chunks_seen += 1;
                let t0 = timing.then(Instant::now);
                match out {
                    ChunkOut::Error(e) => {
                        if first_error.is_none() {
                            first_error = Some(e);
                            abort.store(true, Ordering::Relaxed);
                        }
                    }
                    ChunkOut::Unparsed {
                        decoded,
                        trailing_error,
                    } => {
                        if first_error.is_none() {
                            if let Err(e) = state.feed_bytes(&decoded) {
                                first_error = Some(e);
                                abort.store(true, Ordering::Relaxed);
                            } else if let Some(e) = trailing_error {
                                first_error = Some(e);
                                abort.store(true, Ordering::Relaxed);
                            }
                        }
                        let _ = free_dec_tx.send(decoded);
                    }
                    ChunkOut::Speculated(mut spec) => {
                        spec_attempted += 1;
                        if first_error.is_none() {
                            if verify_seam_lands_at_end(&state.seam, &spec.decoded[..spec.start]) {
                                spec_accepted += 1;
                                let res = (|| -> io::Result<()> {
                                    state.feed_bytes(&spec.decoded[..spec.start])?;
                                    debug_assert!(state.seam.is_empty());
                                    if state.have_carry
                                        && state.carry_name.as_slice() == spec.first_name.as_slice()
                                    {
                                        state.carry_records.append(&mut spec.first_records);
                                    } else {
                                        state.flush_carry()?;
                                        state.carry_name.clear();
                                        state.carry_name.extend_from_slice(&spec.first_name);
                                        state.carry_records = std::mem::take(&mut spec.first_records);
                                        state.have_carry = true;
                                    }
                                    if !spec.single_group {
                                        state.flush_carry()?;
                                        state.tally.merge(&spec.middle_tally);
                                        state
                                            .fragments
                                            .extend_with_stride(&spec.middle_words, mark_stride)?;
                                        state.carry_name.clear();
                                        state.carry_name.extend_from_slice(&spec.last_name);
                                        state.carry_records = std::mem::take(&mut spec.last_records);
                                        state.have_carry = true;
                                    }
                                    state.seam.extend_from_slice(&spec.decoded[spec.end..]);
                                    Ok(())
                                })();
                                if let Err(e) = res {
                                    first_error = Some(e);
                                    abort.store(true, Ordering::Relaxed);
                                } else if let Some(e) = spec.trailing_error.take() {
                                    first_error = Some(e);
                                    abort.store(true, Ordering::Relaxed);
                                }
                            } else {
                                // Misprediction or seam framing error: exact sequential parse.
                                if let Err(e) = state.feed_bytes(&spec.decoded) {
                                    first_error = Some(e);
                                    abort.store(true, Ordering::Relaxed);
                                } else if let Some(e) = spec.trailing_error.take() {
                                    first_error = Some(e);
                                    abort.store(true, Ordering::Relaxed);
                                }
                            }
                        }
                        let _ = free_dec_tx.send(spec.decoded);
                        let _ = free_words_tx.send(spec.middle_words);
                    }
                }
                if let Some(t0) = t0 {
                    merge_time += t0.elapsed();
                }
                let _ = token_tx.send(());
            }
        }
        let rtime = reader.join().expect("BAM reader panicked");
        let hres = hook_handle.join().expect("header hook panicked");
        (rtime, hres)
    });

    if timing {
        eprintln!(
            "salmon-quant timing: scan header {:.3}s, reader {:.3}s, workers {:.3}s (summed, {threads} threads, {chunks_seen} chunks, {spec_accepted}/{spec_attempted} spec), merge+store {:.3}s",
            header_elapsed.unwrap_or_default().as_secs_f64(),
            reader_time.as_secs_f64(),
            work_time.into_inner().unwrap().as_secs_f64(),
            merge_time.as_secs_f64(),
        );
    }

    if let Some(e) = first_error {
        return Err(e);
    }
    let (fragments, tally) = state.finish()?;
    hook_result?;
    Ok((header, fragments, tally))
}

/// Reproduce the RAD writer/reader round trip without materializing a RAD file.
/// The fragment-level status replaces each hit's own status (even mixed hits).
pub(crate) fn rad_geometry(hits: &mut [Hit]) {
    let mut status = Status::Single;
    for hit in hits.iter() {
        // Left and right orphans have equal rank; the last one wins.
        if hit.status == Status::Pair || (status != Status::Pair && hit.status != Status::Single) {
            status = hit.status;
        }
    }
    for hit in hits {
        hit.length = hit.length.min(u16::MAX as usize);
        hit.status = status;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn placements(records: &[Alignment]) -> Vec<Hit> {
        let mut hits = Vec::new();
        super::placements(records, None, &mut Vec::new(), &mut hits);
        hits
    }

    #[test]
    fn compact_fragments_preserve_rad_fields_and_order_across_mappings() {
        let mut store = Fragments::default();
        store.push(&mut []).unwrap();
        let make_hit = |i: usize| Hit {
            tid: u32::MAX as usize - i,
            pos: i as u32 as usize,
            score: if i.is_multiple_of(2) {
                i32::MIN
            } else {
                i32::MAX
            },
            length: usize::MAX,
            forward: i & 1 != 0,
            mate_forward: i & 2 != 0,
            status: match i % 4 {
                0 => Status::Single,
                1 => Status::Left,
                2 => Status::Right,
                _ => Status::Pair,
            },
        };
        let count = STORE_WORDS / 3 + 3;
        for i in 0..count {
            store.push(&mut [make_hit(i)]).unwrap();
        }
        // Mixed per-hit statuses become one fragment-level status, after FLD
        // has used the original geometry; the final orphan wins equal ranks.
        let mut mixed = [make_hit(0), make_hit(1), make_hit(2)];
        store.push(&mut mixed).unwrap();
        assert!(mixed.iter().all(|h| h.status == Status::Right));
        let mut visited = 0;
        store.visit(|hits| {
            match visited {
                0 => assert!(hits.is_empty()),
                n if n <= count => {
                    let mut expected = make_hit(n - 1);
                    expected.length = u16::MAX as usize;
                    assert_eq!(hits, &[expected]);
                }
                _ => assert_eq!(hits, &mixed),
            }
            visited += 1;
        });
        assert_eq!(visited, count + 2);
        assert_eq!(store.chunks.len(), 2);
    }

    #[test]
    fn as_and_hi_keep_integer_types_first_occurrences_and_malformed_tag_behavior() {
        let tags = |aux: &[u8]| {
            let mut raw = vec![0; 32];
            raw.extend_from_slice(aux);
            alignment_tags(RecordView::new(&raw).unwrap())
        };
        for (ty, bytes, expected) in [
            (b'c', vec![255], -1),
            (b'C', vec![255], 255),
            (b's', (-123i16).to_le_bytes().to_vec(), -123),
            (b'S', u16::MAX.to_le_bytes().to_vec(), 65535),
            (b'i', i32::MIN.to_le_bytes().to_vec(), i32::MIN),
            (b'I', (123u32).to_le_bytes().to_vec(), 123),
        ] {
            let mut aux = b"ZZZskip\0AS".to_vec();
            aux.push(ty);
            aux.extend(bytes);
            aux.extend_from_slice(b"HIc\x07ASc\x09HIc\x08");
            assert_eq!(tags(&aux), (Some(expected), Some(7)));
        }
        assert_eq!(tags(b"HIZx\0HIc\x07ASc\x05"), (Some(5), None));
        assert_eq!(tags(b"ASI\xff\xff\xff\xffHIc\x07"), (None, Some(7)));
        assert_eq!(tags(b"ASc\x05ZZi\x00HIc\x07"), (Some(5), None));
        assert_eq!(tags(b"ZZqASc\x05HIc\x07"), (None, None));
        assert_eq!(tags(b"HIc\x07ASi\x00"), (None, Some(7)));
        assert_eq!(tags(&[]), (None, None));
    }

    #[test]
    fn batch_boundaries_do_not_change_the_store_or_tallies() {
        // Same location rule as tests/fixture.rs: BMB_RNASEQ_FIXTURE, else under HOME.
        let root = match std::env::var_os("BMB_RNASEQ_FIXTURE") {
            Some(path) => std::path::PathBuf::from(path),
            None => {
                let Some(home) = std::env::var_os("HOME") else {
                    fixture::check(
                        false,
                        "set BMB_RNASEQ_FIXTURE or HOME to locate the rnaseq-test BAM",
                    );
                    return;
                };
                std::path::PathBuf::from(home).join("omics-fixtures/rnaseq-test")
            }
        };
        let bam = root.join("results/star_salmon/WT_REP1.Aligned.toTranscriptome.out.bam");
        if !fixture::check(
            bam.is_file(),
            format!("{}; provide rnaseq-test fixture", bam.display()),
        ) {
            return;
        }
        let snapshot = |blocks_per_chunk, mark_stride| {
            let (_, store, tally) =
                scan_with_options(&bam, blocks_per_chunk, mark_stride, |_| Ok(())).unwrap();
            let mut fragments = Vec::new();
            store.visit(|hits| fragments.push(hits.to_vec()));
            let mut split = Vec::new();
            for range in store.ranges() {
                store.visit_range(range, |hits| split.push(hits.to_vec()));
            }
            assert_eq!(split, fragments);
            let t = (
                tally.num_processed,
                tally.opposite,
                tally.same,
                tally.detection,
            );
            (fragments, t, store.marks.len())
        };
        let (whole, tally, _) = snapshot(usize::MAX, 0);
        assert_eq!(whole.len() as u64, tally.0);
        for blocks in [1, 2, 3, 7, 16, 64] {
            let (fragments, t, marks) = snapshot(blocks, 0);
            assert!(marks >= 1);
            assert_eq!(fragments, whole);
            assert_eq!(t, tally);
        }
    }

    fn alignment(read1: bool, pos: i32, mate_pos: i32, hi: i32) -> Alignment {
        Alignment {
            tid: 0,
            pos,
            mate_tid: 0,
            mate_pos,
            flags: 1 | if read1 { 64 | 16 } else { 128 },
            length: 200,
            span: 75,
            raw_start: 0,
            raw_end: 0,
            score: 50,
            has_score: true,
            hi: Some(hi),
        }
    }

    #[test]
    fn reciprocal_pairs_do_not_form_a_cross_product() {
        let records = [
            alignment(true, 100, 200, 1),
            alignment(true, 120, 220, 2),
            alignment(false, 200, 100, 1),
            alignment(false, 220, 120, 2),
        ];
        let hits = placements(&records);
        assert_eq!(hits.len(), 2);
        assert!(
            hits.iter()
                .all(|h| h.status == Status::Pair && crate::LibraryType::Isr.compatible(h))
        );
        assert_eq!(hits[0].score, 100);
        assert_eq!(hits[1].pos, 120);
        // An unmatched alignment must survive as an orphan, never as an invented pair.
        let hits = placements(&records[..3]);
        assert_eq!(hits.len(), 2);
        assert_eq!(hits[1].status, Status::Left);
        assert_eq!(hits[1].length, 75);
    }

    #[test]
    fn rad_pair_status_overrides_orphans_without_restoring_lost_geometry() {
        let records = [
            alignment(true, 200, 100, 1),
            alignment(false, 100, 200, 1),
            alignment(true, 300, 400, 2),
        ];
        let mut hits = placements(&records);
        // This pair's coordinate orientation is outward; RAD retains strands only.
        assert_eq!(hits[0].format(), 2);
        assert!(crate::LibraryType::Isr.compatible(&hits[0]));
        assert_eq!(hits[1].status, Status::Left);
        rad_geometry(&mut hits);
        assert!(hits.iter().all(|h| h.status == Status::Pair));
        assert_eq!(hits[1].length, 75);
        assert!(!crate::LibraryType::Isr.compatible(&hits[1]));
    }
}
