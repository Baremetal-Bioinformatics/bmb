//! Exact `samtools 1.24` (`htslib 1.24`) `.bai` writer (`hts.c`, `sam.c`,
//! `bgzf.c`, `khash.h`).
//!
//! Unlike [`crate::htsjdk_index`] (which reproduces htsjdk 4.2.0 `BAMIndexer`),
//! this module reproduces htslib 1.24's byte-exact `BAI\x01` format:
//! - `khash(bin)` slot serialization order (identity hash, triangular probing,
//!   0.77 load-factor rehash with in-place kick-outs, `kh_del` tombstones);
//! - `compress_binning` bottom-up compaction over levels `5..=1` merging child
//!   bins with compressed span `< 0x10000` (`HTS_MIN_MARKER_DIST`) into their
//!   parent bin only when that parent bin already exists;
//! - open-span coalescing during `hts_idx_push` and same-BGZF-block coalescing
//!   (`prev.v >> 16 >= next.u >> 16`) in `compress_binning`;
//! - backward linear-index gap fill (`update_loff`);
//! - `META_BIN = 37450` holding `(off_beg, off_end)` and `(n_mapped, n_unmapped)`;
//! - trailing `n_no_coor: u64`;
//! - exact `bgzf_tell` block-end virtual-offset normalization to
//!   `(next_coffset << 16) | 0`, ending at `(eof_block_coffset << 16)`.
//!
//! Two streaming entry points are provided for zero-extra-read indexing:
//! - [`SamtoolsBaiBuilder`]: fed records and their ending virtual offsets
//!   (e.g., alongside [`crate::bgzf::BgzfWriter::virtual_offset`]);
//! - [`StreamBaiBuilder`]: fed BGZF [`BlockInfo`] + uncompressed block payloads
//!   as a BAM is written or decoded.
//!
//! For gating or offline indexing of an existing BAM file, use
//! [`build_from_bam`] / [`build_from_bam_threads`] / [`write_from_bam`].

#[cfg(test)]
#[path = "../../../test-support/fixtures.rs"]
mod fixture;

use std::fs::File;
use std::io::{self, BufReader, Read, Write};
use std::path::Path;

use crate::bam::{MAGIC as BAM_MAGIC, MAX_ALLOC, RecordView, aux_value_len};
use crate::bgzf::{BgzfError, BlockInfo, decode_block, read_raw_block};
use crate::htsjdk_index::{DecodePool, MAX_INDEX_THREADS, default_index_threads};

/// Uncompressed BAI magic bytes (`SAMv1 §5.2`).
pub const BAI_MAGIC: &[u8; 4] = b"BAI\x01";
/// Fixed BAI linear-index shift (`1 << 14 = 16384` bp windows).
pub const MIN_SHIFT: u32 = 14;
/// Fixed BAI binning hierarchy depth (`5` levels below root bin `0`).
pub const N_LVLS: u32 = 5;
/// Total genomic bins in BAI (`((1 << 18) - 1) / 7 = 37449`).
pub const N_BINS: u32 = ((1u32 << (3 * (N_LVLS + 1))) - 1) / 7;
/// Metadata pseudo-bin (`n_bins + 1 = 37450`).
pub const META_BIN: u32 = N_BINS + 1;
/// Maximum 0-based exclusive end coordinate representable in BAI (`512 MiB`).
pub const MAX_BAI_COORD: i64 = 1i64 << (MIN_SHIFT + 3 * N_LVLS);
/// `HTS_MIN_MARKER_DIST` (`0x10000` compressed bytes).
const MIN_MARKER_DIST: u64 = 0x10000;
const BAM_FUNMAP: u16 = 0x4;

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

fn bgzf_err(e: BgzfError) -> io::Error {
    e.into()
}

const fn first_bin(level: u32) -> u32 {
    ((1u32 << (3 * level)) - 1) / 7
}

/// `hts_reg2bin(beg, end, 14, 5)` for 0-based half-open `[beg, end)`.
pub fn reg2bin(beg: i64, end: i64) -> u32 {
    let end = end - 1;
    let mut s = MIN_SHIFT;
    let mut l = N_LVLS;
    let mut t = first_bin(N_LVLS);
    while l > 0 {
        if (beg >> s) == (end >> s) {
            return t + (beg >> s) as u32;
        }
        l -= 1;
        s += 3;
        t -= 1u32 << (3 * l);
    }
    0
}

/// Extract reference span of a BAM record's CIGAR, promoting a `CG:B:I` long
/// CIGAR array when present (SAMv1 §4.2.2, `htslib sam.c:bam_tag2cigar`). As in
/// htslib, `CG:B:i` counts too, and an array with fewer operations than the
/// two inline ones does not.
fn cigar_reference_length(v: &RecordView<'_>) -> u32 {
    let mut cigar = v.cigar();
    if let (Some(c0), Some(c1), None) = (cigar.next(), cigar.next(), cigar.next())
        && c0 == ((v.len() as u32) << 4 | 4)
        && (c1 & 0xf) == 3
        && let Some(rlen) = cg_tag_reference_length(v)
    {
        return rlen;
    }
    v.reference_length()
}

fn cg_tag_reference_length(v: &RecordView<'_>) -> Option<u32> {
    let mut aux = v.aux()?;
    while aux.len() >= 3 {
        let (t, ty) = ([aux[0], aux[1]], aux[2]);
        let body = &aux[3..];
        let len = aux_value_len(ty, body)?;
        if t == *b"CG" {
            if ty != b'B' || !matches!(*body.first()?, b'I' | b'i') {
                return None;
            }
            let n = u32::from_le_bytes(body.get(1..5)?.try_into().unwrap()) as usize;
            if n < 2 {
                return None;
            }
            let bytes = body.get(5..5 + n * 4)?;
            let mut rlen = 0u32;
            for &op_bytes in bytes.as_chunks::<4>().0 {
                let op = u32::from_le_bytes(op_bytes);
                if matches!(op & 0xf, 0 | 2 | 3 | 7 | 8) {
                    rlen = rlen.wrapping_add(op >> 4);
                }
            }
            return Some(rlen);
        }
        aux = body.get(len..)?;
    }
    None
}

// ---------------------------------------------------------------------------
// Exact khash(bin) table & compress_binning

#[derive(Clone, Default)]
enum Slot {
    #[default]
    Empty,
    Deleted,
    Occupied(u32, Vec<(u64, u64)>),
}

/// Exact replica of htslib's `KHASH_MAP_INIT_INT(bin, bins_t)`:
/// integer identity hash, triangular probing (`step += 1`), 0.77 load factor
/// (`(n_buckets as f64 * 0.77 + 0.5) as usize`), in-place kick-out rehash,
/// and `kh_del` tombstones so serialized bin order matches `samtools 1.24`.
#[derive(Default)]
struct Bins {
    slots: Vec<Slot>,
    count: usize,
}

impl Bins {
    fn find(&self, key: u32) -> Option<usize> {
        if self.slots.is_empty() {
            return None;
        }
        let mask = self.slots.len() - 1;
        let mut at = key as usize & mask;
        let mut step = 0usize;
        loop {
            match &self.slots[at] {
                Slot::Empty => return None,
                Slot::Occupied(k, _) if *k == key => return Some(at),
                Slot::Deleted | Slot::Occupied(..) => {}
            }
            step += 1;
            at = (at + step) & mask;
        }
    }

    fn grow(&mut self) {
        let old_len = self.slots.len();
        let new_len = (old_len * 2).max(4);
        self.slots.resize_with(new_len, || Slot::Empty);
        let mask = new_len - 1;
        let mut occupied = vec![false; new_len];
        for j in 0..old_len {
            if occupied[j] {
                continue;
            }
            let Slot::Occupied(key, chunks) = std::mem::replace(&mut self.slots[j], Slot::Empty)
            else {
                continue;
            };
            let mut item = (key, chunks);
            loop {
                let mut at = item.0 as usize & mask;
                let mut step = 0usize;
                while occupied[at] {
                    step += 1;
                    at = (at + step) & mask;
                }
                occupied[at] = true;
                match std::mem::replace(&mut self.slots[at], Slot::Occupied(item.0, item.1)) {
                    Slot::Occupied(next_key, next_chunks) => item = (next_key, next_chunks),
                    Slot::Empty | Slot::Deleted => break,
                }
            }
        }
    }

    fn append(&mut self, key: u32, chunk: (u64, u64)) {
        // kh_put checks load before lookup, so an existing key at the threshold
        // still triggers kh_resize (matches htslib insert_to_b).
        if self.count >= (self.slots.len() as f64 * 0.77 + 0.5) as usize {
            self.grow();
        }
        let at = if let Some(at) = self.find(key) {
            at
        } else {
            let mask = self.slots.len() - 1;
            let mut at = key as usize & mask;
            let mut step = 0usize;
            while matches!(self.slots[at], Slot::Occupied(..)) {
                step += 1;
                at = (at + step) & mask;
            }
            self.slots[at] = Slot::Occupied(key, Vec::new());
            self.count += 1;
            at
        };
        if let Slot::Occupied(_, chunks) = &mut self.slots[at] {
            chunks.push(chunk);
        }
    }

    /// Exact port of `compress_binning` (`htslib 1.24 hts.c:2464-2513`).
    fn compress_binning(&mut self) {
        if self.slots.is_empty() {
            return;
        }
        for level in (1..=N_LVLS).rev() {
            let start = first_bin(level);
            for at in 0..self.slots.len() {
                let (key, can_merge) = match &mut self.slots[at] {
                    Slot::Occupied(k, chunks) if *k < N_BINS && *k >= start => {
                        if level < N_LVLS && chunks.len() > 1 {
                            chunks.sort_unstable();
                        }
                        let span = (chunks.last().unwrap().1 >> 16) - (chunks[0].0 >> 16);
                        (*k, span < MIN_MARKER_DIST)
                    }
                    _ => continue,
                };
                if !can_merge {
                    continue;
                }
                let parent = (key - 1) >> 3;
                let Some(p) = self.find(parent) else {
                    continue;
                };
                let Slot::Occupied(_, child_chunks) =
                    std::mem::replace(&mut self.slots[at], Slot::Deleted)
                else {
                    unreachable!("checked Occupied above");
                };
                if let Slot::Occupied(_, parent_chunks) = &mut self.slots[p] {
                    parent_chunks.extend(child_chunks);
                }
                self.count -= 1;
            }
        }
        for slot in &mut self.slots {
            let Slot::Occupied(key, chunks) = slot else {
                continue;
            };
            if *key >= N_BINS || chunks.is_empty() {
                continue;
            }
            if *key == 0 && chunks.len() > 1 {
                chunks.sort_unstable();
            }
            let mut m = 0usize;
            for l in 1..chunks.len() {
                if (chunks[m].1 >> 16) >= (chunks[l].0 >> 16) {
                    if chunks[l].1 > chunks[m].1 {
                        chunks[m].1 = chunks[l].1;
                    }
                } else {
                    m += 1;
                    chunks[m] = chunks[l];
                }
            }
            chunks.truncate(m + 1);
        }
    }
}

#[derive(Default)]
struct Contig {
    bins: Bins,
    linear: Vec<u64>,
}

// ---------------------------------------------------------------------------
// Low-level streaming builder (hts_idx_init / hts_idx_push / hts_idx_finish)

/// Streaming `samtools 1.24` (`htslib 1.24`) `.bai` builder fed BAM records and
/// their ending BGZF virtual offsets.
///
/// Mirrors `hts_idx_init`, `hts_idx_push`, `hts_idx_finish`, and
/// `hts_idx_save_core` (BAI path). Works directly alongside a streaming
/// [`crate::bgzf::BgzfWriter`] without re-reading the BAM from disk:
/// pass `writer.virtual_offset()` right after writing the BAM header to
/// [`SamtoolsBaiBuilder::new`], pass `writer.virtual_offset()` after writing
/// each record to [`SamtoolsBaiBuilder::push_record`], and pass
/// `(eof_block_coffset << 16)` from
/// [`crate::bgzf::BgzfWriter::finish_with_eof_offset`] to
/// [`SamtoolsBaiBuilder::finish`].
pub struct SamtoolsBaiBuilder {
    contigs: Vec<Contig>,
    last_tid: i32,
    last_bin: u32,
    last_coor: i64,
    last_off: u64,
    save_off: u64,
    off_beg: u64,
    n_mapped: u64,
    n_unmapped: u64,
    n_no_coor: u64,
    finished_placed: bool,
}

impl SamtoolsBaiBuilder {
    /// Initialise a BAI builder for `n_ref` header references, where the first
    /// BAM record begins at virtual offset `first_record_vo` (the virtual
    /// offset immediately after the BAM header).
    pub fn new(n_ref: usize, first_record_vo: u64) -> Self {
        let mut contigs = Vec::with_capacity(n_ref);
        contigs.resize_with(n_ref, Contig::default);
        Self {
            contigs,
            last_tid: -1,
            last_bin: u32::MAX,
            last_coor: 0,
            last_off: first_record_vo,
            save_off: first_record_vo,
            off_beg: first_record_vo,
            n_mapped: 0,
            n_unmapped: 0,
            n_no_coor: 0,
            finished_placed: false,
        }
    }

    fn flush_current_contig(&mut self, end_off: u64) {
        if self.last_tid >= 0 {
            let contig = &mut self.contigs[self.last_tid as usize];
            if self.last_bin != u32::MAX {
                contig.bins.append(self.last_bin, (self.save_off, end_off));
            }
            contig.bins.append(META_BIN, (self.off_beg, end_off));
            contig.bins.append(META_BIN, (self.n_mapped, self.n_unmapped));
        }
    }

    /// Push one alignment interval `(tid, beg, end)` ending at virtual offset
    /// `end_vo` (`hts_idx_push`, `hts.c:2560-2642`).
    pub fn push(
        &mut self,
        tid: i32,
        beg: i32,
        end: i32,
        end_vo: u64,
        is_mapped: bool,
    ) -> io::Result<()> {
        if tid >= self.contigs.len() as i32 {
            return Err(invalid(format!(
                "BAM ref_id {tid} out of bounds for n_ref={}",
                self.contigs.len()
            )));
        }
        if tid < 0 {
            if !self.finished_placed {
                self.flush_current_contig(self.last_off);
                self.finished_placed = true;
            }
            self.n_no_coor += 1;
            self.last_off = end_vo;
            return Ok(());
        }
        if self.finished_placed {
            return Err(invalid("placed BAM record after unplaced records"));
        }
        let mut beg = i64::from(beg);
        let mut end = i64::from(end);
        if beg < 0 {
            beg = 0;
        }
        if end <= 0 {
            end = 1;
        }
        if beg > end {
            return Err(invalid(format!("invalid BAM interval [{beg}, {end})")));
        }
        if end == beg {
            end = beg + 1;
        }
        if end > MAX_BAI_COORD {
            return Err(invalid(format!(
                "coordinate {end} exceeds BAI limit ({MAX_BAI_COORD}); use CSI"
            )));
        }
        if tid != self.last_tid {
            if tid < self.last_tid {
                return Err(invalid(format!(
                    "BAM is not coordinate sorted by reference ({tid} after {})",
                    self.last_tid
                )));
            }
            self.flush_current_contig(self.last_off);
            self.last_tid = tid;
            self.last_bin = u32::MAX;
            self.last_coor = 0;
            self.off_beg = self.last_off;
            self.n_mapped = 0;
            self.n_unmapped = 0;
        } else if beg < self.last_coor {
            return Err(invalid(format!(
                "BAM is not coordinate sorted on ref_id {tid} ({beg} after {})",
                self.last_coor
            )));
        }

        let bin = reg2bin(beg, end);
        let contig = &mut self.contigs[tid as usize];
        if bin != self.last_bin {
            if self.last_bin != u32::MAX {
                contig
                    .bins
                    .append(self.last_bin, (self.save_off, self.last_off));
            }
            self.save_off = self.last_off;
            self.last_bin = bin;
        }

        let lo = (beg >> MIN_SHIFT) as usize;
        let hi = ((end - 1) >> MIN_SHIFT) as usize;
        if hi >= contig.linear.len() {
            contig.linear.resize(hi + 1, u64::MAX);
        }
        for v in &mut contig.linear[lo..=hi] {
            if *v == u64::MAX {
                *v = self.last_off;
            }
        }

        if is_mapped {
            self.n_mapped += 1;
        } else {
            self.n_unmapped += 1;
        }
        self.last_coor = beg;
        self.last_off = end_vo;
        Ok(())
    }

    /// Push one raw BAM record payload (without its 4-byte `block_size` prefix)
    /// whose bytes end at virtual offset `end_vo`.
    pub fn push_record(&mut self, raw: &[u8], end_vo: u64) -> io::Result<()> {
        let v = RecordView::new(raw)?;
        let tid = v.ref_id();
        let flag = v.flag();
        let is_mapped = flag & BAM_FUNMAP == 0;
        let pos = v.pos();
        let end = if tid < 0 {
            pos.saturating_add(1)
        } else {
            let rlen = if is_mapped {
                cigar_reference_length(&v)
            } else {
                0
            };
            let span = rlen.max(1);
            let end64 = i64::from(pos) + i64::from(span);
            if end64 > i64::from(i32::MAX) {
                return Err(invalid(format!(
                    "BAM record end coordinate {end64} overflows i32"
                )));
            }
            end64 as i32
        };
        self.push(tid, pos, end, end_vo, is_mapped)
    }

    /// Finalize the index at `final_vo` (typically `(eof_block_coffset << 16)`)
    /// and write the complete uncompressed `BAI\x01` payload to `w`.
    pub fn write_finish<W: Write>(mut self, final_vo: u64, w: &mut W) -> io::Result<()> {
        if !self.finished_placed {
            self.flush_current_contig(final_vo);
            self.finished_placed = true;
        }
        w.write_all(BAI_MAGIC)?;
        w.write_all(&(self.contigs.len() as i32).to_le_bytes())?;
        for contig in &mut self.contigs {
            // Backward linear-index fill (htslib hts.c:2440-2443).
            for l in (0..contig.linear.len().saturating_sub(1)).rev() {
                if contig.linear[l] == u64::MAX {
                    contig.linear[l] = contig.linear[l + 1];
                }
            }
            contig.bins.compress_binning();

            w.write_all(&(contig.bins.count as i32).to_le_bytes())?;
            for slot in &contig.bins.slots {
                if let Slot::Occupied(bin, chunks) = slot {
                    w.write_all(&bin.to_le_bytes())?;
                    w.write_all(&(chunks.len() as i32).to_le_bytes())?;
                    for &(u, v) in chunks {
                        w.write_all(&u.to_le_bytes())?;
                        w.write_all(&v.to_le_bytes())?;
                    }
                }
            }
            w.write_all(&(contig.linear.len() as i32).to_le_bytes())?;
            for &off in &contig.linear {
                w.write_all(&off.to_le_bytes())?;
            }
        }
        w.write_all(&self.n_no_coor.to_le_bytes())?;
        Ok(())
    }

    /// Finalize the index at `final_vo` and return the complete `BAI\x01` bytes.
    pub fn finish(self, final_vo: u64) -> io::Result<Vec<u8>> {
        let mut out = Vec::new();
        self.write_finish(final_vo, &mut out)?;
        Ok(out)
    }
}

// ---------------------------------------------------------------------------
// Block-stream builder (fed BGZF BlockInfo + uncompressed block payloads)

enum StreamPhase {
    HeaderPrefix,
    HeaderText {
        remaining: usize,
    },
    HeaderNRef,
    HeaderRefLen {
        n_ref: usize,
        remaining_refs: usize,
    },
    HeaderRefSkip {
        n_ref: usize,
        remaining_refs: usize,
        remaining_bytes: usize,
    },
    RecordLen,
    RecordBody {
        remaining: usize,
    },
}

/// Streaming `.bai` builder fed BGZF block metadata ([`BlockInfo`]) and
/// uncompressed block payloads in file order — zero extra disk read when wired
/// to a fused BAM writer, and also drives [`build_from_bam`].
pub struct StreamBaiBuilder {
    phase: StreamPhase,
    small: [u8; 8],
    small_len: usize,
    rec_buf: Vec<u8>,
    inner: Option<SamtoolsBaiBuilder>,
    final_vo: u64,
}

impl Default for StreamBaiBuilder {
    fn default() -> Self {
        Self::new()
    }
}

impl StreamBaiBuilder {
    pub fn new() -> Self {
        Self {
            phase: StreamPhase::HeaderPrefix,
            small: [0u8; 8],
            small_len: 0,
            rec_buf: Vec::new(),
            inner: None,
            final_vo: 0,
        }
    }

    fn read_small(&mut self, payload: &[u8], at: &mut usize, need: usize) -> bool {
        let take = (need - self.small_len).min(payload.len() - *at);
        self.small[self.small_len..self.small_len + take]
            .copy_from_slice(&payload[*at..*at + take]);
        self.small_len += take;
        *at += take;
        if self.small_len == need {
            self.small_len = 0;
            true
        } else {
            false
        }
    }

    /// Feed one BGZF block and its uncompressed payload (length `info.isize`).
    /// Empty blocks (such as the 28-byte BGZF EOF member) are ignored.
    pub fn push_block(&mut self, info: BlockInfo, payload: &[u8]) -> io::Result<()> {
        if info.isize == 0 {
            return Ok(());
        }
        if payload.len() != info.isize as usize {
            return Err(invalid(format!(
                "BGZF block payload length {} != info.isize {}",
                payload.len(),
                info.isize
            )));
        }
        let block_end_vo = (info.coffset + u64::from(info.csize)) << 16;
        self.final_vo = block_end_vo;
        let vo_after = |at: usize| -> u64 {
            if at == payload.len() {
                block_end_vo
            } else {
                (info.coffset << 16) | at as u64
            }
        };

        let mut at = 0usize;
        while at < payload.len() {
            match self.phase {
                StreamPhase::HeaderPrefix => {
                    if !self.read_small(payload, &mut at, 8) {
                        break;
                    }
                    if &self.small[0..4] != BAM_MAGIC {
                        return Err(invalid("not a BAM file"));
                    }
                    let l_text = i32::from_le_bytes(self.small[4..8].try_into().unwrap());
                    let l_text = usize::try_from(l_text)
                        .ok()
                        .filter(|&n| n <= MAX_ALLOC)
                        .ok_or_else(|| invalid(format!("implausible l_text: {l_text}")))?;
                    self.phase = if l_text == 0 {
                        StreamPhase::HeaderNRef
                    } else {
                        StreamPhase::HeaderText { remaining: l_text }
                    };
                }
                StreamPhase::HeaderText { remaining } => {
                    let take = remaining.min(payload.len() - at);
                    at += take;
                    if take == remaining {
                        self.phase = StreamPhase::HeaderNRef;
                    } else {
                        self.phase = StreamPhase::HeaderText {
                            remaining: remaining - take,
                        };
                    }
                }
                StreamPhase::HeaderNRef => {
                    if !self.read_small(payload, &mut at, 4) {
                        break;
                    }
                    let n_ref = i32::from_le_bytes(self.small[0..4].try_into().unwrap());
                    let n_ref = usize::try_from(n_ref)
                        .ok()
                        .filter(|&n| n <= MAX_ALLOC)
                        .ok_or_else(|| invalid(format!("implausible n_ref: {n_ref}")))?;
                    if n_ref == 0 {
                        self.inner = Some(SamtoolsBaiBuilder::new(0, vo_after(at)));
                        self.phase = StreamPhase::RecordLen;
                    } else {
                        self.phase = StreamPhase::HeaderRefLen {
                            n_ref,
                            remaining_refs: n_ref,
                        };
                    }
                }
                StreamPhase::HeaderRefLen {
                    n_ref,
                    remaining_refs,
                } => {
                    if !self.read_small(payload, &mut at, 4) {
                        break;
                    }
                    let l_name = i32::from_le_bytes(self.small[0..4].try_into().unwrap());
                    let l_name = usize::try_from(l_name)
                        .ok()
                        .filter(|&n| n <= MAX_ALLOC)
                        .ok_or_else(|| invalid(format!("implausible l_name: {l_name}")))?;
                    self.phase = StreamPhase::HeaderRefSkip {
                        n_ref,
                        remaining_refs,
                        remaining_bytes: l_name + 4,
                    };
                }
                StreamPhase::HeaderRefSkip {
                    n_ref,
                    remaining_refs,
                    remaining_bytes,
                } => {
                    let take = remaining_bytes.min(payload.len() - at);
                    at += take;
                    if take == remaining_bytes {
                        let left = remaining_refs - 1;
                        if left == 0 {
                            self.inner = Some(SamtoolsBaiBuilder::new(n_ref, vo_after(at)));
                            self.phase = StreamPhase::RecordLen;
                        } else {
                            self.phase = StreamPhase::HeaderRefLen {
                                n_ref,
                                remaining_refs: left,
                            };
                        }
                    } else {
                        self.phase = StreamPhase::HeaderRefSkip {
                            n_ref,
                            remaining_refs,
                            remaining_bytes: remaining_bytes - take,
                        };
                    }
                }
                StreamPhase::RecordLen => {
                    // Fast path: whole length prefix and record body lie inside this block.
                    if self.small_len == 0 && payload.len() - at >= 4 {
                        let block_size =
                            i32::from_le_bytes(payload[at..at + 4].try_into().unwrap());
                        let block_size = usize::try_from(block_size)
                            .ok()
                            .filter(|&n| (32..=MAX_ALLOC).contains(&n))
                            .ok_or_else(|| invalid(format!("bad BAM block_size {block_size}")))?;
                        if payload.len() - at >= 4 + block_size {
                            let rec = &payload[at + 4..at + 4 + block_size];
                            at += 4 + block_size;
                            self.inner
                                .as_mut()
                                .expect("header parsed")
                                .push_record(rec, vo_after(at))?;
                            continue;
                        }
                        at += 4;
                        self.rec_buf.clear();
                        let take = payload.len() - at;
                        self.rec_buf.extend_from_slice(&payload[at..]);
                        self.phase = StreamPhase::RecordBody {
                            remaining: block_size - take,
                        };
                        break;
                    }
                    if !self.read_small(payload, &mut at, 4) {
                        break;
                    }
                    let block_size = i32::from_le_bytes(self.small[0..4].try_into().unwrap());
                    let block_size = usize::try_from(block_size)
                        .ok()
                        .filter(|&n| (32..=MAX_ALLOC).contains(&n))
                        .ok_or_else(|| invalid(format!("bad BAM block_size {block_size}")))?;
                    self.rec_buf.clear();
                    self.phase = StreamPhase::RecordBody {
                        remaining: block_size,
                    };
                }
                StreamPhase::RecordBody { remaining } => {
                    let take = remaining.min(payload.len() - at);
                    self.rec_buf.extend_from_slice(&payload[at..at + take]);
                    at += take;
                    if take == remaining {
                        self.inner
                            .as_mut()
                            .expect("header parsed")
                            .push_record(&self.rec_buf, vo_after(at))?;
                        self.phase = StreamPhase::RecordLen;
                    } else {
                        self.phase = StreamPhase::RecordBody {
                            remaining: remaining - take,
                        };
                    }
                }
            }
        }
        Ok(())
    }

    /// Finalize and write the complete `BAI\x01` payload to `w`.
    pub fn write_finish<W: Write>(self, w: &mut W) -> io::Result<()> {
        if !matches!(self.phase, StreamPhase::RecordLen) || self.small_len != 0 {
            return Err(invalid("truncated BAM stream"));
        }
        let inner = self.inner.ok_or_else(|| invalid("empty BAM"))?;
        inner.write_finish(self.final_vo, w)
    }

    /// Finalize and return the complete `BAI\x01` bytes.
    pub fn finish(self) -> io::Result<Vec<u8>> {
        let mut out = Vec::new();
        self.write_finish(&mut out)?;
        Ok(out)
    }
}

// ---------------------------------------------------------------------------
// File / reader helpers for gating and offline indexing

/// Build a `samtools 1.24`-exact `.bai` from any BGZF BAM reader.
pub fn build_from_reader<R: Read>(mut reader: R) -> io::Result<Vec<u8>> {
    let mut builder = StreamBaiBuilder::new();
    let mut raw = Vec::new();
    let mut payload = Vec::new();
    let mut coffset = 0u64;
    while read_raw_block(&mut reader, &mut raw, coffset).map_err(bgzf_err)? {
        payload.clear();
        let info = decode_block(&raw, coffset, &mut payload).map_err(bgzf_err)?;
        coffset += u64::from(info.csize);
        builder.push_block(info, &payload)?;
    }
    builder.finish()
}

/// Build a `samtools 1.24`-exact `.bai` from a BAM file on disk using the
/// default BGZF decode thread count.
pub fn build_from_bam(bam: &Path) -> io::Result<Vec<u8>> {
    build_from_bam_threads(bam, default_index_threads())
}

/// Build a `samtools 1.24`-exact `.bai` from a BAM file on disk with an
/// explicit BGZF decode thread count (`0` selects default; `1` runs serially).
pub fn build_from_bam_threads(bam: &Path, threads: usize) -> io::Result<Vec<u8>> {
    let threads = if threads == 0 {
        default_index_threads()
    } else {
        threads.min(MAX_INDEX_THREADS)
    };
    let mut file = BufReader::with_capacity(1 << 20, File::open(bam)?);
    if threads <= 1 {
        return build_from_reader(file);
    }
    let mut pool = DecodePool::new(threads);
    let mut builder = StreamBaiBuilder::new();
    let mut coffset = 0u64;
    while let Some((info, payload)) = pool.next(&mut file, &mut coffset)? {
        builder.push_block(info, &payload)?;
    }
    builder.finish()
}

/// Build a `samtools 1.24`-exact `.bai` from `bam` and write it to `out`.
pub fn write_from_bam(bam: &Path, out: &Path) -> io::Result<()> {
    std::fs::write(out, build_from_bam(bam)?)
}

/// Build a `samtools 1.24`-exact `.bai` from `bam` with `threads` decode
/// threads and write it to `out`.
pub fn write_from_bam_threads(bam: &Path, out: &Path, threads: usize) -> io::Result<()> {
    std::fs::write(out, build_from_bam_threads(bam, threads)?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam::{ArrayValue, BinRule, Header, IntType, Record, Reference, Value};
    use crate::bgzf::{BgzfWriter, Profile, Stored};

    type ParsedBin = (u32, Vec<(u64, u64)>);

    #[derive(Debug, PartialEq, Eq)]
    struct ParsedContig {
        bins: Vec<ParsedBin>,
        linear: Vec<u64>,
    }

    #[derive(Debug, PartialEq, Eq)]
    struct ParsedBai {
        contigs: Vec<ParsedContig>,
        n_no_coor: u64,
    }

    fn parse_bai(bytes: &[u8]) -> ParsedBai {
        assert_eq!(&bytes[0..4], BAI_MAGIC);
        let mut at = 4usize;
        let read_i32 = |at: &mut usize| -> i32 {
            let v = i32::from_le_bytes(bytes[*at..*at + 4].try_into().unwrap());
            *at += 4;
            v
        };
        let read_u32 = |at: &mut usize| -> u32 {
            let v = u32::from_le_bytes(bytes[*at..*at + 4].try_into().unwrap());
            *at += 4;
            v
        };
        let read_u64 = |at: &mut usize| -> u64 {
            let v = u64::from_le_bytes(bytes[*at..*at + 8].try_into().unwrap());
            *at += 8;
            v
        };
        let n_ref = read_i32(&mut at) as usize;
        let mut contigs = Vec::with_capacity(n_ref);
        for _ in 0..n_ref {
            let n_bin = read_i32(&mut at) as usize;
            let mut bins = Vec::with_capacity(n_bin);
            for _ in 0..n_bin {
                let bin = read_u32(&mut at);
                let n_chunk = read_i32(&mut at) as usize;
                let mut chunks = Vec::with_capacity(n_chunk);
                for _ in 0..n_chunk {
                    chunks.push((read_u64(&mut at), read_u64(&mut at)));
                }
                bins.push((bin, chunks));
            }
            let n_intv = read_i32(&mut at) as usize;
            let mut linear = Vec::with_capacity(n_intv);
            for _ in 0..n_intv {
                linear.push(read_u64(&mut at));
            }
            contigs.push(ParsedContig { bins, linear });
        }
        let n_no_coor = read_u64(&mut at);
        assert_eq!(at, bytes.len(), "trailing bytes in BAI");
        ParsedBai { contigs, n_no_coor }
    }

    fn make_record(ref_id: i32, pos: i32, rlen: u32, flag: u16) -> Record {
        let mapped = flag & BAM_FUNMAP == 0;
        let qlen = if mapped && rlen > 0 { rlen as usize } else { 4 };
        Record {
            ref_id,
            pos,
            mapq: if mapped { 60 } else { 0 },
            flag,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"read".to_vec(),
            cigar: if mapped && rlen > 0 {
                vec![rlen << 4]
            } else {
                vec![]
            },
            seq: vec![b'A'; qlen],
            qual: vec![30; qlen],
            tags: vec![],
        }
    }

    #[test]
    fn reg2bin_matches_htslib() {
        assert_eq!(reg2bin(0, 1), 4681);
        assert_eq!(reg2bin(0, 16384), 4681);
        assert_eq!(reg2bin(0, 16385), 585);
        assert_eq!(reg2bin(16384, 16385), 4682);
        assert_eq!(reg2bin(0, 1 << 29), 0);
        assert_eq!(reg2bin((1 << 29) - 1, 1 << 29), 37448);
        assert_eq!(N_BINS, 37449);
        assert_eq!(META_BIN, 37450);
    }

    #[test]
    fn khash_order_matches_golden_chrm_sequence() {
        // Reproduces chrM's exact bin sequence observed on NA12716_20M golden:
        // [4681, 585, 4682, 37450].
        // Span >= 0x10000 prevents compress_binning from merging 4681/4682 into 585.
        let mut b = SamtoolsBaiBuilder::new(1, 0x0000_0100);
        let far = 0x20000u64 << 16;
        b.push(0, 100, 200, far, true).unwrap(); // bin 4681, span = 0x20000
        b.push(0, 16000, 17000, far * 2, true).unwrap(); // bin 585, span = 0x20000
        b.push(0, 16500, 16600, far * 3, true).unwrap(); // bin 4682, span = 0x20000
        let bai = parse_bai(&b.finish(far * 3).unwrap());
        let bin_ids: Vec<u32> = bai.contigs[0].bins.iter().map(|(id, _)| *id).collect();
        assert_eq!(bin_ids, vec![4681, 585, 4682, META_BIN]);
        assert_eq!(
            bai.contigs[0].bins[3].1,
            vec![(0x0000_0100, far * 3), (3, 0)]
        );
    }

    #[test]
    fn compress_binning_merges_small_child_only_into_existing_parent() {
        // Parent 585 exists, child 4681 has span < 0x10000 -> merged into 585.
        // Parent 586 does NOT exist, child 4689 (parent (4689-1)>>3 = 586) has
        // span < 0x10000 -> kept as 4689.
        let mut b = SamtoolsBaiBuilder::new(1, 100);
        // bin 4681: [100, 200), coffset diff = 0 < 0x10000
        b.push(0, 100, 200, (10u64 << 16) | 50, true).unwrap();
        // bin 585: [16000, 17000) -> parent of 4681 exists!
        b.push(0, 16000, 17000, (20u64 << 16) | 10, true).unwrap();
        // bin 4689: window 8 -> pos = 8 * 16384 = 131072, parent = 586 (absent!)
        b.push(0, 131072, 131172, (30u64 << 16) | 40, true).unwrap();
        let final_vo = 40u64 << 16;
        let bai = parse_bai(&b.finish(final_vo).unwrap());
        let bins = &bai.contigs[0].bins;
        let ids: Vec<u32> = bins.iter().map(|(id, _)| *id).collect();
        assert!(!ids.contains(&4681), "4681 must merge into existing 585");
        assert!(ids.contains(&585), "585 must remain");
        assert!(ids.contains(&4689), "4689 must remain (parent 586 absent)");

        // 585 received 4681's chunk (100, (10<<16)|50) plus its own
        // ((10<<16)|50, (20<<16)|10); same BGZF block 10 coalesces them into
        // a single chunk (100, (20<<16)|10)!
        let c585 = &bins.iter().find(|(id, _)| *id == 585).unwrap().1;
        assert_eq!(c585, &vec![(100, (20u64 << 16) | 10)]);
    }

    #[test]
    fn coalescing_merges_same_block_only_not_adjacent_blocks() {
        // Two chunks in bin 4681 separated by an intervening record in bin 585:
        // chunk 1 ends at block 5, chunk 2 starts at block 6 -> NOT coalesced
        // (unlike htsjdk which coalesces a + 1 == b).
        let mut b = SamtoolsBaiBuilder::new(1, 100);
        // First 4681 record: [100, (5<<16)|10)
        b.push(0, 10, 20, (5u64 << 16) | 10, true).unwrap();
        // Intervening 585 record; 4681 has total span >= 0x10000 so it won't merge.
        b.push(0, 20, 20000, 6u64 << 16, true).unwrap(); // bin 585
        // Second 4681 record starts at block 6 (adjacent to block 5, not same!)
        b.push(0, 25, 35, (6u64 << 16) | 80, true).unwrap(); // bin 4681
        // Another 585 record at block 6 (same block as previous 4681 end)
        b.push(0, 30, 20000, (6u64 << 16) | 120, true).unwrap(); // bin 585
        // Third 4681 record starts in same block 6 and ends far away (>= 0x10000)
        b.push(0, 35, 45, 0x20000u64 << 16, true).unwrap(); // bin 4681
        let final_vo = 0x20000u64 << 16;
        let bai = parse_bai(&b.finish(final_vo).unwrap());
        let c4681 = &bai.contigs[0]
            .bins
            .iter()
            .find(|(id, _)| *id == 4681)
            .unwrap()
            .1;
        // Chunk 1 ended at block 5, chunk 2 started at block 6 -> NOT merged!
        // Chunk 2 ended at block 6, chunk 3 started at block 6 -> MERGED!
        assert_eq!(
            c4681,
            &vec![(100, (5u64 << 16) | 10), (6u64 << 16, final_vo)]
        );
    }

    #[test]
    fn linear_index_uses_backward_fill_and_spans_spliced_intervals() {
        let mut b = SamtoolsBaiBuilder::new(1, 500);
        // First read starts in window 2 (pos = 2 * 16384 + 10 = 32778):
        // windows 0 and 1 are empty before first read -> backward filled with 500.
        b.push(0, 32778, 32800, 700, true).unwrap();
        // Second read starts in window 4 (pos = 65536) and splices into window 6
        // (end = 6 * 16384 + 50 = 98354):
        // window 3 is an interior gap -> backward filled with 700;
        // windows 4, 5, 6 all receive 700.
        b.push(0, 65536, 98354, 1000, true).unwrap();
        let bai = parse_bai(&b.finish(1000).unwrap());
        assert_eq!(
            bai.contigs[0].linear,
            vec![500, 500, 500, 700, 700, 700, 700]
        );
    }

    #[test]
    fn meta_bin_counts_mapped_unmapped_and_trailing_no_coor() {
        let mut b = SamtoolsBaiBuilder::new(3, 64);
        // Contig 0: 2 mapped + 1 placed unmapped
        b.push(0, 10, 20, 128, true).unwrap();
        b.push(0, 15, 25, 192, true).unwrap();
        b.push(0, 15, 16, 256, false).unwrap();
        // Contig 1: empty
        // Contig 2: 1 mapped
        b.push(2, 100, 150, 320, true).unwrap();
        // Unplaced reads (tid == -1): contig 2 must end at 320, not 512!
        b.push(-1, -1, 0, 400, false).unwrap();
        b.push(-1, -1, 0, 512, false).unwrap();

        let bai = parse_bai(&b.finish(512).unwrap());
        assert_eq!(bai.n_no_coor, 2);

        // Contig 0 meta: (64, 256) and (2 mapped, 1 unmapped)
        let m0 = &bai.contigs[0]
            .bins
            .iter()
            .find(|(id, _)| *id == META_BIN)
            .unwrap()
            .1;
        assert_eq!(m0, &vec![(64, 256), (2, 1)]);

        // Contig 1 empty
        assert!(bai.contigs[1].bins.is_empty());
        assert!(bai.contigs[1].linear.is_empty());

        // Contig 2 meta: (256, 320) and (1 mapped, 0 unmapped)
        let m2 = &bai.contigs[2]
            .bins
            .iter()
            .find(|(id, _)| *id == META_BIN)
            .unwrap()
            .1;
        assert_eq!(m2, &vec![(256, 320), (1, 0)]);
    }

    #[test]
    fn streaming_builder_matches_build_from_bam_across_block_seams() {
        let header = Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:200000\n@SQ\tSN:chr2\tLN:50000\n"
                .to_vec(),
            refs: vec![
                Reference {
                    name: b"chr1".to_vec(),
                    len: 200_000,
                },
                Reference {
                    name: b"chr2".to_vec(),
                    len: 50_000,
                },
            ],
        };
        let mut records = Vec::new();
        for pos in [10, 500, 16300, 16400, 33000, 70000] {
            records.push(make_record(0, pos, 200, 0));
        }
        // Placed unmapped mate on chr1
        records.push(make_record(0, 70000, 0, BAM_FUNMAP | 0x1));
        // Spliced record via CG:B:I long CIGAR on chr2 spanning window 0..2
        let mut cg_rec = make_record(1, 100, 0, 0);
        cg_rec.cigar = vec![(4u32 << 4) | 4, (40000u32 << 4) | 3];
        cg_rec.tags.push((
            *b"CG",
            Value::Array(ArrayValue::Int(
                IntType::U32,
                vec![i64::from(4u32 << 4), i64::from((40000u32 << 4) | 3)],
            )),
        ));
        records.push(cg_rec);
        // Unplaced read
        records.push(make_record(-1, -1, 0, BAM_FUNMAP));

        // Tiny BGZF block size forces header and records to split across many
        // block seams (including mid-prefix and mid-body seams).
        let profile = Profile { block_payload: 53 };
        let mut writer = BgzfWriter::new(Vec::new(), Stored, profile);
        header.write(&mut writer).unwrap();
        let mut direct = SamtoolsBaiBuilder::new(header.refs.len(), writer.virtual_offset());
        let mut raw = Vec::new();
        for rec in &records {
            raw.clear();
            rec.encode(BinRule::Sam, &mut raw).unwrap();
            crate::bam::write_raw_record(&mut writer, &raw).unwrap();
            direct.push_record(&raw, writer.virtual_offset()).unwrap();
        }
        let (bam_bytes, eof_coffset) = writer.finish_with_eof_offset().unwrap();
        let direct_bai = direct.finish(eof_coffset << 16).unwrap();

        let reader_bai = build_from_reader(&bam_bytes[..]).unwrap();
        assert_eq!(direct_bai, reader_bai);

        // Verify EOF virtual offset when there are no unplaced records too.
        let mut writer2 = BgzfWriter::new(Vec::new(), Stored, profile);
        header.write(&mut writer2).unwrap();
        let mut direct2 = SamtoolsBaiBuilder::new(header.refs.len(), writer2.virtual_offset());
        for rec in &records[..records.len() - 1] {
            raw.clear();
            rec.encode(BinRule::Sam, &mut raw).unwrap();
            crate::bam::write_raw_record(&mut writer2, &raw).unwrap();
            direct2.push_record(&raw, writer2.virtual_offset()).unwrap();
        }
        let (bam_bytes2, eof_coffset2) = writer2.finish_with_eof_offset().unwrap();
        let direct_bai2 = direct2.finish(eof_coffset2 << 16).unwrap();
        let reader_bai2 = build_from_reader(&bam_bytes2[..]).unwrap();
        assert_eq!(direct_bai2, reader_bai2);
        let parsed2 = parse_bai(&reader_bai2);
        let m1 = &parsed2.contigs[1]
            .bins
            .iter()
            .find(|(id, _)| *id == META_BIN)
            .unwrap()
            .1;
        assert_eq!(m1[0].1, eof_coffset2 << 16);
        assert_eq!(eof_coffset2 + 28, bam_bytes2.len() as u64);

        // Parallel build_from_bam_threads matches serial across thread counts.
        let path = std::env::temp_dir().join(format!(
            "bmb-samtools-bai-test-{}.bam",
            std::process::id()
        ));
        std::fs::write(&path, &bam_bytes).unwrap();
        for threads in [1, 2, 4] {
            assert_eq!(
                build_from_bam_threads(&path, threads).unwrap(),
                direct_bai,
                "threads={threads}"
            );
        }
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn matches_samtools_index_byte_for_byte_when_available() {
        let samtools_ok = std::process::Command::new("samtools")
            .arg("--version")
            .output()
            .is_ok_and(|ver| ver.status.success());
        if !fixture::check(samtools_ok, "samtools binary on PATH for BAI oracle check") {
            return;
        }
        // Build a BAM with multiple contigs (including empty middle contig),
        // >0x10000 compressed spans + <0x10000 spans (testing both compress_binning
        // merge and keep), spliced CIGAR N ops, leading/interior linear-index gaps,
        // khash rehashes, placed unmapped reads, and both with/without unplaced tail.
        let header = Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n\
                    @SQ\tSN:chr1\tLN:5000000\n\
                    @SQ\tSN:chrEmpty\tLN:100000\n\
                    @SQ\tSN:chrM\tLN:16569\n"
                .to_vec(),
            refs: vec![
                Reference {
                    name: b"chr1".to_vec(),
                    len: 5_000_000,
                },
                Reference {
                    name: b"chrEmpty".to_vec(),
                    len: 100_000,
                },
                Reference {
                    name: b"chrM".to_vec(),
                    len: 16_569,
                },
            ],
        };
        let dir = std::env::temp_dir().join(format!(
            "bmb-samtools-bai-cmp-{}",
            std::process::id()
        ));
        std::fs::create_dir_all(&dir).unwrap();

        for (label, with_unplaced) in [("no_unplaced", false), ("with_unplaced", true)] {
            let bam_path = dir.join(format!("{label}.bam"));
            let ref_bai_path = dir.join(format!("{label}.bam.bai"));
            let mut writer = BgzfWriter::new(
                Vec::new(),
                crate::deflate::FastDeflater::new(),
                Profile::HTSJDK,
            );
            header.write(&mut writer).unwrap();
            let mut direct = SamtoolsBaiBuilder::new(header.refs.len(), writer.virtual_offset());
            let mut raw = Vec::new();
            let mut emit = |rec: &Record| {
                raw.clear();
                rec.encode(BinRule::Sam, &mut raw).unwrap();
                crate::bam::write_raw_record(&mut writer, &raw).unwrap();
                direct.push_record(&raw, writer.virtual_offset()).unwrap();
            };

            // chr1: leading empty windows 0..1, then reads across many bins
            // and >0x10000 compressed bytes so some leaf bins stay unmerged
            // while small ones merge into existing parents.
            for i in 0..900i32 {
                let pos = 40_000 + i * 200;
                let mut r = make_record(0, pos, 150, 0);
                r.read_name = format!("r_{i:04}").into_bytes();
                r.seq = vec![b"ACGT"[(i as usize) & 3]; 150];
                r.qual = (0..150u8).map(|k| ((k as i32 + i) % 40) as u8).collect();
                emit(&r);
                // Periodic spliced read landing in higher parent bins (585..73..9)
                if i % 90 == 0 {
                    let mut sp = make_record(0, pos, 0, 0);
                    sp.read_name = format!("sp_{i:04}").into_bytes();
                    sp.cigar = vec![(50 << 4), (40_000 << 4) | 3, (50 << 4)];
                    sp.seq = vec![b'A'; 100];
                    sp.qual = vec![30; 100];
                    emit(&sp);
                }
            }
            // Placed unmapped read on chr1
            emit(&make_record(0, 250_000, 0, BAM_FUNMAP | 0x1));
            // Farther read after an interior linear-index gap
            emit(&make_record(0, 400_000, 100, 0));

            // chrM: exact [4681, 585, 4682] + meta
            emit(&make_record(2, 100, 100, 0));
            emit(&make_record(2, 16_300, 200, 0));
            emit(&make_record(2, 16_450, 50, 0));

            if with_unplaced {
                emit(&make_record(-1, -1, 0, BAM_FUNMAP));
                emit(&make_record(-1, -1, 0, BAM_FUNMAP | 0x1));
            }

            let (bam_bytes, eof_coffset) = writer.finish_with_eof_offset().unwrap();
            let direct_bai = direct.finish(eof_coffset << 16).unwrap();
            std::fs::write(&bam_path, &bam_bytes).unwrap();

            let output = std::process::Command::new("samtools")
                .args(["index", bam_path.to_str().unwrap()])
                .output()
                .unwrap();
            if !output.status.success() {
                let stderr = String::from_utf8_lossy(&output.stderr);
                if stderr.contains("No such file or directory") {
                    let _ = std::fs::remove_dir_all(&dir);
                    if !fixture::check(
                        false,
                        format!(
                            "samtools access to temp path {}: {}",
                            bam_path.display(),
                            stderr.trim()
                        ),
                    ) {
                        return;
                    }
                }
                panic!("samtools index failed for {label}: {stderr}");
            }
            let golden_bai = std::fs::read(&ref_bai_path).unwrap();
            let built_bai = build_from_bam(&bam_path).unwrap();

            assert_eq!(
                direct_bai, golden_bai,
                "streaming SamtoolsBaiBuilder differed from samtools index on {label}"
            );
            assert_eq!(
                built_bai, golden_bai,
                "build_from_bam differed from samtools index on {label}"
            );
        }

        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// One mapped read at chr1:101 with the inline placeholder `4S2N` and the
    /// given aux bytes. The placeholder's reference length (2) deliberately
    /// disagrees with [`CG_REAL`], so the index shows which CIGAR was used.
    fn cg_bam(aux: &[u8]) -> Vec<u8> {
        let header = Header {
            text: b"@SQ\tSN:chr1\tLN:1000000\n".to_vec(),
            refs: vec![Reference {
                name: b"chr1".to_vec(),
                len: 1_000_000,
            }],
        };
        let mut rec = make_record(0, 100, 0, 0);
        rec.cigar = vec![(4 << 4) | 4, (2 << 4) | 3];
        let mut raw = Vec::new();
        rec.encode(BinRule::Sam, &mut raw).unwrap();
        raw.extend_from_slice(aux);
        // Small blocks, so the threaded path has several to put back in order.
        let mut writer = BgzfWriter::new(Vec::new(), Stored, Profile { block_payload: 53 });
        header.write(&mut writer).unwrap();
        crate::bam::write_raw_record(&mut writer, &raw).unwrap();
        writer.finish_with_eof_offset().unwrap().0
    }

    /// `1M40000N3M`: covers chr1:40102, two linear-index windows after the start.
    const CG_REAL: [u32; 3] = [1 << 4, (40_000 << 4) | 3, 3 << 4];

    fn cg_tag(subtype: u8, ops: &[u32]) -> Vec<u8> {
        let mut tag = vec![b'C', b'G', b'B', subtype];
        tag.extend_from_slice(&(ops.len() as u32).to_le_bytes());
        tag.extend(ops.iter().flat_map(|op| op.to_le_bytes()));
        tag
    }

    /// Well-formed aux data and whether htslib 1.24 `bam_tag2cigar` replaces
    /// the two inline operations with the `CG` array.
    fn cg_cases() -> Vec<(&'static str, Vec<u8>, bool)> {
        let long = &CG_REAL[..];
        let equal = &[4 << 4, (40_000 << 4) | 3][..];
        let short = &[(40_000 << 4) | 3][..];
        vec![
            ("unsigned", cg_tag(b'I', long), true),
            ("signed", cg_tag(b'i', long), true),
            ("unsigned, as many operations as inline", cg_tag(b'I', equal), true),
            ("signed, as many operations as inline", cg_tag(b'i', equal), true),
            ("signed, after another tag", [b"XXZab\0", &cg_tag(b'i', long)[..]].concat(), true),
            ("unsigned, fewer operations than inline", cg_tag(b'I', short), false),
            ("signed, fewer operations than inline", cg_tag(b'i', short), false),
            ("unsigned, empty", cg_tag(b'I', &[]), false),
            ("signed, empty", cg_tag(b'i', &[]), false),
            ("float array", cg_tag(b'f', long), false),
            ("string", b"CGZabc\0".to_vec(), false),
            ("string before an array", [b"CGZabc\0", &cg_tag(b'i', long)[..]].concat(), false),
            ("no CG", b"XXC\x01".to_vec(), false),
        ]
    }

    /// Write `bam` to a file of its own and index it on 1, 2 and 4 threads.
    /// The results, or their errors, must agree.
    fn index_on_each_thread_path(dir: &Path, bam: &[u8]) -> io::Result<Vec<u8>> {
        std::fs::create_dir_all(dir).unwrap();
        let path = dir.join("cg.bam");
        std::fs::write(&path, bam).unwrap();
        let serial = build_from_bam_threads(&path, 1);
        for threads in [2, 4] {
            let threaded = build_from_bam_threads(&path, threads);
            assert_eq!(threaded.as_ref().ok(), serial.as_ref().ok(), "threads={threads}");
        }
        serial
    }

    /// Linear-index windows covered: 3 for the `CG` array, 1 for the placeholder.
    fn windows(bai: &[u8]) -> usize {
        parse_bai(bai).contigs[0].linear.len()
    }

    #[test]
    fn cg_tag_replaces_the_placeholder_as_in_htslib() {
        let dir = std::env::temp_dir().join(format!("bmb-bai-cg-{}", std::process::id()));
        let mut wrong = Vec::new();
        for (label, aux, promoted) in cg_cases() {
            let bai = index_on_each_thread_path(&dir, &cg_bam(&aux)).unwrap();
            let (found, expected) = (windows(&bai), if promoted { 3 } else { 1 });
            if found != expected {
                wrong.push(format!("{label}: {found} windows, expected {expected}"));
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
        assert!(wrong.is_empty(), "{wrong:#?}");
    }

    #[test]
    fn malformed_cg_is_never_promoted() {
        // samtools refuses to index these. The indexer may refuse too, but if it
        // does not, it must not use a partly read array.
        let dir = std::env::temp_dir().join(format!("bmb-bai-badcg-{}", std::process::id()));
        for subtype in [b'I', b'i'] {
            let whole = cg_tag(subtype, &CG_REAL);
            let mut huge = whole.clone();
            huge[4..8].copy_from_slice(&u32::MAX.to_le_bytes());
            for (label, aux) in [
                ("count cut short", &whole[..6]),
                ("operations cut short", &whole[..whole.len() - 5]),
                ("count past the record", &huge[..]),
                ("after an unknown type", &[b"XX?\x01", &whole[..]].concat()[..]),
            ] {
                if let Ok(bai) = index_on_each_thread_path(&dir, &cg_bam(aux)) {
                    assert_eq!(windows(&bai), 1, "{label}, subtype {}", subtype as char);
                }
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn cg_index_and_region_query_match_samtools_when_available() {
        let samtools = |args: &[&str]| std::process::Command::new("samtools").args(args).output();
        let present = samtools(&["--version"]).is_ok_and(|out| out.status.success());
        if !fixture::check(present, "samtools binary on PATH for the CG region query") {
            return;
        }
        let dir = std::env::temp_dir().join(format!("bmb-bai-cgquery-{}", std::process::id()));
        let mut wrong = Vec::new();
        for (label, aux, promoted) in cg_cases() {
            let bai = index_on_each_thread_path(&dir, &cg_bam(&aux)).unwrap();
            let file = |name: &str| dir.join(name).to_str().unwrap().to_owned();
            let (bam, ours, theirs) = (file("cg.bam"), file("ours.bai"), file("theirs.bai"));
            std::fs::write(&ours, &bai).unwrap();
            let made = samtools(&["index", "-b", "-o", &theirs, &bam]).unwrap();
            assert!(made.status.success(), "{label}: {}", String::from_utf8_lossy(&made.stderr));
            if std::fs::read(&theirs).unwrap() != bai {
                wrong.push(format!("{label}: BAI bytes differ"));
            }
            for index in [&ours, &theirs] {
                let query = ["view", "-c", "-X", &bam, index, "chr1:40102-40102"];
                let out = samtools(&query).unwrap();
                assert!(out.status.success(), "{label}: {}", String::from_utf8_lossy(&out.stderr));
                let found = String::from_utf8(out.stdout).unwrap();
                if found.trim() != if promoted { "1" } else { "0" } {
                    let index = if *index == ours { "our" } else { "samtools'" };
                    wrong.push(format!("{label}: {} reads found with {index} index", found.trim()));
                }
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
        assert!(wrong.is_empty(), "{wrong:#?}");
    }
}
