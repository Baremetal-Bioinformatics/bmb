//! Combined unscaled coverage (`bedtools 2.31.1 genomecov -ibam -split -bg` + `bedClip`)
//! and UCSC bigWig v4 binary writer/reader (`bedGraphToBigWig v2.10` / Kent bbi v4).
//!
//! Uses `bmb_io::deflate::ZlibDeflater::new(6)` with RFC 1950 zlib header + Adler-32
//! checksum for exact zlib level-6 block compression.

use std::io::{self, BufWriter, Seek, SeekFrom, Write};

use bmb_io::bam::RecordView;
use bmb_io::deflate::ZlibDeflater;
use bmb_io::inflate::inflate;
use rayon::prelude::*;

const BIG_WIG_MAGIC: u32 = 0x888F_FC26;
const BPT_MAGIC: u32 = 0x78CA_8C91;
const CIR_TREE_MAGIC: u32 = 0x2468_ACE0;

const ITEMS_PER_SLOT: usize = 1024;
const BLOCK_SIZE: usize = 256;
const MAX_ZOOM_LEVELS: usize = 10;
const ZOOM_INCREMENT: u32 = 4;

/// A single maximal non-zero bedGraph coverage interval `[start, end)` with integer depth.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BedGraphItem {
    pub start: u32,
    pub end: u32,
    pub value: u32,
}

/// Summary statistics matching the 40-byte bigWig `totalSummary` header.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct BigWigTotalSummary {
    pub bases_covered: u64,
    pub min_val: f64,
    pub max_val: f64,
    pub sum_data: f64,
    pub sum_squares: f64,
}

/// Decoded per-contig coverage interval from a bigWig file (for exact verification).
#[derive(Clone, Debug, PartialEq)]
pub struct DecodedInterval {
    pub chrom: String,
    pub start: u32,
    pub end: u32,
    pub value: f32,
}

/// Streaming coordinate-sorted BAM depth accumulator reproducing
/// `bedtools genomecov -ibam -split -bg | LC_ALL=C sort -k1,1 -k2,2n | bedClip`.
///
/// - Skips ONLY unmapped records (`flag & 0x4 != 0` or `tid < 0`).
/// - Includes secondary (`0x100`), duplicate (`0x400`), supplementary (`0x800`), all MAPQ.
/// - `-split`: increments depth on CIGAR `M` (0), `=` (7), `X` (8); advances reference
///   without incrementing depth on `D` (2) and `N` (3).
pub struct CoverageAccumulator {
    chrom_names: Vec<String>,
    chrom_sizes: Vec<u32>,
    /// Per-`tid` accumulated bedGraph intervals (merged on contig switch).
    per_tid: Vec<Vec<BedGraphItem>>,
    /// Active `tid` whose events are currently buffered in `events`.
    active_tid: Option<usize>,
    /// Packed `(pos << 1) | is_end` events for `active_tid` (`is_end = 0` for `+1`, `1` for `-1`).
    events: Vec<u64>,
}

impl CoverageAccumulator {
    pub fn new(chroms: Vec<(String, u32)>) -> Self {
        let n = chroms.len();
        let (chrom_names, chrom_sizes) = chroms.into_iter().unzip();
        Self {
            chrom_names,
            chrom_sizes,
            per_tid: vec![Vec::new(); n],
            active_tid: None,
            events: Vec::new(),
        }
    }

    /// Consume one raw BAM record in a streaming pass.
    #[inline]
    pub fn push_record(&mut self, rec: RecordView<'_>) {
        if (rec.flag() & 0x4) != 0 {
            return;
        }
        let tid = rec.ref_id();
        if tid < 0 {
            return;
        }
        let tid = tid as usize;
        if tid >= self.chrom_sizes.len() {
            return;
        }
        let pos = rec.pos();
        if pos < 0 {
            return;
        }

        if self.active_tid != Some(tid) {
            self.flush_active();
            self.active_tid = Some(tid);
        }

        let mut ref_pos = pos as u32;
        for c in rec.cigar() {
            let op = c & 0xf;
            let len = c >> 4;
            match op {
                0 | 7 | 8 => {
                    // M, =, X: increment depth on [ref_pos, ref_pos + len)
                    if len > 0 {
                        let start = ref_pos;
                        let end = ref_pos.saturating_add(len);
                        self.events.push((start as u64) << 1);
                        self.events.push(((end as u64) << 1) | 1);
                        ref_pos = end;
                    }
                }
                2 | 3 => {
                    // D, N: advance reference without incrementing depth (-split)
                    ref_pos = ref_pos.saturating_add(len);
                }
                _ => {}
            }
        }
    }

    fn flush_active(&mut self) {
        let Some(tid) = self.active_tid.take() else {
            return;
        };
        if self.events.is_empty() {
            return;
        }
        self.events.sort_unstable();
        let chrom_size = self.chrom_sizes[tid];
        let mut new_items: Vec<BedGraphItem> = Vec::new();

        let mut depth: i64 = 0;
        let mut prev_pos: u32 = 0;
        let mut i = 0;
        let n = self.events.len();
        while i < n {
            let pos = (self.events[i] >> 1) as u32;
            if depth > 0 && pos > prev_pos {
                // bedClip (default, without -truncate): drop intervals with end > chrom_size.
                if pos <= chrom_size {
                    let val = depth as u32;
                    if let Some(last) = new_items.last_mut()
                        && last.end == prev_pos
                        && last.value == val
                    {
                        last.end = pos;
                    } else {
                        new_items.push(BedGraphItem {
                            start: prev_pos,
                            end: pos,
                            value: val,
                        });
                    }
                }
            }
            while i < n && ((self.events[i] >> 1) as u32) == pos {
                if (self.events[i] & 1) == 0 {
                    depth += 1;
                } else {
                    depth -= 1;
                }
                i += 1;
            }
            prev_pos = pos;
        }
        self.events.clear();

        if self.per_tid[tid].is_empty() {
            self.per_tid[tid] = new_items;
        } else {
            // Merge in case records for a contig arrived non-contiguously.
            self.per_tid[tid] = merge_bedgraph_items(&self.per_tid[tid], &new_items, chrom_size);
        }
    }

    /// Finalize and return non-empty contigs sorted in C-locale ASCII byte order by chrom name:
    /// `(chrom_name, chrom_size, items)`.
    pub fn finish(mut self) -> Vec<(String, u32, Vec<BedGraphItem>)> {
        self.flush_active();
        let mut result: Vec<(String, u32, Vec<BedGraphItem>)> = self
            .chrom_names
            .into_iter()
            .zip(self.chrom_sizes)
            .zip(self.per_tid)
            .filter(|((_, _), items)| !items.is_empty())
            .map(|((name, size), items)| (name, size, items))
            .collect();
        result.sort_by(|a, b| a.0.as_bytes().cmp(b.0.as_bytes()));
        result
    }
}

fn merge_bedgraph_items(
    a: &[BedGraphItem],
    b: &[BedGraphItem],
    chrom_size: u32,
) -> Vec<BedGraphItem> {
    let mut ev: Vec<(u32, i64)> = Vec::with_capacity((a.len() + b.len()) * 2);
    for it in a.iter().chain(b.iter()) {
        ev.push((it.start, it.value as i64));
        ev.push((it.end, -(it.value as i64)));
    }
    ev.sort_unstable_by_key(|&(pos, _)| pos);
    let mut out: Vec<BedGraphItem> = Vec::new();
    let mut depth: i64 = 0;
    let mut prev_pos: u32 = 0;
    let mut i = 0;
    while i < ev.len() {
        let pos = ev[i].0;
        if depth > 0 && pos > prev_pos && pos <= chrom_size {
            let val = depth as u32;
            if let Some(last) = out.last_mut()
                && last.end == prev_pos
                && last.value == val
            {
                last.end = pos;
            } else {
                out.push(BedGraphItem {
                    start: prev_pos,
                    end: pos,
                    value: val,
                });
            }
        }
        while i < ev.len() && ev[i].0 == pos {
            depth += ev[i].1;
            i += 1;
        }
        prev_pos = pos;
    }
    out
}

/// Write plain bedGraph text (useful for debugging / comparing against `TIER0.bedGraph`).
pub fn write_bedgraph<W: Write>(
    contigs: &[(String, u32, Vec<BedGraphItem>)],
    out: W,
) -> io::Result<()> {
    let mut w = BufWriter::new(out);
    for (name, _, items) in contigs {
        for it in items {
            writeln!(w, "{name}\t{}\t{}\t{}", it.start, it.end, it.value)?;
        }
    }
    w.flush()
}

/// RFC 1950 Adler-32 checksum.
fn adler32(data: &[u8]) -> u32 {
    const MOD: u32 = 65521;
    let mut s1: u32 = 1;
    let mut s2: u32 = 0;
    for chunk in data.chunks(5552) {
        for &b in chunk {
            s1 += b as u32;
            s2 += s1;
        }
        s1 %= MOD;
        s2 %= MOD;
    }
    (s2 << 16) | s1
}

/// Compress `input` into a classic zlib stream (header `0x78 0x9c`, raw deflate level 6,
/// big-endian Adler-32 trailer), matching `zlib.compress(input, 6)` byte-for-byte.
fn zlib_compress_level6(deflater: &mut ZlibDeflater, input: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.push(0x78);
    out.push(0x9c);
    deflater.compress(input, out);
    let checksum = adler32(input);
    out.extend_from_slice(&checksum.to_be_bytes());
}

/// Blocks compressed before they are written. This bounds the memory they take.
const BLOCKS_AT_ONCE: usize = 4096;

/// Compress the blocks on the current rayon pool and write them in order. `encode` fills a
/// block's bytes and returns its extent. Returns the index entries and the longest block.
fn write_blocks<W: Write + Seek, T: Sync>(
    w: &mut W,
    blocks: &[T],
    encode: impl Fn(&T, &mut Vec<u8>) -> RTreeBounds + Sync,
) -> io::Result<(Vec<RTreeLeaf>, usize)> {
    let mut data_offset = w.stream_position()?;
    let mut leaves = Vec::with_capacity(blocks.len());
    let mut longest = 0;
    for blocks in blocks.chunks(BLOCKS_AT_ONCE) {
        let compressed: Vec<_> = blocks
            .par_iter()
            .map_init(
                || (ZlibDeflater::new(6), Vec::new()),
                |(deflater, raw), block| {
                    raw.clear();
                    let bounds = encode(block, raw);
                    let mut data = Vec::new();
                    zlib_compress_level6(deflater, raw, &mut data);
                    (bounds, data, raw.len())
                },
            )
            .collect();
        for (b, data, raw_len) in compressed {
            w.write_all(&data)?;
            leaves.push(RTreeLeaf {
                start_chrom: b.start_chrom,
                start_base: b.start_base,
                end_chrom: b.end_chrom,
                end_base: b.end_base,
                data_offset,
                data_size: data.len() as u64,
            });
            data_offset += data.len() as u64;
            longest = longest.max(raw_len);
        }
    }
    Ok((leaves, longest))
}

/// Compute `totalSummary` over sorted non-empty contigs.
pub fn compute_total_summary(
    contigs: &[(String, u32, Vec<BedGraphItem>)],
) -> BigWigTotalSummary {
    let mut bases_covered: u64 = 0;
    let mut min_val = f64::INFINITY;
    let mut max_val = f64::NEG_INFINITY;
    let mut sum_data = 0.0f64;
    let mut sum_squares = 0.0f64;
    for (_, _, items) in contigs {
        for it in items {
            let n = (it.end - it.start) as u64;
            let v = it.value as f64;
            // Kent squares the depth, then multiplies by the span in float
            // before widening the contribution to double.
            let n_f32 = n as f32;
            let v_f32 = it.value as f32;
            bases_covered += n;
            if v < min_val {
                min_val = v;
            }
            if v > max_val {
                max_val = v;
            }
            sum_data += (n_f32 * v_f32) as f64;
            sum_squares += (n_f32 * (v_f32 * v_f32)) as f64;
        }
    }
    if bases_covered == 0 {
        min_val = 0.0;
        max_val = 0.0;
    }
    BigWigTotalSummary {
        bases_covered,
        min_val,
        max_val,
        sum_data,
        sum_squares,
    }
}

#[derive(Clone, Copy, Debug)]
struct RTreeLeaf {
    start_chrom: u32,
    start_base: u32,
    end_chrom: u32,
    end_base: u32,
    data_offset: u64,
    data_size: u64,
}

#[derive(Clone, Copy, Debug)]
struct RTreeBounds {
    start_chrom: u32,
    start_base: u32,
    end_chrom: u32,
    end_base: u32,
}

#[derive(Clone, Copy, Debug)]
struct ZoomRecord {
    chrom_id: u32,
    start: u32,
    end: u32,
    valid_count: u32,
    min_val: f32,
    max_val: f32,
    sum_data: f32,
    sum_squares: f32,
}

/// Build zoom level 0 via Kent's greedy data-anchored windowing (`bbiAddRangeToZoom`).
fn build_zoom0(contigs: &[(String, u32, Vec<BedGraphItem>)], reduction: u32) -> Vec<ZoomRecord> {
    let mut out = Vec::new();
    for (cid, (_, chrom_size, items)) in contigs.iter().enumerate() {
        let chrom_id = cid as u32;
        let chrom_size = *chrom_size;
        let mut cur: Option<ZoomRecord> = None;

        for it in items {
            let mut s = it.start;
            let e = it.end;
            let val = it.value as f32;
            while s < e {
                if let Some(ref c) = cur
                    && s >= c.end
                {
                    out.push(*c);
                    cur = None;
                }
                if cur.is_none() {
                    let win_end = s.saturating_add(reduction).min(chrom_size);
                    cur = Some(ZoomRecord {
                        chrom_id,
                        start: s,
                        end: win_end,
                        valid_count: 0,
                        min_val: f32::INFINITY,
                        max_val: f32::NEG_INFINITY,
                        sum_data: 0.0,
                        sum_squares: 0.0,
                    });
                }
                let c = cur.as_mut().unwrap();
                let seg_end = e.min(c.end);
                let n = seg_end - s;
                c.valid_count += n;
                if val < c.min_val {
                    c.min_val = val;
                }
                if val > c.max_val {
                    c.max_val = val;
                }
                let nf = n as f32;
                // The reference's arm64 build (bioconda 482) adds both products with one `fmla`,
                // so neither is rounded on its own.
                c.sum_data = nf.mul_add(val, c.sum_data);
                c.sum_squares = nf.mul_add(val * val, c.sum_squares);
                s = seg_end;
            }
        }
        if let Some(c) = cur {
            out.push(c);
        }
    }
    out
}

/// Greedily merge `prev` zoom level records into windows of width `reduction`.
fn build_zoom_next(prev: &[ZoomRecord], reduction: u32) -> Vec<ZoomRecord> {
    let mut out = Vec::new();
    let mut cur: Option<(ZoomRecord, u32)> = None; // (record, window_limit)

    for &rec in prev {
        if let Some((c, limit)) = cur {
            if rec.chrom_id == c.chrom_id && rec.end <= limit {
                let merged = ZoomRecord {
                    chrom_id: c.chrom_id,
                    start: c.start,
                    end: rec.end,
                    valid_count: c.valid_count + rec.valid_count,
                    min_val: c.min_val.min(rec.min_val),
                    max_val: c.max_val.max(rec.max_val),
                    sum_data: c.sum_data + rec.sum_data,
                    sum_squares: c.sum_squares + rec.sum_squares,
                };
                cur = Some((merged, limit));
                continue;
            }
            out.push(c);
        }
        let limit = rec.start.saturating_add(reduction);
        cur = Some((rec, limit));
    }
    if let Some((c, _)) = cur {
        out.push(c);
    }
    out
}

/// Write Kent `bptFileBulkIndexToOpenFile` chromosome B+ tree bytes (single-leaf or multi-level).
fn write_chrom_bpt<W: Write>(
    w: &mut W,
    base_offset: u64,
    contigs: &[(String, u32, Vec<BedGraphItem>)],
) -> io::Result<()> {
    let n = contigs.len();
    let bs = n.clamp(1, BLOCK_SIZE);
    let key_size = contigs.iter().map(|(c, _, _)| c.len()).max().unwrap_or(1);

    // 32-byte B+ tree header
    let mut header = Vec::with_capacity(32);
    header.extend_from_slice(&BPT_MAGIC.to_le_bytes());
    header.extend_from_slice(&(bs as u32).to_le_bytes());
    header.extend_from_slice(&(key_size as u32).to_le_bytes());
    header.extend_from_slice(&8u32.to_le_bytes());
    header.extend_from_slice(&(n as u64).to_le_bytes());
    header.extend_from_slice(&0u64.to_le_bytes());
    w.write_all(&header)?;

    if n <= bs {
        w.write_all(&[1u8, 0u8])?;
        w.write_all(&(n as u16).to_le_bytes())?;
        let pad = vec![0u8; key_size];
        for (cid, (name, size, _)) in contigs.iter().enumerate() {
            w.write_all(name.as_bytes())?;
            if name.len() < key_size {
                w.write_all(&pad[..key_size - name.len()])?;
            }
            w.write_all(&(cid as u32).to_le_bytes())?;
            w.write_all(&size.to_le_bytes())?;
        }
        return Ok(());
    }

    let mut leaves: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for (ci, chunk) in contigs.chunks(bs).enumerate() {
        let mut first_key = chunk[0].0.as_bytes().to_vec();
        first_key.resize(key_size, 0);
        let mut node = Vec::with_capacity(4 + chunk.len() * (key_size + 8));
        node.push(1u8);
        node.push(0u8);
        node.extend_from_slice(&(chunk.len() as u16).to_le_bytes());
        for (j, (name, size, _)) in chunk.iter().enumerate() {
            let cid = (ci * bs + j) as u32;
            node.extend_from_slice(name.as_bytes());
            node.resize(node.len() + (key_size - name.len()), 0);
            node.extend_from_slice(&cid.to_le_bytes());
            node.extend_from_slice(&size.to_le_bytes());
        }
        leaves.push((first_key, node));
    }

    type BptInternalNode = Vec<(Vec<u8>, usize)>;
    let mut cur_keys: Vec<Vec<u8>> = leaves.iter().map(|(k, _)| k.clone()).collect();
    let mut internal_levels: Vec<Vec<BptInternalNode>> = Vec::new();
    while cur_keys.len() > 1 {
        let mut next_nodes = Vec::new();
        let mut next_keys = Vec::new();
        for (ci, chunk) in cur_keys.chunks(bs).enumerate() {
            let mut entries = Vec::with_capacity(chunk.len());
            for (j, k) in chunk.iter().enumerate() {
                entries.push((k.clone(), ci * bs + j));
            }
            next_keys.push(chunk[0].clone());
            next_nodes.push(entries);
        }
        internal_levels.push(next_nodes);
        cur_keys = next_keys;
    }
    internal_levels.reverse();

    // Compute exact absolute offset of every node at every level (root -> ... -> leaves).
    let mut level_offsets: Vec<Vec<u64>> = Vec::with_capacity(internal_levels.len() + 1);
    let mut cursor = base_offset + 32;
    for lvl in &internal_levels {
        let mut offs = Vec::with_capacity(lvl.len());
        for node in lvl {
            offs.push(cursor);
            cursor += (4 + node.len() * (key_size + 8)) as u64;
        }
        level_offsets.push(offs);
    }
    let mut leaf_offs = Vec::with_capacity(leaves.len());
    for (_, bytes) in &leaves {
        leaf_offs.push(cursor);
        cursor += bytes.len() as u64;
    }
    level_offsets.push(leaf_offs);

    for (l_idx, lvl) in internal_levels.iter().enumerate() {
        let child_offs = &level_offsets[l_idx + 1];
        for node in lvl {
            w.write_all(&[0u8, 0u8])?;
            w.write_all(&(node.len() as u16).to_le_bytes())?;
            for (key, child_idx) in node {
                w.write_all(key)?;
                w.write_all(&child_offs[*child_idx].to_le_bytes())?;
            }
        }
    }
    for (_, bytes) in &leaves {
        w.write_all(bytes)?;
    }
    Ok(())
}

/// Write a Kent `cirTree` R-tree (matching `cirTreeFileBulkIndexToOpenFile` padding).
fn write_cir_tree<W: Write>(
    w: &mut W,
    base_offset: u64,
    leaves: &[RTreeLeaf],
    item_count: u64,
    items_per_slot: u32,
) -> io::Result<()> {
    let (start_chrom, start_base, end_chrom, end_base) = if let (Some(first), Some(last)) =
        (leaves.first(), leaves.last())
    {
        (
            first.start_chrom,
            first.start_base,
            last.end_chrom,
            last.end_base,
        )
    } else {
        (0, 0, 0, 0)
    };

    // 48-byte R-tree header
    w.write_all(&CIR_TREE_MAGIC.to_le_bytes())?;
    w.write_all(&(BLOCK_SIZE as u32).to_le_bytes())?;
    w.write_all(&item_count.to_le_bytes())?;
    w.write_all(&start_chrom.to_le_bytes())?;
    w.write_all(&start_base.to_le_bytes())?;
    w.write_all(&end_chrom.to_le_bytes())?;
    w.write_all(&end_base.to_le_bytes())?;
    w.write_all(&base_offset.to_le_bytes())?; // endFileOffset
    w.write_all(&items_per_slot.to_le_bytes())?;
    w.write_all(&0u32.to_le_bytes())?; // reserved

    // Group leaves into leaf nodes of up to BLOCK_SIZE entries.
    let mut leaf_nodes: Vec<(RTreeBounds, &[RTreeLeaf])> = Vec::new();
    for chunk in leaves.chunks(BLOCK_SIZE) {
        let f = chunk.first().unwrap();
        let l = chunk.last().unwrap();
        leaf_nodes.push((
            RTreeBounds {
                start_chrom: f.start_chrom,
                start_base: f.start_base,
                end_chrom: l.end_chrom,
                end_base: l.end_base,
            },
            chunk,
        ));
    }
    if leaf_nodes.is_empty() {
        // Empty leaf node
        w.write_all(&[1u8, 0u8, 0u8, 0u8])?;
        let pad = vec![0u8; BLOCK_SIZE * 24];
        w.write_all(&pad)?;
        return Ok(());
    }

    // Build internal levels bottom-up if more than 1 leaf node.
    type RTreeInternalNode = (RTreeBounds, Vec<(RTreeBounds, usize)>);
    let mut cur_bounds: Vec<RTreeBounds> = leaf_nodes.iter().map(|(b, _)| *b).collect();
    let mut internal_levels: Vec<Vec<RTreeInternalNode>> = Vec::new();
    while cur_bounds.len() > 1 {
        let mut next_nodes = Vec::new();
        let mut next_bounds = Vec::new();
        for (ci, chunk) in cur_bounds.chunks(BLOCK_SIZE).enumerate() {
            let f = chunk.first().unwrap();
            let l = chunk.last().unwrap();
            let b = RTreeBounds {
                start_chrom: f.start_chrom,
                start_base: f.start_base,
                end_chrom: l.end_chrom,
                end_base: l.end_base,
            };
            let entries: Vec<(RTreeBounds, usize)> = chunk
                .iter()
                .enumerate()
                .map(|(j, &cb)| (cb, ci * BLOCK_SIZE + j))
                .collect();
            next_bounds.push(b);
            next_nodes.push((b, entries));
        }
        internal_levels.push(next_nodes);
        cur_bounds = next_bounds;
    }
    internal_levels.reverse(); // top-down

    // Compute exact offsets of every node (Kent pads every node to `BLOCK_SIZE` slots using
    // 24 bytes per unused slot).
    let mut level_offsets: Vec<Vec<u64>> = Vec::with_capacity(internal_levels.len() + 1);
    let mut cursor = base_offset + 48;
    for lvl in &internal_levels {
        let mut offs = Vec::with_capacity(lvl.len());
        for _ in lvl {
            offs.push(cursor);
            cursor += (4 + BLOCK_SIZE * 24) as u64;
        }
        level_offsets.push(offs);
    }
    let mut leaf_offs = Vec::with_capacity(leaf_nodes.len());
    for (_, chunk) in &leaf_nodes {
        leaf_offs.push(cursor);
        let used = chunk.len();
        cursor += (4 + used * 32 + (BLOCK_SIZE - used) * 24) as u64;
    }
    level_offsets.push(leaf_offs);

    let zero_pad = vec![0u8; BLOCK_SIZE * 24];

    // Write internal levels top-down.
    for (l_idx, lvl) in internal_levels.iter().enumerate() {
        let child_offs = &level_offsets[l_idx + 1];
        for (_, entries) in lvl {
            w.write_all(&[0u8, 0u8])?;
            w.write_all(&(entries.len() as u16).to_le_bytes())?;
            for &(b, c_idx) in entries {
                w.write_all(&b.start_chrom.to_le_bytes())?;
                w.write_all(&b.start_base.to_le_bytes())?;
                w.write_all(&b.end_chrom.to_le_bytes())?;
                w.write_all(&b.end_base.to_le_bytes())?;
                w.write_all(&child_offs[c_idx].to_le_bytes())?;
            }
            let unused = BLOCK_SIZE - entries.len();
            if unused > 0 {
                w.write_all(&zero_pad[..unused * 24])?;
            }
        }
    }

    // Write leaf nodes.
    for (_, chunk) in &leaf_nodes {
        w.write_all(&[1u8, 0u8])?;
        w.write_all(&(chunk.len() as u16).to_le_bytes())?;
        for lf in *chunk {
            w.write_all(&lf.start_chrom.to_le_bytes())?;
            w.write_all(&lf.start_base.to_le_bytes())?;
            w.write_all(&lf.end_chrom.to_le_bytes())?;
            w.write_all(&lf.end_base.to_le_bytes())?;
            w.write_all(&lf.data_offset.to_le_bytes())?;
            w.write_all(&lf.data_size.to_le_bytes())?;
        }
        let unused = BLOCK_SIZE - chunk.len();
        if unused > 0 {
            w.write_all(&zero_pad[..unused * 24])?;
        }
    }

    Ok(())
}

/// Count exact number of zoom records that `build_zoom0(contigs, reduction)` produces,
/// matching Kent `bedGraphToBigWig.c::writeSections` (`resSizes[resTry]`).
fn count_zoom_records(contigs: &[(String, u32, Vec<BedGraphItem>)], reduction: u32) -> u64 {
    contigs.par_iter().map(|(_, chrom_size, items)| {
        let mut count: u64 = 0;
        let mut have_end = false;
        let mut end_pos: u32 = 0;
        for it in items {
            let mut s = it.start;
            let e = it.end;
            if !have_end || s >= end_pos {
                count += 1;
                end_pos = s.saturating_add(reduction).min(*chrom_size);
                have_end = true;
            }
            while e > end_pos {
                s = end_pos;
                count += 1;
                end_pos = s.saturating_add(reduction).min(*chrom_size);
            }
        }
        count
    })
    .sum()
}

/// Write a UCSC bigWig v4 file from C-locale sorted non-empty `(chrom_name, chrom_size, items)`.
/// Blocks are compressed on the current rayon pool.
pub fn write_bigwig<W: Write + Seek>(
    contigs: &[(String, u32, Vec<BedGraphItem>)],
    out: W,
) -> io::Result<BigWigTotalSummary> {
    let mut w = BufWriter::new(out);
    let summary = compute_total_summary(contigs);

    let total_items: u64 = contigs.iter().map(|(_, _, it)| it.len() as u64).sum();

    // Kent `bbiWriteDummyHeader` + `bbiWriteDummyZooms` always reserves `MAX_ZOOM_LEVELS` slots.
    let total_summary_offset: u64 = 64 + (MAX_ZOOM_LEVELS as u64) * 24;
    let chrom_tree_offset: u64 = total_summary_offset + 40;
    let preamble = vec![0u8; chrom_tree_offset as usize];
    w.write_all(&preamble)?;

    // 1. Write chromosome B+ tree.
    write_chrom_bpt(&mut w, chrom_tree_offset, contigs)?;

    // 2. Write full-resolution data blocks (each up to 1024 items, never crossing contigs).
    let full_data_offset = w.stream_position()?;
    let mut section_count: u64 = 0;
    for (_, _, items) in contigs {
        section_count += items.len().div_ceil(ITEMS_PER_SLOT) as u64;
    }
    w.write_all(&section_count.to_le_bytes())?;

    let sections: Vec<(u32, &[BedGraphItem])> = contigs
        .iter()
        .enumerate()
        .flat_map(|(cid, (_, _, items))| {
            items.chunks(ITEMS_PER_SLOT).map(move |chunk| (cid as u32, chunk))
        })
        .collect();
    let (full_leaves, longest) = write_blocks(&mut w, &sections, |&(chrom_id, chunk), raw| {
        let start_base = chunk.first().unwrap().start;
        let end_base = chunk.last().unwrap().end;
        raw.extend_from_slice(&chrom_id.to_le_bytes());
        raw.extend_from_slice(&start_base.to_le_bytes());
        raw.extend_from_slice(&end_base.to_le_bytes());
        raw.extend_from_slice(&0u32.to_le_bytes()); // itemStep
        raw.extend_from_slice(&0u32.to_le_bytes()); // itemSpan
        raw.push(1u8); // type = bedGraph
        raw.push(0u8); // reserved
        raw.extend_from_slice(&(chunk.len() as u16).to_le_bytes());
        for it in chunk {
            raw.extend_from_slice(&it.start.to_le_bytes());
            raw.extend_from_slice(&it.end.to_le_bytes());
            raw.extend_from_slice(&(it.value as f32).to_le_bytes());
        }
        RTreeBounds {
            start_chrom: chrom_id,
            start_base,
            end_chrom: chrom_id,
            end_base,
        }
    })?;
    let mut max_uncomp_size = ((ITEMS_PER_SLOT * 32) as u32).max(longest as u32);

    // 3. Write full-resolution R-tree.
    let full_index_offset = w.stream_position()?;
    write_cir_tree(&mut w, full_index_offset, &full_leaves, section_count, 1)?;

    // 4. Select initial reduction and write zoom levels (exact Kent `bbiCalcResScalesAndSizes`
    //    + `bbiWriteZoomLevels` in `src/lib/bbiWrite.c`).
    let mut zoom_headers: Vec<(u32, u64, u64)> = Vec::with_capacity(MAX_ZOOM_LEVELS);
    if total_items > 0 {
        let ave_size = (summary.bases_covered as f64 / total_items as f64) as u32;
        let mut try_scales: Vec<u32> = Vec::with_capacity(MAX_ZOOM_LEVELS);
        let mut res = ave_size.max(10);
        for _ in 0..MAX_ZOOM_LEVELS {
            try_scales.push(res);
            if res > (i32::MAX as u32) / ZOOM_INCREMENT {
                break;
            }
            res *= ZOOM_INCREMENT;
        }
        let max_reduced_size = (full_index_offset - full_data_offset) / 2;
        let mut initial_reduction = try_scales[0];
        for &scale in &try_scales {
            let reduced_size = (count_zoom_records(contigs, scale) * 32) / 2;
            if reduced_size <= max_reduced_size {
                initial_reduction = scale;
                break;
            }
        }

        let mut prev_zoom: Vec<ZoomRecord> = Vec::new();
        let mut cur_red = initial_reduction;

        for z_idx in 0..MAX_ZOOM_LEVELS {
            let cur_zoom = if z_idx == 0 {
                build_zoom0(contigs, cur_red)
            } else {
                let next = build_zoom_next(&prev_zoom, cur_red);
                if next.len() >= prev_zoom.len() {
                    break;
                }
                next
            };

            let zoom_data_offset = w.stream_position()?;
            let zoom_count = cur_zoom.len() as u32;
            w.write_all(&zoom_count.to_le_bytes())?;

            let blocks: Vec<_> = cur_zoom.chunks(ITEMS_PER_SLOT).collect();
            let (zoom_leaves, longest) =
                write_blocks(&mut w, &blocks, |chunk, raw| {
                    for r in *chunk {
                        raw.extend_from_slice(&r.chrom_id.to_le_bytes());
                        raw.extend_from_slice(&r.start.to_le_bytes());
                        raw.extend_from_slice(&r.end.to_le_bytes());
                        raw.extend_from_slice(&r.valid_count.to_le_bytes());
                        raw.extend_from_slice(&r.min_val.to_le_bytes());
                        raw.extend_from_slice(&r.max_val.to_le_bytes());
                        raw.extend_from_slice(&r.sum_data.to_le_bytes());
                        raw.extend_from_slice(&r.sum_squares.to_le_bytes());
                    }
                    let first = chunk.first().unwrap();
                    let last = chunk.last().unwrap();
                    RTreeBounds {
                        start_chrom: first.chrom_id,
                        start_base: first.start,
                        end_chrom: last.chrom_id,
                        end_base: last.end,
                    }
                })?;
            max_uncomp_size = max_uncomp_size.max(longest as u32);

            let zoom_index_offset = w.stream_position()?;
            write_cir_tree(
                &mut w,
                zoom_index_offset,
                &zoom_leaves,
                zoom_count as u64,
                ITEMS_PER_SLOT as u32,
            )?;
            zoom_headers.push((cur_red, zoom_data_offset, zoom_index_offset));
            prev_zoom = cur_zoom;
            if cur_red > (i32::MAX as u32) / ZOOM_INCREMENT {
                break;
            }
            cur_red *= ZOOM_INCREMENT;
        }
    }
    let zoom_levels = zoom_headers.len();

    // Trailing magic number (standard Kent bbi v4 footer).
    w.write_all(&BIG_WIG_MAGIC.to_le_bytes())?;

    // 5. Seek back to 0 and write 64-byte header, zoom headers, and 40-byte totalSummary.
    w.seek(SeekFrom::Start(0))?;
    w.write_all(&BIG_WIG_MAGIC.to_le_bytes())?;
    w.write_all(&4u16.to_le_bytes())?; // version
    w.write_all(&(zoom_levels as u16).to_le_bytes())?;
    w.write_all(&chrom_tree_offset.to_le_bytes())?;
    w.write_all(&full_data_offset.to_le_bytes())?;
    w.write_all(&full_index_offset.to_le_bytes())?;
    w.write_all(&0u16.to_le_bytes())?; // fieldCount
    w.write_all(&0u16.to_le_bytes())?; // definedFieldCount
    w.write_all(&0u64.to_le_bytes())?; // autoSqlOffset
    w.write_all(&total_summary_offset.to_le_bytes())?;
    w.write_all(&max_uncomp_size.to_le_bytes())?;
    w.write_all(&0u64.to_le_bytes())?; // reserved

    for (red, d_off, i_off) in zoom_headers {
        w.write_all(&red.to_le_bytes())?;
        w.write_all(&0u32.to_le_bytes())?;
        w.write_all(&d_off.to_le_bytes())?;
        w.write_all(&i_off.to_le_bytes())?;
    }

    w.seek(SeekFrom::Start(total_summary_offset))?;
    w.write_all(&summary.bases_covered.to_le_bytes())?;
    w.write_all(&summary.min_val.to_le_bytes())?;
    w.write_all(&summary.max_val.to_le_bytes())?;
    w.write_all(&summary.sum_data.to_le_bytes())?;
    w.write_all(&summary.sum_squares.to_le_bytes())?;

    w.flush()?;
    Ok(summary)
}

/// Decode a bigWig v4 byte slice back into its `totalSummary` and full-resolution bedGraph
/// intervals (for exact 0-base coverage gating against UCSC `bedGraphToBigWig`).
pub fn decode_bigwig(data: &[u8]) -> io::Result<(BigWigTotalSummary, Vec<DecodedInterval>)> {
    let err = |m: &str| io::Error::new(io::ErrorKind::InvalidData, m);
    if data.len() < 64 {
        return Err(err("bigWig truncated header"));
    }
    let r_u16 = |o: usize| u16::from_le_bytes(data[o..o + 2].try_into().unwrap());
    let r_u32 = |o: usize| u32::from_le_bytes(data[o..o + 4].try_into().unwrap());
    let r_u64 = |o: usize| u64::from_le_bytes(data[o..o + 8].try_into().unwrap());
    let r_f32 = |o: usize| f32::from_le_bytes(data[o..o + 4].try_into().unwrap());
    let r_f64 = |o: usize| f64::from_le_bytes(data[o..o + 8].try_into().unwrap());

    if r_u32(0) != BIG_WIG_MAGIC {
        return Err(err("bigWig bad magic"));
    }
    let chrom_tree_off = r_u64(8) as usize;
    let full_index_off = r_u64(24) as usize;
    let total_summary_off = r_u64(44) as usize;
    let uncomp_buf_size = r_u32(52) as usize;

    let summary = BigWigTotalSummary {
        bases_covered: r_u64(total_summary_off),
        min_val: r_f64(total_summary_off + 8),
        max_val: r_f64(total_summary_off + 16),
        sum_data: r_f64(total_summary_off + 24),
        sum_squares: r_f64(total_summary_off + 32),
    };

    // Parse chrom B+ tree
    if r_u32(chrom_tree_off) != BPT_MAGIC {
        return Err(err("bigWig bad chromTree magic"));
    }
    let key_size = r_u32(chrom_tree_off + 8) as usize;
    let mut chroms: Vec<(u32, String)> = Vec::new();
    let mut stack = vec![chrom_tree_off + 32];
    while let Some(off) = stack.pop() {
        let is_leaf = data[off] != 0;
        let count = r_u16(off + 2) as usize;
        let mut p = off + 4;
        if is_leaf {
            for _ in 0..count {
                let raw_key = &data[p..p + key_size];
                let nul = raw_key.iter().position(|&b| b == 0).unwrap_or(key_size);
                let name = std::str::from_utf8(&raw_key[..nul])
                    .map_err(|_| err("bad chrom name"))?
                    .to_owned();
                let cid = r_u32(p + key_size);
                chroms.push((cid, name));
                p += key_size + 8;
            }
        } else {
            let mut children = Vec::with_capacity(count);
            for _ in 0..count {
                let child = r_u64(p + key_size) as usize;
                children.push(child);
                p += key_size + 8;
            }
            for child in children.into_iter().rev() {
                stack.push(child);
            }
        }
    }
    chroms.sort_by_key(|(cid, _)| *cid);
    let chrom_names: Vec<String> = chroms.into_iter().map(|(_, n)| n).collect();

    // Traverse full-resolution R-tree to collect compressed blocks in order.
    if r_u32(full_index_off) != CIR_TREE_MAGIC {
        return Err(err("bigWig bad R-tree magic"));
    }
    let mut blocks: Vec<(usize, usize)> = Vec::new();
    let mut rstack = vec![full_index_off + 48];
    while let Some(off) = rstack.pop() {
        let is_leaf = data[off] != 0;
        let count = r_u16(off + 2) as usize;
        let mut p = off + 4;
        if is_leaf {
            for _ in 0..count {
                let d_off = r_u64(p + 16) as usize;
                let d_sz = r_u64(p + 24) as usize;
                blocks.push((d_off, d_sz));
                p += 32;
            }
        } else {
            let mut children = Vec::with_capacity(count);
            for _ in 0..count {
                let child = r_u64(p + 16) as usize;
                children.push(child);
                p += 24;
            }
            for child in children.into_iter().rev() {
                rstack.push(child);
            }
        }
    }

    let mut intervals = Vec::new();
    let mut dec = Vec::with_capacity(uncomp_buf_size.max(32768));
    for (d_off, d_sz) in blocks {
        let slice = &data[d_off..d_off + d_sz];
        let payload: &[u8] = if uncomp_buf_size > 0 {
            if slice.len() < 6 {
                return Err(err("zlib block too short"));
            }
            dec.clear();
            inflate(&slice[2..slice.len() - 4], &mut dec, uncomp_buf_size + 1024)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("inflate: {e}")))?;
            &dec
        } else {
            slice
        };
        let cid = u32::from_le_bytes(payload[0..4].try_into().unwrap()) as usize;
        let sec_type = payload[20];
        let item_count = u16::from_le_bytes(payload[22..24].try_into().unwrap()) as usize;
        let chrom = &chrom_names[cid];
        if sec_type == 1 {
            // bedGraph
            for i in 0..item_count {
                let o = 24 + i * 12;
                let start = u32::from_le_bytes(payload[o..o + 4].try_into().unwrap());
                let end = u32::from_le_bytes(payload[o + 4..o + 8].try_into().unwrap());
                let val = r_f32_slice(&payload[o + 8..o + 12]);
                intervals.push(DecodedInterval {
                    chrom: chrom.clone(),
                    start,
                    end,
                    value: val,
                });
            }
        } else {
            return Err(err("unexpected non-bedGraph section type"));
        }
    }
    let _ = r_f32;
    Ok((summary, intervals))
}

fn r_f32_slice(b: &[u8]) -> f32 {
    f32::from_le_bytes(b.try_into().unwrap())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn squares_depth_before_multiplying_by_span() {
        let contigs = [(
            "chr1".to_owned(),
            3,
            vec![BedGraphItem {
                start: 0,
                end: 3,
                value: 4097,
            }],
        )];
        assert_eq!(compute_total_summary(&contigs).sum_squares, 50_356_224.0);
        assert_eq!(build_zoom0(&contigs, 3)[0].sum_squares, 50_356_224.0);
    }

    /// A window of GM12878 coverage where rounding the product on its own gives 931748288.
    #[test]
    fn zoom_squares_are_summed_with_one_rounding() {
        #[rustfmt::skip]
        let depths = [
            2495, 2501, 2496, 2504, 2502, 2481, 2494, 2553, 2547, 2608, 2593, 2594, 2597,
            2593, 2580, 2545, 2528, 2531, 2540, 2527, 2525, 2469, 2451, 2439, 2453, 2459,
            2453, 2460, 2442, 2506, 2522, 2559, 2545, 2531, 2519, 2484, 2483, 2273, 1754,
            1721, 1598, 1554, 1561, 1599, 1603, 1505, 1520, 1526, 1538, 1536, 1555, 1568,
            1578, 1588, 1590, 1618, 1631, 1678, 1740, 1815, 1854, 1957, 1942, 1956, 2058,
            2080, 2142, 2156, 2191, 2236, 2308, 2357, 2380, 2412, 2432, 2448, 2457, 2451,
            2461, 2485, 2491, 2520, 2662, 2696, 2571, 2555, 2514, 2540, 2543, 2544, 2543,
            2558, 2549, 2529, 2592, 2609, 2595, 2603, 2604, 2585, 2598, 2600, 2632, 2622,
            2609, 2595, 2591, 2540, 2566, 2572, 2582, 2626, 2640, 2654, 2658, 2676, 2698,
            2679, 2674, 2681, 2663, 2668, 2677, 2688, 2683, 2680, 2691, 2632, 2662, 2621,
            2566, 2598, 2621, 2635, 2653, 2657, 2724, 2691, 2694, 2593, 2553, 2529, 2514,
            2501, 2489, 2474, 2459, 2430, 2437, 2441, 2426, 2429, 2416, 2367, 2348,
        ];
        let mut items = Vec::new();
        let mut start = 0;
        for (i, value) in depths.into_iter().enumerate() {
            let span = match i { 12 => 3, 36 => 2, 120 => 2, 146 => 2, _ => 1 };
            items.push(BedGraphItem { start, end: start + span, value });
            start += span;
        }
        assert_eq!(start, 160);
        let zoom = build_zoom0(&[("chr1".to_owned(), 160, items)], 160);
        assert_eq!(zoom.len(), 1);
        assert_eq!(zoom[0].sum_data, 382_126.0);
        assert_eq!(zoom[0].sum_squares, 931_748_224.0);
    }

    /// Rounding the second product on its own gives 16777220.
    #[test]
    fn zoom_sums_are_added_with_one_rounding() {
        let item = |start, end, value| BedGraphItem { start, end, value };
        let contigs = [("chr1".to_owned(), 4, vec![item(0, 1, 1), item(1, 4, 5_592_407)])];
        assert_eq!(build_zoom0(&contigs, 4)[0].sum_data, 16_777_222.0);
    }

    #[test]
    fn bigwig_roundtrip_and_summary() {
        let contigs = vec![
            (
                "chr1".to_owned(),
                10000u32,
                vec![
                    BedGraphItem {
                        start: 100,
                        end: 200,
                        value: 3,
                    },
                    BedGraphItem {
                        start: 200,
                        end: 250,
                        value: 5,
                    },
                ],
            ),
            (
                "chr2".to_owned(),
                20000u32,
                vec![BedGraphItem {
                    start: 500,
                    end: 600,
                    value: 2,
                }],
            ),
        ];
        let mut cursor = Cursor::new(Vec::new());
        let written_summary = write_bigwig(&contigs, &mut cursor).unwrap();
        let bytes = cursor.into_inner();
        let (decoded_summary, decoded_items) = decode_bigwig(&bytes).unwrap();
        assert_eq!(written_summary, decoded_summary);
        assert_eq!(decoded_summary.bases_covered, 250);
        assert_eq!(decoded_summary.sum_data, 100.0 * 3.0 + 50.0 * 5.0 + 100.0 * 2.0);
        assert_eq!(decoded_items.len(), 3);
        assert_eq!(decoded_items[0].chrom, "chr1");
        assert_eq!(decoded_items[0].start, 100);
        assert_eq!(decoded_items[0].end, 200);
        assert_eq!(decoded_items[0].value, 3.0);
        assert_eq!(decoded_items[2].chrom, "chr2");
        assert_eq!(decoded_items[2].value, 2.0);
    }
}
