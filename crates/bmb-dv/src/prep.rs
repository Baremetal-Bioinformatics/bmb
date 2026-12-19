//! Pass 2 CPU preparation per contig (100% safe Rust, zero `unsafe`):
//! 1. Zero-copy `MappedFile` scan of `t{cid}.bin`
//! 2. 16-way parallel Picard-style MarkDuplicates (`dup_k1, dup_k2, mate_idx`, max `pair_q15`)
//! 3. Compact 1-byte-per-base packed read pool (`(base2b << 6) | min(bq, 62)`, `0x3F = 'N'`)
//! 4. Parallel 16-bucket coordinate sort
//! 5. DeepVariant 1.10.0 (`r1.10`) local realigner: VARIANT_READS window selector (±80 bp,
//!    <= 1000 bp windows), de Bruijn assembly (k ladder up to 101, exact 2-word k-mers),
//!    fast-pass read-to-haplotype assignment with a banded Smith-Waterman fallback
//! 6. Cache-hot 128 kbp striped lock-free pileup (±25 bp halo) + candidate & 70-feature
//!    Small Model extraction

use std::cell::RefCell;
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::io;
use std::path::Path;
use std::time::Instant;

use bmb_mem::read_file_pagebuf;
use rayon::prelude::*;

use crate::align::{CigOp, ContigManifest, MAX_READ_LEN, PACKED_HDR_BYTES};
use crate::bed::{overlaps_intervals, pad_and_merge_intervals};
use crate::gvcf::{GvcfCounts, GvcfSpanCounts};
use crate::index::{base_to_2bit, bit2_to_ascii, mix64};

/// Longest INS/DEL (bp) tallied as an allele (was 60). Shared by the pileup tally, the
/// anchor-supersede rule and `call::read_supports_allele`.
pub const MAX_INDEL_LEN: usize = 120;

/// Look-back (bp) for position-sorted read range queries: a full-length read carrying a
/// `MAX_INDEL_LEN` deletion, with margin.
pub const READ_LOOKBACK: u32 = 400;

/// DeepVariant `partition_size`: make_examples builds one allele counter per 1000 bp tile
/// `[floor(pos / 1000) * 1000, +1000)`, so Small Model VAF context outside the tile is 0.
const PARTITION_BP: u32 = 1000;

#[derive(Debug, Clone, Copy, Default)]
pub struct BaseStat {
    pub cnt: u16,
    pub sum_rev: u16,
    pub sum_mq: u32,
    pub sum_bq: u32,
}

impl BaseStat {
    #[inline]
    pub(crate) fn add(&mut self, mq: u8, bq: u32, is_rev: u8) {
        self.cnt = self.cnt.saturating_add(1);
        self.sum_mq += u32::from(mq);
        self.sum_bq += bq;
        self.sum_rev = self.sum_rev.saturating_add(u16::from(is_rev));
    }

    #[inline]
    pub(crate) fn merged(&self, o: &BaseStat) -> BaseStat {
        BaseStat {
            cnt: self.cnt.saturating_add(o.cnt),
            sum_rev: self.sum_rev.saturating_add(o.sum_rev),
            sum_mq: self.sum_mq + o.sum_mq,
            sum_bq: self.sum_bq + o.sum_bq,
        }
    }

    #[inline]
    fn plus_lo(&self, lo: &LoStat) -> BaseStat {
        BaseStat {
            cnt: self.cnt.saturating_add(u16::from(lo.cnt)),
            sum_rev: self.sum_rev.saturating_add(u16::from(lo.rev)),
            sum_mq: self.sum_mq + u32::from(lo.sum_mq),
            sum_bq: self.sum_bq + u32::from(lo.sum_bq),
        }
    }
}

/// Compact tally of low-BQ (< 10) observations of one base, saturating at 255 reads
/// (6 bytes, so the all-reads tally adds 24 bytes per pileup position).
#[derive(Debug, Clone, Copy, Default)]
struct LoStat {
    cnt: u8,
    rev: u8,
    sum_mq: u16,
    sum_bq: u16,
}

impl LoStat {
    #[inline]
    fn add(&mut self, mq: u8, bq: u8, is_rev: u8) {
        if self.cnt < u8::MAX {
            self.cnt += 1;
            self.rev += is_rev;
            self.sum_mq += u16::from(mq);
            self.sum_bq += u16::from(bq);
        }
    }
}

#[derive(Debug, Clone, Copy, Default)]
struct PosPileup {
    dp_hq: u16,
    nonref_all: u16,
    /// BQ >= 10 tallies (candidate selection, AD/DP).
    b: [BaseStat; 4],
    /// BQ < 10 tallies; `b + lo` is the all-reads tally the Small Model features use.
    lo: [LoStat; 4],
}

#[derive(Debug, Clone, Copy, Default)]
pub struct CompactRead {
    pub seq_off: u64,
    pub cig_off: u64,
    pub pos: u32,
    pub end_pos: u32,
    pub seq_len: u16,
    pub n_cig: u16,
    pub abs_tlen: u16,
    pub mq: u8,
    pub is_rev: u8,
}

#[derive(Debug, Clone)]
pub struct AltAllele {
    pub kind: u8, // 0=SNP, 1=INS, 2=DEL
    pub snp_base: u8,
    pub indel_len: i16,
    /// INS/DEL anchor base as observed in the supporting reads (DeepVariant keys indel alleles
    /// on `prev_base + bases`, so a mismatched anchor is a distinct allele); 0 for SNPs.
    pub anchor: u8,
    pub ins_seq: Vec<u8>,
    pub vcf_alt: Vec<u8>,
    /// BQ >= 10 support (candidate thresholds, AD, VAF).
    pub stat: BaseStat,
    /// All-reads support including low-BQ reads (Small Model features 0-11).
    pub stat_all: BaseStat,
}

#[derive(Debug, Clone)]
pub struct Site {
    pub pos: u32,
    pub end_pos: u32,
    pub ref_seq: Vec<u8>,
    pub dp: u16,
    pub ref_cnt: u16,
    pub alts: Vec<AltAllele>,
    pub ex_start: usize,
    pub ex_count: usize,
}

#[derive(Debug, Clone)]
pub struct Example {
    pub site_idx: usize,
    pub a1: usize,
    pub a2: i32, // -1 for single-alt, >=0 for pair (a1, a2)
    pub is_snp_only: bool,
    pub p: [f64; 3],
    pub resolved_sm: bool,
}

pub struct PreparedContig {
    pub cid: usize,
    pub name: String,
    pub clen: u32,
    pub reads: Vec<CompactRead>,
    /// 1-byte-per-base packed `(base2b << 6) | min(bq, 62)` (`0x3F = 'N'`).
    pub packed_pool: Vec<u8>,
    pub cig_pool: Vec<u32>,
    pub sites: Vec<Site>,
    pub examples: Vec<Example>,
    pub feats: Vec<f32>,
    pub gvcf_counts: GvcfCounts,
    pub prep_s: f64,
}

#[inline]
pub fn unpack_base_idx(v: u8) -> u8 {
    if v == 0x3F { 4 } else { v >> 6 }
}

#[inline]
pub fn unpack_base_ascii(v: u8) -> u8 {
    if v == 0x3F { b'N' } else { bit2_to_ascii(v >> 6) }
}

#[inline]
pub fn unpack_bq(v: u8) -> u8 {
    if v == 0x3F { 0 } else { v & 0x3F }
}

#[inline]
fn read_u32_le(b: &[u8], off: usize) -> u32 {
    u32::from_le_bytes(b[off..off + 4].try_into().unwrap())
}

#[inline]
fn read_u64_le(b: &[u8], off: usize) -> u64 {
    u64::from_le_bytes(b[off..off + 8].try_into().unwrap())
}

#[inline]
fn read_u16_le(b: &[u8], off: usize) -> u16 {
    u16::from_le_bytes(b[off..off + 2].try_into().unwrap())
}

/// Fully parallel 16-bucket coordinate sort of `CompactRead` by `pos` (parallel scatter,
/// parallel bucket sort, parallel `split_at_mut` gather — zero `unsafe`).
fn parallel_sort_reads(reads: &mut [CompactRead], clen: u32) {
    if reads.len() < 200_000 {
        reads.sort_unstable_by_key(|r| r.pos);
        return;
    }
    const NB: usize = 16;
    const SCATTER_BLK: usize = 131_072;
    let step = (clen / NB as u32) + 1;

    let chunk_buckets: Vec<[Vec<CompactRead>; NB]> = reads
        .par_chunks(SCATTER_BLK)
        .map(|chunk| {
            let mut b: [Vec<CompactRead>; NB] =
                std::array::from_fn(|_| Vec::with_capacity(chunk.len() / NB + 64));
            for &r in chunk {
                let bi = ((r.pos / step) as usize).min(NB - 1);
                b[bi].push(r);
            }
            b
        })
        .collect();

    let sorted_buckets: Vec<Vec<CompactRead>> = (0..NB)
        .into_par_iter()
        .map(|bi| {
            let total: usize = chunk_buckets.iter().map(|c| c[bi].len()).sum();
            let mut merged = Vec::with_capacity(total);
            for c in &chunk_buckets {
                merged.extend_from_slice(&c[bi]);
            }
            merged.sort_unstable_by_key(|r| r.pos);
            merged
        })
        .collect();
    drop(chunk_buckets);

    let mut rem = reads;
    let mut slices = Vec::with_capacity(NB);
    for b in &sorted_buckets {
        let (dst, rest) = rem.split_at_mut(b.len());
        slices.push(dst);
        rem = rest;
    }
    slices
        .into_par_iter()
        .zip(sorted_buckets.into_par_iter())
        .for_each(|(dst, src)| {
            dst.copy_from_slice(&src);
        });
}

// ---------------- Local Window Realigner ----------------

fn compress_cigar(raw: &[CigOp]) -> Vec<CigOp> {
    let mut out: Vec<CigOp> = Vec::with_capacity(raw.len());
    for &c in raw {
        if c.len == 0 {
            continue;
        }
        if let Some(last) = out.last_mut()
            && last.op == c.op
        {
            last.len += c.len;
        } else {
            out.push(c);
        }
    }
    out
}

/// Global affine-gap DP of a haplotype middle against the reference middle (both non-empty),
/// appending its unit CIGAR ops. Two score rows per state and one packed traceback byte per cell
/// (bits 0-1: M predecessor, bit 2: I extends, bit 3: D extends) in reused thread scratch; the
/// scores, tie-breaks and traceback are those of the full three-matrix recurrence.
fn hap_dp_middle(r_mid: &[u8], h_mid: &[u8], raw_cig: &mut Vec<CigOp>) {
    const NEG: i32 = -100_000_000;
    const MATCH: i32 = 2;
    const MISMATCH: i32 = -4;
    const GOPEN: i32 = -6;
    const GEXT: i32 = -1;
    let (n, m) = (r_mid.len(), h_mid.len());
    let w = m + 1;
    HAP_DP_SCRATCH.with_borrow_mut(|(rows, bt)| {
        rows.clear();
        rows.resize(6 * w, NEG);
        bt.clear();
        bt.resize((n + 1) * w, 0);
        let (prev, cur) = rows.split_at_mut(3 * w);
        let (mut pm, rest) = prev.split_at_mut(w);
        let (mut pi, mut pd) = rest.split_at_mut(w);
        let (mut cm, rest) = cur.split_at_mut(w);
        let (mut ci, mut cd) = rest.split_at_mut(w);
        pm[0] = 0;
        for j in 1..=m {
            pi[j] = GOPEN + (j as i32 - 1) * GEXT;
            bt[j] = if j != 1 { 4 } else { 0 };
        }
        for i in 1..=n {
            let rb = r_mid[i - 1];
            cm[0] = NEG;
            ci[0] = NEG;
            cd[0] = GOPEN + (i as i32 - 1) * GEXT;
            let bt_row = &mut bt[i * w..(i + 1) * w];
            bt_row[0] = if i == 1 { 0 } else { 8 };
            for j in 1..=m {
                let sc = if rb == h_mid[j - 1] { MATCH } else { MISMATCH };
                let mut bm = pm[j - 1];
                let mut bms = 0u8;
                if pi[j - 1] > bm {
                    bm = pi[j - 1];
                    bms = 1;
                }
                if pd[j - 1] > bm {
                    bm = pd[j - 1];
                    bms = 2;
                }
                cm[j] = bm + sc;

                let oi = cm[j - 1] + GOPEN;
                let ei = ci[j - 1] + GEXT;
                let bi = if ei >= oi {
                    ci[j] = ei;
                    4
                } else {
                    ci[j] = oi;
                    0
                };

                let od = pm[j] + GOPEN;
                let ed = pd[j] + GEXT;
                let bd = if ed >= od {
                    cd[j] = ed;
                    8
                } else {
                    cd[j] = od;
                    0
                };
                bt_row[j] = bms | bi | bd;
            }
            std::mem::swap(&mut pm, &mut cm);
            std::mem::swap(&mut pi, &mut ci);
            std::mem::swap(&mut pd, &mut cd);
        }
        // After the last swap the final row is `p*`.
        let mut state = 0u8;
        let mut best = pm[m];
        if pi[m] > best {
            best = pi[m];
            state = 1;
        }
        if pd[m] > best {
            state = 2;
        }
        let first = raw_cig.len();
        let (mut i, mut j) = (n, m);
        while i > 0 || j > 0 {
            let b = bt[i * w + j];
            let op = state;
            if state == 0 {
                state = b & 3;
                i -= 1;
                j -= 1;
            } else if state == 1 {
                state = (b >> 2) & 1;
                j -= 1;
            } else {
                state = if b & 8 != 0 { 2 } else { 0 };
                i -= 1;
            }
            let grow = raw_cig.len() > first;
            match raw_cig.last_mut() {
                Some(last) if grow && last.op == op => last.len += 1,
                _ => raw_cig.push(CigOp { len: 1, op }),
            }
        }
        raw_cig[first..].reverse();
        if n * w > HAP_DP_KEEP_CELLS {
            *bt = Vec::new();
        }
    });
}

fn align_hap_to_ref(ref_s: &[u8], hap: &[u8]) -> Vec<CigOp> {
    if ref_s == hap {
        return vec![CigOp {
            len: ref_s.len() as u32,
            op: 0,
        }];
    }
    // Strip identical prefix and suffix before running global affine-gap DP
    // (assembled haplotypes share >= km1 identical flanks, turning 500x500 DP into ~15x15).
    let mut pref = 0usize;
    let min_len = ref_s.len().min(hap.len());
    while pref < min_len && ref_s[pref] == hap[pref] {
        pref += 1;
    }
    let mut suff = 0usize;
    let max_suff = (ref_s.len() - pref).min(hap.len() - pref);
    while suff < max_suff && ref_s[ref_s.len() - 1 - suff] == hap[hap.len() - 1 - suff] {
        suff += 1;
    }
    let r_mid = &ref_s[pref..ref_s.len() - suff];
    let h_mid = &hap[pref..hap.len() - suff];
    let n = r_mid.len();
    let m = h_mid.len();

    let mut raw_cig = Vec::with_capacity(n + m + 2);
    if pref > 0 {
        raw_cig.push(CigOp {
            len: pref as u32,
            op: 0,
        });
    }
    if n == 0 && m > 0 {
        raw_cig.push(CigOp {
            len: m as u32,
            op: 1,
        });
    } else if m == 0 && n > 0 {
        raw_cig.push(CigOp {
            len: n as u32,
            op: 2,
        });
    } else if n > 0 && m > 0 {
        hap_dp_middle(r_mid, h_mid, &mut raw_cig);
    }
    if suff > 0 {
        raw_cig.push(CigOp {
            len: suff as u32,
            op: 0,
        });
    }
    let mut cig = compress_cigar(&raw_cig);

    // Left-align indels (2 passes)
    for _ in 0..2 {
        let (mut rp, mut hp) = (0usize, 0usize);
        let mut k = 0usize;
        while k < cig.len() {
            match cig[k].op {
                0 => {
                    rp += cig[k].len as usize;
                    hp += cig[k].len as usize;
                }
                1 => {
                    let ilen = cig[k].len as usize;
                    if k > 0 && cig[k - 1].op == 0 {
                        let mut shifted = 0u32;
                        while cig[k - 1].len > 1
                            && rp > 0
                            && hp > 0
                            && hap[hp + ilen - 1] == ref_s[rp - 1]
                            && hap[hp - 1] == ref_s[rp - 1]
                        {
                            rp -= 1;
                            hp -= 1;
                            shifted += 1;
                            cig[k - 1].len -= 1;
                        }
                        if shifted > 0 {
                            if k + 1 < cig.len() && cig[k + 1].op == 0 {
                                cig[k + 1].len += shifted;
                            } else {
                                cig.insert(k + 1, CigOp { len: shifted, op: 0 });
                            }
                        }
                    }
                    hp += ilen;
                }
                2 => {
                    let dlen = cig[k].len as usize;
                    if k > 0 && cig[k - 1].op == 0 {
                        let mut shifted = 0u32;
                        while cig[k - 1].len > 1
                            && rp > 0
                            && hp > 0
                            && ref_s[rp + dlen - 1] == ref_s[rp - 1]
                            && hap[hp - 1] == ref_s[rp - 1]
                        {
                            rp -= 1;
                            hp -= 1;
                            shifted += 1;
                            cig[k - 1].len -= 1;
                        }
                        if shifted > 0 {
                            if k + 1 < cig.len() && cig[k + 1].op == 0 {
                                cig[k + 1].len += shifted;
                            } else {
                                cig.insert(k + 1, CigOp { len: shifted, op: 0 });
                            }
                        }
                    }
                    rp += dlen;
                }
                _ => {}
            }
            k += 1;
        }
        cig = compress_cigar(&cig);
    }
    cig
}

/// Fast deterministic hasher for k-mer and allele keys (SipHash would dominate assembly).
#[derive(Default, Clone, Copy)]
struct FastHasher(u64);

impl Hasher for FastHasher {
    #[inline]
    fn finish(&self) -> u64 {
        mix64(self.0)
    }
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let (chunks, rest) = bytes.as_chunks::<8>();
        for c in chunks {
            self.write_u64(u64::from_le_bytes(*c));
        }
        let mut tail = (bytes.len() as u64) << 56;
        for (i, &b) in rest.iter().enumerate() {
            tail ^= u64::from(b) << (8 * i);
        }
        self.write_u64(tail);
    }
    #[inline]
    fn write_u64(&mut self, v: u64) {
        self.0 = (self.0.rotate_left(23) ^ v).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    }
    #[inline]
    fn write_u128(&mut self, v: u128) {
        self.write_u64(v as u64);
        self.write_u64((v >> 64) as u64);
    }
    #[inline]
    fn write_u32(&mut self, v: u32) {
        self.write_u64(u64::from(v));
    }
    #[inline]
    fn write_u16(&mut self, v: u16) {
        self.write_u64(u64::from(v));
    }
    #[inline]
    fn write_u8(&mut self, v: u8) {
        self.write_u64(u64::from(v));
    }
    #[inline]
    fn write_i16(&mut self, v: i16) {
        self.write_u64(u64::from(v as u16));
    }
    #[inline]
    fn write_usize(&mut self, v: usize) {
        self.write_u64(v as u64);
    }
}

type FastBuild = BuildHasherDefault<FastHasher>;

// ---------------- de Bruijn haplotype assembly (DeepVariant `debruijn_graph.cc`) ----------------

/// Upstream `dbg_min_k` / `dbg_max_k` (vertex k-mer length).
const DBG_MIN_K: usize = 10;
const DBG_MAX_K: usize = 101;
const DBG_MIN_MAPQ: u8 = 14;
const DBG_MIN_BQ: u8 = 15;
const DBG_MIN_EDGE_WEIGHT: i32 = 2;
/// More source-to-sink paths than this abandons the window (upstream `dbg_max_num_paths`).
const DBG_MAX_NUM_PATHS: usize = 256;
/// Realignment cost bound: REF plus the best-supported paths up to this many haplotypes.
const MAX_HAPLOTYPES: usize = 32;
/// Longest assembled reference span: a 1000 bp window plus two 20 bp flanks, with slack.
const DBG_MAX_REF_LEN: usize = 1100;

/// Exact 2-bit k-mer of up to 128 bases (two words, no lossy hashing).
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default)]
struct Kmer {
    hi: u128,
    lo: u128,
}

#[derive(Clone, Copy)]
struct KmerRoller {
    lo_mask: u128,
    hi_mask: u128,
}

impl KmerRoller {
    fn new(k: usize) -> Self {
        debug_assert!((1..=128).contains(&k));
        if k >= 64 {
            let hb = 2 * (k - 64);
            let hi_mask = match hb {
                0 => 0,
                128.. => u128::MAX,
                _ => (1u128 << hb) - 1,
            };
            Self {
                lo_mask: u128::MAX,
                hi_mask,
            }
        } else {
            Self {
                lo_mask: (1u128 << (2 * k)) - 1,
                hi_mask: 0,
            }
        }
    }

    #[inline]
    fn push(self, km: &mut Kmer, b2: u8) {
        let carry = km.lo >> 126;
        km.lo = ((km.lo << 2) | u128::from(b2)) & self.lo_mask;
        km.hi = ((km.hi << 2) | carry) & self.hi_mask;
    }
}

/// 2-bit codes of 8 packed-pool bytes (`code << 6 | bq`), first byte in the high bits.
#[inline]
fn pack8_codes(x: u64) -> u64 {
    let y = (x >> 6) & 0x0303_0303_0303_0303;
    let z = ((y & 0x00FF_00FF_00FF_00FF) << 2) | ((y >> 8) & 0x00FF_00FF_00FF_00FF);
    let w = ((z & 0x0000_FFFF_0000_FFFF) << 4) | ((z >> 16) & 0x0000_FFFF_0000_FFFF);
    ((w & 0xFFFF_FFFF) << 8) | (w >> 32)
}

/// Codes of up to 64 packed-pool bytes, last byte in the low bits.
#[inline]
fn pack_codes(bytes: &[u8]) -> u128 {
    let (chunks, rest) = bytes.as_chunks::<8>();
    let mut v = 0u128;
    for c in chunks {
        v = (v << 16) | u128::from(pack8_codes(u64::from_le_bytes(*c)));
    }
    for &b in rest {
        v = (v << 2) | u128::from(b >> 6);
    }
    v
}

/// The k-mer `KmerRoller::new(k)` holds after pushing `bytes` (`k = bytes.len() <= 128`
/// packed-pool bytes) from any state: the last 64 bases in `lo`, the rest in `hi`.
#[inline]
fn kmer_from_packed(bytes: &[u8]) -> Kmer {
    let k = bytes.len();
    let split = k.saturating_sub(64);
    Kmer {
        hi: pack_codes(&bytes[..split]),
        lo: pack_codes(&bytes[split..]),
    }
}

#[derive(Clone, Copy, Default)]
struct DbgEdge {
    to: u32,
    w: i32,
    is_ref: bool,
}

#[inline]
fn kmer_hash(km: &Kmer) -> u64 {
    mix64(
        (km.lo as u64)
            ^ ((km.lo >> 64) as u64).rotate_left(29)
            ^ (km.hi as u64).rotate_left(13)
            ^ ((km.hi >> 64) as u64).rotate_left(47),
    )
}

const SLOT_TAG: u64 = 0xFFFF_FFFF_0000_0000;

#[inline]
fn slot_entry(hash: u64, id: u32) -> u64 {
    (hash & SLOT_TAG) | u64::from(id + 1)
}

/// Reusable de Bruijn assembly buffers. One lives per rayon worker (`map_init`); every
/// function that uses a field resets it first, so results never depend on earlier windows.
#[derive(Default)]
struct AsmScratch {
    /// Open-addressing k-mer table (linear probing): the k-mer hash's high 32 bits and
    /// `node id + 1` per slot, 0 = empty.
    slots: Vec<u64>,
    node_kmer: Vec<Kmer>,
    /// Last base of each vertex k-mer (a path spells `ref[..k]` + these).
    node_last: Vec<u8>,
    /// Out-edges in insertion order. A k-mer has at most 4 successors (its (k-1)-suffix plus
    /// one base), and every vertex holds a distinct k-mer.
    edges: Vec<[DbgEdge; 4]>,
    n_out: Vec<u8>,
    /// Reference window as 2-bit codes, and as packed-pool bytes (`code << 6`).
    ref2: Vec<u8>,
    refp: Vec<u8>,
    /// Read k-mer source: packed-pool ranges of every run of usable bases (MQ >= 14 read
    /// overlapping the window; ACGT with BQ >= 15) at least `DBG_MIN_K` long, in read order.
    runs: Vec<(usize, usize)>,
    /// Pending weight increments of reference edges `r -> r + 1` (difference array).
    ref_dw: Vec<i32>,
    color: Vec<u8>,
    stack: Vec<(u32, u32)>,
    fwd: Vec<bool>,
    rev: Vec<bool>,
    rstart: Vec<u32>,
    radj: Vec<u32>,
    cnt: Vec<usize>,
}

impl AsmScratch {
    fn table_reset(&mut self, expect: usize) {
        self.node_kmer.clear();
        self.node_last.clear();
        self.edges.clear();
        self.n_out.clear();
        let cap = (2 * expect).next_power_of_two().max(256);
        self.slots.clear();
        self.slots.resize(cap, 0);
    }

    fn table_grow(&mut self) {
        let cap = self.slots.len() * 2;
        self.slots.clear();
        self.slots.resize(cap, 0);
        let mask = cap - 1;
        for (id, km) in self.node_kmer.iter().enumerate() {
            let h = kmer_hash(km);
            let mut i = h as usize & mask;
            while self.slots[i] != 0 {
                i = (i + 1) & mask;
            }
            self.slots[i] = slot_entry(h, id as u32);
        }
    }

    /// Slot holding `km`, or the empty slot where it belongs (with `km`'s hash).
    #[inline]
    fn table_probe(&self, km: &Kmer) -> (usize, u64) {
        let h = kmer_hash(km);
        let tag = h & SLOT_TAG;
        let mask = self.slots.len() - 1;
        let mut i = h as usize & mask;
        loop {
            let s = self.slots[i];
            if s == 0 || (s & SLOT_TAG == tag && self.node_kmer[(s as u32 - 1) as usize] == *km) {
                return (i, h);
            }
            i = (i + 1) & mask;
        }
    }

    #[inline]
    fn push_node(&mut self, km: Kmer, last: u8) -> u32 {
        let id = self.node_kmer.len() as u32;
        self.node_kmer.push(km);
        self.node_last.push(last);
        self.edges.push([DbgEdge::default(); 4]);
        self.n_out.push(0);
        id
    }

    /// `HashMap::insert` semantics: always a new vertex; the table maps `km` to it.
    #[inline]
    fn insert_new(&mut self, km: Kmer, last: u8) -> u32 {
        if 2 * (self.node_kmer.len() + 1) > self.slots.len() {
            self.table_grow();
        }
        let (i, h) = self.table_probe(&km);
        let id = self.push_node(km, last);
        self.slots[i] = slot_entry(h, id);
        id
    }

    /// `HashMap::entry(km).or_insert_with(new vertex)`.
    #[inline]
    fn find_or_insert(&mut self, km: Kmer, last: u8) -> u32 {
        if 2 * (self.node_kmer.len() + 1) > self.slots.len() {
            self.table_grow();
        }
        let (i, h) = self.table_probe(&km);
        match self.slots[i] {
            0 => {
                let id = self.push_node(km, last);
                self.slots[i] = slot_entry(h, id);
                id
            }
            s => s as u32 - 1,
        }
    }

    /// True when the 2-bit reference has no repeated k-mer.
    fn ref_kmers_unique(&mut self, k: usize) -> bool {
        let n = self.ref2.len();
        self.table_reset(n);
        let roll = KmerRoller::new(k);
        let mut km = Kmer::default();
        for i in 0..n {
            roll.push(&mut km, self.ref2[i]);
            if i + 1 >= k {
                let (slot, h) = self.table_probe(&km);
                if self.slots[slot] != 0 {
                    return false;
                }
                self.slots[slot] = slot_entry(h, self.node_kmer.len() as u32);
                self.node_kmer.push(km);
            }
        }
        true
    }

    #[inline]
    fn add_edge(&mut self, u: u32, v: u32, is_ref: bool) {
        let n = usize::from(self.n_out[u as usize]);
        let out = &mut self.edges[u as usize];
        if let Some(e) = out[..n].iter_mut().find(|e| e.to == v) {
            e.w += 1;
            e.is_ref |= is_ref;
        } else {
            out[n] = DbgEdge {
                to: v,
                w: 1,
                is_ref,
            };
            self.n_out[u as usize] += 1;
        }
    }

    #[inline]
    fn out(&self, u: usize) -> &[DbgEdge] {
        &self.edges[u][..usize::from(self.n_out[u])]
    }
}

/// Smallest k in `[DBG_MIN_K, max_k]` with no repeated reference k-mer (upstream
/// `KMinMaxFromReference`, which steps k by 1). A repeated (k+1)-mer implies a repeated k-mer
/// (its k-prefix), so uniqueness is monotone in k and a galloping + binary search over the
/// range finds the same first k.
fn dbg_min_k_with(sc: &mut AsmScratch, max_k: usize) -> Option<usize> {
    first_passing_k(DBG_MIN_K, max_k, |k| sc.ref_kmers_unique(k))
}

/// Probe the common lower bound first, then bracket and bisect the first
/// successful k. The last probe need not be the returned k.
fn first_passing_k(
    min_k: usize,
    max_k: usize,
    mut passes: impl FnMut(usize) -> bool,
) -> Option<usize> {
    debug_assert!(min_k <= max_k);
    let mut lo = min_k;
    if passes(lo) {
        return Some(lo);
    }
    let mut step = 1;
    let mut hi = loop {
        if lo == max_k {
            return None;
        }
        let probe = (lo + step).min(max_k);
        if passes(probe) {
            break probe;
        }
        lo = probe;
        step *= 2;
    };
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if passes(mid) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Some(hi)
}

/// Smallest k in `[DBG_MIN_K, max_k]` (step 1) with no repeated reference k-mer
/// (upstream `KMinMaxFromReference`).
#[cfg(test)]
fn dbg_min_k(ref_win: &[u8], max_k: usize) -> Option<usize> {
    let mut sc = AsmScratch::default();
    sc.ref2.extend(ref_win.iter().map(|&b| base_to_2bit(b)));
    dbg_min_k_with(&mut sc, max_k)
}

/// Collect the read k-mer runs of one window once; every k reuses them. Reads with `MQ >= 14`
/// that overlap the window, split at bases that are non-ACGT or below BQ 15 (upstream
/// `DeBruijnGraph` constructor). Runs shorter than `DBG_MIN_K` can never hold a k-mer.
fn collect_read_runs(
    sc: &mut AsmScratch,
    reads: &[CompactRead],
    packed_pool: &[u8],
    r_lo: usize,
    r_hi: usize,
    w_start: u32,
    w_end: u32,
) {
    sc.runs.clear();
    for rd in &reads[r_lo..r_hi] {
        if rd.mq < DBG_MIN_MAPQ || rd.end_pos <= w_start || rd.pos >= w_end {
            continue;
        }
        let slen = (rd.seq_len as usize).min(MAX_READ_LEN);
        let off = rd.seq_off as usize;
        let mut start = 0usize;
        for (i, &v) in packed_pool[off..off + slen].iter().enumerate() {
            if v == 0x3F || (v & 0x3F) < DBG_MIN_BQ {
                if i - start >= DBG_MIN_K {
                    sc.runs.push((off + start, off + i));
                }
                start = i + 1;
            }
        }
        if slen >= start + DBG_MIN_K {
            sc.runs.push((off + start, off + slen));
        }
    }
}

/// Leading bases of `run` (packed-pool bytes) equal to `refp` (`code << 6`).
#[inline]
fn packed_match_len(run: &[u8], refp: &[u8]) -> usize {
    const HI2: u64 = 0xC0C0_C0C0_C0C0_C0C0;
    let n = run.len().min(refp.len());
    let mut i = 0usize;
    while i + 8 <= n {
        let x = u64::from_le_bytes(run[i..i + 8].try_into().unwrap())
            ^ u64::from_le_bytes(refp[i..i + 8].try_into().unwrap());
        let d = x & HI2;
        if d != 0 {
            return i + (d.trailing_zeros() / 8) as usize;
        }
        i += 8;
    }
    while i < n && (run[i] ^ refp[i]) & 0xC0 == 0 {
        i += 1;
    }
    i
}

/// Upstream `DeBruijnGraph` constructor: reference k-mers, then the read k-mers in read order.
/// Returns the sink vertex (the last reference k-mer); the source is vertex 0.
fn build_dbg(sc: &mut AsmScratch, k: usize, ref_win: &[u8], packed_pool: &[u8]) -> usize {
    let roll = KmerRoller::new(k);
    let n_run_bases: usize = sc.runs.iter().map(|&(a, b)| b - a).sum();
    sc.table_reset(ref_win.len() * 2 + n_run_bases / 8);

    let mut km = Kmer::default();
    let mut prev: Option<u32> = None;
    for (i, &rb) in ref_win.iter().enumerate() {
        roll.push(&mut km, sc.ref2[i]);
        if i + 1 >= k {
            let id = sc.insert_new(km, rb);
            if let Some(p) = prev {
                sc.add_edge(p, id, true);
            }
            prev = Some(id);
        }
    }
    let snk = sc.node_kmer.len() - 1;
    sc.ref_dw.clear();
    sc.ref_dw.resize(snk + 1, 0);

    // Vertex `r <= snk` is the reference k-mer ending at `ref[r + k - 1]` (reference k-mers are
    // unique for every k tried), and its first out-edge is the reference edge to `r + 1`. When a
    // read k-mer is vertex `r` and the next `m` read bases equal `ref[r + k..r + k + m]`, the
    // next `m` read k-mers are vertices `r + 1..=r + m`: those edges only gain weight, which
    // `ref_dw` defers. Every other read k-mer goes through the table, in read order.
    for ri in 0..sc.runs.len() {
        let (a, b) = sc.runs[ri];
        if b - a < k {
            continue;
        }
        let mut prev: Option<u32> = None;
        let mut t = a + k - 1;
        km = kmer_from_packed(&packed_pool[a..=t]);
        loop {
            let cur = sc.find_or_insert(km, bit2_to_ascii(packed_pool[t] >> 6));
            if let Some(p) = prev {
                sc.add_edge(p, cur, false);
            }
            prev = Some(cur);
            let mut followed = false;
            if (cur as usize) < snk {
                let r = cur as usize;
                let m = packed_match_len(&packed_pool[t + 1..b], &sc.refp[r + k..]);
                if m > 0 {
                    sc.ref_dw[r] += 1;
                    sc.ref_dw[r + m] -= 1;
                    prev = Some((r + m) as u32);
                    t += m;
                    followed = true;
                }
            }
            t += 1;
            if t >= b {
                break;
            }
            if followed {
                km = kmer_from_packed(&packed_pool[t + 1 - k..=t]);
            } else {
                roll.push(&mut km, packed_pool[t] >> 6);
            }
        }
    }
    let mut dw = 0i32;
    for r in 0..snk {
        dw += sc.ref_dw[r];
        sc.edges[r][0].w += dw;
    }
    snk
}

/// Cycle check over every vertex of the unpruned graph (upstream `HasCycle` runs before
/// `Prune`, so read-only cycles also force a larger k).
fn dbg_has_cycle(sc: &mut AsmScratch) -> bool {
    let n = sc.n_out.len();
    sc.color.clear();
    sc.color.resize(n, 0);
    sc.stack.clear();
    for s in 0..n {
        if sc.color[s] != 0 {
            continue;
        }
        sc.color[s] = 1;
        sc.stack.push((s as u32, 0));
        while let Some(&(u, ei)) = sc.stack.last() {
            let (u, ei) = (u as usize, ei as usize);
            if ei < usize::from(sc.n_out[u]) {
                sc.stack.last_mut().unwrap().1 += 1;
                let v = sc.edges[u][ei].to as usize;
                match sc.color[v] {
                    0 => {
                        sc.color[v] = 1;
                        sc.stack.push((v as u32, 0));
                    }
                    1 => return true,
                    _ => {}
                }
            } else {
                sc.color[u] = 2;
                sc.stack.pop();
            }
        }
    }
    false
}

/// Upstream `Prune`: drop non-reference edges with weight < 2, then keep only vertices that are
/// reachable from the source and reach the sink.
fn dbg_prune(sc: &mut AsmScratch, src: usize, snk: usize) {
    let n = sc.n_out.len();
    for u in 0..n {
        let mut kept = 0usize;
        for t in 0..usize::from(sc.n_out[u]) {
            let e = sc.edges[u][t];
            if e.is_ref || e.w >= DBG_MIN_EDGE_WEIGHT {
                sc.edges[u][kept] = e;
                kept += 1;
            }
        }
        sc.n_out[u] = kept as u8;
    }
    // Reverse adjacency (CSR) of the kept edges.
    sc.rstart.clear();
    sc.rstart.resize(n + 1, 0);
    for u in 0..n {
        for t in 0..usize::from(sc.n_out[u]) {
            sc.rstart[sc.edges[u][t].to as usize + 1] += 1;
        }
    }
    for u in 0..n {
        sc.rstart[u + 1] += sc.rstart[u];
    }
    sc.radj.clear();
    sc.radj.resize(sc.rstart[n] as usize, 0);
    sc.cnt.clear();
    sc.cnt.extend(sc.rstart[..n].iter().map(|&x| x as usize));
    for u in 0..n {
        for t in 0..usize::from(sc.n_out[u]) {
            let v = sc.edges[u][t].to as usize;
            sc.radj[sc.cnt[v]] = u as u32;
            sc.cnt[v] += 1;
        }
    }
    sc.fwd.clear();
    sc.fwd.resize(n, false);
    sc.stack.clear();
    sc.fwd[src] = true;
    sc.stack.push((src as u32, 0));
    while let Some((u, _)) = sc.stack.pop() {
        for t in 0..usize::from(sc.n_out[u as usize]) {
            let v = sc.edges[u as usize][t].to as usize;
            if !sc.fwd[v] {
                sc.fwd[v] = true;
                sc.stack.push((v as u32, 0));
            }
        }
    }
    sc.rev.clear();
    sc.rev.resize(n, false);
    sc.rev[snk] = true;
    sc.stack.push((snk as u32, 0));
    while let Some((u, _)) = sc.stack.pop() {
        for t in sc.rstart[u as usize] as usize..sc.rstart[u as usize + 1] as usize {
            let v = sc.radj[t] as usize;
            if !sc.rev[v] {
                sc.rev[v] = true;
                sc.stack.push((v as u32, 0));
            }
        }
    }
    for u in 0..n {
        if sc.fwd[u] && sc.rev[u] {
            let mut kept = 0usize;
            for t in 0..usize::from(sc.n_out[u]) {
                let e = sc.edges[u][t];
                let v = e.to as usize;
                if sc.fwd[v] && sc.rev[v] {
                    sc.edges[u][kept] = e;
                    kept += 1;
                }
            }
            sc.n_out[u] = kept as u8;
        } else {
            sc.n_out[u] = 0;
        }
    }
}

/// Number of source-to-sink paths in the pruned DAG, saturating at `cap + 1`.
fn dbg_count_paths(sc: &mut AsmScratch, src: usize, snk: usize, cap: usize) -> usize {
    let n = sc.n_out.len();
    sc.cnt.clear();
    sc.cnt.resize(n, 0);
    sc.color.clear();
    sc.color.resize(n, 0);
    sc.stack.clear();
    sc.stack.push((src as u32, 0));
    sc.color[src] = 1;
    while let Some(&(u, ei)) = sc.stack.last() {
        let u = u as usize;
        if u == snk {
            sc.cnt[u] = 1;
            sc.color[u] = 2;
            sc.stack.pop();
            continue;
        }
        if (ei as usize) < usize::from(sc.n_out[u]) {
            sc.stack.last_mut().unwrap().1 += 1;
            let v = sc.edges[u][ei as usize].to as usize;
            if sc.color[v] == 0 {
                sc.color[v] = 1;
                sc.stack.push((v as u32, 0));
            }
        } else {
            let mut s = 0usize;
            for e in sc.out(u) {
                s = (s + sc.cnt[e.to as usize]).min(cap + 1);
            }
            sc.cnt[u] = s;
            sc.color[u] = 2;
            sc.stack.pop();
        }
    }
    sc.cnt[src]
}

/// All source-to-sink haplotypes with their bottleneck (minimum) edge weight.
fn dbg_enumerate_paths(
    sc: &AsmScratch,
    src: usize,
    snk: usize,
    ref_win: &[u8],
    k: usize,
) -> Vec<(i32, Vec<u8>)> {
    let mut out = Vec::new();
    let mut cur: Vec<u8> = ref_win[..k].to_vec();
    let mut stack: Vec<(usize, usize, i32)> = vec![(src, 0, i32::MAX)];
    while let Some(&(u, ei, mw)) = stack.last() {
        if u == snk {
            out.push((mw, cur.clone()));
            stack.pop();
            cur.pop();
            continue;
        }
        if let Some(e) = sc.out(u).get(ei) {
            stack.last_mut().unwrap().1 += 1;
            cur.push(sc.node_last[e.to as usize]);
            stack.push((e.to as usize, 0, mw.min(e.w)));
        } else {
            stack.pop();
            if !stack.is_empty() {
                cur.pop();
            }
        }
    }
    out
}

/// DeepVariant `DeBruijnGraph::Build` + `CandidateHaplotypes`: tries k from the first
/// repeat-free k up the ladder to 101, takes the first graph without a cycle, prunes it and
/// returns its haplotypes sorted lexicographically (REF included). Returns just `[ref_win]` when
/// no k works, the graph holds more than 256 paths, or REF is the only path.
#[cfg(test)]
fn assemble_haplotypes(
    ref_win: &[u8],
    reads: &[CompactRead],
    packed_pool: &[u8],
    r_lo: usize,
    r_hi: usize,
    w_start: u32,
    w_end: u32,
) -> Vec<Vec<u8>> {
    let mut sc = AsmScratch::default();
    assemble_haplotypes_with(
        &mut sc,
        ref_win,
        reads,
        packed_pool,
        r_lo,
        r_hi,
        w_start,
        w_end,
    )
}

#[allow(clippy::too_many_arguments)]
fn assemble_haplotypes_with(
    sc: &mut AsmScratch,
    ref_win: &[u8],
    reads: &[CompactRead],
    packed_pool: &[u8],
    r_lo: usize,
    r_hi: usize,
    w_start: u32,
    w_end: u32,
) -> Vec<Vec<u8>> {
    let only_ref = || vec![ref_win.to_vec()];
    let rlen = ref_win.len();
    if !(25..=DBG_MAX_REF_LEN).contains(&rlen) || ref_win.iter().any(|&b| base_to_2bit(b) >= 4) {
        return only_ref();
    }
    sc.ref2.clear();
    sc.ref2.extend(ref_win.iter().map(|&b| base_to_2bit(b)));
    sc.refp.clear();
    sc.refp.extend(sc.ref2.iter().map(|&c| c << 6));
    let max_k = DBG_MAX_K.min(rlen - 1);
    let Some(min_k) = dbg_min_k_with(sc, max_k) else {
        return only_ref();
    };
    collect_read_runs(sc, reads, packed_pool, r_lo, r_hi, w_start, w_end);
    // Each edge at k+1 comes from adjacent substrings of the reference
    // or a fixed quality-filtered read run. Taking both k-prefixes yields
    // an edge at k. A cycle therefore projects to a nonempty closed walk
    // (possibly a self-loop) at every smaller k. This holds *before* pruning.
    let mut last = (0, 0);
    let Some(k) = first_passing_k(min_k, max_k, |k| {
        last = (k, build_dbg(sc, k, ref_win, packed_pool));
        !dbg_has_cycle(sc)
    }) else {
        return only_ref();
    };
    let snk = if last.0 == k {
        last.1
    } else {
        build_dbg(sc, k, ref_win, packed_pool)
    };
    dbg_prune(sc, 0, snk);
    if dbg_count_paths(sc, 0, snk, DBG_MAX_NUM_PATHS) > DBG_MAX_NUM_PATHS {
        return only_ref();
    }
    let mut paths = dbg_enumerate_paths(sc, 0, snk, ref_win, k);
    if paths.len() > MAX_HAPLOTYPES {
        paths.sort_by(|a, b| {
            let (ar, br) = (a.1 == ref_win, b.1 == ref_win);
            br.cmp(&ar).then(b.0.cmp(&a.0)).then_with(|| a.1.cmp(&b.1))
        });
        paths.truncate(MAX_HAPLOTYPES);
    }
    let mut haps: Vec<Vec<u8>> = paths.into_iter().map(|p| p.1).collect();
    haps.sort_unstable();
    haps.dedup();
    if haps.len() > 1 { haps } else { only_ref() }
}

#[derive(Clone)]
struct ReadAln {
    score: i32,
    hap_start: usize,
    cig: Vec<CigOp>,
}

/// Number of nonzero bytes in `x` (branch-free SWAR).
#[inline]
fn nonzero_bytes(x: u64) -> usize {
    const LO7: u64 = 0x7F7F_7F7F_7F7F_7F7F;
    (((x & LO7).wrapping_add(LO7) | x) & !LO7).count_ones() as usize
}

/// Byte mismatches between `a` and `b` (`b.len() >= a.len()`). Exact when the result is
/// `<= limit`; otherwise some value `> limit` (counting stops at the first 16-byte block that
/// crosses it), which callers only compare against `limit`.
#[inline]
fn count_mismatches_capped(a: &[u8], b: &[u8], limit: usize) -> usize {
    let n = a.len();
    let b = &b[..n];
    let mut mm = 0usize;
    let (a16, a_rest) = a.as_chunks::<16>();
    let (b16, b_rest) = b.as_chunks::<16>();
    for (ca, cb) in a16.iter().zip(b16) {
        let x0 = u64::from_ne_bytes(ca[..8].try_into().unwrap())
            ^ u64::from_ne_bytes(cb[..8].try_into().unwrap());
        let x1 = u64::from_ne_bytes(ca[8..].try_into().unwrap())
            ^ u64::from_ne_bytes(cb[8..].try_into().unwrap());
        mm += nonzero_bytes(x0) + nonzero_bytes(x1);
        if mm > limit {
            return mm;
        }
    }
    for (x, y) in a_rest.iter().zip(b_rest) {
        mm += usize::from(x != y);
    }
    mm
}

/// Fast ungapped scan of `rseq` against `hap` around expected offset `est_p`
/// (checks `est_p` and right-shifted `est_p + delta` first, then `±64` window).
fn ungapped_scan_hap(rseq: &[u8], hap: &[u8], est_p: usize, delta_len: isize) -> (i32, usize, usize) {
    let l = rseq.len();
    let hlen = hap.len();
    const MATCH: i32 = 2;
    const MISMATCH: i32 = -4;
    if hlen < l {
        return (-100_000_000, 0, l);
    }
    let max_p = hlen - l;
    let mut best_mm = l;
    let mut best_pos = 0usize;
    let mut best_score = -100_000_000i32;

    let try_pos = |p: usize, best_mm: &mut usize, best_pos: &mut usize, best_score: &mut i32| -> bool {
        let mm = count_mismatches_capped(rseq, &hap[p..p + l], (*best_mm).min(l));
        if mm < *best_mm {
            *best_mm = mm;
            *best_pos = p;
            *best_score = (l - mm) as i32 * MATCH + mm as i32 * MISMATCH;
            return mm == 0;
        }
        false
    };

    if est_p <= max_p && try_pos(est_p, &mut best_mm, &mut best_pos, &mut best_score) {
        return (best_score, best_pos, 0);
    }
    if delta_len != 0 {
        let alt_p = est_p.saturating_add_signed(delta_len);
        if alt_p <= max_p
            && alt_p != est_p
            && try_pos(alt_p, &mut best_mm, &mut best_pos, &mut best_score)
        {
            return (best_score, best_pos, 0);
        }
    }
    let lo = est_p.saturating_sub(64).min(max_p);
    let hi = (est_p + 80).min(max_p);
    for p in lo..=hi {
        if p == est_p {
            continue;
        }
        if try_pos(p, &mut best_mm, &mut best_pos, &mut best_score) {
            return (best_score, best_pos, 0);
        }
    }
    if best_mm > 2 && (lo > 0 || hi < max_p) {
        for p in 0..lo {
            if try_pos(p, &mut best_mm, &mut best_pos, &mut best_score) {
                return (best_score, best_pos, 0);
            }
        }
        for p in (hi + 1)..=max_p {
            if try_pos(p, &mut best_mm, &mut best_pos, &mut best_score) {
                return (best_score, best_pos, 0);
            }
        }
    }
    (best_score, best_pos, best_mm)
}

/// Seed length of the fast-pass haplotype index (one 2-bit `u32` key).
const SEED_K: usize = 16;
/// A seeded scan with more candidate offsets than this runs the plain scan instead.
const SEED_MAX_CAND: usize = 256;
/// `fast_pos` marker: the read scored no fast-pass alignment on this haplotype and its exact
/// scan position is computed only if the read goes to Smith-Waterman.
const FAST_POS_DEFERRED: u32 = u32::MAX;

#[cfg(test)]
static SEED_BRANCHES: [std::sync::atomic::AtomicU64; 5] =
    [const { std::sync::atomic::AtomicU64::new(0) }; 5];

/// Test-only tally of seeded-scan branches: 0 exact via seeds, 1 deferred, 2 no usable seeds,
/// 3 too many candidates, 4 deferred position resolved.
#[inline]
fn seed_branch(_i: usize) {
    #[cfg(test)]
    SEED_BRANCHES[_i].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
}

#[inline]
fn seed_code(b: u8) -> Option<u32> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// 2-bit key of the `SEED_K` bases at `s`, or `None` if any is not `ACGT`.
#[inline]
fn seed_key(s: &[u8]) -> Option<u32> {
    s[..SEED_K]
        .iter()
        .try_fold(0u32, |k, &b| Some((k << 2) | seed_code(b)?))
}

/// Start positions of every all-`ACGT` `SEED_K`-mer of a padded haplotype: an open-addressing
/// table of key -> highest position, chained through `next` to lower positions.
struct SeedIndex {
    shift: u32,
    keys: Vec<u32>,
    heads: Vec<u32>,
    next: Vec<u32>,
}

impl SeedIndex {
    fn new(hap: &[u8]) -> Self {
        let npos = hap.len().saturating_sub(SEED_K - 1);
        let bits = (2 * npos.max(8)).next_power_of_two().trailing_zeros();
        let cap = 1usize << bits;
        let mut ix = SeedIndex {
            shift: 64 - bits,
            keys: vec![0; cap],
            heads: vec![u32::MAX; cap],
            next: vec![u32::MAX; npos],
        };
        let (mut key, mut run) = (0u32, 0usize);
        for (i, &b) in hap.iter().enumerate() {
            match seed_code(b) {
                Some(c) => {
                    key = (key << 2) | c;
                    run += 1;
                }
                None => run = 0,
            }
            if run >= SEED_K {
                let q = i + 1 - SEED_K;
                let mut sl = ix.home(key);
                while ix.heads[sl] != u32::MAX && ix.keys[sl] != key {
                    sl = (sl + 1) & (cap - 1);
                }
                ix.keys[sl] = key;
                ix.next[q] = ix.heads[sl];
                ix.heads[sl] = q as u32;
            }
        }
        ix
    }

    #[inline]
    fn home(&self, key: u32) -> usize {
        (u64::from(key).wrapping_mul(0x9E37_79B9_7F4A_7C15) >> self.shift) as usize
    }

    /// Highest position holding `key`, or `u32::MAX`.
    #[inline]
    fn first(&self, key: u32) -> u32 {
        let mut sl = self.home(key);
        loop {
            let h = self.heads[sl];
            if h == u32::MAX || self.keys[sl] == key {
                return h;
            }
            sl = (sl + 1) & (self.keys.len() - 1);
        }
    }
}

enum FastScan {
    /// `ungapped_scan_hap`'s position and mismatch count.
    Exact(usize, usize),
    /// `ungapped_scan_hap` would report more than 2 mismatches; position not computed.
    Deferred,
}

/// `ungapped_scan_hap` for the fast pass, which needs the position only when the best offset
/// has at most 2 mismatches. Offsets are tried in the same order under the same
/// strict-improvement rule, but after `est_p` and `alt_p` only seed candidates: with `t`
/// mismatches at the best offset so far, an offset with fewer than `b = min(t, 3)` leaves one
/// of `b` disjoint read segments exact, so the `SEED_K`-mer starting that segment hits the
/// haplotype index there. Every offset that can still improve, or that ends at <= 2
/// mismatches, is therefore visited.
fn ungapped_scan_hap_seeded(
    rseq: &[u8],
    hap: &[u8],
    idx: &mut Option<SeedIndex>,
    est_p: usize,
    delta_len: isize,
    cand: &mut Vec<usize>,
) -> FastScan {
    let l = rseq.len();
    let hlen = hap.len();
    let full = || {
        let (_, p, mm) = ungapped_scan_hap(rseq, hap, est_p, delta_len);
        FastScan::Exact(p, mm)
    };
    if hlen < l {
        return full();
    }
    let max_p = hlen - l;
    let mut best_mm = l;
    let mut best_pos = 0usize;
    let try_pos = |p: usize, best_mm: &mut usize, best_pos: &mut usize| -> bool {
        let mm = count_mismatches_capped(rseq, &hap[p..p + l], (*best_mm).min(l));
        if mm < *best_mm {
            *best_mm = mm;
            *best_pos = p;
            return mm == 0;
        }
        false
    };
    if est_p <= max_p && try_pos(est_p, &mut best_mm, &mut best_pos) {
        return FastScan::Exact(best_pos, 0);
    }
    if delta_len != 0 {
        let alt_p = est_p.saturating_add_signed(delta_len);
        if alt_p <= max_p && alt_p != est_p && try_pos(alt_p, &mut best_mm, &mut best_pos) {
            return FastScan::Exact(best_pos, 0);
        }
    }

    let b = best_mm.min(3);
    let seg = l / b;
    let mut keys = [0u32; 3];
    for (si, k) in keys.iter_mut().enumerate().take(b) {
        match (seg >= SEED_K).then(|| seed_key(&rseq[si * seg..])).flatten() {
            Some(v) => *k = v,
            None => {
                seed_branch(2);
                return full();
            }
        }
    }
    let ix = idx.get_or_insert_with(|| SeedIndex::new(hap));
    cand.clear();
    for (si, &k) in keys.iter().enumerate().take(b) {
        let off = si * seg;
        let mut q = ix.first(k);
        while q != u32::MAX {
            let qu = q as usize;
            if qu >= off && qu - off <= max_p {
                if cand.len() == SEED_MAX_CAND {
                    seed_branch(3);
                    return full();
                }
                cand.push(qu - off);
            }
            q = ix.next[qu];
        }
    }
    cand.sort_unstable();
    cand.dedup();

    let lo = est_p.saturating_sub(64).min(max_p);
    let hi = (est_p + 80).min(max_p);
    for &p in cand.iter().filter(|&&p| (lo..=hi).contains(&p) && p != est_p) {
        if try_pos(p, &mut best_mm, &mut best_pos) {
            return FastScan::Exact(best_pos, 0);
        }
    }
    if best_mm > 2 && (lo > 0 || hi < max_p) {
        let far = cand.iter().filter(|&&p| p < lo).chain(cand.iter().filter(|&&p| p > hi));
        for &p in far {
            if try_pos(p, &mut best_mm, &mut best_pos) {
                return FastScan::Exact(best_pos, 0);
            }
        }
    }
    if best_mm <= 2 {
        seed_branch(0);
        FastScan::Exact(best_pos, best_mm)
    } else {
        seed_branch(1);
        FastScan::Deferred
    }
}

// Upstream realigner aligner scores (`aln_match`, `aln_mismatch`, `aln_gap_open`,
// `aln_gap_extend`): a gap of length g costs `8 + (g - 1) * 2`.
const SW_MATCH: i32 = 4;
const SW_MISMATCH: i32 = -6;
const SW_GOPEN: i32 = -8;
const SW_GEXT: i32 = -2;
/// Upstream `realignment_similarity_threshold`.
const SW_SIMILARITY: f64 = 0.16934;
const SW_BAND_NARROW: usize = 24;
const SW_BAND_WIDE: usize = 64;
/// An INS/DEL/soft-clip longer than this (bp) in the original alignment, the haplotype's length
/// change, or the narrow result's clipping sends a read to the wide band.
const SW_WIDE_EVENT: usize = 16;

/// Upstream `FastPassAligner::CalculateSswAlignmentScoreThreshold` (at least 1).
fn sw_score_threshold(read_len: usize) -> i32 {
    let l = read_len as f64;
    let t = f64::from(SW_MATCH) * l * SW_SIMILARITY
        - f64::from(-SW_MISMATCH) * l * (1.0 - SW_SIMILARITY);
    if t < 1.0 { 1 } else { t as i32 }
}

#[derive(Clone)]
struct SwAln {
    aln: ReadAln,
    /// The traceback touched the band edge, so a wider band may score higher.
    edge_hit: bool,
    clipped: usize,
}

const _: () = assert!(
    SW_MATCH == bmb_simd::dv_sw::REALIGN_MATCH as i32
        && SW_MISMATCH == bmb_simd::dv_sw::REALIGN_MISMATCH as i32
        && SW_GOPEN == bmb_simd::dv_sw::REALIGN_GOPEN as i32
        && SW_GEXT == bmb_simd::dv_sw::REALIGN_GEXT as i32
        && SW_BAND_NARROW == bmb_simd::dv_sw::REALIGN_BAND_NARROW
        && SW_BAND_WIDE == bmb_simd::dv_sw::REALIGN_BAND_WIDE
);

/// Banded local (Smith-Waterman, affine-gap) alignment of `rseq` against `hap`, centred on hap
/// offset `center` with half-width `band`. Unaligned read ends become leading/trailing
/// insertions, which `compose_read_to_ref` turns into soft clips.
///
/// The DP fill runs in `bmb_simd::dv_sw::realign_sw_dp` (runtime-dispatched AVX2 on x86-64,
/// bit-identical to the portable i16 path).
fn banded_local_sw(
    rseq: &[u8],
    hap: &[u8],
    center: usize,
    band: usize,
    bt: &mut Vec<u8>,
) -> Option<SwAln> {
    const _: () = assert!(SW_MATCH * (MAX_READ_LEN as i32) < 1000);
    let l = rseq.len();
    let bw = 2 * band.min(SW_BAND_WIDE) + 1;
    let band = bw / 2;
    if l == 0 || hap.is_empty() {
        return None;
    }
    bt.clear();
    bt.resize(l * bw, 0);
    let (score, end_i, end_d) = bmb_simd::dv_sw::realign_sw_dp(rseq, hap, center, band, bt);
    if score < 1 {
        return None;
    }

    let mut rev: Vec<CigOp> = Vec::with_capacity(l + 8);
    let (mut i, mut d) = (end_i, end_d);
    let mut state = 0u8;
    let mut edge_hit = false;
    let (start_i, start_j) = loop {
        if d == 0 || d + 1 == bw {
            edge_hit = true;
        }
        let b = bt[i * bw + d];
        match state {
            0 => {
                rev.push(CigOp { len: 1, op: 0 });
                if b & 4 != 0 {
                    break (
                        i,
                        (center as i64 + i as i64 + d as i64 - band as i64) as usize,
                    );
                }
                i = i.checked_sub(1)?;
                state = bt[i * bw + d] & 3;
            }
            1 => {
                rev.push(CigOp { len: 1, op: 1 });
                i = i.checked_sub(1)?;
                d += 1;
                if d >= bw {
                    return None;
                }
                state = if b & 8 != 0 { 1 } else { bt[i * bw + d] & 3 };
            }
            _ => {
                rev.push(CigOp { len: 1, op: 2 });
                d = d.checked_sub(1)?;
                state = if b & 16 != 0 { 2 } else { bt[i * bw + d] & 3 };
            }
        }
    };
    rev.reverse();
    let lead = start_i;
    let trail = l - 1 - end_i;
    let mut raw = Vec::with_capacity(rev.len() + 2);
    raw.push(CigOp {
        len: lead as u32,
        op: 1,
    });
    raw.extend_from_slice(&rev);
    raw.push(CigOp {
        len: trail as u32,
        op: 1,
    });
    Some(SwAln {
        aln: ReadAln {
            score,
            hap_start: start_j,
            cig: compress_cigar(&raw),
        },
        edge_hit,
        clipped: lead + trail,
    })
}

/// Everything `align_read_sw` reads from a haplotype: the band flag, how far the widest band
/// (`center - 64 ..= center + read_len - 1 + 64`) runs off either end, and the bytes inside.
fn sw_band_key(hap: &[u8], center: usize, read_len: usize, wide: bool) -> (bool, i64, i64, &[u8]) {
    let lo = center as i64 - SW_BAND_WIDE as i64;
    let hi = (center + read_len + SW_BAND_WIDE) as i64;
    let hlen = hap.len() as i64;
    let a = lo.clamp(0, hlen);
    let b = hi.clamp(a, hlen);
    (wide, a - lo, hi - b, &hap[a as usize..b as usize])
}

/// Smith-Waterman fallback for a read without a fast-pass (<= 2 mismatch) alignment: ±24 band,
/// widened to ±64 for long events so 16-60 bp indels survive realignment.
fn align_read_sw(
    rseq: &[u8],
    hap: &[u8],
    center: usize,
    wide_hint: bool,
    bt: &mut Vec<u8>,
) -> Option<SwAln> {
    let narrow = if wide_hint {
        None
    } else {
        banded_local_sw(rseq, hap, center, SW_BAND_NARROW, bt)
    };
    if let Some(a) = &narrow
        && !a.edge_hit
        && a.clipped <= SW_WIDE_EVENT
    {
        return narrow;
    }
    match banded_local_sw(rseq, hap, center, SW_BAND_WIDE, bt) {
        Some(w) if narrow.as_ref().is_none_or(|n| w.aln.score >= n.aln.score) => Some(w),
        _ => narrow,
    }
}

fn compose_read_to_ref(
    pad_ref_start: u32,
    hap_to_ref: &[CigOp],
    hap_start: usize,
    rd_to_hap: &[CigOp],
) -> Option<(u32, u32, Vec<CigOp>)> {
    let mut hi = 0usize;
    let mut h_rem = hap_to_ref.first().map_or(0, |c| c.len);
    let mut rpos = pad_ref_start;
    let mut hpos = 0usize;
    while hpos < hap_start && hi < hap_to_ref.len() {
        let op = hap_to_ref[hi].op;
        if op == 0 {
            let step = (h_rem as usize).min(hap_start - hpos);
            rpos += step as u32;
            hpos += step;
            h_rem -= step as u32;
        } else if op == 1 {
            let step = (h_rem as usize).min(hap_start - hpos);
            hpos += step;
            h_rem -= step as u32;
        } else {
            rpos += h_rem;
            h_rem = 0;
        }
        if h_rem == 0 {
            hi += 1;
            if hi < hap_to_ref.len() {
                h_rem = hap_to_ref[hi].len;
            }
        }
    }
    if hpos != hap_start {
        return None;
    }

    let mut raw = Vec::with_capacity(16);
    let mut started_ref = false;
    let mut first_ref = rpos;
    let mut ri = 0usize;
    let mut r_rem = rd_to_hap.first().map_or(0, |c| c.len);
    while ri < rd_to_hap.len() {
        let rop = rd_to_hap[ri].op;
        if rop == 1 {
            raw.push(CigOp { len: r_rem, op: 1 });
            ri += 1;
            r_rem = rd_to_hap.get(ri).map_or(0, |c| c.len);
            continue;
        }
        while hi < hap_to_ref.len() && hap_to_ref[hi].op == 2 {
            if started_ref {
                raw.push(CigOp { len: h_rem, op: 2 });
            }
            rpos += h_rem;
            hi += 1;
            h_rem = hap_to_ref.get(hi).map_or(0, |c| c.len);
        }
        if hi >= hap_to_ref.len() {
            return None;
        }
        let hop = hap_to_ref[hi].op;
        let step = r_rem.min(h_rem);
        if rop == 0 && hop == 0 {
            if !started_ref {
                first_ref = rpos;
                started_ref = true;
            }
            raw.push(CigOp { len: step, op: 0 });
            rpos += step;
        } else if rop == 0 && hop == 1 {
            raw.push(CigOp { len: step, op: 1 });
        } else if rop == 2 && hop == 0 {
            if started_ref {
                raw.push(CigOp { len: step, op: 2 });
            }
            rpos += step;
        }
        r_rem -= step;
        h_rem -= step;
        if r_rem == 0 {
            ri += 1;
            r_rem = rd_to_hap.get(ri).map_or(0, |c| c.len);
        }
        if h_rem == 0 {
            hi += 1;
            h_rem = hap_to_ref.get(hi).map_or(0, |c| c.len);
        }
    }
    if !started_ref {
        return None;
    }
    let mut out_cig = compress_cigar(&raw);
    // Cancel adjacent I+D or D+I pairs emitted when a read with one indel length
    // aligns against a haplotype carrying a different indel length at the same site
    // (e.g. a 6D read aligned to an 8D haplotype composes as `2I 8D`, which must
    // collapse to `2M 6D` before left-alignment so pileup does not double-count DP
    // or emit a spurious wrong-anchor deletion alongside an insertion).
    loop {
        let mut changed = false;
        let mut next: Vec<CigOp> = Vec::with_capacity(out_cig.len());
        let mut i = 0usize;
        while i < out_cig.len() {
            if i + 1 < out_cig.len()
                && ((out_cig[i].op == 1 && out_cig[i + 1].op == 2)
                    || (out_cig[i].op == 2 && out_cig[i + 1].op == 1))
            {
                let a = out_cig[i];
                let b = out_cig[i + 1];
                let m = a.len.min(b.len);
                if a.op == 1 {
                    next.push(CigOp { len: m, op: 0 });
                    if a.len > m {
                        next.push(CigOp {
                            len: a.len - m,
                            op: 1,
                        });
                    } else if b.len > m {
                        next.push(CigOp {
                            len: b.len - m,
                            op: 2,
                        });
                    }
                } else {
                    if a.len > m {
                        next.push(CigOp {
                            len: a.len - m,
                            op: 2,
                        });
                    } else if b.len > m {
                        next.push(CigOp {
                            len: b.len - m,
                            op: 1,
                        });
                    }
                    next.push(CigOp { len: m, op: 0 });
                }
                changed = true;
                i += 2;
            } else {
                next.push(out_cig[i]);
                i += 1;
            }
        }
        out_cig = compress_cigar(&next);
        if !changed {
            break;
        }
    }
    if let Some(first) = out_cig.first_mut()
        && first.op == 1
    {
        first.op = 3;
    }
    if let Some(last) = out_cig.last_mut()
        && last.op == 1
    {
        last.op = 3;
    }
    while let Some(first) = out_cig.first()
        && first.op == 2
    {
        first_ref += first.len;
        out_cig.remove(0);
    }
    while let Some(last) = out_cig.last()
        && last.op == 2
    {
        rpos -= last.len;
        out_cig.pop();
    }
    if !out_cig.is_empty() && rpos > first_ref {
        Some((first_ref, rpos, out_cig))
    } else {
        None
    }
}

fn left_align_vec_cigar(pos: usize, seq: &[u8], refseq: &[u8], cig: &mut Vec<CigOp>) {
    if cig.len() <= 1 {
        return;
    }
    for _ in 0..2 {
        let mut rp = pos;
        let mut qp = 0usize;
        let mut k = 0usize;
        let mut shifted_any = false;
        while k < cig.len() {
            match cig[k].op {
                0 => {
                    rp += cig[k].len as usize;
                    qp += cig[k].len as usize;
                }
                1 => {
                    let ilen = cig[k].len as usize;
                    if k > 0 && cig[k - 1].op == 0 {
                        let mut shifted = 0u32;
                        while cig[k - 1].len > 1
                            && rp > 0
                            && qp > 0
                            && qp + ilen <= seq.len()
                            && rp <= refseq.len()
                            && seq[qp + ilen - 1] == refseq[rp - 1]
                            && seq[qp - 1] == refseq[rp - 1]
                        {
                            rp -= 1;
                            qp -= 1;
                            shifted += 1;
                            cig[k - 1].len -= 1;
                        }
                        if shifted > 0 {
                            shifted_any = true;
                            if k + 1 < cig.len() && cig[k + 1].op == 0 {
                                cig[k + 1].len += shifted;
                            } else {
                                cig.insert(k + 1, CigOp { len: shifted, op: 0 });
                            }
                        }
                    }
                    qp += ilen;
                }
                2 => {
                    let dlen = cig[k].len as usize;
                    if k > 0 && cig[k - 1].op == 0 {
                        let mut shifted = 0u32;
                        while cig[k - 1].len > 1
                            && rp > 0
                            && qp > 0
                            && rp + dlen <= refseq.len()
                            && refseq[rp + dlen - 1] == refseq[rp - 1]
                            && seq[qp - 1] == refseq[rp - 1]
                        {
                            rp -= 1;
                            qp -= 1;
                            shifted += 1;
                            cig[k - 1].len -= 1;
                        }
                        if shifted > 0 {
                            shifted_any = true;
                            if k + 1 < cig.len() && cig[k + 1].op == 0 {
                                cig[k + 1].len += shifted;
                            } else {
                                cig.insert(k + 1, CigOp { len: shifted, op: 0 });
                            }
                        }
                    }
                    rp += dlen;
                }
                3 => qp += cig[k].len as usize,
                4 => rp += cig[k].len as usize,
                _ => {}
            }
            k += 1;
        }
        if !shifted_any {
            break;
        }
        *cig = compress_cigar(cig);
    }
}

#[derive(Hash, PartialEq, Eq, Clone)]
struct IndelKey {
    pos: u32,
    len: i16,
    /// Read base at the anchor (`prev_base` in upstream `MakeIndelReadAllele`).
    anchor: u8,
    seq: Vec<u8>,
}

/// DeepVariant `AlleleCounter::MakeIndelReadAllele` validity for the INS (1), DEL (2) or
/// SOFT_CLIP (3) CIGAR word `cw` starting at read offset `qpos` / reference position `rpos`.
/// Returns the anchor ("previous") base the allele is keyed on (the read's base before the op,
/// or the reference base when the op starts the read), or `None` when upstream skips the allele
/// (no or non-ACGT anchor, non-ACGT inserted/clipped/deleted bases, deletion off the contig) or
/// the indel exceeds `MAX_INDEL_LEN`. A valid allele also supersedes the match base at the anchor.
pub(crate) fn indel_allele_anchor(
    pslice: &[u8],
    qpos: usize,
    rpos: u32,
    cw: u32,
    refseq: &[u8],
) -> Option<u8> {
    let len = (cw >> 4) as usize;
    let op = cw & 0xF;
    if len == 0 || rpos == 0 || rpos as usize > refseq.len() {
        return None;
    }
    let prev = if qpos > 0 {
        unpack_base_ascii(*pslice.get(qpos - 1)?)
    } else {
        refseq[rpos as usize - 1].to_ascii_uppercase()
    };
    if base_to_2bit(prev) >= 4 {
        return None;
    }
    match op {
        1 | 3 => {
            if op == 1 && len > MAX_INDEL_LEN {
                return None;
            }
            if pslice.get(qpos..qpos + len)?.contains(&0x3F) {
                return None;
            }
        }
        2 => {
            if len > MAX_INDEL_LEN {
                return None;
            }
            let r = refseq.get(rpos as usize..rpos as usize + len)?;
            if r.iter().any(|&b| base_to_2bit(b) >= 4) {
                return None;
            }
        }
        _ => return None,
    }
    Some(prev)
}

/// Whether the match block ending at read offset `qpos_end` / reference `rpos_end` has its last
/// base superseded by an allele from the next CIGAR word (upstream `AddReadAlleles`).
#[inline]
pub(crate) fn match_end_superseded(
    pslice: &[u8],
    cig: &[u32],
    next_ci: usize,
    qpos_end: usize,
    rpos_end: u32,
    refseq: &[u8],
) -> bool {
    cig.get(next_ci).is_some_and(|&ncw| {
        matches!(ncw & 0xF, 1..=3)
            && indel_allele_anchor(pslice, qpos_end, rpos_end, ncw, refseq).is_some()
    })
}

// ---------------- VARIANT_READS window selector (DeepVariant `window_selector.cc`) ----------------

const WS_MIN_MAPQ: u8 = 20;
const WS_MIN_BQ: u8 = 20;
const WS_MIN_ALLELE_SUPPORT: u32 = 2;
const WS_MIN_SUPPORTING_READS: u32 = 2;
const WS_MAX_SUPPORTING_READS: u32 = 300;
const WS_MIN_WINDOWS_DISTANCE: u32 = 80;
const WS_MAX_WINDOW_SIZE: u32 = 1000;

/// Reference positions in `[s_lo, s_hi)` selected for local assembly by upstream
/// `VariantReadsWindowSelectorCandidates` + `_variant_reads_threshold_selector`.
///
/// An allele counter over reads with `MQ >= 20` (alleles below BQ 20 are low quality and not
/// counted) tallies SNPs per base, and INS / DEL / soft-clip alleles per `(anchor, prev_base +
/// bases)`. Every allele seen in at least 2 reads adds its count to its SNP position,
/// `[i + 1 - L, i + L + 1)` for an L bp insertion or soft clip anchored at `i`, or
/// `[i + 1, i + L + 1)` for an L bp deletion. Positions whose total lies in `[2, 300]` are kept.
fn variant_reads_hot_positions(
    reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
    s_lo: u32,
    s_hi: u32,
) -> Vec<u32> {
    let clen = refseq.len() as u32;
    let s_hi = s_hi.min(clen);
    // Indel / soft-clip alleles anchored up to a read length (plus an indel) outside the
    // stripe can spread into it.
    let margin = (MAX_READ_LEN + MAX_INDEL_LEN + 2) as u32;
    // A read adds counts only within `[pos - MAX_INDEL_LEN - 1, end_pos + MAX_INDEL_LEN + 1)`
    // (SNPs, deletions and soft clips stay within a base of the read, an insertion spreads its
    // length either way), so positions outside the visited reads' reach count 0: narrow the
    // stripe to it. The visited read set only shrinks by reads that reach nothing inside.
    let reach = (MAX_INDEL_LEN + 2) as u32;
    let Some((f_lo, f_hi)) = reads_footprint(
        reads,
        s_lo.saturating_sub(margin),
        (s_hi + margin).min(clen),
    ) else {
        return Vec::new();
    };
    variant_reads_hot_in(
        reads,
        packed_pool,
        cig_pool,
        refseq,
        s_lo.max(f_lo.saturating_sub(reach)),
        s_hi.min(f_hi + reach),
    )
}

/// `variant_reads_hot_positions` over exactly `[s_lo, s_hi)`.
fn variant_reads_hot_in(
    reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
    s_lo: u32,
    s_hi: u32,
) -> Vec<u32> {
    let clen = refseq.len() as u32;
    let s_hi = s_hi.min(clen);
    if s_lo >= s_hi {
        return Vec::new();
    }
    let margin = (MAX_READ_LEN + MAX_INDEL_LEN + 2) as u32;
    let e_lo = s_lo.saturating_sub(margin);
    let e_hi = (s_hi + margin).min(clen);
    // Fine stripes reuse this thread's buffers (fresh multi-MB allocations page-fault).
    let (mut ref2, mut snp) = EV_SCRATCH.with_borrow_mut(std::mem::take);
    ref2.clear();
    ref2.extend(refseq[e_lo as usize..e_hi as usize].iter().map(|&b| base_to_2bit(b)));
    snp.clear();
    snp.resize(ref2.len(), [0u8; 4]);
    // Key: (anchor, [op, prev_base, inserted/clipped bases | deletion length LE u16]).
    let mut other: HashMap<(u32, Vec<u8>), u32, FastBuild> = HashMap::default();

    let q_lo = e_lo.saturating_sub(READ_LOOKBACK);
    let r_lo = reads.partition_point(|r| r.pos < q_lo);
    let r_hi = r_lo + reads[r_lo..].partition_point(|r| r.pos < e_hi);
    for rd in &reads[r_lo..r_hi] {
        if rd.mq < WS_MIN_MAPQ || rd.end_pos <= e_lo {
            continue;
        }
        let slen = rd.seq_len as usize;
        let pslice = &packed_pool[rd.seq_off as usize..rd.seq_off as usize + slen];
        let cig = &cig_pool[rd.cig_off as usize..rd.cig_off as usize + rd.n_cig as usize];
        let (mut rpos, mut qpos) = (rd.pos, 0usize);
        for (ci, &cw) in cig.iter().enumerate() {
            let len = (cw >> 4) as usize;
            match cw & 0xF {
                0 => {
                    let superseded = len > 0
                        && match_end_superseded(
                            pslice,
                            cig,
                            ci + 1,
                            qpos + len,
                            rpos + len as u32,
                            refseq,
                        );
                    let m_end = if superseded { len - 1 } else { len };
                    let i0 = e_lo.saturating_sub(rpos) as usize;
                    let i1 = (e_hi.saturating_sub(rpos) as usize).min(m_end);
                    if i0 < i1 {
                        let o0 = (rpos as usize + i0) - e_lo as usize;
                        let n = i1 - i0;
                        for ((&v, &rb), cnt) in pslice[qpos + i0..qpos + i1]
                            .iter()
                            .zip(&ref2[o0..o0 + n])
                            .zip(&mut snp[o0..o0 + n])
                        {
                            if v == 0x3F || (v & 0x3F) < WS_MIN_BQ {
                                continue;
                            }
                            let bi = v >> 6;
                            if rb < 4 && bi != rb {
                                let c = &mut cnt[usize::from(bi)];
                                *c = c.saturating_add(1);
                            }
                        }
                    }
                    rpos += len as u32;
                    qpos += len;
                }
                1 => {
                    if let Some(prev) = indel_allele_anchor(pslice, qpos, rpos, cw, refseq) {
                        let anchor = rpos - 1;
                        let s = &pslice[qpos..qpos + len];
                        let bsum: u32 = s.iter().map(|&v| u32::from(unpack_bq(v))).sum();
                        if anchor >= e_lo
                            && anchor < e_hi
                            && bsum >= u32::from(WS_MIN_BQ) * len as u32
                        {
                            let mut key = Vec::with_capacity(len + 2);
                            key.push(1u8);
                            key.push(prev);
                            key.extend(s.iter().map(|&v| unpack_base_ascii(v)));
                            *other.entry((anchor, key)).or_insert(0) += 1;
                        }
                    }
                    qpos += len;
                }
                3 => {
                    // Upstream `AlleleCounter`: every SOFT_CLIP at `anchor` shares a single
                    // canonical key ("SOFT_CLIP"), so soft-clipped reads of varying lengths
                    // covering a 16-50 bp insertion sum together to open a realigner window.
                    if indel_allele_anchor(pslice, qpos, rpos, cw, refseq).is_some() {
                        let anchor = rpos - 1;
                        let s = &pslice[qpos..qpos + len];
                        let bsum: u32 = s.iter().map(|&v| u32::from(unpack_bq(v))).sum();
                        if anchor >= e_lo
                            && anchor < e_hi
                            && bsum >= u32::from(WS_MIN_BQ) * len as u32
                        {
                            *other.entry((anchor, vec![3u8])).or_insert(0) += 1;
                        }
                    }
                    qpos += len;
                }
                2 => {
                    if let Some(prev) = indel_allele_anchor(pslice, qpos, rpos, cw, refseq) {
                        let anchor = rpos - 1;
                        if anchor >= e_lo && anchor < e_hi {
                            let key = vec![2u8, prev, (len & 0xFF) as u8, (len >> 8) as u8];
                            *other.entry((anchor, key)).or_insert(0) += 1;
                        }
                    }
                    rpos += len as u32;
                }
                4 => rpos += len as u32,
                _ => {}
            }
        }
    }

    let mut counts = vec![0u32; (s_hi - s_lo) as usize];
    for p in s_lo..s_hi {
        for &c in &snp[(p - e_lo) as usize] {
            // A saturated (>= 255 read) allele alone exceeds the window maximum.
            let c = if c == u8::MAX {
                WS_MAX_SUPPORTING_READS + 1
            } else {
                u32::from(c)
            };
            if c >= WS_MIN_ALLELE_SUPPORT {
                counts[(p - s_lo) as usize] += c;
            }
        }
    }
    for ((anchor, key), c) in other {
        if c < WS_MIN_ALLELE_SUPPORT {
            continue;
        }
        let i = i64::from(anchor);
        let (start, end) = if key[0] == 2 {
            let l = i64::from(key[2]) | (i64::from(key[3]) << 8);
            (i + 1, i + l + 1)
        } else if key[0] == 3 {
            (i, i + 2)
        } else {
            let l = (key.len() - 2) as i64;
            (i + 1 - l, i + l + 1)
        };
        let a = start.max(i64::from(s_lo));
        let b = end.min(i64::from(s_hi));
        for p in a..b {
            counts[(p - i64::from(s_lo)) as usize] += c;
        }
    }
    if ref2.len() <= SCRATCH_KEEP_BP {
        EV_SCRATCH.with_borrow_mut(|b| *b = (ref2, snp));
    }
    counts
        .iter()
        .enumerate()
        .filter(|&(_, &c)| (WS_MIN_SUPPORTING_READS..=WS_MAX_SUPPORTING_READS).contains(&c))
        .map(|(i, _)| s_lo + i as u32)
        .collect()
}

/// `[min pos, max end_pos)` of the reads a stripe pass over `[lo, hi)` visits (start in
/// `[lo - READ_LOOKBACK, hi)`, end after `lo`), or `None` when there are none.
fn reads_footprint(reads: &[CompactRead], lo: u32, hi: u32) -> Option<(u32, u32)> {
    let q_lo = lo.saturating_sub(READ_LOOKBACK);
    let r_lo = reads.partition_point(|r| r.pos < q_lo);
    let r_hi = r_lo + reads[r_lo..].partition_point(|r| r.pos < hi);
    let mut fp: Option<(u32, u32)> = None;
    // Reads are sorted by `pos`, so the first visited read has the smallest start.
    for rd in reads[r_lo..r_hi].iter().filter(|r| r.end_pos > lo) {
        fp = Some(fp.map_or((rd.pos, rd.end_pos), |(a, b)| (a, b.max(rd.end_pos))));
    }
    fp
}

/// `ev` / `pile` stripe width when no read spans more than `READ_LOOKBACK` bp: many stripes per
/// contig keep every prep thread busy and a stripe's pileup cache-resident. A multiple of
/// `PARTITION_BP`, so the pileup halo's upper edge (which misses a read starting right there
/// with a leading clip) never shares a VAF-context tile with the stripe's sites.
const PREP_STRIPE_BP: u32 = 128_000;
/// Stripe width when some read spans more than `READ_LOOKBACK` bp. A stripe misses such a read
/// at its lower edge, so the stripes keep their original 4 Mbp boundaries.
const WIDE_STRIPE_BP: u32 = 4_000_000;
const _: () = assert!(
    PREP_STRIPE_BP.is_multiple_of(PARTITION_BP) && WIDE_STRIPE_BP.is_multiple_of(PARTITION_BP)
);

/// Stripe width for a pass over `reads`: fine unless a read outspans the look-back.
pub(crate) fn stripe_width(reads: &[CompactRead]) -> u32 {
    let max_span = reads
        .par_iter()
        .map(|r| r.end_pos.saturating_sub(r.pos))
        .max()
        .unwrap_or(0);
    if max_span <= READ_LOOKBACK {
        PREP_STRIPE_BP
    } else {
        WIDE_STRIPE_BP
    }
}

/// `f(lo, hi)` over consecutive `width` bp stripes of `[0, clen)`, in parallel, in order.
pub(crate) fn map_stripes<T: Send>(clen: u32, width: u32, f: impl Fn(u32, u32) -> T + Sync) -> Vec<T> {
    (0..clen.div_ceil(width).max(1))
        .into_par_iter()
        .map(|st| {
            let lo = st * width;
            f(lo, (lo + width).min(clen))
        })
        .collect()
}

/// Upstream `_candidates_to_windows` + `max_window_size`: positions closer than 160 bp chain into
/// one window `[first - 80, last + 80)`; windows over 1000 bp are skipped.
fn build_windows(hot: &[u32], clen: u32) -> Vec<(u32, u32)> {
    let mut out = Vec::new();
    let Some((&first, rest)) = hot.split_first() else {
        return out;
    };
    let emit = |s: u32, e: u32, out: &mut Vec<(u32, u32)>| {
        let ws = s.saturating_sub(WS_MIN_WINDOWS_DISTANCE);
        let we = (e + WS_MIN_WINDOWS_DISTANCE).min(clen);
        if we > ws && we - ws <= WS_MAX_WINDOW_SIZE {
            out.push((ws, we));
        }
    };
    let (mut start, mut end) = (first, first);
    for &p in rest {
        if p > end + 2 * WS_MIN_WINDOWS_DISTANCE {
            emit(start, end, &mut out);
            start = p;
        }
        end = p;
    }
    emit(start, end, &mut out);
    out
}

// ---------------- Read-to-haplotype realignment (DeepVariant `fast_pass_aligner.cc`) ----------------

/// Reference flank (bp) added on each side of a window for assembly.
const REALIGN_FLANK: u32 = 20;
/// Minimum reference padding (bp) around haplotypes for read alignment; it is widened to the
/// assigned reads' span plus upstream's 20 bp `_REF_ALIGN_MARGIN`.
const REALIGN_PAD: usize = 160;
const REALIGN_MARGIN: usize = 20;
/// Windows overlapped by more reads are not realigned (upstream `max_reads_per_partition`).
const REALIGN_MAX_READS: usize = 1500;
/// Upstream `max_num_mismatches` for the ungapped fast pass.
const FAST_PASS_MAX_MISMATCHES: usize = 2;
/// CPU switch: when `false`, windows whose overlapping reads carry no INS/DEL/soft-clip are not
/// assembled. Their reads already align ungapped to REF and to every SNP haplotype at the same
/// offset, so realigning them changes almost nothing; upstream does realign them, which can
/// soft-clip mismatch-dense read ends.
const ASSEMBLE_UNGAPPED_WINDOWS: bool = false;

struct RealignUpdate {
    read_idx: usize,
    new_pos: u32,
    new_end: u32,
    cig: Vec<CigOp>,
}

/// Upstream `FastPassAligner::GetBestReadAlignment` over haplotypes ordered by ascending total
/// haplotype score: a strictly higher read score wins, and an exact tie goes to a non-reference
/// haplotype, so the later (better-supported) ALT haplotype beats REF and weaker ALTs.
fn choose_best_haplotype(
    order: &[usize],
    ref_idx: Option<usize>,
    score: impl Fn(usize) -> i32,
) -> Option<usize> {
    let mut best = 0i32;
    let mut found = None;
    for &h in order {
        let s = score(h);
        if s > best || (best > 0 && s == best && Some(h) != ref_idx) {
            best = s;
            found = Some(h);
        }
    }
    found
}

#[inline]
fn decode_read(rd: &CompactRead, packed_pool: &[u8], buf: &mut [u8; MAX_READ_LEN]) -> usize {
    let slen = rd.seq_len as usize;
    let pslice = &packed_pool[rd.seq_off as usize..rd.seq_off as usize + slen];
    for (dst, &v) in buf.iter_mut().zip(pslice) {
        *dst = unpack_base_ascii(v);
    }
    slen
}

/// Realign the reads assigned to one assembled window (`ws..we` plus `REALIGN_FLANK`).
#[allow(clippy::too_many_arguments)]
fn realign_window(
    ws: u32,
    we: u32,
    haps: &[Vec<u8>],
    ids: &[usize],
    reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
) -> Vec<RealignUpdate> {
    let mut out = Vec::new();
    if ids.is_empty() || haps.len() < 2 {
        return out;
    }
    let clen = refseq.len();
    let ref_start = (ws - REALIGN_FLANK) as usize;
    let ref_end = (we + REALIGN_FLANK) as usize;
    let ref_win = &refseq[ref_start..ref_end];
    let min_pos = ids
        .iter()
        .map(|&i| reads[i].pos as usize)
        .min()
        .unwrap_or(ref_start);
    let max_end = ids
        .iter()
        .map(|&i| reads[i].end_pos as usize)
        .max()
        .unwrap_or(ref_end);
    let pad_ref_start = ref_start
        .saturating_sub(REALIGN_PAD)
        .min(min_pos.saturating_sub(REALIGN_MARGIN));
    let pad_ref_end = (ref_end + REALIGN_PAD)
        .max(max_end + REALIGN_MARGIN)
        .min(clen);
    let lpad = &refseq[pad_ref_start..ref_start];
    let rpad = &refseq[ref_end..pad_ref_end];

    let n = haps.len();
    let mut padded: Vec<Vec<u8>> = Vec::with_capacity(n);
    for h in haps {
        let mut ph = Vec::with_capacity(lpad.len() + h.len() + rpad.len());
        ph.extend_from_slice(lpad);
        ph.extend_from_slice(h);
        ph.extend_from_slice(rpad);
        padded.push(ph);
    }
    // Haplotype-to-padded-reference CIGARs, aligned only for haplotypes some read lands on.
    let mut hap_cigs: Vec<Option<Vec<CigOp>>> = vec![None; n];
    let hap_cig = |h: usize| {
        let mid = align_hap_to_ref(ref_win, &haps[h]);
        let mut full = Vec::with_capacity(mid.len() + 2);
        full.push(CigOp {
            len: lpad.len() as u32,
            op: 0,
        });
        full.extend_from_slice(&mid);
        full.push(CigOp {
            len: rpad.len() as u32,
            op: 0,
        });
        compress_cigar(&full)
    };
    let ref_idx = haps.iter().position(|h| h.as_slice() == ref_win);
    let ref_pad_len = (lpad.len() + ref_win.len() + rpad.len()) as isize;
    let mid_lo = lpad.len();

    // Fast pass: ungapped (<= 2 mismatch) alignment of every read to every haplotype.
    let mut rseq_buf = [0u8; MAX_READ_LEN];
    let mut scanned: Vec<(usize, bool, usize)> = Vec::with_capacity(ids.len());
    let mut seed_idx: Vec<Option<SeedIndex>> = (0..n).map(|_| None).collect();
    let mut cand: Vec<usize> = Vec::new();
    let mut fast_score: Vec<i32> = Vec::with_capacity(ids.len() * n);
    let mut fast_pos: Vec<u32> = Vec::with_capacity(ids.len() * n);
    let mut hap_score = vec![0i64; n];
    let mut cov: Vec<Vec<i32>> = haps.iter().map(|h| vec![0i32; h.len() + 1]).collect();
    for &ri in ids {
        let rd = &reads[ri];
        let slen = rd.seq_len as usize;
        if slen == 0 || slen > MAX_READ_LEN {
            continue;
        }
        decode_read(rd, packed_pool, &mut rseq_buf);
        let rseq = &rseq_buf[..slen];
        let cig0 = &cig_pool[rd.cig_off as usize..rd.cig_off as usize + rd.n_cig as usize];
        let lead_clip = if !cig0.is_empty() && (cig0[0] & 0xF) == 3 {
            (cig0[0] >> 4) as usize
        } else {
            0
        };
        let est_p = (rd.pos as usize)
            .saturating_sub(lead_clip)
            .saturating_sub(pad_ref_start);
        for h in 0..n {
            let ph = &padded[h];
            let delta = ph.len() as isize - ref_pad_len;
            let seeded =
                ungapped_scan_hap_seeded(rseq, ph, &mut seed_idx[h], est_p, delta, &mut cand);
            let (up, umm) = match seeded {
                FastScan::Exact(p, mm) => (p, mm),
                FastScan::Deferred => (FAST_POS_DEFERRED as usize, usize::MAX),
            };
            fast_pos.push(up as u32);
            if umm <= FAST_PASS_MAX_MISMATCHES && ph.len() >= slen {
                let sc = SW_MATCH * (slen - umm) as i32 + SW_MISMATCH * umm as i32;
                fast_score.push(sc);
                hap_score[h] += i64::from(sc);
                let mid_hi = mid_lo + haps[h].len();
                let (a, b) = (up.max(mid_lo), (up + slen).min(mid_hi));
                if a < b {
                    cov[h][a - mid_lo] += 1;
                    cov[h][b - mid_lo] -= 1;
                }
            } else {
                fast_score.push(0);
            }
        }
        let cig = &cig_pool[rd.cig_off as usize..rd.cig_off as usize + rd.n_cig as usize];
        let wide_hint = cig
            .iter()
            .any(|&cw| matches!(cw & 0xF, 1..=3) && (cw >> 4) as usize > SW_WIDE_EVENT);
        scanned.push((ri, wide_hint, est_p));
    }
    // An ALT haplotype with any middle base left uncovered by fast-pass reads gets score 0
    // and its read alignments are void (upstream `FastAlignReadsToHaplotype`).
    for h in 0..n {
        if Some(h) == ref_idx || hap_score[h] == 0 {
            continue;
        }
        let mut run = 0i32;
        if cov[h][..haps[h].len()].iter().any(|&dlt| {
            run += dlt;
            run <= 0
        }) {
            hap_score[h] = 0;
        }
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&h| (hap_score[h], h));
    let ref_len_haps: Vec<bool> = haps
        .iter()
        .map(|h| h.len().abs_diff(ref_win.len()) > SW_WIDE_EVENT)
        .collect();

    let mut bt: Vec<u8> = Vec::new();
    for (k, &(ri, wide_hint, est_p)) in scanned.iter().enumerate() {
        let base = k * n;
        let rd = &reads[ri];
        let slen = decode_read(rd, packed_pool, &mut rseq_buf);
        let rseq = &rseq_buf[..slen];
        let fast = choose_best_haplotype(&order, ref_idx, |h| {
            if hap_score[h] != 0 {
                fast_score[base + h]
            } else {
                0
            }
        });
        let (best_h, aln) = if let Some(h) = fast {
            (
                h,
                ReadAln {
                    score: fast_score[base + h],
                    hap_start: fast_pos[base + h] as usize,
                    cig: vec![CigOp {
                        len: slen as u32,
                        op: 0,
                    }],
                },
            )
        } else {
            let thr = sw_score_threshold(slen);
            for h in 0..n {
                if hap_score[h] != 0 && fast_pos[base + h] == FAST_POS_DEFERRED {
                    seed_branch(4);
                    let ph = &padded[h];
                    let delta = ph.len() as isize - ref_pad_len;
                    fast_pos[base + h] = ungapped_scan_hap(rseq, ph, est_p, delta).1 as u32;
                }
            }
            let mut sw: Vec<Option<SwAln>> = (0..n).map(|_| None).collect();
            for h in 0..n {
                if hap_score[h] == 0 {
                    continue;
                }
                let center = fast_pos[base + h] as usize;
                let wide = wide_hint || ref_len_haps[h];
                let key = sw_band_key(&padded[h], center, slen, wide);
                // Haplotypes that present the same bytes over the widest band give the same
                // alignment, shifted by the difference in centre.
                let same = (0..h).find(|&g| {
                    hap_score[g] != 0
                        && sw_band_key(
                            &padded[g],
                            fast_pos[base + g] as usize,
                            slen,
                            wide_hint || ref_len_haps[g],
                        ) == key
                });
                sw[h] = if let Some(g) = same {
                    sw[g].clone().map(|mut a| {
                        a.aln.hap_start = a.aln.hap_start + center - fast_pos[base + g] as usize;
                        a
                    })
                } else {
                    align_read_sw(rseq, &padded[h], center, wide, &mut bt)
                        .filter(|a| a.aln.score >= thr)
                };
            }
            let Some(h) = choose_best_haplotype(&order, ref_idx, |h| {
                sw[h].as_ref().map_or(0, |a| a.aln.score)
            }) else {
                continue;
            };
            let Some(a) = sw[h].take() else { continue };
            (h, a.aln)
        };
        let _ = aln.score;
        let Some((new_pos, new_end, mut new_cig)) = compose_read_to_ref(
            pad_ref_start as u32,
            hap_cigs[best_h].get_or_insert_with(|| hap_cig(best_h)),
            aln.hap_start,
            &aln.cig,
        ) else {
            continue;
        };
        left_align_vec_cigar(new_pos as usize, rseq, refseq, &mut new_cig);
        let orig = &cig_pool[rd.cig_off as usize..rd.cig_off as usize + rd.n_cig as usize];
        let unchanged = new_pos == rd.pos
            && new_cig.len() == orig.len()
            && new_cig
                .iter()
                .zip(orig)
                .all(|(c, &w)| (c.len << 4) | u32::from(c.op) == w);
        if !unchanged {
            out.push(RealignUpdate {
                read_idx: ri,
                new_pos,
                new_end,
                cig: new_cig,
            });
        }
    }
    out
}

/// Assemble every window, assign each read to its maximally overlapping assembled window
/// (upstream `assign_reads_to_assembled_regions`; the first window wins ties) and realign.
/// Returns the alignment updates and the number of assembled windows.
fn realign_windows(
    windows: &[(u32, u32)],
    reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
) -> (Vec<RealignUpdate>, usize) {
    let clen = refseq.len() as u32;
    let assembled: Vec<(u32, u32, Vec<Vec<u8>>)> = windows
        .par_iter()
        .map_init(AsmScratch::default, |sc, &(ws, we)| {
            if ws < REALIGN_FLANK || we + REALIGN_FLANK > clen {
                return None;
            }
            let r_lo = reads.partition_point(|r| r.pos < ws.saturating_sub(READ_LOOKBACK));
            let r_hi = r_lo + reads[r_lo..].partition_point(|r| r.pos < we);
            let mut n_ovl = 0usize;
            let mut gapped = ASSEMBLE_UNGAPPED_WINDOWS;
            for rd in &reads[r_lo..r_hi] {
                if rd.end_pos <= ws {
                    continue;
                }
                n_ovl += 1;
                if !gapped {
                    let cig =
                        &cig_pool[rd.cig_off as usize..rd.cig_off as usize + rd.n_cig as usize];
                    gapped = cig.iter().any(|&cw| matches!(cw & 0xF, 1..=3));
                }
            }
            if !(2..=REALIGN_MAX_READS).contains(&n_ovl) || !gapped {
                return None;
            }
            let ref_win = &refseq[(ws - REALIGN_FLANK) as usize..(we + REALIGN_FLANK) as usize];
            let haps =
                assemble_haplotypes_with(sc, ref_win, reads, packed_pool, r_lo, r_hi, ws, we);
            (haps.len() > 1).then_some((ws, we, haps))
        })
        .flatten()
        .collect();

    let mut assigned: Vec<Vec<usize>> = vec![Vec::new(); assembled.len()];
    let mut j0 = 0usize;
    for (ri, rd) in reads.iter().enumerate() {
        while j0 < assembled.len() && assembled[j0].1 <= rd.pos {
            j0 += 1;
        }
        let mut best: Option<(u32, usize)> = None;
        let mut j = j0;
        while j < assembled.len() && assembled[j].0 < rd.end_pos {
            let (ws, we) = (assembled[j].0, assembled[j].1);
            let ov = we.min(rd.end_pos).saturating_sub(ws.max(rd.pos));
            if ov > 0 && best.is_none_or(|(b, _)| ov > b) {
                best = Some((ov, j));
            }
            j += 1;
        }
        if let Some((_, j)) = best {
            assigned[j].push(ri);
        }
    }

    let updates = assembled
        .par_iter()
        .zip(assigned.par_iter())
        .flat_map_iter(|((ws, we, haps), ids)| {
            realign_window(*ws, *we, haps, ids, reads, packed_pool, cig_pool, refseq)
        })
        .collect();
    (updates, assembled.len())
}

/// Apply de-duplicated local realignment updates to `reads` and `cig_pool` in place.
fn apply_realign_updates(
    updates: Vec<RealignUpdate>,
    reads: &mut [CompactRead],
    cig_pool: &mut Vec<u32>,
) -> usize {
    let mut n_updated = 0usize;
    if !updates.is_empty() {
        let mut umask = vec![0u8; reads.len()];
        for u in updates {
            if umask[u.read_idx] != 0 {
                continue;
            }
            umask[u.read_idx] = 1;
            let rd = &mut reads[u.read_idx];
            rd.pos = u.new_pos;
            rd.end_pos = u.new_end;
            rd.cig_off = cig_pool.len() as u64;
            rd.n_cig = u.cig.len() as u16;
            for c in u.cig {
                cig_pool.push((c.len << 4) | u32::from(c.op));
            }
            n_updated += 1;
        }
    }
    n_updated
}

/// Run VARIANT_READS window detection, De Bruijn haplotype assembly, and
/// read-to-haplotype realignment on coordinate-sorted `reads`, applying CIGAR
/// updates in place (caller re-sorts if needed). Returns `(n_windows, n_assembled, n_updated)`.
pub(crate) fn realign_sorted_reads_in_place(
    reads: &mut [CompactRead],
    packed_pool: &[u8],
    cig_pool: &mut Vec<u32>,
    refseq: &[u8],
) -> (usize, usize, usize) {
    let clen = refseq.len() as u32;
    if reads.is_empty() || clen == 0 {
        return (0, 0, 0);
    }
    let hot_per_stripe: Vec<Vec<u32>> = map_stripes(clen, stripe_width(reads), |s_lo, s_hi| {
        variant_reads_hot_positions(reads, packed_pool, cig_pool, refseq, s_lo, s_hi)
    });
    let hot: Vec<u32> = hot_per_stripe.concat();
    let windows = build_windows(&hot, clen);
    drop(hot);
    let (updates, n_assembled) = realign_windows(&windows, reads, packed_pool, cig_pool, refseq);
    let n_updated = apply_realign_updates(updates, reads, cig_pool);
    (windows.len(), n_assembled, n_updated)
}

// ---------------- Pileup, candidates and Small Model features ----------------

/// Small Model features 0-11 (upstream `make_small_model_examples.FeatureEncoder`) from
/// all-reads tallies: `ref_support_ext` / `allele_support_ext` keep low-BQ reads, and total
/// depth is every REF read plus every non-ref observation (soft clips and uncalled alleles too).
fn small_model_read_feats(ref_s: &BaseStat, alt_s: &BaseStat, total_nonref: u32) -> [f32; 12] {
    let n_ref = u32::from(ref_s.cnt);
    let n_alt = u32::from(alt_s.cnt);
    let alt_idx_dp = n_ref + n_alt;
    let tot_dp = n_ref + total_nonref;
    let mean = |sum: u32, n: u32| sum.checked_div(n).unwrap_or(0) as f32;
    [
        n_ref as f32,
        n_alt as f32,
        alt_idx_dp as f32,
        tot_dp as f32,
        mean(100 * n_alt, tot_dp),
        mean(100 * n_alt, alt_idx_dp),
        mean(ref_s.sum_mq, n_ref),
        mean(alt_s.sum_mq, n_alt),
        mean(ref_s.sum_bq, n_ref),
        mean(alt_s.sum_bq, n_alt),
        mean(100 * u32::from(ref_s.sum_rev), n_ref),
        mean(100 * u32::from(alt_s.sum_rev), n_alt),
    ]
}

/// Upstream `AddAdjacentAlleleFractionsAtPosition` at one context position: `read_alleles` holds
/// every non-ref observation plus, at candidate positions (`track_ref_reads`), every REF
/// observation including low-BQ ones; depth adds the BQ >= 10 `ref_supporting_read_count`.
#[inline]
pub(crate) fn context_vaf(is_cand: bool, hq_ref: u32, all_ref: u32, nonref_all: u32) -> u32 {
    let ra = nonref_all + if is_cand { all_ref } else { 0 };
    (100 * ra).checked_div(hq_ref + ra).unwrap_or(0).min(100)
}

/// Pileup halo (bp): the Small Model VAF context reaches 25 bp either side of a candidate.
const PILE_HALO: u32 = 25;

/// Stripe scratch a thread keeps between stripes only up to this many positions, so the 4 Mbp
/// fallback stripes do not pin their buffers.
const SCRATCH_KEEP_BP: usize = 2 * PREP_STRIPE_BP as usize;

/// Haplotype DP traceback cells a thread keeps between windows (larger tables are freed).
const HAP_DP_KEEP_CELLS: usize = 4 << 20;

thread_local! {
    /// Score rows and traceback of `hap_dp_middle`.
    static HAP_DP_SCRATCH: RefCell<(Vec<i32>, Vec<u8>)> =
        const { RefCell::new((Vec::new(), Vec::new())) };
    /// 2-bit reference and SNP allele counts of a thread's last window-selector stripe.
    static EV_SCRATCH: RefCell<(Vec<u8>, Vec<[u8; 4]>)> =
        const { RefCell::new((Vec::new(), Vec::new())) };
    /// Pileup tallies and 2-bit reference of a thread's last pileup stripe.
    static PILE_SCRATCH: RefCell<(Vec<PosPileup>, Vec<u8>)> =
        const { RefCell::new((Vec::new(), Vec::new())) };
}

/// One pileup stripe's sites, examples (`site_idx` stripe-local) and Small Model feature rows.
type StripeOut = (Vec<Site>, Vec<Example>, Vec<f32>);

/// Concatenate pileup stripes in order, rebasing `site_idx` and `ex_start`.
fn merge_stripes(stripes: Vec<StripeOut>) -> StripeOut {
    let n_sites = stripes.iter().map(|s| s.0.len()).sum();
    let n_ex = stripes.iter().map(|s| s.1.len()).sum();
    let n_feats = stripes.iter().map(|s| s.2.len()).sum();
    let mut all_sites = Vec::with_capacity(n_sites);
    let mut all_examples = Vec::with_capacity(n_ex);
    let mut all_feats = Vec::with_capacity(n_feats);
    for (st_sites, st_ex, st_feats) in stripes {
        let s_base = all_sites.len();
        let e_base = all_examples.len();
        for mut s in st_sites {
            s.ex_start += e_base;
            all_sites.push(s);
        }
        for mut e in st_ex {
            e.site_idx += s_base;
            all_examples.push(e);
        }
        all_feats.extend_from_slice(&st_feats);
    }
    (all_sites, all_examples, all_feats)
}

/// One stripe of the pileup: DeepVariant `AlleleCounter` tallies over `[s_lo, s_hi)` plus a
/// 25 bp halo, candidate selection, and 70-feature Small Model rows.
#[cfg_attr(not(test), allow(dead_code))]
fn pileup_stripe(
    reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
    s_lo: u32,
    s_hi: u32,
) -> StripeOut {
    pileup_stripe_targeted(reads, packed_pool, cig_pool, refseq, s_lo, s_hi, None, true)
}

#[allow(clippy::too_many_arguments)]
fn pileup_stripe_targeted(
    reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
    s_lo: u32,
    s_hi: u32,
    target_intervals: Option<&[(u32, u32)]>,
    extract_sm_feats: bool,
) -> StripeOut {
    const HALO: u32 = PILE_HALO;
    let clen = refseq.len() as u32;
    let s_hi = s_hi.min(clen);
    // A read touches the pileup only within `[pos - 1, end_pos)` (a leading clip or insertion
    // anchors at `pos - 1`), so positions outside the visited reads' footprint stay empty and
    // emit nothing: narrow the stripe to it, on whole `PARTITION_BP` tiles so the halo edges
    // keep their tile masking. The visited read set only shrinks by reads that touch nothing
    // inside the narrowed halo.
    let Some((f_lo, f_hi)) = reads_footprint(
        reads,
        s_lo.saturating_sub(HALO),
        (s_hi + HALO).min(clen),
    ) else {
        return (Vec::new(), Vec::new(), Vec::new());
    };
    pileup_stripe_in_targeted(
        reads,
        packed_pool,
        cig_pool,
        refseq,
        s_lo.max(f_lo.saturating_sub(1) / PARTITION_BP * PARTITION_BP),
        s_hi.min((f_hi + 1).div_ceil(PARTITION_BP) * PARTITION_BP),
        target_intervals,
        extract_sm_feats,
    )
}

/// `pileup_stripe` over exactly `[s_lo, s_hi)`.
#[cfg(test)]
fn pileup_stripe_in(
    reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
    s_lo: u32,
    s_hi: u32,
) -> StripeOut {
    pileup_stripe_in_targeted(reads, packed_pool, cig_pool, refseq, s_lo, s_hi, None, true)
}

/// `pileup_stripe` over exactly `[s_lo, s_hi)`, optionally filtering emitted sites to `target_intervals`.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
fn pileup_stripe_in_targeted(
    reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
    s_lo: u32,
    s_hi: u32,
    target_intervals: Option<&[(u32, u32)]>,
    extract_sm_feats: bool,
) -> StripeOut {
    const HALO: u32 = PILE_HALO;
    let clen = refseq.len() as u32;
    let s_hi = s_hi.min(clen);
    if s_lo >= s_hi {
        return (Vec::new(), Vec::new(), Vec::new());
    }
    let h_lo = s_lo.saturating_sub(HALO);
    let h_hi = (s_hi + HALO).min(clen);
    let h_len = h_hi.saturating_sub(h_lo) as usize;
    // Fine stripes reuse this thread's buffers (fresh multi-MB allocations page-fault).
    let (mut pile, mut ref2) = PILE_SCRATCH.with_borrow_mut(std::mem::take);
    pile.clear();
    pile.resize(h_len, PosPileup::default());
    ref2.clear();
    ref2.extend(refseq[h_lo as usize..h_hi as usize].iter().map(|&b| base_to_2bit(b)));
    // [BQ >= 10 support, all-reads support]
    let mut ind_map: HashMap<IndelKey, [BaseStat; 2], FastBuild> =
        HashMap::with_capacity_and_hasher(8192, FastBuild::default());

    let q_lo = h_lo.saturating_sub(READ_LOOKBACK);
    let r_lo = reads.partition_point(|r| r.pos < q_lo);
    let r_hi = r_lo + reads[r_lo..].partition_point(|r| r.pos < h_hi);

    for rd in &reads[r_lo..r_hi] {
        if rd.end_pos <= h_lo {
            continue;
        }
        let slen = rd.seq_len as usize;
        let pslice = &packed_pool[rd.seq_off as usize..rd.seq_off as usize + slen];
        let cig = &cig_pool[rd.cig_off as usize..rd.cig_off as usize + rd.n_cig as usize];
        let mut rpos = rd.pos;
        let mut qpos = 0usize;

        for (ci, &cw) in cig.iter().enumerate() {
            let len = (cw >> 4) as usize;
            let op = cw & 0xF;
            match op {
                0 => {
                    // DeepVariant AlleleCounter::AddReadAlleles: a valid INS/DEL/SOFT_CLIP allele
                    // from the next op is anchored at `rpos + len - 1` and supersedes that match
                    // base, so the read is never counted as both REF/SNP and indel there.
                    let superseded = len > 0
                        && match_end_superseded(
                            pslice,
                            cig,
                            ci + 1,
                            qpos + len,
                            rpos + len as u32,
                            refseq,
                        );
                    let m_end = if superseded { len - 1 } else { len };
                    let i0 = h_lo.saturating_sub(rpos) as usize;
                    let i1 = (h_hi.saturating_sub(rpos) as usize).min(m_end);
                    if i0 < i1 {
                        let p0 = (rpos as usize + i0) - h_lo as usize;
                        let n = i1 - i0;
                        let (mq, rev) = (rd.mq, rd.is_rev);
                        for ((&v, &ref_bi), pp) in pslice[qpos + i0..qpos + i1]
                            .iter()
                            .zip(&ref2[p0..p0 + n])
                            .zip(&mut pile[p0..p0 + n])
                        {
                            if v == 0x3F {
                                continue; // N
                            }
                            let (bi, bq) = (v >> 6, v & 0x3F);
                            if bi != ref_bi {
                                // Non-ref substitutions (including low-BQ) always enter
                                // `read_alleles`.
                                pp.nonref_all = pp.nonref_all.saturating_add(1);
                            }
                            if bq >= 10 {
                                pp.dp_hq = pp.dp_hq.saturating_add(1);
                                pp.b[usize::from(bi)].add(mq, u32::from(bq), rev);
                            } else {
                                pp.lo[usize::from(bi)].add(mq, bq, rev);
                            }
                        }
                    }
                    rpos += len as u32;
                    qpos += len;
                }
                1 => {
                    if let Some(anchor_b) = indel_allele_anchor(pslice, qpos, rpos, cw, refseq) {
                        let anchor = rpos - 1;
                        if anchor >= h_lo && anchor < h_hi {
                            let s = &pslice[qpos..qpos + len];
                            let bsum: u32 = s.iter().map(|&v| u32::from(unpack_bq(v))).sum();
                            let mean_bq = bsum / len as u32;
                            let hq = mean_bq >= 10;
                            let pp = &mut pile[(anchor - h_lo) as usize];
                            pp.nonref_all = pp.nonref_all.saturating_add(1);
                            if hq {
                                pp.dp_hq = pp.dp_hq.saturating_add(1);
                            }
                            // Recorded across the full halo so `is_cand_pos` stays exact at
                            // stripe seams; candidate emission still loops `s_lo..s_hi`.
                            let ik = IndelKey {
                                pos: anchor,
                                len: len as i16,
                                anchor: anchor_b,
                                seq: s.iter().map(|&v| unpack_base_ascii(v)).collect(),
                            };
                            let e = ind_map.entry(ik).or_default();
                            if hq {
                                e[0].add(rd.mq, mean_bq, rd.is_rev);
                            }
                            e[1].add(rd.mq, mean_bq, rd.is_rev);
                        }
                    }
                    qpos += len;
                }
                2 => {
                    if let Some(anchor_b) = indel_allele_anchor(pslice, qpos, rpos, cw, refseq) {
                        let anchor = rpos - 1;
                        if anchor >= h_lo && anchor < h_hi {
                            // AlleleCounter::GetAvgBaseQuality for DELETE uses the anchor base
                            // quality `aligned_quality[max(0, qpos - 1)]`; deletions are never
                            // low quality.
                            let bq_l = u32::from(unpack_bq(pslice[qpos.saturating_sub(1)]));
                            let pp = &mut pile[(anchor - h_lo) as usize];
                            pp.nonref_all = pp.nonref_all.saturating_add(1);
                            pp.dp_hq = pp.dp_hq.saturating_add(1);
                            let ik = IndelKey {
                                pos: anchor,
                                len: -(len as i16),
                                anchor: anchor_b,
                                seq: Vec::new(),
                            };
                            let e = ind_map.entry(ik).or_default();
                            e[0].add(rd.mq, bq_l, rd.is_rev);
                            e[1].add(rd.mq, bq_l, rd.is_rev);
                        }
                    }
                    rpos += len as u32;
                }
                3 => {
                    // AlleleCounter records CLIP_SOFT as a non-ref allele at `rpos - 1`, which
                    // enters `vaf_context_window` and `total_depth`.
                    if indel_allele_anchor(pslice, qpos, rpos, cw, refseq).is_some() {
                        let anchor = rpos - 1;
                        if anchor >= h_lo && anchor < h_hi {
                            let bsum: u32 = pslice[qpos..qpos + len]
                                .iter()
                                .map(|&v| u32::from(unpack_bq(v)))
                                .sum();
                            let pp = &mut pile[(anchor - h_lo) as usize];
                            pp.nonref_all = pp.nonref_all.saturating_add(1);
                            if bsum / len as u32 >= 10 {
                                pp.dp_hq = pp.dp_hq.saturating_add(1);
                            }
                        }
                    }
                    qpos += len;
                }
                4 => rpos += len as u32,
                _ => {}
            }
        }
    }

    let mut indels_at: HashMap<u32, Vec<(IndelKey, [BaseStat; 2])>, FastBuild> = HashMap::default();
    // `has_ind[idx]`: `indels_at` holds halo position `idx`, so other positions skip the lookup.
    let mut has_ind = vec![false; h_len];
    for (k, v) in ind_map {
        let dp = pile[(k.pos - h_lo) as usize].dp_hq;
        // Shadow indel lane down to 0.04 (cnt >= 2, mean_mq >= 40); candidates in [0.04, 0.06) bypass Small Model.
        if v[0].cnt >= 2 && dp > 0 {
            let vaf = f64::from(v[0].cnt) / f64::from(dp);
            if vaf >= 0.06 || (vaf >= 0.04 && v[0].sum_mq >= 40 * u32::from(v[0].cnt)) {
                has_ind[(k.pos - h_lo) as usize] = true;
                indels_at.entry(k.pos).or_default().push((k, v));
            }
        }
    }

    // Pre-mark candidate positions across the halo using upstream's baseline thresholds
    // (0.12 SNP / 0.06 indel) so Small Model `context_vaf` matches training exactly.
    let snp_alt_ok = |pp: &PosPileup, b: u8| {
        pp.b[b as usize].cnt >= 2 && (f64::from(pp.b[b as usize].cnt) / f64::from(pp.dp_hq)) >= 0.12
    };
    let mut is_cand_pos = vec![false; h_len];
    for (idx, pp) in pile.iter().enumerate() {
        if pp.dp_hq < 2 {
            continue;
        }
        let gp = h_lo as usize + idx;
        let rbi = ref2[idx];
        if rbi >= 4 {
            continue;
        }
        let base_indel_ok = has_ind[idx]
            && indels_at.get(&(gp as u32)).is_some_and(|ivec| {
                ivec.iter()
                    .any(|(_, st)| (f64::from(st[0].cnt) / f64::from(pp.dp_hq)) >= 0.06)
            });
        if (0..4u8).any(|b| b != rbi && snp_alt_ok(pp, b)) || base_indel_ok {
            is_cand_pos[idx] = true;
        }
    }

    let mut sites: Vec<Site> = Vec::new();
    let mut examples: Vec<Example> = Vec::new();
    let mut feats: Vec<f32> = Vec::new();

    #[allow(clippy::too_many_arguments)]
    let push_feat = |feats: &mut Vec<f32>,
                     pos: u32,
                     ref_all: &BaseStat,
                     alt_all: &BaseStat,
                     total_nonref: u32,
                     is_snp: bool,
                     is_ins: bool,
                     is_del: bool,
                     ins_len: i32,
                     del_len: i32,
                     is_multi: bool,
                     is_multi_alts: bool| {
        feats.extend_from_slice(&small_model_read_feats(ref_all, alt_all, total_nonref));
        feats.push(if is_snp { 1.0 } else { 0.0 });
        feats.push(if is_ins { 1.0 } else { 0.0 });
        feats.push(if is_del { 1.0 } else { 0.0 });
        feats.push(ins_len as f32);
        feats.push(del_len as f32);
        feats.push(if is_multi { 1.0 } else { 0.0 });
        feats.push(if is_multi_alts { 1.0 } else { 0.0 });
        let tile = pos / PARTITION_BP;
        for delta in -25i64..=25i64 {
            let p2 = i64::from(pos) + delta;
            let mut cv = 0u32;
            if p2 >= i64::from(h_lo) && p2 < i64::from(h_hi) && (p2 as u32) / PARTITION_BP == tile {
                let idx2 = (p2 - i64::from(h_lo)) as usize;
                let pp2 = &pile[idx2];
                let rbi2 = ref2[idx2];
                let (hq_ref, all_ref) = if rbi2 < 4 {
                    let r = rbi2 as usize;
                    (
                        u32::from(pp2.b[r].cnt),
                        u32::from(pp2.b[r].cnt) + u32::from(pp2.lo[r].cnt),
                    )
                } else {
                    (0, 0)
                };
                cv = context_vaf(
                    is_cand_pos[idx2],
                    hq_ref,
                    all_ref,
                    u32::from(pp2.nonref_all),
                );
            }
            feats.push(cv as f32);
        }
    };

    for pos in s_lo..s_hi {
        let idx = (pos - h_lo) as usize;
        let pp = &pile[idx];
        if pp.dp_hq < 2 {
            continue;
        }
        let rbi = ref2[idx];
        if rbi >= 4 {
            continue;
        }
        // Every SNP alt needs >= 2 BQ >= 10 reads: without one or an indel, `alts` stays empty.
        if !has_ind[idx] && !(0..4).any(|b| b != rbi && pp.b[usize::from(b)].cnt >= 2) {
            continue;
        }
        let mut alts: Vec<AltAllele> = Vec::new();
        for b in 0..4u8 {
            let bs = pp.b[b as usize];
            let cnt_b = bs.cnt;
            let vaf_b = f64::from(cnt_b) / f64::from(pp.dp_hq);
            let shadow_snp_ok = cnt_b >= 2
                && bs.sum_mq >= 40 * u32::from(cnt_b)
                && ((vaf_b >= 0.08 && bs.sum_bq >= 22 * u32::from(cnt_b))
                    || (vaf_b >= 0.06 && bs.sum_bq >= 25 * u32::from(cnt_b)));
            if b != rbi && (snp_alt_ok(pp, b) || shadow_snp_ok) {
                alts.push(AltAllele {
                    kind: 0,
                    snp_base: bit2_to_ascii(b),
                    indel_len: 0,
                    anchor: 0,
                    ins_seq: Vec::new(),
                    vcf_alt: Vec::new(),
                    stat: pp.b[b as usize],
                    stat_all: pp.b[b as usize].plus_lo(&pp.lo[b as usize]),
                });
            }
        }
        if let Some(ivec) = indels_at.get(&pos).filter(|_| has_ind[idx]) {
            for (ik, st) in ivec {
                let (kind, ins_seq) = if ik.len > 0 {
                    (1u8, ik.seq.clone())
                } else {
                    (2u8, Vec::new())
                };
                alts.push(AltAllele {
                    kind,
                    snp_base: 0,
                    indel_len: ik.len,
                    anchor: ik.anchor,
                    ins_seq,
                    vcf_alt: Vec::new(),
                    stat: st[0],
                    stat_all: st[1],
                });
            }
        }
        if alts.is_empty() {
            continue;
        }
        let total_nonref = u32::from(pp.nonref_all);
        // Deterministic alt order: count desc, kind asc, snp_base / indel_len / anchor / ins_seq.
        alts.sort_unstable_by(|a, b| {
            b.stat
                .cnt
                .cmp(&a.stat.cnt)
                .then_with(|| a.kind.cmp(&b.kind))
                .then_with(|| a.snp_base.cmp(&b.snp_base))
                .then_with(|| a.indel_len.cmp(&b.indel_len))
                .then_with(|| a.anchor.cmp(&b.anchor))
                .then_with(|| a.ins_seq.cmp(&b.ins_seq))
        });
        alts.truncate(8);
        let max_del = alts
            .iter()
            .filter(|a| a.kind == 2)
            .map(|a| (-a.indel_len) as usize)
            .max()
            .unwrap_or(0);
        if (pos as usize) + 1 + max_del > clen as usize {
            continue;
        }
        let site_end = pos + 1 + max_del as u32;
        if let Some(t_ivs) = target_intervals
            && !overlaps_intervals(pos, site_end, t_ivs)
        {
            continue;
        }
        let site_ref = refseq[pos as usize..pos as usize + 1 + max_del].to_vec();
        let suffix = &site_ref[1..];
        for al in &mut alts {
            // Upstream `BuildAlleleMap`: INS -> `prev_base + bases + ref[1..]`,
            // DEL -> `prev_base + ref[1 + len..]`, with the reads' anchor base.
            let mut v = Vec::with_capacity(1 + al.ins_seq.len() + suffix.len());
            match al.kind {
                0 => {
                    v.push(al.snp_base);
                    v.extend_from_slice(suffix);
                }
                1 => {
                    v.push(al.anchor);
                    v.extend_from_slice(&al.ins_seq);
                    v.extend_from_slice(suffix);
                }
                _ => {
                    v.push(al.anchor);
                    v.extend_from_slice(&site_ref[1 + (-al.indel_len) as usize..]);
                }
            }
            al.vcf_alt = v;
        }

        let ref_s = pp.b[rbi as usize];
        let ref_all = ref_s.plus_lo(&pp.lo[rbi as usize]);
        let sidx = sites.len();
        let ex_start = examples.len();
        let k_alts = alts.len();
        let is_multi = k_alts > 1;
        let ins_len = |a: &AltAllele| {
            if a.kind == 1 {
                i32::from(a.indel_len)
            } else {
                0
            }
        };
        let del_len = |a: &AltAllele| {
            if a.kind == 2 {
                i32::from(-a.indel_len)
            } else {
                0
            }
        };
        for (i, al) in alts.iter().enumerate() {
            examples.push(Example {
                site_idx: sidx,
                a1: i,
                a2: -1,
                is_snp_only: al.kind == 0,
                p: [0.0; 3],
                resolved_sm: false,
            });
            if extract_sm_feats {
                push_feat(
                    &mut feats,
                    pos,
                    &ref_all,
                    &al.stat_all,
                    total_nonref,
                    al.kind == 0,
                    al.kind == 1,
                    al.kind == 2,
                    ins_len(al),
                    del_len(al),
                    is_multi,
                    false,
                );
            }
        }
        for i in 0..k_alts {
            for j in i + 1..k_alts {
                let (a1, a2) = (&alts[i], &alts[j]);
                examples.push(Example {
                    site_idx: sidx,
                    a1: i,
                    a2: j as i32,
                    is_snp_only: a1.kind == 0 && a2.kind == 0,
                    p: [0.0; 3],
                    resolved_sm: false,
                });
                if extract_sm_feats {
                    push_feat(
                        &mut feats,
                        pos,
                        &ref_all,
                        &a1.stat_all.merged(&a2.stat_all),
                        total_nonref,
                        a1.kind == 0 || a2.kind == 0,
                        a1.kind == 1 || a2.kind == 1,
                        a1.kind == 2 || a2.kind == 2,
                        ins_len(a1).max(ins_len(a2)),
                        del_len(a1).max(del_len(a2)),
                        true,
                        true,
                    );
                }
            }
        }
        let ex_count = examples.len() - ex_start;
        sites.push(Site {
            pos,
            end_pos: pos + site_ref.len() as u32,
            ref_seq: site_ref,
            dp: pp.dp_hq,
            ref_cnt: ref_s.cnt,
            alts,
            ex_start,
            ex_count,
        });
    }
    if h_len <= SCRATCH_KEEP_BP {
        PILE_SCRATCH.with_borrow_mut(|b| *b = (pile, ref2));
    }
    (sites, examples, feats)
}

/// Accumulate per-base `(ref_n, total_n)` counts over `[span_start, span_end)` using
/// DeepVariant `AlleleCounter` (`allelecounter.cc:423-501`) semantics — identical to
/// `pileup_stripe_in`:
/// - `M` match bases immediately preceding an INS/DEL/soft-clip anchor are superseded
///   via `match_end_superseded` (not counted as ref/SNP).
/// - `I` insertions and `S` soft-clips count as non-ref support at their anchor
///   (`rpos - 1`) when mean BQ >= 10 and `indel_allele_anchor` succeeds.
/// - `D` deletions count as non-ref support ONLY at their anchor (`rpos - 1`), NOT
///   across the deleted bases.
fn accumulate_gvcf_span(
    reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
    span_start: u32,
    span_end: u32,
    counts: &mut [(u16, u16)],
) {
    if span_start >= span_end || reads.is_empty() {
        return;
    }
    let q_lo = span_start.saturating_sub(READ_LOOKBACK);
    let r_lo = reads.partition_point(|r| r.pos < q_lo);
    let r_hi = r_lo + reads[r_lo..].partition_point(|r| r.pos <= span_end);
    for rd in &reads[r_lo..r_hi] {
        if rd.end_pos <= span_start || rd.mq < 5 {
            continue;
        }
        let slen = rd.seq_len as usize;
        let pslice = &packed_pool[rd.seq_off as usize..rd.seq_off as usize + slen];
        let cig = &cig_pool[rd.cig_off as usize..rd.cig_off as usize + rd.n_cig as usize];
        let mut rpos = rd.pos;
        let mut qpos = 0usize;
        for (ci, &cw) in cig.iter().enumerate() {
            let len = (cw >> 4) as usize;
            let op = cw & 0xF;
            match op {
                0 => {
                    let superseded = len > 0
                        && match_end_superseded(
                            pslice,
                            cig,
                            ci + 1,
                            qpos + len,
                            rpos + len as u32,
                            refseq,
                        );
                    let m_end = if superseded { len - 1 } else { len };
                    let i0 = span_start.saturating_sub(rpos) as usize;
                    let i1 = (span_end.saturating_sub(rpos) as usize).min(m_end);
                    for i in i0..i1 {
                        let v = pslice[qpos + i];
                        if v == 0x3F || (v & 0x3F) < 10 {
                            continue;
                        }
                        let gp = rpos as usize + i;
                        let rb = bit2_to_ascii(v >> 6);
                        let ref_b = refseq[gp];
                        let dst = &mut counts[gp - span_start as usize];
                        if matches!(ref_b, b'A' | b'C' | b'G' | b'T') && rb == ref_b {
                            dst.0 = dst.0.saturating_add(1);
                            dst.1 = dst.1.saturating_add(1);
                        } else {
                            dst.1 = dst.1.saturating_add(1);
                        }
                    }
                    rpos += len as u32;
                    qpos += len;
                }
                1 => {
                    if indel_allele_anchor(pslice, qpos, rpos, cw, refseq).is_some() {
                        let anchor = rpos - 1;
                        if anchor >= span_start && anchor < span_end {
                            let s = &pslice[qpos..qpos + len];
                            let bsum: u32 = s.iter().map(|&v| u32::from(unpack_bq(v))).sum();
                            if bsum / (len as u32) >= 10 {
                                let dst = &mut counts[(anchor - span_start) as usize];
                                dst.1 = dst.1.saturating_add(1);
                            }
                        }
                    }
                    qpos += len;
                }
                2 => {
                    if indel_allele_anchor(pslice, qpos, rpos, cw, refseq).is_some() {
                        let anchor = rpos - 1;
                        if anchor >= span_start && anchor < span_end {
                            let dst = &mut counts[(anchor - span_start) as usize];
                            dst.1 = dst.1.saturating_add(1);
                        }
                    }
                    rpos += len as u32;
                }
                3 => {
                    if indel_allele_anchor(pslice, qpos, rpos, cw, refseq).is_some() {
                        let anchor = rpos - 1;
                        if anchor >= span_start && anchor < span_end {
                            let s = &pslice[qpos..qpos + len];
                            let bsum: u32 = s.iter().map(|&v| u32::from(unpack_bq(v))).sum();
                            if bsum / (len as u32) >= 10 {
                                let dst = &mut counts[(anchor - span_start) as usize];
                                dst.1 = dst.1.saturating_add(1);
                            }
                        }
                    }
                    qpos += len;
                }
                4 => rpos += len as u32,
                _ => {}
            }
        }
    }
}

fn compute_gvcf_counts(
    reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
    clen: u32,
    target_intervals: Option<&[(u32, u32)]>,
) -> GvcfCounts {
    const GVCF_STRIPE: usize = 1 << 20;
    let raw_spans: Vec<(u32, u32)> = match target_intervals {
        Some(ivs) => ivs
            .iter()
            .filter_map(|&(s, e)| {
                let ce = e.min(clen);
                (s < ce).then_some((s, ce))
            })
            .collect(),
        None => {
            if clen == 0 {
                Vec::new()
            } else {
                vec![(0, clen)]
            }
        }
    };
    if raw_spans.is_empty() {
        return GvcfCounts::None;
    }
    if reads.is_empty() {
        return GvcfCounts::ZeroSpans(raw_spans);
    }
    let spans: Vec<GvcfSpanCounts> = raw_spans
        .into_par_iter()
        .map(|(start, end)| {
            let len = (end - start) as usize;
            let mut counts = vec![(0u16, 0u16); len];
            if len > GVCF_STRIPE {
                counts
                    .par_chunks_mut(GVCF_STRIPE)
                    .enumerate()
                    .for_each(|(si, chunk)| {
                        let s_lo = start + (si * GVCF_STRIPE) as u32;
                        let s_hi = s_lo + chunk.len() as u32;
                        accumulate_gvcf_span(
                            reads,
                            packed_pool,
                            cig_pool,
                            refseq,
                            s_lo,
                            s_hi,
                            chunk,
                        );
                    });
            } else {
                accumulate_gvcf_span(reads, packed_pool, cig_pool, refseq, start, end, &mut counts);
            }
            GvcfSpanCounts { start, end, counts }
        })
        .collect();
    GvcfCounts::Spans(spans)
}

/// Padding (bp) applied on each side of `--targets` intervals when retaining reads so local
/// assembly and realignment at interval boundaries have full read support.
const TARGET_READ_PAD: u32 = 200;

/// Prepare one contig: sequential pagebuf read -> 16-way dedup -> compact 1B/base pack ->
/// sort -> local realigner -> cache-hot striped pileup + Small Model feature extraction.
pub fn prepare_contig(
    meta: &ContigManifest,
    refseq: &[u8],
    spill_dir: &Path,
    keep_spill: bool,
    target_intervals: Option<&[(u32, u32)]>,
    emit_gvcf: bool,
    extract_sm_feats: bool,
) -> io::Result<PreparedContig> {
    let tp0 = Instant::now();
    let clen = meta.len;
    let empty = || PreparedContig {
        cid: meta.cid,
        name: meta.name.clone(),
        clen,
        reads: Vec::new(),
        packed_pool: Vec::new(),
        cig_pool: Vec::new(),
        sites: Vec::new(),
        examples: Vec::new(),
        feats: Vec::new(),
        gvcf_counts: if emit_gvcf {
            compute_gvcf_counts(&[], &[], &[], refseq, clen, target_intervals)
        } else {
            GvcfCounts::None
        },
        prep_s: tp0.elapsed().as_secs_f64(),
    };

    if meta.n_reads == 0 {
        return Ok(empty());
    }
    let tpath = spill_dir.join(format!("t{}.bin", meta.cid));
    let raw_buf = read_file_pagebuf(&tpath)?;
    if !keep_spill {
        let _ = std::fs::remove_file(&tpath);
    }
    let raw: &[u8] = raw_buf.as_slice();
    if raw.len() < PACKED_HDR_BYTES {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "spill file {} is truncated ({} bytes for {} expected reads)",
                tpath.display(),
                raw.len(),
                meta.n_reads
            ),
        ));
    }

    // 1. Scan 8-byte spill block headers (`[n_recs: u32, payload_bytes: u32]`) in <1 ms,
    //    rejecting truncated blocks or count mismatches against Pass 1's manifest.
    struct SpillBlock {
        byte_start: usize,
        byte_end: usize,
        rec_base: usize,
        n_recs: usize,
    }
    let mut blocks: Vec<SpillBlock> = Vec::with_capacity(4096);
    let mut off = 0usize;
    let mut nr_raw = 0usize;
    while off < raw.len() {
        if off + 8 > raw.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("truncated spill block header in {} at byte {off}", tpath.display()),
            ));
        }
        let n_recs = read_u32_le(raw, off) as usize;
        let payload_bytes = read_u32_le(raw, off + 4) as usize;
        let start = off + 8;
        let end = start.checked_add(payload_bytes).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "spill block payload overflow")
        })?;
        if end > raw.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "truncated spill block payload in {} (need {end} bytes, file is {} bytes)",
                    tpath.display(),
                    raw.len()
                ),
            ));
        }
        if n_recs > 0 {
            blocks.push(SpillBlock {
                byte_start: start,
                byte_end: end,
                rec_base: nr_raw,
                n_recs,
            });
            nr_raw += n_recs;
        }
        off = end;
    }
    if nr_raw as u64 != meta.n_reads {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "spill record count mismatch for {} ({}: got {nr_raw}, manifest expected {})",
                meta.name,
                tpath.display(),
                meta.n_reads
            ),
        ));
    }

    let t_s1 = Instant::now();
    // 2. Fused parallel record-offset scan + 16-way MarkDuplicates sharding
    #[derive(Clone, Copy)]
    struct DedupItem {
        k1: u64,
        k2: u64,
        q15: u32,
        pair_id: u32,
        rec_idx: u32,
        mate_idx: u8,
    }
    const NSH: usize = 16;
    let block_work: Vec<(Vec<usize>, [Vec<DedupItem>; NSH])> = blocks
        .par_iter()
        .map(|blk| -> io::Result<(Vec<usize>, [Vec<DedupItem>; NSH])> {
            let mut offs = Vec::with_capacity(blk.n_recs);
            let mut sh: [Vec<DedupItem>; NSH] = std::array::from_fn(|_| Vec::new());
            let mut p = blk.byte_start;
            let mut rel = 0usize;
            while p + PACKED_HDR_BYTES <= blk.byte_end && rel < blk.n_recs {
                let n_cig = raw[p + 36] as usize;
                let seq_len = raw[p + 38] as usize;
                let rec_len = PACKED_HDR_BYTES + seq_len + n_cig * 4;
                if p + rec_len > blk.byte_end {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("truncated packed read record in {}", tpath.display()),
                    ));
                }
                offs.push(p);
                let k1 = read_u64_le(raw, p + 8);
                if k1 != u64::MAX {
                    let k2 = read_u64_le(raw, p + 16);
                    let q15 = read_u32_le(raw, p + 24);
                    let pair_id = read_u32_le(raw, p + 28);
                    let mate_idx = raw[p + 37];
                    let s = (mix64(k1 ^ mix64(k2)) as usize) & (NSH - 1);
                    sh[s].push(DedupItem {
                        k1,
                        k2,
                        q15,
                        pair_id,
                        rec_idx: (blk.rec_base + rel) as u32,
                        mate_idx,
                    });
                }
                p += rec_len;
                rel += 1;
            }
            if rel != blk.n_recs || p != blk.byte_end {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "corrupt spill block in {} (decoded {rel}/{} records, byte {p}/{})",
                        tpath.display(),
                        blk.n_recs,
                        blk.byte_end
                    ),
                ));
            }
            Ok((offs, sh))
        })
        .collect::<io::Result<_>>()?;

    let dt_scan = t_s1.elapsed().as_secs_f64();
    let t_s2 = Instant::now();
    // Parallel 16-shard gather + sort + duplicate index extraction
    let dup_indices: Vec<Vec<u32>> = (0..NSH)
        .into_par_iter()
        .map(|s| {
            let cap: usize = block_work.iter().map(|(_, sh)| sh[s].len()).sum();
            let mut vec = Vec::with_capacity(cap);
            for (_, sh) in &block_work {
                vec.extend_from_slice(&sh[s]);
            }
            vec.sort_unstable_by(|a, b| {
                a.k1.cmp(&b.k1)
                    .then_with(|| a.k2.cmp(&b.k2))
                    .then_with(|| a.mate_idx.cmp(&b.mate_idx))
                    .then_with(|| b.q15.cmp(&a.q15))
                    .then_with(|| a.pair_id.cmp(&b.pair_id))
            });
            let mut dups = Vec::new();
            for i in 1..vec.len() {
                if vec[i].k1 == vec[i - 1].k1
                    && vec[i].k2 == vec[i - 1].k2
                    && vec[i].mate_idx == vec[i - 1].mate_idx
                {
                    dups.push(vec[i].rec_idx);
                }
            }
            dups
        })
        .collect();

    // Drop dedup shards immediately before allocating packed pools
    let block_offs: Vec<Vec<usize>> = block_work.into_iter().map(|(offs, _)| offs).collect();

    let mut is_dup = vec![0u8; nr_raw];
    for dvec in dup_indices {
        for idx in dvec {
            is_dup[idx as usize] = 1;
        }
    }

    let dt_dedup = t_s2.elapsed().as_secs_f64();
    let t_s3 = Instant::now();
    let padded_targets = target_intervals.map(|ivs| pad_and_merge_intervals(ivs, TARGET_READ_PAD, clen));
    let padded_ref = padded_targets.as_deref();
    // 3. Parallel count + safe `split_at_mut` parallel unpack directly into
    //    `reads`, `packed_pool` (1B/base), and `cig_pool` (zero `unsafe`).
    let block_totals: Vec<(usize, usize, usize)> = block_offs
        .par_iter()
        .zip(blocks.par_iter())
        .map(|(offs, blk)| {
            let mut kcnt = 0usize;
            let mut sbytes = 0usize;
            let mut cwords = 0usize;
            for (rel, &ro) in offs.iter().enumerate() {
                if is_dup[blk.rec_base + rel] != 0 {
                    continue;
                }
                if let Some(p_ivs) = padded_ref {
                    let r_pos = read_u32_le(raw, ro);
                    let r_end = read_u32_le(raw, ro + 4);
                    if !overlaps_intervals(r_pos, r_end, p_ivs) {
                        continue;
                    }
                }
                kcnt += 1;
                sbytes += raw[ro + 38] as usize;
                cwords += raw[ro + 36] as usize;
            }
            (kcnt, sbytes, cwords)
        })
        .collect();

    let mut total_kept = 0usize;
    let mut total_seq = 0usize;
    let mut total_cig = 0usize;
    let mut block_bases = Vec::with_capacity(blocks.len());
    for &(kcnt, sbytes, cwords) in &block_totals {
        block_bases.push((total_seq as u64, total_cig as u64));
        total_kept += kcnt;
        total_seq += sbytes;
        total_cig += cwords;
    }

    if total_kept == 0 {
        drop(is_dup);
        drop(block_offs);
        drop(blocks);
        drop(raw_buf);
        return Ok(empty());
    }

    let mut reads = vec![CompactRead::default(); total_kept];
    let mut packed_pool = vec![0u8; total_seq];
    let mut cig_pool = vec![0u32; total_cig];

    {
        let mut rem_r = reads.as_mut_slice();
        let mut rem_p = packed_pool.as_mut_slice();
        let mut rem_c = cig_pool.as_mut_slice();
        let mut tasks = Vec::with_capacity(blocks.len());
        for (bi, &(kcnt, sbytes, cwords)) in block_totals.iter().enumerate() {
            let (r_dst, r_rest) = rem_r.split_at_mut(kcnt);
            let (p_dst, p_rest) = rem_p.split_at_mut(sbytes);
            let (c_dst, c_rest) = rem_c.split_at_mut(cwords);
            rem_r = r_rest;
            rem_p = p_rest;
            rem_c = c_rest;
            tasks.push((bi, r_dst, p_dst, c_dst));
        }
        tasks.into_par_iter().for_each(|(bi, r_dst, p_dst, c_dst)| {
            let offs = &block_offs[bi];
            let rec_base = blocks[bi].rec_base;
            let (mut s_base, mut c_base) = block_bases[bi];
            let (mut ri, mut pi, mut ci) = (0usize, 0usize, 0usize);
            for (rel, &ro) in offs.iter().enumerate() {
                if is_dup[rec_base + rel] != 0 {
                    continue;
                }
                let r_pos = read_u32_le(raw, ro);
                let r_end = read_u32_le(raw, ro + 4);
                if let Some(p_ivs) = padded_ref
                    && !overlaps_intervals(r_pos, r_end, p_ivs)
                {
                    continue;
                }
                let ncig = raw[ro + 36] as usize;
                let slen = raw[ro + 38] as usize;
                r_dst[ri] = CompactRead {
                    seq_off: s_base,
                    cig_off: c_base,
                    pos: r_pos,
                    end_pos: r_end,
                    seq_len: slen as u16,
                    n_cig: ncig as u16,
                    abs_tlen: read_u16_le(raw, ro + 32),
                    mq: raw[ro + 34],
                    is_rev: raw[ro + 35],
                };
                p_dst[pi..pi + slen]
                    .copy_from_slice(&raw[ro + PACKED_HDR_BYTES..ro + PACKED_HDR_BYTES + slen]);
                let cptr = ro + PACKED_HDR_BYTES + slen;
                for k in 0..ncig {
                    c_dst[ci + k] = read_u32_le(raw, cptr + k * 4);
                }
                ri += 1;
                pi += slen;
                ci += ncig;
                s_base += slen as u64;
                c_base += ncig as u64;
            }
        });
    }
    drop(is_dup);
    drop(block_offs);
    drop(blocks);
    drop(raw_buf);

    let dt_unpack = t_s3.elapsed().as_secs_f64();
    let t_s4 = Instant::now();
    parallel_sort_reads(&mut reads, clen);
    let dt_sort1 = t_s4.elapsed().as_secs_f64();
    let t_s5 = Instant::now();

    // 4. Local realignment: VARIANT_READS window selection (parallel stripes), DBG
    //    assembly, read-to-haplotype alignment (DeepVariant `realigner.py`).
    let hot_per_stripe: Vec<Vec<u32>> = map_stripes(clen, stripe_width(&reads), |s_lo, s_hi| {
        variant_reads_hot_positions(&reads, &packed_pool, &cig_pool, refseq, s_lo, s_hi)
    });
    let hot: Vec<u32> = hot_per_stripe.concat();
    let windows = build_windows(&hot, clen);
    drop(hot);
    let dt_ev = t_s5.elapsed().as_secs_f64();
    let t_s6 = Instant::now();
    let (updates, n_assembled) = realign_windows(&windows, &reads, &packed_pool, &cig_pool, refseq);

    let dt_realign = t_s6.elapsed().as_secs_f64();
    let t_s7 = Instant::now();
    if !updates.is_empty() {
        apply_realign_updates(updates, &mut reads, &mut cig_pool);
        parallel_sort_reads(&mut reads, clen);
    }
    let dt_sort2 = t_s7.elapsed().as_secs_f64();
    let t_s8 = Instant::now();

    // 5. Cache-hot striped lock-free pileup (±25 bp halo) + candidate & optional 70-feature extraction
    let (all_sites, all_examples, all_feats) =
        merge_stripes(map_stripes(clen, stripe_width(&reads), |s_lo, s_hi| {
            pileup_stripe_targeted(
                &reads,
                &packed_pool,
                &cig_pool,
                refseq,
                s_lo,
                s_hi,
                target_intervals,
                extract_sm_feats,
            )
        }));

    let gvcf_counts = if emit_gvcf {
        compute_gvcf_counts(&reads, &packed_pool, &cig_pool, refseq, clen, target_intervals)
    } else {
        GvcfCounts::None
    };

    let dt_pile = t_s8.elapsed().as_secs_f64();
    if std::env::var_os("BMB_DV_PROFILE").is_some() {
        eprintln!(
            "[dv-prep-prof] [{:>5}] n={} wins={} asm={} | scan={:.2}s dedup={:.2}s unpack={:.2}s sort1={:.2}s ev={:.2}s realign={:.2}s sort2={:.2}s pile={:.2}s | tot={:.2}s",
            meta.name,
            reads.len(),
            windows.len(),
            n_assembled,
            dt_scan,
            dt_dedup,
            dt_unpack,
            dt_sort1,
            dt_ev,
            dt_realign,
            dt_sort2,
            dt_pile,
            tp0.elapsed().as_secs_f64()
        );
    }

    Ok(PreparedContig {
        cid: meta.cid,
        name: meta.name.clone(),
        clen,
        reads,
        packed_pool,
        cig_pool,
        sites: all_sites,
        examples: all_examples,
        feats: all_feats,
        gvcf_counts,
        prep_s: tp0.elapsed().as_secs_f64(),
    })
}

#[cfg(test)]
mod legacy;
#[cfg(test)]
mod realign_equiv;

#[cfg(test)]
mod tests {
    use super::*;

    fn rand_seq(n: usize, seed: u64) -> Vec<u8> {
        (0..n as u64)
            .map(|i| bit2_to_ascii((mix64(i + seed) & 3) as u8))
            .collect()
    }

    struct Pools {
        reads: Vec<CompactRead>,
        packed: Vec<u8>,
        cigs: Vec<u32>,
    }

    impl Pools {
        fn new() -> Self {
            Pools {
                reads: Vec::new(),
                packed: Vec::new(),
                cigs: Vec::new(),
            }
        }

        /// Add a read; `bqs` gives per-base qualities (one value repeats for every base).
        #[allow(clippy::too_many_arguments)]
        fn push(
            &mut self,
            pos: u32,
            seq: &[u8],
            bqs: &[u8],
            mq: u8,
            is_rev: u8,
            cig: &[(u32, u8)],
        ) {
            let seq_off = self.packed.len() as u64;
            for (i, &b) in seq.iter().enumerate() {
                let bq = if bqs.len() == 1 { bqs[0] } else { bqs[i] };
                let bi = base_to_2bit(b);
                self.packed.push(if bi >= 4 {
                    0x3F
                } else {
                    (bi << 6) | bq.min(62)
                });
            }
            let cig_off = self.cigs.len() as u64;
            let mut end = pos;
            for &(len, op) in cig {
                self.cigs.push((len << 4) | u32::from(op));
                if matches!(op, 0 | 2 | 4) {
                    end += len;
                }
            }
            self.reads.push(CompactRead {
                seq_off,
                cig_off,
                pos,
                end_pos: end,
                seq_len: seq.len() as u16,
                n_cig: cig.len() as u16,
                abs_tlen: 300,
                mq,
                is_rev,
            });
        }

        fn sort(&mut self) {
            self.reads.sort_by_key(|r| r.pos);
        }
    }

    #[test]
    fn graph_search_returns_the_first_success_or_none() {
        for start in DBG_MIN_K..=DBG_MAX_K {
            for first in start..=DBG_MAX_K + 1 {
                assert_eq!(
                    first_passing_k(start, DBG_MAX_K, |k| k >= first),
                    (first <= DBG_MAX_K).then_some(first)
                );
            }
        }
    }

    /// Fine, footprint-narrowed `ev` / `pile` stripes give exactly the single-stripe result
    /// (the original stripe bodies, `0b83d3a`'s layout for a contig under 4 Mbp), including
    /// reads that start right at a halo edge with a leading clip or insertion, deletions that
    /// span a cut, and coverage gaps.
    #[test]
    fn seeded_fast_scan_matches_plain_scan() {
        use std::sync::atomic::Ordering::Relaxed;
        let mut x = 0x2545_F491_4F6C_DD1Du64;
        let mut next = move |k: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % k
        };
        let cv = |c: &[CigOp]| c.iter().map(|o| (o.len, o.op)).collect::<Vec<_>>();
        let mut cand = Vec::new();
        for it in 0..40_000 {
            let hl = 30 + next(1400) as usize;
            let unit: Vec<u8> = (0..1 + next(4)).map(|_| b"ACGT"[next(4) as usize]).collect();
            let rep = it % 4 == 0;
            let mut hap: Vec<u8> = (0..hl)
                .map(|i| {
                    if rep && next(30) != 0 {
                        unit[i % unit.len()]
                    } else {
                        b"ACGT"[next(4) as usize]
                    }
                })
                .collect();
            if it % 37 == 0 {
                let p = next(hl as u64) as usize;
                hap[p] = b'N';
            }
            let l = (20 + next(141) as usize).min(hl + 5);
            let start = next(hl as u64) as usize;
            let mut read: Vec<u8> = if start + l <= hl {
                hap[start..start + l].to_vec()
            } else {
                (0..l).map(|_| b"ACGT"[next(4) as usize]).collect()
            };
            for _ in 0..next(7) {
                let p = next(l as u64) as usize;
                read[p] = if it % 53 == 0 { b'N' } else { b"ACGT"[next(4) as usize] };
            }
            let est_p = if next(4) == 0 {
                next(2 * hl as u64) as usize
            } else {
                start.saturating_add_signed(next(21) as isize - 10)
            };
            let delta = next(81) as isize - 40;
            let plain = ungapped_scan_hap(&read, &hap, est_p, delta);
            let mut idx = None;
            match ungapped_scan_hap_seeded(&read, &hap, &mut idx, est_p, delta, &mut cand) {
                FastScan::Exact(p, mm) => {
                    assert_eq!((p, mm), (plain.1, plain.2), "iteration {it}");
                }
                FastScan::Deferred => assert!(plain.2 > 2, "iteration {it}: deferred {plain:?}"),
            }
        }
        // Branch 4 (deferred position resolved for Smith-Waterman) runs inside the realigner.
        let mut c = super::realign_equiv::SimCfg::wgs(60_000, 21);
        c.indel_rate = 1.0 / 500.0;
        let sim = super::realign_equiv::simulate(&c);
        let p = &sim.p;
        let (ua, na) = realign_windows(&sim.windows, &p.reads, &p.packed, &p.cigs, &sim.refseq);
        let (ub, nb) =
            super::legacy::realign_windows(&sim.windows, &p.reads, &p.packed, &p.cigs, &sim.refseq);
        assert_eq!(na, nb);
        let fa: Vec<_> =
            ua.iter().map(|u| (u.read_idx, u.new_pos, u.new_end, cv(&u.cig))).collect();
        let fb: Vec<_> =
            ub.iter().map(|u| (u.read_idx, u.new_pos, u.new_end, cv(&u.cig))).collect();
        assert_eq!(fa, fb);
        let k: Vec<u64> = SEED_BRANCHES.iter().map(|a| a.load(Relaxed)).collect();
        eprintln!("[seeded-scan] branches {k:?}");
        assert!(k.iter().all(|&v| v > 0), "seeded-scan branch never exercised: {k:?}");
    }

    #[test]
    fn hap_dp_matches_frozen_reference_on_full_length_middles() {
        // Events pinned near both ends keep the DP middle close to the full window (up to
        // ~1200 x 1200); tandem repeats exercise score ties in all three states.
        let mut x = 0x9E37_79B9_7F4A_7C15u64;
        let mut next = move |k: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % k
        };
        let cv = |c: &[CigOp]| c.iter().map(|o| (o.len, o.op)).collect::<Vec<_>>();
        for it in 0..300 {
            let len = 600 + next(600) as usize;
            let unit: Vec<u8> = (0..1 + next(6)).map(|_| b"ACGT"[next(4) as usize]).collect();
            let r: Vec<u8> = (0..len)
                .map(|i| {
                    if it % 2 == 0 && next(20) != 0 {
                        unit[i % unit.len()]
                    } else {
                        b"ACGT"[next(4) as usize]
                    }
                })
                .collect();
            let mut h = r.clone();
            let lo = next(4) as usize;
            for _ in 0..next(5) {
                let p = 10 + next((h.len() - 20) as u64) as usize;
                match next(3) {
                    0 => h[p] = b"ACGT"[next(4) as usize],
                    1 => {
                        let l = 1 + next(40) as usize;
                        h.drain(p..(p + l).min(h.len() - 10));
                    }
                    _ => {
                        let ins: Vec<u8> =
                            (0..1 + next(40)).map(|_| b"ACGT"[next(4) as usize]).collect();
                        h.splice(p..p, ins);
                    }
                }
            }
            h[lo] = if h[lo] == b'G' { b'T' } else { b'G' };
            let hi = h.len() - 1 - next(4) as usize;
            h[hi] = if h[hi] == b'A' { b'C' } else { b'A' };
            assert_eq!(
                cv(&align_hap_to_ref(&r, &h)),
                cv(&super::legacy::align_hap_to_ref(&r, &h)),
                "iteration {it}"
            );
        }
    }

    #[test]
    fn fine_stripes_match_single_stripe() {
        use super::realign_equiv::{SimCfg, simulate};
        let mut odd = SimCfg::wgs(60_000, 31);
        odd.odd_ref = true;
        odd.indel_rate = 1.0 / 900.0;
        odd.depth = 45.0;
        for cfg in [SimCfg::wgs(60_000, 30), odd] {
            let sim = simulate(&cfg);
            let refseq = sim.refseq;
            let clen = refseq.len() as u32;
            let mut p = Pools {
                reads: Vec::new(),
                packed: sim.p.packed,
                cigs: sim.p.cigs,
            };
            // Coverage gaps: drop every read starting in two stretches.
            p.reads = sim
                .p
                .reads
                .into_iter()
                .filter(|r| {
                    !(14_200..21_700).contains(&r.pos) && !(40_000..47_000).contains(&r.pos)
                })
                .collect();
            let up = |a: u32, b: u32| refseq[a as usize..b as usize].to_ascii_uppercase();
            for c in (1000..clen - 1000).step_by(500) {
                for copy in 0..3u8 {
                    // Leading clip / insertion starting exactly at a stripe's halo upper edge.
                    let pos = c + PILE_HALO;
                    let mut seq = rand_seq(10, u64::from(c) + u64::from(copy));
                    seq.extend(up(pos, pos + 140));
                    p.push(pos, &seq, &[30], 60, copy & 1, &[(10, 3), (140, 0)]);
                    let mut seq = b"ACGTA".to_vec();
                    seq.extend(up(pos, pos + 145));
                    p.push(pos, &seq, &[30], 60, copy & 1, &[(5, 1), (145, 0)]);
                    // A 120 bp deletion across the cut, and a clip just inside it.
                    let mut seq = up(c - 100, c);
                    seq.extend(up(c + 20, c + 70));
                    p.push(c - 100, &seq, &[32], 60, copy & 1, &[(100, 0), (120, 2), (50, 0)]);
                    // A SNP candidate just below the cut, whose VAF context reaches the halo.
                    let mut seq = up(c - 1, c + 139);
                    seq[0] = if seq[0] == b'A' { b'C' } else { b'A' };
                    seq.extend(rand_seq(10, u64::from(c) * 7 + u64::from(copy)));
                    p.push(c - 1, &seq, &[25], 50, copy & 1, &[(140, 0), (10, 3)]);
                }
            }
            p.sort();
            assert_eq!(stripe_width(&p.reads), PREP_STRIPE_BP);
            let (rd, pk, cg) = (&p.reads, &p.packed, &p.cigs);
            let ev_whole = variant_reads_hot_in(rd, pk, cg, &refseq, 0, clen);
            assert!(ev_whole.len() > 100);
            for w in [777, 1000, 2000, 5000, PREP_STRIPE_BP] {
                let ev = map_stripes(clen, w, |a, b| {
                    variant_reads_hot_positions(rd, pk, cg, &refseq, a, b)
                })
                .concat();
                assert_eq!(ev, ev_whole, "ev stripes of {w} bp");
            }
            let show = |o: &StripeOut| {
                (
                    format!("{:?}", o.0),
                    format!("{:?}", o.1),
                    o.2.iter().map(|f| f.to_bits()).collect::<Vec<_>>(),
                )
            };
            let pile_whole = show(&pileup_stripe_in(rd, pk, cg, &refseq, 0, clen));
            assert!(pile_whole.2.len() > 70 * 100);
            for w in [1000, 2000, 5000, PREP_STRIPE_BP] {
                let pile = merge_stripes(map_stripes(clen, w, |a, b| {
                    pileup_stripe(rd, pk, cg, &refseq, a, b)
                }));
                assert!(show(&pile) == pile_whole, "pileup stripes of {w} bp");
            }
            // Control: cuts off the 1000 bp tile grid expose the halo's upper edge.
            let off_grid = merge_stripes(map_stripes(clen, 1500, |a, b| {
                pileup_stripe(rd, pk, cg, &refseq, a, b)
            }));
            assert!(show(&off_grid) != pile_whole);
            // A read spanning more than the look-back keeps the original 4 Mbp stripes.
            let mut seq = up(30_000, 30_100);
            seq.extend(up(30_401, 30_451));
            p.push(30_000, &seq, &[30], 60, 0, &[(100, 0), (301, 4), (50, 0)]);
            assert_eq!(stripe_width(&p.reads), WIDE_STRIPE_BP);
            // Footprint narrowing is exact with such reads too: overlapping 451-610 bp spans
            // starting just below a tile edge, with a SNP and a clip near each end.
            for b in (2_000..clen - 2_000).step_by(3_000) {
                for (i, gap) in [301u32, 380, 460].into_iter().enumerate() {
                    let pos = b - 30 - 7 * i as u32;
                    let mut seq = up(pos, pos + 100);
                    seq[3] = if seq[3] == b'G' { b'T' } else { b'G' };
                    seq.extend(up(pos + 100 + gap, pos + 140 + gap));
                    seq.extend(rand_seq(8, u64::from(b) + i as u64));
                    let cig = [(100, 0), (gap, 4), (40, 0), (8, 3)];
                    p.push(pos, &seq, &[30], 60, i as u8 & 1, &cig);
                }
            }
            p.sort();
            let (rd, pk, cg) = (&p.reads, &p.packed, &p.cigs);
            for (a, b) in [(1_000, 2_000), (2_000, 3_000), (4_000, 5_000), (5_000, 7_000)]
                .into_iter()
                .chain((0..clen).step_by(1000).map(|a| (a, a + 1000)))
            {
                assert_eq!(
                    variant_reads_hot_positions(rd, pk, cg, &refseq, a, b),
                    variant_reads_hot_in(rd, pk, cg, &refseq, a, b),
                    "narrowed ev {a}-{b}"
                );
                assert!(
                    show(&pileup_stripe(rd, pk, cg, &refseq, a, b))
                        == show(&pileup_stripe_in(rd, pk, cg, &refseq, a, b)),
                    "narrowed pileup {a}-{b}"
                );
            }
        }
    }

    #[test]
    fn parallel_sort_reads_matches_serial_order() {
        let mut reads: Vec<CompactRead> = (0..220_000u32)
            .map(|i| CompactRead {
                pos: (mix64(u64::from(i)) % 10_000_000) as u32,
                ..CompactRead::default()
            })
            .collect();
        parallel_sort_reads(&mut reads, 10_000_000);
        assert!(reads.windows(2).all(|w| w[0].pos <= w[1].pos));
    }

    #[test]
    fn assemble_haplotypes_recovers_deletion_with_u128_kmers() {
        // Non-repetitive 120 bp reference window
        let ref_win = rand_seq(120, 42);
        // 3-bp deletion at offset 55..58
        let mut del_hap = Vec::with_capacity(117);
        del_hap.extend_from_slice(&ref_win[..55]);
        del_hap.extend_from_slice(&ref_win[58..]);

        let mut p = Pools::new();
        for _ in 0..4 {
            p.push(100, &del_hap, &[30], 60, 0, &[(55, 0), (3, 2), (62, 0)]);
        }
        let haps = assemble_haplotypes(&ref_win, &p.reads, &p.packed, 0, p.reads.len(), 100, 220);
        assert!(haps.contains(&ref_win));
        assert!(haps.contains(&del_hap), "expected 3-bp deletion haplotype to be assembled");
    }

    /// H3: a 70 bp reference duplicate forces k > 70 (beyond the old 64 cap); the SNP in the
    /// second copy is still assembled.
    #[test]
    fn assemble_haplotypes_resolves_70bp_repeat_with_large_k() {
        let a = rand_seq(60, 1);
        let r = rand_seq(70, 2);
        let b = rand_seq(40, 3);
        let c = rand_seq(60, 4);
        let ref_win: Vec<u8> = [&a[..], &r, &b, &r, &c].concat();
        assert_eq!(ref_win.len(), 300);
        assert!(dbg_min_k(&ref_win, 101).unwrap() >= 71);
        let snp_at = 60 + 70 + 40 + 35;
        let mut alt = ref_win.clone();
        alt[snp_at] = if alt[snp_at] == b'A' { b'C' } else { b'A' };
        let mut p = Pools::new();
        for off in (0..=150).step_by(15) {
            p.push(
                1000 + off as u32,
                &alt[off..off + 150],
                &[30],
                60,
                0,
                &[(150, 0)],
            );
        }
        let haps = assemble_haplotypes(&ref_win, &p.reads, &p.packed, 0, p.reads.len(), 1020, 1280);
        assert_eq!(haps.len(), 2, "REF + SNP haplotype expected");
        assert!(haps.contains(&ref_win));
        assert!(haps.contains(&alt));
    }

    /// H4: the wide band recovers a 30 bp deletion the old ±24 band could not.
    #[test]
    fn banded_local_sw_recovers_30bp_deletion() {
        let hap = rand_seq(400, 7);
        let read: Vec<u8> = [&hap[100..170], &hap[200..280]].concat();
        let mut bt = Vec::new();
        let a = align_read_sw(&read, &hap, 100, true, &mut bt).expect("alignment");
        assert_eq!(a.aln.hap_start, 100);
        assert_eq!(
            a.aln.cig.iter().map(|c| (c.len, c.op)).collect::<Vec<_>>(),
            vec![(70, 0), (30, 2), (80, 0)]
        );
        assert!(a.aln.score >= sw_score_threshold(read.len()));
        // The narrow band cannot reach the far diagonal: it clips or hits the edge, so
        // `align_read_sw` without a hint must still widen to the same answer.
        let n = banded_local_sw(&read, &hap, 100, SW_BAND_NARROW, &mut bt).expect("narrow");
        assert!(n.edge_hit || n.clipped > SW_WIDE_EVENT || n.aln.score < a.aln.score);
        let auto = align_read_sw(&read, &hap, 100, false, &mut bt).expect("auto");
        assert_eq!(auto.aln.score, a.aln.score);
    }

    /// H2: upstream `GetBestReadAlignment` tie-breaking over ascending haplotype scores.
    #[test]
    fn choose_best_haplotype_ties_go_to_best_supported_alt() {
        // Order ascending by haplotype score: hap 2 (REF) < hap 0 < hap 1.
        let order = [2usize, 0, 1];
        let ref_idx = Some(2);
        // All three tie: the last (best supported) ALT wins.
        assert_eq!(choose_best_haplotype(&order, ref_idx, |_| 500), Some(1));
        // REF strictly higher wins.
        assert_eq!(
            choose_best_haplotype(&order, ref_idx, |h| if h == 2 { 510 } else { 500 }),
            Some(2)
        );
        // REF last in order but tied with an ALT: ALT keeps it.
        let order2 = [0usize, 2];
        assert_eq!(choose_best_haplotype(&order2, Some(2), |_| 400), Some(0));
        // No positive score: no alignment.
        assert_eq!(choose_best_haplotype(&order, ref_idx, |_| 0), None);
    }

    /// C2: VARIANT_READS selector thresholds and indel spreading.
    #[test]
    fn variant_reads_selector_matches_upstream_rules() {
        let refseq = rand_seq(4000, 11);
        let mut p = Pools::new();
        // SNP at 1200 in 2 reads, BQ 30, MQ 60 -> hot.
        for _ in 0..2 {
            let mut s = refseq[1150..1300].to_vec();
            s[50] = if s[50] == b'A' { b'C' } else { b'A' };
            p.push(1150, &s, &[30], 60, 0, &[(150, 0)]);
        }
        // SNP at 1300 in 2 reads but BQ 15 or MQ 10 -> not hot.
        for (bq, mq) in [(15u8, 60u8), (30, 10)] {
            let mut s = refseq[1250..1400].to_vec();
            s[50] = if s[50] == b'A' { b'C' } else { b'A' };
            let mut bqs = vec![30u8; 150];
            bqs[50] = bq;
            p.push(1250, &s, &bqs, mq, 0, &[(150, 0)]);
        }
        // 3 bp insertion after anchor 1500 in 2 reads -> [1498, 1504).
        for _ in 0..2 {
            let s: Vec<u8> = [&refseq[1450..1501], b"GTA".as_slice(), &refseq[1501..1597]].concat();
            p.push(1450, &s, &[30], 60, 0, &[(51, 0), (3, 1), (96, 0)]);
        }
        // 4 bp deletion after anchor 1700 in 2 reads -> [1701, 1705).
        for _ in 0..2 {
            let s: Vec<u8> = [&refseq[1650..1701], &refseq[1705..1804]].concat();
            p.push(1650, &s, &[30], 60, 0, &[(51, 0), (4, 2), (99, 0)]);
        }
        // SNP at 2500 in 301 reads -> above the 300 maximum.
        for _ in 0..301 {
            let mut s = refseq[2450..2600].to_vec();
            s[50] = if s[50] == b'A' { b'C' } else { b'A' };
            p.push(2450, &s, &[30], 60, 0, &[(150, 0)]);
        }
        p.sort();
        let hot = variant_reads_hot_positions(&p.reads, &p.packed, &p.cigs, &refseq, 0, 4000);
        assert!(hot.contains(&1200));
        assert!(!hot.contains(&1300));
        let ins: Vec<u32> = hot
            .iter()
            .copied()
            .filter(|&x| (1490..1510).contains(&x))
            .collect();
        assert_eq!(ins, (1498..1504).collect::<Vec<_>>());
        let del: Vec<u32> = hot
            .iter()
            .copied()
            .filter(|&x| (1690..1710).contains(&x))
            .collect();
        assert_eq!(del, (1701..1705).collect::<Vec<_>>());
        assert!(!hot.contains(&2500));
        // Stripe seams do not change the answer.
        let mut split = variant_reads_hot_positions(&p.reads, &p.packed, &p.cigs, &refseq, 0, 1502);
        split.extend(variant_reads_hot_positions(
            &p.reads, &p.packed, &p.cigs, &refseq, 1502, 4000,
        ));
        assert_eq!(split, hot);
    }

    /// H1: ±80 bp padding, chaining within 160 bp, and the 1000 bp window cap.
    #[test]
    fn build_windows_pads_merges_and_drops_oversized() {
        assert_eq!(
            build_windows(&[1000, 1100, 1300], 1_000_000),
            vec![(920, 1180), (1220, 1380)]
        );
        // Positions chained over > 840 bp give a > 1000 bp window, which is skipped.
        let chain: Vec<u32> = (0..12).map(|i| 5000 + i * 100).collect();
        assert!(build_windows(&chain, 1_000_000).is_empty());
        assert_eq!(build_windows(&[30], 1_000), vec![(0, 110)]);
    }

    fn snp_base(rb: u8) -> u8 {
        if rb == b'A' { b'C' } else { b'A' }
    }

    /// C1: all-reads (low-BQ included) Small Model features and VAF context.
    #[test]
    fn pileup_small_model_features_use_all_reads_tally() {
        let refseq = rand_seq(3000, 21);
        let pos = 1500u32;
        let mut p = Pools::new();
        let mk = |alt: bool, bq: u8| {
            let mut s = refseq[1450..1600].to_vec();
            if alt {
                s[50] = snp_base(s[50]);
            }
            let mut bqs = vec![30u8; 150];
            bqs[50] = bq;
            (s, bqs)
        };
        for (alt, bq, n) in [(false, 30u8, 6), (false, 5, 3), (true, 30, 4), (true, 5, 1)] {
            for _ in 0..n {
                let (s, bqs) = mk(alt, bq);
                p.push(1450, &s, &bqs, 60, 0, &[(150, 0)]);
            }
        }
        p.sort();
        let (sites, examples, feats) =
            pileup_stripe(&p.reads, &p.packed, &p.cigs, &refseq, 0, 3000);
        assert_eq!(sites.len(), 1);
        let s = &sites[0];
        assert_eq!(s.pos, pos);
        assert_eq!(s.ref_cnt, 6);
        assert_eq!(s.dp, 10);
        assert_eq!(s.alts[0].stat.cnt, 4);
        assert_eq!(s.alts[0].stat_all.cnt, 5);
        assert_eq!(examples.len(), 1);
        assert_eq!(feats.len(), 70);
        assert_eq!(feats[0], 9.0); // all REF reads
        assert_eq!(feats[1], 5.0); // all ALT reads
        assert_eq!(feats[2], 14.0);
        assert_eq!(feats[3], 14.0); // total depth = all REF + all non-ref
        assert_eq!(feats[4], (100 * 5 / 14) as f32);
        // VAF context at delta 0 (feature 19 + 25): candidate position, so read_alleles holds
        // every REF and ALT read (14) over hq REF (6) + 14.
        assert_eq!(feats[19 + 25], (100 * 14 / 20) as f32);
        // A non-candidate neighbour has no non-ref reads.
        assert_eq!(feats[19 + 24], 0.0);
    }

    /// C1: VAF context is zero outside the candidate's 1000 bp tile.
    #[test]
    fn pileup_vaf_context_masks_outside_partition() {
        let refseq = rand_seq(3000, 31);
        let mut p = Pools::new();
        // Candidate SNP at 2005 (tile [2000, 3000)); every read also carries a SNP at 1990
        // (tile [1000, 2000)), 15 bp to the left.
        for alt in [true, true, true, false, false] {
            let mut s = refseq[1950..2100].to_vec();
            s[40] = snp_base(s[40]);
            if alt {
                s[55] = snp_base(s[55]);
            }
            p.push(1950, &s, &[30], 60, 0, &[(150, 0)]);
        }
        p.sort();
        let (sites, _ex, feats) = pileup_stripe(&p.reads, &p.packed, &p.cigs, &refseq, 0, 3000);
        let i = sites
            .iter()
            .position(|s| s.pos == 2005)
            .expect("candidate at 2005");
        let row = &feats[i * 70..(i + 1) * 70];
        assert_eq!(
            row[19 + 25 - 15],
            0.0,
            "position 1990 lies in the previous tile"
        );
        let j = sites
            .iter()
            .position(|s| s.pos == 1990)
            .expect("candidate at 1990");
        let row_j = &feats[j * 70..(j + 1) * 70];
        assert_eq!(row_j[19 + 25], 100.0);
    }

    /// M3 + L2: insertion alleles keyed by their anchor base; deletions up to 120 bp.
    #[test]
    fn pileup_keys_indels_by_anchor_and_accepts_long_deletions() {
        let mut refseq = rand_seq(3000, 41);
        refseq[999] = b'C';
        let mut p = Pools::new();
        // Insertion of "TT" after 999: 3 reads with the reference anchor C, 3 reads whose own
        // anchor base is G (a SNP at the anchor).
        for anchor in *b"CCCGGG" {
            let mut s: Vec<u8> =
                [&refseq[950..1000], b"TT".as_slice(), &refseq[1000..1098]].concat();
            s[49] = anchor;
            p.push(950, &s, &[30], 60, 0, &[(50, 0), (2, 1), (98, 0)]);
        }
        // 100 bp deletion after anchor 2000 in 4 reads.
        for _ in 0..4 {
            let s: Vec<u8> = [&refseq[1900..2001], &refseq[2101..2150]].concat();
            p.push(1900, &s, &[30], 60, 0, &[(101, 0), (100, 2), (49, 0)]);
        }
        p.sort();
        let (sites, _ex, _f) = pileup_stripe(&p.reads, &p.packed, &p.cigs, &refseq, 0, 3000);
        let s = sites.iter().find(|s| s.pos == 999).expect("insertion site");
        let ins: Vec<&AltAllele> = s.alts.iter().filter(|a| a.kind == 1).collect();
        assert_eq!(ins.len(), 2);
        let mut alts: Vec<Vec<u8>> = ins.iter().map(|a| a.vcf_alt.clone()).collect();
        alts.sort();
        assert_eq!(alts, vec![b"CTT".to_vec(), b"GTT".to_vec()]);
        assert!(ins.iter().all(|a| a.stat.cnt == 3));
        let d = sites
            .iter()
            .find(|s| s.pos == 2000)
            .expect("100 bp deletion site");
        assert_eq!(d.alts[0].kind, 2);
        assert_eq!(d.alts[0].indel_len, -100);
        assert_eq!(d.ref_seq.len(), 101);
        assert_eq!(d.alts[0].vcf_alt, vec![refseq[2000]]);
    }

    /// H1-H4 end to end: selector -> windows -> assembly -> read-to-haplotype realignment ->
    /// pileup. Soft-clipped, N-carrying and mismatch-dense ALT reads all end up with the
    /// 30 bp deletion; REF reads are untouched; every update is a valid alignment.
    #[test]
    fn realign_windows_moves_softclipped_reads_onto_30bp_deletion() {
        let mut refseq = rand_seq(3000, 51);
        // Make the deletion [1500, 1530) left-aligned at anchor 1499.
        if refseq[1529] == refseq[1499] {
            refseq[1529] = snp_base(refseq[1499]);
            if refseq[1529] == refseq[1499] {
                refseq[1529] = b'G';
            }
        }
        let alt: Vec<u8> = [&refseq[..1500], &refseq[1530..]].concat();
        // ALT coordinate of reference position `p` (< 1500).
        let alt_read = |p: usize| alt[p..p + 150].to_vec();
        let mut p = Pools::new();
        let mut ref_ids = Vec::new();
        for pos in (1250..=1650).step_by(50) {
            ref_ids.push(p.reads.len());
            p.push(
                pos,
                &refseq[pos as usize..pos as usize + 150],
                &[30],
                60,
                0,
                &[(150, 0)],
            );
        }
        // (read start on the reference, kind): 0 = correct aM30DbM, 1 = aM bS, 2 = aS bM.
        let alt_specs: [(usize, u8); 7] = [
            (1400, 0),
            (1420, 0),
            (1440, 0),
            (1360, 1),
            (1380, 1),
            (1460, 2),
            (1480, 2),
        ];
        let push_alt = |p: &mut Pools, start: usize, kind: u8, seq: &[u8]| {
            let a = (1500 - start) as u32;
            let b = 150 - a;
            match kind {
                0 => p.push(start as u32, seq, &[30], 60, 0, &[(a, 0), (30, 2), (b, 0)]),
                1 => p.push(start as u32, seq, &[30], 60, 0, &[(a, 0), (b, 3)]),
                _ => p.push(1530, seq, &[30], 60, 0, &[(a, 3), (b, 0)]),
            }
        };
        let mut alt_starts = Vec::new();
        for &(start, kind) in &alt_specs {
            push_alt(&mut p, start, kind, &alt_read(start));
            alt_starts.push(start);
        }
        // One read with an N, one with three mismatches (forces the SW fallback).
        let mut n_read = alt_read(1450);
        n_read[70] = b'N';
        push_alt(&mut p, 1450, 2, &n_read);
        alt_starts.push(1450);
        let mut mm_read = alt_read(1410);
        for i in [10usize, 20, 100] {
            mm_read[i] = snp_base(mm_read[i]);
        }
        push_alt(&mut p, 1410, 1, &mm_read);
        alt_starts.push(1410);
        let n_alt = alt_starts.len();
        let ref_before: Vec<(u32, Vec<u32>)> = ref_ids
            .iter()
            .map(|&i| {
                let r = &p.reads[i];
                (
                    r.pos,
                    p.cigs[r.cig_off as usize..r.cig_off as usize + r.n_cig as usize].to_vec(),
                )
            })
            .collect();
        // Keep the original read identity through the sort: seq_off is unique per read.
        let ref_offs: Vec<u64> = ref_ids.iter().map(|&i| p.reads[i].seq_off).collect();
        p.sort();

        let hot = variant_reads_hot_positions(&p.reads, &p.packed, &p.cigs, &refseq, 0, 3000);
        assert_eq!(hot, (1499..1531).collect::<Vec<_>>());
        let windows = build_windows(&hot, 3000);
        assert_eq!(windows, vec![(1419, 1610)]);
        let (updates, n_asm) = realign_windows(&windows, &p.reads, &p.packed, &p.cigs, &refseq);
        assert_eq!(n_asm, 1);
        for u in &updates {
            let rd = &p.reads[u.read_idx];
            let q: u32 = u
                .cig
                .iter()
                .filter(|c| matches!(c.op, 0 | 1 | 3))
                .map(|c| c.len)
                .sum();
            let r: u32 = u
                .cig
                .iter()
                .filter(|c| matches!(c.op, 0 | 2 | 4))
                .map(|c| c.len)
                .sum();
            assert_eq!(
                q,
                u32::from(rd.seq_len),
                "query length of {:?}",
                u.cig.iter().map(|c| (c.len, c.op)).collect::<Vec<_>>()
            );
            assert_eq!(u.new_end, u.new_pos + r);
            assert!(u.new_end <= 3000);
            assert!(u.cig.iter().all(|c| c.len > 0));
            assert!(!matches!(u.cig.first().map(|c| c.op), Some(1 | 2)));
            assert!(!matches!(u.cig.last().map(|c| c.op), Some(1 | 2)));
            assert!(!ref_offs.contains(&rd.seq_off), "REF read realigned");
        }
        // Apply as `prepare_contig` does.
        for u in updates {
            let rd = &mut p.reads[u.read_idx];
            rd.pos = u.new_pos;
            rd.end_pos = u.new_end;
            rd.cig_off = p.cigs.len() as u64;
            rd.n_cig = u.cig.len() as u16;
            for c in u.cig {
                p.cigs.push((c.len << 4) | u32::from(c.op));
            }
        }
        p.sort();
        let cig_of = |r: &CompactRead| -> Vec<(u32, u32)> {
            p.cigs[r.cig_off as usize..r.cig_off as usize + r.n_cig as usize]
                .iter()
                .map(|&w| (w >> 4, w & 0xF))
                .collect()
        };
        for (off, (pos, cig)) in ref_offs.iter().zip(&ref_before) {
            let r = p.reads.iter().find(|r| r.seq_off == *off).unwrap();
            assert_eq!(
                (r.pos, cig_of(r)),
                (*pos, cig.iter().map(|&w| (w >> 4, w & 0xF)).collect())
            );
        }
        let mut alt_cigs: Vec<(u32, Vec<(u32, u32)>)> = p
            .reads
            .iter()
            .filter(|r| !ref_offs.contains(&r.seq_off))
            .map(|r| (r.pos, cig_of(r)))
            .collect();
        alt_cigs.sort();
        let mut want: Vec<(u32, Vec<(u32, u32)>)> = alt_starts
            .iter()
            .map(|&st| {
                let a = (1500 - st) as u32;
                (st as u32, vec![(a, 0), (30, 2), (150 - a, 0)])
            })
            .collect();
        want.sort();
        assert_eq!(alt_cigs, want);

        let (sites, _ex, _f) = pileup_stripe(&p.reads, &p.packed, &p.cigs, &refseq, 0, 3000);
        let d = sites.iter().find(|s| s.pos == 1499).expect("deletion site");
        let del = d
            .alts
            .iter()
            .find(|a| a.kind == 2 && a.indel_len == -30)
            .expect("30D allele");
        assert_eq!(usize::from(del.stat.cnt), n_alt);
    }

    /// M3: an indel anchored on an N or carrying an N is not an allele and does not supersede
    /// the anchor's match base.
    #[test]
    fn indel_allele_anchor_follows_make_indel_read_allele() {
        let refseq = b"ACGTACGTAC".to_vec();
        let pk = |s: &[u8]| -> Vec<u8> {
            s.iter()
                .map(|&b| {
                    let bi = base_to_2bit(b);
                    if bi >= 4 { 0x3F } else { (bi << 6) | 30 }
                })
                .collect()
        };
        let ins = (2u32 << 4) | 1;
        assert_eq!(
            indel_allele_anchor(&pk(b"ACGTT"), 3, 3, ins, &refseq),
            Some(b'G')
        );
        assert_eq!(indel_allele_anchor(&pk(b"ACNTT"), 3, 3, ins, &refseq), None);
        assert_eq!(indel_allele_anchor(&pk(b"ACGNT"), 3, 3, ins, &refseq), None);
        // Insertion at the read start uses the reference base before it.
        assert_eq!(
            indel_allele_anchor(&pk(b"TTACG"), 0, 3, ins, &refseq),
            Some(b'G')
        );
        let del = (3u32 << 4) | 2;
        assert_eq!(
            indel_allele_anchor(&pk(b"ACGAC"), 3, 3, del, &refseq),
            Some(b'G')
        );
        let long_del = ((MAX_INDEL_LEN as u32 + 1) << 4) | 2;
        assert_eq!(
            indel_allele_anchor(&pk(b"ACG"), 3, 3, long_del, &refseq),
            None
        );
    }

    #[test]
    fn compose_read_to_ref_cancels_adjacent_ins_del() {
        // 6D read aligned to an 8D haplotype (`50M 2I 50M` composed with `50M 8D 50M`)
        // must collapse `2I 8D` -> `2M 6D` (`52M 6D 50M`), preserving query=102, ref=108.
        let hap_8d = [
            CigOp { len: 50, op: 0 },
            CigOp { len: 8, op: 2 },
            CigOp { len: 50, op: 0 },
        ];
        let rd_2i = [
            CigOp { len: 50, op: 0 },
            CigOp { len: 2, op: 1 },
            CigOp { len: 50, op: 0 },
        ];
        let (p0, p1, cig) = compose_read_to_ref(100, &hap_8d, 0, &rd_2i).expect("6D composed");
        assert_eq!((p0, p1), (100, 208));
        let ops: Vec<(u32, u8)> = cig.iter().map(|c| (c.len, c.op)).collect();
        assert_eq!(ops, vec![(52, 0), (6, 2), (50, 0)]);

        // Symmetric: 6I read aligned to an 8I haplotype (`50M 2D 50M` on `50M 8I 50M`)
        // cancels directly to `50M 6I 50M` (query=106, ref=100).
        let hap_8i = [
            CigOp { len: 50, op: 0 },
            CigOp { len: 8, op: 1 },
            CigOp { len: 50, op: 0 },
        ];
        let rd_2d = [
            CigOp { len: 50, op: 0 },
            CigOp { len: 2, op: 2 },
            CigOp { len: 56, op: 0 },
        ];
        let (q0, q1, qcig) = compose_read_to_ref(100, &hap_8i, 0, &rd_2d).expect("6I composed");
        assert_eq!((q0, q1), (100, 200));
        let qops: Vec<(u32, u8)> = qcig.iter().map(|c| (c.len, c.op)).collect();
        assert_eq!(qops, vec![(50, 0), (6, 1), (50, 0)]);
    }

    #[test]
    fn variant_reads_groups_varying_length_soft_clips() {
        let refseq = rand_seq(3000, 77);
        let mut p = Pools::new();
        // Two trailing soft-clips of different lengths (11S vs 29S) at the exact same anchor 1500
        // must sum together under canonical SOFT_CLIP to mark position 1500 hot.
        let s1: Vec<u8> = [&refseq[1362..1501], b"GCTAGCTAGCT".as_slice()].concat();
        let s2: Vec<u8> = [
            &refseq[1380..1501],
            b"GCTAGCTAGCTTTTTAAAAACCCCCGGGG".as_slice(),
        ]
        .concat();
        p.push(1362, &s1, &[30], 60, 0, &[(139, 0), (11, 3)]);
        p.push(1380, &s2, &[30], 60, 0, &[(121, 0), (29, 3)]);
        p.sort();
        let hot = variant_reads_hot_positions(&p.reads, &p.packed, &p.cigs, &refseq, 0, 3000);
        assert!(hot.contains(&1500));
    }

    #[test]
    fn gvcf_counts_match_allelecounter_for_indels_softclips_mq_bq_and_targets() {
        let mut refseq = b"ACGTACGTACGT".to_vec();
        refseq[9] = b'N';
        let mut p = Pools::new();
        // Read 1: MQ=60, full match 12M, BQ=30 -> ref+total at ACGT, total-only at pos 9 ('N')
        p.push(0, b"ACGTACGTACGT", &[30], 60, 0, &[(12, 0)]);
        // Read 2: MQ=4 (below MQ >= 5) -> completely ignored
        p.push(0, b"ACGTACGTACGT", &[30], 4, 0, &[(12, 0)]);
        // Read 3: MQ=20, pos 2 mismatch (G->A), pos 3 BQ=5 (skipped), 2D anchored at pos 4 over pos 5..7
        //         Upstream AlleleCounter: pos 4 anchor is superseded (counts as non-ref at pos 4),
        //         deleted bases pos 5..7 are NOT counted!
        let seq3 = b"ACATATACG";
        let bq3 = [30, 30, 30, 5, 30, 30, 30, 30, 30];
        p.push(0, seq3, &bq3, 20, 0, &[(5, 0), (2, 2), (4, 0)]);
        // Read 4: MQ=30, 2bp insertion "GG" anchored at pos 1 (2M 2I 10M) -> pos 1 superseded (non-ref!)
        let seq4 = b"ACGGGTACGTACGT";
        p.push(0, seq4, &[30], 30, 0, &[(2, 0), (2, 1), (10, 0)]);
        // Read 5: MQ=30, trailing 3S soft-clip anchored at pos 7 (8M 3S) -> pos 7 superseded (non-ref!)
        let seq5 = b"ACGTACGTAAA";
        p.push(0, seq5, &[30], 30, 0, &[(8, 0), (3, 3)]);
        p.sort();

        let counts = compute_gvcf_counts(&p.reads, &p.packed, &p.cigs, &refseq, 12, None);
        let GvcfCounts::Spans(spans) = counts else {
            panic!("expected Spans");
        };
        assert_eq!(spans.len(), 1);
        let c = &spans[0].counts;
        assert_eq!(c[0], (4, 4)); // Reads 1, 3, 4, 5 all match A
        assert_eq!(c[1], (3, 4)); // Reads 1, 3, 5 match C; Read 4 insertion supersedes pos 1 -> non-ref!
        assert_eq!(c[2], (3, 4)); // Reads 1, 4, 5 match G; Read 3 mismatches A
        assert_eq!(c[3], (3, 3)); // Read 3 has BQ=5 -> ignored; Reads 1, 4, 5 match T
        assert_eq!(c[4], (3, 4)); // Reads 1, 4, 5 match A; Read 3 2D supersedes anchor pos 4 -> non-ref!
        assert_eq!(c[5], (3, 3)); // Deleted pos 5: Read 3 NOT counted! Reads 1, 4, 5 match C
        assert_eq!(c[6], (3, 3)); // Deleted pos 6: Read 3 NOT counted! Reads 1, 4, 5 match G
        assert_eq!(c[7], (3, 4)); // Reads 1, 3, 4 match T; Read 5 trailing 3S supersedes pos 7 -> non-ref!
        assert_eq!(c[9], (0, 3)); // Non-ACGT ref base 'N': Reads 1, 3, 4 -> total=3, ref=0

        // Target interval subset [2, 8)
        let sub = compute_gvcf_counts(&p.reads, &p.packed, &p.cigs, &refseq, 12, Some(&[(2, 8)]));
        let GvcfCounts::Spans(sub_spans) = sub else {
            panic!("expected targeted Spans");
        };
        assert_eq!(sub_spans.len(), 1);
        assert_eq!((sub_spans[0].start, sub_spans[0].end), (2, 8));
        assert_eq!(sub_spans[0].counts, c[2..8]);
    }

    #[test]
    fn pileup_target_filtering_keeps_overlapping_sites_only() {
        let refseq = rand_seq(3000, 99);
        let mut p = Pools::new();
        // Place two homozygous SNPs at pos 500 and pos 1500
        let alt500 = if refseq[500] == b'A' { b'G' } else { b'A' };
        let alt1500 = if refseq[1500] == b'C' { b'T' } else { b'C' };
        for _ in 0..10 {
            let mut s1 = refseq[450..550].to_vec();
            s1[50] = alt500;
            p.push(450, &s1, &[30], 60, 0, &[(100, 0)]);
            let mut s2 = refseq[1450..1550].to_vec();
            s2[50] = alt1500;
            p.push(1450, &s2, &[30], 60, 0, &[(100, 0)]);
        }
        p.sort();
        let (all_sites, _, _) =
            pileup_stripe_targeted(&p.reads, &p.packed, &p.cigs, &refseq, 0, 3000, None, true);
        assert_eq!(all_sites.iter().map(|s| s.pos).collect::<Vec<_>>(), vec![500, 1500]);

        let (filt_sites, filt_ex, filt_feats) = pileup_stripe_targeted(
            &p.reads,
            &p.packed,
            &p.cigs,
            &refseq,
            0,
            3000,
            Some(&[(1490, 1510)]),
            true,
        );
        assert_eq!(filt_sites.iter().map(|s| s.pos).collect::<Vec<_>>(), vec![1500]);
        assert_eq!(filt_ex.len(), 1);
        assert_eq!(filt_ex[0].site_idx, 0);
        assert_eq!(filt_feats.len(), 70);

        // WES / no-Small-Model mode skips building the 70 Small Model features
        let (wes_sites, wes_ex, wes_feats) = pileup_stripe_targeted(
            &p.reads,
            &p.packed,
            &p.cigs,
            &refseq,
            0,
            3000,
            Some(&[(1490, 1510)]),
            false,
        );
        assert_eq!(wes_sites.len(), 1);
        assert_eq!(wes_ex.len(), 1);
        assert!(wes_feats.is_empty());
    }
}
