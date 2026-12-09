//! Pass 2 CPU preparation per contig (100% safe Rust, zero `unsafe`):
//! 1. Zero-copy `MappedFile` scan of `t{cid}.bin`
//! 2. 16-way parallel Picard-style MarkDuplicates (`dup_k1, dup_k2, mate_idx`, max `pair_q15`)
//! 3. Compact 1-byte-per-base packed read pool (`(base2b << 6) | min(bq, 62)`, `0x3F = 'N'`)
//! 4. Parallel 16-bucket coordinate sort
//! 5. Stack-banded `±24` windowed de Bruijn local realigner (`k = 15..63`)
//! 6. Cache-hot 4 Mbp striped lock-free pileup (±25 bp halo) + candidate & 70-feature Small Model extraction

use std::collections::HashMap;
use std::io;
use std::path::Path;
use std::time::Instant;

use bmb_mem::read_file_pagebuf;
use rayon::prelude::*;

use crate::align::{CigOp, ContigManifest, MAX_READ_LEN, PACKED_HDR_BYTES};
use crate::index::{base_to_2bit, bit2_to_ascii, mix64};

#[derive(Debug, Clone, Copy, Default)]
pub struct BaseStat {
    pub cnt: u16,
    pub sum_rev: u16,
    pub sum_mq: u32,
    pub sum_bq: u32,
}

#[derive(Debug, Clone, Copy, Default)]
struct PosPileup {
    dp_hq: u16,
    dp_all: u16,
    nonref_all: u16,
    b: [BaseStat; 4],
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
    pub ins_seq: Vec<u8>,
    pub vcf_alt: Vec<u8>,
    pub stat: BaseStat,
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
        const NEG: i32 = -100_000_000;
        const MATCH: i32 = 2;
        const MISMATCH: i32 = -4;
        const GOPEN: i32 = -6;
        const GEXT: i32 = -1;
        let w = m + 1;
        let sz = (n + 1) * w;
        let mut m_dp = vec![NEG; sz];
        let mut i_dp = vec![NEG; sz];
        let mut d_dp = vec![NEG; sz];
        let mut bt_m = vec![0u8; sz];
        let mut bt_i = vec![0u8; sz];
        let mut bt_d = vec![0u8; sz];

        m_dp[0] = 0;
        for j in 1..=m {
            i_dp[j] = GOPEN + (j as i32 - 1) * GEXT;
            bt_i[j] = u8::from(j != 1);
        }
        for i in 1..=n {
            d_dp[i * w] = GOPEN + (i as i32 - 1) * GEXT;
            bt_d[i * w] = if i == 1 { 0 } else { 2 };
        }
        for i in 1..=n {
            let rb = r_mid[i - 1];
            for j in 1..=m {
                let idx = i * w + j;
                let sc = if rb == h_mid[j - 1] { MATCH } else { MISMATCH };
                let p = (i - 1) * w + (j - 1);
                let mut bm = m_dp[p];
                let mut bms = 0u8;
                if i_dp[p] > bm {
                    bm = i_dp[p];
                    bms = 1;
                }
                if d_dp[p] > bm {
                    bm = d_dp[p];
                    bms = 2;
                }
                m_dp[idx] = bm + sc;
                bt_m[idx] = bms;

                let pi = i * w + (j - 1);
                let oi = m_dp[pi] + GOPEN;
                let ei = i_dp[pi] + GEXT;
                if ei >= oi {
                    i_dp[idx] = ei;
                    bt_i[idx] = 1;
                } else {
                    i_dp[idx] = oi;
                    bt_i[idx] = 0;
                }

                let pd = (i - 1) * w + j;
                let od = m_dp[pd] + GOPEN;
                let ed = d_dp[pd] + GEXT;
                if ed >= od {
                    d_dp[idx] = ed;
                    bt_d[idx] = 2;
                } else {
                    d_dp[idx] = od;
                    bt_d[idx] = 0;
                }
            }
        }
        let end_idx = n * w + m;
        let mut state = 0u8;
        let mut best = m_dp[end_idx];
        if i_dp[end_idx] > best {
            best = i_dp[end_idx];
            state = 1;
        }
        if d_dp[end_idx] > best {
            state = 2;
        }
        let mut rev = Vec::with_capacity(n + m);
        let (mut i, mut j) = (n, m);
        while i > 0 || j > 0 {
            let idx = i * w + j;
            if state == 0 {
                rev.push(CigOp { len: 1, op: 0 });
                state = bt_m[idx];
                i -= 1;
                j -= 1;
            } else if state == 1 {
                rev.push(CigOp { len: 1, op: 1 });
                state = bt_i[idx];
                j -= 1;
            } else {
                rev.push(CigOp { len: 1, op: 2 });
                state = bt_d[idx];
                i -= 1;
            }
        }
        rev.reverse();
        raw_cig.extend_from_slice(&rev);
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

#[derive(Clone, Copy)]
struct DbgEdge {
    to: usize,
    w: i32,
    is_ref: bool,
}

fn assemble_haplotypes(
    ref_win: &[u8],
    reads: &[CompactRead],
    packed_pool: &[u8],
    r_lo: usize,
    r_hi: usize,
    w_start: u32,
    w_end: u32,
) -> Vec<Vec<u8>> {
    let mut haps: Vec<Vec<u8>> = vec![ref_win.to_vec()];
    let rlen = ref_win.len();
    if !(25..=600).contains(&rlen) || ref_win.iter().any(|&b| base_to_2bit(b) >= 4) {
        return haps;
    }
    const KS: [usize; 7] = [15, 21, 27, 35, 45, 55, 63];

    for &k in &KS {
        if k + 2 >= rlen {
            break;
        }
        let km1 = k - 1;
        let km1_mask: u128 = (1u128 << (2 * km1)) - 1;
        let mut node_id: HashMap<u128, usize> = HashMap::with_capacity(rlen * 4);
        let mut node_last: Vec<u8> = Vec::with_capacity(rlen * 4);
        let mut ref_repeat = false;
        let mut rkm: u128 = 0;
        for (i, &b) in ref_win.iter().enumerate() {
            rkm = ((rkm << 2) | u128::from(base_to_2bit(b))) & km1_mask;
            if i + 1 >= km1 {
                if node_id.contains_key(&rkm) {
                    ref_repeat = true;
                    break;
                }
                let id = node_last.len();
                node_id.insert(rkm, id);
                node_last.push(b);
            }
        }
        if ref_repeat {
            continue;
        }
        let src_id = 0usize;
        let snk_id = node_last.len() - 1;
        let mut adj: Vec<Vec<DbgEdge>> = vec![Vec::new(); node_last.len()];
        let add_edge = |adj: &mut Vec<Vec<DbgEdge>>, u: usize, v: usize, is_ref: bool| {
            for e in &mut adj[u] {
                if e.to == v {
                    e.w += 1;
                    if is_ref {
                        e.is_ref = true;
                    }
                    return;
                }
            }
            adj[u].push(DbgEdge { to: v, w: 1, is_ref });
        };
        for i in 0..snk_id {
            add_edge(&mut adj, i, i + 1, true);
        }

        for rd in &reads[r_lo..r_hi] {
            if rd.mq < 10 || rd.end_pos <= w_start || rd.pos >= w_end {
                continue;
            }
            let slen = (rd.seq_len as usize).min(MAX_READ_LEN);
            let pslice = &packed_pool[rd.seq_off as usize..rd.seq_off as usize + slen];
            let mut run_start = 0usize;
            while run_start < slen {
                while run_start < slen {
                    let v = pslice[run_start];
                    if v != 0x3F && (v & 0x3F) >= 15 {
                        break;
                    }
                    run_start += 1;
                }
                let mut run_end = run_start;
                while run_end < slen {
                    let v = pslice[run_end];
                    if v == 0x3F || (v & 0x3F) < 15 {
                        break;
                    }
                    run_end += 1;
                }
                if run_end - run_start >= k {
                    let mut km: u128 = 0;
                    let mut prev_id: Option<usize> = None;
                    for (step, &v) in pslice[run_start..run_end].iter().enumerate() {
                        let b2 = v >> 6;
                        km = ((km << 2) | u128::from(b2)) & km1_mask;
                        if step + 1 >= km1 {
                            let cur_id = if let Some(&id) = node_id.get(&km) {
                                id
                            } else {
                                let id = node_last.len();
                                node_id.insert(km, id);
                                node_last.push(bit2_to_ascii(b2));
                                adj.push(Vec::new());
                                id
                            };
                            if let Some(pid) = prev_id {
                                add_edge(&mut adj, pid, cur_id, false);
                            }
                            prev_id = Some(cur_id);
                        }
                    }
                }
                run_start = run_end;
            }
        }

        for vec in &mut adj {
            vec.retain(|e| e.is_ref || e.w >= 2);
            vec.sort_unstable_by_key(|a| std::cmp::Reverse(a.w));
        }

        // Cycle detection (DFS)
        let mut color = vec![0u8; node_last.len()];
        let mut has_cycle = false;
        fn dfs_cyc(u: usize, adj: &[Vec<DbgEdge>], color: &mut [u8], has_cycle: &mut bool) {
            if *has_cycle {
                return;
            }
            color[u] = 1;
            for e in &adj[u] {
                if color[e.to] == 1 {
                    *has_cycle = true;
                    return;
                }
                if color[e.to] == 0 {
                    dfs_cyc(e.to, adj, color, has_cycle);
                }
            }
            color[u] = 2;
        }
        dfs_cyc(src_id, &adj, &mut color, &mut has_cycle);
        if has_cycle {
            continue;
        }

        // Enumerate top candidate paths
        let mut paths: Vec<(i32, Vec<u8>)> = Vec::new();
        let mut cur = Vec::with_capacity(rlen + 80);
        cur.extend_from_slice(&ref_win[..km1]);
        let mut dfs_steps = 0usize;
        #[allow(clippy::too_many_arguments)]
        fn dfs_paths(
            u: usize,
            snk_id: usize,
            max_len: usize,
            min_w: i32,
            any_nonref: bool,
            ref_win: &[u8],
            node_last: &[u8],
            adj: &[Vec<DbgEdge>],
            cur: &mut Vec<u8>,
            paths: &mut Vec<(i32, Vec<u8>)>,
            steps: &mut usize,
        ) {
            *steps += 1;
            if paths.len() >= 12 || *steps > 20_000 {
                return;
            }
            if u == snk_id {
                if any_nonref && cur.as_slice() != ref_win {
                    paths.push((min_w, cur.clone()));
                }
                return;
            }
            if cur.len() > max_len {
                return;
            }
            for e in &adj[u] {
                cur.push(node_last[e.to]);
                dfs_paths(
                    e.to,
                    snk_id,
                    max_len,
                    min_w.min(e.w),
                    any_nonref || !e.is_ref,
                    ref_win,
                    node_last,
                    adj,
                    cur,
                    paths,
                    steps,
                );
                cur.pop();
                if paths.len() >= 12 || *steps > 20_000 {
                    return;
                }
            }
        }
        dfs_paths(
            src_id,
            snk_id,
            rlen + 80,
            1_000_000,
            false,
            ref_win,
            &node_last,
            &adj,
            &mut cur,
            &mut paths,
            &mut dfs_steps,
        );
        paths.sort_unstable_by_key(|a| std::cmp::Reverse(a.0));
        for (_, p) in paths {
            if haps.len() >= 8 {
                break;
            }
            haps.push(p);
        }
        return haps;
    }
    haps
}

struct ReadAln {
    score: i32,
    hap_start: usize,
    cig: Vec<CigOp>,
}

#[inline]
fn count_mismatches_capped(a: &[u8], b: &[u8], limit: usize) -> usize {
    let mut mm = 0usize;
    let mut i = 0usize;
    let n = a.len();
    // 8-byte word fast path: skips identical 8-base chunks in 1 cycle
    while i + 8 <= n {
        let wa = u64::from_ne_bytes(a[i..i + 8].try_into().unwrap());
        let wb = u64::from_ne_bytes(b[i..i + 8].try_into().unwrap());
        let diff = wa ^ wb;
        if diff != 0 {
            for k in 0..8 {
                if ((diff >> (k * 8)) & 0xFF) != 0 {
                    mm += 1;
                    if mm > limit {
                        return mm;
                    }
                }
            }
        }
        i += 8;
    }
    while i < n {
        if a[i] != b[i] {
            mm += 1;
            if mm > limit {
                return mm;
            }
        }
        i += 1;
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

fn banded_dp_read_to_hap(
    rseq: &[u8],
    hap: &[u8],
    best_u_score: i32,
    best_u_pos: usize,
    best_u_mm: usize,
) -> ReadAln {
    let l = rseq.len();
    let hlen = hap.len();
    const MATCH: i32 = 2;
    const MISMATCH: i32 = -4;
    const GOPEN: i32 = -6;
    const GEXT: i32 = -1;

    if best_u_mm <= 2 || l > MAX_READ_LEN {
        return ReadAln {
            score: best_u_score,
            hap_start: best_u_pos,
            cig: vec![CigOp {
                len: l as u32,
                op: 0,
            }],
        };
    }

    const B: i32 = 24;
    const BW: usize = (2 * B + 1) as usize;
    const NEG: i16 = -25_000;
    let mut m_prev = [0i16; BW];
    let mut m_cur = [0i16; BW];
    let mut i_prev = [NEG; BW];
    let mut i_cur = [NEG; BW];
    let mut d_prev = [NEG; BW];
    let mut d_cur = [NEG; BW];
    let mut bt_m = [0u8; MAX_READ_LEN * BW];
    let mut bt_i = [0u8; MAX_READ_LEN * BW];
    let mut bt_d = [0u8; MAX_READ_LEN * BW];

    for (i, &rc) in rseq.iter().enumerate() {
        let hbase = best_u_pos as i32 + i as i32 - B;
        let row_off = i * BW;
        for d in 0..BW {
            let hj = hbase + d as i32;
            let sc: i16 = if hj >= 0 && (hj as usize) < hlen {
                if rc == hap[hj as usize] {
                    MATCH as i16
                } else {
                    MISMATCH as i16
                }
            } else {
                -12
            };
            let mut bm = m_prev[d];
            let mut bms = 0u8;
            if i_prev[d] > bm {
                bm = i_prev[d];
                bms = 1;
            }
            if d_prev[d] > bm {
                bm = d_prev[d];
                bms = 2;
            }
            m_cur[d] = bm + sc;
            bt_m[row_off + d] = bms;

            let (iv, bi) = if d + 1 < BW {
                let oi = m_prev[d + 1] + GOPEN as i16;
                let ei = i_prev[d + 1] + GEXT as i16;
                if ei >= oi { (ei, 1u8) } else { (oi, 0u8) }
            } else {
                (NEG, 0u8)
            };
            i_cur[d] = iv;
            bt_i[row_off + d] = bi;

            let (dv, bd) = if d > 0 {
                let od = m_cur[d - 1] + GOPEN as i16;
                let ed = d_cur[d - 1] + GEXT as i16;
                if ed >= od { (ed, 2u8) } else { (od, 0u8) }
            } else {
                (NEG, 0u8)
            };
            d_cur[d] = dv;
            bt_d[row_off + d] = bd;
        }
        m_prev = m_cur;
        i_prev = i_cur;
        d_prev = d_cur;
    }

    let mut best_sc: i32 = i32::from(NEG);
    let mut best_d: usize = B as usize;
    let mut state = 0u8;
    for d in 0..BW {
        if i32::from(m_prev[d]) > best_sc {
            best_sc = i32::from(m_prev[d]);
            best_d = d;
            state = 0;
        }
        if i32::from(i_prev[d]) > best_sc {
            best_sc = i32::from(i_prev[d]);
            best_d = d;
            state = 1;
        }
    }
    if best_u_score >= best_sc {
        return ReadAln {
            score: best_u_score,
            hap_start: best_u_pos,
            cig: vec![CigOp {
                len: l as u32,
                op: 0,
            }],
        };
    }

    let mut rev = Vec::with_capacity(l + 16);
    let mut i = l as i32 - 1;
    let mut d = best_d as i32;
    let mut start_h = best_u_pos as i32;
    while i >= 0 && d >= 0 && (d as usize) < BW {
        let idx = (i as usize) * BW + (d as usize);
        if state == 0 {
            start_h = best_u_pos as i32 + i + (d - B);
            rev.push(CigOp { len: 1, op: 0 });
            state = bt_m[idx];
            i -= 1;
        } else if state == 1 {
            rev.push(CigOp { len: 1, op: 1 });
            state = bt_i[idx];
            i -= 1;
            d += 1;
        } else {
            rev.push(CigOp { len: 1, op: 2 });
            state = bt_d[idx];
            d -= 1;
        }
    }
    if start_h < 0 {
        return ReadAln {
            score: best_u_score,
            hap_start: best_u_pos,
            cig: vec![CigOp {
                len: l as u32,
                op: 0,
            }],
        };
    }
    rev.reverse();
    ReadAln {
        score: best_sc,
        hap_start: start_h as usize,
        cig: compress_cigar(&rev),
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

fn score_existing_read(rd: &CompactRead, rseq: &[u8], cig: &[u32], refseq: &[u8]) -> i32 {
    const MATCH: i32 = 2;
    const MISMATCH: i32 = -4;
    const GOPEN: i32 = -6;
    const GEXT: i32 = -1;
    const SOFT_PEN: i32 = -2;
    let mut rp = rd.pos as usize;
    let mut qp = 0usize;
    let mut sc = 0i32;
    let clen = refseq.len();
    for &cw in cig {
        let len = (cw >> 4) as usize;
        let op = cw & 0xF;
        match op {
            0 => {
                for i in 0..len {
                    if rp + i < clen {
                        sc += if rseq[qp + i] == refseq[rp + i] {
                            MATCH
                        } else {
                            MISMATCH
                        };
                    }
                }
                rp += len;
                qp += len;
            }
            1 => {
                sc += GOPEN + (len as i32 - 1) * GEXT;
                qp += len;
            }
            2 => {
                sc += GOPEN + (len as i32 - 1) * GEXT;
                rp += len;
            }
            3 => {
                sc += len as i32 * SOFT_PEN;
                qp += len;
            }
            4 => {
                rp += len;
            }
            _ => {}
        }
    }
    sc
}

#[derive(Hash, PartialEq, Eq, Clone)]
struct IndelKey {
    pos: u32,
    len: i16,
    seq: Vec<u8>,
}

/// Prepare one contig: sequential pagebuf read -> 16-way dedup -> compact 1B/base pack ->
/// sort -> local realigner -> 4 Mbp cache-hot striped pileup + Small Model feature extraction.
pub fn prepare_contig(
    meta: &ContigManifest,
    refseq: &[u8],
    spill_dir: &Path,
    keep_spill: bool,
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
                let ncig = raw[ro + 36] as usize;
                let slen = raw[ro + 38] as usize;
                r_dst[ri] = CompactRead {
                    seq_off: s_base,
                    cig_off: c_base,
                    pos: read_u32_le(raw, ro),
                    end_pos: read_u32_le(raw, ro + 4),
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

    // 4. Banded Local Window Realigner (parallel 4 Mbp striped indel/softclip scan)
    const EV_STRIPE: u32 = 4_000_000;
    let n_ev_stripes = clen.div_ceil(EV_STRIPE).max(1) as usize;
    let hot_per_stripe: Vec<Vec<u32>> = (0..n_ev_stripes)
        .into_par_iter()
        .map(|st| {
            let s_lo = (st as u32) * EV_STRIPE;
            let s_hi = ((st as u32 + 1) * EV_STRIPE).min(clen);
            let s_len = (s_hi - s_lo) as usize;
            let mut ev_cnt = vec![0u8; s_len];
            let q_lo = s_lo.saturating_sub(300);
            let r_lo = reads.partition_point(|r| r.pos < q_lo);
            let r_hi = r_lo + reads[r_lo..].partition_point(|r| r.pos < s_hi);
            for rd in &reads[r_lo..r_hi] {
                if rd.mq < 10 || rd.end_pos <= s_lo {
                    continue;
                }
                let cig = &cig_pool[rd.cig_off as usize..rd.cig_off as usize + rd.n_cig as usize];
                let mut rpos = rd.pos;
                for &cw in cig {
                    let len = cw >> 4;
                    let op = cw & 0xF;
                    match op {
                        0 | 4 => rpos += len,
                        1 => {
                            if rpos >= s_lo && rpos < s_hi {
                                let idx = (rpos - s_lo) as usize;
                                if ev_cnt[idx] < 250 {
                                    ev_cnt[idx] += 1;
                                }
                            }
                        }
                        2 => {
                            if rpos >= s_lo && rpos < s_hi {
                                let idx = (rpos - s_lo) as usize;
                                if ev_cnt[idx] < 250 {
                                    ev_cnt[idx] += 1;
                                }
                            }
                            rpos += len;
                        }
                        3 if len >= 3 && rpos >= s_lo && rpos < s_hi => {
                            let idx = (rpos - s_lo) as usize;
                            if ev_cnt[idx] < 250 {
                                ev_cnt[idx] += 1;
                            }
                        }
                        _ => {}
                    }
                }
            }
            let mut hot = Vec::new();
            for (rel, &cnt) in ev_cnt.iter().enumerate() {
                if cnt >= 2 {
                    hot.push(s_lo + rel as u32);
                }
            }
            hot
        })
        .collect();

    let mut windows: Vec<(u32, u32)> = Vec::new();
    {
        let (mut in_win, mut ws, mut we) = (false, 0u32, 0u32);
        for hot in hot_per_stripe {
            for p in hot {
                let a = p.saturating_sub(25);
                let b = (p + 25).min(clen);
                if !in_win {
                    ws = a;
                    we = b;
                    in_win = true;
                } else if a <= we + 60 {
                    we = b;
                } else {
                    if we - ws <= 500 {
                        windows.push((ws, we));
                    }
                    ws = a;
                    we = b;
                }
            }
        }
        if in_win && we - ws <= 500 {
            windows.push((ws, we));
        }
    }

    let dt_ev = t_s5.elapsed().as_secs_f64();
    let t_s6 = Instant::now();
    struct RealignUpdate {
        read_idx: usize,
        new_pos: u32,
        new_end: u32,
        cig: Vec<CigOp>,
    }

    let updates: Vec<RealignUpdate> = windows
        .par_iter()
        .flat_map_iter(|&(ws, we)| {
            let mut local_upd = Vec::new();
            if ws < 200 || we + 200 >= clen {
                return local_upd;
            }
            let ref_start = (ws - 20) as usize;
            let ref_end = (we + 20) as usize;
            let lo_pos = ws.saturating_sub(250);
            let r_lo = reads.partition_point(|r| r.pos < lo_pos);
            let r_hi = r_lo + reads[r_lo..].partition_point(|r| r.pos < we);
            if r_hi - r_lo < 2 || r_hi - r_lo > 400 {
                return local_upd;
            }

            let ref_win = &refseq[ref_start..ref_end];
            let haps = assemble_haplotypes(ref_win, &reads, &packed_pool, r_lo, r_hi, ws, we);
            if haps.len() <= 1 {
                return local_upd;
            }

            const PAD: usize = 160;
            let pad_ref_start = ref_start - PAD;
            let lpad = &refseq[pad_ref_start..ref_start];
            let rpad = &refseq[ref_end..ref_end + PAD];

            let mut padded_haps = Vec::with_capacity(haps.len());
            let mut hap_cigs = Vec::with_capacity(haps.len());
            for h in &haps {
                let mut ph = Vec::with_capacity(PAD * 2 + h.len());
                ph.extend_from_slice(lpad);
                ph.extend_from_slice(h);
                ph.extend_from_slice(rpad);
                padded_haps.push(ph);

                let mid = align_hap_to_ref(ref_win, h);
                let mut full = Vec::with_capacity(mid.len() + 2);
                full.push(CigOp { len: PAD as u32, op: 0 });
                full.extend_from_slice(&mid);
                full.push(CigOp { len: PAD as u32, op: 0 });
                hap_cigs.push(compress_cigar(&full));
            }

            // Two-pass DeepVariant FastPassAligner read-to-haplotype assignment:
            // Pass A scores every overlapping read across ALL candidate haplotypes
            // (resolving ties across tandem-repeat partial reads using total haplotype
            // support, so hom-alt tandem-repeat indels like (TATT)_10->(TATT)_8 don't
            // leave half their 151M partial reads stranded on REF!).
            struct CandReadAln {
                ri: usize,
                orig_score: i32,
                orig_ncig: u16,
                best_score: i32,
                tied_mask: u8,
                best_pos: [usize; 8],
                best_dp_h: u8,
                dp_aln: Option<ReadAln>,
            }
            let mut rseq_buf = [0u8; MAX_READ_LEN];
            let ref_pad_len = padded_haps[0].len() as isize;
            let n_haps = padded_haps.len().min(8);
            let mut u_scores = [(0i32, 0usize, 0usize); 8];
            let mut hap_support = [0u32; 8];
            let mut cand_alns: Vec<CandReadAln> = Vec::with_capacity(r_hi - r_lo);

            for (rel, rd) in reads[r_lo..r_hi].iter().enumerate() {
                let ri = r_lo + rel;
                if rd.end_pos <= ws || rd.pos >= we || (rd.seq_len as usize) > MAX_READ_LEN {
                    continue;
                }
                let slen = rd.seq_len as usize;
                let pslice = &packed_pool[rd.seq_off as usize..rd.seq_off as usize + slen];
                for i in 0..slen {
                    rseq_buf[i] = unpack_base_ascii(pslice[i]);
                }
                let rseq = &rseq_buf[..slen];
                let orig_cig = &cig_pool[rd.cig_off as usize..rd.cig_off as usize + rd.n_cig as usize];
                let orig_score = score_existing_read(rd, rseq, orig_cig, refseq);

                let est_p = (rd.pos as usize).saturating_sub(pad_ref_start);
                // Scan ALL haplotypes with the ultra-fast u64 ungapped scanner so ties
                // between REF and alt haplotypes are detected accurately.
                let mut best_us = i32::MIN;
                let mut best_umm = slen;
                for (hi, ph) in padded_haps.iter().take(n_haps).enumerate() {
                    let delta = ph.len() as isize - ref_pad_len;
                    let (us, up, umm) = ungapped_scan_hap(rseq, ph, est_p, delta);
                    u_scores[hi] = (us, up, umm);
                    if us > best_us {
                        best_us = us;
                        best_umm = umm;
                    }
                }

                // Exact algebraic proof: if ANY haplotype matched ungapped with mm <= 1
                // (score >= 2*slen - 6), no gapped alignment (<= 2*slen - 6) can score
                // strictly higher, so banded ±24 DP is provably unnecessary.
                let (best_score, tied_mask, best_pos, best_dp_h, dp_aln) = if best_umm <= 1 {
                    let mut mask = 0u8;
                    let mut bpos = [0usize; 8];
                    for hi in 0..n_haps {
                        if u_scores[hi].0 == best_us {
                            mask |= 1u8 << hi;
                            bpos[hi] = u_scores[hi].1;
                        }
                    }
                    (best_us, mask, bpos, 0u8, None)
                } else {
                    let mut bh = 0usize;
                    let mut baln = banded_dp_read_to_hap(
                        rseq,
                        &padded_haps[0],
                        u_scores[0].0,
                        u_scores[0].1,
                        u_scores[0].2,
                    );
                    for hi in 1..n_haps {
                        let (us, up, umm) = u_scores[hi];
                        let a = banded_dp_read_to_hap(rseq, &padded_haps[hi], us, up, umm);
                        if a.score > baln.score {
                            baln = a;
                            bh = hi;
                        }
                    }
                    let sc = baln.score;
                    (sc, 1u8 << bh, [0usize; 8], bh as u8, Some(baln))
                };

                if (best_score as f64) < 0.65 * 2.0 * (slen as f64) {
                    continue;
                }
                let n_tied = tied_mask.count_ones();
                let w = if n_tied == 1 { 2u32 } else { 1u32 };
                for (hi, sup) in hap_support.iter_mut().enumerate().take(n_haps) {
                    if (tied_mask & (1u8 << hi)) != 0 {
                        *sup += w;
                    }
                }
                cand_alns.push(CandReadAln {
                    ri,
                    orig_score,
                    orig_ncig: rd.n_cig,
                    best_score,
                    tied_mask,
                    best_pos,
                    best_dp_h,
                    dp_aln,
                });
            }

            // Pass B: assign each read to the highest-supported tied haplotype.
            for ca in cand_alns {
                let rd = &reads[ca.ri];
                let slen = rd.seq_len as usize;
                let (best_h, best_aln) = if let Some(aln) = ca.dp_aln {
                    (ca.best_dp_h as usize, aln)
                } else {
                    let mut chosen = 0usize;
                    let mut best_sup = 0u32;
                    let mut found = false;
                    for (hi, &sup) in hap_support.iter().enumerate().take(n_haps) {
                        if (ca.tied_mask & (1u8 << hi)) != 0 && (!found || sup > best_sup) {
                            chosen = hi;
                            best_sup = sup;
                            found = true;
                        }
                    }
                    (
                        chosen,
                        ReadAln {
                            score: ca.best_score,
                            hap_start: ca.best_pos[chosen],
                            cig: vec![CigOp {
                                len: slen as u32,
                                op: 0,
                            }],
                        },
                    )
                };

                if best_h == 0 && best_aln.score <= ca.orig_score {
                    continue;
                }
                // On an exact tie with an ungapped REF read (e.g., partial read ending inside a
                // tandem repeat), realign to `best_h > 0` ONLY when `best_h` has strictly more
                // total haplotype support than REF (exact FastPassAligner tie-break).
                if best_h > 0
                    && best_aln.score <= ca.orig_score
                    && ca.orig_ncig == 1
                    && hap_support[best_h] <= hap_support[0]
                {
                    continue;
                }
                let pslice = &packed_pool[rd.seq_off as usize..rd.seq_off as usize + slen];
                for i in 0..slen {
                    rseq_buf[i] = unpack_base_ascii(pslice[i]);
                }
                let rseq = &rseq_buf[..slen];
                if let Some((new_pos, new_end, mut new_cig)) = compose_read_to_ref(
                    pad_ref_start as u32,
                    &hap_cigs[best_h],
                    best_aln.hap_start,
                    &best_aln.cig,
                ) {
                    left_align_vec_cigar(new_pos as usize, rseq, refseq, &mut new_cig);
                    local_upd.push(RealignUpdate {
                        read_idx: ca.ri,
                        new_pos,
                        new_end,
                        cig: new_cig,
                    });
                }
            }
            local_upd
        })
        .collect();

    let dt_realign = t_s6.elapsed().as_secs_f64();
    let t_s7 = Instant::now();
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
        }
        parallel_sort_reads(&mut reads, clen);
    }
    let dt_sort2 = t_s7.elapsed().as_secs_f64();
    let t_s8 = Instant::now();

    // 5. Cache-hot 4 Mbp striped lock-free pileup (±25 bp halo) + candidate & 70-feature extraction
    const STRIPE_BP: u32 = 4_000_000;
    const HALO: u32 = 25;
    let n_stripes = (clen.div_ceil(STRIPE_BP)).max(1) as usize;

    let stripe_results: Vec<(Vec<Site>, Vec<Example>, Vec<f32>)> = (0..n_stripes)
        .into_par_iter()
        .map(|st| {
            let s_lo = (st as u32) * STRIPE_BP;
            let s_hi = ((st as u32 + 1) * STRIPE_BP).min(clen);
            let h_lo = s_lo.saturating_sub(HALO);
            let h_hi = (s_hi + HALO).min(clen);
            let h_len = (h_hi - h_lo) as usize;
            let mut pile = vec![PosPileup::default(); h_len];
            let mut ind_map: HashMap<IndelKey, BaseStat> = HashMap::with_capacity(8192);

            let q_lo = h_lo.saturating_sub(300);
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
                            // DeepVariant AlleleCounter::AddReadAlleles semantics:
                            // if the immediately following op is an INS, DEL, or trailing SOFT_CLIP
                            // anchored at `rpos + len - 1`, that op supersedes the match base at
                            // `rpos + len - 1` so the read is never double-counted as both REF and
                            // INDEL/SOFT_CLIP at the anchor position.
                            let last_superseded = if let Some(&ncw) = cig.get(ci + 1) {
                                let nlen = (ncw >> 4) as usize;
                                let nop = ncw & 0xF;
                                let anchor_rpos = rpos + len as u32;
                                match nop {
                                    1 => {
                                        len > 0
                                            && nlen > 0
                                            && nlen <= 60
                                            && anchor_rpos > 0
                                            && qpos + len + nlen <= slen
                                            && pslice[qpos + len..qpos + len + nlen]
                                                .iter()
                                                .all(|&v| v != 0x3F)
                                    }
                                    2 => {
                                        len > 0
                                            && nlen > 0
                                            && nlen <= 60
                                            && anchor_rpos > 0
                                            && anchor_rpos + nlen as u32 <= clen
                                    }
                                    3 => {
                                        len > 0
                                            && nlen > 0
                                            && anchor_rpos > 0
                                            && qpos + len + nlen <= slen
                                            && pslice[qpos + len..qpos + len + nlen]
                                                .iter()
                                                .all(|&v| v != 0x3F)
                                    }
                                    _ => false,
                                }
                            } else {
                                false
                            };
                            let m_end = if last_superseded { len - 1 } else { len };
                            let i0 = h_lo.saturating_sub(rpos) as usize;
                            let i1 = (h_hi.saturating_sub(rpos) as usize).min(m_end);
                            for i in i0..i1 {
                                let v = pslice[qpos + i];
                                let bi = unpack_base_idx(v);
                                if bi < 4 {
                                    let bq = unpack_bq(v);
                                    let gp = (rpos + i as u32) as usize;
                                    let ref_bi = base_to_2bit(refseq[gp]);
                                    let pp = &mut pile[gp - h_lo as usize];
                                    if bi == ref_bi {
                                        if bq >= 10 {
                                            pp.dp_hq = pp.dp_hq.saturating_add(1);
                                            pp.dp_all = pp.dp_all.saturating_add(1);
                                            let bs = &mut pp.b[bi as usize];
                                            bs.cnt = bs.cnt.saturating_add(1);
                                            bs.sum_mq += u32::from(rd.mq);
                                            bs.sum_bq += u32::from(bq);
                                            bs.sum_rev =
                                                bs.sum_rev.saturating_add(u16::from(rd.is_rev));
                                        }
                                    } else {
                                        // Non-ref substitutions (including low-BQ < 10) always enter
                                        // `read_alleles` for Small Model `vaf_context_window` & `total_depth`.
                                        pp.dp_all = pp.dp_all.saturating_add(1);
                                        pp.nonref_all = pp.nonref_all.saturating_add(1);
                                        if bq >= 10 {
                                            pp.dp_hq = pp.dp_hq.saturating_add(1);
                                            let bs = &mut pp.b[bi as usize];
                                            bs.cnt = bs.cnt.saturating_add(1);
                                            bs.sum_mq += u32::from(rd.mq);
                                            bs.sum_bq += u32::from(bq);
                                            bs.sum_rev =
                                                bs.sum_rev.saturating_add(u16::from(rd.is_rev));
                                        }
                                    }
                                }
                            }
                            rpos += len as u32;
                            qpos += len;
                        }
                        1 => {
                            if rpos > 0
                                && rpos > h_lo
                                && rpos - 1 < h_hi
                                && len > 0
                                && len <= 60
                                && qpos + len <= slen
                            {
                                let mut bsum = 0u32;
                                let mut canonical = true;
                                for i in 0..len {
                                    let v = pslice[qpos + i];
                                    if v == 0x3F {
                                        canonical = false;
                                        break;
                                    }
                                    bsum += u32::from(unpack_bq(v));
                                }
                                if canonical {
                                    let mean_bq = bsum / (len as u32);
                                    let anchor = rpos - 1;
                                    let pp = &mut pile[(anchor - h_lo) as usize];
                                    pp.dp_all = pp.dp_all.saturating_add(1);
                                    pp.nonref_all = pp.nonref_all.saturating_add(1);
                                    if mean_bq >= 10 {
                                        pp.dp_hq = pp.dp_hq.saturating_add(1);
                                        // Record across the full halo (`h_lo..h_hi`) so
                                        // `is_cand_pos` in `vaf_context_window` stays exact at
                                        // stripe seams; candidate emission still loops `s_lo..s_hi`.
                                        let seq: Vec<u8> = (0..len)
                                            .map(|i| unpack_base_ascii(pslice[qpos + i]))
                                            .collect();
                                        let ik = IndelKey {
                                            pos: anchor,
                                            len: len as i16,
                                            seq,
                                        };
                                        let bs = ind_map.entry(ik).or_default();
                                        bs.cnt = bs.cnt.saturating_add(1);
                                        bs.sum_mq += u32::from(rd.mq);
                                        bs.sum_bq += mean_bq;
                                        bs.sum_rev =
                                            bs.sum_rev.saturating_add(u16::from(rd.is_rev));
                                    }
                                }
                            }
                            qpos += len;
                        }
                        2 => {
                            if rpos > 0
                                && rpos > h_lo
                                && rpos - 1 < h_hi
                                && len > 0
                                && rpos + len as u32 <= clen
                                && len <= 60
                            {
                                // DeepVariant AlleleCounter::GetAvgBaseQuality for DELETE uses
                                // the anchor base quality `aligned_quality[max(0, qpos - 1)]`.
                                let bq_l = if qpos > 0 {
                                    u32::from(unpack_bq(pslice[qpos - 1]))
                                } else {
                                    u32::from(unpack_bq(pslice[0]))
                                };
                                let anchor = rpos - 1;
                                let pp = &mut pile[(anchor - h_lo) as usize];
                                pp.dp_all = pp.dp_all.saturating_add(1);
                                pp.nonref_all = pp.nonref_all.saturating_add(1);
                                pp.dp_hq = pp.dp_hq.saturating_add(1);
                                // Record across the full halo (`h_lo..h_hi`) so
                                // `is_cand_pos` in `vaf_context_window` stays exact at stripe seams.
                                let ik = IndelKey {
                                    pos: anchor,
                                    len: -(len as i16),
                                    seq: Vec::new(),
                                };
                                let bs = ind_map.entry(ik).or_default();
                                bs.cnt = bs.cnt.saturating_add(1);
                                bs.sum_mq += u32::from(rd.mq);
                                bs.sum_bq += bq_l;
                                bs.sum_rev = bs.sum_rev.saturating_add(u16::from(rd.is_rev));
                            }
                            rpos += len as u32;
                        }
                        3 => {
                            // DeepVariant AlleleCounter::Add records CLIP_SOFT as a non-ref allele
                            // at `rpos - 1`, which enters `vaf_context_window` and `total_depth`
                            // (crucial for Small Model to defer soft-clipped artifacts to CNN).
                            if rpos > 0 && rpos > h_lo && rpos - 1 < h_hi && len > 0 && qpos + len <= slen {
                                let mut bsum = 0u32;
                                let mut canonical = true;
                                for i in 0..len {
                                    let v = pslice[qpos + i];
                                    if v == 0x3F {
                                        canonical = false;
                                        break;
                                    }
                                    bsum += u32::from(unpack_bq(v));
                                }
                                if canonical {
                                    let mean_bq = bsum / (len as u32);
                                    let anchor = rpos - 1;
                                    let pp = &mut pile[(anchor - h_lo) as usize];
                                    pp.dp_all = pp.dp_all.saturating_add(1);
                                    pp.nonref_all = pp.nonref_all.saturating_add(1);
                                    if mean_bq >= 10 {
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

            let mut indels_at: HashMap<u32, Vec<(IndelKey, BaseStat)>> = HashMap::new();
            for (k, v) in ind_map {
                let dp = pile[(k.pos - h_lo) as usize].dp_hq;
                if v.cnt >= 2 && dp > 0 && (f64::from(v.cnt) / f64::from(dp)) >= 0.06 {
                    indels_at.entry(k.pos).or_default().push((k, v));
                }
            }

            // Pre-mark candidate positions across the halo (`h_lo..h_hi`) so
            // `vaf_context_window` reproduces DeepVariant 1.10.0 `track_ref_reads = true`
            // (`allelecounter.cc:508` + `variant_calling_multisample.cc:1305`): at every
            // candidate position `read_alleles` also stores REF reads, so
            // `vaf = 100 * (n_ref + nonref) / (2 * n_ref + nonref)` in `[50, 100]`,
            // while at non-candidate positions `vaf = 100 * nonref / (n_ref + nonref)`.
            let mut is_cand_pos = vec![false; h_len];
            for idx in 0..h_len {
                let pp = &pile[idx];
                if pp.dp_hq < 2 {
                    continue;
                }
                let gp = h_lo as usize + idx;
                let rbi = base_to_2bit(refseq[gp]);
                if rbi >= 4 {
                    continue;
                }
                let mut has_alt = false;
                for b in 0..4u8 {
                    if b != rbi
                        && pp.b[b as usize].cnt >= 2
                        && (f64::from(pp.b[b as usize].cnt) / f64::from(pp.dp_hq)) >= 0.12
                    {
                        has_alt = true;
                        break;
                    }
                }
                if has_alt || indels_at.contains_key(&(gp as u32)) {
                    is_cand_pos[idx] = true;
                }
            }

            let mut sites: Vec<Site> = Vec::new();
            let mut examples: Vec<Example> = Vec::new();
            let mut feats: Vec<f32> = Vec::new();

            #[allow(clippy::too_many_arguments)]
            let push_feat = |feats: &mut Vec<f32>,
                             pos: u32,
                             ref_s: &BaseStat,
                             alt_s: &BaseStat,
                             total_alt_cnt: i32,
                             is_snp: bool,
                             is_ins: bool,
                             is_del: bool,
                             ins_len: i32,
                             del_len: i32,
                             is_multi: bool,
                             is_multi_alts: bool| {
                let n_ref = i32::from(ref_s.cnt);
                let n_alt = i32::from(alt_s.cnt);
                let alt_idx_dp = n_ref + n_alt;
                let tot_dp = n_ref + total_alt_cnt;
                feats.push(n_ref as f32);
                feats.push(n_alt as f32);
                feats.push(alt_idx_dp as f32);
                feats.push(tot_dp as f32);
                feats.push((if tot_dp > 0 { (100 * n_alt) / tot_dp } else { 0 }) as f32);
                feats.push((if alt_idx_dp > 0 { (100 * n_alt) / alt_idx_dp } else { 0 }) as f32);
                feats.push((if n_ref > 0 { ref_s.sum_mq / u32::from(ref_s.cnt) } else { 0 }) as f32);
                feats.push((if n_alt > 0 { alt_s.sum_mq / u32::from(alt_s.cnt) } else { 0 }) as f32);
                feats.push((if n_ref > 0 { ref_s.sum_bq / u32::from(ref_s.cnt) } else { 0 }) as f32);
                feats.push((if n_alt > 0 { alt_s.sum_bq / u32::from(alt_s.cnt) } else { 0 }) as f32);
                feats.push((if n_ref > 0 { (100 * u32::from(ref_s.sum_rev)) / u32::from(ref_s.cnt) } else { 0 }) as f32);
                feats.push((if n_alt > 0 { (100 * u32::from(alt_s.sum_rev)) / u32::from(alt_s.cnt) } else { 0 }) as f32);
                feats.push(if is_snp { 1.0 } else { 0.0 });
                feats.push(if is_ins { 1.0 } else { 0.0 });
                feats.push(if is_del { 1.0 } else { 0.0 });
                feats.push(ins_len as f32);
                feats.push(del_len as f32);
                feats.push(if is_multi { 1.0 } else { 0.0 });
                feats.push(if is_multi_alts { 1.0 } else { 0.0 });
                for delta in -25i64..=25i64 {
                    let p2 = pos as i64 + delta;
                    let mut cv = 0i32;
                    if p2 >= h_lo as i64 && p2 < h_hi as i64 {
                        let idx2 = (p2 - h_lo as i64) as usize;
                        let pp2 = &pile[idx2];
                        if is_cand_pos[idx2] {
                            let rbi2 = base_to_2bit(refseq[p2 as usize]);
                            let nref2 = if rbi2 < 4 { u32::from(pp2.b[rbi2 as usize].cnt) } else { 0 };
                            let ra_sz = nref2 + u32::from(pp2.nonref_all);
                            let den = nref2 + ra_sz;
                            if let Some(q) = (100u32 * ra_sz).checked_div(den) {
                                cv = q.min(100) as i32;
                            }
                        } else if pp2.dp_all > 0 {
                            cv = (((100u32 * u32::from(pp2.nonref_all)) / u32::from(pp2.dp_all))
                                .min(100)) as i32;
                        }
                    }
                    feats.push(cv as f32);
                }
            };

            for pos in s_lo..s_hi {
                let pp = &pile[(pos - h_lo) as usize];
                if pp.dp_hq < 2 {
                    continue;
                }
                let rbi = base_to_2bit(refseq[pos as usize]);
                if rbi >= 4 {
                    continue;
                }
                let mut alts: Vec<AltAllele> = Vec::new();
                for b in 0..4u8 {
                    if b != rbi
                        && pp.b[b as usize].cnt >= 2
                        && (f64::from(pp.b[b as usize].cnt) / f64::from(pp.dp_hq)) >= 0.12
                    {
                        alts.push(AltAllele {
                            kind: 0,
                            snp_base: bit2_to_ascii(b),
                            indel_len: 0,
                            ins_seq: Vec::new(),
                            vcf_alt: Vec::new(),
                            stat: pp.b[b as usize],
                        });
                    }
                }
                if let Some(ivec) = indels_at.get(&pos) {
                    for (ik, stat) in ivec {
                        let (kind, ins_seq) = if ik.len > 0 {
                            (1u8, ik.seq.clone())
                        } else {
                            (2u8, Vec::new())
                        };
                        alts.push(AltAllele {
                            kind,
                            snp_base: 0,
                            indel_len: ik.len,
                            ins_seq,
                            vcf_alt: Vec::new(),
                            stat: *stat,
                        });
                    }
                }
                if alts.is_empty() {
                    continue;
                }
                // Total non-ref depth (including soft-clips & uncalled alleles) matches
                // DeepVariant make_small_model_examples._get_total_depth().
                let total_alt = i32::from(pp.nonref_all);
                // Deterministic tie-break on alt order: count desc, kind asc, snp_base/indel_len
                alts.sort_unstable_by(|a, b| {
                    b.stat
                        .cnt
                        .cmp(&a.stat.cnt)
                        .then_with(|| a.kind.cmp(&b.kind))
                        .then_with(|| a.snp_base.cmp(&b.snp_base))
                        .then_with(|| a.indel_len.cmp(&b.indel_len))
                        .then_with(|| a.ins_seq.cmp(&b.ins_seq))
                });
                if alts.len() > 4 {
                    alts.truncate(4);
                }
                let max_del = alts
                    .iter()
                    .filter(|a| a.kind == 2)
                    .map(|a| (-a.indel_len) as usize)
                    .max()
                    .unwrap_or(0);
                if (pos as usize) + 1 + max_del > clen as usize {
                    continue;
                }
                let site_ref = refseq[pos as usize..pos as usize + 1 + max_del].to_vec();
                let suffix = &site_ref[1..];
                for al in &mut alts {
                    if al.kind == 0 {
                        let mut v = Vec::with_capacity(1 + suffix.len());
                        v.push(al.snp_base);
                        v.extend_from_slice(suffix);
                        al.vcf_alt = v;
                    } else if al.kind == 1 {
                        let mut v = Vec::with_capacity(1 + al.ins_seq.len() + suffix.len());
                        v.push(refseq[pos as usize]);
                        v.extend_from_slice(&al.ins_seq);
                        v.extend_from_slice(suffix);
                        al.vcf_alt = v;
                    } else {
                        let dlen = (-al.indel_len) as usize;
                        let mut v = Vec::with_capacity(1 + site_ref.len() - 1 - dlen);
                        v.push(refseq[pos as usize]);
                        v.extend_from_slice(&site_ref[1 + dlen..]);
                        al.vcf_alt = v;
                    }
                }

                let ref_s = pp.b[rbi as usize];

                let sidx = sites.len();
                let ex_start = examples.len();
                let k_alts = alts.len();
                let is_multi = k_alts > 1;
                for (i, al) in alts.iter().enumerate() {
                    examples.push(Example {
                        site_idx: sidx,
                        a1: i,
                        a2: -1,
                        is_snp_only: al.kind == 0,
                        p: [0.0; 3],
                        resolved_sm: false,
                    });
                    push_feat(
                        &mut feats,
                        pos,
                        &ref_s,
                        &al.stat,
                        total_alt,
                        al.kind == 0,
                        al.kind == 1,
                        al.kind == 2,
                        if al.kind == 1 { i32::from(al.indel_len) } else { 0 },
                        if al.kind == 2 { i32::from(-al.indel_len) } else { 0 },
                        is_multi,
                        false,
                    );
                }
                for i in 0..k_alts {
                    for j in i + 1..k_alts {
                        let a1 = &alts[i];
                        let a2 = &alts[j];
                        let comb = BaseStat {
                            cnt: a1.stat.cnt.saturating_add(a2.stat.cnt),
                            sum_rev: a1.stat.sum_rev.saturating_add(a2.stat.sum_rev),
                            sum_mq: a1.stat.sum_mq + a2.stat.sum_mq,
                            sum_bq: a1.stat.sum_bq + a2.stat.sum_bq,
                        };
                        examples.push(Example {
                            site_idx: sidx,
                            a1: i,
                            a2: j as i32,
                            is_snp_only: a1.kind == 0 && a2.kind == 0,
                            p: [0.0; 3],
                            resolved_sm: false,
                        });
                        push_feat(
                            &mut feats,
                            pos,
                            &ref_s,
                            &comb,
                            total_alt,
                            a1.kind == 0 || a2.kind == 0,
                            a1.kind == 1 || a2.kind == 1,
                            a1.kind == 2 || a2.kind == 2,
                            (if a1.kind == 1 { i32::from(a1.indel_len) } else { 0 })
                                .max(if a2.kind == 1 { i32::from(a2.indel_len) } else { 0 }),
                            (if a1.kind == 2 { i32::from(-a1.indel_len) } else { 0 })
                                .max(if a2.kind == 2 { i32::from(-a2.indel_len) } else { 0 }),
                            true,
                            true,
                        );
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
            (sites, examples, feats)
        })
        .collect();

    let mut all_sites = Vec::new();
    let mut all_examples = Vec::new();
    let mut all_feats = Vec::new();
    for (st_sites, st_ex, st_feats) in stripe_results {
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

    let dt_pile = t_s8.elapsed().as_secs_f64();
    if std::env::var_os("BMB_DV_PROFILE").is_some() {
        eprintln!(
            "[dv-prep-prof] [{:>5}] n={} wins={} | scan={:.2}s dedup={:.2}s unpack={:.2}s sort1={:.2}s ev={:.2}s realign={:.2}s sort2={:.2}s pile={:.2}s | tot={:.2}s",
            meta.name,
            reads.len(),
            windows.len(),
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
        prep_s: tp0.elapsed().as_secs_f64(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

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
        let ref_win: Vec<u8> = (0..120u64)
            .map(|i| bit2_to_ascii((mix64(i + 42) & 3) as u8))
            .collect();
        // 3-bp deletion at offset 55..58
        let mut del_hap = Vec::with_capacity(117);
        del_hap.extend_from_slice(&ref_win[..55]);
        del_hap.extend_from_slice(&ref_win[58..]);

        let mut packed_pool = Vec::new();
        let mut reads = Vec::new();
        for _ in 0..4 {
            let off = packed_pool.len() as u64;
            for &b in &del_hap {
                packed_pool.push((base_to_2bit(b) << 6) | 30);
            }
            reads.push(CompactRead {
                seq_off: off,
                cig_off: 0,
                pos: 100,
                end_pos: 220,
                seq_len: del_hap.len() as u16,
                n_cig: 1,
                abs_tlen: 300,
                mq: 60,
                is_rev: 0,
            });
        }
        let haps = assemble_haplotypes(&ref_win, &reads, &packed_pool, 0, reads.len(), 100, 220);
        assert!(haps.contains(&ref_win));
        assert!(haps.contains(&del_hap), "expected 3-bp deletion haplotype to be assembled");
    }
}
