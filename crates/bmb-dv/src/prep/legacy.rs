//! Reference differential oracle for the local realigner (assembly, hap-to-ref,
//! fast pass, banded SW, compose, left-align, window driver). Started as a snapshot of
//! `feat/dv-giab-f1` @ `1b3b744` and updated alongside intentional behavior changes
//! (Wave 3.2 `c47b32b` and Wave 4 `bcff86c`) so performance refactors in `prep.rs`
//! are verified bit-for-bit against this unoptimized reference.
#![allow(dead_code, clippy::all)]

use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};

use rayon::prelude::*;

use super::{CompactRead, READ_LOOKBACK, unpack_base_ascii};
use crate::align::{CigOp, MAX_READ_LEN};
use crate::index::{base_to_2bit, bit2_to_ascii, mix64};

// ---- test instrumentation (branch counters + stage timers; no effect on results) ----
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::time::Instant;

const BRANCHES: [&str; 11] = [
    "ladder_after_cycle",
    "path_cap_bail",
    "hap_truncate_32",
    "no_repeat_free_k",
    "sw_fallback",
    "sw_narrow_then_wide",
    "ungapped_far_scan",
    "hap_shorter_than_read",
    "est_p_beyond_hap",
    "n_in_read",
    "odd_ref_window",
];
static BR: [AtomicU64; 11] = [const { AtomicU64::new(0) }; 11];
const STAGES: [&str; 8] = [
    "assemble_ms",
    "hap_to_ref_ms",
    "fast_pass_ms",
    "sw_compose_ms",
    "windows_tried",
    "windows_assembled",
    "graph_builds",
    "reads_realigned",
];
static ST: [AtomicU64; 8] = [const { AtomicU64::new(0) }; 8];
fn bump(i: usize) {
    BR[i].fetch_add(1, Relaxed);
}
fn st_add(i: usize, v: u64) {
    ST[i].fetch_add(v, Relaxed);
}
fn st_ns(i: usize, t: Instant) {
    ST[i].fetch_add(t.elapsed().as_nanos() as u64, Relaxed);
}
pub(super) fn counters_reset() {
    for c in BR.iter().chain(ST.iter()) {
        c.store(0, Relaxed);
    }
}
pub(super) fn counters() -> Vec<(&'static str, u64)> {
    BRANCHES
        .iter()
        .zip(&BR)
        .map(|(n, c)| (*n, c.load(Relaxed)))
        .collect()
}
pub(super) fn stage_ms() -> Vec<(&'static str, f64)> {
    STAGES
        .iter()
        .zip(&ST)
        .enumerate()
        .map(|(i, (n, c))| {
            let v = c.load(Relaxed) as f64;
            (*n, if i < 4 { v / 1e6 } else { v })
        })
        .collect()
}

// ---------------- Local Window Realigner ----------------

pub(super) fn compress_cigar(raw: &[CigOp]) -> Vec<CigOp> {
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

pub(super) fn align_hap_to_ref(ref_s: &[u8], hap: &[u8]) -> Vec<CigOp> {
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
                                cig.insert(
                                    k + 1,
                                    CigOp {
                                        len: shifted,
                                        op: 0,
                                    },
                                );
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
                                cig.insert(
                                    k + 1,
                                    CigOp {
                                        len: shifted,
                                        op: 0,
                                    },
                                );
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
pub(super) struct FastHasher(u64);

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
pub(super) struct Kmer {
    pub(super) hi: u128,
    pub(super) lo: u128,
}

#[derive(Clone, Copy)]
pub(super) struct KmerRoller {
    pub(super) lo_mask: u128,
    pub(super) hi_mask: u128,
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

#[derive(Clone, Copy)]
pub(super) struct DbgEdge {
    pub(super) to: u32,
    pub(super) w: i32,
    pub(super) is_ref: bool,
}

pub(super) struct DbgGraph {
    /// Last base of each vertex k-mer (a path spells `ref[..k]` + these).
    pub(super) node_last: Vec<u8>,
    pub(super) adj: Vec<Vec<DbgEdge>>,
    pub(super) src: usize,
    pub(super) snk: usize,
}

/// Smallest k in `[DBG_MIN_K, max_k]` (step 1) with no repeated reference k-mer
/// (upstream `KMinMaxFromReference`).
pub(super) fn dbg_min_k(ref_win: &[u8], max_k: usize) -> Option<usize> {
    let mut seen: HashSet<Kmer, FastBuild> =
        HashSet::with_capacity_and_hasher(ref_win.len(), FastBuild::default());
    'k: for k in DBG_MIN_K..=max_k {
        seen.clear();
        let roll = KmerRoller::new(k);
        let mut km = Kmer::default();
        for (i, &b) in ref_win.iter().enumerate() {
            roll.push(&mut km, base_to_2bit(b));
            if i + 1 >= k && !seen.insert(km) {
                continue 'k;
            }
        }
        return Some(k);
    }
    None
}

pub(super) fn dbg_add_edge(adj: &mut [Vec<DbgEdge>], u: u32, v: u32, is_ref: bool) {
    let out = &mut adj[u as usize];
    if let Some(e) = out.iter_mut().find(|e| e.to == v) {
        e.w += 1;
        e.is_ref |= is_ref;
    } else {
        out.push(DbgEdge {
            to: v,
            w: 1,
            is_ref,
        });
    }
}

/// Upstream `DeBruijnGraph` constructor: reference k-mers plus k-mers from reads with
/// `MQ >= 14`, split at bases that are non-ACGT or below BQ 15.
#[allow(clippy::too_many_arguments)]
pub(super) fn build_dbg(
    k: usize,
    ref_win: &[u8],
    reads: &[CompactRead],
    packed_pool: &[u8],
    r_lo: usize,
    r_hi: usize,
    w_start: u32,
    w_end: u32,
) -> DbgGraph {
    let roll = KmerRoller::new(k);
    let cap = ref_win.len() * 4;
    let mut node_id: HashMap<Kmer, u32, FastBuild> =
        HashMap::with_capacity_and_hasher(cap, FastBuild::default());
    let mut node_last: Vec<u8> = Vec::with_capacity(cap);
    let mut adj: Vec<Vec<DbgEdge>> = Vec::with_capacity(cap);

    let mut km = Kmer::default();
    let mut prev: Option<u32> = None;
    for (i, &b) in ref_win.iter().enumerate() {
        roll.push(&mut km, base_to_2bit(b));
        if i + 1 >= k {
            let id = node_last.len() as u32;
            node_id.insert(km, id);
            node_last.push(b);
            adj.push(Vec::new());
            if let Some(p) = prev {
                dbg_add_edge(&mut adj, p, id, true);
            }
            prev = Some(id);
        }
    }
    let snk = node_last.len() - 1;

    for rd in &reads[r_lo..r_hi] {
        if rd.mq < DBG_MIN_MAPQ || rd.end_pos <= w_start || rd.pos >= w_end {
            continue;
        }
        let slen = (rd.seq_len as usize).min(MAX_READ_LEN);
        let pslice = &packed_pool[rd.seq_off as usize..rd.seq_off as usize + slen];
        let mut run = 0usize;
        let mut prev: Option<u32> = None;
        for &v in pslice {
            if v == 0x3F || (v & 0x3F) < DBG_MIN_BQ {
                run = 0;
                prev = None;
                continue;
            }
            roll.push(&mut km, v >> 6);
            run += 1;
            if run >= k {
                let cur = *node_id.entry(km).or_insert_with(|| {
                    node_last.push(bit2_to_ascii(v >> 6));
                    adj.push(Vec::new());
                    (node_last.len() - 1) as u32
                });
                if let Some(p) = prev {
                    dbg_add_edge(&mut adj, p, cur, false);
                }
                prev = Some(cur);
            }
        }
    }
    DbgGraph {
        node_last,
        adj,
        src: 0,
        snk,
    }
}

/// Cycle check over every vertex of the unpruned graph (upstream `HasCycle` runs before
/// `Prune`, so read-only cycles also force a larger k).
pub(super) fn dbg_has_cycle(adj: &[Vec<DbgEdge>]) -> bool {
    let mut color = vec![0u8; adj.len()];
    let mut stack: Vec<(u32, u32)> = Vec::new();
    for s in 0..adj.len() {
        if color[s] != 0 {
            continue;
        }
        color[s] = 1;
        stack.push((s as u32, 0));
        while let Some(top) = stack.last_mut() {
            let u = top.0 as usize;
            let ei = top.1 as usize;
            if let Some(e) = adj[u].get(ei) {
                top.1 += 1;
                let v = e.to as usize;
                match color[v] {
                    0 => {
                        color[v] = 1;
                        stack.push((v as u32, 0));
                    }
                    1 => return true,
                    _ => {}
                }
            } else {
                color[u] = 2;
                stack.pop();
            }
        }
    }
    false
}

/// Upstream `Prune`: drop non-reference edges with weight < 2, then keep only vertices that are
/// reachable from the source and reach the sink.
pub(super) fn dbg_prune(g: &mut DbgGraph) {
    for out in &mut g.adj {
        out.retain(|e| e.is_ref || e.w >= DBG_MIN_EDGE_WEIGHT);
    }
    let n = g.adj.len();
    let mut radj: Vec<Vec<u32>> = vec![Vec::new(); n];
    for (u, out) in g.adj.iter().enumerate() {
        for e in out {
            radj[e.to as usize].push(u as u32);
        }
    }
    let reach = |start: usize, next: &dyn Fn(usize) -> Vec<usize>| -> Vec<bool> {
        let mut seen = vec![false; n];
        let mut stack = vec![start];
        seen[start] = true;
        while let Some(u) = stack.pop() {
            for v in next(u) {
                if !seen[v] {
                    seen[v] = true;
                    stack.push(v);
                }
            }
        }
        seen
    };
    let fwd = reach(g.src, &|u| g.adj[u].iter().map(|e| e.to as usize).collect());
    let rev = reach(g.snk, &|u| radj[u].iter().map(|&p| p as usize).collect());
    for (u, out) in g.adj.iter_mut().enumerate() {
        if fwd[u] && rev[u] {
            out.retain(|e| fwd[e.to as usize] && rev[e.to as usize]);
        } else {
            out.clear();
        }
    }
}

/// Number of source-to-sink paths in the pruned DAG, saturating at `cap + 1`.
pub(super) fn dbg_count_paths(g: &DbgGraph, cap: usize) -> usize {
    let n = g.adj.len();
    let mut cnt = vec![0usize; n];
    let mut state = vec![0u8; n];
    let mut stack: Vec<(usize, usize)> = vec![(g.src, 0)];
    state[g.src] = 1;
    while let Some(top) = stack.last_mut() {
        let u = top.0;
        if u == g.snk {
            cnt[u] = 1;
            state[u] = 2;
            stack.pop();
            continue;
        }
        if let Some(e) = g.adj[u].get(top.1) {
            top.1 += 1;
            let v = e.to as usize;
            if state[v] == 0 {
                state[v] = 1;
                stack.push((v, 0));
            }
        } else {
            let mut s = 0usize;
            for e in &g.adj[u] {
                s = (s + cnt[e.to as usize]).min(cap + 1);
            }
            cnt[u] = s;
            state[u] = 2;
            stack.pop();
        }
    }
    cnt[g.src]
}

/// All source-to-sink haplotypes with their bottleneck (minimum) edge weight.
pub(super) fn dbg_enumerate_paths(g: &DbgGraph, ref_win: &[u8], k: usize) -> Vec<(i32, Vec<u8>)> {
    let mut out = Vec::new();
    let mut cur: Vec<u8> = ref_win[..k].to_vec();
    let mut stack: Vec<(usize, usize, i32)> = vec![(g.src, 0, i32::MAX)];
    while let Some(&(u, ei, mw)) = stack.last() {
        if u == g.snk {
            out.push((mw, cur.clone()));
            stack.pop();
            cur.pop();
            continue;
        }
        if let Some(e) = g.adj[u].get(ei) {
            stack.last_mut().unwrap().1 += 1;
            cur.push(g.node_last[e.to as usize]);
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
pub(super) fn assemble_haplotypes(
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
    let max_k = DBG_MAX_K.min(rlen - 1);
    let Some(min_k) = dbg_min_k(ref_win, max_k) else {
        bump(3);
        return only_ref();
    };
    let ks = min_k..=max_k;
    for k in ks {
        st_add(6, 1);
        let mut g = build_dbg(k, ref_win, reads, packed_pool, r_lo, r_hi, w_start, w_end);
        if dbg_has_cycle(&g.adj) {
            bump(0);
            continue;
        }
        dbg_prune(&mut g);
        if dbg_count_paths(&g, DBG_MAX_NUM_PATHS) > DBG_MAX_NUM_PATHS {
            bump(1);
            return only_ref();
        }
        let mut paths = dbg_enumerate_paths(&g, ref_win, k);
        if paths.len() > MAX_HAPLOTYPES {
            bump(2);
            paths.sort_by(|a, b| {
                let (ar, br) = (a.1 == ref_win, b.1 == ref_win);
                br.cmp(&ar).then(b.0.cmp(&a.0)).then_with(|| a.1.cmp(&b.1))
            });
            paths.truncate(MAX_HAPLOTYPES);
        }
        let mut haps: Vec<Vec<u8>> = paths.into_iter().map(|p| p.1).collect();
        haps.sort_unstable();
        haps.dedup();
        return if haps.len() > 1 { haps } else { only_ref() };
    }
    only_ref()
}

pub(super) struct ReadAln {
    pub(super) score: i32,
    pub(super) hap_start: usize,
    pub(super) cig: Vec<CigOp>,
}

#[inline]
pub(super) fn count_mismatches_capped(a: &[u8], b: &[u8], limit: usize) -> usize {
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
pub(super) fn ungapped_scan_hap(
    rseq: &[u8],
    hap: &[u8],
    est_p: usize,
    delta_len: isize,
) -> (i32, usize, usize) {
    let l = rseq.len();
    let hlen = hap.len();
    const MATCH: i32 = 2;
    const MISMATCH: i32 = -4;
    if hlen < l {
        bump(7);
        return (-100_000_000, 0, l);
    }
    let max_p = hlen - l;
    let mut best_mm = l;
    let mut best_pos = 0usize;
    let mut best_score = -100_000_000i32;

    let try_pos =
        |p: usize, best_mm: &mut usize, best_pos: &mut usize, best_score: &mut i32| -> bool {
            let mm = count_mismatches_capped(rseq, &hap[p..p + l], (*best_mm).min(l));
            if mm < *best_mm {
                *best_mm = mm;
                *best_pos = p;
                *best_score = (l - mm) as i32 * MATCH + mm as i32 * MISMATCH;
                return mm == 0;
            }
            false
        };

    if est_p > max_p {
        bump(8);
    }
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
        bump(6);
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
pub(super) fn sw_score_threshold(read_len: usize) -> i32 {
    let l = read_len as f64;
    let t = f64::from(SW_MATCH) * l * SW_SIMILARITY
        - f64::from(-SW_MISMATCH) * l * (1.0 - SW_SIMILARITY);
    if t < 1.0 { 1 } else { t as i32 }
}

pub(super) struct SwAln {
    pub(super) aln: ReadAln,
    /// The traceback touched the band edge, so a wider band may score higher.
    pub(super) edge_hit: bool,
    pub(super) clipped: usize,
}

/// Banded local (Smith-Waterman, affine-gap) alignment of `rseq` against `hap`, centred on hap
/// offset `center` with half-width `band`. Unaligned read ends become leading/trailing
/// insertions, which `compose_read_to_ref` turns into soft clips.
pub(super) fn banded_local_sw(
    rseq: &[u8],
    hap: &[u8],
    center: usize,
    band: usize,
    bt: &mut Vec<u8>,
) -> Option<SwAln> {
    const NEG: i32 = i32::MIN / 4;
    const MAXW: usize = 2 * SW_BAND_WIDE + 1;
    let l = rseq.len();
    let bw = 2 * band.min(SW_BAND_WIDE) + 1;
    let band = bw / 2;
    if l == 0 || hap.is_empty() {
        return None;
    }
    bt.clear();
    bt.resize(l * bw, 0);
    let hlen = hap.len() as i64;
    let (mut h_prev, mut i_prev) = ([NEG; MAXW], [NEG; MAXW]);
    let (mut h_cur, mut i_cur, mut d_cur) = ([NEG; MAXW], [NEG; MAXW], [NEG; MAXW]);
    let mut best = (NEG, 0usize, 0usize);
    for (i, &rc) in rseq.iter().enumerate() {
        let jbase = center as i64 + i as i64 - band as i64;
        let row = i * bw;
        for d in 0..bw {
            let j = jbase + d as i64;
            if j < 0 || j >= hlen {
                h_cur[d] = NEG;
                i_cur[d] = NEG;
                d_cur[d] = NEG;
                bt[row + d] = 0;
                continue;
            }
            let s = if rc == hap[j as usize] {
                SW_MATCH
            } else {
                SW_MISMATCH
            };
            let hd = h_prev[d];
            let (mv, fresh) = if hd > 0 { (hd + s, false) } else { (s, true) };
            let (iv, iext) = if d + 1 < bw {
                let o = h_prev[d + 1] + SW_GOPEN;
                let e = i_prev[d + 1] + SW_GEXT;
                if e > o { (e, true) } else { (o, false) }
            } else {
                (NEG, false)
            };
            let (dv, dext) = if d > 0 {
                let o = h_cur[d - 1] + SW_GOPEN;
                let e = d_cur[d - 1] + SW_GEXT;
                if e > o { (e, true) } else { (o, false) }
            } else {
                (NEG, false)
            };
            let (hv, hsrc) = if mv >= iv && mv >= dv {
                (mv, 0u8)
            } else if iv >= dv {
                (iv, 1u8)
            } else {
                (dv, 2u8)
            };
            h_cur[d] = hv;
            i_cur[d] = iv;
            d_cur[d] = dv;
            bt[row + d] =
                hsrc | (u8::from(fresh) << 2) | (u8::from(iext) << 3) | (u8::from(dext) << 4);
            if mv > best.0 {
                best = (mv, i, d);
            }
        }
        h_prev[..bw].copy_from_slice(&h_cur[..bw]);
        i_prev[..bw].copy_from_slice(&i_cur[..bw]);
    }
    let (score, end_i, end_d) = best;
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

/// Smith-Waterman fallback for a read without a fast-pass (<= 2 mismatch) alignment: ±24 band,
/// widened to ±64 for long events so 16-60 bp indels survive realignment.
pub(super) fn align_read_sw(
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
    if narrow.is_some() {
        bump(5);
    }
    match banded_local_sw(rseq, hap, center, SW_BAND_WIDE, bt) {
        Some(w) if narrow.as_ref().is_none_or(|n| w.aln.score >= n.aln.score) => Some(w),
        _ => narrow,
    }
}

pub(super) fn compose_read_to_ref(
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

pub(super) fn left_align_vec_cigar(pos: usize, seq: &[u8], refseq: &[u8], cig: &mut Vec<CigOp>) {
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
                                cig.insert(
                                    k + 1,
                                    CigOp {
                                        len: shifted,
                                        op: 0,
                                    },
                                );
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
                                cig.insert(
                                    k + 1,
                                    CigOp {
                                        len: shifted,
                                        op: 0,
                                    },
                                );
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

pub(super) struct RealignUpdate {
    pub(super) read_idx: usize,
    pub(super) new_pos: u32,
    pub(super) new_end: u32,
    pub(super) cig: Vec<CigOp>,
}

/// Upstream `FastPassAligner::GetBestReadAlignment` over haplotypes ordered by ascending total
/// haplotype score: a strictly higher read score wins, and an exact tie goes to a non-reference
/// haplotype, so the later (better-supported) ALT haplotype beats REF and weaker ALTs.
pub(super) fn choose_best_haplotype(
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
pub(super) fn decode_read(
    rd: &CompactRead,
    packed_pool: &[u8],
    buf: &mut [u8; MAX_READ_LEN],
) -> usize {
    let slen = rd.seq_len as usize;
    let pslice = &packed_pool[rd.seq_off as usize..rd.seq_off as usize + slen];
    for (dst, &v) in buf.iter_mut().zip(pslice) {
        *dst = unpack_base_ascii(v);
    }
    slen
}

/// Realign the reads assigned to one assembled window (`ws..we` plus `REALIGN_FLANK`).
#[allow(clippy::too_many_arguments)]
pub(super) fn realign_window(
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

    if refseq[pad_ref_start..pad_ref_end]
        .iter()
        .any(|&b| !matches!(b, b'A' | b'C' | b'G' | b'T'))
    {
        bump(10);
    }
    let t_h2r = Instant::now();
    let n = haps.len();
    let mut padded: Vec<Vec<u8>> = Vec::with_capacity(n);
    let mut hap_cigs: Vec<Vec<CigOp>> = Vec::with_capacity(n);
    for h in haps {
        let mut ph = Vec::with_capacity(lpad.len() + h.len() + rpad.len());
        ph.extend_from_slice(lpad);
        ph.extend_from_slice(h);
        ph.extend_from_slice(rpad);
        padded.push(ph);
        let mid = align_hap_to_ref(ref_win, h);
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
        hap_cigs.push(compress_cigar(&full));
    }
    st_ns(1, t_h2r);
    let t_fast = Instant::now();
    let ref_idx = haps.iter().position(|h| h.as_slice() == ref_win);
    let ref_pad_len = (lpad.len() + ref_win.len() + rpad.len()) as isize;
    let mid_lo = lpad.len();

    // Fast pass: ungapped (<= 2 mismatch) alignment of every read to every haplotype.
    let mut rseq_buf = [0u8; MAX_READ_LEN];
    let mut scanned: Vec<(usize, bool)> = Vec::with_capacity(ids.len());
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
        if rseq.contains(&b'N') {
            bump(9);
        }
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
            let (_, up, umm) = ungapped_scan_hap(rseq, ph, est_p, delta);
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
        scanned.push((ri, wide_hint));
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

    st_ns(2, t_fast);
    let t_sw = Instant::now();
    let mut bt: Vec<u8> = Vec::new();
    for (k, &(ri, wide_hint)) in scanned.iter().enumerate() {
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
            bump(4);
            let thr = sw_score_threshold(slen);
            let mut sw: Vec<Option<SwAln>> = (0..n).map(|_| None).collect();
            for h in 0..n {
                if hap_score[h] == 0 {
                    continue;
                }
                let center = fast_pos[base + h] as usize;
                sw[h] = align_read_sw(
                    rseq,
                    &padded[h],
                    center,
                    wide_hint || ref_len_haps[h],
                    &mut bt,
                )
                .filter(|a| a.aln.score >= thr);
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
            &hap_cigs[best_h],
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
            st_add(7, 1);
            out.push(RealignUpdate {
                read_idx: ri,
                new_pos,
                new_end,
                cig: new_cig,
            });
        }
    }
    st_ns(3, t_sw);
    out
}

/// Assemble every window, assign each read to its maximally overlapping assembled window
/// (upstream `assign_reads_to_assembled_regions`; the first window wins ties) and realign.
/// Returns the alignment updates and the number of assembled windows.
pub(super) fn realign_windows(
    windows: &[(u32, u32)],
    reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    refseq: &[u8],
) -> (Vec<RealignUpdate>, usize) {
    let clen = refseq.len() as u32;
    let assembled: Vec<(u32, u32, Vec<Vec<u8>>)> = windows
        .par_iter()
        .filter_map(|&(ws, we)| {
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
            st_add(4, 1);
            let t_asm = Instant::now();
            let haps = assemble_haplotypes(ref_win, reads, packed_pool, r_lo, r_hi, ws, we);
            st_ns(0, t_asm);
            if haps.len() > 1 {
                st_add(5, 1);
            }
            (haps.len() > 1).then_some((ws, we, haps))
        })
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
