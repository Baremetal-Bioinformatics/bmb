//! Differential tests and a microbenchmark for the local realigner.
//!
//! A simulated diploid genome (random sequence with STRs, diverged segmental duplicates,
//! soft-masked and N stretches), het/hom SNPs and indels, and 150 bp reads with sequencing
//! errors, low-BQ tails, Ns and aligner-style soft clips. Windows come from the production
//! selector. Every stage of the optimized realigner must match the frozen copy in `legacy.rs`
//! bit for bit.

use super::legacy;
use super::*;

// ---------------- simulation ----------------

pub(super) struct Pools {
    pub reads: Vec<CompactRead>,
    pub packed: Vec<u8>,
    pub cigs: Vec<u32>,
}

impl Pools {
    fn new() -> Self {
        Pools {
            reads: Vec::new(),
            packed: Vec::new(),
            cigs: Vec::new(),
        }
    }

    fn push(&mut self, pos: u32, seq: &[u8], bqs: &[u8], mq: u8, is_rev: u8, cig: &[(u32, u8)]) {
        let seq_off = self.packed.len() as u64;
        for (&b, &bq) in seq.iter().zip(bqs) {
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

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        mix64(self.0)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n.max(1)
    }
    fn chance(&mut self, p: f64) -> bool {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64 <= p
    }
    fn base(&mut self) -> u8 {
        bit2_to_ascii((self.next() & 3) as u8)
    }
    fn other_base(&mut self, b: u8) -> u8 {
        loop {
            let c = self.base();
            if c != b.to_ascii_uppercase() {
                return c;
            }
        }
    }
}

#[derive(Clone, Copy)]
pub(super) struct SimCfg {
    pub len: usize,
    pub depth: f64,
    pub snp_rate: f64,
    pub indel_rate: f64,
    pub err_rate: f64,
    /// Fraction of the genome covered by STRs / segmental duplicates.
    pub str_frac: f64,
    pub dup_frac: f64,
    /// Add soft-masked (lowercase) and N stretches to the reference.
    pub odd_ref: bool,
    pub seed: u64,
}

impl SimCfg {
    pub fn wgs(len: usize, seed: u64) -> Self {
        SimCfg {
            len,
            depth: 30.0,
            snp_rate: 1.0 / 1000.0,
            indel_rate: 1.0 / 7000.0,
            err_rate: 0.003,
            str_frac: 0.03,
            dup_frac: 0.10,
            odd_ref: false,
            seed,
        }
    }
}

pub(super) struct Sim {
    pub refseq: Vec<u8>,
    pub p: Pools,
    pub windows: Vec<(u32, u32)>,
}

fn sim_reference(cfg: &SimCfg, rng: &mut Rng) -> Vec<u8> {
    let n = cfg.len;
    let mut r: Vec<u8> = (0..n).map(|_| rng.base()).collect();
    // Segmental-duplicate families: three 300 bp founders, copies with 2-12% divergence.
    let founders: Vec<Vec<u8>> = (0..3)
        .map(|_| (0..300).map(|_| rng.base()).collect())
        .collect();
    let n_dup = (cfg.dup_frac * n as f64 / 300.0) as usize;
    for _ in 0..n_dup {
        let f = &founders[rng.below(3) as usize];
        let at = rng.below((n - 400) as u64) as usize;
        let div = 0.02 + 0.10 * (rng.below(100) as f64 / 100.0);
        for (i, &b) in f.iter().enumerate() {
            r[at + i] = if rng.chance(div) {
                rng.other_base(b)
            } else {
                b
            };
        }
    }
    // STRs: unit 1-6 bp, 10-80 bp long, occasionally interrupted.
    let mut covered = 0usize;
    while (covered as f64) < cfg.str_frac * n as f64 {
        let unit_len = 1 + rng.below(6) as usize;
        let unit: Vec<u8> = (0..unit_len).map(|_| rng.base()).collect();
        let l = 10 + rng.below(70) as usize;
        let at = rng.below((n - 100) as u64) as usize;
        for i in 0..l {
            r[at + i] = if rng.chance(0.02) {
                rng.base()
            } else {
                unit[i % unit_len]
            };
        }
        covered += l;
    }
    if cfg.odd_ref {
        for _ in 0..(n / 20_000).max(1) {
            let at = rng.below((n - 2000) as u64) as usize;
            let l = 50 + rng.below(1500) as usize;
            for b in &mut r[at..at + l] {
                *b = b.to_ascii_lowercase();
            }
        }
        for _ in 0..(n / 50_000).max(1) {
            let at = rng.below((n - 200) as u64) as usize;
            let l = 1 + rng.below(100) as usize;
            for b in &mut r[at..at + l] {
                *b = b'N';
            }
        }
    }
    r
}

/// One haplotype: bases plus each base's reference coordinate (`u32::MAX` = inserted).
struct Hap {
    seq: Vec<u8>,
    rpos: Vec<u32>,
}

#[derive(Clone)]
enum Var {
    Snp(u8),
    Ins(Vec<u8>),
    Del(usize),
}

fn sim_haplotypes(cfg: &SimCfg, refseq: &[u8], rng: &mut Rng) -> [Hap; 2] {
    let n = refseq.len();
    let mut vars: Vec<(usize, Var, u8)> = Vec::new(); // (pos, var, hap mask 1|2|3)
    let mut p = 200usize;
    while p < n - 400 {
        let gap_snp = (rng.below((2.0 / cfg.snp_rate) as u64) + 1) as usize;
        p += gap_snp;
        if p >= n - 400 {
            break;
        }
        let mask = [1u8, 2, 3][rng.below(3) as usize];
        let v = if rng.chance(cfg.indel_rate / cfg.snp_rate) {
            // Indel length: mostly short, a tail up to 100 bp.
            let l = if rng.chance(0.8) {
                1 + rng.below(6) as usize
            } else if rng.chance(0.7) {
                7 + rng.below(30) as usize
            } else {
                37 + rng.below(64) as usize
            };
            if rng.chance(0.5) {
                // Insertions often duplicate the preceding sequence (tandem expansion).
                let ins: Vec<u8> = if rng.chance(0.5) && p >= l {
                    refseq[p + 1 - l.min(p)..=p]
                        .iter()
                        .map(u8::to_ascii_uppercase)
                        .collect()
                } else {
                    (0..l).map(|_| rng.base()).collect()
                };
                Var::Ins(ins)
            } else {
                Var::Del(l)
            }
        } else {
            Var::Snp(rng.other_base(refseq[p]))
        };
        vars.push((p, v.clone(), mask));
        // Occasional nearby second variant (MNP-ish / compound), exercising multi-variant windows.
        if rng.chance(0.15) {
            let q = p + 3 + rng.below(60) as usize;
            if q < n - 400 {
                vars.push((q, Var::Snp(rng.other_base(refseq[q])), mask ^ 3 | 1));
                p = q;
            }
        }
        p += 2;
    }
    let mk = |bit: u8| -> Hap {
        let mut seq = Vec::with_capacity(n + n / 100);
        let mut rpos = Vec::with_capacity(n + n / 100);
        let mut i = 0usize;
        let mut vi = 0usize;
        while i < n {
            while vi < vars.len() && vars[vi].0 < i {
                vi += 1;
            }
            let here = vi < vars.len() && vars[vi].0 == i && vars[vi].2 & bit != 0;
            if here {
                match &vars[vi].1 {
                    Var::Snp(b) => {
                        seq.push(*b);
                        rpos.push(i as u32);
                        i += 1;
                    }
                    Var::Ins(s) => {
                        seq.push(refseq[i].to_ascii_uppercase());
                        rpos.push(i as u32);
                        for &b in s {
                            seq.push(b);
                            rpos.push(u32::MAX);
                        }
                        i += 1;
                    }
                    Var::Del(l) => {
                        seq.push(refseq[i].to_ascii_uppercase());
                        rpos.push(i as u32);
                        i += 1 + l;
                    }
                }
                vi += 1;
            } else {
                seq.push(refseq[i].to_ascii_uppercase());
                rpos.push(i as u32);
                i += 1;
            }
        }
        Hap { seq, rpos }
    };
    [mk(1), mk(2)]
}

/// Read CIGAR from the haplotype's reference coordinates, with aligner habits: an indel within
/// 12 bp of a read end, or an insertion > 30 bp, becomes a soft clip of the shorter side.
fn read_cigar(rp: &[u32]) -> Option<(u32, Vec<(u32, u8)>)> {
    let mut ops: Vec<(u32, u8)> = Vec::new();
    let push = |ops: &mut Vec<(u32, u8)>, len: u32, op: u8| {
        if let Some(l) = ops.last_mut()
            && l.1 == op
        {
            l.0 += len;
        } else {
            ops.push((len, op));
        }
    };
    let mut first_ref: Option<u32> = None;
    let mut last_ref = 0u32;
    for &r in rp {
        if r == u32::MAX {
            push(&mut ops, 1, if first_ref.is_none() { 3 } else { 1 });
            continue;
        }
        if first_ref.is_some() {
            if r > last_ref + 1 {
                push(&mut ops, r - last_ref - 1, 2);
            }
        } else {
            first_ref = Some(r);
        }
        push(&mut ops, 1, 0);
        last_ref = r;
    }
    let mut pos = first_ref?;
    if let Some(l) = ops.last_mut()
        && l.1 == 1
    {
        l.1 = 3;
    }
    // Soft-clip near-end and long events.
    loop {
        let qlen = |o: &(u32, u8)| if matches!(o.1, 0 | 1 | 3) { o.0 } else { 0 };
        let total: u32 = ops.iter().map(qlen).sum();
        let mut q = 0u32;
        let mut changed = false;
        for k in 0..ops.len() {
            let (len, op) = ops[k];
            if op == 1 || op == 2 {
                let left = q;
                let right = total - q - if op == 1 { len } else { 0 };
                let long_ins = op == 1 && len > 30;
                if left < 12 || (long_ins && left <= right) {
                    // Clip everything up to and including the event on the left.
                    let clip: u32 = ops[..=k].iter().map(qlen).sum();
                    let ref_skip: u32 = ops[..=k]
                        .iter()
                        .filter(|o| matches!(o.1, 0 | 2))
                        .map(|o| o.0)
                        .sum();
                    pos += ref_skip;
                    let mut rest = vec![(clip, 3u8)];
                    rest.extend_from_slice(&ops[k + 1..]);
                    ops = rest;
                    changed = true;
                    break;
                }
                if right < 12 || long_ins {
                    let clip: u32 = ops[k..].iter().map(qlen).sum();
                    ops.truncate(k);
                    ops.push((clip, 3));
                    changed = true;
                    break;
                }
            }
            q += qlen(&ops[k]);
        }
        if !changed {
            break;
        }
    }
    // Merge adjacent soft clips / drop leading or trailing deletions.
    let mut out: Vec<(u32, u8)> = Vec::new();
    for o in ops {
        if let Some(l) = out.last_mut()
            && l.1 == o.1
        {
            l.0 += o.0;
        } else {
            out.push(o);
        }
    }
    if !out.iter().any(|o| o.1 == 0) {
        return None;
    }
    Some((pos, out))
}

pub(super) fn simulate(cfg: &SimCfg) -> Sim {
    let mut rng = Rng(cfg.seed.wrapping_mul(0x2545_F491_4F6C_DD1D) ^ 0xD1B5_4A32_D192_ED03);
    let refseq = sim_reference(cfg, &mut rng);
    let haps = sim_haplotypes(cfg, &refseq, &mut rng);
    let mut p = Pools::new();
    const RL: usize = 150;
    for h in &haps {
        let hl = h.seq.len();
        let n_reads = (cfg.depth / 2.0 * hl as f64 / RL as f64) as usize;
        for _ in 0..n_reads {
            let s = rng.below((hl - RL) as u64) as usize;
            let mut seq = h.seq[s..s + RL].to_vec();
            let mut bq = vec![0u8; RL];
            let low_tail = if rng.chance(0.08) {
                rng.below(40) as usize
            } else {
                0
            };
            for i in 0..RL {
                bq[i] = if i >= RL - low_tail {
                    2 + rng.below(12) as u8
                } else if rng.chance(0.03) {
                    5 + rng.below(20) as u8
                } else {
                    30 + rng.below(11) as u8
                };
                let err = if bq[i] < 15 { 0.2 } else { cfg.err_rate };
                if rng.chance(err) {
                    seq[i] = rng.other_base(seq[i]);
                }
                if rng.chance(0.0002) {
                    seq[i] = b'N';
                }
            }
            let rp = &h.rpos[s..s + RL];
            let Some((pos, mut cig)) = read_cigar(rp) else {
                continue;
            };
            // Adapter read-through: replace and soft-clip the 3' tail of ~1.5% of reads.
            if rng.chance(0.015) {
                let c = 5 + rng.below(30) as u32;
                if let Some(last) = cig.last_mut()
                    && last.1 == 0
                    && last.0 > c + 5
                {
                    last.0 -= c;
                    cig.push((c, 3));
                    for b in &mut seq[RL - c as usize..] {
                        *b = rng.base();
                    }
                }
            }
            let in_dup = refseq[pos as usize..(pos as usize + 50).min(refseq.len())]
                .iter()
                .any(|b| b.is_ascii_lowercase());
            let mq = if in_dup || rng.chance(0.03) {
                rng.below(61) as u8
            } else {
                60
            };
            p.push(pos, &seq, &bq, mq, (rng.next() & 1) as u8, &cig);
        }
    }
    p.sort();
    let clen = refseq.len() as u32;
    let hot = variant_reads_hot_positions(&p.reads, &p.packed, &p.cigs, &refseq, 0, clen);
    let windows = build_windows(&hot, clen);
    Sim { refseq, p, windows }
}

// ---------------- comparisons ----------------

type Flat = Vec<(usize, u32, u32, Vec<(u32, u8)>)>;

fn flat_new(u: &[RealignUpdate]) -> Flat {
    u.iter()
        .map(|u| {
            (
                u.read_idx,
                u.new_pos,
                u.new_end,
                u.cig.iter().map(|c| (c.len, c.op)).collect(),
            )
        })
        .collect()
}

fn flat_old(u: &[legacy::RealignUpdate]) -> Flat {
    u.iter()
        .map(|u| {
            (
                u.read_idx,
                u.new_pos,
                u.new_end,
                u.cig.iter().map(|c| (c.len, c.op)).collect(),
            )
        })
        .collect()
}

fn cig_v(c: &[CigOp]) -> Vec<(u32, u8)> {
    c.iter().map(|c| (c.len, c.op)).collect()
}

/// Assembly inputs of every selector window that `realign_windows` would assemble, plus the
/// windows it skips (so raw assembly is also compared on ungapped windows).
fn assembly_windows(s: &Sim) -> Vec<(u32, u32, usize, usize)> {
    let clen = s.refseq.len() as u32;
    let reads = &s.p.reads;
    s.windows
        .iter()
        .filter(|&&(ws, we)| ws >= REALIGN_FLANK && we + REALIGN_FLANK <= clen)
        .map(|&(ws, we)| {
            let r_lo = reads.partition_point(|r| r.pos < ws.saturating_sub(READ_LOOKBACK));
            let r_hi = r_lo + reads[r_lo..].partition_point(|r| r.pos < we);
            (ws, we, r_lo, r_hi)
        })
        .collect()
}

fn check_sim(s: &Sim) {
    let (p, refseq) = (&s.p, &s.refseq);
    // 1. Assembly, window by window.
    for &(ws, we, r_lo, r_hi) in &assembly_windows(s) {
        let rw = &refseq[(ws - REALIGN_FLANK) as usize..(we + REALIGN_FLANK) as usize];
        let a = assemble_haplotypes(rw, &p.reads, &p.packed, r_lo, r_hi, ws, we);
        let b = legacy::assemble_haplotypes(rw, &p.reads, &p.packed, r_lo, r_hi, ws, we);
        assert_eq!(a, b, "assembly differs at window {ws}-{we}");
    }
    // 2. The whole driver, update list in order.
    let (ua, na) = realign_windows(&s.windows, &p.reads, &p.packed, &p.cigs, refseq);
    let (ub, nb) = legacy::realign_windows(&s.windows, &p.reads, &p.packed, &p.cigs, refseq);
    assert_eq!(na, nb);
    let (fa, fb) = (flat_new(&ua), flat_old(&ub));
    assert_eq!(fa.len(), fb.len());
    for (x, y) in fa.iter().zip(&fb) {
        assert_eq!(x, y);
    }
}

#[test]
fn realign_matches_frozen_reference_on_simulated_genomes() {
    legacy::counters_reset();
    let mut cfgs = Vec::new();
    for seed in 0..4u64 {
        cfgs.push(SimCfg::wgs(120_000, seed));
    }
    // Harder mixes: repeat-dense, noisy, odd reference, low and high depth, indel-rich.
    let mut c = SimCfg::wgs(80_000, 11);
    c.str_frac = 0.25;
    c.dup_frac = 0.4;
    cfgs.push(c);
    let mut c = SimCfg::wgs(80_000, 12);
    c.err_rate = 0.008;
    c.odd_ref = true;
    cfgs.push(c);
    let mut c = SimCfg::wgs(80_000, 13);
    c.depth = 80.0;
    c.indel_rate = 1.0 / 1200.0;
    cfgs.push(c);
    let mut c = SimCfg::wgs(80_000, 14);
    c.depth = 8.0;
    c.snp_rate = 1.0 / 150.0;
    c.indel_rate = 1.0 / 400.0;
    c.odd_ref = true;
    cfgs.push(c);
    for c in &cfgs {
        let s = simulate(c);
        assert!(!s.windows.is_empty());
        check_sim(&s);
    }
    crafted_assembly_cases();
    // A haplotype shorter than the read.
    let hap = rand_seq(60, 3);
    let read = rand_seq(100, 4);
    assert_eq!(
        ungapped_scan_hap(&read, &hap, 0, 0),
        legacy::ungapped_scan_hap(&read, &hap, 0, 0)
    );
    let k = legacy::counters();
    eprintln!("[realign-equiv] branch counters: {k:?}");
    for (name, v) in k {
        assert!(v > 0, "branch `{name}` never exercised");
    }
}

fn rand_seq(n: usize, seed: u64) -> Vec<u8> {
    (0..n as u64)
        .map(|i| bit2_to_ascii((mix64(i + seed) & 3) as u8))
        .collect()
}

/// Assembly corner cases the simulation rarely reaches: no repeat-free k, a graph with more
/// than 256 paths, more than 32 haplotypes, read-only cycles, and sub-25 / over-1100 bp
/// windows.
fn crafted_cases() -> Vec<(Vec<u8>, Pools, u32, u32)> {
    let mut rng = Rng(31);
    let mut out = Vec::new();
    // Pure and near-pure repeats (no repeat-free k up to 101).
    for unit in [&b"A"[..], b"AC", b"AGG", b"ACGTTGCA"] {
        let rw: Vec<u8> = unit.iter().copied().cycle().take(300).collect();
        out.push((rw, Pools::new(), 20, 280));
    }
    for n in [10usize, 24, 25, 26, 1100, 1101, 1200] {
        let rw = rand_seq(n, n as u64);
        out.push((rw, Pools::new(), 0, n as u32));
    }
    // k SNP bubbles spaced 40 bp apart, each carried by 3 reads: 2^k paths.
    for n_snp in [4usize, 6, 8, 9, 10] {
        for trial in 0..4u64 {
            let rw = rand_seq(40 * n_snp + 120, 1000 + trial * 31 + n_snp as u64);
            let mut p = Pools::new();
            for i in 0..n_snp {
                let at = 60 + 40 * i;
                let mut alt = rw.clone();
                alt[at] = rng.other_base(alt[at]);
                for _ in 0..3 {
                    let s = at - 20;
                    let e = at + 20;
                    p.push(s as u32, &alt[s..e], &[35; 40], 60, 0, &[(40, 0)]);
                }
            }
            p.sort();
            let we = rw.len() as u32;
            out.push((rw, p, 0, we));
        }
    }
    // Read-only cycles: reads that repeat a short motif inside unique reference.
    for trial in 0..20u64 {
        let rw = rand_seq(300, 7000 + trial);
        let mut p = Pools::new();
        let motif: Vec<u8> = rw[100..100 + 3 + (trial as usize % 9)].to_vec();
        let mut rd = rw[60..100].to_vec();
        for _ in 0..6 {
            rd.extend_from_slice(&motif);
        }
        rd.extend_from_slice(&rw[100..140]);
        rd.truncate(MAX_READ_LEN);
        let l = rd.len() as u32;
        for _ in 0..3 {
            p.push(
                60,
                &rd,
                &[35; MAX_READ_LEN],
                60,
                0,
                &[(40, 0), (l - 80, 1), (40, 0)],
            );
        }
        out.push((rw, p, 20, 280));
    }
    out
}

fn crafted_assembly_cases() {
    for (rw, p, ws, we) in crafted_cases() {
        let a = assemble_haplotypes(&rw, &p.reads, &p.packed, 0, p.reads.len(), ws, we);
        let b = legacy::assemble_haplotypes(&rw, &p.reads, &p.packed, 0, p.reads.len(), ws, we);
        assert_eq!(a, b);
    }
}

/// One `AsmScratch` reused across crafted corner cases (no repeat-free k, more than 256 paths,
/// cycles at every k, sub-25 / over-1100 bp windows) interleaved with simulated windows in a
/// scrambled order: every result must match the frozen reference.
#[test]
fn assembly_scratch_reuse_matches_frozen_reference() {
    let crafted = crafted_cases();
    let mut c = SimCfg::wgs(150_000, 41);
    c.str_frac = 0.15;
    c.dup_frac = 0.3;
    let s = simulate(&c);
    let aw = assembly_windows(&s);
    // (source, index): crafted cases and simulated windows, scrambled.
    let mut jobs: Vec<(bool, usize)> = (0..crafted.len())
        .map(|i| (true, i))
        .chain((0..aw.len()).map(|i| (false, i)))
        .collect();
    let mut rng = Rng(9);
    for i in (1..jobs.len()).rev() {
        jobs.swap(i, rng.below(i as u64 + 1) as usize);
    }
    let mut sc = AsmScratch::default();
    let mut n_multi = 0usize;
    for &(is_crafted, i) in &jobs {
        let (a, b) = if is_crafted {
            let (rw, p, ws, we) = &crafted[i];
            let n = p.reads.len();
            (
                assemble_haplotypes_with(&mut sc, rw, &p.reads, &p.packed, 0, n, *ws, *we),
                legacy::assemble_haplotypes(rw, &p.reads, &p.packed, 0, n, *ws, *we),
            )
        } else {
            let (ws, we, r_lo, r_hi) = aw[i];
            let rw = &s.refseq[(ws - REALIGN_FLANK) as usize..(we + REALIGN_FLANK) as usize];
            let (rd, pk) = (&s.p.reads, &s.p.packed);
            (
                assemble_haplotypes_with(&mut sc, rw, rd, pk, r_lo, r_hi, ws, we),
                legacy::assemble_haplotypes(rw, rd, pk, r_lo, r_hi, ws, we),
            )
        };
        assert_eq!(a, b, "job {is_crafted} {i}");
        n_multi += usize::from(a.len() > 1);
    }
    assert!(n_multi > 50, "only {n_multi} multi-haplotype windows");
}

/// Same answer on 1 thread, many threads, and with the window list processed in shuffled
/// chunks (stale thread-local scratch would show up here).
#[test]
fn realign_is_deterministic_across_thread_counts() {
    let mut c = SimCfg::wgs(150_000, 21);
    c.str_frac = 0.1;
    let s = simulate(&c);
    let run = |threads: usize| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| realign_windows(&s.windows, &s.p.reads, &s.p.packed, &s.p.cigs, &s.refseq))
    };
    let (u1, n1) = run(1);
    let (u8, n8) = run(8);
    assert_eq!(n1, n8);
    assert_eq!(flat_new(&u1), flat_new(&u8));
    // Window subsets in a scrambled order on one pool: per-window results must not depend on
    // what ran before on the same thread.
    let mut idx: Vec<usize> = (0..s.windows.len()).collect();
    let mut rng = Rng(5);
    for i in (1..idx.len()).rev() {
        idx.swap(i, rng.below(i as u64 + 1) as usize);
    }
    let clen = s.refseq.len() as u32;
    for &i in idx.iter().take(200) {
        let (ws, we) = s.windows[i];
        if ws < REALIGN_FLANK || we + REALIGN_FLANK > clen {
            continue;
        }
        let r_lo =
            s.p.reads
                .partition_point(|r| r.pos < ws.saturating_sub(READ_LOOKBACK));
        let r_hi = r_lo + s.p.reads[r_lo..].partition_point(|r| r.pos < we);
        let rw = &s.refseq[(ws - REALIGN_FLANK) as usize..(we + REALIGN_FLANK) as usize];
        let a = assemble_haplotypes(rw, &s.p.reads, &s.p.packed, r_lo, r_hi, ws, we);
        let b = legacy::assemble_haplotypes(rw, &s.p.reads, &s.p.packed, r_lo, r_hi, ws, we);
        assert_eq!(a, b);
    }
}

// ---------------- kernel-level fuzz ----------------

fn mutate(rng: &mut Rng, s: &[u8], n_ev: usize, alphabet_n: bool) -> Vec<u8> {
    let mut v = s.to_vec();
    for _ in 0..n_ev {
        if v.is_empty() {
            break;
        }
        let at = rng.below(v.len() as u64) as usize;
        match rng.below(4) {
            0 | 1 => {
                v[at] = if alphabet_n && rng.chance(0.2) {
                    b'N'
                } else {
                    rng.other_base(v[at])
                }
            }
            2 => {
                let span = if rng.chance(0.3) { 70 } else { 6 };
                let l = 1 + rng.below(span) as usize;
                let ins: Vec<u8> = (0..l).map(|_| rng.base()).collect();
                v.splice(at..at, ins);
            }
            _ => {
                let span = if rng.chance(0.3) { 70 } else { 6 };
                let l = (1 + rng.below(span) as usize).min(v.len() - at);
                v.drain(at..at + l);
            }
        }
    }
    v
}

fn rand_bases(rng: &mut Rng, n: usize, rep: bool) -> Vec<u8> {
    if rep && rng.chance(0.5) {
        let ul = 1 + rng.below(4) as usize;
        let unit: Vec<u8> = (0..ul).map(|_| rng.base()).collect();
        (0..n)
            .map(|i| {
                if rng.chance(0.05) {
                    rng.base()
                } else {
                    unit[i % ul]
                }
            })
            .collect()
    } else {
        (0..n).map(|_| rng.base()).collect()
    }
}

#[test]
fn hap_to_ref_matches_frozen_reference() {
    let mut rng = Rng(77);
    for it in 0..4000 {
        let n = 25 + rng.below(if it % 10 == 0 { 1075 } else { 400 }) as usize;
        let r = rand_bases(&mut rng, n, true);
        let n_ev = rng.below(6) as usize;
        let h = mutate(&mut rng, &r, n_ev, false);
        assert_eq!(
            cig_v(&align_hap_to_ref(&r, &h)),
            cig_v(&legacy::align_hap_to_ref(&r, &h)),
            "iteration {it}"
        );
    }
}

#[test]
fn ungapped_scan_and_sw_match_frozen_reference() {
    let mut rng = Rng(99);
    let mut bt_a = Vec::new();
    let mut bt_b = Vec::new();
    for it in 0..20_000 {
        let hl = 30 + rng.below(1300) as usize;
        let hap = rand_bases(&mut rng, hl, it % 3 == 0);
        let l = 21 + rng.below(140) as usize;
        let start = rng.below(hl as u64) as usize;
        let src: Vec<u8> = if start + l <= hl {
            hap[start..start + l].to_vec()
        } else {
            rand_bases(&mut rng, l, false)
        };
        let n_ev = rng.below(5) as usize;
        let mut read = mutate(&mut rng, &src, n_ev, true);
        read.truncate(MAX_READ_LEN);
        if read.len() < 2 {
            continue;
        }
        let est_p = if rng.chance(0.1) {
            rng.below(2 * hl as u64) as usize
        } else {
            start.saturating_add_signed(rng.below(21) as isize - 10)
        };
        let delta = rng.below(81) as isize - 40;
        assert_eq!(
            ungapped_scan_hap(&read, &hap, est_p, delta),
            legacy::ungapped_scan_hap(&read, &hap, est_p, delta),
            "ungapped iteration {it}"
        );
        let center = est_p.min(hl + 10);
        let wide = rng.chance(0.3);
        let a = align_read_sw(&read, &hap, center, wide, &mut bt_a);
        let b = legacy::align_read_sw(&read, &hap, center, wide, &mut bt_b);
        match (a, b) {
            (None, None) => {}
            (Some(a), Some(b)) => {
                assert_eq!(
                    (
                        a.aln.score,
                        a.aln.hap_start,
                        cig_v(&a.aln.cig),
                        a.edge_hit,
                        a.clipped
                    ),
                    (
                        b.aln.score,
                        b.aln.hap_start,
                        cig_v(&b.aln.cig),
                        b.edge_hit,
                        b.clipped
                    ),
                    "sw iteration {it}"
                );
            }
            _ => panic!("sw presence differs at iteration {it}"),
        }
    }
}

// ---------------- microbenchmark ----------------

/// `cargo test --release -p bmb-dv --lib realign_bench -- --ignored --nocapture`
/// (`BMB_REALIGN_BENCH_MBP`, default 2; `BMB_REALIGN_BENCH_THREADS`, default 1).
#[test]
#[ignore]
fn realign_bench() {
    let mbp: f64 = std::env::var("BMB_REALIGN_BENCH_MBP")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(2.0);
    let threads: usize = std::env::var("BMB_REALIGN_BENCH_THREADS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1);
    let t = Instant::now();
    let s = simulate(&SimCfg::wgs((mbp * 1e6) as usize, 1));
    eprintln!(
        "[realign-bench] sim {:.1} Mbp: {} reads, {} windows in {:.2}s",
        mbp,
        s.p.reads.len(),
        s.windows.len(),
        t.elapsed().as_secs_f64()
    );
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap();
    let time = |f: &(dyn Fn() -> usize + Sync)| -> (f64, usize) {
        let mut best = f64::MAX;
        let mut out = 0;
        for _ in 0..3 {
            let t = Instant::now();
            out = pool.install(f);
            best = best.min(t.elapsed().as_secs_f64());
        }
        (best * 1e3, out)
    };
    legacy::counters_reset();
    let (old_ms, old_n) = time(&|| {
        let (u, n) =
            legacy::realign_windows(&s.windows, &s.p.reads, &s.p.packed, &s.p.cigs, &s.refseq);
        u.len() * 1_000_000 + n
    });
    eprintln!(
        "[realign-bench] legacy stage profile (3 runs): {:?}",
        legacy::stage_ms()
    );
    eprintln!(
        "[realign-bench] legacy counters (3 runs): {:?}",
        legacy::counters()
    );
    let (new_ms, new_n) = time(&|| {
        let (u, n) = realign_windows(&s.windows, &s.p.reads, &s.p.packed, &s.p.cigs, &s.refseq);
        u.len() * 1_000_000 + n
    });
    assert_eq!(old_n, new_n);
    let aw = assembly_windows(&s);
    type AsmFn<'a> = dyn Fn(&[u8], usize, usize, u32, u32) -> usize + Sync + 'a;
    let asm = |f: &AsmFn| {
        time(&|| {
            aw.iter()
                .map(|&(ws, we, r_lo, r_hi)| {
                    let rw =
                        &s.refseq[(ws - REALIGN_FLANK) as usize..(we + REALIGN_FLANK) as usize];
                    f(rw, r_lo, r_hi, ws, we)
                })
                .sum()
        })
    };
    let (old_asm, _) = asm(&|rw, a, b, ws, we| {
        legacy::assemble_haplotypes(rw, &s.p.reads, &s.p.packed, a, b, ws, we).len()
    });
    let (new_asm, _) = asm(&|rw, a, b, ws, we| {
        assemble_haplotypes(rw, &s.p.reads, &s.p.packed, a, b, ws, we).len()
    });
    eprintln!(
        "[realign-bench] assembly of all {} selector windows (gapped or not): legacy {old_asm:.1} ms | new {new_asm:.1} ms",
        aw.len()
    );
    eprintln!(
        "[realign-bench] threads={threads} updates={} assembled={} | legacy {old_ms:.1} ms | new {new_ms:.1} ms | {:.2}x",
        new_n / 1_000_000,
        new_n % 1_000_000,
        old_ms / new_ms
    );
}

#[test]
#[ignore]
fn sw_kernel_bench() {
    let mut rng = Rng(5);
    let cases: Vec<(Vec<u8>, Vec<u8>, usize)> = (0..2000)
        .map(|_| {
            let hap = rand_bases(&mut rng, 600, false);
            let st = 200 + rng.below(100) as usize;
            let read = mutate(&mut rng, &hap[st..st + 150], 4, false);
            (read, hap, st)
        })
        .collect();
    for band in [SW_BAND_NARROW, SW_BAND_WIDE] {
        let mut bt = Vec::new();
        let t = Instant::now();
        let mut acc = 0i64;
        for _ in 0..10 {
            for (r, h, c) in &cases {
                acc += legacy::banded_local_sw(r, h, *c, band, &mut bt)
                    .map_or(0, |a| i64::from(a.aln.score));
            }
        }
        let old = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let mut acc2 = 0i64;
        for _ in 0..10 {
            for (r, h, c) in &cases {
                acc2 +=
                    banded_local_sw(r, h, *c, band, &mut bt).map_or(0, |a| i64::from(a.aln.score));
            }
        }
        let new = t.elapsed().as_secs_f64();
        assert_eq!(acc, acc2);
        let cells = 20000.0 * 150.0 * (2 * band + 1) as f64;
        eprintln!(
            "band {band}: legacy {:.2} ns/cell, new {:.2} ns/cell",
            old * 1e9 / cells,
            new * 1e9 / cells
        );
    }
}
