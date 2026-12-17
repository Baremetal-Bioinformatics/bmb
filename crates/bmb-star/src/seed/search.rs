//! Suffix-array searches that stop at every lookup, so that many can take turns.
//!
//! A search spends nearly all its time waiting for the index, which is far larger than any
//! cache. [`seed_reads`] loads what many searches need next before any of them goes on, so
//! their waits overlap.

use super::wavefront::{ReadSeedState, ScheduledSearch};
use super::{
    EncodedRead, SeedHit, SeedResult, SplitPiece, compare_seq_to_genome, median_u64,
    seed_read_with_splits,
};
use crate::index::StarIndex;
use crate::params::{GENOME_GUARD_LEN, StarParams};

/// Reads that take turns.
pub(crate) const SEED_GROUP_READS: usize = 64;

/// The longest match of a piece of a read (`ReadAlign_maxMappableLength2strands.cpp` L22–98,
/// with `maxMappableLength` and `findMultRange` from `SuffixArrayFuns.cpp`).
#[derive(Clone, Copy)]
pub(super) struct Search {
    start: usize,
    len: usize,
    dir_r: bool,
    step: Step,
    /// The next comparison: a suffix, the length known to match, and the length to match.
    suffix: u64,
    matched: usize,
    target: usize,
    low: Bound,
    high: Bound,
    /// The best suffix so far, and its match length.
    best: (u64, usize),
}

#[derive(Clone, Copy)]
enum Step {
    /// Look up the first bases in the prefix index, under this code.
    Prefix(u64),
    /// Extend the only suffix that starts with them.
    Unique,
    Low,
    High,
    Bisect,
    LowRange,
    /// Holds the first suffix of the range.
    HighRange(u64),
}

/// One end of the bisection, with its two previous places where the match was shorter
/// (`i1`, `i1a` and `i1b` in STAR), each with its match length.
#[derive(Clone, Copy, Default)]
struct Bound {
    at: (u64, usize),
    a: (u64, usize),
    b: (u64, usize),
}

impl Bound {
    fn new(at: (u64, usize)) -> Self {
        Self { at, a: at, b: at }
    }

    fn advance(&mut self, to: (u64, usize)) {
        if to.1 > self.at.1 {
            self.b = self.a;
            self.a = self.at;
        }
        self.at = to;
    }

    /// Set `a` to a suffix that matches as well as `best`, and `b` to one that does not.
    fn start_range(&mut self, best: (u64, usize)) {
        if self.at.1 < best.1 {
            self.b = self.at;
            self.a = best;
        } else if self.a.1 < self.at.1 {
            self.b = self.a;
            self.a = self.at;
        }
    }
}

impl Search {
    pub(super) fn new(
        index: &StarIndex,
        read1: &[Vec<u8>; 3],
        start: usize,
        len: usize,
        dir_r: bool,
    ) -> Self {
        let mut code = 0u64;
        let bases = &read1[0];
        for i in 0..len.min(index.g_sa_index_nbases as usize) {
            // An N, which only a capped search can meet, makes this -1 in STAR's 64 bits.
            let base = if dir_r {
                u64::from(bases[start + i])
            } else {
                3u64.wrapping_sub(u64::from(bases[start - i]))
            };
            code = (code << 2).wrapping_add(base);
        }
        Self {
            start,
            len,
            dir_r,
            step: Step::Prefix(code),
            suffix: 0,
            matched: 0,
            target: len,
            low: Bound::default(),
            high: Bound::default(),
            best: (0, 0),
        }
    }

    /// Load what the next call of [`Self::advance`] reads first. Returns the genome
    /// position it reads after that, if any.
    #[inline]
    fn warm(&self, index: &StarIndex, loaded: &mut u64) -> usize {
        if let Step::Prefix(code) = self.step {
            let bases = self.len.min(index.g_sa_index_nbases as usize);
            if bases > 0 {
                *loaded ^= index.sa_i.get(index.sa_index_start[bases - 1] + code);
            }
            return 0;
        }
        let place = index.sa.get(self.suffix);
        let offset = (place & index.g_strand_mask) as usize + self.matched;
        if place >> index.g_strand_bit == 0 {
            GENOME_GUARD_LEN + offset
        } else {
            (GENOME_GUARD_LEN + index.n_genome as usize).wrapping_sub(1 + offset)
        }
    }

    /// Do the next lookup. Returns the match once it is known.
    #[inline]
    pub(super) fn advance(
        &mut self,
        index: &StarIndex,
        read1: &[Vec<u8>; 3],
    ) -> Option<SeedHit> {
        if let Step::Prefix(code) = self.step {
            return self.look_up_prefix(index, code);
        }
        let (len, greater) = compare_seq_to_genome(
            index, read1, self.start, self.target, self.matched, self.suffix, self.dir_r,
        );
        let found = (self.suffix, len);
        match self.step {
            Step::Prefix(_) => unreachable!("handled above"),
            Step::Unique => return Some(hit(self.suffix, self.suffix, len)),
            Step::Low => {
                self.low = Bound::new(found);
                self.suffix = self.high.at.0;
                self.step = Step::High;
            }
            Step::High => {
                self.high = Bound::new(found);
                self.best = self.low.at;
                return self.bisect();
            }
            Step::Bisect => {
                self.best = found;
                if len == self.target {
                    return self.start_ranges();
                }
                if greater { self.low.advance(found) } else { self.high.advance(found) }
                return self.bisect();
            }
            Step::LowRange => {
                narrow(&mut self.low, found, self.target);
                return self.low_range();
            }
            Step::HighRange(first) => {
                narrow(&mut self.high, found, self.target);
                return self.high_range(first);
            }
        }
        None
    }

    fn look_up_prefix(&mut self, index: &StarIndex, mut code: u64) -> Option<SeedHit> {
        let index_bases = index.g_sa_index_nbases as usize;
        // Shorten the prefix until some suffix starts with it (L40–49).
        let mut bases = index_bases.min(self.len);
        let mut first = 0u64;
        while bases > 0 {
            first = index.sa_i.get(index.sa_index_start[bases - 1] + code);
            if first & index.sa_i_mark_absent_mask_c == 0 {
                break;
            }
            bases -= 1;
            code >>= 2;
        }

        // The last suffix that starts with it (L52–64).
        let mut last = index.n_sa - 1;
        let mut last_known = false;
        if bases > 0 && index.sa_index_start[bases - 1] + code + 1 < index.sa_index_start[bases] {
            let next = index.sa_i.get(index.sa_index_start[bases - 1] + code + 1);
            if next & index.sa_i_mark_absent_mask_c == 0 {
                last = (next & index.sa_i_mark_n_mask) - 1;
                last_known = true;
            }
        }
        let exact = last_known && first & index.sa_i_mark_n_mask_c == 0;

        if bases < index_bases && exact {
            // No suffix has one more base, and none of these has an N or a spacer.
            return Some(hit(first, last, bases));
        }
        if first == last && exact {
            self.step = Step::Unique;
            self.suffix = first;
        } else {
            self.step = Step::Low;
            self.suffix = first & index.sa_i_mark_n_mask;
            self.high.at.0 = last;
        }
        self.matched = if exact { bases } else { 0 };
        None
    }

    fn bisect(&mut self) -> Option<SeedHit> {
        let (low, high) = (self.low.at, self.high.at);
        if low.0 + 1 >= high.0 {
            return self.start_ranges();
        }
        self.matched = low.1.min(high.1);
        self.suffix = median_u64(low.0, high.0);
        self.step = Step::Bisect;
        None
    }

    /// Find the first and last suffix that match as well as the best one.
    fn start_ranges(&mut self) -> Option<SeedHit> {
        if self.best.1 < self.target {
            let (low, high) = (self.low.at, self.high.at);
            self.best = if low.1 > high.1 { low } else { high };
        }
        self.low.start_range(self.best);
        self.high.start_range(self.best);
        self.target = self.best.1;
        self.low_range()
    }

    fn low_range(&mut self) -> Option<SeedHit> {
        if self.next_in_range(self.low) {
            self.step = Step::LowRange;
            return None;
        }
        self.high_range(self.low.a.0)
    }

    fn high_range(&mut self, first: u64) -> Option<SeedHit> {
        if self.next_in_range(self.high) {
            self.step = Step::HighRange(first);
            return None;
        }
        Some(hit(first, self.high.a.0, self.best.1))
    }

    fn next_in_range(&mut self, Bound { a, b, .. }: Bound) -> bool {
        self.suffix = median_u64(a.0, b.0);
        self.matched = b.1;
        b.0.abs_diff(a.0) > 1
    }
}

fn narrow(bound: &mut Bound, found: (u64, usize), target: usize) {
    if found.1 == target { bound.a.0 = found.0 } else { bound.b = found }
}

fn hit(sa_start: u64, sa_end: u64, len: usize) -> SeedHit {
    SeedHit { sa_start, sa_end, max_len: len as u16 }
}

/// Reusable storage for [`seed_reads`].
#[derive(Default)]
pub(crate) struct SeedWorkspace {
    states: Vec<ReadSeedState>,
    turns: Vec<Turn>,
    splits: Vec<SplitPiece>,
}

/// A read's current search.
struct Turn {
    read: usize,
    scheduled: ScheduledSearch,
    search: Search,
    /// Genome position to load.
    place: usize,
}

impl Turn {
    fn next(
        read: usize,
        state: &mut ReadSeedState,
        index: &StarIndex,
        encoded: &EncodedRead,
        params: &StarParams,
    ) -> Option<Self> {
        let scheduled = state.next_search(params)?;
        let search = Search::new(
            index, &encoded.read1, scheduled.shift, scheduled.len, scheduled.i_dir == 0,
        );
        Some(Self { read, scheduled, search, place: 0 })
    }
}

/// Seed each read exactly as [`super::seed_read`] does.
pub(crate) fn seed_reads(
    index: &StarIndex,
    reads: &[EncodedRead],
    params: &StarParams,
    out: &mut [SeedResult],
    workspace: &mut SeedWorkspace,
) {
    for (reads, out) in reads.chunks(SEED_GROUP_READS).zip(out.chunks_mut(SEED_GROUP_READS)) {
        let dense = index.g_sa_sparse_d == 1;
        if !dense || seed_group(index, reads, params, out, workspace).is_none() {
            for (read, out) in reads.iter().zip(out) {
                seed_read_with_splits(index, read, params, out, &mut workspace.splits);
            }
        }
    }
}

/// Returns `None` for reads that the schedule does not support.
fn seed_group(
    index: &StarIndex,
    reads: &[EncodedRead],
    params: &StarParams,
    out: &mut [SeedResult],
    workspace: &mut SeedWorkspace,
) -> Option<()> {
    let SeedWorkspace { states, turns, .. } = workspace;
    if states.len() < reads.len() {
        states.resize_with(reads.len(), ReadSeedState::default);
    }
    turns.clear();
    for (i, (read, out)) in reads.iter().zip(&mut *out).enumerate() {
        if read.l_read > usize::from(u16::MAX) {
            return None;
        }
        states[i].begin_read(read, params, out).ok()?;
        turns.extend(Turn::next(i, &mut states[i], index, read, params));
    }

    let genome = index.genome_raw();
    while !turns.is_empty() {
        let mut loaded = 0u64;
        for turn in &mut *turns {
            turn.place = turn.search.warm(index, &mut loaded);
        }
        for turn in &*turns {
            loaded ^= genome.get(turn.place).copied().unwrap_or_default() as u64;
        }
        std::hint::black_box(loaded);

        let mut failed = false;
        turns.retain_mut(|turn| {
            let i = turn.read;
            let Some(hit) = turn.search.advance(index, &reads[i].read1) else { return true };
            failed |= states[i].apply_hit(turn.scheduled, hit, params, &mut out[i]).is_err();
            match Turn::next(i, &mut states[i], index, &reads[i], params) {
                Some(next) if !failed => {
                    *turn = next;
                    true
                }
                _ => false,
            }
        });
        if failed {
            return None;
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use super::*;
    use crate::seed::{mmp_search_single, seed_read};
    use crate::transcriptome::Mt19937;

    /// Core MMP query for a single `(piece_start, piece_length, dir_r)` (`ReadAlign_maxMappableLength2strands.cpp` L22–98).
    fn direct_search(
        index: &StarIndex,
        read1: &[Vec<u8>; 3],
        piece_start: usize,
        piece_length: usize,
        dir_r: bool,
    ) -> SeedHit {
        let g_sa_idx_nbases = index.g_sa_index_nbases as usize;
        let l_max = g_sa_idx_nbases.min(piece_length);
        let mut ind1 = 0u64;
        let r0 = &read1[0];
        if dir_r {
            for ii in 0..l_max {
                ind1 = (ind1 << 2) + r0[piece_start + ii] as u64;
            }
        } else {
            for ii in 0..l_max {
                ind1 = (ind1 << 2).wrapping_add(3u64.wrapping_sub(r0[piece_start - ii] as u64));
            }
        }

        // Shrink prefix until present in SAi (`L40–49`).
        let mut lind = l_max;
        let mut i_sa1 = 0u64;
        while lind > 0 {
            i_sa1 = index.sa_i.get(index.sa_index_start[lind - 1] + ind1);
            if (i_sa1 & index.sa_i_mark_absent_mask_c) == 0 {
                break;
            }
            lind -= 1;
            ind1 >>= 2;
        }

        // Upper bound `iSA2` (`L52–64`).
        let (i_sa2, i_sa2_good) =
            if lind > 0 && index.sa_index_start[lind - 1] + ind1 + 1 < index.sa_index_start[lind] {
                let v = index.sa_i.get(index.sa_index_start[lind - 1] + ind1 + 1);
                if (v & index.sa_i_mark_absent_mask_c) == 0 {
                    ((v & index.sa_i_mark_n_mask) - 1, true)
                } else {
                    (index.n_sa - 1, false)
                }
            } else {
                (index.n_sa - 1, false)
            };

        let i_sa1_no_n = (i_sa1 & index.sa_i_mark_n_mask_c) == 0;

        if lind < g_sa_idx_nbases && i_sa1_no_n && i_sa2_good {
            // Path A: k+1-mer absent and k-mer range has no N/spacer suffixes.
            SeedHit {
                sa_start: i_sa1,
                sa_end: i_sa2,
                max_len: lind as u16,
            }
        } else if i_sa1 == i_sa2 && i_sa1_no_n && i_sa2_good {
            // Path B: unique hit already; extend via direct genome comparison.
            let (max_l, _) =
                compare_seq_to_genome(index, read1, piece_start, piece_length, lind, i_sa1, dir_r);
            SeedHit {
                sa_start: i_sa1,
                sa_end: i_sa1,
                max_len: max_l as u16,
            }
        } else {
            // Path C: general binary search in SA.
            let init_l = if i_sa2_good && i_sa1_no_n { lind } else { 0 };
            let (sa_start, sa_end, max_l) = max_mappable_length(
                index,
                read1,
                piece_start,
                piece_length,
                i_sa1 & index.sa_i_mark_n_mask,
                i_sa2,
                dir_r,
                init_l,
            );
            SeedHit {
                sa_start,
                sa_end,
                max_len: max_l as u16,
            }
        }
    }

    /// Exact port of `findMultRange` (`SuffixArrayFuns.cpp` L106–131).
    #[allow(clippy::too_many_arguments)]
    fn find_mult_range(
        index: &StarIndex,
        i3: u64,
        l3: usize,
        i1: u64,
        l1: usize,
        mut i1a: u64,
        l1a: usize,
        mut i1b: u64,
        mut l1b: usize,
        read1: &[Vec<u8>; 3],
        dir_r: bool,
        s: usize,
    ) -> u64 {
        if l1 < l3 {
            l1b = l1;
            i1b = i1;
            i1a = i3;
        } else if l1a < l1 {
            l1b = l1a;
            i1b = i1a;
            i1a = i1;
        }

        while i1b.abs_diff(i1a) > 1 {
            let i1c = median_u64(i1a, i1b);
            let (l1c, _) = compare_seq_to_genome(index, read1, s, l3, l1b, i1c, dir_r);
            if l1c == l3 {
                i1a = i1c;
            } else {
                i1b = i1c;
                l1b = l1c;
            }
        }
        i1a
    }

    /// Exact port of `maxMappableLength` (`SuffixArrayFuns.cpp` L133–207).
    #[allow(clippy::too_many_arguments)]
    fn max_mappable_length(
        index: &StarIndex,
        read1: &[Vec<u8>; 3],
        s: usize,
        n: usize,
        mut i1: u64,
        mut i2: u64,
        dir_r: bool,
        mut l: usize,
    ) -> (u64, u64, usize) {
        let (mut l1, _) = compare_seq_to_genome(index, read1, s, n, l, i1, dir_r);
        let (mut l2, _) = compare_seq_to_genome(index, read1, s, n, l, i2, dir_r);
        l = l1.min(l2);

        let (mut l1a, mut l1b, mut i1a, mut i1b) = (l1, l1, i1, i1);
        let (mut l2a, mut l2b, mut i2a, mut i2b) = (l2, l2, i2, i2);

        let mut i3 = i1;
        let mut l3 = l1;
        while i1 + 1 < i2 {
            i3 = median_u64(i1, i2);
            let (l3_cur, comp_res) = compare_seq_to_genome(index, read1, s, n, l, i3, dir_r);
            l3 = l3_cur;
            if l3 == n {
                break;
            }
            if comp_res {
                if l3 > l1 {
                    l1b = l1a;
                    l1a = l1;
                    i1b = i1a;
                    i1a = i1;
                }
                i1 = i3;
                l1 = l3;
            } else {
                if l3 > l2 {
                    l2b = l2a;
                    l2a = l2;
                    i2b = i2a;
                    i2a = i2;
                }
                i2 = i3;
                l2 = l3;
            }
            l = l1.min(l2);
        }

        if l3 < n {
            if l1 > l2 {
                i3 = i1;
                l3 = l1;
            } else {
                i3 = i2;
                l3 = l2;
            }
        }

        let r1 = find_mult_range(index, i3, l3, i1, l1, i1a, l1a, i1b, l1b, read1, dir_r, s);
        let r2 = find_mult_range(index, i3, l3, i2, l2, i2a, l2a, i2b, l2b, read1, dir_r, s);
        (r1, r2, l3)
    }

    fn fixture() -> (StarIndex, StarParams) {
        let mut params = StarParams::default();
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../bmb/tests/fixtures/rnaseq-spill/index");
        let index = StarIndex::load(&path, &mut params).unwrap();
        (index, params)
    }

    /// Reads from either strand with a few changed bases, some with Ns or a repeated unit.
    fn random_reads(index: &StarIndex, count: usize) -> Vec<EncodedRead> {
        let mut random = Mt19937::new(11);
        let mut below = |n: usize| random.next_u32() as usize % n;
        let genome = &index.genome_raw()[GENOME_GUARD_LEN..][..index.n_genome as usize];
        (0..count)
            .map(|i| {
                let len = 20 + below(131);
                let start = below(genome.len() - len);
                let mut bases = genome[start..start + len].to_vec();
                if i % 7 == 0 {
                    let unit = 1 + below(4);
                    for k in unit..len {
                        bases[k] = bases[k - unit];
                    }
                }
                for base in &mut bases {
                    if *base > 3 || below(40) == 0 {
                        *base = below(4) as u8;
                    }
                }
                if i % 5 == 0 {
                    bases[below(len)] = 4;
                }
                if i % 2 == 0 {
                    bases.reverse();
                    bases.iter_mut().filter(|b| **b < 4).for_each(|b| *b = 3 - *b);
                }
                let complement: Vec<u8> =
                    bases.iter().map(|&b| if b < 4 { 3 - b } else { b }).collect();
                let reverse = complement.iter().rev().copied().collect();
                EncodedRead {
                    l_read: len,
                    read1: [bases, complement, reverse],
                    ..EncodedRead::default()
                }
            })
            .collect()
    }

    #[test]
    fn search_matches_the_direct_port() {
        let (index, _) = fixture();
        let mut lengths = [0usize; 3];
        for read in random_reads(&index, 4_000) {
            let bases = &read.read1[0];
            let pieces = bases.split(|&b| b > 3).map(|piece| {
                (piece.as_ptr() as usize - bases.as_ptr() as usize, piece.len())
            });
            for (start, len) in pieces.filter(|p| p.1 > 0) {
                for skip in (0..len).step_by(9) {
                    for (at, dir_r) in [(start + skip, true), (start + len - 1 - skip, false)] {
                        let want =
                            direct_search(&index, &read.read1, at, len - skip, dir_r);
                        let got =
                            mmp_search_single(&index, &read.read1, at, len - skip, dir_r);
                        assert_eq!(got, want, "{bases:?} at {at}, {} bases", len - skip);
                        lengths[(want.sa_end - want.sa_start).min(2) as usize] += 1;
                    }
                }
            }
        }
        assert!(lengths.iter().all(|&n| n > 100), "{lengths:?}");
    }

    #[test]
    fn groups_match_single_reads() {
        let (index, params) = fixture();
        let mut reads = random_reads(&index, 1_000);
        reads[3] = EncodedRead::default();
        let mut got: Vec<_> = reads.iter().map(|_| SeedResult::default()).collect();
        seed_reads(&index, &reads, &params, &mut got, &mut SeedWorkspace::default());
        for (read, got) in reads.iter().zip(&got) {
            let mut want = SeedResult::default();
            seed_read(&index, read, &params, &mut want);
            assert_eq!(got, &want);
        }
    }
}
