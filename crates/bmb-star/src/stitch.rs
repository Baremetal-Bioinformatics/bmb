//! STAR 2.7.11b recursive window stitching, pairwise seed stitching, local extension,
//! splice motif scoring, leaf filtering, and per-window transcript ranking.
//!
//! Matches `ReadAlign_stitchPieces.cpp` L265–350, `stitchWindowAligns.cpp`,
//! `stitchAlignToTranscript.cpp`, `extendAlign.cpp`, and `blocksOverlap.cpp`.

use std::ops::Range;

use crate::index::StarIndex;
use crate::params::{
    DEF_READ_SEQ_LENGTH_MAX, GENOME_GUARD_LEN, GENOME_SPACING_CHAR, MARK_FRAG_SPACER_BASE, MAX_N_EXONS,
    MAX_SJ_REPEAT_SEARCH, OutFilterIntronMotifs, OutFilterIntronStrands, OutSamStrandField,
    SCORE_MATCH, StarParams,
};
use crate::seed::EncodedRead;
use crate::window::{NO_SJ, WindowAlign, WindowWorkspace};

/// One aligned block (exon) within a `Transcript`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Exon {
    pub r_start: usize,
    pub g_start: u64,
    pub len: usize,
    pub i_frag: u8,
    pub sj_a: u64,
}

/// Candidate or finalized alignment (`Transcript` in STAR).
#[derive(Debug, Clone, PartialEq)]
pub struct Transcript {
    pub exons: [Exon; MAX_N_EXONS],
    pub n_exons: usize,
    /// Junction/gap type between `exons[i]` and `exons[i+1]`:
    /// `-3` = mate gap, `-2` = insertion, `-1` = deletion, `0..=6` = splice motif.
    pub canon_sj: [i8; MAX_N_EXONS],
    /// Left/right repeat shift `[jjL, jjR]` around junction `i`.
    pub shift_sj: [[u16; 2]; MAX_N_EXONS],
    /// `1` if junction `i` is in SJDB, `0` otherwise.
    pub sj_annot: [u8; MAX_N_EXONS],
    /// Strand of junction `i`: `0` undef, `1` `+`, `2` `-`.
    pub sj_str: [u8; MAX_N_EXONS],

    pub chr: u32,
    pub strand: u8,
    pub ro_str: u8,

    pub r_start: usize,
    pub ro_start: usize,
    pub r_length: usize,
    pub g_start: u64,
    pub g_length: u64,
    pub c_start: u64,
    pub mapped_length: usize,

    pub max_score: i32,
    pub n_match: usize,
    pub n_mm: usize,
    pub n_gap: usize,
    pub l_gap: u64,
    pub n_del: usize,
    pub l_del: u64,
    pub n_ins: usize,
    pub l_ins: u64,
    pub n_unique: usize,
    pub n_anchor: usize,

    pub i_frag: i8,
    pub sj_motif_strand: u8,
    pub sj_yes: bool,
    pub primary_flag: bool,
}

impl Default for Transcript {
    fn default() -> Self {
        Self {
            exons: [Exon::default(); MAX_N_EXONS],
            n_exons: 0,
            canon_sj: [0; MAX_N_EXONS],
            shift_sj: [[0; 2]; MAX_N_EXONS],
            sj_annot: [0; MAX_N_EXONS],
            sj_str: [0; MAX_N_EXONS],
            chr: 0,
            strand: 0,
            ro_str: 0,
            r_start: 0,
            ro_start: 0,
            r_length: 0,
            g_start: 0,
            g_length: 0,
            c_start: 0,
            mapped_length: 0,
            max_score: 0,
            n_match: 0,
            n_mm: 0,
            n_gap: 0,
            l_gap: 0,
            n_del: 0,
            l_del: 0,
            n_ins: 0,
            l_ins: 0,
            n_unique: 0,
            n_anchor: 0,
            i_frag: -1,
            sj_motif_strand: 0,
            sj_yes: false,
            primary_flag: false,
        }
    }
}

/// Output of `extendAlign` (`extendAlign.cpp`).
#[derive(Debug, Clone, Copy, Default)]
struct ExtendStep {
    extend_l: usize,
    max_score: i32,
    n_match: usize,
    n_mm: usize,
}

impl Transcript {
    #[inline]
    fn add_extend(&mut self, step: &ExtendStep) {
        self.max_score += step.max_score;
        self.n_match += step.n_match;
        self.n_mm += step.n_mm;
    }
}

/// Result of stitching all windows for a single read.
#[derive(Debug, Default)]
pub struct StitchResult {
    /// Per-window ranked transcripts (`trAll[0..nW]`), each non-empty and sorted by
    /// `(score desc, g_length asc)`.
    pub window_transcripts: Vec<Vec<Transcript>>,
    /// Index `(win_idx, 0)` of `trBest` in `window_transcripts`, or `None` if no valid window.
    pub best_win_idx: Option<usize>,
    /// The alignment being stitched. Back to its initial state after every window.
    scratch: Transcript,
}

impl StitchResult {
    pub fn clear(&mut self) {
        self.window_transcripts.clear();
        self.best_win_idx = None;
    }

    /// The best alignment of the read (`trBest`).
    pub fn best(&self) -> Option<&Transcript> {
        self.best_win_idx.map(|i_w| &self.window_transcripts[i_w][0])
    }

    /// The alignments close enough to the best to be reported, in order.
    fn reported(&self, params: &StarParams) -> impl Iterator<Item = &Transcript> {
        let best = self.best().map_or(0, |best| best.max_score);
        let least = best - params.out_filter_multimap_score_range;
        self.window_transcripts.iter().flatten().filter(move |t| t.max_score >= least)
    }

    pub(crate) fn recycle_windows(&mut self, buffers: &mut Vec<Vec<Transcript>>) {
        for mut window in self.window_transcripts.drain(..) {
            window.clear();
            buffers.push(window);
        }
        self.best_win_idx = None;
    }
}

/// Stitch all non-empty windows in `ws`, populating `out` (`ReadAlign_stitchPieces.cpp` L265–349).
///
/// [`stitch_windows_that_matter`] is faster, and leads to the same reported alignments.
pub fn stitch_all_windows(
    ws: &WindowWorkspace,
    read: &EncodedRead,
    index: &StarIndex,
    params: &StarParams,
    out: &mut StitchResult,
) {
    stitch_windows(ws, read, index, params, out, &mut Vec::new(), |_| false);
}

/// Stitch the windows whose alignments can be among those that
/// [`select_and_filter`](crate::filter::select_and_filter) keeps. Takes alignment buffers from
/// `buffers` and returns the previous ones there.
pub fn stitch_windows_that_matter(
    ws: &WindowWorkspace,
    read: &EncodedRead,
    index: &StarIndex,
    params: &StarParams,
    out: &mut StitchResult,
    buffers: &mut Vec<Vec<Transcript>>,
) {
    if let Some(needed) = score_to_skip_windows(ws, read, params) {
        // Only a window that can come within the range of `needed` gets stitched.
        let least = needed - params.out_filter_multimap_score_range;
        let skip = |wa: &[WindowAlign]| highest_window_score(wa, read, params) < least;
        stitch_windows(ws, read, index, params, out, buffers, skip);
        if out.best().is_some_and(|best| best.max_score >= needed) {
            if cfg!(debug_assertions) {
                let mut all = StitchResult::default();
                stitch_all_windows(ws, read, index, params, &mut all);
                assert!(out.reported(params).eq(all.reported(params)), "a skipped window matters");
                assert_eq!(out.best(), all.best());
            }
            return;
        }
    }
    stitch_windows(ws, read, index, params, out, buffers, |_| false);
}

/// The best score the read must reach for its poorest windows to be skipped, if any can be.
///
/// Most windows of a read pair hold a seed of one mate, and cannot compete with the window
/// where both mates align. STAR stitches them all and then keeps the alignments whose score is
/// within `outFilterMultimapScoreRange` of the best. Let a window be skipped when none of its
/// scores S can be within that range. The alignments that are kept do not change:
///
/// - Between windows, stitching shares only the best score of either mate alone and the number
///   of alignments. The number matters near its limit, where nothing is skipped here.
/// - In a later window, the score of one mate alone decides whether a worse alignment N of
///   that mate is looked at. That only matters if N then replaces a kept alignment T, whose
///   bases it must contain. T is then of the same mate, and its score is higher than S, so S is
///   not the best score of that mate.
fn score_to_skip_windows(
    ws: &WindowWorkspace,
    read: &EncodedRead,
    params: &StarParams,
) -> Option<i32> {
    /// An alignment can score less than its seeds cover: introns, gaps and length cost.
    const COST: i32 = 8;

    let windows = || ws.wa[..ws.n_w].iter().filter(|wa| !wa.is_empty());
    if windows().nth(1).is_none() || !only_bases_score(params) {
        return None;
    }
    let per_window = params.align_transcripts_per_window_nmax;
    // A window has at most one alignment for every choice of seeds.
    let alignments = windows().map(|wa| per_window.min(1 << wa.len().min(30))).sum::<usize>();
    if alignments + per_window >= params.align_transcripts_per_read_nmax {
        return None;
    }
    let covered = |wa: &Vec<WindowAlign>| {
        let mut end = 0;
        let mut sum = 0;
        for seed in wa {
            let seed_end = seed.r_start + seed.length;
            sum += seed_end.saturating_sub(end.max(seed.r_start));
            end = end.max(seed_end);
        }
        sum as i32
    };
    let needed = windows().map(covered).max()? - COST;
    let least = needed - params.out_filter_multimap_score_range;
    windows().any(|wa| highest_window_score(wa, read, params) < least).then_some(needed)
}

/// Whether a score is at most the number of aligned bases and the bonus for known junctions.
fn only_bases_score(params: &StarParams) -> bool {
    let costs = [
        params.score_gap,
        params.score_gap + params.score_gap_noncan,
        params.score_gap + params.score_gap_gcag,
        params.score_gap + params.score_gap_atac,
        params.score_del_open,
        params.score_del_base,
        params.score_ins_open,
        params.score_ins_base,
    ];
    costs.iter().all(|&cost| cost <= 0) && params.score_genomic_length_log2_scale <= 0.0
}

/// No alignment in a window scores more: every base of the mates that have seeds, and a known
/// junction between any two seeds.
fn highest_window_score(wa: &[WindowAlign], read: &EncodedRead, params: &StarParams) -> i32 {
    let bases = |mate: u8| {
        let aligned = wa.iter().any(|seed| seed.i_frag == mate);
        if aligned { read.read_length[mate as usize] } else { 0 }
    };
    let junctions = params.sjdb_score.max(0).saturating_mul(wa.len() as i32 - 1);
    junctions.saturating_add((bases(0) + bases(1)) as i32)
}

/// Stitch the windows that `skip` does not reject.
fn stitch_windows(
    ws: &WindowWorkspace,
    read: &EncodedRead,
    index: &StarIndex,
    params: &StarParams,
    out: &mut StitchResult,
    buffers: &mut Vec<Vec<Transcript>>,
    skip: impl Fn(&[WindowAlign]) -> bool,
) {
    out.recycle_windows(buffers);
    if ws.n_w == 0 {
        return;
    }
    let only_bases_score = only_bases_score(params);

    let mut max_score_mate = [0i32; 2];
    let mut tr_n_total = 0usize;
    // Score and genomic length of the best alignment so far.
    let mut best = (0, 0);

    for i_w in 0..ws.n_w {
        let wa = &ws.wa[i_w];
        if wa.is_empty() || skip(wa) {
            continue;
        }
        if tr_n_total + params.align_transcripts_per_window_nmax
            >= params.align_transcripts_per_read_nmax
        {
            break;
        }

        let wc = ws.wc[i_w];
        let tr_a = &mut out.scratch;
        tr_a.chr = wc.chr;
        tr_a.strand = wc.strand;
        tr_a.ro_str = wc.strand; // revertStrand is always false

        let r_seq = if tr_a.ro_str == 0 {
            &read.read1[0]
        } else {
            &read.read1[2]
        };

        let mut w_tr = buffers.pop().unwrap_or_default();
        stitch_window_aligns(
            0,
            wa,
            0,
            0,
            0,
            tr_a,
            read,
            r_seq,
            index,
            params,
            &mut w_tr,
            &mut max_score_mate,
            only_bases_score,
        );
        debug_assert!(
            !only_bases_score
                || w_tr.iter().all(|t| t.max_score <= highest_window_score(wa, read, params))
        );
        debug_assert_eq!(
            out.scratch,
            Transcript {
                chr: wc.chr,
                strand: wc.strand,
                ro_str: wc.strand,
                ..Transcript::default()
            }
        );

        if w_tr.is_empty() {
            if w_tr.capacity() > 0 {
                buffers.push(w_tr);
            }
            continue;
        }

        let cand = &w_tr[0];
        if cand.max_score > best.0 || (cand.max_score == best.0 && cand.g_length < best.1) {
            best = (cand.max_score, cand.g_length);
            out.best_win_idx = Some(out.window_transcripts.len());
        }

        tr_n_total += w_tr.len();
        out.window_transcripts.push(w_tr);
    }

    if best.0 == 0 {
        out.recycle_windows(buffers);
    }
}

/// Everything that including one more seed, and finishing the alignment after it, can change.
struct Undo {
    first: Exon,
    /// Index, exon and following junction of the last exon before the seed.
    last: Option<(usize, Exon, i8, [u16; 2], u8, u8)>,
    n_exons: usize,
    ro_start: usize,
    r_start: usize,
    r_length: usize,
    g_start: u64,
    g_length: u64,
    mapped_length: usize,
    max_score: i32,
    n_match: usize,
    n_mm: usize,
    n_gap: usize,
    l_gap: u64,
    n_del: usize,
    l_del: u64,
    n_ins: usize,
    l_ins: u64,
    n_unique: usize,
    n_anchor: usize,
    i_frag: i8,
    sj_motif_strand: u8,
    sj_yes: bool,
}

impl Undo {
    fn new(tr: &Transcript) -> Self {
        // Name every field, so that a new one cannot be forgotten here.
        let &Transcript {
            ref exons,
            n_exons,
            ref canon_sj,
            ref shift_sj,
            ref sj_annot,
            ref sj_str,
            chr: _,
            strand: _,
            ro_str: _,
            r_start,
            ro_start,
            r_length,
            g_start,
            g_length,
            c_start: _,
            mapped_length,
            max_score,
            n_match,
            n_mm,
            n_gap,
            l_gap,
            n_del,
            l_del,
            n_ins,
            l_ins,
            n_unique,
            n_anchor,
            i_frag,
            sj_motif_strand,
            sj_yes,
            primary_flag: _,
        } = tr;
        Self {
            first: exons[0],
            last: n_exons
                .checked_sub(1)
                .map(|i| (i, exons[i], canon_sj[i], shift_sj[i], sj_annot[i], sj_str[i])),
            n_exons,
            ro_start,
            r_start,
            r_length,
            g_start,
            g_length,
            mapped_length,
            max_score,
            n_match,
            n_mm,
            n_gap,
            l_gap,
            n_del,
            l_del,
            n_ins,
            l_ins,
            n_unique,
            n_anchor,
            i_frag,
            sj_motif_strand,
            sj_yes,
        }
    }

    fn restore(self, tr: &mut Transcript) {
        // A seed adds at most one exon. Unused exons stay at their default.
        if let Some(added) = tr.exons.get_mut(self.n_exons) {
            *added = Exon::default();
        }
        tr.exons[0] = self.first;
        if let Some((i, exon, canon_sj, shift_sj, sj_annot, sj_str)) = self.last {
            tr.exons[i] = exon;
            tr.canon_sj[i] = canon_sj;
            tr.shift_sj[i] = shift_sj;
            tr.sj_annot[i] = sj_annot;
            tr.sj_str[i] = sj_str;
        }
        tr.n_exons = self.n_exons;
        tr.ro_start = self.ro_start;
        tr.r_start = self.r_start;
        tr.r_length = self.r_length;
        tr.g_start = self.g_start;
        tr.g_length = self.g_length;
        tr.mapped_length = self.mapped_length;
        tr.max_score = self.max_score;
        tr.n_match = self.n_match;
        tr.n_mm = self.n_mm;
        tr.n_gap = self.n_gap;
        tr.l_gap = self.l_gap;
        tr.n_del = self.n_del;
        tr.l_del = self.l_del;
        tr.n_ins = self.n_ins;
        tr.l_ins = self.l_ins;
        tr.n_unique = self.n_unique;
        tr.n_anchor = self.n_anchor;
        tr.i_frag = self.i_frag;
        tr.sj_motif_strand = self.sj_motif_strand;
        tr.sj_yes = self.sj_yes;
    }
}

/// Recursive window stitching (`stitchWindowAligns.cpp`).
///
/// STAR copies the alignment for every seed it includes. Here one alignment is
/// extended in place, and the caller undoes the change.
#[allow(clippy::too_many_arguments)]
fn stitch_window_aligns(
    mut i_a: usize,
    wa: &[WindowAlign],
    mut score: i32,
    mut t_r2: usize,
    mut t_g2: u64,
    tr_a: &mut Transcript,
    read: &EncodedRead,
    r_seq: &[u8],
    index: &StarIndex,
    params: &StarParams,
    w_tr: &mut Vec<Transcript>,
    max_score_mate: &mut [i32; 2],
    only_bases_score: bool,
) {
    let n_a = wa.len();
    // At each seed, first try including it, then go on without it (`L311–351`).
    while i_a < n_a {
        let seed = wa[i_a];
        i_a += 1;
        let undo = Undo::new(tr_a);
        let d_score = if tr_a.n_exons > 0 {
            stitch_align_to_transcript(
                t_r2,
                t_g2,
                seed.r_start,
                seed.g_start,
                seed.length,
                seed.i_frag,
                seed.sj_a,
                params,
                r_seq,
                index,
                tr_a,
                read.out_filter_mismatch_nmax_total,
            )
        } else {
            tr_a.exons[0] = Exon {
                r_start: seed.r_start,
                g_start: seed.g_start,
                len: seed.length,
                i_frag: seed.i_frag,
                sj_a: seed.sj_a,
            };
            tr_a.r_start = seed.r_start;
            tr_a.g_start = seed.g_start;
            tr_a.n_exons = 1;
            tr_a.n_match = seed.length;
            (seed.length as i32) * SCORE_MATCH
        };

        if d_score > -1_000_000 {
            if seed.n_rep == 1 {
                tr_a.n_unique += 1;
            }
            if seed.anchor > 0 {
                tr_a.n_anchor += 1;
            }
            stitch_window_aligns(
                i_a,
                wa,
                score + d_score,
                seed.r_start + seed.length - 1,
                seed.g_start + seed.length as u64 - 1,
                tr_a,
                read,
                r_seq,
                index,
                params,
                w_tr,
                max_score_mate,
                only_bases_score,
            );
        }
        undo.restore(tr_a);

        if seed.anchor == 2 && tr_a.n_anchor == 0 {
            return;
        }
    }
    if t_r2 == 0 {
        return;
    }

    let l_read = read.l_read;
    // Skip an alignment that would be dropped below however well its ends extend.
    let hopeless = only_bases_score && {
        let highest = highest_score(tr_a, score, t_r2, read, params);
        let last = tr_a.n_exons - 1;
        let (first_mate, last_mate) = (tr_a.exons[0].i_frag, tr_a.exons[last].i_frag);
        let mate = (first_mate == last_mate).then_some(first_mate);
        let reach = highest.saturating_add(params.out_filter_multimap_score_range);
        !in_score_range(reach, mate, w_tr, max_score_mate)
    };
    if hopeless && !cfg!(debug_assertions) {
        return;
    }

    // Leaf: outer end extension (`stitchWindowAligns.cpp` L23–81, EXTEND_ORDER == 1).
    let v_order: [u8; 2] = if tr_a.ro_str == 0 { [0, 1] } else { [1, 0] };

    for &ord in &v_order {
        if ord == 0 {
            // Extend at start (left).
            if tr_a.r_start > 0 {
                let imate = tr_a.exons[0].i_frag as usize;
                let ext_to_end =
                    params.align_ends_ext[imate][usize::from(tr_a.strand != imate as u8)];
                if let Some(step) = extend_align(
                    r_seq,
                    index,
                    tr_a.r_start as i64 - 1,
                    tr_a.g_start as i64 - 1,
                    -1,
                    -1,
                    tr_a.r_start,
                    t_r2 - tr_a.r_start + 1,
                    tr_a.n_mm,
                    read.out_filter_mismatch_nmax_total,
                    params.out_filter_mismatch_nover_lmax,
                    ext_to_end,
                ) {
                    tr_a.add_extend(&step);
                    score += step.max_score;
                    tr_a.r_start -= step.extend_l;
                    tr_a.g_start -= step.extend_l as u64;
                    tr_a.exons[0].r_start = tr_a.r_start;
                    tr_a.exons[0].g_start = tr_a.g_start;
                    tr_a.exons[0].len += step.extend_l;
                }
            }
        } else {
            // Extend at end (right).
            if t_r2 < l_read {
                let last = tr_a.n_exons - 1;
                let imate = tr_a.exons[last].i_frag as usize;
                let ext_to_end =
                    params.align_ends_ext[imate][usize::from(imate as u8 == tr_a.strand)];
                if let Some(step) = extend_align(
                    r_seq,
                    index,
                    t_r2 as i64 + 1,
                    t_g2 as i64 + 1,
                    1,
                    1,
                    l_read - t_r2 - 1,
                    t_r2 - tr_a.r_start + 1,
                    tr_a.n_mm,
                    read.out_filter_mismatch_nmax_total,
                    params.out_filter_mismatch_nover_lmax,
                    ext_to_end,
                ) {
                    tr_a.add_extend(&step);
                    score += step.max_score;
                    t_r2 += step.extend_l;
                    t_g2 += step.extend_l as u64;
                    tr_a.exons[last].len += step.extend_l;
                }
            }
        }
    }

    // Reference-end soft-clip check (`L83–87`).
    if !params.align_soft_clip_at_reference_ends {
        let chr = tr_a.chr as usize;
        let last = tr_a.n_exons - 1;
        if (tr_a.exons[last].g_start + (l_read - tr_a.exons[last].r_start) as u64)
            > (index.chr_start[chr] + index.chr_length[chr])
            || tr_a.exons[0].g_start < (index.chr_start[chr] + tr_a.exons[0].r_start as u64)
        {
            return;
        }
    }

    // Compute `rLength` and `gLength` (`L90–94`).
    let mut r_length = 0usize;
    for ex in tr_a.exons.iter().take(tr_a.n_exons) {
        r_length += ex.len;
    }
    tr_a.r_length = r_length;
    // Wraps as in STAR when the second mate ends before the first. Rejected below.
    tr_a.g_length = (t_g2 + 1).wrapping_sub(tr_a.g_start);

    // Splice overhang filter (`L97–108`).
    for isj in 0..tr_a.n_exons - 1 {
        if tr_a.canon_sj[isj] >= 0 {
            if tr_a.sj_annot[isj] == 1 {
                let left_short = tr_a.exons[isj].len < params.align_sjdb_overhang_min
                    && (isj == 0
                        || tr_a.canon_sj[isj - 1] == -3
                        || (tr_a.sj_annot[isj - 1] == 0 && tr_a.canon_sj[isj - 1] >= 0));
                let right_short = tr_a.exons[isj + 1].len < params.align_sjdb_overhang_min
                    && (isj == tr_a.n_exons - 2
                        || tr_a.canon_sj[isj + 1] == -3
                        || (tr_a.sj_annot[isj + 1] == 0 && tr_a.canon_sj[isj + 1] >= 0));
                if left_short || right_short {
                    return;
                }
            } else if tr_a.exons[isj].len
                < params.align_sj_overhang_min + tr_a.shift_sj[isj][0] as usize
                || tr_a.exons[isj + 1].len
                    < params.align_sj_overhang_min + tr_a.shift_sj[isj][1] as usize
            {
                return;
            }
        }
    }
    if tr_a.n_exons > 1
        && tr_a.sj_annot[tr_a.n_exons - 2] == 1
        && tr_a.exons[tr_a.n_exons - 1].len < params.align_sjdb_overhang_min
    {
        return;
    }

    // Intron strand & motif consistency (`L111–152`).
    let mut sj_n = 0usize;
    let mut intron_motifs = [0u32; 3];
    tr_a.sj_yes = false;
    for iex in 0..tr_a.n_exons - 1 {
        if tr_a.canon_sj[iex] >= 0 {
            sj_n += 1;
            intron_motifs[tr_a.sj_str[iex] as usize] += 1;
            tr_a.sj_yes = true;
        }
    }
    tr_a.sj_motif_strand = if intron_motifs[1] > 0 && intron_motifs[2] == 0 {
        1
    } else if intron_motifs[1] == 0 && intron_motifs[2] > 0 {
        2
    } else {
        0
    };
    if intron_motifs[1] > 0
        && intron_motifs[2] > 0
        && params.out_filter_intron_strands == OutFilterIntronStrands::RemoveInconsistentStrands
    {
        return;
    }
    if sj_n > 0
        && tr_a.sj_motif_strand == 0
        && params.out_sam_strand_field == OutSamStrandField::IntronMotif
    {
        return;
    }
    match params.out_filter_intron_motifs {
        OutFilterIntronMotifs::None => {}
        OutFilterIntronMotifs::RemoveNoncanonical => {
            if tr_a.canon_sj[..tr_a.n_exons - 1].contains(&0) {
                return;
            }
        }
        OutFilterIntronMotifs::RemoveNoncanonicalUnannotated => {
            for iex in 0..tr_a.n_exons - 1 {
                if tr_a.canon_sj[iex] == 0 && tr_a.sj_annot[iex] == 0 {
                    return;
                }
            }
        }
    }

    // Spliced mate minimum mapped length (`L154–167`).
    {
        let mut nsj = 0usize;
        let mut exl = 0usize;
        for iex in 0..tr_a.n_exons {
            exl += tr_a.exons[iex].len;
            if iex == tr_a.n_exons - 1 || tr_a.canon_sj[iex] == -3 {
                let l_mate = read.read_length[tr_a.exons[iex].i_frag as usize];
                let min_over =
                    (params.align_spliced_mate_map_lmin_over_lmate * l_mate as f64) as usize;
                if nsj > 0 && (exl < params.align_spliced_mate_map_lmin || exl < min_over) {
                    return;
                }
                exl = 0;
                nsj = 0;
            } else if tr_a.canon_sj[iex] >= 0 {
                nsj += 1;
            }
        }
    }

    // Overlapping-mate consistency (`L179–219`).
    let last = tr_a.n_exons - 1;
    if tr_a.exons[0].i_frag != tr_a.exons[last].i_frag {
        if tr_a.exons[last].g_start + tr_a.exons[last].len as u64 <= tr_a.exons[0].g_start {
            return;
        }
        let mut iex_m2 = tr_a.n_exons;
        for (iex, &csj) in tr_a.canon_sj.iter().enumerate().take(last) {
            if csj == -3 {
                iex_m2 = iex + 1;
                break;
            }
        }
        if tr_a.exons[iex_m2 - 1].g_start + tr_a.exons[iex_m2 - 1].len as u64
            > tr_a.exons[iex_m2].g_start
        {
            let max_protrude = params.align_ends_protrude_n_bases_max;
            if tr_a.exons[0].g_start
                > tr_a.exons[iex_m2].g_start + tr_a.exons[0].r_start as u64 + max_protrude
            {
                return;
            }
            if tr_a.exons[iex_m2 - 1].g_start + tr_a.exons[iex_m2 - 1].len as u64
                > tr_a.exons[last].g_start
                    + (l_read - tr_a.exons[last].r_start) as u64
                    + max_protrude
            {
                return;
            }

            let mut iex1 = 1usize;
            let mut iex2 = iex_m2 + 1;
            while iex1 < iex_m2 {
                if tr_a.exons[iex1].g_start
                    >= tr_a.exons[iex2 - 1].g_start + tr_a.exons[iex2 - 1].len as u64
                {
                    break;
                }
                iex1 += 1;
            }
            while iex1 < iex_m2 && iex2 < tr_a.n_exons {
                if tr_a.canon_sj[iex1 - 1] < 0 {
                    iex1 += 1;
                    continue;
                }
                if tr_a.canon_sj[iex2 - 1] < 0 {
                    iex2 += 1;
                    continue;
                }
                if tr_a.exons[iex1].g_start != tr_a.exons[iex2].g_start
                    || (tr_a.exons[iex1 - 1].g_start + tr_a.exons[iex1 - 1].len as u64)
                        != (tr_a.exons[iex2 - 1].g_start + tr_a.exons[iex2 - 1].len as u64)
                {
                    return;
                }
                iex1 += 1;
                iex2 += 1;
            }
        }
    }

    // Genomic length log2 penalty (`L221–225`).
    if params.score_genomic_length_log2_scale != 0.0 {
        let span = (tr_a.exons[last].g_start + tr_a.exons[last].len as u64
            - tr_a.exons[0].g_start) as f64;
        score += (span.log2() * params.score_genomic_length_log2_scale - 0.5).ceil() as i32;
        score = score.max(0);
    }

    tr_a.ro_start = if tr_a.ro_str == 0 {
        tr_a.r_start
    } else {
        l_read - tr_a.r_start - tr_a.r_length
    };
    tr_a.max_score = score;

    let mate = (tr_a.exons[0].i_frag == tr_a.exons[last].i_frag).then_some(tr_a.exons[0].i_frag);
    tr_a.i_frag = mate.map_or(-1, |mate| mate as i8);
    if let Some(mate) = mate {
        let best = &mut max_score_mate[mate as usize];
        debug_assert!(!hopeless || score < *best);
        *best = score.max(*best);
    }

    // Per-window deduplication & insertion (`L245–304`).
    // This wraps for a huge range, as in STAR and in `select_and_filter`.
    let reach = score.wrapping_add(params.out_filter_multimap_score_range);
    let in_range = in_score_range(reach, mate, w_tr, max_score_mate);
    debug_assert!(!(hopeless && in_range), "skipped an alignment that is in range");

    if in_range {
        tr_a.mapped_length = tr_a.r_length;
        let mut i_tr = 0usize;
        while i_tr < w_tr.len() {
            let n_overlap = blocks_overlap(tr_a, &w_tr[i_tr]);
            let u_new = tr_a.mapped_length - n_overlap;
            let u_old = w_tr[i_tr].mapped_length - n_overlap;
            if u_new == 0 && score < w_tr[i_tr].max_score {
                break;
            } else if u_old == 0 {
                w_tr.remove(i_tr);
            } else {
                i_tr += 1;
            }
        }

        if i_tr == w_tr.len() {
            let mut ins = 0usize;
            while ins < w_tr.len() {
                if score > w_tr[ins].max_score
                    || (score == w_tr[ins].max_score && tr_a.g_length < w_tr[ins].g_length)
                {
                    break;
                }
                ins += 1;
            }
            w_tr.insert(ins, tr_a.clone());
            if w_tr.len() > params.align_transcripts_per_window_nmax {
                w_tr.truncate(params.align_transcripts_per_window_nmax);
            }
        }
    }
}

/// Whether an alignment's score plus the multimapper range, `reach`, gets to the best of its
/// window, or to the best of its mate when it has only one (`stitchWindowAligns.cpp` L245–249).
fn in_score_range(
    reach: i32,
    mate: Option<u8>,
    w_tr: &[Transcript],
    max_score_mate: &[i32; 2],
) -> bool {
    reach >= w_tr.first().map_or(0, |t| t.max_score)
        || mate.is_some_and(|mate| reach >= max_score_mate[mate as usize])
}

/// What an alignment scores if every base outside its ends, up to the ends of the mates,
/// matches. `r_end` is its last base in the read.
fn highest_score(
    tr: &Transcript,
    score: i32,
    r_end: usize,
    read: &EncodedRead,
    params: &StarParams,
) -> i32 {
    // The mates have one base between them.
    let first_mate_end = match read.read_n_mates {
        2 => read.read_length[usize::from(tr.ro_str != 0)],
        _ => read.l_read,
    };
    let start = if tr.r_start > first_mate_end { first_mate_end + 1 } else { 0 };
    let end = if r_end < first_mate_end { first_mate_end } else { read.l_read };
    let bases = tr.r_start - start + end - (r_end + 1);

    // The ends only make the alignment longer, which costs more.
    let last = &tr.exons[tr.n_exons - 1];
    let span = (last.g_start + last.len as u64).saturating_sub(tr.exons[0].g_start).max(1);
    let length_cost = (f64::from(span.ilog2()) * params.score_genomic_length_log2_scale - 0.5).ceil();
    (score + bases as i32 + length_cost as i32).max(0)
}

/// Where to break between two seeds around a gap in the genome: the first shift from the end
/// of seed A with the best score, its motif, and the motif's penalty.
///
/// `read`, `donor` and `acceptor` give the base at a shift: the read's, and the genome's on
/// the side of A and of B. An intron has a motif, with penalties from its parameters.
///
/// Shifts past `r_gap` are inside seed B. Where that matches the genome, they can only lower the
/// score, and need no look. `b_matches` tells whether it does: the places of a short seed include
/// some where the genome has an N or ends after fewer bases.
fn best_break(
    read: impl Fn(i64) -> u8,
    donor: impl Fn(i64) -> u8,
    acceptor: impl Fn(i64) -> u8,
    shifts: Range<i64>,
    r_gap: i64,
    b_matches: impl FnOnce() -> bool,
    intron: Option<&StarParams>,
) -> (i64, i32, i32) {
    let mut b_matches = Some(b_matches);
    let least = |params: &StarParams| {
        params.score_gap_gcag.max(params.score_gap_atac).max(params.score_gap_noncan).max(0)
    };
    let least_penalty = intron.map_or(0, least);
    let (mut best_score, mut best) = (-999_999, (0, 999, 0));
    let mut score = 0;
    let mut shift = shifts.start;
    loop {
        let (rb, ga, gb) = (read(shift), donor(shift), acceptor(shift));
        if rb == ga && rb != gb {
            score += SCORE_MATCH;
        }
        if rb != ga && rb == gb {
            score -= SCORE_MATCH;
        }

        if score + least_penalty > best_score {
            let (motif, penalty) = intron.map_or((-1, 0), |params| {
                match (donor(shift + 1), donor(shift + 2), acceptor(shift - 1), gb) {
                    (2, 3, 0, 2) => (1, 0),                     // GTAG
                    (1, 3, 0, 1) => (2, 0),                     // CTAC
                    (2, 1, 0, 2) => (3, params.score_gap_gcag), // GCAG
                    (1, 3, 2, 1) => (4, params.score_gap_gcag), // CTGC
                    (0, 3, 0, 1) => (5, params.score_gap_atac), // ATAC
                    (2, 3, 0, 3) => (6, params.score_gap_atac), // GTAT
                    _ => (0, params.score_gap_noncan),
                }
            });
            if score + penalty > best_score {
                best_score = score + penalty;
                best = (shift, motif, penalty);
            }
        } else if shift >= r_gap && b_matches.take().is_some_and(|b_matches| b_matches()) {
            break;
        }

        shift += 1;
        if shift >= shifts.end {
            break;
        }
    }
    best
}

/// Pairwise seed stitching (`stitchAlignToTranscript.cpp`).
#[allow(clippy::too_many_arguments)]
fn stitch_align_to_transcript(
    r_a_end: usize,
    g_a_end: u64,
    mut r_b_start: usize,
    mut g_b_start: u64,
    mut l: usize,
    i_frag_b: u8,
    sj_ab: u64,
    params: &StarParams,
    r_seq: &[u8],
    index: &StarIndex,
    tr_a: &mut Transcript,
    out_filter_mismatch_nmax_total: usize,
) -> i32 {
    if tr_a.n_exons >= MAX_N_EXONS {
        return -1_000_010;
    }

    let last = tr_a.n_exons - 1;
    let mut score: i32 = 0;

    // Case 1: Fast SJDB-split pair (`L18–34`).
    if sj_ab != NO_SJ
        && tr_a.exons[last].sj_a == sj_ab
        && tr_a.exons[last].i_frag == i_frag_b
        && r_b_start == r_a_end + 1
        && g_a_end + 1 < g_b_start
    {
        let sj_idx = sj_ab as usize;
        if index.sjdb_motif[sj_idx] == 0
            && (l <= index.sjdb_shift_right[sj_idx] as usize
                || tr_a.exons[last].len <= index.sjdb_shift_left[sj_idx] as usize)
        {
            return -1_000_006;
        }
        let next = tr_a.n_exons;
        tr_a.exons[next].len = l;
        tr_a.exons[next].r_start = r_b_start;
        tr_a.exons[next].g_start = g_b_start;
        tr_a.canon_sj[last] = index.sjdb_motif[sj_idx] as i8;
        tr_a.shift_sj[last] = [
            index.sjdb_shift_left[sj_idx] as u16,
            index.sjdb_shift_right[sj_idx] as u16,
        ];
        tr_a.sj_annot[last] = 1;
        tr_a.sj_str[last] = index.sjdb_strand[sj_idx];
        tr_a.n_exons += 1;
        tr_a.n_match += l;
        score += (l as i32) * SCORE_MATCH + params.sjdb_score;
    } else {
        tr_a.sj_annot[last] = 0;
        tr_a.sj_str[last] = 0;

        if tr_a.exons[last].i_frag == i_frag_b {
            // Case 2: Same-fragment stitching (`L39–351`).
            let g_b_end = g_b_start + l as u64 - 1;
            let r_b_end = r_b_start + l - 1;
            if r_b_end <= r_a_end {
                return -1_000_001;
            }
            if g_b_end <= g_a_end {
                return -1_000_002;
            }
            if r_b_start <= r_a_end {
                let shift = r_a_end - r_b_start + 1;
                g_b_start += shift as u64;
                r_b_start = r_a_end + 1;
                l = r_b_end - r_b_start + 1;
            }

            score += (l as i32) * SCORE_MATCH;

            let g_gap = g_b_start as i64 - g_a_end as i64 - 1;
            let r_gap = r_b_start as i64 - r_a_end as i64 - 1;
            // Signed `n_match` avoids debug underflow when `j_r < 0` re-evaluates more
            // mismatches inside seed A than `l` (C++ unsigned wraparound cancels at `tr_a.n_match += n_match`).
            let mut n_match: i64 = l as i64;
            let mut n_mm = 0usize;
            let mut del = 0u64;
            let mut ins = 0u64;
            let mut n_ins = 0usize;
            let mut n_del = 0usize;
            let mut j_r: i64 = 0;
            let mut j_can: i32 = 999;
            let g_b_start1 = g_b_start as i64 - r_gap - 1;

            if g_gap == 0 && r_gap == 0 {
                // Subcase 2a: adjacent.
            } else if g_gap > 0 && r_gap > 0 && r_gap == g_gap {
                // Subcase 2b: gapless mismatch fill (`L80–93`).
                for ii in 1..=r_gap {
                    let gb = index.g_at(g_a_end as i64 + ii);
                    let rb = r_seq[(r_a_end as i64 + ii) as usize];
                    if gb < 4 && rb < 4 {
                        if rb == gb {
                            score += SCORE_MATCH;
                            n_match += 1;
                        } else {
                            score -= SCORE_MATCH;
                            n_mm += 1;
                        }
                    }
                }
            } else if g_gap > r_gap {
                // Subcase 2c: Deletion or Splice Junction (`L95–254`).
                n_del = 1;
                del = (g_gap - r_gap) as u64;
                if params.align_intron_max > 0 && del > params.align_intron_max {
                    return -1_000_003;
                }

                // Step 1: backtrack donor start `jR1` (`L104–109`).
                let mut score1: i32 = 0;
                let mut j_r1: i64 = 1;
                loop {
                    j_r1 -= 1;
                    let rb = r_seq[(r_a_end as i64 + j_r1) as usize];
                    let ga = index.g_at(g_a_end as i64 + j_r1);
                    let gb = index.g_at(g_b_start1 + j_r1);
                    if rb != gb && gb < 4 && rb == ga {
                        score1 -= SCORE_MATCH;
                    }
                    if !(score1 + params.score_stitch_sj_shift >= 0
                        && (tr_a.exons[last].len as i64) + j_r1 > 1)
                    {
                        break;
                    }
                }

                // Step 2: forward scan for optimal splice/del break `jR` (`L111–156`).
                let j_pen;
                (j_r, j_can, j_pen) = best_break(
                    |shift| r_seq[(r_a_end as i64 + shift) as usize],
                    |shift| index.g_at(g_a_end as i64 + shift),
                    |shift| index.g_at(g_b_start1 + shift),
                    j_r1..r_b_end as i64 - r_a_end as i64,
                    r_gap,
                    || {
                        let genome = GENOME_GUARD_LEN + g_b_start as usize;
                        r_seq[r_b_start..][..l] == index.genome_raw()[genome..][..l]
                    },
                    (del >= params.align_intron_min).then_some(params),
                );

                // Step 3: repeat shift calculation & left-flush (`L159–173`).
                let mut jj_l: usize = 0;
                let mut jj_r: usize = 0;
                while g_a_end as i64 + j_r >= jj_l as i64 && jj_l <= MAX_SJ_REPEAT_SEARCH {
                    let ga = index.g_at(g_a_end as i64 - jj_l as i64 + j_r);
                    let gb = index.g_at(g_b_start1 - jj_l as i64 + j_r);
                    if ga == gb && ga < 4 {
                        jj_l += 1;
                    } else {
                        break;
                    }
                }
                while g_a_end as i64 + jj_r as i64 + j_r + 1 < index.n_genome as i64
                    && jj_r <= MAX_SJ_REPEAT_SEARCH
                {
                    let ga = index.g_at(g_a_end as i64 + jj_r as i64 + j_r + 1);
                    let gb = index.g_at(g_b_start1 + jj_r as i64 + j_r + 1);
                    if ga == gb && ga < 4 {
                        jj_r += 1;
                    } else {
                        break;
                    }
                }

                if j_can <= 0 {
                    j_r -= jj_l as i64;
                    if (tr_a.exons[last].len as i64) + j_r < 1 {
                        return -1_000_005;
                    }
                    jj_r += jj_l;
                    jj_l = 0;
                }

                // Step 4: score bases around junction (`L177–195`).
                let ii_start = 1i64.min(j_r + 1);
                let ii_end = r_gap.max(j_r);
                for ii in ii_start..=ii_end {
                    let g1 = if ii <= j_r {
                        g_a_end as i64 + ii
                    } else {
                        g_b_start1 + ii
                    };
                    let gb = index.g_at(g1);
                    let rb = r_seq[(r_a_end as i64 + ii) as usize];
                    if gb < 4 && rb < 4 {
                        if rb == gb {
                            if ii >= 1 && ii <= r_gap {
                                score += SCORE_MATCH;
                                n_match += 1;
                            }
                        } else {
                            score -= SCORE_MATCH;
                            n_mm += 1;
                            if ii < 1 || ii > r_gap {
                                score -= SCORE_MATCH;
                                n_match -= 1;
                            }
                        }
                    }
                }

                // Step 5: SJDB lookup & gap penalty (`L198–241`).
                let sjdb_hit = if index.sjdb_n > 0 {
                    let j_s = (g_a_end as i64 + j_r + 1) as u64;
                    let j_e = (g_b_start1 + j_r) as u64;
                    index.find_sjdb(j_s, j_e)
                } else {
                    None
                };

                if let Some(sjdb_ind) = sjdb_hit {
                    j_can = index.sjdb_motif[sjdb_ind] as i32;
                    if j_can == 0 {
                        let sl = index.sjdb_shift_left[sjdb_ind] as usize;
                        if l <= sl || tr_a.exons[last].len <= sl {
                            return -1_000_006;
                        }
                        j_r += sl as i64;
                        if (r_a_end as i64 + j_r) >= r_b_end as i64 {
                            return -1_000_006;
                        }
                        jj_l = sl;
                        jj_r = index.sjdb_shift_right[sjdb_ind] as usize;
                    }
                    tr_a.sj_annot[last] = 1;
                    tr_a.sj_str[last] = index.sjdb_strand[sjdb_ind];
                    score += params.sjdb_score;
                } else if del >= params.align_intron_min {
                    score += params.score_gap + j_pen;
                } else {
                    score += (del as i32) * params.score_del_base + params.score_del_open;
                    j_can = -1;
                    tr_a.sj_annot[last] = 0;
                }

                tr_a.shift_sj[last] = [jj_l as u16, jj_r as u16];
                tr_a.canon_sj[last] = j_can as i8;

                // Step 6: unannotated strand (`L247–253`).
                if tr_a.sj_annot[last] == 0 {
                    tr_a.sj_str[last] = if j_can > 0 {
                        (2 - (j_can % 2)) as u8
                    } else {
                        0
                    };
                }
            } else if r_gap > g_gap {
                // Subcase 2d: Insertion (`L255–305`).
                ins = (r_gap - g_gap) as u64;
                n_ins = 1;
                if g_gap == 0 {
                    j_r = 0;
                } else if g_gap < 0 {
                    j_r = 0;
                    score -= (-g_gap as i32) * SCORE_MATCH;
                } else {
                    let mut score1 = 0i32;
                    let mut max_score1 = 0i32;
                    for j_r1 in 1..=g_gap {
                        let gb = index.g_at(g_a_end as i64 + j_r1);
                        if gb < 4 {
                            score1 += if r_seq[(r_a_end as i64 + j_r1) as usize] == gb {
                                SCORE_MATCH
                            } else {
                                -SCORE_MATCH
                            };
                            score1 += if r_seq[(r_a_end as i64 + ins as i64 + j_r1) as usize] == gb
                            {
                                -SCORE_MATCH
                            } else {
                                SCORE_MATCH
                            };
                        }
                        if score1 > max_score1
                            || (score1 == max_score1 && params.align_insertion_flush_right)
                        {
                            max_score1 = score1;
                            j_r = j_r1;
                        }
                    }
                    for ii in 1..=g_gap {
                        let r1 =
                            (r_a_end as i64 + ii + if ii <= j_r { 0 } else { ins as i64 }) as usize;
                        let gb = index.g_at(g_a_end as i64 + ii);
                        let rb = r_seq[r1];
                        if gb < 4 && rb < 4 {
                            if rb == gb {
                                score += SCORE_MATCH;
                                n_match += 1;
                            } else {
                                score -= SCORE_MATCH;
                                n_mm += 1;
                            }
                        }
                    }
                }

                if params.align_insertion_flush_right {
                    let limit = r_b_end as i64 - r_a_end as i64 - ins as i64;
                    while j_r < limit {
                        let gb = index.g_at(g_a_end as i64 + j_r + 1);
                        if r_seq[(r_a_end as i64 + j_r + 1) as usize] != gb || gb == 4 {
                            break;
                        }
                        j_r += 1;
                    }
                    if j_r == limit {
                        return -1_000_009;
                    }
                }

                score += (ins as i32) * params.score_ins_base + params.score_ins_open;
                j_can = -2;
            }

            // Acceptance check (`L314–316`).
            let mm_ok = tr_a.n_mm + n_mm <= out_filter_mismatch_nmax_total;
            let sj_mm_ok = j_can < 0
                || (j_can < 7
                    && n_mm as i32
                        <= params.align_sj_stitch_mismatch_nmax[((j_can + 1) / 2) as usize]);

            if mm_ok && sj_mm_ok {
                tr_a.n_mm += n_mm;
                tr_a.n_match = (tr_a.n_match as i64 + n_match) as usize;

                if del >= params.align_intron_min {
                    tr_a.n_gap += n_del;
                    tr_a.l_gap += del;
                } else {
                    tr_a.n_del += n_del;
                    tr_a.l_del += del;
                }

                if del == 0 && ins == 0 {
                    tr_a.exons[last].len += r_b_end - r_a_end;
                } else if del > 0 {
                    tr_a.exons[last].len = (tr_a.exons[last].len as i64 + j_r) as usize;
                    let next = tr_a.n_exons;
                    tr_a.exons[next].len = (r_b_end as i64 - r_a_end as i64 - j_r) as usize;
                    tr_a.exons[next].r_start = (r_a_end as i64 + j_r + 1) as usize;
                    tr_a.exons[next].g_start = (g_b_start1 + j_r + 1) as u64;
                    tr_a.n_exons += 1;
                } else if ins > 0 {
                    tr_a.n_ins += n_ins;
                    tr_a.l_ins += ins;
                    tr_a.exons[last].len = (tr_a.exons[last].len as i64 + j_r) as usize;
                    let next = tr_a.n_exons;
                    tr_a.exons[next].len =
                        (r_b_end as i64 - r_a_end as i64 - j_r - ins as i64) as usize;
                    tr_a.exons[next].r_start = (r_a_end as i64 + j_r + ins as i64 + 1) as usize;
                    tr_a.exons[next].g_start = (g_a_end as i64 + 1 + j_r) as u64;
                    tr_a.canon_sj[last] = -2;
                    tr_a.sj_annot[last] = 0;
                    tr_a.n_exons += 1;
                }
            } else {
                return -1_000_007;
            }
        } else if g_b_start + tr_a.exons[0].r_start as u64 + params.align_ends_protrude_n_bases_max
            >= tr_a.exons[0].g_start
            || tr_a.exons[0].g_start < tr_a.exons[0].r_start as u64
        {
            // Case 3: Cross-mate stitching (`L352–408`).
            if params.align_mates_gap_max > 0
                && g_b_start
                    > tr_a.exons[last].g_start
                        + tr_a.exons[last].len as u64
                        + params.align_mates_gap_max
            {
                return -1_000_004;
            }

            score += (l as i32) * SCORE_MATCH;

            // Inner extension of mate A rightward (`L373–381`).
            let ext_a = params.align_ends_ext[tr_a.exons[last].i_frag as usize][1];
            if let Some(step) = extend_align(
                r_seq,
                index,
                r_a_end as i64 + 1,
                g_a_end as i64 + 1,
                1,
                1,
                DEF_READ_SEQ_LENGTH_MAX,
                tr_a.n_match,
                tr_a.n_mm,
                out_filter_mismatch_nmax_total,
                params.out_filter_mismatch_nover_lmax,
                ext_a,
            ) {
                tr_a.add_extend(&step);
                score += step.max_score;
                tr_a.exons[last].len += step.extend_l;
            }

            let next = tr_a.n_exons;
            tr_a.exons[next].r_start = r_b_start;
            tr_a.exons[next].g_start = g_b_start;
            tr_a.exons[next].len = l;
            tr_a.n_match += l;

            // Inner extension of mate B leftward (`L388–400`).
            let ext_b = params.align_ends_ext[i_frag_b as usize][1];
            let ext_len = if ext_b {
                DEF_READ_SEQ_LENGTH_MAX
            } else {
                let raw =
                    g_b_start as i64 - tr_a.exons[0].g_start as i64 + tr_a.exons[0].r_start as i64;
                raw.max(0) as usize
            };
            if let Some(step) = extend_align(
                r_seq,
                index,
                r_b_start as i64 - 1,
                g_b_start as i64 - 1,
                -1,
                -1,
                ext_len,
                tr_a.n_match,
                tr_a.n_mm,
                out_filter_mismatch_nmax_total,
                params.out_filter_mismatch_nover_lmax,
                ext_b,
            ) {
                tr_a.add_extend(&step);
                score += step.max_score;
                tr_a.exons[next].r_start -= step.extend_l;
                tr_a.exons[next].g_start -= step.extend_l as u64;
                tr_a.exons[next].len += step.extend_l;
            }

            tr_a.canon_sj[last] = -3;
            tr_a.sj_annot[last] = 0;
            tr_a.n_exons += 1;
        } else {
            return -1_000_008;
        }
    }

    let final_last = tr_a.n_exons - 1;
    tr_a.exons[final_last].i_frag = i_frag_b;
    tr_a.exons[final_last].sj_a = sj_ab;
    score
}

/// Exact port of `extendAlign` (`extendAlign.cpp`).
#[allow(clippy::too_many_arguments)]
fn extend_align(
    r_seq: &[u8],
    index: &StarIndex,
    r_start: i64,
    g_start: i64,
    d_r: i64,
    d_g: i64,
    l: usize,
    l_prev: usize,
    n_mm_prev: usize,
    n_mm_max: usize,
    p_mm_max: f64,
    extend_to_end: bool,
) -> Option<ExtendStep> {
    let mut score: i32 = 0;
    let mut n_match: usize = 0;
    let mut n_mm: usize = 0;
    let mut best = ExtendStep::default();

    if extend_to_end {
        let mut i_ext = 0usize;
        while i_ext < l {
            let r_pos = r_start + d_r * i_ext as i64;
            let g_pos = g_start + d_g * i_ext as i64;
            if g_pos == -1
                || g_pos >= index.n_genome as i64
                || index.g_at(g_pos) == GENOME_SPACING_CHAR
            {
                return Some(ExtendStep {
                    extend_l: 0,
                    max_score: -999_999_999,
                    n_match: 0,
                    n_mm: n_mm_max + 1,
                });
            }
            if r_pos < 0 || r_pos >= r_seq.len() as i64 {
                break;
            }
            let rb = r_seq[r_pos as usize];
            if rb == MARK_FRAG_SPACER_BASE {
                break;
            }
            let gb = index.g_at(g_pos);
            if rb > 3 || gb > 3 {
                i_ext += 1;
                continue;
            }
            if gb == rb {
                n_match += 1;
                score += SCORE_MATCH;
            } else {
                n_mm += 1;
                score -= SCORE_MATCH;
            }
            i_ext += 1;
        }
        if i_ext > 0 {
            return Some(ExtendStep {
                extend_l: i_ext,
                max_score: score,
                n_match,
                n_mm,
            });
        }
        return None;
    }

    let max_mm_cap = (p_mm_max * (l_prev + l) as f64).min(n_mm_max as f64);
    // Keep only the bases that exist in both sequences.
    let available = |start: i64, len: usize| {
        match usize::try_from(start) {
            Ok(start) if start < len => if d_r > 0 { len - start } else { start + 1 },
            _ => 0,
        }
    };
    debug_assert_eq!(d_r, d_g);
    let l = l.min(available(r_start, r_seq.len())).min(available(g_start, index.n_genome as usize));
    if l == 0 {
        return None;
    }
    let span = |start: usize| if d_r > 0 { start..start + l } else { start + 1 - l..start + 1 };
    let bases = BasePairs {
        read: &r_seq[span(r_start as usize)],
        genome: &index.genome_raw()[span(GENOME_GUARD_LEN + g_start as usize)],
        forward: d_r > 0,
    };

    let mut i = 0;
    while i < l {
        // The score only rises within a run of matches and the mismatch limit does not fall,
        // so the end of the run decides whether it gives a new best.
        let run = bases.matches_from(i);
        if run > 0 {
            i += run;
            n_match += run;
            score += run as i32 * SCORE_MATCH;
            let cur_cap = (p_mm_max * (l_prev + i) as f64).min(n_mm_max as f64);
            if score > best.max_score && (n_mm + n_mm_prev) as f64 <= cur_cap {
                best = ExtendStep { extend_l: i, max_score: score, n_match, n_mm };
            }
            if i == l {
                break;
            }
        }
        let (rb, gb) = bases.at(i);
        if gb == GENOME_SPACING_CHAR || rb == MARK_FRAG_SPACER_BASE {
            break;
        }
        i += 1;
        if rb > 3 || gb > 3 {
            continue;
        }
        if (n_mm + n_mm_prev) as f64 >= max_mm_cap {
            break;
        }
        n_mm += 1;
        score -= SCORE_MATCH;
    }

    if best.extend_l > 0 { Some(best) } else { None }
}

/// Equally long stretches of a read and the genome, walked from the front or from the back.
pub(crate) struct BasePairs<'a> {
    pub(crate) read: &'a [u8],
    pub(crate) genome: &'a [u8],
    pub(crate) forward: bool,
}

impl BasePairs<'_> {
    pub(crate) fn at(&self, i: usize) -> (u8, u8) {
        let i = if self.forward { i } else { self.read.len() - 1 - i };
        (self.read[i], self.genome[i])
    }

    /// How many bases from `i` on are the same A, C, G or T in both.
    pub(crate) fn matches_from(&self, i: usize) -> usize {
        let n = self.read.len();
        let mut end = i;
        while end + 8 <= n {
            let start = if self.forward { end } else { n - end - 8 };
            let word = |bases: &[u8]| {
                let bytes = bases[start..start + 8].try_into().unwrap();
                // The next base to compare goes in the lowest byte.
                if self.forward { u64::from_le_bytes(bytes) } else { u64::from_be_bytes(bytes) }
            };
            let (read, genome) = (word(self.read), word(self.genome));
            let differ = (read ^ genome) | (genome & 0xfcfc_fcfc_fcfc_fcfc);
            if differ != 0 {
                return end - i + differ.trailing_zeros() as usize / 8;
            }
            end += 8;
        }
        while end < n {
            let (read, genome) = self.at(end);
            if read != genome || genome > 3 {
                break;
            }
            end += 1;
        }
        end - i
    }
}

/// Exact port of `blocksOverlap` (`blocksOverlap.cpp` L3–40).
pub fn blocks_overlap(t1: &Transcript, t2: &Transcript) -> usize {
    let mut i1 = 0usize;
    let mut i2 = 0usize;
    let mut n_overlap = 0usize;
    while i1 < t1.n_exons && i2 < t2.n_exons {
        let rs1 = t1.exons[i1].r_start;
        let rs2 = t2.exons[i2].r_start;
        let re1 = rs1 + t1.exons[i1].len;
        let re2 = rs2 + t2.exons[i2].len;
        let gs1 = t1.exons[i1].g_start;
        let gs2 = t2.exons[i2].g_start;

        if rs1 >= re2 {
            i2 += 1;
        } else if rs2 >= re1 {
            i1 += 1;
        } else if gs1.wrapping_sub(rs1 as u64) != gs2.wrapping_sub(rs2 as u64) {
            if re1 >= re2 {
                i2 += 1;
            }
            if re2 >= re1 {
                i1 += 1;
            }
        } else {
            n_overlap += re1.min(re2) - rs1.max(rs2);
            if re1 >= re2 {
                i2 += 1;
            }
            if re2 >= re1 {
                i1 += 1;
            }
        }
    }
    n_overlap
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::filter::{AlignResult, MapOutcome, select_and_filter};
    use crate::seed::{SeedResult, seed_read};
    use std::path::Path;

    /// `extendAlign.cpp` one base at a time.
    #[allow(clippy::too_many_arguments)]
    fn extend_by_base(
        r_seq: &[u8],
        index: &StarIndex,
        r_start: i64,
        g_start: i64,
        d_r: i64,
        d_g: i64,
        l: usize,
        l_prev: usize,
        n_mm_prev: usize,
        n_mm_max: usize,
        p_mm_max: f64,
    ) -> Option<ExtendStep> {
        let mut score: i32 = 0;
        let mut n_match: usize = 0;
        let mut n_mm: usize = 0;
        let mut best = ExtendStep::default();
        let max_mm_cap = (p_mm_max * (l_prev + l) as f64).min(n_mm_max as f64);
        for i in 0..l {
            let r_pos = r_start + d_r * i as i64;
            let g_pos = g_start + d_g * i as i64;
            if g_pos <= -1 || g_pos >= index.n_genome as i64 {
                break;
            }
            let gb = index.g_at(g_pos);
            if gb == GENOME_SPACING_CHAR {
                break;
            }
            if r_pos < 0 || r_pos >= r_seq.len() as i64 {
                break;
            }
            let rb = r_seq[r_pos as usize];
            if rb == MARK_FRAG_SPACER_BASE {
                break;
            }
            if rb > 3 || gb > 3 {
                continue;
            }

            if gb == rb {
                n_match += 1;
                score += SCORE_MATCH;
                if score > best.max_score {
                    let cur_cap = (p_mm_max * (l_prev + i + 1) as f64).min(n_mm_max as f64);
                    if (n_mm + n_mm_prev) as f64 <= cur_cap {
                        best = ExtendStep {
                            extend_l: i + 1,
                            max_score: score,
                            n_match,
                            n_mm,
                        };
                    }
                }
            } else {
                if (n_mm + n_mm_prev) as f64 >= max_mm_cap {
                    break;
                }
                n_mm += 1;
                score -= SCORE_MATCH;
            }
        }

        if best.extend_l > 0 { Some(best) } else { None }
    }

    /// `stitchAlignToTranscript.cpp` L111–156, which looks at every shift.
    fn break_by_full_scan(
        (read, donor, acceptor): (&[u8], &[u8], &[u8]),
        shifts: Range<i64>,
        params: &StarParams,
        is_intron: bool,
    ) -> (i64, i32, i32) {
        let at = |bases: &[u8], shift: i64| bases[(shift + 60) as usize];
        let (mut best_score, mut best, mut score) = (-999_999, (0, 999, 0), 0);
        for shift in shifts {
            let (rb, ga, gb) = (at(read, shift), at(donor, shift), at(acceptor, shift));
            if rb == ga && rb != gb {
                score += 1;
            }
            if rb != ga && rb == gb {
                score -= 1;
            }
            let ends = [
                at(donor, shift + 1), at(donor, shift + 2), at(acceptor, shift - 1), gb,
            ];
            let motifs =
                [[2, 3, 0, 2], [1, 3, 0, 1], [2, 1, 0, 2], [1, 3, 2, 1], [0, 3, 0, 1], [2, 3, 0, 3]];
            let motif = motifs.iter().position(|m| *m == ends).map_or(0, |i| i as i32 + 1);
            let (motif, penalty) = match motif {
                _ if !is_intron => (-1, 0),
                0 => (0, params.score_gap_noncan),
                1 | 2 => (motif, 0),
                3 | 4 => (motif, params.score_gap_gcag),
                _ => (motif, params.score_gap_atac),
            };
            if best_score < score + penalty {
                best_score = score + penalty;
                best = (shift, motif, penalty);
            }
        }
        best
    }

    #[test]
    fn the_early_break_matches_a_full_scan() {
        let mut random = crate::transcriptome::Mt19937::new(3);
        let mut below = |n: u32| random.next_u32() % n;
        let mut motifs = [0; 8];
        for round in 0..200_000 {
            let mut params = StarParams::default();
            if round % 3 == 0 {
                params.score_gap_noncan = below(12) as i32 - 9;
                params.score_gap_gcag = below(8) as i32 - 5;
                params.score_gap_atac = below(12) as i32 - 9;
            }
            let bases = 2 + below(4);
            let mut draw = || (0..240).map(|_| below(bases).min(4) as u8).collect::<Vec<_>>();
            let (read, mut donor, mut acceptor) = (draw(), draw(), draw());
            let r_gap = below(12) as i64;
            let first = -(below(20) as i64);
            let end = r_gap + 1 + below(60) as i64;
            for at in 0..240 {
                let shift = at as i64 - 60;
                if shift > r_gap || below(3) > 0 {
                    acceptor[at] = read[at];
                }
                if round % 5 == 0 && shift > r_gap && below(8) == 0 {
                    acceptor[at] = below(6) as u8;
                }
                if shift <= 0 || below(2) > 0 {
                    donor[at] = read[at];
                }
            }
            let is_intron = round % 4 != 0;
            let at = |bases: &[u8], shift: i64| bases[(shift + 60) as usize];
            let got = best_break(
                |shift| at(&read, shift),
                |shift| at(&donor, shift),
                |shift| at(&acceptor, shift),
                first..end,
                r_gap,
                || (r_gap + 1..end).all(|shift| at(&read, shift) == at(&acceptor, shift)),
                is_intron.then_some(&params),
            );
            let sides = (&read[..], &donor[..], &acceptor[..]);
            assert_eq!(got, break_by_full_scan(sides, first..end, &params, is_intron));
            motifs[(got.1 + 1) as usize] += 1;
        }
        assert!(motifs.iter().all(|&n| n > 50), "{motifs:?}");
    }

    #[test]
    fn bounds_hold_for_huge_scores() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../bmb/tests/fixtures/rnaseq-spill/index");
        let mut defaults = StarParams::default();
        let index = StarIndex::load(&path, &mut defaults).unwrap();
        // Bases 300 to 450 of the only chromosome, which STAR leaves unmapped with a range so
        // large that a score plus the range wraps.
        let genome = &index.genome_raw()[crate::params::GENOME_GUARD_LEN + 300..][..150];
        let sequence: Vec<u8> = genome.iter().map(|&b| b"ACGT"[b as usize]).collect();
        let map = |params: &StarParams, sequence: &[u8]| {
            let qualities = vec![b'I'; sequence.len()];
            let read =
                EncodedRead::encode(vec![b'r'], b'N', true, sequence.to_vec(), qualities, None, params);
            let mut seeds = SeedResult::default();
            seed_read(&index, &read, params, &mut seeds);
            let mut windows = WindowWorkspace::new(params.win_bin_n);
            windows.build_windows(&index, &seeds.pieces, read.l_read, params);
            let mut stitched = StitchResult::default();
            let buffers = &mut Vec::new();
            stitch_windows_that_matter(&windows, &read, &index, params, &mut stitched, buffers);
            let mut found = AlignResult::default();
            let outcome = select_and_filter(&stitched, &read, &index, params, &mut found);
            (outcome, found.n_tr)
        };
        assert_eq!(map(&defaults, &sequence), (MapOutcome::Mapped, 1));
        let mut params = defaults.clone();
        params.out_filter_multimap_score_range = i32::MAX - 100;
        assert_eq!(map(&params, &sequence), (MapOutcome::UnmappedOther, 0));

        // Two junction bonuses overflow, but neither alignment of this read has a junction.
        let mut params = defaults;
        params.seed_search_start_lmax = 0;
        let sequence = b"GGCAAATACCTGTCTACAGATGCGCCGTTCGTACAAGAGCACCGCTCTCAAGAACCCGACCGAAACGGAAGCTAACCCGT";
        assert_eq!(map(&params, sequence), (MapOutcome::Mapped, 2));
        params.sjdb_score = 1 << 30;
        assert_eq!(map(&params, sequence), (MapOutcome::Mapped, 2));
    }

    #[test]
    fn extension_by_runs_matches_extension_by_base() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../bmb/tests/fixtures/rnaseq-spill/index");
        let mut params = StarParams::rnaseq_preset();
        let index = StarIndex::load(&path, &mut params).unwrap();
        let n_genome = index.n_genome;
        let mut state = 11u64;
        let mut draw = |n: u64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 33) % n
        };
        let mut extended = 0;
        for round in 0..200_000 {
            let len = 1 + draw(120);
            // Include starts before, inside and past the genome, and the spacers in it.
            let g_first = draw(n_genome + 20) as i64 - 10;
            let error = [0, 2, 10, 60][round % 4];
            let mut read: Vec<u8> = (0..len as i64)
                .map(|i| match g_first + i {
                    _ if draw(100) < error => draw(5) as u8,
                    g if g < 0 || g >= n_genome as i64 => draw(4) as u8,
                    g => index.g_at(g).min(4),
                })
                .collect();
            if draw(3) == 0 {
                let at = draw(len) as usize;
                read[at] = MARK_FRAG_SPACER_BASE;
            }
            let step = if draw(2) == 0 { 1 } else { -1 };
            let at = draw(len + 2) as i64 - 1;
            let l = if draw(4) == 0 { DEF_READ_SEQ_LENGTH_MAX } else { draw(130) as usize };
            let (l_prev, mm_prev) = (draw(150) as usize, draw(4) as usize);
            let mm_max = draw(12) as usize;
            let p_mm = [0.04, 0.1, 0.3, 1.0][draw(4) as usize];
            let g = g_first + at;
            let got = extend_align(
                &read, &index, at, g, step, step, l, l_prev, mm_prev, mm_max, p_mm, false,
            );
            let want = extend_by_base(
                &read, &index, at, g, step, step, l, l_prev, mm_prev, mm_max, p_mm,
            );
            let fields = |step: ExtendStep| (step.extend_l, step.max_score, step.n_match, step.n_mm);
            assert_eq!(got.map(fields), want.map(fields), "round {round}");
            extended += usize::from(want.is_some());
        }
        assert!(extended > 50_000, "{extended} extensions");
    }
}
