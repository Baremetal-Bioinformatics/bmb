//! STAR 2.7.11b anchor window binning, merging, flanking, SJDB seed splitting,
//! and seed-to-window assignment (`ReadAlign_stitchPieces.cpp`,
//! `ReadAlign_createExtendWindowsWithAlign.cpp`, `ReadAlign_assignAlignToWindow.cpp`,
//! `sjAlignSplit.cpp`).

use crate::index::StarIndex;
use crate::params::{StarParams, WIN_BIN_MAX};
use crate::seed::SeedPiece;

/// Sentinel for non-SJDB seeds (`(uint)-1` in C++).
pub const NO_SJ: u64 = u64::MAX;

/// Window coordinates (`WC[iWin]`). Dead merged windows have `g_start > g_end` (`1, 0`).
#[derive(Debug, Clone, Copy, Default)]
pub struct WindowCoord {
    pub chr: u32,
    pub strand: u8,
    pub g_start: usize,
    pub g_end: usize,
}

/// One seed alignment assigned to a window (`WA[iWin][iA]`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct WindowAlign {
    pub r_start: usize,
    pub length: usize,
    pub g_start: u64,
    pub n_rep: u64,
    pub anchor: u8,
    pub i_frag: u8,
    pub sj_a: u64,
}

/// Load the index entries that windows and stitching will read for these seeds.
///
/// Nearly all of them miss the caches. Stitching would wait for one at a time,
/// but the processor fetches many at once from a loop that does nothing else.
pub(crate) fn warm_index<'a>(
    index: &StarIndex,
    seeds: impl IntoIterator<Item = &'a SeedPiece>,
    starts: &mut Vec<usize>,
) {
    /// Seeds with more places than this rarely get stitched in all of them.
    const PLACES: u64 = 4;
    starts.clear();
    for piece in seeds {
        for i_sa in piece.sa_start..=piece.sa_end.min(piece.sa_start + PLACES - 1) {
            let place = index.sa.get(i_sa);
            let start = place & index.g_strand_mask;
            let length = piece.length as u64;
            starts.push(if place >> index.g_strand_bit == 0 {
                start as usize
            } else {
                index.n_genome.saturating_sub(length + start) as usize
            });
        }
    }
    let genome = index.genome();
    let mut bases = 0u8;
    for &start in &*starts {
        bases ^= genome.get(start).copied().unwrap_or_default();
    }
    std::hint::black_box(bases);
}

/// Reusable per-thread workspace for window binning and seed assignment.
pub struct WindowWorkspace {
    /// `win_bin[strand][bin]` -> window index or `WIN_BIN_MAX`.
    win_bin: [Vec<u16>; 2],
    /// Ranges written in `win_bin` for fast O(windows) cleanup between reads.
    dirty: Vec<(u8, usize, usize)>,
    /// Window coordinates (`WC[0..n_w]`).
    pub wc: Vec<WindowCoord>,
    /// Seed alignments per window (`WA[0..n_w]`).
    pub wa: Vec<Vec<WindowAlign>>,
    /// Eviction length threshold per window (`WALrec[0..n_w]`).
    pub wa_l_rec: Vec<usize>,
    /// Number of active windows (`nW`); may be set to 0 if a window overflows with all anchors.
    pub n_w: usize,
    /// `true` if `assignAlignToWindow` triggered `MARKER_TOO_MANY_ANCHORS_PER_WINDOW`.
    pub too_many_anchors: bool,
}

impl WindowWorkspace {
    pub fn new(win_bin_n: usize) -> Self {
        Self {
            win_bin: [vec![WIN_BIN_MAX; win_bin_n], vec![WIN_BIN_MAX; win_bin_n]],
            dirty: Vec::with_capacity(256),
            wc: Vec::with_capacity(256),
            wa: Vec::with_capacity(256),
            wa_l_rec: Vec::with_capacity(256),
            n_w: 0,
            too_many_anchors: false,
        }
    }

    /// Clear `win_bin` dirty entries from the previous read and reset window arrays.
    fn reset(&mut self, win_bin_n: usize) {
        for &(strand, lo, hi) in &self.dirty {
            self.win_bin[strand as usize][lo..=hi].fill(WIN_BIN_MAX);
        }
        self.dirty.clear();
        if self.win_bin[0].len() != win_bin_n {
            self.win_bin[0].resize(win_bin_n, WIN_BIN_MAX);
            self.win_bin[1].resize(win_bin_n, WIN_BIN_MAX);
        }
        self.wc.clear();
        self.wa_l_rec.clear();
        self.n_w = 0;
        self.too_many_anchors = false;
    }

    #[inline]
    fn mark_bin_range(&mut self, strand: u8, lo: usize, hi: usize, val: u16) {
        self.win_bin[strand as usize][lo..=hi].fill(val);
        self.dirty.push((strand, lo, hi));
    }

    /// Run Pass A (anchor window creation/merging), flank extension, and Pass B (all seed assignment).
    /// Exact replica of `ReadAlign_stitchPieces.cpp` L14–185.
    pub fn build_windows(
        &mut self,
        index: &StarIndex,
        pieces: &[SeedPiece],
        l_read: usize,
        params: &StarParams,
    ) {
        self.reset(params.win_bin_n);

        // Pass A: create and merge anchor windows (`ReadAlign_stitchPieces.cpp` L41–93).
        for pc in pieces {
            if pc.n_rep <= params.win_anchor_multimap_nmax as u64 {
                let a_dir = pc.dir;
                let a_length = pc.length as u64;

                for i_sa in pc.sa_start..=pc.sa_end {
                    let raw = index.sa.get(i_sa);
                    let mut a_str = (raw >> index.g_strand_bit) as u8;
                    let mut a1 = raw & index.g_strand_mask;

                    // Normalize to + strand genomic coordinate (`L58–65`).
                    if a_dir == 1 && a_str == 0 {
                        a_str = 1;
                    } else if a_dir == 0 && a_str == 1 {
                        a1 = index.n_genome - (a_length + a1);
                    } else if a_dir == 1 && a_str == 1 {
                        a_str = 0;
                        a1 = index.n_genome - (a_length + a1);
                    }

                    if a1 >= index.sj_g_start {
                        if let Some((a1_d, _len_d, a1_a, _len_a, _isj)) =
                            sj_align_split(a1, a_length, index)
                        {
                            if !self.create_extend_window(a1_d, a_str, index, params) {
                                break;
                            }
                            if !self.create_extend_window(a1_a, a_str, index, params) {
                                break;
                            }
                        }
                    } else if !self.create_extend_window(a1, a_str, index, params) {
                        break;
                    }
                }
            }
        }

        // Flank extension (`ReadAlign_stitchPieces.cpp` L96–118).
        let n_w = self.n_w;
        for i_win in 0..n_w {
            let wc = self.wc[i_win];
            if wc.g_start <= wc.g_end {
                let mut wb = wc.g_start;
                for _ in 0..params.win_flank_nbins {
                    if wb == 0 || index.chr_bin[(wb - 1) >> params.win_bin_chr_nbits] != wc.chr {
                        break;
                    }
                    wb -= 1;
                    self.win_bin[wc.strand as usize][wb] = i_win as u16;
                }
                if wb < wc.g_start {
                    self.dirty.push((wc.strand, wb, wc.g_start - 1));
                }
                self.wc[i_win].g_start = wb;

                let mut wb = wc.g_end;
                for _ in 0..params.win_flank_nbins {
                    if wb + 1 >= params.win_bin_n
                        || index.chr_bin[(wb + 1) >> params.win_bin_chr_nbits] != wc.chr
                    {
                        break;
                    }
                    wb += 1;
                    self.win_bin[wc.strand as usize][wb] = i_win as u16;
                }
                if wb > wc.g_end {
                    self.dirty.push((wc.strand, wc.g_end + 1, wb));
                }
                self.wc[i_win].g_end = wb;
            }
        }

        // Ensure `wa` has `n_w` empty slots and `wa_l_rec` is zeroed.
        if self.wa.len() < n_w {
            self.wa.resize_with(n_w, Vec::new);
        }
        for slot in &mut self.wa[..n_w] {
            slot.clear();
        }
        self.wa_l_rec.resize(n_w, 0);

        // Pass B: assign all seeds (anchors & non-anchors) to windows (`L129–185`).
        for pc in pieces {
            let a_n_rep = pc.n_rep;
            let a_frag = pc.i_frag;
            let a_length = pc.length;
            let a_dir = pc.dir;
            let a_anchor = a_n_rep <= params.win_anchor_multimap_nmax as u64;

            for i_sa in pc.sa_start..=pc.sa_end {
                let raw = index.sa.get(i_sa);
                let mut a_str = (raw >> index.g_strand_bit) as u8;
                let mut a1 = raw & index.g_strand_mask;
                let mut a_r_start = pc.r_start;

                if a_dir == 1 && a_str == 0 {
                    a_str = 1;
                    a_r_start = l_read - (a_length + a_r_start);
                } else if a_dir == 0 && a_str == 1 {
                    a_r_start = l_read - (a_length + a_r_start);
                    a1 = index.n_genome - (a_length as u64 + a1);
                } else if a_dir == 1 && a_str == 1 {
                    a_str = 0;
                    a1 = index.n_genome - (a_length as u64 + a1);
                }

                if a1 >= index.sj_g_start {
                    if let Some((a1_d, len_d, a1_a, len_a, isj)) =
                        sj_align_split(a1, a_length as u64, index)
                    {
                        self.assign_align_to_window(
                            a1_d,
                            len_d as usize,
                            a_str,
                            a_n_rep,
                            a_frag,
                            a_r_start,
                            a_anchor,
                            isj,
                            l_read,
                            params,
                        );
                        self.assign_align_to_window(
                            a1_a,
                            len_a as usize,
                            a_str,
                            a_n_rep,
                            a_frag,
                            a_r_start + len_d as usize,
                            a_anchor,
                            isj,
                            l_read,
                            params,
                        );
                    }
                } else {
                    self.assign_align_to_window(
                        a1, a_length, a_str, a_n_rep, a_frag, a_r_start, a_anchor, NO_SJ, l_read,
                        params,
                    );
                }
            }
        }

        // NOTE on `WlastAnchor` in STAR 2.7.11b:
        // In `ReadAlign.h` L152, `WlastAnchor` is `uint*` (unsigned 64-bit), initialized to
        // `-1` (`u64::MAX`) at `ReadAlign_stitchPieces.cpp` L117. Consequently:
        //   1. `WlastAnchor[iW] < iA` at `ReadAlign_assignAlignToWindow.cpp` L128 is ALWAYS false.
        //   2. `WlastAnchor[iW] < nWA[iW]` at `ReadAlign_stitchPieces.cpp` L277 is ALWAYS false.
        //   3. `WA[iW][...][WA_Anchor]` is NEVER set to `2`.
        // Preserving this exact behavior is required for 100% parity with STAR 2.7.11b.
    }

    /// Exact port of `ReadAlign::createExtendWindowsWithAlign` (`ReadAlign_createExtendWindowsWithAlign.cpp`).
    /// Returns `false` if `alignWindowsPerReadNmax` was reached.
    fn create_extend_window(
        &mut self,
        a1: u64,
        a_str: u8,
        index: &StarIndex,
        params: &StarParams,
    ) -> bool {
        let a_bin = (a1 >> params.win_bin_nbits) as usize;
        if self.win_bin[a_str as usize][a_bin] != WIN_BIN_MAX {
            return true;
        }

        let mut i_bin_left = a_bin;
        let mut i_bin_right = a_bin;
        let mut i_win = usize::MAX;
        let mut i_win_right = usize::MAX;

        // Search left up to `win_anchor_dist_nbins`.
        let mut flag_merge_left = false;
        if a_bin > 0 {
            let min_bin = a_bin.saturating_sub(params.win_anchor_dist_nbins);
            let mut i_bin = a_bin - 1;
            loop {
                if self.win_bin[a_str as usize][i_bin] < WIN_BIN_MAX {
                    flag_merge_left = true;
                    break;
                }
                if i_bin == min_bin {
                    break;
                }
                i_bin -= 1;
            }
            if flag_merge_left {
                flag_merge_left = index.chr_bin[i_bin >> params.win_bin_chr_nbits]
                    == index.chr_bin[a_bin >> params.win_bin_chr_nbits];
            }
            if flag_merge_left {
                i_win = self.win_bin[a_str as usize][i_bin] as usize;
                i_bin_left = self.wc[i_win].g_start;
                self.mark_bin_range(a_str, i_bin + 1, a_bin, i_win as u16);
            }
        }

        // Search right up to `win_anchor_dist_nbins`.
        let mut flag_merge_right = false;
        if a_bin + 1 < params.win_bin_n {
            let max_bin = (a_bin + params.win_anchor_dist_nbins + 1).min(params.win_bin_n);
            let mut i_bin = a_bin + 1;
            while i_bin < max_bin {
                if self.win_bin[a_str as usize][i_bin] < WIN_BIN_MAX {
                    flag_merge_right = true;
                    break;
                }
                i_bin += 1;
            }
            if flag_merge_right {
                flag_merge_right = index.chr_bin[i_bin >> params.win_bin_chr_nbits]
                    == index.chr_bin[a_bin >> params.win_bin_chr_nbits];
            }
            if flag_merge_right {
                while i_bin + 1 < params.win_bin_n
                    && self.win_bin[a_str as usize][i_bin]
                        == self.win_bin[a_str as usize][i_bin + 1]
                {
                    i_bin += 1;
                }
                i_bin_right = i_bin;
                i_win_right = self.win_bin[a_str as usize][i_bin] as usize;
                if !flag_merge_left {
                    i_win = i_win_right;
                }
                self.mark_bin_range(a_str, a_bin, i_bin, i_win as u16);
            }
        }

        if !flag_merge_left && !flag_merge_right {
            let new_win = self.n_w;
            self.mark_bin_range(a_str, a_bin, a_bin, new_win as u16);
            let wc = WindowCoord {
                chr: index.chr_bin[a_bin >> params.win_bin_chr_nbits],
                strand: a_str,
                g_start: a_bin,
                g_end: a_bin,
            };
            if new_win < self.wc.len() {
                self.wc[new_win] = wc;
            } else {
                self.wc.push(wc);
            }
            self.n_w += 1;
            if self.n_w >= params.align_windows_per_read_nmax {
                self.n_w = params.align_windows_per_read_nmax - 1;
                return false;
            }
        } else {
            self.wc[i_win].g_start = i_bin_left;
            self.wc[i_win].g_end = i_bin_right;
            if flag_merge_left && flag_merge_right {
                // Kill right window (merged into left).
                self.wc[i_win_right].g_start = 1;
                self.wc[i_win_right].g_end = 0;
            }
        }
        true
    }

    /// Exact port of `ReadAlign::assignAlignToWindow` (`ReadAlign_assignAlignToWindow.cpp` L6–130).
    #[allow(clippy::too_many_arguments)]
    fn assign_align_to_window(
        &mut self,
        a1: u64,
        a_length: usize,
        a_str: u8,
        a_n_rep: u64,
        a_frag: u8,
        a_r_start: usize,
        a_anchor: bool,
        sj_a: u64,
        l_read: usize,
        params: &StarParams,
    ) {
        let i_w_raw = self.win_bin[a_str as usize][(a1 >> params.win_bin_nbits) as usize];
        if i_w_raw == WIN_BIN_MAX {
            return;
        }
        let i_w = i_w_raw as usize;
        if i_w >= self.wa_l_rec.len() {
            return;
        }
        if !a_anchor && a_length < self.wa_l_rec[i_w] {
            return;
        }

        // Check for collinear overlapping alignment in this window (`L14–66`).
        let wa = &mut self.wa[i_w];
        let mut overlap_idx = None;
        for (i_a, existing) in wa.iter().enumerate() {
            if a_frag == existing.i_frag
                && existing.sj_a == sj_a
                && a1 + existing.r_start as u64 == existing.g_start + a_r_start as u64
                && ((a_r_start >= existing.r_start
                    && a_r_start < existing.r_start + existing.length)
                    || (a_r_start + a_length >= existing.r_start
                        && a_r_start + a_length < existing.r_start + existing.length))
            {
                overlap_idx = Some(i_a);
                break;
            }
        }

        if let Some(i_a) = overlap_idx {
            if a_length > wa[i_a].length {
                let mut i_a0 = 0usize;
                while i_a0 < wa.len() {
                    if i_a0 != i_a && a_r_start < wa[i_a0].r_start {
                        break;
                    }
                    i_a0 += 1;
                }
                if i_a0 > i_a {
                    i_a0 -= 1;
                }
                wa.remove(i_a);
                wa.insert(
                    i_a0,
                    WindowAlign {
                        r_start: a_r_start,
                        length: a_length,
                        g_start: a1,
                        n_rep: a_n_rep,
                        anchor: u8::from(a_anchor),
                        i_frag: a_frag,
                        sj_a,
                    },
                );
            }
            return;
        }

        // Capacity eviction when window is full (`L68–99`).
        if wa.len() == params.seed_per_window_nmax {
            let mut min_len = l_read + 1;
            for existing in wa.iter() {
                if existing.anchor != 1 {
                    min_len = min_len.min(existing.length);
                }
            }
            self.wa_l_rec[i_w] = min_len;
            if min_len == l_read + 1 {
                self.too_many_anchors = true;
                self.n_w = 0;
                return;
            }
            if !a_anchor && a_length < min_len {
                return;
            }
            wa.retain(|existing| existing.anchor == 1 || existing.length > min_len);
        }

        if a_anchor || a_length > self.wa_l_rec[i_w] {
            debug_assert!(wa.len() < params.seed_per_window_nmax);
            let mut ins = 0usize;
            while ins < wa.len() && a_r_start >= wa[ins].r_start {
                ins += 1;
            }
            wa.insert(
                ins,
                WindowAlign {
                    r_start: a_r_start,
                    length: a_length,
                    g_start: a1,
                    n_rep: a_n_rep,
                    anchor: u8::from(a_anchor),
                    i_frag: a_frag,
                    sj_a,
                },
            );
        }
    }
}

/// Split an SJDB-region seed into `(a1D, aLengthD, a1A, aLengthA, isj)` if it strictly crosses
/// the splice boundary (`sjAlignSplit.cpp` L3–15).
#[inline]
pub fn sj_align_split(
    a1: u64,
    a_length: u64,
    index: &StarIndex,
) -> Option<(u64, u64, u64, u64, u64)> {
    let sj1 = (a1 - index.sj_g_start) % index.sjdb_length;
    if sj1 < index.sjdb_overhang && sj1 + a_length > index.sjdb_overhang {
        let isj = (a1 - index.sj_g_start) / index.sjdb_length;
        let a_length_d = index.sjdb_overhang - sj1;
        let a_length_a = a_length - a_length_d;
        let a1_d = index.sj_d_start[isj as usize] + sj1;
        let a1_a = index.sj_a_start[isj as usize];
        Some((a1_d, a_length_d, a1_a, a_length_a, isj))
    } else {
        None
    }
}
