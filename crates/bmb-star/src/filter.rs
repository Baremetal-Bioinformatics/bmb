//! STAR 2.7.11b multimapper selection, final read filter, primary flag assignment, and MAPQ.
//!
//! Matches `ReadAlign_multMapSelect.cpp`, `ReadAlign_mappedFilter.cpp`,
//! and `ReadAlign_alignBAM.cpp` L276–283.

use crate::index::StarIndex;
use crate::params::{MAX_N_MULTMAP, OutSamPrimaryFlag, StarParams};
use crate::seed::EncodedRead;
use crate::stitch::{StitchResult, Transcript};

/// Read mapping outcome matching STAR's `unmapType` (`ReadAlign_mappedFilter.cpp`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MapOutcome {
    /// Mapped (`unmapType < 0`).
    Mapped,
    /// `unmapType = 0` (`unmappedOther`: `nW == 0`).
    UnmappedOther,
    /// `unmapType = 1` (`unmappedShort`: score or match count below threshold).
    UnmappedShort,
    /// `unmapType = 2` (`unmappedMismatch`: mismatches above threshold).
    UnmappedMismatch,
    /// `unmapType = 3` (`unmappedMulti`: `nTr > outFilterMultimapNmax`).
    UnmappedMulti,
}

/// Selected multimapper alignments and final mapping classification for one read.
#[derive(Debug, Default)]
pub struct AlignResult {
    /// Selected alignments within `outFilterMultimapScoreRange` of `maxScore` (`trMult[0..nTr]`).
    pub alignments: Vec<Transcript>,
    /// Total count `nTr` (may exceed `outFilterMultimapNmax` when `UnmappedMulti`).
    pub n_tr: usize,
    /// Final mapping status.
    pub outcome: Option<MapOutcome>,
}

impl AlignResult {
    pub fn clear(&mut self) {
        self.alignments.clear();
        self.n_tr = 0;
        self.outcome = None;
    }
}

/// Exact port of `ReadAlign::multMapSelect` + `ReadAlign::mappedFilter`.
/// Assumes `outMultimapperOrder = Old_2.4` (default; no RNG, no shuffling).
pub fn select_and_filter(
    stitch: &StitchResult,
    read: &EncodedRead,
    index: &StarIndex,
    params: &StarParams,
    out: &mut AlignResult,
) -> MapOutcome {
    out.clear();

    let n_w = stitch.window_transcripts.len();
    if n_w == 0 {
        out.outcome = Some(MapOutcome::UnmappedOther);
        return MapOutcome::UnmappedOther;
    }

    let best_win_idx = stitch.best_win_idx.expect("best_win_idx set when n_w > 0");
    let tr_best = stitch.best().unwrap();
    let max_score = tr_best.max_score;
    let mut best_in_mult: Option<usize> = None;

    for (i_w, w_tr) in stitch.window_transcripts.iter().enumerate() {
        let w_chr = w_tr[0].chr;
        let w_str = w_tr[0].strand;
        let w_ro_str = w_tr[0].ro_str;
        for (i_tr, tr) in w_tr.iter().enumerate() {
            if tr.max_score.wrapping_add(params.out_filter_multimap_score_range) >= max_score {
                assert!(
                    out.n_tr < MAX_N_MULTMAP,
                    "number of alignments exceeds MAX_N_MULTMAP ({MAX_N_MULTMAP})"
                );
                if i_w == best_win_idx && i_tr == 0 {
                    best_in_mult = Some(out.n_tr);
                }
                let mut t = tr.clone();
                t.chr = w_chr;
                t.strand = w_str;
                t.ro_str = w_ro_str;
                t.primary_flag = false;
                out.alignments.push(t);
                out.n_tr += 1;
            }
        }
    }

    // `mappedFilter()` (`ReadAlign_mappedFilter.cpp` L3–21) in strict priority order.
    let l_read_m1 = read.l_read.saturating_sub(1);
    let outcome = if tr_best.max_score < params.out_filter_score_min
        || tr_best.max_score < (params.out_filter_score_min_over_lread * l_read_m1 as f64) as i32
        || tr_best.n_match < params.out_filter_match_nmin
        || tr_best.n_match < (params.out_filter_match_nmin_over_lread * l_read_m1 as f64) as usize
    {
        MapOutcome::UnmappedShort
    } else if tr_best.n_mm > read.out_filter_mismatch_nmax_total
        || (tr_best.n_mm as f64) / (tr_best.r_length as f64) > params.out_filter_mismatch_nover_lmax
    {
        MapOutcome::UnmappedMismatch
    } else if out.n_tr > params.out_filter_multimap_nmax {
        MapOutcome::UnmappedMulti
    } else {
        MapOutcome::Mapped
    };

    out.outcome = Some(outcome);
    if outcome != MapOutcome::Mapped || out.n_tr == 0 {
        return outcome;
    }

    // Populate `ro_start` and `c_start` (`ReadAlign_multMapSelect.cpp` L51–54).
    for tr in &mut out.alignments {
        tr.ro_start = if tr.ro_str == 0 {
            tr.r_start
        } else {
            read.l_read - tr.r_start - tr.r_length
        };
        tr.c_start = tr.g_start - index.chr_start[tr.chr as usize];
    }

    // Primary flag selection (`ReadAlign_multMapSelect.cpp` L58–92).
    if out.n_tr == 1 {
        out.alignments[0].primary_flag = true;
    } else {
        if params.out_sam_mult_nmax != usize::MAX {
            let mut nbest = 0usize;
            for itr in 0..out.n_tr {
                if out.alignments[itr].max_score == max_score {
                    out.alignments.swap(itr, nbest);
                    nbest += 1;
                }
            }
        }
        match params.out_sam_primary_flag {
            OutSamPrimaryFlag::AllBestScore => {
                for tr in &mut out.alignments {
                    if tr.max_score == max_score {
                        tr.primary_flag = true;
                    }
                }
            }
            OutSamPrimaryFlag::OneBestScore => {
                if params.out_sam_mult_nmax != usize::MAX {
                    out.alignments[0].primary_flag = true;
                } else {
                    let idx = best_in_mult.expect("trBest must be in trMult");
                    out.alignments[idx].primary_flag = true;
                }
            }
        }
    }

    outcome
}

/// STAR MAPQ mapping (`ReadAlign_alignBAM.cpp` L276–283).
#[inline]
pub fn mapq_from_ntr(n_tr_out: usize, mapq_unique: u8) -> u8 {
    if n_tr_out >= 5 {
        0
    } else if n_tr_out >= 3 {
        1
    } else if n_tr_out == 2 {
        3
    } else {
        mapq_unique
    }
}
