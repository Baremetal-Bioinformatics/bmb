//! STAR 2.7.11b splice junction collection, deterministic collapse, donor/acceptor filtering,
//! and `SJ.out.tab` writer (`ReadAlign_outputTranscriptSJ.cpp`, `OutSJ.cpp`, `outputSJ.cpp`).

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::index::StarIndex;
use crate::params::{OutSjFilterReads, SJ_MOTIF_SIZE, StarParams};
use crate::stitch::Transcript;

/// One splice junction record (`Junction` in `OutSJ.h`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SjEntry {
    /// 0-based global genome coordinate of first intron base.
    pub start: u64,
    /// Intron length (`next_exon.g_start - start`).
    pub gap: u32,
    /// `0` = undef, `1` = `+`, `2` = `-`.
    pub strand: u8,
    /// Motif code `0..=6`.
    pub motif: u8,
    /// `0` = unannotated, `1` = annotated in current pass SJDB.
    pub annot: u8,
    pub count_unique: u32,
    pub count_multiple: u32,
    pub overhang_left: u16,
    pub overhang_right: u16,
}

/// Accumulator for splice junctions (one per batch/worker or merged globally).
#[derive(Debug, Default)]
pub struct OutSj {
    pub entries: Vec<SjEntry>,
}

impl OutSj {
    pub fn new() -> Self {
        Self {
            entries: Vec::new(),
        }
    }

    /// Record all splice junctions from a mapped read's alignments
    /// (`ReadAlign_outputAlignments.cpp` L76–87, `ReadAlign_outputTranscriptSJ.cpp` L4–56).
    pub fn record_read(&mut self, alignments: &[Transcript], params: &StarParams) {
        if !params.out_sj_yes {
            return;
        }
        let n_tr = alignments.len();
        if n_tr == 0 {
            return;
        }
        if params.out_sj_filter_reads == OutSjFilterReads::Unique && n_tr != 1 {
            return;
        }

        let sj_read_start_n = self.entries.len();
        for tr in alignments {
            if tr.n_exons == 0 {
                continue;
            }
            for iex in 0..tr.n_exons - 1 {
                let canon = tr.canon_sj[iex];
                if canon < 0 {
                    continue;
                }
                let start = tr.exons[iex].g_start + tr.exons[iex].len as u64;
                let gap = (tr.exons[iex + 1].g_start - start) as u32;
                let overhang = tr.exons[iex].len.min(tr.exons[iex + 1].len) as u16;

                // Per-read dedup (`ReadAlign_outputTranscriptSJ.cpp` L27–40).
                let mut duplicate = false;
                for prev in &mut self.entries[sj_read_start_n..] {
                    if prev.start == start && prev.gap == gap {
                        duplicate = true;
                        if prev.overhang_left < overhang {
                            prev.overhang_left = overhang;
                            prev.overhang_right = overhang;
                        }
                        break;
                    }
                }
                if duplicate {
                    continue;
                }

                let motif = canon as u8;
                let strand = if motif == 0 { 0 } else { (motif + 1) % 2 + 1 };
                let (count_unique, count_multiple) = if n_tr == 1 { (1, 0) } else { (0, 1) };

                self.entries.push(SjEntry {
                    start,
                    gap,
                    strand,
                    motif,
                    annot: tr.sj_annot[iex],
                    count_unique,
                    count_multiple,
                    overhang_left: overhang,
                    overhang_right: overhang,
                });
            }
        }
    }

    /// Sort by `(start, gap)` and collapse identical junctions (`OutSJ.cpp` L36–60).
    pub fn collapse(&mut self) {
        if self.entries.is_empty() {
            return;
        }
        self.entries.sort_unstable_by_key(|e| (e.start, e.gap));
        let mut out_idx = 0usize;
        for i in 1..self.entries.len() {
            let cur = self.entries[i];
            if cur.start == self.entries[out_idx].start && cur.gap == self.entries[out_idx].gap {
                collapse_into(&mut self.entries[out_idx], &cur);
            } else {
                out_idx += 1;
                self.entries[out_idx] = cur;
            }
        }
        self.entries.truncate(out_idx + 1);
    }

    /// Merge another collapsed (or uncollapsed) `OutSj` into `self`.
    pub fn extend_from(&mut self, other: &OutSj) {
        self.entries.extend_from_slice(&other.entries);
    }
}

#[inline]
fn collapse_into(dst: &mut SjEntry, src: &SjEntry) {
    dst.count_unique += src.count_unique;
    dst.count_multiple += src.count_multiple;
    if dst.overhang_left < src.overhang_left {
        dst.overhang_left = src.overhang_left;
    }
    if dst.overhang_right < src.overhang_right {
        dst.overhang_right = src.overhang_right;
    }
    debug_assert_eq!(dst.motif, src.motif, "mismatched SJ motif during collapse");
    debug_assert!(dst.annot >= src.annot || dst.annot == src.annot);
}

/// Apply STAR's two-stage SJ.out.tab filters (`outputSJ.cpp` L59–120) to collapsed `entries`
/// and return the final sorted list of passing junctions.
pub fn filter_sj(mut raw: OutSj, params: &StarParams) -> Vec<SjEntry> {
    raw.collapse();

    // Stage 1: per-junction count, overhang, and intron-length-vs-read-count filter (`L60–65`).
    let mut all_sj: Vec<SjEntry> = Vec::with_capacity(raw.entries.len());
    for e in raw.entries {
        let m_idx = e.motif.div_ceil(2) as usize;
        let total = e.count_unique + e.count_multiple;
        let pass = e.annot > 0
            || ((e.count_unique >= params.out_sj_filter_count_unique_min[m_idx]
                || total >= params.out_sj_filter_count_total_min[m_idx])
                && e.overhang_left as u32 >= params.out_sj_filter_overhang_min[m_idx]
                && e.overhang_right as u32 >= params.out_sj_filter_overhang_min[m_idx]
                && ((total as usize) > params.out_sj_filter_intron_max_vs_read_n.len()
                    || (e.gap as u64)
                        <= params.out_sj_filter_intron_max_vs_read_n[(total - 1) as usize]));
        if pass {
            all_sj.push(e);
        }
    }

    if all_sj.is_empty() {
        return all_sj;
    }

    // Stage 2: donor & acceptor distance-to-nearest-SJ filter (`outputSJ.cpp` L88–120).
    let n = all_sj.len();
    let mut sj_filter = vec![false; n];
    // (acceptor_coord, orig_idx, motif_or_annot_sentinel)
    let mut sj_a: Vec<(u64, usize, u8)> = Vec::with_capacity(n);

    for ii in 0..n {
        let e = &all_sj[ii];
        let x1 = if ii > 0 { all_sj[ii - 1].start } else { 0 };
        let x2 = if ii + 1 < n {
            all_sj[ii + 1].start
        } else {
            u64::MAX
        };
        let min_dist = (e.start - x1).min(x2 - e.start);
        let m_idx = e.motif.div_ceil(2) as usize;
        sj_filter[ii] = min_dist >= params.out_sj_filter_dist_to_other_sj_min[m_idx];
        let acc = e.start + e.gap as u64;
        let m_code = if e.annot == 0 {
            e.motif
        } else {
            (SJ_MOTIF_SIZE + 1) as u8
        };
        sj_a.push((acc, ii, m_code));
    }

    sj_a.sort_by_key(|t| t.0);
    for ii in 0..n {
        let (acc, orig_idx, m_code) = sj_a[ii];
        if m_code == (SJ_MOTIF_SIZE + 1) as u8 {
            sj_filter[orig_idx] = true;
        } else {
            let x1 = if ii > 0 { sj_a[ii - 1].0 } else { 0 };
            let x2 = if ii + 1 < n { sj_a[ii + 1].0 } else { u64::MAX };
            let min_dist = (acc - x1).min(x2 - acc);
            let m_idx = m_code.div_ceil(2) as usize;
            sj_filter[orig_idx] = sj_filter[orig_idx]
                && (min_dist >= params.out_sj_filter_dist_to_other_sj_min[m_idx]);
        }
    }

    let mut out = Vec::with_capacity(n);
    for (i, e) in all_sj.into_iter().enumerate() {
        if sj_filter[i] {
            out.push(e);
        }
    }
    out
}

/// Write `SJ.out.tab` in exact 9-column STAR format (`OutSJ.cpp` L85–90).
pub fn write_sj_out_tab(path: &Path, junctions: &[SjEntry], index: &StarIndex) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    for e in junctions {
        let chr = index.chr_bin[(e.start >> index.g_chr_bin_nbits) as usize] as usize;
        let chr_start = index.chr_start[chr];
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            index.chr_name[chr],
            e.start + 1 - chr_start,
            e.start + e.gap as u64 - chr_start,
            e.strand,
            e.motif,
            e.annot,
            e.count_unique,
            e.count_multiple,
            e.overhang_left,
        )?;
    }
    w.flush()
}
