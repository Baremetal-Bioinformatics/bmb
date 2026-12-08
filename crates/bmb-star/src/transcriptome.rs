//! STAR 2.7.11b transcriptome projection and `std::mt19937` primary-flag RNG (Phase 4).
//!
//! Exact port of:
//! - `Transcriptome.cpp` (loading `transcriptInfo.tab` / `exonInfo.tab` or building directly from `GtfTables`)
//! - `Transcriptome_quantAlign.cpp` (`alignToTranscript`, `Transcriptome::quantAlign`)
//! - `ReadAlign_quantTranscriptome.cpp` (`BanSingleEnd` / `BanIndels` / `ExtendSoftclip`, primary draw)
//! - `serviceFuns.cpp` (`binarySearch1`, `binarySearch1a`)
//! - ISO C++11 `std::mt19937` + GCC libstdc++ `std::generate_canonical<double, 53>`

use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

use crate::gtf::GtfTables;
use crate::index::StarIndex;
use crate::params::StarParams;
use crate::seed::EncodedRead;
use crate::stitch::{Exon, Transcript};

/// Exact ISO C++11 `std::mt19937` engine with GCC libstdc++ `std::uniform_real_distribution<double>(0.0, 1.0)`.
#[derive(Debug, Clone)]
pub struct Mt19937 {
    state: [u32; 624],
    index: usize,
}

impl Mt19937 {
    const N: usize = 624;
    const M: usize = 397;
    const MATRIX_A: u32 = 0x9908_b0df;
    const UPPER_MASK: u32 = 0x8000_0000;
    const LOWER_MASK: u32 = 0x7fff_ffff;

    /// Construct and seed `std::mt19937(seed)` (`[rand.eng.mers]`).
    pub fn new(seed: u32) -> Self {
        let mut state = [0u32; Self::N];
        state[0] = seed;
        for i in 1..Self::N {
            let prev = state[i - 1];
            state[i] = 1_812_433_253u32
                .wrapping_mul(prev ^ (prev >> 30))
                .wrapping_add(i as u32);
        }
        Self {
            state,
            index: Self::N,
        }
    }

    fn twist(&mut self) {
        for i in 0..Self::N {
            let x = (self.state[i] & Self::UPPER_MASK)
                | (self.state[(i + 1) % Self::N] & Self::LOWER_MASK);
            let mut xa = x >> 1;
            if (x & 1) != 0 {
                xa ^= Self::MATRIX_A;
            }
            self.state[i] = self.state[(i + Self::M) % Self::N] ^ xa;
        }
        self.index = 0;
    }

    /// Generate the next 32-bit unsigned integer (`std::mt19937::operator()`).
    #[inline]
    pub fn next_u32(&mut self) -> u32 {
        if self.index >= Self::N {
            self.twist();
        }
        let mut y = self.state[self.index];
        self.index += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^= y >> 18;
        y
    }

    /// Exact GCC libstdc++ `std::uniform_real_distribution<double>(0.0, 1.0)` via
    /// `std::generate_canonical<double, 53, std::mt19937>` (`<bits/random.tcc>`).
    ///
    /// Consumes **two** 32-bit draws `(r0, r1)` per call:
    /// `ret = (double(r0) + double(r1) * 2^32) / 2^64`, clamped to `nextafter(1.0, 0.0)` if `>= 1.0`.
    #[inline]
    pub fn next_uniform_01(&mut self) -> f64 {
        let r0 = self.next_u32() as f64;
        let r1 = self.next_u32() as f64;
        let sum = r0 + r1 * 4_294_967_296.0_f64;
        let ret = sum / 18_446_744_073_709_551_616.0_f64;
        if ret >= 1.0 {
            f64::from_bits(0x3fef_ffff_ffff_ffff)
        } else {
            ret
        }
    }

    /// Advance by the draws for a chunk's mapped reads without tempering unused values.
    pub(crate) fn advance_uniform_draws(&mut self, draws: usize) {
        let mut words = draws * 2;
        while words > Self::N - self.index {
            words -= Self::N - self.index;
            self.twist();
        }
        self.index += words;
    }
}

/// Loaded transcriptome annotation database (`Transcriptome` in `Transcriptome.h` / `Transcriptome.cpp`).
#[derive(Debug, Clone)]
pub struct Transcriptome {
    pub n_tr: usize,
    pub tr_id: Vec<String>,
    pub tr_s: Vec<u64>,
    pub tr_e: Vec<u64>,
    pub tr_e_max: Vec<u64>,
    /// `1` = `+`, `2` = `-`, `0` = `.`.
    pub tr_str: Vec<u8>,
    pub tr_ex_n: Vec<u16>,
    pub tr_ex_i: Vec<u32>,
    pub tr_gene: Vec<u32>,
    pub tr_len: Vec<u32>,
    /// Flat `[rel_start, rel_end]` pairs for every exon (length `2 * n_ex`).
    pub ex_se: Vec<u32>,
    /// Cumulative exonic length of preceding exons in the same transcript (length `n_ex`).
    pub ex_len_cum: Vec<u32>,
}

impl Transcriptome {
    /// Build `Transcriptome` directly from in-memory [`GtfTables`] (zero disk I/O).
    pub fn from_gtf_tables(tables: &GtfTables) -> Self {
        let n_tr = tables.transcripts.len();
        let n_ex = tables.exons.len();

        let mut tr_id = Vec::with_capacity(n_tr);
        let mut tr_s = Vec::with_capacity(n_tr);
        let mut tr_e = Vec::with_capacity(n_tr);
        let mut tr_e_max = Vec::with_capacity(n_tr);
        let mut tr_str = Vec::with_capacity(n_tr);
        let mut tr_ex_n = Vec::with_capacity(n_tr);
        let mut tr_ex_i = Vec::with_capacity(n_tr);
        let mut tr_gene = Vec::with_capacity(n_tr);

        for t in &tables.transcripts {
            tr_id.push(t.id.clone());
            tr_s.push(t.start);
            tr_e.push(t.end);
            tr_e_max.push(t.end_max);
            tr_str.push(t.strand);
            tr_ex_n.push(t.exon_count as u16);
            tr_ex_i.push(t.exon_offset as u32);
            tr_gene.push(t.gene_idx as u32);
        }

        let mut ex_se = Vec::with_capacity(2 * n_ex);
        let mut ex_len_cum = Vec::with_capacity(n_ex);
        for e in &tables.exons {
            ex_se.push(e.rel_start as u32);
            ex_se.push(e.rel_end as u32);
            ex_len_cum.push(e.cum_len as u32);
        }

        let mut tr_len = Vec::with_capacity(n_tr);
        for ii in 0..n_tr {
            let iex1 = tr_ex_i[ii] as usize + tr_ex_n[ii] as usize - 1;
            tr_len.push(ex_len_cum[iex1] + ex_se[2 * iex1 + 1] - ex_se[2 * iex1] + 1);
        }

        Self {
            n_tr,
            tr_id,
            tr_s,
            tr_e,
            tr_e_max,
            tr_str,
            tr_ex_n,
            tr_ex_i,
            tr_gene,
            tr_len,
            ex_se,
            ex_len_cum,
        }
    }

    /// Load `transcriptInfo.tab` and `exonInfo.tab` from `dir` (`Transcriptome.cpp` L34–76).
    /// Used when `--quantMode TranscriptomeSAM` is enabled without `--sjdbGTFfile`.
    pub fn load_from_dir(dir: &Path) -> io::Result<Self> {
        let tr_path = dir.join("transcriptInfo.tab");
        let ex_path = dir.join("exonInfo.tab");

        let mut tr_reader = BufReader::with_capacity(1 << 20, File::open(&tr_path)?);
        let mut line = String::new();
        tr_reader.read_line(&mut line)?;
        let n_tr: usize = line.trim().parse().map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("transcriptInfo.tab nTr: {e}"),
            )
        })?;

        let mut tr_id = Vec::with_capacity(n_tr);
        let mut tr_s = Vec::with_capacity(n_tr);
        let mut tr_e = Vec::with_capacity(n_tr);
        let mut tr_e_max = Vec::with_capacity(n_tr);
        let mut tr_str = Vec::with_capacity(n_tr);
        let mut tr_ex_n = Vec::with_capacity(n_tr);
        let mut tr_ex_i = Vec::with_capacity(n_tr);
        let mut tr_gene = Vec::with_capacity(n_tr);

        for _ in 0..n_tr {
            line.clear();
            if tr_reader.read_line(&mut line)? == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "transcriptInfo.tab truncated",
                ));
            }
            let mut cols = line.split_whitespace();
            let id = cols
                .next()
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing trID"))?;
            let s: u64 = parse_col(&mut cols, "trS")?;
            let e: u64 = parse_col(&mut cols, "trE")?;
            let emax: u64 = parse_col(&mut cols, "trEmax")?;
            let str1: u16 = parse_col(&mut cols, "trStr")?;
            let exn: u16 = parse_col(&mut cols, "trExN")?;
            let exi: u32 = parse_col(&mut cols, "trExI")?;
            let gene: u32 = parse_col(&mut cols, "trGene")?;
            tr_id.push(id.to_string());
            tr_s.push(s);
            tr_e.push(e);
            tr_e_max.push(emax);
            tr_str.push(str1 as u8);
            tr_ex_n.push(exn);
            tr_ex_i.push(exi);
            tr_gene.push(gene);
        }

        let mut ex_reader = BufReader::with_capacity(1 << 20, File::open(&ex_path)?);
        line.clear();
        ex_reader.read_line(&mut line)?;
        let n_ex: usize = line.trim().parse().map_err(|e| {
            io::Error::new(io::ErrorKind::InvalidData, format!("exonInfo.tab nEx: {e}"))
        })?;

        let mut ex_se = Vec::with_capacity(2 * n_ex);
        let mut ex_len_cum = Vec::with_capacity(n_ex);
        for _ in 0..n_ex {
            line.clear();
            if ex_reader.read_line(&mut line)? == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "exonInfo.tab truncated",
                ));
            }
            let mut cols = line.split_whitespace();
            let s: u32 = parse_col(&mut cols, "exS")?;
            let e: u32 = parse_col(&mut cols, "exE")?;
            let c: u32 = parse_col(&mut cols, "exLenCum")?;
            ex_se.push(s);
            ex_se.push(e);
            ex_len_cum.push(c);
        }

        let mut tr_len = Vec::with_capacity(n_tr);
        for ii in 0..n_tr {
            let iex1 = tr_ex_i[ii] as usize + tr_ex_n[ii] as usize - 1;
            tr_len.push(ex_len_cum[iex1] + ex_se[2 * iex1 + 1] - ex_se[2 * iex1] + 1);
        }

        Ok(Self {
            n_tr,
            tr_id,
            tr_s,
            tr_e,
            tr_e_max,
            tr_str,
            tr_ex_n,
            tr_ex_i,
            tr_gene,
            tr_len,
            ex_se,
            ex_len_cum,
        })
    }

    /// Project a single genomic alignment `a_g` onto all compatible transcripts in descending
    /// `tr1` order, appending results to `out` (`Transcriptome_quantAlign.cpp` L91–114).
    pub fn quant_align(&self, a_g: &Transcript, l_read: usize, out: &mut Vec<Transcript>) -> usize {
        if self.n_tr == 0 || a_g.n_exons == 0 {
            return 0;
        }
        let Some(mut tr1) = binary_search_1a(a_g.exons[0].g_start, &self.tr_s) else {
            return 0;
        };
        let a_g_end = a_g.exons[a_g.n_exons - 1].g_start;
        let before = out.len();

        loop {
            if a_g_end <= self.tr_e[tr1] {
                let ex_i = self.tr_ex_i[tr1] as usize;
                let ex_n = self.tr_ex_n[tr1] as usize;
                let mut a_t = Transcript::default();
                if align_to_transcript(
                    a_g,
                    l_read,
                    self.tr_s[tr1],
                    self.tr_str[tr1],
                    &self.ex_se[2 * ex_i..2 * (ex_i + ex_n)],
                    &self.ex_len_cum[ex_i..ex_i + ex_n],
                    ex_n,
                    &mut a_t,
                ) {
                    a_t.chr = tr1 as u32;
                    // Exact match to `Transcriptome_quantAlign.cpp` L107.
                    a_t.strand = if self.tr_str[tr1] == 1 {
                        a_g.strand
                    } else {
                        1 - a_g.strand
                    };
                    out.push(a_t);
                }
            }
            if self.tr_e_max[tr1] < a_g_end || tr1 == 0 {
                break;
            }
            tr1 -= 1;
        }

        out.len() - before
    }
}

/// Project all genomic alignments of one mapped read onto `tr` (`ReadAlign_quantTranscriptome.cpp` L7–66).
///
/// Note: does NOT assign `primary_flag`! The caller assigns `primary_flag` sequentially in input
/// read order using [`assign_transcriptome_primary`] so parallel runs stay 100% deterministic.
pub fn project_read_to_transcriptome(
    tr: &Transcriptome,
    read: &EncodedRead,
    align_g: &[Transcript],
    index: &StarIndex,
    params: &StarParams,
    out: &mut Vec<Transcript>,
) {
    out.clear();
    let allow_indel = params.quant_tr_sam_output.allow_indel();
    let allow_soft_clip = params.quant_tr_sam_output.allow_soft_clip();
    let allow_single_end = params.quant_tr_sam_output.allow_single_end();

    for align1 in align_g {
        if !allow_indel && (align1.n_del > 0 || align1.n_ins > 0) {
            continue;
        }
        if !allow_single_end
            && read.read_n_mates == 2
            && align1.exons[0].i_frag == align1.exons[align1.n_exons - 1].i_frag
        {
            continue;
        }

        if !allow_soft_clip {
            // Exact port of `ReadAlign_quantTranscriptome.cpp` L22–63 (ExtendSoftclip).
            let mut n_mm1 = 0usize;
            let r_seq = if align1.ro_str == 0 {
                &read.read1[0]
            } else {
                &read.read1[2]
            };
            let mut align2 = align1.clone();

            for iab in 0..align2.n_exons {
                let left1 = if iab == 0 {
                    align2.exons[iab].r_start
                } else if align2.canon_sj[iab - 1] == -3 {
                    align2.exons[iab].r_start
                        - read.read_length[align2.exons[iab - 1].i_frag as usize]
                        - 1
                } else {
                    0
                };
                let right1 = if iab == align2.n_exons - 1 {
                    read.l_read - align2.exons[iab].r_start - align2.exons[iab].len
                } else if align2.canon_sj[iab] == -3 {
                    read.read_length[align2.exons[iab].i_frag as usize]
                        - align2.exons[iab].r_start
                        - align2.exons[iab].len
                } else {
                    0
                };

                for b in 1..=left1 {
                    let r1 = r_seq[align2.exons[iab].r_start - b];
                    let g1 = index.g_at(align2.exons[iab].g_start as i64 - b as i64);
                    if r1 != g1 && r1 < 4 && g1 < 4 {
                        n_mm1 += 1;
                    }
                }
                for b in 0..right1 {
                    let r1 = r_seq[align2.exons[iab].r_start + align2.exons[iab].len + b];
                    let g1 = index.g_at(
                        align2.exons[iab].g_start as i64 + align2.exons[iab].len as i64 + b as i64,
                    );
                    if r1 != g1 && r1 < 4 && g1 < 4 {
                        n_mm1 += 1;
                    }
                }
                align2.exons[iab].r_start -= left1;
                align2.exons[iab].g_start = align2.exons[iab].g_start.wrapping_sub(left1 as u64);
                align2.exons[iab].len += left1 + right1;
            }

            let mm_cap = read.out_filter_mismatch_nmax_total.min(
                (params.out_filter_mismatch_nover_lmax * read.l_read.saturating_sub(1) as f64)
                    as usize,
            );
            if align2.n_mm + n_mm1 > mm_cap {
                continue;
            }
            tr.quant_align(&align2, read.l_read, out);
        } else {
            tr.quant_align(align1, read.l_read, out);
        }
    }
}

/// Step `rng` unconditionally for one mapped read (`unmapType < 0`) and set `primary_flag = true`
/// on the selected transcriptome alignment (`ReadAlign_quantTranscriptome.cpp` L68–70).
#[inline]
pub fn assign_transcriptome_primary(rng: &mut Mt19937, align_t: &mut [Transcript]) {
    let u = rng.next_uniform_01();
    if !align_t.is_empty() {
        let idx = ((u * align_t.len() as f64) as usize).min(align_t.len() - 1);
        align_t[idx].primary_flag = true;
    }
}

/// Exact port of `alignToTranscript` (`Transcriptome_quantAlign.cpp` L5–89).
#[allow(clippy::too_many_arguments)]
fn align_to_transcript(
    a_g: &Transcript,
    l_read: usize,
    tr_s1: u64,
    tr_str1: u8,
    ex_se1: &[u32],
    ex_len_cum1: &[u32],
    ex_n1: usize,
    a_t: &mut Transcript,
) -> bool {
    let diff0 = a_g.exons[0].g_start.wrapping_sub(tr_s1);
    if diff0 > u32::MAX as u64 {
        return false;
    }
    let g1 = diff0 as u32;
    let Some(mut ex1) = binary_search_1(g1, ex_se1) else {
        return false;
    };
    if ex1 >= 2 * ex_n1 {
        return false;
    }
    if ex1 % 2 == 1 {
        if ex_se1[ex1] == g1 {
            ex1 -= 1;
        } else {
            return false;
        }
    }
    ex1 /= 2;

    a_t.n_exons = 0;
    a_t.primary_flag = false;

    for iab in 0..a_g.n_exons {
        let ex_g = a_g.exons[iab];
        if ex_g.g_start + ex_g.len as u64 > ex_se1[2 * ex1 + 1] as u64 + tr_s1 + 1 {
            return false;
        }
        if iab == 0 || a_g.canon_sj[iab - 1] < 0 {
            let idx = a_t.n_exons;
            a_t.exons[idx] = Exon {
                r_start: ex_g.r_start,
                g_start: ex_g.g_start - tr_s1 - ex_se1[2 * ex1] as u64 + ex_len_cum1[ex1] as u64,
                len: ex_g.len,
                i_frag: ex_g.i_frag,
                sj_a: 0,
            };
            if idx > 0 {
                a_t.canon_sj[idx - 1] = a_g.canon_sj[iab - 1];
            }
            a_t.n_exons += 1;
        } else {
            // Merge adjacent spliced exons into a single contiguous transcript block.
            a_t.exons[a_t.n_exons - 1].len += ex_g.len;
        }

        if iab == a_g.n_exons - 1 {
            if tr_str1 == 2 {
                let tr_length = (ex_len_cum1[ex_n1 - 1] + ex_se1[2 * ex_n1 - 1]
                    - ex_se1[2 * ex_n1 - 2]
                    + 1) as u64;
                for iex in 0..a_t.n_exons {
                    a_t.exons[iex].r_start = l_read - (a_t.exons[iex].r_start + a_t.exons[iex].len);
                    a_t.exons[iex].g_start =
                        tr_length - (a_t.exons[iex].g_start + a_t.exons[iex].len as u64);
                }
                a_t.exons[..a_t.n_exons].reverse();
                if a_t.n_exons > 1 {
                    a_t.canon_sj[..a_t.n_exons - 1].reverse();
                }
            }
            for iex in 0..a_t.n_exons {
                a_t.sj_annot[iex] = 0;
                a_t.shift_sj[iex] = [0, 0];
                a_t.sj_str[iex] = 0;
            }
            return true;
        }

        match a_g.canon_sj[iab] {
            -3 => {
                // Exact `Transcriptome_quantAlign.cpp` L68–74 quirk:
                // rejects `ex_raw % 2 == 1` even when `ex_se1[ex_raw] == g_next`!
                let next_g = a_g.exons[iab + 1].g_start;
                if next_g < tr_s1 || (next_g - tr_s1) > u32::MAX as u64 {
                    return false;
                }
                let g_next = (next_g - tr_s1) as u32;
                let Some(ex_raw) = binary_search_1(g_next, ex_se1) else {
                    return false;
                };
                if ex_raw % 2 == 1 {
                    return false;
                }
                ex1 = ex_raw / 2;
            }
            -2 | -1 => {}
            _ => {
                if ex1 + 1 < ex_n1
                    && ex_g.g_start + ex_g.len as u64 == ex_se1[2 * ex1 + 1] as u64 + tr_s1 + 1
                    && a_g.exons[iab + 1].g_start == ex_se1[2 * (ex1 + 1)] as u64 + tr_s1
                {
                    ex1 += 1;
                } else {
                    return false;
                }
            }
        }
    }
    false
}

/// Exact port of `binarySearch1<uint32>` (`serviceFuns.cpp` L192–209).
/// Returns rightmost index `i` with `slice[i] <= x`, or `None` if `x < slice[0] || x > slice[n-1]`.
#[inline]
fn binary_search_1(x: u32, slice: &[u32]) -> Option<usize> {
    let n = slice.len();
    if n == 0 || x > slice[n - 1] || x < slice[0] {
        return None;
    }
    let mut i1 = 0usize;
    let mut i2 = n - 1;
    while i2 > i1 + 1 {
        let i3 = (i1 + i2) / 2;
        if slice[i3] > x {
            i2 = i3;
        } else {
            i1 = i3;
        }
    }
    while i1 < n - 1 && x == slice[i1 + 1] {
        i1 += 1;
    }
    Some(i1)
}

/// Exact port of `binarySearch1a<uint>` (`serviceFuns.cpp` L239–263).
/// Returns rightmost index `i` with `slice[i] <= x`, or `None` if `x < slice[0]`.
#[inline]
fn binary_search_1a(x: u64, slice: &[u64]) -> Option<usize> {
    let n = slice.len();
    if n == 0 || x < slice[0] {
        return None;
    }
    if x > slice[n - 1] {
        return Some(n - 1);
    }
    let mut i1 = 0usize;
    let mut i2 = n - 1;
    while i2 > i1 + 1 {
        let i3 = (i1 + i2) / 2;
        if slice[i3] > x {
            i2 = i3;
        } else {
            i1 = i3;
        }
    }
    while i1 < n - 1 && x == slice[i1 + 1] {
        i1 += 1;
    }
    Some(i1)
}

fn parse_col<T: std::str::FromStr>(
    cols: &mut std::str::SplitWhitespace<'_>,
    name: &str,
) -> io::Result<T>
where
    T::Err: std::fmt::Display,
{
    cols.next()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, format!("missing {name}")))?
        .parse()
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("invalid {name}: {e}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mt19937_iso_cpp11_check_value() {
        // ISO C++11 [rand.predef] requires 10,000th invocation of std::mt19937(5489) == 4123659995.
        let mut rng = Mt19937::new(5489);
        let mut v = 0u32;
        for _ in 0..10_000 {
            v = rng.next_u32();
        }
        assert_eq!(v, 4_123_659_995);
    }

    #[test]
    fn mt19937_chunk_advance_matches_sequential_draws() {
        let mut rng = Mt19937::new(5489);
        for count in [0, 1, 310, 1, 1, 312, 1000] {
            let mut next_chunk = rng.clone();
            next_chunk.advance_uniform_draws(count);
            for _ in 0..count {
                rng.next_uniform_01();
            }
            assert_eq!(
                next_chunk.next_uniform_01().to_bits(),
                rng.next_uniform_01().to_bits(),
            );
        }
    }

    #[test]
    fn mt19937_seed_0_matches_libstdcxx_uniform_real() {
        // Known first 4 u32 draws of std::mt19937(0):
        //   r0 = 2357136044, r1 = 2546248239, r2 = 3071714933, r3 = 3626093760
        let mut rng_raw = Mt19937::new(0);
        let r0 = rng_raw.next_u32();
        let r1 = rng_raw.next_u32();
        let r2 = rng_raw.next_u32();
        let r3 = rng_raw.next_u32();
        assert_eq!(r0, 2_357_136_044);
        assert_eq!(r1, 2_546_248_239);
        assert_eq!(r2, 3_071_714_933);
        assert_eq!(r3, 3_626_093_760);

        let mut rng = Mt19937::new(0);
        let u0 = rng.next_uniform_01();
        let u1 = rng.next_uniform_01();
        let expected_u0 =
            (r0 as f64 + (r1 as f64) * 4_294_967_296.0) / 18_446_744_073_709_551_616.0;
        let expected_u1 =
            (r2 as f64 + (r3 as f64) * 4_294_967_296.0) / 18_446_744_073_709_551_616.0;
        assert_eq!(u0.to_bits(), expected_u0.to_bits());
        assert_eq!(u1.to_bits(), expected_u1.to_bits());
        assert!((0.0..1.0).contains(&u0));
        assert!((0.0..1.0).contains(&u1));
    }

    #[test]
    fn binary_search_helpers_match_star_semantics() {
        let a = [10u32, 20, 20, 30, 50];
        assert_eq!(binary_search_1(9, &a), None);
        assert_eq!(binary_search_1(51, &a), None);
        assert_eq!(binary_search_1(10, &a), Some(0));
        assert_eq!(binary_search_1(20, &a), Some(2)); // rightmost equal
        assert_eq!(binary_search_1(25, &a), Some(2));
        assert_eq!(binary_search_1(50, &a), Some(4));

        let b = [10u64, 20, 20, 30, 50];
        assert_eq!(binary_search_1a(9, &b), None);
        assert_eq!(binary_search_1a(10, &b), Some(0));
        assert_eq!(binary_search_1a(20, &b), Some(2));
        assert_eq!(binary_search_1a(999, &b), Some(4));
    }
}
