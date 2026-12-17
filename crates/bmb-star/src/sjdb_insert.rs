//! STAR 2.7.11b on-the-fly splice junction database insertion (Phase 3).
//!
//! Exact port of:
//! - `sjdbInsertJunctions.cpp`
//! - `sjdbLoadFromStream.cpp` / `sjdbLoadFromFiles.cpp`
//! - `sjdbPrepare.cpp`
//! - `sjdbBuildIndex.cpp`
//! - `funCompareUintAndSuffixes.cpp`
//! - `SuffixArrayFuns.cpp` (`compareRefEnds`, `compareSeqToGenome1`, `suffixArraySearch1`, `funCalcSAi`)
//!
//! Supports both startup GTF/file junction insertion (Pass 1, priorities 30/20/10) and
//! two-pass Pass-1 `SJ.out.tab` insertion (Pass 2, priority 0) using STAR's tail-aligned
//! in-place `SApass2` merge inside a single `HostBuf`.

use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;
use std::time::{Duration, Instant};

use bmb_mem::HostBuf;
use rayon::prelude::*;

use crate::gtf::GtfTables;
use crate::index::StarIndex;
use crate::packed_array::{PackedArray, PackedRun};
use crate::params::{GENOME_GUARD_LEN, GENOME_SPACING_CHAR, StarParams};
use crate::sj::SjEntry;

/// Accumulated raw 1-based splice junction loci with STAR priority levels (`SjdbClass`).
#[derive(Debug, Clone, Default)]
pub struct SjdbLoci {
    pub chr: Vec<String>,
    /// 1-based intron start.
    pub start: Vec<u64>,
    /// 1-based intron end (inclusive).
    pub end: Vec<u64>,
    /// `b'+'`, `b'-'`, or `b'.'`.
    pub strand: Vec<u8>,
    /// Priority: 30 = prebuilt index, 20 = `--sjdbGTFfile`, 10 = `--sjdbFileChrStartEnd`, 0 = Pass-1 `SJ.out.tab`.
    pub priority: Vec<u8>,
}

impl SjdbLoci {
    pub fn len(&self) -> usize {
        self.chr.len()
    }

    pub fn is_empty(&self) -> bool {
        self.chr.is_empty()
    }

    /// Load junctions from a 4+-column tab/whitespace stream (`sjdbLoadFromStream.cpp`).
    /// Columns: `chr start_1based end_1based strand` (`'1'/'+' -> '+'`, `'2'/'-' -> '-'`, else `'.'`).
    pub fn load_from_tab_file(&mut self, path: &Path, priority: u8) -> io::Result<usize> {
        let f = File::open(path)?;
        let reader = BufReader::new(f);
        let before = self.len();
        for line in reader.lines() {
            let line = line?;
            let mut parts = line.split_whitespace();
            let Some(chr) = parts.next() else {
                continue;
            };
            if chr.is_empty() {
                continue;
            }
            let Some(s_tok) = parts.next() else {
                continue;
            };
            let Some(e_tok) = parts.next() else {
                continue;
            };
            let u1: u64 = s_tok.parse().map_err(|e| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("{}: invalid start {s_tok:?}: {e}", path.display()),
                )
            })?;
            let u2: u64 = e_tok.parse().map_err(|e| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("{}: invalid end {e_tok:?}: {e}", path.display()),
                )
            })?;
            let str_byte = parts
                .next()
                .and_then(|t| t.as_bytes().first().copied())
                .unwrap_or(b'.');
            let strand = match str_byte {
                b'1' | b'+' => b'+',
                b'2' | b'-' => b'-',
                _ => b'.',
            };
            self.chr.push(chr.to_string());
            self.start.push(u1);
            self.end.push(u2);
            self.strand.push(strand);
            self.priority.push(priority);
        }
        Ok(self.len() - before)
    }

    /// Load prebuilt genome junctions with priority 30 (`sjdbInsertJunctions.cpp` L15–22).
    ///
    /// Reads `<genomeDir>/sjdbList.out.tab` when present; otherwise reconstructs the exact
    /// same 1-based unshifted coordinates from `index.sjdb_*` (`sjdbPrepare.cpp` L216–219).
    pub fn load_from_index(&mut self, index: &StarIndex) -> io::Result<usize> {
        if index.sjdb_n == 0 || !self.is_empty() {
            return Ok(0);
        }
        let list_path = index.genome_dir.join("sjdbList.out.tab");
        if list_path.exists() {
            return self.load_from_tab_file(&list_path, 30);
        }
        const STRAND_BYTES: [u8; 3] = *b".+-";
        for ii in 0..index.sjdb_n {
            let chr_idx =
                index.chr_bin[(index.sjdb_start[ii] >> index.g_chr_bin_nbits) as usize] as usize;
            let shift = if index.sjdb_motif[ii] > 0 {
                0u64
            } else {
                index.sjdb_shift_left[ii] as u64
            };
            let s1 = index.sjdb_start[ii] - index.chr_start[chr_idx] + 1 + shift;
            let e1 = index.sjdb_end[ii] - index.chr_start[chr_idx] + 1 + shift;
            let st = STRAND_BYTES[index.sjdb_strand[ii].min(2) as usize];
            self.chr.push(index.chr_name[chr_idx].clone());
            self.start.push(s1);
            self.end.push(e1);
            self.strand.push(st);
            self.priority.push(30);
        }
        Ok(index.sjdb_n)
    }

    /// Append junctions parsed from `--sjdbGTFfile` with priority 20 (`GTF_transcriptGeneSJ.cpp` L173).
    pub fn extend_from_gtf(&mut self, tables: &GtfTables) -> usize {
        for j in &tables.junctions {
            self.chr.push(j.chr.clone());
            self.start.push(j.start_1based);
            self.end.push(j.end_1based);
            self.strand.push(j.strand as u8);
            self.priority.push(20);
        }
        tables.junctions.len()
    }

    /// Append filtered Pass-1 `SJ.out.tab` junctions with priority 0 (`sjdbInsertJunctions.cpp` L33–34).
    pub fn extend_from_sj_entries(&mut self, entries: &[SjEntry], index: &StarIndex) -> usize {
        for e in entries {
            let chr_idx = index.chr_bin[(e.start >> index.g_chr_bin_nbits) as usize] as usize;
            let chr_start = index.chr_start[chr_idx];
            let s1 = e.start + 1 - chr_start;
            let e1 = e.start + e.gap as u64 - chr_start;
            let strand = match e.strand {
                1 => b'+',
                2 => b'-',
                _ => b'.',
            };
            self.chr.push(index.chr_name[chr_idx].clone());
            self.start.push(s1);
            self.end.push(e1);
            self.strand.push(strand);
            self.priority.push(0);
        }
        entries.len()
    }
}

/// Summary of an on-the-fly SJDB insertion step.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SjdbInsertReport {
    pub total_junctions: usize,
    pub new_junctions: usize,
    pub old_junctions: usize,
    pub new_sa_entries: u64,
    pub prepare: Duration,
    pub search: Duration,
    pub merge: Duration,
    pub sa_index: Duration,
}

/// Output of `sjdb_prepare`, ready for `sjdb_build_index`.
struct PreparedSjdb {
    sjdb_n: usize,
    sjdb_overhang: u64,
    sjdb_length: u64,
    sj_d_start: Vec<u64>,
    sj_a_start: Vec<u64>,
    sjdb_start: Vec<u64>,
    sjdb_end: Vec<u64>,
    sjdb_motif: Vec<u8>,
    sjdb_shift_left: Vec<u8>,
    sjdb_shift_right: Vec<u8>,
    sjdb_strand: Vec<u8>,
    /// Forward junction sequences (`sjdb_n * sjdb_length` bytes), with `2 * n_gsj + 1` capacity.
    gsj: HostBuf,
}

/// Perform startup (Pass-1) SJDB insertion (`STAR.cpp` L147–150, `sjdbInsertJunctions.cpp` L15–44):
/// loads index junctions (priority 30), `--sjdbFileChrStartEnd` files (priority 10), and
/// `--sjdbGTFfile` junctions (priority 20), then rebuilds `Genome`, `SA`, and `SAindex`.
pub fn sjdb_insert_startup(
    index: &mut StarIndex,
    params: &mut StarParams,
    sjdb_loci: &mut SjdbLoci,
    gtf_tables: Option<&GtfTables>,
    out_dir: Option<&Path>,
) -> io::Result<SjdbInsertReport> {
    sjdb_loci.load_from_index(index)?;
    for path in &params.sjdb_file_chr_start_end {
        sjdb_loci.load_from_tab_file(path, 10)?;
    }
    if let Some(tables) = gtf_tables {
        sjdb_loci.extend_from_gtf(tables);
    }
    sjdb_insert_loci(index, params, sjdb_loci, false, out_dir)
}

/// Perform Pass-2 SJDB insertion (`twoPassRunPass1.cpp` L89–92, `sjdbInsertJunctions.cpp` L15–36):
/// loads index junctions (priority 30) if not already loaded, appends filtered Pass-1 junctions
/// (priority 0), and updates `Genome`, `SA`, and `SAindex` in place.
pub fn sjdb_insert_pass2(
    index: &mut StarIndex,
    params: &mut StarParams,
    sjdb_loci: &mut SjdbLoci,
    pass1_junctions: &[SjEntry],
    out_dir: Option<&Path>,
) -> io::Result<SjdbInsertReport> {
    sjdb_loci.load_from_index(index)?;
    sjdb_loci.extend_from_sj_entries(pass1_junctions, index);
    sjdb_insert_loci(index, params, sjdb_loci, true, out_dir)
}

/// Core `sjdbInsertJunctions` driver (`sjdbPrepare` + `sjdbBuildIndex` + `winBinN` update).
pub fn sjdb_insert_loci(
    index: &mut StarIndex,
    params: &mut StarParams,
    sjdb_loci: &SjdbLoci,
    is_pass2: bool,
    out_dir: Option<&Path>,
) -> io::Result<SjdbInsertReport> {
    if sjdb_loci.is_empty() {
        return Ok(SjdbInsertReport {
            total_junctions: index.sjdb_n,
            new_junctions: 0,
            old_junctions: index.sjdb_n,
            new_sa_entries: 0,
            ..SjdbInsertReport::default()
        });
    }

    let start = Instant::now();
    let prepared = sjdb_prepare(sjdb_loci, index, params, out_dir)?;
    let prepare = start.elapsed();
    if prepared.sjdb_n > params.limit_sjdb_insert_nsj {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "number of junctions to insert ({}) exceeds limitSjdbInsertNsj ({})",
                prepared.sjdb_n, params.limit_sjdb_insert_nsj
            ),
        ));
    }
    let mut report = sjdb_build_index(index, prepared, params, is_pass2)?;
    report.prepare = prepare;
    params.win_bin_n = (index.n_genome / (1u64 << params.win_bin_nbits) + 1) as usize;
    Ok(report)
}

/// Exact port of `sjdbPrepare.cpp` L5–224.
fn sjdb_prepare(
    sjdb_loci: &SjdbLoci,
    index: &StarIndex,
    params: &StarParams,
    out_dir: Option<&Path>,
) -> io::Result<PreparedSjdb> {
    let n_in = sjdb_loci.len();
    let n_genome_real = index.chr_start[index.n_chr_real];
    let sjdb_overhang = if index.sjdb_overhang > 0 {
        index.sjdb_overhang
    } else {
        params.sjdb_overhang
    };
    let sjdb_length = sjdb_overhang * 2 + 1;

    let mut sjdb_s = vec![0u64; n_in];
    let mut sjdb_e = vec![0u64; n_in];
    let mut sjdb_motif = vec![0u8; n_in];
    let mut sjdb_shift_left = vec![0u8; n_in];
    let mut sjdb_shift_right = vec![0u8; n_in];

    let mut chr_old = "";
    let mut i_chr = 0usize;
    for ii in 0..n_in {
        let chr_name = sjdb_loci.chr[ii].as_str();
        if chr_old != chr_name {
            let Some(&idx) = index.chr_name_index.get(chr_name) else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "sjdb chromosome {chr_name:?} not found in genome (junction {}:{}-{})",
                        chr_name, sjdb_loci.start[ii], sjdb_loci.end[ii]
                    ),
                ));
            };
            i_chr = idx;
            chr_old = chr_name;
        }

        let s = sjdb_loci.start[ii] + index.chr_start[i_chr] - 1;
        let e = sjdb_loci.end[ii] + index.chr_start[i_chr] - 1;

        // Dinucleotide intron motif (`sjdbPrepare.cpp` L37–51).
        let b0 = index.g_at(s as i64);
        let b1 = index.g_at(s as i64 + 1);
        let b2 = index.g_at(e as i64 - 1);
        let b3 = index.g_at(e as i64);
        let motif = match (b0, b1, b2, b3) {
            (2, 3, 0, 2) => 1, // GT/AG
            (1, 3, 0, 1) => 2, // CT/AC
            (2, 1, 0, 2) => 3, // GC/AG
            (1, 3, 2, 1) => 4, // CT/GC
            (0, 3, 0, 1) => 5, // AT/AC
            (2, 3, 0, 3) => 6, // GT/AT
            _ => 0,
        };
        sjdb_motif[ii] = motif;

        // Repeat shifts (`sjdbPrepare.cpp` L53–63).
        let mut jj_l = 0u64;
        while jj_l <= s.wrapping_sub(1)
            && jj_l < 255
            && index.g_at(s as i64 - 1 - jj_l as i64) < 4
            && index.g_at(s as i64 - 1 - jj_l as i64) == index.g_at(e as i64 - jj_l as i64)
        {
            jj_l += 1;
        }
        sjdb_shift_left[ii] = jj_l as u8;

        let mut jj_r = 0u64;
        while s + jj_r < n_genome_real
            && jj_r < 255
            && index.g_at(s as i64 + jj_r as i64) < 4
            && index.g_at(s as i64 + jj_r as i64) == index.g_at(e as i64 + 1 + jj_r as i64)
        {
            jj_r += 1;
        }
        sjdb_shift_right[ii] = jj_r as u8;

        sjdb_s[ii] = s - jj_l;
        sjdb_e[ii] = e - jj_l;
    }

    // Dedup Pass 1: sort within strand by left-shifted `(sjdbS + shift1, sjdbE + shift1)` (`L76–123`).
    let mut sjdb_sort: Vec<(u64, u64, usize)> = (0..n_in)
        .map(|ii| {
            let shift1 = match sjdb_loci.strand[ii] {
                b'+' => 0,
                b'-' => n_genome_real,
                _ => 2 * n_genome_real,
            };
            (sjdb_s[ii] + shift1, sjdb_e[ii] + shift1, ii)
        })
        .collect();
    sjdb_sort.sort_by_key(|&(k0, k1, _)| (k0, k1));

    let mut kept_pass1: Vec<usize> = Vec::with_capacity(n_in);
    for &(_, _, isj) in &sjdb_sort {
        if kept_pass1.is_empty() {
            kept_pass1.push(isj);
            continue;
        }
        let isj0 = *kept_pass1.last().unwrap();
        if sjdb_s[isj] != sjdb_s[isj0] || sjdb_e[isj] != sjdb_e[isj0] {
            kept_pass1.push(isj);
        } else if sjdb_loci.priority[isj] < sjdb_loci.priority[isj0] {
            // Keep old junction.
        } else if sjdb_loci.priority[isj] > sjdb_loci.priority[isj0]
            || (sjdb_motif[isj] > 0 && sjdb_motif[isj0] == 0)
            || (((sjdb_motif[isj] > 0) == (sjdb_motif[isj0] > 0))
                && sjdb_shift_left[isj] < sjdb_shift_left[isj0])
        {
            *kept_pass1.last_mut().unwrap() = isj;
        }
    }

    // Dedup Pass 2: restore canonical junctions to unshifted coords and sort across strands (`L126–192`).
    let nsj = kept_pass1.len();
    let mut sort2: Vec<(u64, u64, usize)> = kept_pass1
        .into_iter()
        .map(|isj| {
            let restore = if sjdb_motif[isj] == 0 {
                0
            } else {
                sjdb_shift_left[isj] as u64
            };
            (sjdb_s[isj] + restore, sjdb_e[isj] + restore, isj)
        })
        .collect();
    sort2.sort_by_key(|&(k0, k1, _)| (k0, k1));

    let mut out_start = Vec::with_capacity(nsj);
    let mut out_end = Vec::with_capacity(nsj);
    let mut out_motif = Vec::with_capacity(nsj);
    let mut out_shift_left = Vec::with_capacity(nsj);
    let mut out_shift_right = Vec::with_capacity(nsj);
    let mut out_strand = Vec::with_capacity(nsj);

    for ii in 0..nsj {
        let (k0, k1, isj) = sort2[ii];
        if !out_start.is_empty()
            && *out_start.last().unwrap() == k0
            && *out_end.last().unwrap() == k1
        {
            let isj0 = sort2[ii - 1].2;
            let last_strand = *out_strand.last().unwrap();
            let last_motif = *out_motif.last().unwrap();

            if sjdb_loci.priority[isj] < sjdb_loci.priority[isj0] {
                continue;
            } else if sjdb_loci.priority[isj] > sjdb_loci.priority[isj0] {
                out_start.pop();
                out_end.pop();
                out_motif.pop();
                out_shift_left.pop();
                out_shift_right.pop();
                out_strand.pop();
            } else if last_strand > 0 && sjdb_loci.strand[isj] == b'.' {
                continue;
            } else if last_strand == 0 && sjdb_loci.strand[isj] != b'.' {
                out_start.pop();
                out_end.pop();
                out_motif.pop();
                out_shift_left.pop();
                out_shift_right.pop();
                out_strand.pop();
            } else if last_motif == 0 && sjdb_motif[isj] == 0 {
                *out_strand.last_mut().unwrap() = 0;
                continue;
            } else if (last_motif > 0 && sjdb_motif[isj] == 0)
                || (last_motif % 2 == 2u8.wrapping_sub(last_strand))
            {
                continue;
            } else {
                out_start.pop();
                out_end.pop();
                out_motif.pop();
                out_shift_left.pop();
                out_shift_right.pop();
                out_strand.pop();
            }
        }

        let strand = match sjdb_loci.strand[isj] {
            b'+' => 1u8,
            b'-' => 2u8,
            _ => {
                if sjdb_motif[isj] == 0 {
                    0u8
                } else {
                    2 - (sjdb_motif[isj] % 2)
                }
            }
        };
        out_start.push(k0);
        out_end.push(k1);
        out_motif.push(sjdb_motif[isj]);
        out_shift_left.push(sjdb_shift_left[isj]);
        out_shift_right.push(sjdb_shift_right[isj]);
        out_strand.push(strand);
    }

    let sjdb_n = out_start.len();
    let mut sj_d_start = Vec::with_capacity(sjdb_n);
    let mut sj_a_start = Vec::with_capacity(sjdb_n);
    let n_gsj = sjdb_n * sjdb_length as usize;
    let mut gsj_buf = HostBuf::new(2 * n_gsj + 1)?;
    gsj_buf.set_label("STAR junction sequences");
    let gsj = gsj_buf.as_mut_slice();
    let g_raw = index.genome_raw();
    let ovh = sjdb_overhang as usize;

    let mut info_writer = if let Some(dir) = out_dir {
        fs::create_dir_all(dir)?;
        let mut w = BufWriter::new(File::create(dir.join("sjdbInfo.txt"))?);
        writeln!(w, "{sjdb_n}\t{sjdb_overhang}")?;
        Some(w)
    } else {
        None
    };
    let mut list_writer = if let Some(dir) = out_dir {
        Some(BufWriter::new(File::create(dir.join("sjdbList.out.tab"))?))
    } else {
        None
    };

    const STRAND_CHARS: [char; 3] = ['.', '+', '-'];
    for ii in 0..sjdb_n {
        let shift = if out_motif[ii] == 0 {
            out_shift_left[ii] as i64
        } else {
            0
        };
        let d_signed = out_start[ii] as i64 - sjdb_overhang as i64 + shift;
        let a_signed = out_end[ii] as i64 + 1 + shift;
        sj_d_start.push(d_signed as u64);
        sj_a_start.push(a_signed as u64);

        let dst_off = ii * sjdb_length as usize;
        let d_raw = (GENOME_GUARD_LEN as i64 + d_signed) as usize;
        let a_raw = (GENOME_GUARD_LEN as i64 + a_signed) as usize;
        gsj[dst_off..dst_off + ovh].copy_from_slice(&g_raw[d_raw..d_raw + ovh]);
        gsj[dst_off + ovh..dst_off + 2 * ovh].copy_from_slice(&g_raw[a_raw..a_raw + ovh]);
        gsj[dst_off + 2 * ovh] = GENOME_SPACING_CHAR;

        if let Some(w) = info_writer.as_mut() {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}",
                out_start[ii],
                out_end[ii],
                out_motif[ii],
                out_shift_left[ii],
                out_shift_right[ii],
                out_strand[ii]
            )?;
        }
        if let Some(w) = list_writer.as_mut() {
            let chr1 = index.chr_bin[(out_start[ii] >> index.g_chr_bin_nbits) as usize] as usize;
            let s1 = out_start[ii] - index.chr_start[chr1] + 1 + shift as u64;
            let e1 = out_end[ii] - index.chr_start[chr1] + 1 + shift as u64;
            writeln!(
                w,
                "{}\t{}\t{}\t{}",
                index.chr_name[chr1],
                s1,
                e1,
                STRAND_CHARS[out_strand[ii].min(2) as usize]
            )?;
        }
    }
    if let Some(mut w) = info_writer {
        w.flush()?;
    }
    if let Some(mut w) = list_writer {
        w.flush()?;
    }

    Ok(PreparedSjdb {
        sjdb_n,
        sjdb_overhang,
        sjdb_length,
        sj_d_start,
        sj_a_start,
        sjdb_start: out_start,
        sjdb_end: out_end,
        sjdb_motif: out_motif,
        sjdb_shift_left: out_shift_left,
        sjdb_shift_right: out_shift_right,
        sjdb_strand: out_strand,
        gsj: gsj_buf,
    })
}

/// Exact port of `sjdbBuildIndex.cpp` L16–332.
fn sjdb_build_index(
    index: &mut StarIndex,
    mut prep: PreparedSjdb,
    params: &StarParams,
    is_pass2: bool,
) -> io::Result<SjdbInsertReport> {
    if prep.sjdb_n == 0 {
        return Ok(SjdbInsertReport {
            total_junctions: 0,
            new_junctions: 0,
            old_junctions: 0,
            new_sa_entries: 0,
            ..SjdbInsertReport::default()
        });
    }

    // Fast path: if junction coordinates are completely unchanged (e.g. startup `--sjdbGTFfile`
    // is a subset of the prebuilt index SJDB), update metadata without touching 25 GB `SA`.
    if prep.sjdb_n == index.sjdb_n
        && prep.sjdb_overhang == index.sjdb_overhang
        && prep.sjdb_start == index.sjdb_start
        && prep.sjdb_end == index.sjdb_end
    {
        index.sj_d_start = prep.sj_d_start;
        index.sj_a_start = prep.sj_a_start;
        index.sjdb_motif = prep.sjdb_motif;
        index.sjdb_shift_left = prep.sjdb_shift_left;
        index.sjdb_shift_right = prep.sjdb_shift_right;
        index.sjdb_strand = prep.sjdb_strand;
        return Ok(SjdbInsertReport {
            total_junctions: prep.sjdb_n,
            new_junctions: 0,
            old_junctions: prep.sjdb_n,
            new_sa_entries: 0,
            ..SjdbInsertReport::default()
        });
    }

    let sjdb_n = prep.sjdb_n;
    let sjdb_length = prep.sjdb_length as usize;
    let n_gsj = sjdb_n * sjdb_length;

    let start = Instant::now();

    // Populate reverse-complement half of `Gsj` (`sjdbBuildIndex.cpp` L30–39).
    let gsj = prep.gsj.as_mut_slice();
    for ii in 1..=sjdb_n {
        gsj[ii * sjdb_length - 1] = GENOME_SPACING_CHAR;
    }
    gsj[2 * n_gsj] = GENOME_SPACING_CHAR;
    for ii in 0..n_gsj {
        let b = gsj[ii];
        gsj[2 * n_gsj - 1 - ii] = if b < 4 { 3 - b } else { b };
    }

    // Map old junction indices to their new positions (`sjdbBuildIndex.cpp` L59–67).
    let mut old_sj_ind = vec![0u32; index.sjdb_n];
    let mut is_old = vec![false; sjdb_n];
    let mut sj_new = 0usize;
    for isj1 in 0..sjdb_n {
        if let Some(old_idx) = index.find_sjdb(prep.sjdb_start[isj1], prep.sjdb_end[isj1]) {
            old_sj_ind[old_idx] = isj1 as u32;
            is_old[isj1] = true;
        } else {
            sj_new += 1;
        }
    }

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(params.run_thread_n.max(1))
        .build()
        .map_err(io::Error::other)?;

    // Parallel `suffixArraySearch1` for every novel junction suffix on both strands (`L51–99`).
    let gsj_ref = prep.gsj.as_slice();
    let novel_offsets: Vec<_> = (0..2 * sjdb_n)
        .filter(|&isj| !is_old[isj.min(2 * sjdb_n - 1 - isj)])
        .map(|isj| isj * sjdb_length)
        .collect();
    let mut insertion_buf = suffix_insertion_buffer(novel_offsets.len(), sjdb_length)?;
    let (slots, _) = insertion_buf.as_u64s_mut().as_chunks_mut::<2>();
    let counts: Vec<_> = pool.install(|| {
        slots.par_chunks_mut(sjdb_length)
            .zip(&novel_offsets)
            .map(|(local, &seq_off)| {
                let seq = &gsj_ref[seq_off..];
                let mut count = 0;
                for istart in 0..sjdb_length {
                    if seq[istart] <= 3 {
                        let ins_pos = suffix_array_search_1(
                            index,
                            seq,
                            istart,
                            10_000,
                            u64::MAX,
                            true,
                            0,
                            index.n_sa - 1,
                            0,
                        );
                        local[count] = [ins_pos, (seq_off + istart) as u64];
                        count += 1;
                    }
                }
                count
            })
            .collect()
    });
    // Compact the A/C/G/T suffixes written into each junction's own slots.
    let mut len = 0;
    for (i, count) in counts.into_iter().enumerate() {
        let start = i * sjdb_length;
        if start != len {
            slots.copy_within(start..start + count, len);
        }
        len += count;
    }
    let ind_array = &mut slots[..len];
    let n_ind = len as u64;

    // Exact deterministic total-order sort (`funCompareUintAndSuffixes.cpp` L6–40).
    pool.install(|| {
        ind_array.par_sort_unstable_by(|a, b| {
            a[0].cmp(&b[0]).then_with(|| {
                let ga = &gsj_ref[a[1] as usize..];
                let gb = &gsj_ref[b[1] as usize..];
                let mut ig = 0usize;
                loop {
                    let ba = ga[ig];
                    let bb = gb[ig];
                    if ba != bb {
                        return ba.cmp(&bb);
                    }
                    if ba == GENOME_SPACING_CHAR {
                        return a[1].cmp(&b[1]);
                    }
                    ig += 1;
                }
            })
        });
    });

    let searched = Instant::now();

    let chr_start_end = index.chr_start[index.n_chr_real];
    let old_n_genome = index.n_genome;
    let old_n_sa = index.n_sa;
    let new_n_genome = chr_start_end + n_gsj as u64;
    let new_n_sa = old_n_sa + n_ind;

    let g_strand_bit_1 = (((new_n_genome as f64).log2().floor() as u8) + 1).max(32);
    if g_strand_bit_1 > index.g_strand_bit {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "cannot insert junctions on the fly: required GstrandBit {g_strand_bit_1} > index GstrandBit {}",
                index.g_strand_bit
            ),
        ));
    }

    let word_len = index.sa.word_length();
    let merge = SaMerge {
        word_len,
        bit_mask: index.sa.bit_rec_mask(),
        old_n_genome,
        new_n_genome,
        chr_start_end,
        n_gsj: n_gsj as u64,
        n_gsj_new: (sj_new * sjdb_length) as u64,
        sjdb_length: sjdb_length as u64,
        strand_bit: 1u64 << index.g_strand_bit,
        old_sj_ind: &old_sj_ind,
        insertions: ind_array,
    };

    // Keep the tail-aligned layout. Snapshot a bounded window of old entries
    // before writing each window to the front, so Rayon workers need no
    // overlapping access to the underlying packed array.
    let needed_headroom = ((n_ind * word_len) / 8) as usize + 32;
    if index.sa.start_offset() >= needed_headroom {
        let old_offset = index.sa.start_offset();
        let new_offset = if is_pass2 {
            0
        } else {
            old_offset - needed_headroom
        };
        pool.install(|| {
            merge.in_place(index.sa.raw_buf_mut(), old_offset, new_offset, new_n_sa);
        });
        index.sa.rebind_in_place(new_offset, new_n_sa);
    } else {
        let mut new_sa = PackedArray::allocate(word_len, new_n_sa)?;
        pool.install(|| merge.to_new(index.sa.as_bytes(), new_sa.as_bytes_mut(), new_n_sa));
        index.sa = new_sa;
    }

    let merged = Instant::now();

    // Update `SAindex` in place (`sjdbBuildIndex.cpp` L213–284).
    pool.install(|| update_sai_in_place(index, gsj_ref, ind_array, new_n_sa, SAI_BLOCK_ENTRIES));

    // Install new SJDB sequence into `Genome` and update index metadata.
    index.install_sjdb_genome(&gsj_ref[..n_gsj])?;
    index.n_sa = new_n_sa;
    index.sjdb_n = sjdb_n;
    index.sjdb_overhang = prep.sjdb_overhang;
    index.sjdb_length = prep.sjdb_length;
    index.sj_d_start = prep.sj_d_start;
    index.sj_a_start = prep.sj_a_start;
    index.sjdb_start = prep.sjdb_start;
    index.sjdb_end = prep.sjdb_end;
    index.sjdb_motif = prep.sjdb_motif;
    index.sjdb_shift_left = prep.sjdb_shift_left;
    index.sjdb_shift_right = prep.sjdb_shift_right;
    index.sjdb_strand = prep.sjdb_strand;
    index.sjdb_changed();

    Ok(SjdbInsertReport {
        total_junctions: sjdb_n,
        new_junctions: sj_new,
        old_junctions: sjdb_n - sj_new,
        new_sa_entries: n_ind,
        prepare: Duration::ZERO,
        search: searched - start,
        merge: merged - searched,
        sa_index: merged.elapsed(),
    })
}

fn suffix_insertion_buffer(novel_strands: usize, junction_length: usize) -> io::Result<HostBuf> {
    let bytes = novel_strands
        .checked_mul(junction_length)
        .and_then(|slots| slots.checked_mul(size_of::<[u64; 2]>()))
        .ok_or_else(|| io::Error::other("junction suffix insertion array is too large"))?;
    let buffer = HostBuf::new(bytes)?;
    buffer.set_label("STAR SJDB suffix insertions");
    Ok(buffer)
}

// A block of eight entries always ends on a byte boundary. Choose blocks
// large enough to amortize partitioning, with multiple blocks per worker.
const SA_BLOCK_ENTRIES: u64 = if cfg!(test) { 4 * 1024 } else { 64 * 1024 };
const SA_WINDOW_ENTRIES: u64 = 512 * SA_BLOCK_ENTRIES;

struct SaMerge<'a> {
    word_len: u64,
    bit_mask: u64,
    old_n_genome: u64,
    new_n_genome: u64,
    chr_start_end: u64,
    n_gsj: u64,
    n_gsj_new: u64,
    sjdb_length: u64,
    strand_bit: u64,
    old_sj_ind: &'a [u32],
    insertions: &'a [[u64; 2]],
}

impl SaMerge<'_> {
    fn in_place(&self, raw: &mut [u8], old_offset: usize, new_offset: usize, n_out: u64) {
        let mut buffer = Vec::new();
        let stride = SA_WINDOW_ENTRIES as usize;
        for start in (0..n_out).step_by(stride) {
            let end = (start + SA_WINDOW_ENTRIES).min(n_out);
            let old_start = start - self.insertions_before(start) as u64;
            let old_end = end - self.insertions_before(end) as u64;
            // Round down to a byte-aligned old entry, then include enough
            // padding for the final eight-byte packed load.
            let old_base = old_start / 8 * 8;
            let src = old_offset + self.byte_at(old_base);
            let src_len = if old_end > old_start {
                PackedArray::byte_len(self.word_len, old_end - old_base)
            } else {
                0
            };
            if buffer.len() < src_len {
                buffer.resize(src_len, 0);
            }
            let snapshot = &mut buffer[..src_len];
            snapshot
                .par_chunks_mut(1 << 20)
                .zip(raw[src..src + src_len].par_chunks(1 << 20))
                .for_each(|(to, from)| to.copy_from_slice(from));
            let dst = new_offset + self.byte_at(start);
            let len = ((end - start) * self.word_len).div_ceil(8) as usize;
            self.write_blocks(snapshot, old_base, &mut raw[dst..dst + len], start, end);
        }
        self.clear_padding(&mut raw[new_offset..], n_out);
    }

    fn to_new(&self, old: &[u8], dst: &mut [u8], n_out: u64) {
        let data_len = (n_out * self.word_len).div_ceil(8) as usize;
        self.write_blocks(old, 0, &mut dst[..data_len], 0, n_out);
        self.clear_padding(dst, n_out);
    }

    fn clear_padding(&self, dst: &mut [u8], n_out: u64) {
        let data_len = (n_out * self.word_len).div_ceil(8) as usize;
        dst[data_len..PackedArray::byte_len(self.word_len, n_out)].fill(0);
    }

    fn byte_at(&self, entry: u64) -> usize {
        (entry * self.word_len / 8) as usize
    }

    fn insertions_before(&self, rank: u64) -> usize {
        // Insertion j lands at its old-array index plus the j prior inserts.
        let mut lo = 0;
        let mut hi = self.insertions.len();
        while lo < hi {
            let mid = lo.midpoint(hi);
            if self.insertion_rank(mid) < rank {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        lo
    }

    fn write_blocks(&self, old: &[u8], old_base: u64, dst: &mut [u8], start: u64, end: u64) {
        dst.par_chunks_mut(self.byte_at(SA_BLOCK_ENTRIES))
            .enumerate()
            .for_each(|(i, dst)| {
                let begin = start + i as u64 * SA_BLOCK_ENTRIES;
                let end = (begin + SA_BLOCK_ENTRIES).min(end);
                self.write_block(old, old_base, dst, begin, end);
            });
    }

    fn write_block(&self, old: &[u8], old_base: u64, dst: &mut [u8], begin: u64, end: u64) {
        let mut inserted = self.insertions_before(begin);
        let mut old_i = begin - inserted as u64 - old_base;
        let mut next_insert = self.insertion_rank(inserted);
        let (words, tail) = dst.as_chunks_mut::<8>();
        let mut words = words.iter_mut();
        let mut word = 0u64;
        let mut used = 0u32;
        for rank in begin..end {
            let val = if rank == next_insert {
                let offset = self.insertions[inserted][1];
                inserted += 1;
                next_insert = self.insertion_rank(inserted);
                if offset < self.n_gsj {
                    offset + self.chr_start_end
                } else {
                    (offset - self.n_gsj) | self.strand_bit
                }
            } else {
                let val = PackedArray::get_at(old, 0, self.word_len, self.bit_mask, old_i);
                old_i += 1;
                self.remap_old_entry(val)
            };
            // Each output word is written once, without loading or masking
            // the neighboring records as set_at would do.
            word |= (val & self.bit_mask) << used;
            let total = used + self.word_len as u32;
            if total >= 64 {
                *words.next().unwrap() = word.to_le_bytes();
                word = (val & self.bit_mask) >> (64 - used);
            }
            used = total % 64;
        }
        // Leftover bits that need eight bytes fill a whole word, not the tail.
        let bytes = word.to_le_bytes();
        match words.next() {
            Some(last) => *last = bytes,
            None => tail.copy_from_slice(&bytes[..tail.len()]),
        }
    }

    #[inline]
    fn insertion_rank(&self, j: usize) -> u64 {
        self.insertions
            .get(j)
            .map_or(u64::MAX, |&[old, _]| old + j as u64)
    }

    #[inline]
    fn remap_old_entry(&self, mut entry: u64) -> u64 {
        if (entry & self.strand_bit) != 0 {
            let mut forward = self.old_n_genome - (entry & !self.strand_bit);
            if forward >= self.chr_start_end {
                forward = self.remap_old_junction(forward);
                entry = (self.new_n_genome - forward) | self.strand_bit;
            } else {
                entry += self.n_gsj_new;
            }
        } else if entry >= self.chr_start_end {
            entry = self.remap_old_junction(entry);
        }
        entry
    }

    #[inline]
    fn remap_old_junction(&self, pos: u64) -> u64 {
        let old = ((pos - self.chr_start_end) / self.sjdb_length) as usize;
        let delta = (self.old_sj_ind[old] as i64 - old as i64) * self.sjdb_length as i64;
        (pos as i64 + delta) as u64
    }
}

/// Entries one task updates at a time in [`SaiUpdate`].
const SAI_BLOCK_ENTRIES: u64 = 128 * 1024;

/// Exact port of `sjdbBuildIndex.cpp` L213–284 (`SAi` shift, insertion of newly-present k-mers,
/// and `SAiMarkNmaskC` flagging).
///
/// STAR scans each level from its first k-mer to its last. After a k-mer that is present in the
/// old genome, that scan depends only on the k-mer itself, so the level is cut at present k-mers
/// and the blocks are updated side by side. Runs on the current Rayon pool.
fn update_sai_in_place(
    index: &mut StarIndex,
    gsj: &[u8],
    ind_array: &[[u64; 2]],
    new_n_sa: u64,
    block_entries: u64,
) {
    let nbases = index.g_sa_index_nbases as usize;
    let blocks_at_once = 4 * rayon::current_num_threads();
    for i_l in 0..nbases {
        let level = index.sa_index_start[i_l]..index.sa_index_start[i_l + 1];
        // Find every cut before the first write, since a cut reads the entry in front of it.
        let mut cuts: Vec<_> = (level.start..level.end)
            .step_by(block_entries as usize)
            .collect::<Vec<_>>()
            .into_par_iter()
            .map(|at| SaiUpdate::new(index, gsj, ind_array, new_n_sa, i_l).cut(at))
            .collect();
        cuts.push((level.end, 0));
        cuts.dedup_by_key(|&mut (at, _)| at);
        let blocks: Vec<_> = cuts.windows(2).map(|w| (w[0].0..w[1].0, w[0].1)).collect();
        for blocks in blocks.chunks(blocks_at_once) {
            let update = SaiUpdate::new(index, gsj, ind_array, new_n_sa, i_l);
            let runs: Vec<_> = blocks
                .par_iter()
                .map(|(entries, i_sj)| update.block(entries.clone(), *i_sj))
                .collect();
            for run in runs {
                index.sa_i.copy_packed(&run);
            }
        }
    }

    // Mark `SAiMarkNmaskC` on preceding present k-mer for new suffixes containing N/spacer (`L262–284`).
    let (sa_i, level_start) = (&index.sa_i, &index.sa_index_start);
    let absent_flag = index.sa_i_mark_absent_mask_c;
    let marked: Vec<u64> = ind_array
        .par_iter()
        .with_min_len(4096)
        .flat_map_iter(|&[_, g_off]| {
            let seq = &gsj[g_off as usize..];
            let n_at = seq.iter().take(nbases).position(|&g| g > 3).unwrap_or(nbases);
            let prefix = seq[..n_at].iter().fold(0, |ind, &g| (ind << 2) + g as i64);
            (n_at..nbases)
                .scan(prefix, |ind1, i_l1| {
                    *ind1 = (*ind1 << 2) + 3;
                    Some(level_start[i_l1] as i64 + *ind1)
                })
                .filter_map(|last| {
                    (0..=last as u64).rev().find(|&ii| sa_i.get(ii) & absent_flag == 0)
                })
        })
        .collect();
    for ii in marked {
        let cur = index.sa_i.get(ii);
        index.sa_i.set(ii, cur | index.sa_i_mark_n_mask_c);
    }
}

/// One level of the `SAi` update, reading the old entries.
struct SaiUpdate<'a> {
    sa_i: &'a PackedArray,
    absent_flag: u64,
    position_mask: u64,
    gsj: &'a [u8],
    insertions: &'a [[u64; 2]],
    new_n_sa: u64,
    i_l: usize,
    level: std::ops::Range<u64>,
}

impl<'a> SaiUpdate<'a> {
    fn new(
        index: &'a StarIndex,
        gsj: &'a [u8],
        insertions: &'a [[u64; 2]],
        new_n_sa: u64,
        i_l: usize,
    ) -> Self {
        Self {
            sa_i: &index.sa_i,
            absent_flag: index.sa_i_mark_absent_mask_c,
            position_mask: index.sa_i_mark_n_mask & index.sa_i_mark_absent_mask,
            gsj,
            insertions,
            new_n_sa,
            i_l,
            level: index.sa_index_start[i_l]..index.sa_index_start[i_l + 1],
        }
    }

    fn kmer(&self, i_sj: usize) -> i64 {
        fun_calc_sai(&self.gsj[self.insertions[i_sj][1] as usize..], self.i_l)
    }

    /// The first entry at or after `at` that follows a present k-mer, and the insertions that
    /// sort before it. Otherwise a level boundary.
    fn cut(&self, at: u64) -> (u64, usize) {
        if at == self.level.start {
            return (at, 0);
        }
        let Some(present) =
            (at - 1..self.level.end).find(|&ii| self.sa_i.get(ii) & self.absent_flag == 0)
        else {
            return (self.level.end, 0);
        };
        let rank = self.sa_i.get(present) & self.position_mask;
        let before = self.insertions.partition_point(|&[r, _]| r < rank);
        (present + 1, self.insertions_before(present, before))
    }

    /// Insertions that sort before the present k-mer at `ii`, starting from `i_sj` of them.
    fn insertions_before(&self, ii: u64, mut i_sj: usize) -> usize {
        let rank = self.sa_i.get(ii) & self.position_mask;
        let target = (ii - self.level.start) as i64;
        let ind = self.insertions;
        while i_sj < ind.len() && ind[i_sj][0] < rank {
            i_sj += 1;
        }
        while i_sj < ind.len() && ind[i_sj][0] == rank && self.kmer(i_sj) < target {
            i_sj += 1;
        }
        i_sj
    }

    /// New values of the entries between two cuts, with `i_sj` insertions before them.
    fn block(&self, entries: std::ops::Range<u64>, mut i_sj: usize) -> PackedRun {
        let ind = self.insertions;
        let mut out = self.sa_i.packed_run(entries.start, entries.end - entries.start);
        // Absent k-mers waiting for the next present one, whose position they carry.
        let mut absent = 0;
        for ii in entries {
            let i_sa1 = self.sa_i.get(ii);
            let i_sa2 = i_sa1 & self.position_mask;
            if i_sj < ind.len() && (i_sa1 & self.absent_flag) != 0 {
                let target = (ii - self.level.start) as i64;
                let mut next = i_sj;
                // STAR compares `rank - 1 < iSA2` unsigned, so the scan never steps past rank 0.
                while next < ind.len()
                    && ind[next][0].wrapping_sub(1) < i_sa2
                    && self.kmer(next) < target
                {
                    next += 1;
                }
                if next < ind.len() && ind[next][0] <= i_sa2 && self.kmer(next) == target {
                    let new_pos = ind[next][0] + next as u64;
                    out.push(new_pos | self.absent_flag, absent);
                    out.push(new_pos, 1);
                    absent = 0;
                    i_sj = next + 1;
                } else {
                    absent += 1;
                }
            } else {
                i_sj = self.insertions_before(ii, i_sj);
                out.push((i_sa2 + i_sj as u64) | self.absent_flag, absent);
                out.push(i_sa1 + i_sj as u64, 1);
                absent = 0;
            }
        }
        // Only the end of a level can leave absent k-mers with no present one after them.
        out.push(self.new_n_sa | self.absent_flag, absent);
        out.finish()
    }
}

/// Exact port of `funCalcSAi` (`SuffixArrayFuns.cpp` L397–410).
/// Note the quirk preserved verbatim: if `g > 3` after all-`0` (`A`) prefix, `-0 == 0`.
#[inline]
fn fun_calc_sai(seq: &[u8], i_l: usize) -> i64 {
    let mut ind1 = 0i64;
    for &b in seq.iter().take(i_l + 1) {
        if b > 3 {
            return -ind1;
        }
        ind1 = (ind1 << 2) + b as i64;
    }
    ind1
}

/// Exact port of `compareRefEnds` (`SuffixArrayFuns.cpp` L210–219).
#[inline]
fn compare_ref_ends(n_genome: u64, sa_str: u64, g_insert: u64, str_g: bool, str_r: bool) -> i32 {
    if str_g {
        if str_r {
            if sa_str < g_insert { 1 } else { -1 }
        } else {
            1
        }
    } else if str_r || g_insert == u64::MAX {
        -1
    } else if sa_str < n_genome - g_insert {
        1
    } else {
        -1
    }
}

/// Exact port of `compareSeqToGenome1` (`SuffixArrayFuns.cpp` L221–294).
#[inline]
#[allow(clippy::too_many_arguments)]
fn compare_seq_to_genome_1(
    index: &StarIndex,
    s_fwd: &[u8],
    s_off: usize,
    n: usize,
    l: usize,
    i_sa: u64,
    dir_r: bool,
    g_insert: u64,
) -> (usize, i32) {
    let sa_raw = index.sa.get(i_sa);
    let dir_g = (sa_raw >> index.g_strand_bit) == 0;
    let sa_str = sa_raw & index.g_strand_mask;
    let g_raw = index.genome_raw();
    let s = &s_fwd[s_off + l..];

    if dir_g {
        let g_base = GENOME_GUARD_LEN + sa_str as usize + l;
        for ii in 0..(n - l) {
            let sb = s[ii];
            let gb = g_raw[g_base + ii];
            if sb != gb {
                let comp = if sb > gb { 1 } else { -1 };
                return (ii + l, comp);
            } else if sb == GENOME_SPACING_CHAR {
                let comp = compare_ref_ends(index.n_genome, sa_str, g_insert, true, dir_r);
                return (ii + l, comp);
            }
        }
        (n, 0)
    } else {
        let g_base = GENOME_GUARD_LEN + (index.n_genome - 1 - sa_str) as usize - l;
        for ii in 0..(n - l) {
            let sb = s[ii];
            let gb_raw = g_raw[g_base - ii];
            let gb = if gb_raw < 4 { 3 - gb_raw } else { gb_raw };
            if sb != gb {
                let comp = if sb > gb { 1 } else { -1 };
                return (ii + l, comp);
            } else if sb == GENOME_SPACING_CHAR {
                let comp = compare_ref_ends(index.n_genome, sa_str, g_insert, false, dir_r);
                return (ii + l, comp);
            }
        }
        (n, 0)
    }
}

/// Exact port of `suffixArraySearch1` (`SuffixArrayFuns.cpp` L297–351).
///
/// Returns the first `SA` index strictly greater than the query suffix (`0..=index.n_sa`).
#[allow(clippy::too_many_arguments)]
fn suffix_array_search_1(
    index: &StarIndex,
    s_fwd: &[u8],
    s_off: usize,
    n: usize,
    g_insert: u64,
    str_r: bool,
    mut i1: u64,
    mut i2: u64,
    mut l: usize,
) -> u64 {
    let (mut l1, comp1) = compare_seq_to_genome_1(index, s_fwd, s_off, n, l, i1, str_r, g_insert);
    if comp1 < 0 {
        return 0;
    }

    let (mut l2, comp2) = compare_seq_to_genome_1(index, s_fwd, s_off, n, l, i2, str_r, g_insert);
    if comp2 > 0 {
        // Past the last SA entry; `index.n_sa` sorts after all `0..n_sa` and is exact for `SAi`.
        return index.n_sa;
    }

    l = l1.min(l2);
    while i1 + 1 < i2 {
        let i3 = i1 / 2 + i2 / 2 + ((i1 % 2 + i2 % 2) / 2);
        let (l3, comp3) = compare_seq_to_genome_1(index, s_fwd, s_off, n, l, i3, str_r, g_insert);
        if l3 == n {
            return i3;
        }
        if comp3 > 0 {
            i1 = i3;
            l1 = l3;
        } else if comp3 < 0 {
            i2 = i3;
            l2 = l3;
        }
        l = l1.min(l2);
    }
    i2
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn junction_sequence_arena_is_huge_page_aligned() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../bmb/tests/fixtures/rnaseq-spill/index");
        let mut params = StarParams::rnaseq_preset();
        let index = StarIndex::load(&path, &mut params).unwrap();
        let mut loci = SjdbLoci::default();
        loci.load_from_index(&index).unwrap();
        let prepared = sjdb_prepare(&loci, &index, &params, None).unwrap();
        assert_eq!(prepared.sjdb_n, 1);
        assert_eq!(prepared.gsj.as_ptr() as usize % bmb_mem::HUGE_PAGE, 0);
    }

    /// Junction suffixes AA, AA and AC all sort before the genome's first suffix, AG. STAR's scan
    /// stops at the second AA, so AC stays absent although a suffix starts with it.
    #[test]
    fn prefix_index_scan_stops_at_rank_zero_like_star() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../bmb/tests/fixtures/rnaseq-spill/index");
        let mut index = StarIndex::load(&path, &mut StarParams::rnaseq_preset()).unwrap();
        let absent = index.sa_i_mark_absent_mask_c;
        index.g_sa_index_nbases = 2;
        index.sa_index_start = vec![0, 4, 20];
        index.sa_i = PackedArray::allocate(index.sa_i.word_length(), 20).unwrap();
        for ii in 0..4 {
            index.sa_i.set(ii, ii);
        }
        // AA and AC are absent and carry the position of AG, the first suffix.
        for ii in 0..16 {
            index.sa_i.set(4 + ii, if ii < 2 { absent } else { ii - 2 });
        }
        let insertions = [[0, 0], [0, 2], [0, 4]];
        update_sai_in_place(&mut index, &[0, 0, 0, 0, 0, 1], &insertions, 17, SAI_BLOCK_ENTRIES);
        assert_eq!([4, 5, 6, 7].map(|ii| index.sa_i.get(ii)), [0, 3 | absent, 3, 4]);
    }

    /// The last entries must be written for every length of the final 64-bit word, over a buffer
    /// that holds other data: the search takes its upper bound from the last entry.
    #[test]
    fn packed_sa_merge_writes_the_last_entries_at_every_length() {
        let word_len = 33;
        let bit_mask = (1u64 << word_len) - 1;
        for old_count in SA_BLOCK_ENTRIES - 2..SA_BLOCK_ENTRIES + 64 {
            let insertions = [[0, 3], [old_count / 2, 12]];
            let new_count = old_count + 2;
            let merge = SaMerge {
                word_len,
                bit_mask,
                old_n_genome: 4_000_000,
                new_n_genome: 4_000_010,
                chr_start_end: 4_000_000,
                n_gsj: 10,
                n_gsj_new: 10,
                sjdb_length: 10,
                strand_bit: 1 << 32,
                old_sj_ind: &[],
                insertions: &insertions,
            };
            let headroom = 64;
            let mut raw = vec![0xa5; headroom + PackedArray::byte_len(word_len, old_count)];
            let mut expected = Vec::new();
            for i in 0..old_count {
                if i == 0 {
                    expected.push(4_000_003);
                }
                if i == old_count / 2 {
                    expected.push((1 << 32) | 2);
                }
                let val = i | ((i & 1) << 32);
                PackedArray::set_at(&mut raw, headroom, word_len, bit_mask, i, val);
                expected.push(val + (i & 1) * 10);
            }
            let mut allocated = vec![0x5a; PackedArray::byte_len(word_len, new_count)];
            merge.to_new(&raw[headroom..], &mut allocated, new_count);
            merge.in_place(&mut raw, headroom, 0, new_count);
            for (i, &want) in expected.iter().enumerate() {
                for (name, bytes) in [("new", &allocated), ("in place", &raw)] {
                    let got = PackedArray::get_at(bytes, 0, word_len, bit_mask, i as u64);
                    assert_eq!(got, want, "{name}: entry {i} of {new_count}");
                }
            }
        }
    }

    #[test]
    fn packed_sa_merge_matches_scalar_across_block_and_window_boundaries() {
        let word_len = 33;
        let bit_mask = (1u64 << word_len) - 1;
        let old_count = SA_WINDOW_ENTRIES + 9;
        let insertions = [
            [0, 7],
            [SA_BLOCK_ENTRIES - 2, 1],
            [SA_BLOCK_ENTRIES - 2, 12],
            [SA_WINDOW_ENTRIES - 5, 2],
            [SA_WINDOW_ENTRIES - 5, 11],
            [SA_WINDOW_ENTRIES - 5, 3],
            [old_count, 14],
        ];
        let new_count = old_count + insertions.len() as u64;
        let merge = SaMerge {
            word_len,
            bit_mask,
            old_n_genome: 4_000_000,
            new_n_genome: 4_000_010,
            chr_start_end: 4_000_000,
            n_gsj: 10,
            n_gsj_new: 10,
            sjdb_length: 10,
            strand_bit: 1 << 32,
            old_sj_ind: &[],
            insertions: &insertions,
        };

        let headroom = (insertions.len() as u64 * word_len / 8) as usize + 32;
        let mut raw = vec![0; headroom + PackedArray::byte_len(word_len, old_count)];
        let mut expected = PackedArray::allocate(word_len, new_count).unwrap();
        let mut inserts = insertions.into_iter().peekable();
        let mut written = 0;
        for i in 0..=old_count {
            while let Some([_, offset]) = inserts.next_if(|&[rank, _]| rank == i) {
                let val = if offset < 10 {
                    4_000_000 + offset
                } else {
                    (1 << 32) | (offset - 10)
                };
                expected.set(written, val);
                written += 1;
            }
            if i < old_count {
                let val = i | ((i & 1) << 32);
                PackedArray::set_at(&mut raw, headroom, word_len, bit_mask, i, val);
                expected.set(written, val + (i & 1) * 10);
                written += 1;
            }
        }

        let mut allocated = PackedArray::allocate(word_len, new_count).unwrap();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        pool.install(|| {
            merge.to_new(&raw[headroom..], allocated.as_bytes_mut(), new_count);
            merge.in_place(&mut raw, headroom, 0, new_count);
        });
        assert!(
            allocated.as_bytes() == expected.as_bytes(),
            "new packed SA differs"
        );
        assert!(
            &raw[..expected.length_byte()] == expected.as_bytes(),
            "tail-aligned packed SA differs"
        );
    }

    /// STAR's own order, one entry at a time.
    fn update_sai_serial(index: &mut StarIndex, gsj: &[u8], ind_array: &[[u64; 2]], new_n_sa: u64) {
        let n_ind = ind_array.len();
        let mark_n_mask = index.sa_i_mark_n_mask;
        let mark_n_mask_c = index.sa_i_mark_n_mask_c;
        let mark_absent_mask = index.sa_i_mark_absent_mask;
        let mark_absent_mask_c = index.sa_i_mark_absent_mask_c;
        let nbases = index.g_sa_index_nbases as usize;

        for i_l in 0..nbases {
            let level_start = index.sa_index_start[i_l];
            let level_end = index.sa_index_start[i_l + 1];
            let mut i_sj = 0usize;
            let mut ind0 = level_start.wrapping_sub(1);

            for ii in level_start..level_end {
                let i_sa1 = index.sa_i.get(ii);
                let i_sa2 = i_sa1 & mark_n_mask & mark_absent_mask;

                if i_sj < n_ind && (i_sa1 & mark_absent_mask_c) != 0 {
                    if ind_array[i_sj][0] > i_sa2 {
                        continue;
                    }
                    let i_sj1 = i_sj;
                    let mut ind1 = fun_calc_sai(&gsj[ind_array[i_sj][1] as usize..], i_l);
                    let target = (ii - level_start) as i64;
                    while ind1 < target && ind_array[i_sj][0].wrapping_sub(1) < i_sa2 {
                        i_sj += 1;
                        if i_sj >= n_ind {
                            ind1 = i64::MIN;
                            break;
                        }
                        ind1 = fun_calc_sai(&gsj[ind_array[i_sj][1] as usize..], i_l);
                    }
                    if i_sj < n_ind && ind1 == target && ind_array[i_sj][0] <= i_sa2 {
                        let new_pos = ind_array[i_sj][0] + i_sj as u64;
                        index.sa_i.set(ii, new_pos);
                        let mut ii0 = ind0.wrapping_add(1);
                        while ii0 < ii {
                            index.sa_i.set(ii0, new_pos | mark_absent_mask_c);
                            ii0 += 1;
                        }
                        i_sj += 1;
                        ind0 = ii;
                    } else {
                        i_sj = i_sj1;
                    }
                } else {
                    while i_sj < n_ind && ind_array[i_sj][0] < i_sa2 {
                        i_sj += 1;
                    }
                    let target = (ii - level_start) as i64;
                    while i_sj < n_ind && ind_array[i_sj][0] == i_sa2 {
                        if fun_calc_sai(&gsj[ind_array[i_sj][1] as usize..], i_l) >= target {
                            break;
                        }
                        i_sj += 1;
                    }
                    index.sa_i.set(ii, i_sa1 + i_sj as u64);
                    let mut ii0 = ind0.wrapping_add(1);
                    while ii0 < ii {
                        index
                            .sa_i
                            .set(ii0, (i_sa2 + i_sj as u64) | mark_absent_mask_c);
                        ii0 += 1;
                    }
                    ind0 = ii;
                }
            }

            // Handle any trailing absent k-mers at the end of a sparse/tiny synthetic level.
            let mut ii0 = ind0.wrapping_add(1);
            while ii0 < level_end {
                index.sa_i.set(ii0, new_n_sa | mark_absent_mask_c);
                ii0 += 1;
            }
        }

        // Mark `SAiMarkNmaskC` on preceding present k-mer for new suffixes containing N/spacer (`L262–284`).
        for &[_, g_off] in ind_array {
            let off = g_off as usize;
            let mut ind1 = 0i64;
            for i_l in 0..nbases {
                let g = gsj[off + i_l] as i64;
                ind1 <<= 2;
                if g > 3 {
                    for i_l1 in i_l..nbases {
                        ind1 += 3;
                        let mut ind2 = index.sa_index_start[i_l1] as i64 + ind1;
                        while ind2 >= 0 {
                            if (index.sa_i.get(ind2 as u64) & mark_absent_mask_c) == 0 {
                                break;
                            }
                            ind2 -= 1;
                        }
                        if ind2 >= 0 {
                            let cur = index.sa_i.get(ind2 as u64);
                            index.sa_i.set(ind2 as u64, cur | mark_n_mask_c);
                        }
                        ind1 <<= 2;
                    }
                    break;
                } else {
                    ind1 += g;
                }
            }
        }
    }

    /// Set `index`'s `SAi` to that of the suffixes in `genome` (both strands left out), and
    /// return the sorted suffixes. Absent k-mers carry the next present position.
    fn brute_force_sai(index: &mut StarIndex, genome: &[u8], nbases: usize) -> Vec<usize> {
        let mut suffixes: Vec<usize> = (0..genome.len()).filter(|&i| genome[i] < 4).collect();
        suffixes.sort_by(|&a, &b| genome[a..].cmp(&genome[b..]));
        index.g_sa_index_nbases = nbases as u64;
        index.sa_index_start = std::iter::once(0)
            .chain((1..=nbases as u32).scan(0, |sum, l| {
                *sum += 4u64.pow(l);
                Some(*sum)
            }))
            .collect();
        let n_entries = index.sa_index_start[nbases];
        let mut sa_i = PackedArray::allocate(index.sa_i.word_length(), n_entries).unwrap();
        for i_l in 0..nbases {
            let start = index.sa_index_start[i_l];
            for kmer in 0..4u64.pow(i_l as u32 + 1) {
                let prefix: Vec<u8> =
                    (0..=i_l).rev().map(|i| (kmer >> (2 * i) & 3) as u8).collect();
                let at = suffixes.partition_point(|&s| genome[s..] < prefix[..]);
                let present = suffixes.get(at).is_some_and(|&s| genome[s..].starts_with(&prefix));
                let flag = if present { 0 } else { index.sa_i_mark_absent_mask_c };
                sa_i.set(start + kmer, at as u64 | flag);
            }
        }
        index.sa_i = sa_i;
        suffixes
    }

    #[test]
    fn sai_blocks_match_the_serial_scan() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../bmb/tests/fixtures/rnaseq-spill/index");
        let mut params = StarParams::rnaseq_preset();
        let mut parallel = StarIndex::load(&path, &mut params).unwrap();
        let mut serial = StarIndex::load(&path, &mut params).unwrap();
        let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        let mut state = 7u64;
        let mut draw = |n: u64| {
            state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            (state >> 33) % n
        };
        for round in 0..200 {
            let nbases = 2 + round % 5;
            // Few distinct bases leave long absent runs; N and spacers end suffixes early.
            let bases = 1 + draw(4);
            let mut random = |len: u64| -> Vec<u8> {
                (0..len).map(|_| if draw(25) == 0 { 4 } else { draw(bases) as u8 }).collect()
            };
            let sizes = [40, 3_000];
            let mut genome = random(sizes[round % 2]);
            genome.extend([GENOME_SPACING_CHAR; 16]);
            let mut gsj = random([12, 400][round / 2 % 2]);
            gsj.extend([GENOME_SPACING_CHAR; 16]);
            let mut inputs = None;
            for index in [&mut parallel, &mut serial] {
                let suffixes = brute_force_sai(index, &genome, nbases);
                let mut inserts: Vec<_> = (0..gsj.len())
                    .filter(|&i| gsj[i] < 4)
                    .map(|i| [suffixes.partition_point(|&s| genome[s..] < gsj[i..]) as u64, i as u64])
                    .collect();
                inserts.sort_by(|a, b| {
                    let seq = |x: &[u64; 2]| &gsj[x[1] as usize..];
                    a[0].cmp(&b[0]).then_with(|| seq(a).cmp(seq(b))).then(a[1].cmp(&b[1]))
                });
                if round % 3 == 0 {
                    // The second pass sees an index that already carries N marks.
                    for ii in (0..index.sa_i.len()).step_by(3) {
                        let cur = index.sa_i.get(ii);
                        if cur & index.sa_i_mark_absent_mask_c == 0 {
                            index.sa_i.set(ii, cur | index.sa_i_mark_n_mask_c);
                        }
                    }
                }
                let n_sa = (suffixes.len() + inserts.len()) as u64;
                inputs = Some((inserts, n_sa));
            }
            let (inserts, n_sa) = inputs.unwrap();
            update_sai_serial(&mut serial, &gsj, &inserts, n_sa);
            for block_entries in [1, 5, 64, SAI_BLOCK_ENTRIES] {
                let before = parallel.sa_i.as_bytes().to_vec();
                pool.install(|| {
                    update_sai_in_place(&mut parallel, &gsj, &inserts, n_sa, block_entries);
                });
                assert!(
                    parallel.sa_i.as_bytes() == serial.sa_i.as_bytes(),
                    "round {round}, blocks of {block_entries}"
                );
                parallel.sa_i.as_bytes_mut().copy_from_slice(&before);
            }
        }
    }

    #[test]
    fn suffix_insertion_arena_is_huge_page_aligned() {
        let slots = 4 * 201;
        let buffer = suffix_insertion_buffer(4, 201).unwrap();
        assert_eq!(buffer.as_ptr() as usize % bmb_mem::HUGE_PAGE, 0);
        assert_eq!(buffer.as_u64s().len(), 2 * slots);
        assert!(suffix_insertion_buffer(usize::MAX, 201).is_err());
    }

    #[test]
    fn fun_calc_sai_matches_star_quirks() {
        // ACGT = 0,1,2,3 -> 0*64 + 1*16 + 2*4 + 3 = 27
        assert_eq!(fun_calc_sai(&[0, 1, 2, 3], 3), 27);
        // C followed by spacer=5: returns -1
        assert_eq!(fun_calc_sai(&[1, 5, 0], 2), -1);
        // A followed by spacer=5: STAR returns -0 == 0!
        assert_eq!(fun_calc_sai(&[0, 5, 0], 2), 0);
    }
}
