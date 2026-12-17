//! STAR 2.7.11b read encoding, `qualitySplit`, MMP seeding (`SAindex` + `SA` binary search),
//! and `SeedBatcher` trait (`ReadAlign_oneRead.cpp`, `ReadAlign_mapOneRead.cpp`,
//! `ReadAlign_maxMappableLength2strands.cpp`, `SuffixArrayFuns.cpp`, `ReadAlign_storeAligns.cpp`).

use crate::index::StarIndex;
use crate::params::{GENOME_GUARD_LEN, MARK_FRAG_SPACER_BASE, StarParams};

mod wavefront;
pub use wavefront::{
    GpuSeedBatcher, VerifyingGpuSeedBatcher, WaveReadBatch, WaveSeedBatcher, WaveSeedTiming,
    WaveSeedWorkspace,
};

/// Encoded single-end or paired-end read ready for STAR seeding, stitching, and BAM output.
#[derive(Debug, Clone, Default)]
pub struct EncodedRead {
    /// Raw 10x R1 sequence and ASCII qualities, excluded from genomic mapping.
    pub solo_barcode: Option<(Vec<u8>, Vec<u8>)>,
    /// Read name without leading `@`, trimmed at first whitespace and `readNameSeparatorChar`.
    pub name: Vec<u8>,
    /// Illumina QC fail flag (`b'Y'` -> BAM `0x200`, `b'N'` -> pass).
    pub read_filter: u8,
    /// `true` for FASTQ (`@`), `false` for FASTA (`>`).
    pub is_fastq: bool,
    /// Number of aligned mates (`1` for SE, `2` for PE).
    pub read_n_mates: u8,
    /// Lengths of mate 0 and mate 1 (0 for SE).
    pub read_length: [usize; 2],
    /// Combined length: `L1 + L2 + 1` for PE, `L1` for SE.
    pub l_read: usize,
    /// Original ASCII sequence per mate (`Read0[0..2]`).
    pub seq_raw: [Vec<u8>; 2],
    /// Original ASCII Phred quality per mate (`Qual0[0..2]`).
    pub qual_raw: [Vec<u8>; 2],
    /// Numeric encoded sequences:
    /// - `read1[0]`: `mate0 || [11] || revcomp(mate1)` (len `l_read`)
    /// - `read1[1]`: `complement(read1[0])`
    /// - `read1[2]`: `reverse(read1[1])` = full revcomp of `read1[0]`
    pub read1: [Vec<u8>; 3],
    /// Per-read mismatch ceiling (`ReadAlign_oneRead.cpp` L78).
    pub out_filter_mismatch_nmax_total: usize,
}

impl EncodedRead {
    /// Encode a paired-end or single-end read according to `ReadAlign_oneRead.cpp` L35–78.
    pub fn encode(
        name: Vec<u8>,
        read_filter: u8,
        is_fastq: bool,
        seq0: Vec<u8>,
        qual0: Vec<u8>,
        seq1: Option<(Vec<u8>, Vec<u8>)>,
        params: &StarParams,
    ) -> Self {
        let mut read = Self::default();
        let mate1 = seq1.as_ref().map(|(seq, qual)| (&seq[..], &qual[..]));
        read.set(&name, read_filter, is_fastq, (&seq0, &qual0), mate1, params);
        read
    }

    /// Replace this read, as [`EncodedRead::encode`] would make it, in the buffers it has.
    pub fn set(
        &mut self,
        name: &[u8],
        read_filter: u8,
        is_fastq: bool,
        mate0: (&[u8], &[u8]),
        mate1: Option<(&[u8], &[u8])>,
        params: &StarParams,
    ) {
        fn refill(buf: &mut Vec<u8>, bytes: &[u8]) {
            buf.clear();
            buf.extend_from_slice(bytes);
        }
        self.solo_barcode = None;
        refill(&mut self.name, name);
        self.read_filter = read_filter;
        self.is_fastq = is_fastq;
        self.read_n_mates = if mate1.is_some() { 2 } else { 1 };
        let mates = [mate0, mate1.unwrap_or_default()];
        for (i, (seq, qual)) in mates.into_iter().enumerate() {
            self.read_length[i] = seq.len();
            refill(&mut self.seq_raw[i], seq);
            refill(&mut self.qual_raw[i], qual);
        }

        let [r0, r1, r2] = &mut self.read1;
        r0.clear();
        r0.extend(mate0.0.iter().map(|&b| ascii_to_num(b)));
        if let Some((seq, _)) = mate1 {
            r0.push(MARK_FRAG_SPACER_BASE);
            r0.extend(seq.iter().rev().map(|&b| complement_num(ascii_to_num(b))));
        }
        r1.clear();
        r1.extend(r0.iter().map(|&b| complement_num(b)));
        r2.clear();
        r2.extend(r1.iter().rev());
        self.l_read = r0.len();

        let total_bases = self.read_length[0] + self.read_length[1];
        self.out_filter_mismatch_nmax_total = params
            .out_filter_mismatch_nmax
            .min((params.out_filter_mismatch_nover_read_lmax * total_bases as f64) as usize);
    }
}

/// Convert ASCII base to STAR numeric code (`SequenceFuns.cpp` L131–146).
#[inline]
pub fn ascii_to_num(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// Complement a STAR numeric base (`SequenceFuns.cpp` L4–14).
#[inline]
pub fn complement_num(b: u8) -> u8 {
    match b {
        0 => 3,
        1 => 2,
        2 => 1,
        3 => 0,
        other => other,
    }
}

/// A contiguous ACGT piece produced by `qualitySplit`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SplitPiece {
    pub start: usize,
    pub len: usize,
    pub i_frag: u8,
}

/// Split `r` on non-ACGT bases (`> 3`), returning `(pieces, longest_run_len)`.
/// Exact replica of `SequenceFuns.cpp` L411–444.
pub fn quality_split(r: &[u8], max_n_split: usize, min_l_split: usize) -> (Vec<SplitPiece>, usize) {
    let mut pieces = Vec::with_capacity(max_n_split.min(4));
    let longest = quality_split_into(r, max_n_split, min_l_split, &mut pieces);
    (pieces, longest)
}

fn quality_split_into(
    r: &[u8],
    max_n_split: usize,
    min_l_split: usize,
    pieces: &mut Vec<SplitPiece>,
) -> usize {
    pieces.clear();
    let l = r.len();
    let mut i_r = 0usize;
    let mut l_good_min = 0usize;
    let mut i_frag = 0u8;

    while i_r < l && pieces.len() < max_n_split {
        while i_r < l && r[i_r] > 3 {
            if r[i_r] == MARK_FRAG_SPACER_BASE {
                i_frag += 1;
            }
            i_r += 1;
        }
        if i_r == l {
            break;
        }
        let i_r1 = i_r;
        while i_r < l && r[i_r] <= 3 {
            i_r += 1;
        }
        let run = i_r - i_r1;
        if run > l_good_min {
            l_good_min = run;
        }
        if run < min_l_split {
            continue;
        }
        pieces.push(SplitPiece {
            start: i_r1,
            len: run,
            i_frag,
        });
    }

    l_good_min
}

/// A single MMP seed query (interface designed for CPU or GPU wavefront batching).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SeedQuery {
    pub read_idx: u32,
    pub piece_start: u16,
    pub piece_len: u16,
    pub dir_r: bool,
    pub i_frag: u8,
}

/// Result of one MMP seed query.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SeedHit {
    pub sa_start: u64,
    pub sa_end: u64,
    pub max_len: u16,
}

fn seed_multiplicity(sa_start: u64, sa_end: u64) -> u64 {
    // STAR uses unsigned arithmetic. Junction insertion can produce adjacent
    // SAi bounds with the same start rank, making the inclusive interval empty.
    sa_end.wrapping_sub(sa_start).wrapping_add(1)
}

/// Batch of encoded reads for `SeedBatcher`.
pub struct EncodedReadBatch<'a> {
    pub reads: &'a [EncodedRead],
}

/// CPU MMP seed search interface for queries indexed by read number.
pub trait SeedBatcher: Send + Sync {
    fn search_batch(
        &self,
        index: &StarIndex,
        batch: &EncodedReadBatch<'_>,
        queries: &[SeedQuery],
        out: &mut [SeedHit],
    );
}

/// Reference CPU implementation of STAR 2.7.11b MMP seed search.
#[derive(Debug, Default, Clone, Copy)]
pub struct CpuSeedBatcher;

impl SeedBatcher for CpuSeedBatcher {
    fn search_batch(
        &self,
        index: &StarIndex,
        batch: &EncodedReadBatch<'_>,
        queries: &[SeedQuery],
        out: &mut [SeedHit],
    ) {
        debug_assert_eq!(queries.len(), out.len());
        for (q, hit) in queries.iter().zip(out.iter_mut()) {
            let read = &batch.reads[q.read_idx as usize];
            *hit = mmp_search_single(
                index,
                &read.read1,
                q.piece_start as usize,
                q.piece_len as usize,
                q.dir_r,
            );
        }
    }
}

/// One stored seed piece in `PC` (`ReadAlign_storeAligns.cpp`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SeedPiece {
    pub r_start: usize,
    pub length: usize,
    pub dir: u8,
    pub n_rep: u64,
    pub sa_start: u64,
    pub sa_end: u64,
    pub i_frag: u8,
}

/// Seed search result for a single read (`PC` array + counters).
#[derive(Debug, Default, PartialEq, Eq)]
pub struct SeedResult {
    pub pieces: Vec<SeedPiece>,
    pub n_split: usize,
    pub longest_good_run: usize,
    pub n_a: u64,
    pub mult_n_min: u64,
    pub mult_n_min_l: usize,
}

impl SeedResult {
    pub fn clear(&mut self) {
        self.pieces.clear();
        self.n_split = 0;
        self.longest_good_run = 0;
        self.n_a = 0;
        self.mult_n_min = 0;
        self.mult_n_min_l = 0;
    }

    /// Exact port of `ReadAlign::storeAligns` (`ReadAlign_storeAligns.cpp` L10–160,
    /// `OPTIM_STOREaligns_SIMPLE`).
    #[allow(clippy::too_many_arguments)]
    pub fn store_align(
        &mut self,
        i_dir: u8,
        shift: usize,
        n_rep: u64,
        length: usize,
        sa_start: u64,
        sa_end: u64,
        i_frag: u8,
        params: &StarParams,
    ) {
        if n_rep > params.seed_multimap_nmax as u64 {
            if n_rep < self.mult_n_min || self.mult_n_min == 0 {
                self.mult_n_min = n_rep;
                self.mult_n_min_l = length;
            }
            return;
        }

        self.n_a += n_rep;
        let r_start = if i_dir == 0 {
            shift
        } else {
            shift + 1 - length
        };

        // Find insertion point keeping `pieces` sorted ascending by `r_start`,
        // and for equal `r_start` descending by `length`. Drop exact `(r_start, length)` duplicates.
        let mut i_p = self.pieces.len() as isize - 1;
        while i_p >= 0 {
            let p = &self.pieces[i_p as usize];
            if p.r_start <= r_start {
                if p.r_start == r_start && p.length < length {
                    i_p -= 1;
                    continue;
                }
                if p.r_start == r_start && p.length == length {
                    return;
                }
                break;
            }
            i_p -= 1;
        }
        let ins = (i_p + 1) as usize;
        self.pieces.insert(
            ins,
            SeedPiece {
                r_start,
                length,
                dir: i_dir,
                n_rep,
                sa_start,
                sa_end,
                i_frag,
            },
        );
        assert!(
            self.pieces.len() <= params.seed_per_read_nmax,
            "too many seed pieces per read ({} > --seedPerReadNmax {})",
            self.pieces.len(),
            params.seed_per_read_nmax
        );

        if n_rep > 1 && (n_rep < self.mult_n_min || self.mult_n_min == 0) {
            self.mult_n_min = n_rep;
            self.mult_n_min_l = length;
        }
    }
}

/// Run STAR's complete seed search schedule for one read (`ReadAlign_mapOneRead.cpp` L16–93).
pub fn seed_read(index: &StarIndex, read: &EncodedRead, params: &StarParams, out: &mut SeedResult) {
    seed_read_with_splits(index, read, params, out, &mut Vec::new());
}

pub(crate) fn seed_read_with_splits(
    index: &StarIndex,
    read: &EncodedRead,
    params: &StarParams,
    out: &mut SeedResult,
    splits: &mut Vec<SplitPiece>,
) {
    out.clear();
    if read.l_read == 0 {
        return;
    }

    out.longest_good_run = quality_split_into(
        &read.read1[0],
        params.max_n_split,
        params.seed_split_min,
        splits,
    );
    out.n_split = splits.len();

    let seed_search_start_lmax = params
        .seed_search_start_lmax
        .min((params.seed_search_start_lmax_over_lread * (read.l_read - 1) as f64) as usize);

    for sp in splits {
        let n_start = if params.seed_search_start_lmax > 0 && seed_search_start_lmax < sp.len {
            sp.len / seed_search_start_lmax + 1
        } else {
            1
        };
        let l_start = sp.len / n_start;
        let mut flag_dir_map = true;

        for i_dir in 0..2u8 {
            for i_start in 0..n_start {
                if flag_dir_map || i_start > 0 {
                    let mut l_mapped = 0usize;
                    while i_start * l_start + l_mapped + params.seed_map_min < sp.len {
                        let shift = if i_dir == 0 {
                            sp.start + i_start * l_start + l_mapped
                        } else {
                            sp.start + sp.len - i_start * l_start - 1 - l_mapped
                        };
                        let seed_len = sp.len - l_mapped - i_start * l_start;
                        let l_best = max_mappable_length_2strands(
                            index,
                            &read.read1,
                            shift,
                            seed_len,
                            i_dir,
                            sp.i_frag,
                            params,
                            out,
                        );
                        // Exact STAR 2.7.11b source quirk (`ReadAlign_mapOneRead.cpp` L74):
                        // compares `Shift + L == splitR[1][ip]`, NOT `splitR[0][ip] + splitR[1][ip]`.
                        if i_dir == 0 && i_start == 0 && l_mapped == 0 && shift + l_best == sp.len {
                            flag_dir_map = false;
                        }
                        l_mapped += l_best;
                    }
                }

                if params.seed_search_lmax > 0 {
                    let shift = if i_dir == 0 {
                        sp.start + i_start * l_start
                    } else {
                        sp.start + sp.len - i_start * l_start - 1
                    };
                    let seed_len = params.seed_search_lmax.min(if i_dir == 0 {
                        sp.start + sp.len - shift
                    } else {
                        shift + 1
                    });
                    let _ = max_mappable_length_2strands(
                        index,
                        &read.read1,
                        shift,
                        seed_len,
                        i_dir,
                        sp.i_frag,
                        params,
                        out,
                    );
                }
            }
        }
    }
}

/// Exact port of `ReadAlign::maxMappableLength2strands` (`ReadAlign_maxMappableLength2strands.cpp`).
/// Supports both `gSAsparseD == 1` (fast stack path) and `gSAsparseD > 1`.
#[allow(clippy::too_many_arguments)]
fn max_mappable_length_2strands(
    index: &StarIndex,
    read1: &[Vec<u8>; 3],
    piece_start_in: usize,
    piece_length_in: usize,
    i_dir: u8,
    i_frag: u8,
    params: &StarParams,
    out: &mut SeedResult,
) -> usize {
    let dir_r = i_dir == 0;
    let sparse_d = index.g_sa_sparse_d as usize;
    if sparse_d == 1 {
        let hit = mmp_search_single(index, read1, piece_start_in, piece_length_in, dir_r);
        let n_rep = seed_multiplicity(hit.sa_start, hit.sa_end);
        out.store_align(
            i_dir,
            piece_start_in,
            n_rep,
            hit.max_len as usize,
            hit.sa_start,
            hit.sa_end,
            i_frag,
            params,
        );
        return hit.max_len as usize;
    }

    let n_dist = piece_length_in.min(sparse_d);
    let mut hits = Vec::with_capacity(n_dist);
    let mut max_l_best = 0usize;
    for i_dist in 0..n_dist {
        let piece_start = if dir_r {
            piece_start_in + i_dist
        } else {
            piece_start_in - i_dist
        };
        let piece_len = piece_length_in - i_dist;
        let hit = mmp_search_single(index, read1, piece_start, piece_len, dir_r);
        if hit.max_len as usize + i_dist > max_l_best {
            max_l_best = hit.max_len as usize + i_dist;
        }
        hits.push(hit);
    }
    for (i_dist, hit) in hits.iter().enumerate() {
        if hit.max_len as usize + i_dist == max_l_best {
            let piece_start = if dir_r {
                piece_start_in + i_dist
            } else {
                piece_start_in - i_dist
            };
            let n_rep = seed_multiplicity(hit.sa_start, hit.sa_end);
            out.store_align(
                i_dir,
                piece_start,
                n_rep,
                hit.max_len as usize,
                hit.sa_start,
                hit.sa_end,
                i_frag,
                params,
            );
        }
    }
    max_l_best
}

/// Core MMP query for a single `(piece_start, piece_length, dir_r)` (`ReadAlign_maxMappableLength2strands.cpp` L22–98).
pub fn mmp_search_single(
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
            ind1 = (ind1 << 2) + (3 - r0[piece_start - ii]) as u64;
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

#[inline]
fn median_u64(a: u64, b: u64) -> u64 {
    a / 2 + b / 2 + (a % 2 + b % 2) / 2
}

/// Exact port of `compareSeqToGenome` (`SuffixArrayFuns.cpp` L10–104).
/// Returns `(matched_len, comp_res)` where `comp_res` is `true` iff query > genome suffix
/// at the first mismatch (undefined if `matched_len == n`).
#[inline]
pub fn compare_seq_to_genome(
    index: &StarIndex,
    read1: &[Vec<u8>; 3],
    s: usize,
    n: usize,
    l: usize,
    i_sa: u64,
    dir_r: bool,
) -> (usize, bool) {
    if l >= n {
        return (n, false);
    }
    let rem = n - l;
    let sa_raw = index.sa.get(i_sa);
    let dir_g = (sa_raw >> index.g_strand_bit) == 0;
    let sa_str = sa_raw & index.g_strand_mask;
    let g_raw = index.genome_raw();

    if dir_r && dir_g {
        let s_slice = &read1[0][s + l..];
        let g_base = GENOME_GUARD_LEN + sa_str as usize + l;
        for ii in 0..rem {
            let sb = s_slice[ii];
            let gb = g_raw[g_base + ii];
            if sb != gb {
                return (ii + l, sb > gb);
            }
        }
        (n, false)
    } else if dir_r && !dir_g {
        let s_slice = &read1[1][s + l..];
        let g_base =
            (GENOME_GUARD_LEN as i64 + index.n_genome as i64 - 1 - sa_str as i64 - l as i64)
                as usize;
        for ii in 0..rem {
            let sb = s_slice[ii];
            let gb = g_raw[g_base - ii];
            if sb != gb {
                return (ii + l, !(sb > gb || gb > 3));
            }
        }
        (n, false)
    } else if !dir_r && dir_g {
        let s_slice = &read1[1];
        let s_base = s - l;
        let g_base = GENOME_GUARD_LEN + sa_str as usize + l;
        for ii in 0..rem {
            let sb = s_slice[s_base - ii];
            let gb = g_raw[g_base + ii];
            if sb != gb {
                return (ii + l, sb > gb);
            }
        }
        (n, false)
    } else {
        let s_slice = &read1[0];
        let s_base = s - l;
        let g_base =
            (GENOME_GUARD_LEN as i64 + index.n_genome as i64 - 1 - sa_str as i64 - l as i64)
                as usize;
        for ii in 0..rem {
            let sb = s_slice[s_base - ii];
            let gb = g_raw[g_base - ii];
            if sb != gb {
                return (ii + l, !(sb > gb || gb > 3));
            }
        }
        (n, false)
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quality_split_paired_with_ns() {
        // Mate 0: 15 A's, N, 10 C's (< 12 skipped), spacer 11, Mate 1: 14 G's
        let mut r = vec![0u8; 15];
        r.push(4);
        r.extend(std::iter::repeat_n(1u8, 10));
        r.push(MARK_FRAG_SPACER_BASE);
        r.extend(std::iter::repeat_n(2u8, 14));
        let (pieces, longest) = quality_split(&r, 10, 12);
        assert_eq!(longest, 15);
        assert_eq!(
            pieces,
            vec![
                SplitPiece {
                    start: 0,
                    len: 15,
                    i_frag: 0
                },
                SplitPiece {
                    start: 27,
                    len: 14,
                    i_frag: 1
                }
            ]
        );
    }

    #[test]
    fn store_aligns_sorting_and_dedup() {
        let params = StarParams::default();
        let mut sr = SeedResult::default();
        sr.store_align(0, 10, 1, 20, 100, 100, 0, &params);
        sr.store_align(0, 10, 1, 30, 200, 200, 0, &params);
        sr.store_align(0, 10, 1, 20, 100, 100, 0, &params); // duplicate
        sr.store_align(0, 5, 2, 15, 50, 51, 0, &params);
        assert_eq!(sr.pieces.len(), 3);
        assert_eq!((sr.pieces[0].r_start, sr.pieces[0].length), (5, 15));
        assert_eq!((sr.pieces[1].r_start, sr.pieces[1].length), (10, 30));
        assert_eq!((sr.pieces[2].r_start, sr.pieces[2].length), (10, 20));
    }
}
