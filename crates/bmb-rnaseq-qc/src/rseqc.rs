//! Single-pass streaming implementation of all 7 `RSeQC 5.0.4` modules used by
//! `nf-core/rnaseq 3.27.0`:
//!
//! 1. `bam_stat.py` -> `<sample>.bam_stat.txt`
//! 2. `infer_experiment.py` -> `<sample>.infer_experiment.txt`
//! 3. `inner_distance.py` -> `<sample>.inner_distance.{txt,freq.txt,mean.txt}` & `_plot.r`
//! 4. `junction_annotation.py` -> `<sample>.junction.{xls,bed,Interact.bed}`, `.log`, `_plot.r`
//! 5. `junction_saturation.py` -> 5%–100% saturation curve and `_plot.r`
//! 6. `read_distribution.py` -> `<sample>.read_distribution.txt`
//! 7. `read_duplication.py` -> `<sample>.{pos,seq}.DupRate.xls` & `.DupRate_plot.r`
//!
//! All documented upstream quirks (`fetch_exon` soft-clip shift, `Intersecter` open intervals,
//! `inner_distance` first-transcript-per-chrom drop, `junction.xls` leading space and `CHR->chr`
//! quirk, `read_distribution` `+ 1` denominator and trailing whitespace) are reproduced verbatim.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fmt::Write as _;
use std::fs::File;
use std::hash::{BuildHasherDefault, Hasher};
use std::io::{self, BufWriter, Write};
use std::path::Path;

use bmb_io::bam::RecordView;
use bmb_mem::HostBuf;

use crate::r_fmt::{DoubleDouble, format_py_f2, format_py_f4, format_r_double, py_round};
use crate::ref_prep::Bed12Record;

const MAPQ_CUT: u8 = 30;
const INFER_SAMPLE_SIZE: u64 = 200_000;
const INNER_SAMPLE_SIZE: u64 = 1_000_000;
const INNER_LOW_BOUND: i64 = -250;
const INNER_UP_BOUND: i64 = 250;
const INNER_STEP: i64 = 5;
const INNER_N_BINS: usize = 100;
const MIN_INTRON: u32 = 50;
pub const DEFAULT_SATURATION_SEED: i128 = 0;

// ---------------------------------------------------------------------------
// Shared RSeQC CIGAR helpers (verbatim upstream semantics, including bugs)
// ---------------------------------------------------------------------------

/// Reproduces `qcmodule/bam_cigar.py:fetch_exon(chrom, pos, cigar)` INCLUDING the upstream
/// soft-clip (`S`, op 4) coordinate shift bug.
#[inline]
pub fn fetch_exon(pos: u32, cigar: impl Iterator<Item = u32>, out: &mut Vec<(u32, u32)>) {
    out.clear();
    let mut chrom_st = pos;
    for c in cigar {
        let op = c & 0xf;
        let len = c >> 4;
        match op {
            0 => {
                // M
                out.push((chrom_st, chrom_st + len));
                chrom_st += len;
            }
            2..=4 => {
                // D, N, and S (upstream bug: S shifts chrom_st right!)
                chrom_st += len;
            }
            _ => {}
        }
    }
}

/// Reproduces `qcmodule/bam_cigar.py:fetch_intron(chrom, pos, cigar)`.
#[inline]
pub fn fetch_intron(pos: u32, cigar: impl Iterator<Item = u32>, out: &mut Vec<(u32, u32)>) {
    out.clear();
    let mut chrom_st = pos;
    for c in cigar {
        let op = c & 0xf;
        let len = c >> 4;
        match op {
            0 | 2 => {
                // M, D
                chrom_st += len;
            }
            3 => {
                // N
                out.push((chrom_st, chrom_st + len));
                chrom_st += len;
            }
            _ => {}
        }
    }
}

/// Reproduces `pysam` `aligned_read.qlen` (`M` + `I` + `=` + `X`).
#[inline]
pub fn cigar_qlen(cigar: impl Iterator<Item = u32>) -> u32 {
    let mut total = 0u32;
    for c in cigar {
        match c & 0xf {
            0 | 1 | 7 | 8 => total += c >> 4,
            _ => {}
        }
    }
    total
}

// ---------------------------------------------------------------------------
// Interval indices matching `bx.intervals.Intersecter` & bitset operations
// ---------------------------------------------------------------------------

/// Sorted interval array with prefix max-end for exact `bx.intervals.Intersecter.find(q_st, q_en)`
/// queries (`a < q_en && b > q_st`).
#[derive(Clone, Debug, Default)]
struct IntervalIndex<T> {
    items: Vec<(u32, u32, T)>,
    prefix_max_end: Vec<u32>,
}

impl<T: Copy> IntervalIndex<T> {
    fn from_unsorted(mut items: Vec<(u32, u32, T)>) -> Self {
        items.sort_by_key(|&(s, e, _)| (s, e));
        let mut max_e = 0u32;
        let prefix_max_end = items
            .iter()
            .map(|&(_, e, _)| {
                max_e = max_e.max(e);
                max_e
            })
            .collect();
        Self {
            items,
            prefix_max_end,
        }
    }

    #[inline]
    fn find(&self, q_start: u32, q_end: u32, mut f: impl FnMut(T)) {
        if self.items.is_empty() {
            return;
        }
        // All items with end > q_start must have index >= lo.
        let lo = self.prefix_max_end.partition_point(|&e| e <= q_start);
        // All items with start < q_end have index < hi.
        let hi = self.items.partition_point(|&(s, _, _)| s < q_end);
        for &(_, e, val) in &self.items[lo..hi] {
            if e > q_start {
                f(val);
            }
        }
    }
}

/// Merge raw half-open intervals `[a, b)` into sorted disjoint non-empty intervals.
fn merge_intervals(mut raw: Vec<(u32, u32)>) -> Vec<(u32, u32)> {
    raw.retain(|&(a, b)| a < b);
    if raw.is_empty() {
        return raw;
    }
    raw.sort_unstable();
    let mut out: Vec<(u32, u32)> = Vec::with_capacity(raw.len());
    for (a, b) in raw {
        if let Some(last) = out.last_mut()
            && a <= last.1
        {
            if b > last.1 {
                last.1 = b;
            }
        } else {
            out.push((a, b));
        }
    }
    out
}

/// Subtract disjoint sorted `sub` from disjoint sorted `base`.
fn subtract_intervals(base: &[(u32, u32)], sub: &[(u32, u32)]) -> Vec<(u32, u32)> {
    if base.is_empty() || sub.is_empty() {
        return base.to_vec();
    }
    let mut out = Vec::with_capacity(base.len());
    let mut j = 0usize;
    for &(mut a, b) in base {
        while j < sub.len() && sub[j].1 <= a {
            j += 1;
        }
        let mut k = j;
        while k < sub.len() && sub[k].0 < b {
            let (sa, sb) = sub[k];
            if sa > a {
                out.push((a, sa));
            }
            if sb >= b {
                a = b;
                break;
            }
            a = a.max(sb);
            k += 1;
        }
        if a < b {
            out.push((a, b));
        }
    }
    out
}

/// Union two disjoint sorted interval slices.
fn union_intervals(a: &[(u32, u32)], b: &[(u32, u32)]) -> Vec<(u32, u32)> {
    let mut combined = Vec::with_capacity(a.len() + b.len());
    combined.extend_from_slice(a);
    combined.extend_from_slice(b);
    merge_intervals(combined)
}

/// Strictly-open point membership (`a < mid && mid < b`, matching `Intersecter.find(mid, mid)`)
/// on a sorted disjoint interval slice.
#[inline]
fn contains_open(intervals: &[(u32, u32)], mid: u32) -> bool {
    let idx = intervals.partition_point(|&(a, _)| a < mid);
    idx > 0 && mid < intervals[idx - 1].1
}

/// Overlap base count between disjoint sorted `intervals` and `[q_start, q_end)`.
#[inline]
fn overlap_bases(intervals: &[(u32, u32)], q_start: u32, q_end: u32) -> u32 {
    if q_start >= q_end || intervals.is_empty() {
        return 0;
    }
    let mut idx = intervals.partition_point(|&(_, b)| b <= q_start);
    let mut sum = 0u32;
    while idx < intervals.len() && intervals[idx].0 < q_end {
        let lo = intervals[idx].0.max(q_start);
        let hi = intervals[idx].1.min(q_end);
        if hi > lo {
            sum += hi - lo;
        }
        idx += 1;
    }
    sum
}

fn total_bases(intervals: &[(u32, u32)]) -> u64 {
    intervals.iter().map(|&(a, b)| (b - a) as u64).sum()
}

// ---------------------------------------------------------------------------
// Pre-built BED12 reference model shared by all 5 BED-consuming RSeQC tools
// ---------------------------------------------------------------------------

#[derive(Default)]
struct ReadDistChrom {
    cds_exon: Vec<(u32, u32)>,
    utr_5: Vec<(u32, u32)>,
    utr_3: Vec<(u32, u32)>,
    intron: Vec<(u32, u32)>,
    up_1kb: Vec<(u32, u32)>,
    up_5kb: Vec<(u32, u32)>,
    up_10kb: Vec<(u32, u32)>,
    down_1kb: Vec<(u32, u32)>,
    down_5kb: Vec<(u32, u32)>,
    down_10kb: Vec<(u32, u32)>,
}

/// Immutable BED12-derived indices shared across `infer_experiment`, `inner_distance`,
/// `junction_annotation`, `junction_saturation`, and `read_distribution`.
pub struct RseqcBedModel {
    /// Exact-case chrom -> transcript span intervals with strand byte (`b'+'` / `b'-'`).
    infer_trees: HashMap<String, IntervalIndex<u8>>,
    /// Uppercased chrom -> disjoint merged exon intervals (for `inner_distance`).
    inner_exons: HashMap<String, Vec<(u32, u32)>>,
    /// Uppercased chrom -> transcript intervals omitting the 1st BED12 record per chrom
    /// (verbatim `inner_distance.py` bug).
    inner_tx_trees: HashMap<String, IntervalIndex<u32>>,
    /// Uppercased chrom -> independent donor (`exon_end[i]`) and acceptor (`exon_start[i+1]`)
    /// sets (for `junction_annotation`).
    junc_starts: HashMap<String, HashSet<u32>>,
    junc_ends: HashMap<String, HashSet<u32>>,
    /// Uppercased chrom -> exact `(i_st, i_end)` known splice pairs (for `junction_saturation`).
    known_splice_pairs: HashMap<String, HashSet<(u32, u32)>>,
    /// Set of uppercased chrom names present in BED12.
    bed_upper_chroms: HashSet<String>,
    /// Uppercased chrom -> 10 purified interval sets (for `read_distribution`).
    read_dist_chroms: HashMap<String, ReadDistChrom>,
    /// Precomputed genome-wide `Total_bases` for the 10 `read_distribution` groups.
    read_dist_bases: [u64; 10],
}

impl RseqcBedModel {
    pub fn from_bed12(records: &[Bed12Record]) -> Self {
        let mut infer_raw: HashMap<String, Vec<(u32, u32, u8)>> = HashMap::new();
        let mut inner_exons_raw: HashMap<String, Vec<(u32, u32)>> = HashMap::new();
        let mut inner_tx_raw: HashMap<String, Vec<(u32, u32, u32)>> = HashMap::new();
        let mut inner_seen_first: HashSet<String> = HashSet::new();

        let mut junc_starts: HashMap<String, HashSet<u32>> = HashMap::new();
        let mut junc_ends: HashMap<String, HashSet<u32>> = HashMap::new();
        let mut known_splice_pairs: HashMap<String, HashSet<(u32, u32)>> = HashMap::new();
        let mut bed_upper_chroms: HashSet<String> = HashSet::new();

        // Raw intervals for read_distribution per uppercased chrom: 10 buckets
        let mut rd_raw: HashMap<String, [Vec<(u32, u32)>; 10]> = HashMap::new();

        for (tx_idx, rec) in records.iter().enumerate() {
            let upper = rec.chrom.to_ascii_uppercase();
            bed_upper_chroms.insert(upper.clone());

            // 1. infer_experiment (exact-case chrom)
            infer_raw
                .entry(rec.chrom.clone())
                .or_default()
                .push((rec.tx_start, rec.tx_end, rec.strand));

            // 2. inner_distance transcript_ranges (UPSTREAM BUG: skip 1st BED12 record per upper chrom)
            if inner_seen_first.insert(upper.clone()) {
                // First record on this chromosome only creates the empty Intersecter!
                inner_tx_raw.entry(upper.clone()).or_default();
            } else {
                inner_tx_raw
                    .entry(upper.clone())
                    .or_default()
                    .push((rec.tx_start, rec.tx_end, tx_idx as u32));
            }

            let ex_vec = inner_exons_raw.entry(upper.clone()).or_default();
            let js = junc_starts.entry(upper.clone()).or_default();
            let je = junc_ends.entry(upper.clone()).or_default();
            let kp = known_splice_pairs.entry(upper.clone()).or_default();
            let rd = rd_raw.entry(upper).or_default();

            let mut prev_exon_end: Option<u32> = None;
            for (b, e) in rec.exons() {
                ex_vec.push((b, e));

                // Introns (gaps between consecutive exons)
                if let Some(pe) = prev_exon_end {
                    js.insert(pe);
                    je.insert(b);
                    kp.insert((pe, b));
                    if pe < b {
                        rd[3].push((pe, b));
                    }
                }
                prev_exon_end = Some(e);

                // read_distribution CDS / UTR exons
                if rec.cds_start != rec.cds_end {
                    // CDS
                    if e >= rec.cds_start && b <= rec.cds_end {
                        let cs = b.max(rec.cds_start);
                        let ce = e.min(rec.cds_end);
                        if cs < ce {
                            rd[0].push((cs, ce));
                        }
                    }
                    // UTR5 and UTR3
                    if rec.strand == b'+' {
                        if b < rec.cds_start {
                            rd[1].push((b, e.min(rec.cds_start)));
                        }
                        if e > rec.cds_end {
                            rd[2].push((b.max(rec.cds_end), e));
                        }
                    } else if rec.strand == b'-' {
                        if e > rec.cds_end {
                            rd[1].push((b.max(rec.cds_end), e));
                        }
                        if b < rec.cds_start {
                            rd[2].push((b, e.min(rec.cds_start)));
                        }
                    }
                }
            }

            // read_distribution upstream/downstream intergenic windows (1kb, 5kb, 10kb)
            if rec.strand == b'+' {
                for (slot, dist) in [(4usize, 1000u32), (5, 5000), (6, 10000)] {
                    let s = rec.tx_start.saturating_sub(dist);
                    if s < rec.tx_start {
                        rd[slot].push((s, rec.tx_start));
                    }
                }
                for (slot, dist) in [(7usize, 1000u32), (8, 5000), (9, 10000)] {
                    rd[slot].push((rec.tx_end, rec.tx_end.saturating_add(dist)));
                }
            } else if rec.strand == b'-' {
                for (slot, dist) in [(4usize, 1000u32), (5, 5000), (6, 10000)] {
                    rd[slot].push((rec.tx_end, rec.tx_end.saturating_add(dist)));
                }
                for (slot, dist) in [(7usize, 1000u32), (8, 5000), (9, 10000)] {
                    let s = rec.tx_start.saturating_sub(dist);
                    if s < rec.tx_start {
                        rd[slot].push((s, rec.tx_start));
                    }
                }
            }
        }

        let infer_trees = infer_raw
            .into_iter()
            .map(|(k, v)| (k, IntervalIndex::from_unsorted(v)))
            .collect();
        let inner_exons = inner_exons_raw
            .into_iter()
            .map(|(k, v)| (k, merge_intervals(v)))
            .collect();
        let inner_tx_trees = inner_tx_raw
            .into_iter()
            .map(|(k, v)| (k, IntervalIndex::from_unsorted(v)))
            .collect();

        // Purify read_distribution intervals per uppercased chrom and sum Total_bases.
        let mut read_dist_chroms = HashMap::with_capacity(rd_raw.len());
        let mut read_dist_bases = [0u64; 10];
        for (chrom, raw_sets) in rd_raw {
            let [r0, r1, r2, r3, r4, r5, r6, r7, r8, r9] = raw_sets;
            let cds_exon = merge_intervals(r0);
            let utr_5 = subtract_intervals(&merge_intervals(r1), &cds_exon);
            let utr_3 = subtract_intervals(&merge_intervals(r2), &cds_exon);
            let all_exons = union_intervals(&union_intervals(&cds_exon, &utr_5), &utr_3);
            let intron = subtract_intervals(&merge_intervals(r3), &all_exons);
            let all_genic = union_intervals(&all_exons, &intron);

            let up_1kb = subtract_intervals(&merge_intervals(r4), &all_genic);
            let up_5kb = subtract_intervals(&merge_intervals(r5), &all_genic);
            let up_10kb = subtract_intervals(&merge_intervals(r6), &all_genic);
            let down_1kb = subtract_intervals(&merge_intervals(r7), &all_genic);
            let down_5kb = subtract_intervals(&merge_intervals(r8), &all_genic);
            let down_10kb = subtract_intervals(&merge_intervals(r9), &all_genic);

            read_dist_bases[0] += total_bases(&cds_exon);
            read_dist_bases[1] += total_bases(&utr_5);
            read_dist_bases[2] += total_bases(&utr_3);
            read_dist_bases[3] += total_bases(&intron);
            read_dist_bases[4] += total_bases(&up_1kb);
            read_dist_bases[5] += total_bases(&up_5kb);
            read_dist_bases[6] += total_bases(&up_10kb);
            read_dist_bases[7] += total_bases(&down_1kb);
            read_dist_bases[8] += total_bases(&down_5kb);
            read_dist_bases[9] += total_bases(&down_10kb);

            read_dist_chroms.insert(
                chrom,
                ReadDistChrom {
                    cds_exon,
                    utr_5,
                    utr_3,
                    intron,
                    up_1kb,
                    up_5kb,
                    up_10kb,
                    down_1kb,
                    down_5kb,
                    down_10kb,
                },
            );
        }

        Self {
            infer_trees,
            inner_exons,
            inner_tx_trees,
            junc_starts,
            junc_ends,
            known_splice_pairs,
            bed_upper_chroms,
            read_dist_chroms,
            read_dist_bases,
        }
    }
}

// ---------------------------------------------------------------------------
// 128-bit collision-free sequence fingerprint for `read_duplication`
// ---------------------------------------------------------------------------

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// How often each read sequence occurs, over one share of the sequences. Together,
/// `of` shares count each sequence once.
pub struct SequenceCounts {
    counts: HashMap<(u64, u64), u32, BuildHasherDefault<Prehashed>>,
    share: u64,
    of: u64,
}

/// For keys that are hashes already.
#[derive(Default)]
struct Prehashed(u64);

impl Hasher for Prehashed {
    fn finish(&self) -> u64 {
        self.0
    }

    fn write(&mut self, _: &[u8]) {
        unreachable!("keys are pairs of u64")
    }

    fn write_u64(&mut self, hash: u64) {
        self.0 = self.0.rotate_left(32) ^ hash;
    }
}

impl SequenceCounts {
    fn new(share: usize, of: usize) -> Self {
        Self { counts: HashMap::default(), share: share as u64, of: of as u64 }
    }

    /// Count a read that `read_duplication` uses, if its sequence is in this share.
    #[inline]
    pub fn push_record(&mut self, rec: RecordView<'_>) {
        if !in_read_duplication(&rec) {
            return;
        }
        // A 128-bit fingerprint of the length and the packed bases.
        let n = rec.len();
        let mut packed = rec.packed_seq();
        let mut h1 = splitmix64(n as u64 ^ 0x243f_6a88_85a3_08d3);
        let mut h2 =
            splitmix64((n as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ 0x1319_8a2e_0370_7344);
        let mut first = true;
        while first || !packed.is_empty() {
            let (bytes, rest) = packed.split_at(packed.len().min(8));
            let mut word = [0; 8];
            word[..bytes.len()].copy_from_slice(bytes);
            if rest.is_empty() && n % 2 == 1 {
                // The low half of the last byte is not a base.
                word[bytes.len() - 1] &= 0xf0;
            }
            let word = u64::from_le_bytes(word);
            h1 = splitmix64(h1 ^ word);
            if first && h1 % self.of != self.share {
                return;
            }
            h2 = splitmix64(h2.rotate_left(17) ^ word.wrapping_mul(0xd6e8_feb8_6659_fd93));
            (first, packed) = (false, rest);
        }
        *self.counts.entry((h1, h2)).or_insert(0) += 1;
    }
}

/// Whether `read_duplication` counts a read. Duplicates and secondary alignments do count.
#[inline]
fn in_read_duplication(rec: &RecordView<'_>) -> bool {
    rec.flag() & 0x204 == 0 && rec.mapq() >= MAPQ_CUT && rec.ref_id() >= 0 && rec.pos() >= 0
}

// ---------------------------------------------------------------------------
// Streaming accumulator for all 7 RSeQC 5.0.4 tools
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum JunctionClass {
    Annotated,
    PartialNovel,
    CompleteNovel,
}

impl JunctionClass {
    fn label(self) -> &'static str {
        match self {
            Self::Annotated => "annotated",
            Self::PartialNovel => "partial_novel",
            Self::CompleteNovel => "complete_novel",
        }
    }

    fn rgb(self) -> &'static str {
        match self {
            Self::Annotated => "205,0,0",
            Self::PartialNovel => "0,205,0",
            Self::CompleteNovel => "0,0,205",
        }
    }
}

#[derive(Clone, Debug)]
pub struct JunctionRecord {
    pub tid: u32,
    pub start: u32,
    pub end: u32,
    pub count: u64,
    pub class: JunctionClass,
}

/// Configuration for the streaming RSeQC suite.
#[derive(Clone, Debug)]
pub struct RseqcConfig {
    pub sample_name: String,
    pub bam_basename: String,
    pub bed_basename: String,
    /// Whether to buffer per-pair lines for `<sample>.inner_distance.txt` (up to 1M lines).
    pub emit_inner_distance_txt: bool,
    /// CPython integer seed for the junction-occurrence shuffle.
    pub saturation_seed: i128,
}

/// Per-`tid` pre-resolved references into [`RseqcBedModel`] to avoid string hashing per read.
struct TidInfo {
    /// Display name for `junction.xls`: `UPPER.replace("CHR", "chr")`.
    junc_display_chrom: String,
    /// Exact-case chrom name (for `read_duplication` if needed).
    exact_chrom: String,
    /// Uppercased chrom name.
    upper_chrom: String,
    /// Whether uppercased chrom is in BED12 (for `junction_saturation`).
    in_bed: bool,
}

type PosDupKey = (u32, u32, Vec<(u32, u32)>);

/// Streaming single-pass RSeQC 5.0.4 accumulator.
pub struct RseqcAccumulator<'a> {
    cfg: RseqcConfig,
    model: &'a RseqcBedModel,
    tid_info: Vec<TidInfo>,

    // 1. bam_stat counters
    r_total: u64,
    r_qc_fail: u64,
    r_duplicate: u64,
    r_nonprimary: u64,
    r_unmap: u64,
    r_multiple_hit: u64,
    r_uniq_hit: u64,
    r_read1: u64,
    r_read2: u64,
    r_forward: u64,
    r_reverse: u64,
    r_non_splice: u64,
    r_splice: u64,
    r_proper_pair: u64,
    r_pair_diff_chrom: u64,

    // 2. infer_experiment
    infer_usable: u64,
    infer_p_total: u64,
    infer_p_spec1: u64,
    infer_p_spec2: u64,
    infer_s_total: u64,
    infer_s_spec1: u64,
    infer_s_spec2: u64,

    // 3. inner_distance
    inner_pair_num: u64,
    inner_hist: [u64; INNER_N_BINS],
    inner_txt: Vec<u8>,

    // 4 & 5. junction_annotation & junction_saturation
    junc_total_events: u64,
    junc_filtered_events: u64,
    junc_map: HashMap<(u32, u32, u32), usize>,
    junc_list: Vec<JunctionRecord>,
    saturation_occurrences: Option<HostBuf>,
    saturation_len: usize,

    // 6. read_distribution
    rd_total_reads: u64,
    rd_total_tags: u64,
    rd_unassign_tags: u64,
    rd_counts: [u64; 10],

    // 7. read_duplication
    /// `None` when the caller counts sequences in shares.
    sequences: Option<SequenceCounts>,
    seq_occ_hist: BTreeMap<u64, u64>,
    /// Coordinate-sorted streaming state for `posDup`.
    pos_cur_key: Option<(u32, u32)>,
    pos_cur_map: HashMap<Vec<(u32, u32)>, u64>,
    pos_occ_hist: BTreeMap<u64, u64>,
    /// Fallback full map if input BAM is not coordinate-sorted.
    pos_fallback: Option<HashMap<PosDupKey, u64>>,

    // Reusable per-read scratch buffers
    exons_buf: Vec<(u32, u32)>,
    introns_buf: Vec<(u32, u32)>,
    g1_buf: Vec<u32>,
    g2_buf: Vec<u32>,
}

impl<'a> RseqcAccumulator<'a> {
    pub fn new(cfg: RseqcConfig, model: &'a RseqcBedModel, chrom_names: &[String]) -> Self {
        let tid_info = chrom_names
            .iter()
            .map(|c| {
                let upper = c.to_ascii_uppercase();
                let junc_display = upper.replace("CHR", "chr");
                let in_bed = model.bed_upper_chroms.contains(&upper);
                TidInfo {
                    junc_display_chrom: junc_display,
                    exact_chrom: c.clone(),
                    upper_chrom: upper,
                    in_bed,
                }
            })
            .collect();

        Self {
            cfg,
            model,
            tid_info,
            r_total: 0,
            r_qc_fail: 0,
            r_duplicate: 0,
            r_nonprimary: 0,
            r_unmap: 0,
            r_multiple_hit: 0,
            r_uniq_hit: 0,
            r_read1: 0,
            r_read2: 0,
            r_forward: 0,
            r_reverse: 0,
            r_non_splice: 0,
            r_splice: 0,
            r_proper_pair: 0,
            r_pair_diff_chrom: 0,
            infer_usable: 0,
            infer_p_total: 0,
            infer_p_spec1: 0,
            infer_p_spec2: 0,
            infer_s_total: 0,
            infer_s_spec1: 0,
            infer_s_spec2: 0,
            inner_pair_num: 0,
            inner_hist: [0u64; INNER_N_BINS],
            inner_txt: Vec::new(),
            junc_total_events: 0,
            junc_filtered_events: 0,
            junc_map: HashMap::new(),
            junc_list: Vec::new(),
            saturation_occurrences: None,
            saturation_len: 0,
            rd_total_reads: 0,
            rd_total_tags: 0,
            rd_unassign_tags: 0,
            rd_counts: [0u64; 10],
            sequences: Some(SequenceCounts::new(0, 1)),
            seq_occ_hist: BTreeMap::new(),
            pos_cur_key: None,
            pos_cur_map: HashMap::new(),
            pos_occ_hist: BTreeMap::new(),
            pos_fallback: None,
            exons_buf: Vec::with_capacity(16),
            introns_buf: Vec::with_capacity(8),
            g1_buf: Vec::with_capacity(16),
            g2_buf: Vec::with_capacity(16),
        }
    }

    /// Count read sequences in `of` shares outside this accumulator. Show each share
    /// every record, then give it back through [`Self::add_sequences`].
    pub fn split_sequences(&mut self, of: usize) -> Vec<SequenceCounts> {
        self.sequences = None;
        (0..of).map(|share| SequenceCounts::new(share, of)).collect()
    }

    pub fn add_sequences(&mut self, sequences: SequenceCounts) {
        for &count in sequences.counts.values() {
            *self.seq_occ_hist.entry(u64::from(count)).or_insert(0) += 1;
        }
    }

    #[inline]
    fn flush_pos_dup_bucket(&mut self) {
        for &cnt in self.pos_cur_map.values() {
            *self.pos_occ_hist.entry(cnt).or_insert(0) += 1;
        }
        self.pos_cur_map.clear();
    }

    /// Consume one BAM record in coordinate order across all 7 RSeQC tools simultaneously.
    #[inline]
    pub fn push_record(&mut self, rec: RecordView<'_>) -> io::Result<()> {
        let flag = rec.flag();
        let is_qcfail = (flag & 0x200) != 0;
        let is_dup = (flag & 0x400) != 0;
        let is_sec = (flag & 0x100) != 0;
        let is_unmapped = (flag & 0x4) != 0;
        let mapq = rec.mapq();
        let tid = rec.ref_id();
        let pos = rec.pos();

        // ---- 1. bam_stat (cascading filter) ----
        self.r_total += 1;
        let pass_uniq = if is_qcfail {
            self.r_qc_fail += 1;
            false
        } else if is_dup {
            self.r_duplicate += 1;
            false
        } else if is_sec {
            self.r_nonprimary += 1;
            false
        } else if is_unmapped {
            self.r_unmap += 1;
            false
        } else if mapq < MAPQ_CUT {
            self.r_multiple_hit += 1;
            false
        } else {
            self.r_uniq_hit += 1;
            if (flag & 0x40) != 0 {
                self.r_read1 += 1;
            }
            if (flag & 0x80) != 0 {
                self.r_read2 += 1;
            }
            if (flag & 0x10) != 0 {
                self.r_reverse += 1;
            } else {
                self.r_forward += 1;
            }
            if (flag & 0x2) != 0 {
                self.r_proper_pair += 1;
                if tid != rec.mate_ref_id() {
                    self.r_pair_diff_chrom += 1;
                }
            }
            true
        };

        // Extract exons/introns lazily only when needed.
        let need_read_dist = !is_qcfail && !is_dup && !is_sec && !is_unmapped && tid >= 0 && pos >= 0;
        let need_read_dup = in_read_duplication(&rec);

        let mut have_exons = false;
        let mut have_introns = false;

        if pass_uniq {
            if pos >= 0 {
                fetch_intron(pos as u32, rec.cigar(), &mut self.introns_buf);
                have_introns = true;
            } else {
                self.introns_buf.clear();
            }
            if self.introns_buf.is_empty() {
                self.r_non_splice += 1;
            } else {
                self.r_splice += 1;
            }
        }

        // ---- 7. read_duplication (mapped & !qcfail & mapq >= 30; includes dup & sec!) ----
        if need_read_dup {
            if let Some(sequences) = &mut self.sequences {
                sequences.push_record(rec);
            }

            fetch_exon(pos as u32, rec.cigar(), &mut self.exons_buf);
            have_exons = true;

            let key_pos = (tid as u32, pos as u32);
            if let Some(ref mut fb) = self.pos_fallback {
                *fb.entry((key_pos.0, key_pos.1, self.exons_buf.clone()))
                    .or_insert(0) += 1;
            } else {
                match self.pos_cur_key {
                    None => {
                        self.pos_cur_key = Some(key_pos);
                        *self.pos_cur_map.entry(self.exons_buf.clone()).or_insert(0) += 1;
                    }
                    Some(prev) if prev == key_pos => {
                        if let Some(cnt) = self.pos_cur_map.get_mut(&self.exons_buf) {
                            *cnt += 1;
                        } else {
                            self.pos_cur_map.insert(self.exons_buf.clone(), 1);
                        }
                    }
                    Some(prev) if key_pos > prev => {
                        self.flush_pos_dup_bucket();
                        self.pos_cur_key = Some(key_pos);
                        self.pos_cur_map.insert(self.exons_buf.clone(), 1);
                    }
                    Some(_) => {
                        // Unsorted input fallback: migrate existing counts into full map.
                        // (Never triggered on coordinate-sorted BAMs.)
                        let mut fb: HashMap<PosDupKey, u64> = HashMap::new();
                        if let Some((pt, pp)) = self.pos_cur_key.take() {
                            for (blocks, cnt) in self.pos_cur_map.drain() {
                                fb.insert((pt, pp, blocks), cnt);
                            }
                        }
                        *fb.entry((key_pos.0, key_pos.1, self.exons_buf.clone()))
                            .or_insert(0) += 1;
                        self.pos_fallback = Some(fb);
                    }
                }
            }
        }

        // ---- 6. read_distribution (!qcfail & !dup & !sec & mapped; ANY mapq) ----
        if need_read_dist {
            self.rd_total_reads += 1;
            if !have_exons {
                fetch_exon(pos as u32, rec.cigar(), &mut self.exons_buf);
                have_exons = true;
            }
            self.rd_total_tags += self.exons_buf.len() as u64;
            let upper = &self.tid_info[tid as usize].upper_chrom;
            if let Some(rdc) = self.model.read_dist_chroms.get(upper) {
                for &(ex_st, ex_end) in &self.exons_buf {
                    let mid = ex_st + (ex_end - ex_st) / 2;
                    if contains_open(&rdc.cds_exon, mid) {
                        self.rd_counts[0] += 1;
                        continue;
                    }
                    let in_u5 = contains_open(&rdc.utr_5, mid);
                    let in_u3 = contains_open(&rdc.utr_3, mid);
                    if in_u5 && !in_u3 {
                        self.rd_counts[1] += 1;
                        continue;
                    }
                    if in_u3 && !in_u5 {
                        self.rd_counts[2] += 1;
                        continue;
                    }
                    if in_u5 && in_u3 {
                        self.rd_unassign_tags += 1;
                        continue;
                    }
                    if contains_open(&rdc.intron, mid) {
                        self.rd_counts[3] += 1;
                        continue;
                    }
                    let in_up10 = contains_open(&rdc.up_10kb, mid);
                    let in_dn10 = contains_open(&rdc.down_10kb, mid);
                    if in_up10 && in_dn10 {
                        self.rd_unassign_tags += 1;
                        continue;
                    }
                    if contains_open(&rdc.up_1kb, mid) {
                        self.rd_counts[4] += 1;
                        self.rd_counts[5] += 1;
                        self.rd_counts[6] += 1;
                        continue;
                    }
                    if contains_open(&rdc.up_5kb, mid) {
                        self.rd_counts[5] += 1;
                        self.rd_counts[6] += 1;
                        continue;
                    }
                    if in_up10 {
                        self.rd_counts[6] += 1;
                        continue;
                    }
                    if contains_open(&rdc.down_1kb, mid) {
                        self.rd_counts[7] += 1;
                        self.rd_counts[8] += 1;
                        self.rd_counts[9] += 1;
                        continue;
                    }
                    if contains_open(&rdc.down_5kb, mid) {
                        self.rd_counts[8] += 1;
                        self.rd_counts[9] += 1;
                        continue;
                    }
                    if in_dn10 {
                        self.rd_counts[9] += 1;
                        continue;
                    }
                    self.rd_unassign_tags += 1;
                }
            } else {
                self.rd_unassign_tags += self.exons_buf.len() as u64;
            }
        }

        if !pass_uniq || tid < 0 || pos < 0 {
            return Ok(());
        }
        let tid_u = tid as usize;
        let pos_u = pos as u32;

        // ---- 2. infer_experiment (first 200,000 usable reads) ----
        if self.infer_usable < INFER_SAMPLE_SIZE {
            let exact = &self.tid_info[tid_u].exact_chrom;
            if let Some(tree) = self.model.infer_trees.get(exact) {
                let read_end = pos_u + cigar_qlen(rec.cigar());
                let mut has_plus = false;
                let mut has_minus = false;
                tree.find(pos_u, read_end, |st| {
                    if st == b'+' {
                        has_plus = true;
                    } else if st == b'-' {
                        has_minus = true;
                    }
                });
                if has_plus || has_minus {
                    self.infer_usable += 1;
                    let is_paired = (flag & 0x1) != 0;
                    let map_rev = (flag & 0x10) != 0;
                    if is_paired {
                        self.infer_p_total += 1;
                        if has_plus ^ has_minus {
                            let is_r1 = (flag & 0x40) != 0;
                            let is_r2 = (flag & 0x80) != 0;
                            let gene_minus = has_minus;
                            if (is_r1 && (map_rev == gene_minus))
                                || (is_r2 && (map_rev != gene_minus))
                            {
                                self.infer_p_spec1 += 1;
                            } else if (is_r1 && (map_rev != gene_minus))
                                || (is_r2 && (map_rev == gene_minus))
                            {
                                self.infer_p_spec2 += 1;
                            }
                        }
                    } else {
                        self.infer_s_total += 1;
                        if has_plus ^ has_minus {
                            let gene_minus = has_minus;
                            if map_rev == gene_minus {
                                self.infer_s_spec1 += 1;
                            } else {
                                self.infer_s_spec2 += 1;
                            }
                        }
                    }
                }
            }
        }

        // ---- 3. inner_distance (first 1,000,000 leftmost mapped pairs) ----
        if self.inner_pair_num < INNER_SAMPLE_SIZE
            && (flag & 0x1) != 0
            && (flag & 0x8) == 0
        {
            let mpos = rec.mate_pos();
            let take_mate = mpos > pos || (mpos == pos && (flag & 0x40) == 0);
            if take_mate {
                self.inner_pair_num += 1;
                let rnext = rec.mate_ref_id();
                if tid != rnext {
                    if self.cfg.emit_inner_distance_txt {
                        self.inner_txt.extend_from_slice(rec.read_name());
                        self.inner_txt.extend_from_slice(b"\tNA\tsameChrom=No\n");
                    }
                } else {
                    let read1_start = pos_u;
                    let read2_start = mpos as u32;
                    let splice_intron_size: u32 = self
                        .introns_buf
                        .iter()
                        .map(|&(s, e)| e - s)
                        .sum();
                    let read1_end = read1_start + cigar_qlen(rec.cigar()) + splice_intron_size;
                    let raw_dist: i64 = if read2_start >= read1_end {
                        (read2_start - read1_end) as i64
                    } else {
                        if !have_exons {
                            fetch_exon(read1_start, rec.cigar(), &mut self.exons_buf);
                        }
                        let mut ov: u32 = 0;
                        for &(ex_st, ex_end) in &self.exons_buf {
                            let lo = (ex_st + 1).max(read2_start + 1);
                            let hi = ex_end.min(read1_end);
                            if hi >= lo {
                                ov += hi - lo + 1;
                            }
                        }
                        -(ov as i64)
                    };

                    let upper = &self.tid_info[tid_u].upper_chrom;
                    let mut same_tx = false;
                    if let Some(tree) = self.model.inner_tx_trees.get(upper) {
                        self.g1_buf.clear();
                        self.g2_buf.clear();
                        if read1_end > 0 {
                            tree.find(read1_end - 1, read1_end, |id| self.g1_buf.push(id));
                        }
                        if !self.g1_buf.is_empty() {
                            tree.find(read2_start, read2_start + 1, |id| self.g2_buf.push(id));
                            'outer: for &a in &self.g1_buf {
                                for &b in &self.g2_buf {
                                    if a == b {
                                        same_tx = true;
                                        break 'outer;
                                    }
                                }
                            }
                        }
                    }

                    let (final_dist, tag): (i64, &[u8]) = if !same_tx {
                        (raw_dist, b"sameTranscript=No,dist=genomic\n")
                    } else if raw_dist > 0 {
                        if let Some(exons) = self.model.inner_exons.get(upper) {
                            let size = overlap_bases(exons, read1_end, read2_start) as i64;
                            if size == raw_dist {
                                (size, b"sameTranscript=Yes,sameExon=Yes,dist=mRNA\n")
                            } else if size > 0 {
                                (size, b"sameTranscript=Yes,sameExon=No,dist=mRNA\n")
                            } else {
                                (raw_dist, b"sameTranscript=Yes,nonExonic=Yes,dist=genomic\n")
                            }
                        } else {
                            // Upstream quirk: missing trailing newline for unknownChromosome
                            (raw_dist, b"unknownChromosome,dist=genomic")
                        }
                    } else {
                        (raw_dist, b"readPairOverlap\n")
                    };

                    if self.cfg.emit_inner_distance_txt {
                        self.inner_txt.extend_from_slice(rec.read_name());
                        self.inner_txt.push(b'\t');
                        let _ = write!(&mut self.inner_txt, "{final_dist}\t");
                        self.inner_txt.extend_from_slice(tag);
                    }
                    if final_dist > INNER_LOW_BOUND && final_dist <= INNER_UP_BOUND {
                        let bin = ((final_dist - INNER_LOW_BOUND - 1) / INNER_STEP) as usize;
                        self.inner_hist[bin] += 1;
                    }
                }
            }
        }

        // ---- 4 & 5. junction_annotation & junction_saturation ----
        if have_introns && !self.introns_buf.is_empty() {
            let tid_key = tid as u32;
            let upper = &self.tid_info[tid_u].upper_chrom;
            let starts_set = self.model.junc_starts.get(upper);
            let ends_set = self.model.junc_ends.get(upper);

            for &(i_st, i_end) in &self.introns_buf {
                self.junc_total_events += 1;
                if i_end - i_st < MIN_INTRON {
                    self.junc_filtered_events += 1;
                    continue;
                }
                let key = (tid_key, i_st, i_end);
                let idx = if let Some(&idx) = self.junc_map.get(&key) {
                    self.junc_list[idx].count += 1;
                    idx
                } else {
                    let has_st = starts_set.is_some_and(|s| s.contains(&i_st));
                    let has_en = ends_set.is_some_and(|s| s.contains(&i_end));
                    let class = match (has_st, has_en) {
                        (true, true) => JunctionClass::Annotated,
                        (false, false) => JunctionClass::CompleteNovel,
                        _ => JunctionClass::PartialNovel,
                    };
                    let idx = self.junc_list.len();
                    self.junc_map.insert(key, idx);
                    self.junc_list.push(JunctionRecord {
                        tid: tid_key,
                        start: i_st,
                        end: i_end,
                        count: 1,
                        class,
                    });
                    idx
                };
                if self.tid_info[tid_u].in_bed {
                    // SAM.py appends an occurrence per intron in BAM record and CIGAR order.
                    let id = u32::try_from(idx)
                        .map_err(|_| io::Error::other("too many splice junctions"))?;
                    push_occurrence(&mut self.saturation_occurrences, self.saturation_len, id)?;
                    self.saturation_len += 1;
                }
            }
        }
        Ok(())
    }

    /// Finalize all 7 RSeQC 5.0.4 tool outputs into memory.
    pub fn finish(mut self) -> io::Result<RseqcOutputs> {
        // Flush final pos_dup bucket
        if let Some(fb) = self.pos_fallback.take() {
            for &cnt in fb.values() {
                *self.pos_occ_hist.entry(cnt).or_insert(0) += 1;
            }
        } else {
            self.flush_pos_dup_bucket();
        }

        if let Some(sequences) = self.sequences.take() {
            self.add_sequences(sequences);
        }

        let bam_stat_txt = self.format_bam_stat();
        let infer_experiment_txt = self.format_infer_experiment();
        let inner_distance_freq_txt = self.format_inner_distance_freq();
        let inner_distance_mean_txt = self.format_inner_distance_mean();
        let inner_distance_plot_r = self.format_inner_distance_plot_r();
        let (
            junction_annotation_log,
            junction_xls,
            junction_bed,
            junction_interact_bed,
            junction_plot_r,
        ) = self.format_junction_annotation();
        let junction_saturation = self.junction_saturation();
        let read_distribution_txt = self.format_read_distribution();
        let pos_dup_rate_xls = format_dup_rate_xls(&self.pos_occ_hist);
        let seq_dup_rate_xls = format_dup_rate_xls(&self.seq_occ_hist);
        let dup_rate_plot_r = format_dup_rate_plot_r(&self.cfg.sample_name, &self.seq_occ_hist, &self.pos_occ_hist);

        Ok(RseqcOutputs {
            bam_stat_txt,
            infer_experiment_txt,
            inner_distance_txt: self.inner_txt,
            inner_distance_freq_txt,
            inner_distance_mean_txt,
            inner_distance_plot_r,
            junction_annotation_log,
            junction_xls,
            junction_bed,
            junction_interact_bed,
            junction_plot_r,
            junction_saturation,
            read_distribution_txt,
            pos_dup_rate_xls,
            seq_dup_rate_xls,
            dup_rate_plot_r,
        })
    }

    fn junction_saturation(&mut self) -> [SaturationPoint; 20] {
        let mut ids = HashMap::new();
        let mut known = Vec::new();
        let mut canonical_ids = Vec::with_capacity(self.junc_list.len());
        for j in &self.junc_list {
            let tid = &self.tid_info[j.tid as usize];
            if !tid.in_bed {
                canonical_ids.push(0);
                continue;
            }
            let pair = (j.start, j.end);
            // The reference uppercases contig names before deduplicating sites.
            let id = *ids.entry((&tid.upper_chrom, pair)).or_insert_with(|| {
                let is_known = self
                    .model
                    .known_splice_pairs
                    .get(&tid.upper_chrom)
                    .is_some_and(|pairs| pairs.contains(&pair));
                known.push(is_known);
                (known.len() - 1) as u32
            });
            canonical_ids.push(id);
        }
        let occurrences = self.saturation_occurrences.as_mut().map_or(&mut [][..], |buffer| {
            &mut buffer.as_u32s_mut()[..self.saturation_len]
        });
        for id in occurrences.iter_mut() {
            *id = canonical_ids[*id as usize];
        }
        sample_junctions(occurrences, &known, self.cfg.saturation_seed)
    }

    fn format_bam_stat(&self) -> String {
        let mut s = String::with_capacity(1024);
        s.push_str("\n#==================================================\n");
        s.push_str("#All numbers are READ count\n");
        s.push_str("#==================================================\n\n");
        let _ = writeln!(s, "{:<40}{}", "Total records:", self.r_total);
        s.push('\n');
        let _ = writeln!(s, "{:<40}{}", "QC failed:", self.r_qc_fail);
        let _ = writeln!(s, "{:<40}{}", "Optical/PCR duplicate:", self.r_duplicate);
        let _ = writeln!(s, "{:<40}{}", "Non primary hits", self.r_nonprimary);
        let _ = writeln!(s, "{:<40}{}", "Unmapped reads:", self.r_unmap);
        let _ = writeln!(
            s,
            "{:<40}{}",
            "mapq < mapq_cut (non-unique):", self.r_multiple_hit
        );
        s.push('\n');
        let _ = writeln!(
            s,
            "{:<40}{}",
            "mapq >= mapq_cut (unique):", self.r_uniq_hit
        );
        let _ = writeln!(s, "{:<40}{}", "Read-1:", self.r_read1);
        let _ = writeln!(s, "{:<40}{}", "Read-2:", self.r_read2);
        let _ = writeln!(s, "{:<40}{}", "Reads map to '+':", self.r_forward);
        let _ = writeln!(s, "{:<40}{}", "Reads map to '-':", self.r_reverse);
        let _ = writeln!(s, "{:<40}{}", "Non-splice reads:", self.r_non_splice);
        let _ = writeln!(s, "{:<40}{}", "Splice reads:", self.r_splice);
        let _ = writeln!(
            s,
            "{:<40}{}",
            "Reads mapped in proper pairs:", self.r_proper_pair
        );
        let _ = writeln!(
            s,
            "{:<40}{}",
            "Proper-paired reads map to different chrom:", self.r_pair_diff_chrom
        );
        s
    }

    fn format_infer_experiment(&self) -> String {
        let mut s = String::with_capacity(256);
        s.push_str("\n\n");
        if self.infer_p_total >= self.infer_s_total && self.infer_p_total > 0 {
            let tot = self.infer_p_total as f64;
            let spec1 = self.infer_p_spec1 as f64 / tot;
            let spec2 = self.infer_p_spec2 as f64 / tot;
            let other = (1.0 - spec1 - spec2).max(0.0);
            s.push_str("This is PairEnd Data\n");
            let _ = writeln!(
                s,
                "Fraction of reads failed to determine: {}",
                format_py_f4(other)
            );
            let _ = writeln!(
                s,
                "Fraction of reads explained by \"1++,1--,2+-,2-+\": {}",
                format_py_f4(spec1)
            );
            let _ = writeln!(
                s,
                "Fraction of reads explained by \"1+-,1-+,2++,2--\": {}",
                format_py_f4(spec2)
            );
        } else if self.infer_s_total > 0 {
            let tot = self.infer_s_total as f64;
            let spec1 = self.infer_s_spec1 as f64 / tot;
            let spec2 = self.infer_s_spec2 as f64 / tot;
            let other = (1.0 - spec1 - spec2).max(0.0);
            s.push_str("This is SingleEnd Data\n");
            let _ = writeln!(
                s,
                "Fraction of reads failed to determine: {}",
                format_py_f4(other)
            );
            let _ = writeln!(
                s,
                "Fraction of reads explained by \"++,--\": {}",
                format_py_f4(spec1)
            );
            let _ = writeln!(
                s,
                "Fraction of reads explained by \"+-,-+\": {}",
                format_py_f4(spec2)
            );
        } else {
            s.push_str("Unknown Data type\n");
        }
        s
    }

    fn format_inner_distance_freq(&self) -> String {
        let mut s = String::with_capacity(2048);
        for (i, &count) in self.inner_hist.iter().enumerate() {
            let st = INNER_LOW_BOUND + (i as i64) * INNER_STEP;
            let en = st + INNER_STEP;
            let _ = writeln!(s, "{st}\t{en}\t{count}");
        }
        s
    }

    fn format_inner_distance_mean(&self) -> String {
        let total: u64 = self.inner_hist.iter().sum();
        let (mean, median, sd) = if total == 0 {
            (f64::NAN, f64::NAN, f64::NAN)
        } else {
            let n_f = total as f64;
            // R's `mean(fragsize)` and `sd(fragsize)` accumulate in `LDOUBLE` (`float128` on
            // aarch64 Linux). Using 106-bit `DoubleDouble` matches `LDOUBLE` to all 53 f64 bits.
            let mut sum = DoubleDouble::ZERO;
            for (i, &c) in self.inner_hist.iter().enumerate() {
                if c == 0 {
                    continue;
                }
                let m = (INNER_LOW_BOUND as f64) + (i as f64) * (INNER_STEP as f64) + 2.5;
                sum = sum + DoubleDouble::from_f64(m) * DoubleDouble::from_f64(c as f64);
            }
            let mean_dd = sum.div_f64(n_f);
            let mean = mean_dd.to_f64();

            let sd = if total < 2 {
                f64::NAN
            } else {
                let mut ss = DoubleDouble::ZERO;
                for (i, &c) in self.inner_hist.iter().enumerate() {
                    if c == 0 {
                        continue;
                    }
                    let m = (INNER_LOW_BOUND as f64) + (i as f64) * (INNER_STEP as f64) + 2.5;
                    let d = DoubleDouble::from_f64(m) - mean_dd;
                    let term = d * d * DoubleDouble::from_f64(c as f64);
                    ss = ss + term;
                }
                ss.div_f64(n_f - 1.0).sqrt().to_f64()
            };

            let nth_val = |target: u64| -> f64 {
                let mut acc = 0u64;
                for (i, &c) in self.inner_hist.iter().enumerate() {
                    acc += c;
                    if acc > target {
                        return (INNER_LOW_BOUND as f64) + (i as f64) * (INNER_STEP as f64) + 2.5;
                    }
                }
                0.0
            };
            let median = if total % 2 == 1 {
                nth_val(total / 2)
            } else {
                0.5 * (nth_val(total / 2 - 1) + nth_val(total / 2))
            };
            (mean, median, sd)
        };

        format!(
            "Name\tMean\tMedian\tsd\n{}\t{}\t{}\t{}\n",
            self.cfg.sample_name,
            format_r_double(mean),
            format_r_double(median),
            format_r_double(sd)
        )
    }

    fn format_inner_distance_plot_r(&self) -> String {
        let mids: Vec<String> = (0..INNER_N_BINS)
            .map(|i| {
                let m = (INNER_LOW_BOUND as f64) + (i as f64) * (INNER_STEP as f64) + 2.5;
                format!("{m:.1}")
            })
            .collect();
        let times: Vec<String> = self.inner_hist.iter().map(|c| c.to_string()).collect();
        let name = &self.cfg.sample_name;
        format!(
            "out_file = '{name}'\n\
             pdf('{name}.inner_distance_plot.pdf')\n\
             fragsize=rep(c({}),times=c({}))\n\
             frag_sd = sd(fragsize)\n\
             frag_mean = mean(fragsize)\n\
             frag_median = median(fragsize)\n\
             write(x=c(\"Name\",\"Mean\",\"Median\",\"sd\"), sep=\"\t\", file=stdout(),ncolumns=4)\n\
             write(c(out_file,frag_mean,frag_median,frag_sd),sep=\"\t\", file=stdout(),ncolumns=4)\n\
             hist(fragsize,probability=T,breaks=100,xlab=\"mRNA insert size (bp)\",main=paste(c(\"Mean=\",frag_mean,\";\",\"SD=\",frag_sd),collapse=\"\"),border=\"blue\")\n\
             lines(density(fragsize,bw=10),col='red')\n\
             dev.off()\n",
            mids.join(","),
            times.join(",")
        )
    }

    fn format_junction_annotation(&self) -> (String, String, String, String, String) {
        let mut known_events = 0u64;
        let mut partial_events = 0u64;
        let mut novel_events = 0u64;
        let mut known_juncs = 0u64;
        let mut partial_juncs = 0u64;
        let mut novel_juncs = 0u64;

        let mut xls = String::with_capacity(self.junc_list.len() * 48 + 64);
        xls.push_str("chrom\tintron_st(0-based)\tintron_end(1-based)\tread_count\tannotation\n");

        let mut bed = String::with_capacity(self.junc_list.len() * 72);
        let mut interact = String::with_capacity(self.junc_list.len() * 140 + 160);
        let _ = writeln!(
            interact,
            "track type=interact name=\"Splice junctions\" description=\"Splice junctions detected from {}\" maxHeightPixels=200:200:50 visibility=full",
            self.cfg.bam_basename
        );

        for j in &self.junc_list {
            match j.class {
                JunctionClass::Annotated => {
                    known_events += j.count;
                    known_juncs += 1;
                }
                JunctionClass::PartialNovel => {
                    partial_events += j.count;
                    partial_juncs += 1;
                }
                JunctionClass::CompleteNovel => {
                    novel_events += j.count;
                    novel_juncs += 1;
                }
            }
            let chrom = &self.tid_info[j.tid as usize].junc_display_chrom;
            let label = j.class.label();
            let rgb = j.class.rgb();

            // Quirk: literal space before `{label}` after 4th tab!
            let _ = writeln!(xls, "{chrom}\t{}\t{}\t{}\t {label}", j.start, j.end, j.count);

            let start = j.start - 1;
            let end = j.end + 1;
            let rel_end = end - 1 - start;
            let _ = writeln!(
                bed,
                "{chrom}\t{start}\t{end}\t{label}\t{}\t.\t{start}\t{end}\t{rgb}\t2\t1,1\t0,{rel_end}",
                j.count
            );

            let src_end = start + 1;
            let tgt_start = end - 1;
            let _ = writeln!(
                interact,
                "{chrom}\t{start}\t{end}\t{chrom}:{start}-{end}_{label}\t{}\t{}.0\tRNAseq_junction\t{rgb}\t{chrom}\t{start}\t{src_end}\t{chrom}:{start}-{src_end}\t.\t{chrom}\t{tgt_start}\t{end}\t{chrom}:{tgt_start}-{end}\t.",
                j.count, j.count
            );
        }

        let total_juncs = self.junc_list.len() as u64;
        let log = format!(
            "Reading reference bed file:  {}  ...  Done\n\
             Load BAM file ...  Done\n\
             \n\
             ===================================================================\n\
             Total splicing  Events:\t{}\n\
             Known Splicing Events:\t{known_events}\n\
             Partial Novel Splicing Events:\t{partial_events}\n\
             Novel Splicing Events:\t{novel_events}\n\
             Filtered Splicing Events:\t{}\n\
             \n\
             Total splicing  Junctions:\t{total_juncs}\n\
             Known Splicing Junctions:\t{known_juncs}\n\
             Partial Novel Splicing Junctions:\t{partial_juncs}\n\
             Novel Splicing Junctions:\t{novel_juncs}\n\
             \n\
             ===================================================================\n\
             Create BED file ...\n\
             Create Interact file ...\n",
            self.cfg.bed_basename, self.junc_total_events, self.junc_filtered_events
        );

        let te = (self.junc_total_events.max(1)) as f64;
        let tj = (total_juncs.max(1)) as f64;
        let pe = partial_events as f64 * 100.0 / te;
        let ne = novel_events as f64 * 100.0 / te;
        let ke = known_events as f64 * 100.0 / te;
        let pj = partial_juncs as f64 * 100.0 / tj;
        let nj = novel_juncs as f64 * 100.0 / tj;
        let kj = known_juncs as f64 * 100.0 / tj;
        let name = &self.cfg.sample_name;
        let plot_r = format!(
            "pdf(\"{name}.splice_events.pdf\")\n\
             events=c({pe},{ne},{ke})\n\
             pie(events,col=c(2,3,4),init.angle=30,angle=c(60,120,150),density=c(70,70,70),main=\"splicing events\",labels=c(\"partial_novel {}%\",\"complete_novel {}%\",\"known {}%\"))\n\
             dev.off()\n\
             pdf(\"{name}.splice_junction.pdf\")\n\
             junction=c({pj},{nj},{kj})\n\
             pie(junction,col=c(2,3,4),init.angle=30,angle=c(60,120,150),density=c(70,70,70),main=\"splicing junctions\",labels=c(\"partial_novel {}%\",\"complete_novel {}%\",\"known {}%\"))\n\
             dev.off()\n",
            py_round(pe),
            py_round(ne),
            py_round(ke),
            py_round(pj),
            py_round(nj),
            py_round(kj),
        );

        (log, xls, bed, interact, plot_r)
    }

    fn format_read_distribution(&self) -> String {
        const LABELS: [&str; 10] = [
            "CDS_Exons",
            "5'UTR_Exons",
            "3'UTR_Exons",
            "Introns",
            "TSS_up_1kb",
            "TSS_up_5kb",
            "TSS_up_10kb",
            "TES_down_1kb",
            "TES_down_5kb",
            "TES_down_10kb",
        ];
        let assigned = self.rd_total_tags.saturating_sub(self.rd_unassign_tags);
        let div = "=".repeat(69);
        let mut s = String::with_capacity(1200);
        let _ = writeln!(s, "{:<30}{}", "Total Reads", self.rd_total_reads);
        let _ = writeln!(s, "{:<30}{}", "Total Tags", self.rd_total_tags);
        let _ = writeln!(s, "{:<30}{}", "Total Assigned Tags", assigned);
        let _ = writeln!(s, "{div}");
        let _ = writeln!(
            s,
            "{:<20}{:<20}{:<20}{:<20}",
            "Group", "Total_bases", "Tag_count", "Tags/Kb"
        );
        for i in 0..10 {
            let bases = self.model.read_dist_bases[i];
            let tags = self.rd_counts[i];
            let tags_per_kb = (tags as f64) * 1000.0 / ((bases + 1) as f64);
            let _ = writeln!(
                s,
                "{:<20}{:<20}{:<20}{:<18}",
                LABELS[i],
                bases,
                tags,
                format_py_f2(tags_per_kb)
            );
        }
        let _ = writeln!(s, "{div}");
        s
    }
}

fn format_dup_rate_xls(hist: &BTreeMap<u64, u64>) -> String {
    let mut s = String::with_capacity(hist.len() * 16 + 32);
    s.push_str("Occurrence\tUniqReadNumber\n");
    for (&occ, &uniq) in hist {
        let _ = writeln!(s, "{occ}\t{uniq}");
    }
    s
}

fn format_dup_rate_plot_r(
    sample: &str,
    seq_hist: &BTreeMap<u64, u64>,
    pos_hist: &BTreeMap<u64, u64>,
) -> String {
    let join_keys = |h: &BTreeMap<u64, u64>| -> String {
        h.keys()
            .map(|k| k.to_string())
            .collect::<Vec<_>>()
            .join(",")
    };
    let join_vals = |h: &BTreeMap<u64, u64>| -> String {
        h.values()
            .map(|v| v.to_string())
            .collect::<Vec<_>>()
            .join(",")
    };
    format!(
        "pdf('{sample}.DupRate_plot.pdf')\n\
         par(mar=c(5,4,4,5),las=0)\n\
         seq_occ=c({})\n\
         seq_uniqRead=c({})\n\
         pos_occ=c({})\n\
         pos_uniqRead=c({})\n\
         plot(pos_occ,log10(pos_uniqRead),ylab='Number of Reads (log10)',xlab='Occurrence of read',pch=4,cex=0.8,col='blue',xlim=c(1,500),yaxt='n')\n\
         points(seq_occ,log10(seq_uniqRead),pch=20,cex=0.8,col='red')\n\
         ym=floor(max(log10(pos_uniqRead)))\n\
         legend(300,ym,legend=c('Sequence-based','Mapping-based'),col=c('blue','red'),pch=c(4,20))\n\
         axis(side=2,at=0:ym,labels=0:ym)\n\
         axis(side=4,at=c(log10(pos_uniqRead[1]),log10(pos_uniqRead[2]),log10(pos_uniqRead[3]),log10(pos_uniqRead[4])), labels=c(round(pos_uniqRead[1]*100/sum(pos_uniqRead*pos_occ)),round(pos_uniqRead[2]*100/sum(pos_uniqRead*pos_occ)),round(pos_uniqRead[3]*100/sum(pos_uniqRead*pos_occ)),round(pos_uniqRead[4]*100/sum(pos_uniqRead*pos_occ))))\n\
         mtext(4, text = \"Reads %\", line = 2)\n\
         dev.off()\n",
        join_keys(seq_hist),
        join_vals(seq_hist),
        join_keys(pos_hist),
        join_vals(pos_hist)
    )
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SaturationPoint {
    pub percent: u32,
    pub known: u64,
    pub all: u64,
    pub novel: u64,
}

fn push_occurrence(buffer: &mut Option<HostBuf>, len: usize, id: u32) -> io::Result<()> {
    let capacity = buffer.as_ref().map_or(0, |buf| buf.as_u32s().len());
    if len == capacity {
        let bytes = capacity.checked_mul(2 * size_of::<u32>())
            .ok_or_else(|| io::Error::other("too many splice junction occurrences"))?;
        let mut grown = HostBuf::new(bytes.max(4096))?;
        grown.set_label("RSeQC junction occurrences");
        if let Some(previous) = buffer.take() {
            grown.as_mut_slice()[..previous.len()].copy_from_slice(previous.as_slice());
        }
        *buffer = Some(grown);
    }
    buffer.as_mut().unwrap().as_u32s_mut()[len] = id;
    Ok(())
}

fn sample_junctions(occurrences: &mut [u32], sites: &[bool], seed: i128) -> [SaturationPoint; 20] {
    let mut rng = PythonRandom::new(seed);
    for i in (1..occurrences.len()).rev() {
        occurrences.swap(i, rng.below(i + 1));
    }
    let mut seen = vec![false; sites.len()];
    let (mut start, mut known, mut all) = (0, 0, 0);
    std::array::from_fn(|i| {
        let percent = (i as u32 + 1) * 5;
        let end = (occurrences.len() as f64 * (f64::from(percent) / 100.0)) as usize;
        for &id in &occurrences[start..end] {
            let id = id as usize;
            if !seen[id] {
                seen[id] = true;
                all += 1;
                known += u64::from(sites[id]);
            }
        }
        start = end;
        SaturationPoint {
            percent,
            known,
            all,
            novel: all - known,
        }
    })
}

// CPython 3.13.15 Modules/_randommodule.c (integer seed and MT19937 words)
// and Lib/random.py (shuffle and _randbelow_with_getrandbits).
struct PythonRandom {
    state: [u32; 624],
    next: usize,
}

impl PythonRandom {
    fn new(seed: i128) -> Self {
        // CPython takes the absolute value and seeds with little-endian words.
        let seed = seed.unsigned_abs();
        let words: [u32; 4] = std::array::from_fn(|i| (seed >> (32 * i)) as u32);
        let count = (u128::BITS - seed.leading_zeros()).div_ceil(32).max(1) as usize;
        let mut state = [0u32; 624];
        state[0] = 19_650_218;
        for i in 1..state.len() {
            let prev = state[i - 1];
            state[i] = 1_812_433_253u32.wrapping_mul(prev ^ (prev >> 30)).wrapping_add(i as u32);
        }
        let mut i = 1;
        for j in (0..count).cycle().take(state.len()) {
            let prev = state[i - 1];
            state[i] = (state[i] ^ (prev ^ (prev >> 30)).wrapping_mul(1_664_525))
                .wrapping_add(words[j])
                .wrapping_add(j as u32);
            i += 1;
            if i == state.len() {
                state[0] = state[i - 1];
                i = 1;
            }
        }
        for _ in 1..state.len() {
            let prev = state[i - 1];
            state[i] = (state[i] ^ (prev ^ (prev >> 30)).wrapping_mul(1_566_083_941))
                .wrapping_sub(i as u32);
            i += 1;
            if i == state.len() {
                state[0] = state[i - 1];
                i = 1;
            }
        }
        state[0] = 1 << 31;
        Self { next: state.len(), state }
    }

    fn word(&mut self) -> u32 {
        if self.next == self.state.len() {
            for i in 0..self.state.len() {
                let next = self.state[(i + 1) % 624];
                let bits = (self.state[i] & 0x8000_0000) | (next & 0x7fff_ffff);
                self.state[i] = self.state[(i + 397) % 624] ^ (bits >> 1)
                    ^ (0x9908_b0df & 0u32.wrapping_sub(bits & 1));
            }
            self.next = 0;
        }
        let mut word = self.state[self.next];
        self.next += 1;
        word ^= word >> 11;
        word ^= (word << 7) & 0x9d2c_5680;
        word ^= (word << 15) & 0xefc6_0000;
        word ^ (word >> 18)
    }

    fn below(&mut self, bound: usize) -> usize {
        let bits = usize::BITS - bound.leading_zeros();
        loop {
            let first = self.word();
            let value = if bits <= 32 {
                u64::from(first >> (32 - bits))
            } else {
                // getrandbits writes low words first and trims only the top word.
                u64::from(first) | (u64::from(self.word() >> (64 - bits)) << 32)
            };
            if value < bound as u64 {
                return value as usize;
            }
        }
    }
}

/// Complete finalized outputs from all 7 RSeQC 5.0.4 tools.
#[derive(Clone, Debug)]
pub struct RseqcOutputs {
    pub bam_stat_txt: String,
    pub infer_experiment_txt: String,
    pub inner_distance_txt: Vec<u8>,
    pub inner_distance_freq_txt: String,
    pub inner_distance_mean_txt: String,
    pub inner_distance_plot_r: String,
    pub junction_annotation_log: String,
    pub junction_xls: String,
    pub junction_bed: String,
    pub junction_interact_bed: String,
    pub junction_plot_r: String,
    pub junction_saturation: [SaturationPoint; 20],
    pub read_distribution_txt: String,
    pub pos_dup_rate_xls: String,
    pub seq_dup_rate_xls: String,
    pub dup_rate_plot_r: String,
}

impl RseqcOutputs {
    fn saturation_table(&self) -> String {
        let mut table = String::from("percent\tknown\tall\tnovel\n");
        for p in &self.junction_saturation {
            let _ = writeln!(table, "{}\t{}\t{}\t{}", p.percent, p.known, p.all, p.novel);
        }
        table
    }

    fn saturation_plot(&self, sample: &str) -> String {
        let series = |value: fn(&SaturationPoint) -> u64| {
            self.junction_saturation
                .iter()
                .map(|p| value(p).to_string())
                .collect::<Vec<_>>()
                .join(",")
        };
        let first = self.junction_saturation[0];
        let last = self.junction_saturation[19];
        format!(
            "pdf('{sample}.junctionSaturation_plot.pdf')\n\
             x=c({x})\ny=c({known})\nz=c({all})\nw=c({novel})\n\
             m=max({max_known},{max_all},{max_novel})\nn=min({min_known},{min_all},{min_novel})\n\
             plot(x,z/1000,xlab='percent of total reads',ylab='Number of splicing junctions (x1000)',type='o',col='blue',ylim=c(n,m))\n\
             points(x,y/1000,type='o',col='red')\npoints(x,w/1000,type='o',col='green')\n\
             legend(5,{max_all}, legend=c(\"All junctions\",\"known junctions\", \"novel junctions\"),col=c(\"blue\",\"red\",\"green\"),lwd=1,pch=1)\ndev.off()\n",
            x = series(|p| u64::from(p.percent)),
            known = series(|p| p.known), all = series(|p| p.all), novel = series(|p| p.novel),
            max_known = last.known / 1000, max_all = last.all / 1000, max_novel = last.novel / 1000,
            min_known = first.known / 1000, min_all = first.all / 1000, min_novel = first.novel / 1000,
        )
    }

    /// Write all RSeQC outputs into the exact `nf-core/rnaseq` `rseqc/` directory tree.
    pub fn write_nfcore_tree(&self, rseqc_dir: &Path, sample: &str) -> io::Result<()> {
        let write_str = |rel: &str, data: &[u8]| -> io::Result<()> {
            let p = rseqc_dir.join(rel);
            if let Some(parent) = p.parent() {
                std::fs::create_dir_all(parent)?;
            }
            let mut w = BufWriter::new(File::create(p)?);
            w.write_all(data)?;
            w.flush()
        };

        write_str(
            &format!("bam_stat/{sample}.bam_stat.txt"),
            self.bam_stat_txt.as_bytes(),
        )?;
        write_str(
            &format!("infer_experiment/{sample}.infer_experiment.txt"),
            self.infer_experiment_txt.as_bytes(),
        )?;
        if !self.inner_distance_txt.is_empty() {
            write_str(
                &format!("inner_distance/txt/{sample}.inner_distance.txt"),
                &self.inner_distance_txt,
            )?;
        }
        write_str(
            &format!("inner_distance/txt/{sample}.inner_distance_freq.txt"),
            self.inner_distance_freq_txt.as_bytes(),
        )?;
        write_str(
            &format!("inner_distance/txt/{sample}.inner_distance_mean.txt"),
            self.inner_distance_mean_txt.as_bytes(),
        )?;
        write_str(
            &format!("inner_distance/rscript/{sample}.inner_distance_plot.r"),
            self.inner_distance_plot_r.as_bytes(),
        )?;
        write_str(
            &format!("junction_annotation/log/{sample}.junction_annotation.log"),
            self.junction_annotation_log.as_bytes(),
        )?;
        write_str(
            &format!("junction_annotation/xls/{sample}.junction.xls"),
            self.junction_xls.as_bytes(),
        )?;
        write_str(
            &format!("junction_annotation/bed/{sample}.junction.bed"),
            self.junction_bed.as_bytes(),
        )?;
        write_str(
            &format!("junction_annotation/bed/{sample}.junction.Interact.bed"),
            self.junction_interact_bed.as_bytes(),
        )?;
        write_str(
            &format!("junction_annotation/rscript/{sample}.junction_plot.r"),
            self.junction_plot_r.as_bytes(),
        )?;
        write_str(
            &format!("junction_saturation/{sample}.junctionSaturation_summary.txt"),
            self.saturation_table().as_bytes(),
        )?;
        write_str(
            &format!("junction_saturation/rscript/{sample}.junctionSaturation_plot.r"),
            self.saturation_plot(sample).as_bytes(),
        )?;
        write_str(
            &format!("read_distribution/{sample}.read_distribution.txt"),
            self.read_distribution_txt.as_bytes(),
        )?;
        write_str(
            &format!("read_duplication/xls/{sample}.pos.DupRate.xls"),
            self.pos_dup_rate_xls.as_bytes(),
        )?;
        write_str(
            &format!("read_duplication/xls/{sample}.seq.DupRate.xls"),
            self.seq_dup_rate_xls.as_bytes(),
        )?;
        write_str(
            &format!("read_duplication/rscript/{sample}.DupRate_plot.r"),
            self.dup_rate_plot_r.as_bytes(),
        )?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn saturation_samples_occurrences_at_all_twenty_depths() {
        let mut occurrences = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 2, 2, 3];
        let points = sample_junctions(&mut occurrences, &[true, true, false, false], 0);
        let expected = [
            (1, 0), (1, 1), (1, 1), (1, 1), (1, 1),
            (1, 1), (2, 1), (2, 1), (2, 1), (2, 1),
            (2, 1), (2, 1), (2, 1), (2, 2), (2, 2),
            (2, 2), (2, 2), (2, 2), (2, 2), (2, 2),
        ];
        for (i, (known, novel)) in expected.into_iter().enumerate() {
            assert_eq!(points[i], SaturationPoint {
                percent: (i as u32 + 1) * 5,
                known,
                all: known + novel,
                novel,
            });
        }
    }

    #[test]
    fn cpython_multiword_seed_shuffle_vectors() {
        // Generated by scripts/rnaseq_cpython_random_vectors.py with CPython.
        for (seed, expected) in [
            (-4_294_967_297, [2, 0, 10, 15, 12, 11, 5, 13, 3, 9, 4, 1, 6, 14, 8, 7]),
            (123_456_789_012_345_678_901_234_567_890, [15, 5, 10, 9, 12, 6, 14, 3, 1, 11, 4, 8, 0, 13, 2, 7]),
        ] {
            let mut rng = PythonRandom::new(seed);
            let mut actual = std::array::from_fn::<_, 16, _>(|i| i);
            for i in (1..actual.len()).rev() {
                actual.swap(i, rng.below(i + 1));
            }
            assert_eq!(actual, expected);
        }
    }

    #[test]
    #[cfg(target_pointer_width = "64")]
    fn cpython_randrange_wider_than_one_word() {
        let bounds = [(1 << 32) + 1, (1 << 40) + 1, (1 << 63) + 1, usize::MAX, 33];
        for (seed, expected) in [
            (-4_294_967_297, [393_686_508, 548_060_171_294, 4_119_449_895_572_434_278, 15_476_826_839_305_122_659, 8]),
            (123_456_789_012_345_678_901_234_567_890, [3_124_625_047, 248_742_600_527, 6_757_674_971_616_110_186, 12_484_519_243_880_749_209, 4]),
        ] {
            let mut rng = PythonRandom::new(seed);
            assert_eq!(bounds.map(|bound| rng.below(bound)), expected);
        }
    }

    #[test]
    fn fetch_exon_reproduces_soft_clip_shift_bug() {
        // 5S 10M 100N 10M at pos=100:
        // Upstream RSeQC advances chrom_st by 5 for S, emitting [105, 115) and [215, 225).
        let cigar = [
            (5u32 << 4) | 4,   // 5S
            10u32 << 4,        // 10M
            (100u32 << 4) | 3, // 100N
            10u32 << 4,        // 10M
        ];
        let mut exons = Vec::new();
        fetch_exon(100, cigar.into_iter(), &mut exons);
        assert_eq!(exons, vec![(105, 115), (215, 225)]);

        // Meanwhile fetch_intron does NOT advance chrom_st for S!
        let mut introns = Vec::new();
        fetch_intron(100, cigar.into_iter(), &mut introns);
        assert_eq!(introns, vec![(110, 210)]);
    }

    #[test]
    fn open_interval_point_membership() {
        let ivs = vec![(10, 20), (30, 40)];
        assert!(!contains_open(&ivs, 10)); // left boundary excluded!
        assert!(contains_open(&ivs, 11));
        assert!(contains_open(&ivs, 19));
        assert!(!contains_open(&ivs, 20)); // right boundary excluded!
        assert!(!contains_open(&ivs, 30));
        assert!(contains_open(&ivs, 35));
    }

    #[test]
    fn interval_subtraction_and_overlap() {
        let a = vec![(0, 100), (200, 300)];
        let b = vec![(20, 40), (90, 210)];
        let diff = subtract_intervals(&a, &b);
        assert_eq!(diff, vec![(0, 20), (40, 90), (210, 300)]);
        assert_eq!(overlap_bases(&diff, 15, 50), 5 + 10);
    }

    #[test]
    fn shares_count_each_sequence_once() {
        // Every length from 0 to 40, so that each tail and odd half byte occurs. A repeat
        // has another name and noise in the unused half byte.
        let record = |len: usize, name: u8, base: u8| {
            let mut raw = vec![0; 32];
            raw[8] = 2; // l_read_name
            raw[9] = 60; // mapq
            raw[16..20].copy_from_slice(&(len as u32).to_le_bytes());
            raw.extend([name, 0]);
            for i in (0..len).step_by(2) {
                let low = if i + 1 < len { base } else { name };
                raw.push(base << 4 | low & 15);
            }
            raw.extend(vec![30; len]);
            raw
        };
        let mut records = Vec::new();
        for len in 0..=40 {
            for repeat in 0..=len % 3 {
                records.push(record(len, b'a' + repeat as u8, 1));
            }
            records.push(record(len, b'x', 2));
        }
        let mut expected = BTreeMap::new();
        for len in 0..=40u64 {
            let same = len % 3 + 1;
            // Empty sequences are equal whatever the bases would be.
            let counts = if len == 0 { vec![2] } else { vec![same, 1] };
            for count in counts {
                *expected.entry(count).or_insert(0) += 1;
            }
        }
        for of in [1, 3] {
            let mut histogram = BTreeMap::new();
            for share in 0..of {
                let mut sequences = SequenceCounts::new(share, of);
                for raw in &records {
                    sequences.push_record(RecordView::new(raw).unwrap());
                }
                for &count in sequences.counts.values() {
                    *histogram.entry(u64::from(count)).or_insert(0) += 1;
                }
            }
            assert_eq!(histogram, expected, "{of} shares");
        }
    }
}
