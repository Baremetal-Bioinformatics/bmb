//! Single-read trimming pipeline, paired-end filtering, and statistics matching Trim Galore 2.3.0.

use super::align::{AdapterMatch, CompiledAdapter, DpScratch};
use super::fastq::MutableRecord;
use super::quality;

/// N-content filter threshold (`--max_n`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum MaxNFilter {
    /// Absolute count: discard if `n_count > max` (when `--max_n >= 1.0`).
    Count(usize),
    /// Fraction of read length: discard if `n_count / len > max_frac` (when `--max_n < 1.0`).
    Fraction(f64),
}

impl MaxNFilter {
    pub fn from_cli(value: f64) -> Self {
        if value >= 1.0 {
            MaxNFilter::Count(value as usize)
        } else {
            MaxNFilter::Fraction(value)
        }
    }
}

/// Filter verdict for a single read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FilterResult {
    Pass,
    TooShort,
    TooLong,
    TooManyN,
}

/// Filter verdict for a read pair.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PairFilterResult {
    Pass,
    TooManyN,
    TooShort { r1_ok: bool, r2_ok: bool },
    TooLong,
}

/// Per-side minimum lengths for `--retain_unpaired` rescue (`--length_1` / `--length_2`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct UnpairedLengths {
    pub r1: usize,
    pub r2: usize,
}

impl Default for UnpairedLengths {
    fn default() -> Self {
        Self { r1: 35, r2: 35 }
    }
}

#[inline]
fn exceeds_n_threshold(record: &MutableRecord, filter: MaxNFilter) -> bool {
    if record.is_empty() {
        return true;
    }
    let n_count = record.n_count();
    match filter {
        MaxNFilter::Count(max) => n_count > max,
        MaxNFilter::Fraction(max_frac) => (n_count as f64 / record.len() as f64) > max_frac,
    }
}

/// Filter a single read in Trim Galore's exact order: N-content, min-length, max-length.
#[inline]
pub fn filter_single_end(
    record: &MutableRecord,
    length_cutoff: usize,
    max_length: Option<usize>,
    max_n: Option<MaxNFilter>,
) -> FilterResult {
    if let Some(f) = max_n
        && exceeds_n_threshold(record, f)
    {
        return FilterResult::TooManyN;
    }
    if record.len() < length_cutoff {
        return FilterResult::TooShort;
    }
    if let Some(max) = max_length
        && record.len() > max
    {
        return FilterResult::TooLong;
    }
    FilterResult::Pass
}

/// Filter a read pair in Trim Galore's exact order:
/// 1. N-content (`TooManyN` — no rescue)
/// 2. Min length (`TooShort { r1_ok, r2_ok }` — independent per-side rescue vs `unpaired`)
/// 3. Max length (`TooLong` — no rescue)
#[inline]
pub fn filter_paired_end(
    r1: &MutableRecord,
    r2: &MutableRecord,
    length_cutoff: usize,
    max_length: Option<usize>,
    max_n: Option<MaxNFilter>,
    unpaired: UnpairedLengths,
) -> PairFilterResult {
    if let Some(f) = max_n
        && (exceeds_n_threshold(r1, f) || exceeds_n_threshold(r2, f))
    {
        return PairFilterResult::TooManyN;
    }
    let r1_short = r1.len() < length_cutoff;
    let r2_short = r2.len() < length_cutoff;
    if r1_short || r2_short {
        return PairFilterResult::TooShort {
            r1_ok: r1.len() >= unpaired.r1,
            r2_ok: r2.len() >= unpaired.r2,
        };
    }
    if let Some(max) = max_length
        && (r1.len() > max || r2.len() > max)
    {
        return PairFilterResult::TooLong;
    }
    PairFilterResult::Pass
}

/// Per-mate trimming statistics matching Trim Galore 2.3.0 `TrimStats`.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct TrimStats {
    pub total_reads: usize,
    pub total_reads_with_adapter: usize,
    pub reads_with_adapter: Vec<usize>,
    pub bases_quality_trimmed: usize,
    pub total_bp_processed: usize,
    pub total_bp_written: usize,
    pub total_bp_after_trim: usize,
    pub too_short: usize,
    pub too_long: usize,
    pub too_many_n: usize,
    pub reads_written: usize,
    pub adapter_length_counts: Vec<Vec<usize>>,
    pub rrbs_trimmed_3prime: usize,
    pub rrbs_trimmed_5prime: usize,
    pub rrbs_r2_clipped_5prime: usize,
    pub poly_a_trimmed: usize,
    pub poly_a_bases_trimmed: usize,
    pub poly_g_trimmed: usize,
    pub poly_g_bases_trimmed: usize,
    pub discarded_untrimmed: usize,
}

impl TrimStats {
    pub fn with_adapter_count(n: usize) -> Self {
        Self {
            reads_with_adapter: vec![0; n],
            adapter_length_counts: vec![Vec::new(); n],
            ..Default::default()
        }
    }

    pub fn merge(&mut self, other: &TrimStats) {
        self.total_reads += other.total_reads;
        self.total_reads_with_adapter += other.total_reads_with_adapter;
        self.bases_quality_trimmed += other.bases_quality_trimmed;
        self.total_bp_processed += other.total_bp_processed;
        self.total_bp_written += other.total_bp_written;
        self.total_bp_after_trim += other.total_bp_after_trim;
        self.too_short += other.too_short;
        self.too_long += other.too_long;
        self.too_many_n += other.too_many_n;
        self.reads_written += other.reads_written;
        if other.reads_with_adapter.len() > self.reads_with_adapter.len() {
            self.reads_with_adapter
                .resize(other.reads_with_adapter.len(), 0);
            self.adapter_length_counts
                .resize(other.adapter_length_counts.len(), Vec::new());
        }
        for (i, &count) in other.reads_with_adapter.iter().enumerate() {
            self.reads_with_adapter[i] += count;
        }
        for (i, other_lengths) in other.adapter_length_counts.iter().enumerate() {
            if other_lengths.len() > self.adapter_length_counts[i].len() {
                self.adapter_length_counts[i].resize(other_lengths.len(), 0);
            }
            for (j, &count) in other_lengths.iter().enumerate() {
                self.adapter_length_counts[i][j] += count;
            }
        }
        self.rrbs_trimmed_3prime += other.rrbs_trimmed_3prime;
        self.rrbs_trimmed_5prime += other.rrbs_trimmed_5prime;
        self.rrbs_r2_clipped_5prime += other.rrbs_r2_clipped_5prime;
        self.poly_a_trimmed += other.poly_a_trimmed;
        self.poly_a_bases_trimmed += other.poly_a_bases_trimmed;
        self.poly_g_trimmed += other.poly_g_trimmed;
        self.poly_g_bases_trimmed += other.poly_g_bases_trimmed;
        self.discarded_untrimmed += other.discarded_untrimmed;
    }
}

/// Paired-end validation statistics matching Trim Galore 2.3.0 `PairValidationStats`.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct PairValidationStats {
    pub pairs_analyzed: usize,
    pub pairs_removed: usize,
    pub pairs_removed_n: usize,
    pub pairs_removed_too_long: usize,
    pub r1_unpaired: usize,
    pub r2_unpaired: usize,
    pub passthrough_records_kept: usize,
    pub passthrough_records_dropped: usize,
    pub passthrough_records_checked: usize,
}

impl PairValidationStats {
    pub fn merge(&mut self, other: &PairValidationStats) {
        self.pairs_analyzed += other.pairs_analyzed;
        self.pairs_removed += other.pairs_removed;
        self.pairs_removed_n += other.pairs_removed_n;
        self.pairs_removed_too_long += other.pairs_removed_too_long;
        self.r1_unpaired += other.r1_unpaired;
        self.r2_unpaired += other.r2_unpaired;
        self.passthrough_records_kept += other.passthrough_records_kept;
        self.passthrough_records_dropped += other.passthrough_records_dropped;
        self.passthrough_records_checked += other.passthrough_records_checked;
    }
}

/// Compiled trimming parameters shared read-only across all worker threads.
#[derive(Debug, Clone)]
pub struct TrimParams {
    pub adapters: Vec<CompiledAdapter>,
    pub adapters_r2: Vec<CompiledAdapter>,
    pub times: usize,
    pub quality_cutoff: u8,
    pub phred_offset: u8,
    pub min_overlap: usize,
    pub length_cutoff: usize,
    pub max_length: Option<usize>,
    pub max_n: Option<MaxNFilter>,
    pub trim_n: bool,
    pub clip_r1: Option<usize>,
    pub clip_r2: Option<usize>,
    pub three_prime_clip_r1: Option<usize>,
    pub three_prime_clip_r2: Option<usize>,
    pub rename: bool,
    pub nextseq: bool,
    pub rrbs: bool,
    pub non_directional: bool,
    pub is_paired: bool,
    pub poly_a: bool,
    pub poly_g: bool,
    pub discard_untrimmed: bool,
    pub retain_unpaired: bool,
    pub unpaired: UnpairedLengths,
    /// When true (`cores > 1`), replicates Trim Galore 2.3.0 `parallel.rs` accounting:
    /// - `r1_unpaired` / `r2_unpaired` increment on `TooShort` even if `retain_unpaired == false`.
    /// - `total_bp_after_trim` uses post-all-trim length rather than `bp_after_cutadapt`.
    pub parallel_accounting: bool,
}

impl TrimParams {
    pub fn r2_adapter_count(&self) -> usize {
        if self.adapters_r2.is_empty() {
            self.adapters.len()
        } else {
            self.adapters_r2.len()
        }
    }
}

/// Per-read trim summary (no heap allocations; adapter matches live in caller's scratch vec).
#[derive(Debug, Default, Clone, Copy)]
pub struct TrimResult {
    pub had_adapter: bool,
    pub quality_trimmed_bp: usize,
    pub bp_after_cutadapt: usize,
    pub rrbs_trimmed_3prime: bool,
    pub rrbs_trimmed_5prime: bool,
    pub poly_a_trimmed: usize,
    pub poly_g_trimmed: usize,
    pub clip_5prime_applied: bool,
}

/// Reusable per-worker scratch buffers so trimming allocates zero heap memory per read.
#[derive(Debug, Default)]
pub struct WorkerScratch {
    pub dp: DpScratch,
    pub matches_r1: Vec<(usize, usize)>,
    pub matches_r2: Vec<(usize, usize)>,
    pub clipped_buf: Vec<u8>,
    pub rec1: MutableRecord,
    pub rec2: MutableRecord,
}

impl WorkerScratch {
    pub fn new() -> Self {
        Self {
            dp: DpScratch::new(),
            matches_r1: Vec::with_capacity(4),
            matches_r2: Vec::with_capacity(4),
            clipped_buf: Vec::with_capacity(32),
            rec1: MutableRecord::new(),
            rec2: MutableRecord::new(),
        }
    }
}

/// Trim a single read in-place following Trim Galore 2.3.0's exact 7-step pipeline:
/// 1. Quality trimming (3' BWA or NextSeq)
/// 2. Multi-round best-of-N 3' adapter trimming (captures `bp_after_cutadapt`)
/// 3. RRBS MspI 2 bp artifact trimming
/// 4. Poly-A / Poly-T trimming
/// 5. Poly-G trimming (3' on both R1 and R2)
/// 6. End N-trimming (suppressed under `--rrbs`)
/// 7. Fixed 5' / 3' clipping (strict `len > n`) and optional `--rename`
pub fn trim_read(
    record: &mut MutableRecord,
    params: &TrimParams,
    is_r2: bool,
    dp: &mut DpScratch,
    adapter_matches: &mut Vec<(usize, usize)>,
    clipped_buf: &mut Vec<u8>,
) -> TrimResult {
    adapter_matches.clear();

    // 1. Quality trimming
    let len_before_quality = record.seq.len();
    if params.quality_cutoff > 0 {
        let trim_pos = if params.nextseq {
            quality::quality_trim_3prime_nextseq(
                &record.seq,
                &record.qual,
                params.quality_cutoff,
                params.phred_offset,
            )
        } else {
            quality::quality_trim_3prime(&record.qual, params.quality_cutoff, params.phred_offset)
        };
        record.truncate(trim_pos);
    }
    let quality_trimmed_bp = len_before_quality - record.seq.len();

    // 2. Adapter trimming — multi-round best-of-N matching
    let adapters = if is_r2 && !params.adapters_r2.is_empty() {
        &params.adapters_r2
    } else {
        &params.adapters
    };

    for _round in 0..params.times {
        if record.is_empty() {
            break;
        }
        let mut best: Option<(usize, AdapterMatch)> = None;
        for (idx, adapter) in adapters.iter().enumerate() {
            if adapter.is_empty() {
                continue;
            }
            if let Some(m) = adapter.find_3prime_adapter(&record.seq, params.min_overlap, dp) {
                match best {
                    None => best = Some((idx, m)),
                    Some((_, prev)) if m.read_start < prev.read_start => {
                        best = Some((idx, m));
                    }
                    _ => {}
                }
            }
        }
        if let Some((idx, m)) = best {
            let trim_len = record.seq.len() - m.read_start;
            record.truncate(m.read_start);
            adapter_matches.push((idx, trim_len));
        } else {
            break;
        }
    }

    let had_adapter = !adapter_matches.is_empty();
    let bp_after_cutadapt = record.seq.len();

    // 3. RRBS trimming
    let mut rrbs_trimmed_3prime = false;
    let mut rrbs_trimmed_5prime = false;
    if params.rrbs {
        if params.non_directional {
            if record.seq.len() > 2 {
                if record.seq.len() >= 3
                    && (&record.seq[..3] == b"CAA" || &record.seq[..3] == b"CGA")
                {
                    record.clip_5prime(2, None);
                    rrbs_trimmed_5prime = true;
                } else if had_adapter {
                    record.truncate(record.seq.len() - 2);
                    rrbs_trimmed_3prime = true;
                }
            }
        } else if !(params.is_paired && is_r2) && record.seq.len() >= 2 && had_adapter {
            record.truncate(record.seq.len() - 2);
            rrbs_trimmed_3prime = true;
        }
    }

    // 4. Poly-A / Poly-T trimming
    let mut poly_a_trimmed = 0usize;
    if params.poly_a && !record.is_empty() {
        let revcomp = is_r2;
        let before = record.seq.len();
        let idx = quality::poly_a_trim_index(&record.seq, revcomp);
        if revcomp {
            if idx > 0 {
                record.clip_5prime(idx, None);
                poly_a_trimmed = idx;
            }
        } else if idx < before {
            record.truncate(idx);
            poly_a_trimmed = before - idx;
        }
    }

    // 5. Poly-G trimming (3' end on both R1 and R2)
    let mut poly_g_trimmed = 0usize;
    if params.poly_g && !record.is_empty() {
        let before = record.seq.len();
        let idx = quality::homopolymer_trim_index(&record.seq, b'G', false);
        if idx < before {
            record.truncate(idx);
            poly_g_trimmed = before - idx;
        }
    }

    // 6. End N-trimming (suppressed under --rrbs)
    if params.trim_n && !params.rrbs {
        record.trim_ns();
    }

    // 7. Fixed clipping
    let clip_5 = if is_r2 {
        params.clip_r2
    } else {
        params.clip_r1
    };
    let clip_3 = if is_r2 {
        params.three_prime_clip_r2
    } else {
        params.three_prime_clip_r1
    };

    let mut clip_5prime_applied = false;
    if let Some(n) = clip_5 {
        let capture = if params.rename {
            Some(&mut *clipped_buf)
        } else {
            None
        };
        clip_5prime_applied = record.clip_5prime(n, capture);
        if params.rename && clip_5prime_applied {
            record.append_to_id(b":clip5:", clipped_buf);
        }
    }

    if let Some(n) = clip_3 {
        let capture = if params.rename {
            Some(&mut *clipped_buf)
        } else {
            None
        };
        let applied = record.clip_3prime(n, capture);
        if params.rename && applied {
            record.append_to_id(b":clip3:", clipped_buf);
        }
    }

    TrimResult {
        had_adapter,
        quality_trimmed_bp,
        bp_after_cutadapt,
        rrbs_trimmed_3prime,
        rrbs_trimmed_5prime,
        poly_a_trimmed,
        poly_g_trimmed,
        clip_5prime_applied,
    }
}

#[inline]
fn update_adapter_stats(stats: &mut TrimStats, matches: &[(usize, usize)]) {
    if !matches.is_empty() {
        stats.total_reads_with_adapter += 1;
        for &(idx, len) in matches {
            stats.reads_with_adapter[idx] += 1;
            if len >= stats.adapter_length_counts[idx].len() {
                stats.adapter_length_counts[idx].resize(len + 1, 0);
            }
            stats.adapter_length_counts[idx][len] += 1;
        }
    }
}

/// Outcome of trimming + filtering one pair.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PairOutcome {
    Pass,
    Discarded,
    Unpaired { r1_ok: bool, r2_ok: bool },
}

/// Trim and classify one `(r1, r2)` pair, updating stats in place.
#[allow(clippy::too_many_arguments)]
pub fn classify_paired(
    r1: &mut MutableRecord,
    r2: &mut MutableRecord,
    params: &TrimParams,
    stats_r1: &mut TrimStats,
    stats_r2: &mut TrimStats,
    pair_stats: &mut PairValidationStats,
    dp: &mut DpScratch,
    matches_r1: &mut Vec<(usize, usize)>,
    matches_r2: &mut Vec<(usize, usize)>,
    clipped_buf: &mut Vec<u8>,
) -> PairOutcome {
    stats_r1.total_reads += 1;
    stats_r2.total_reads += 1;
    stats_r1.total_bp_processed += r1.seq.len();
    stats_r2.total_bp_processed += r2.seq.len();
    pair_stats.pairs_analyzed += 1;

    let res_r1 = trim_read(r1, params, false, dp, matches_r1, clipped_buf);
    let res_r2 = trim_read(r2, params, true, dp, matches_r2, clipped_buf);

    stats_r1.bases_quality_trimmed += res_r1.quality_trimmed_bp;
    stats_r2.bases_quality_trimmed += res_r2.quality_trimmed_bp;
    update_adapter_stats(stats_r1, matches_r1);
    update_adapter_stats(stats_r2, matches_r2);

    if res_r1.rrbs_trimmed_3prime {
        stats_r1.rrbs_trimmed_3prime += 1;
    }
    if res_r1.rrbs_trimmed_5prime {
        stats_r1.rrbs_trimmed_5prime += 1;
    }
    if res_r2.rrbs_trimmed_3prime {
        stats_r2.rrbs_trimmed_3prime += 1;
    }
    if res_r2.rrbs_trimmed_5prime {
        stats_r2.rrbs_trimmed_5prime += 1;
    }
    if params.rrbs && res_r2.clip_5prime_applied {
        stats_r2.rrbs_r2_clipped_5prime += 1;
    }
    if res_r1.poly_a_trimmed > 0 {
        stats_r1.poly_a_trimmed += 1;
        stats_r1.poly_a_bases_trimmed += res_r1.poly_a_trimmed;
    }
    if res_r2.poly_a_trimmed > 0 {
        stats_r2.poly_a_trimmed += 1;
        stats_r2.poly_a_bases_trimmed += res_r2.poly_a_trimmed;
    }
    if res_r1.poly_g_trimmed > 0 {
        stats_r1.poly_g_trimmed += 1;
        stats_r1.poly_g_bases_trimmed += res_r1.poly_g_trimmed;
    }
    if res_r2.poly_g_trimmed > 0 {
        stats_r2.poly_g_trimmed += 1;
        stats_r2.poly_g_bases_trimmed += res_r2.poly_g_trimmed;
    }

    if params.discard_untrimmed && !res_r1.had_adapter && !res_r2.had_adapter {
        stats_r1.discarded_untrimmed += 1;
        stats_r2.discarded_untrimmed += 1;
        pair_stats.pairs_removed += 1;
        return PairOutcome::Discarded;
    }

    if params.parallel_accounting {
        stats_r1.total_bp_after_trim += r1.seq.len();
        stats_r2.total_bp_after_trim += r2.seq.len();
    } else {
        stats_r1.total_bp_after_trim += res_r1.bp_after_cutadapt;
        stats_r2.total_bp_after_trim += res_r2.bp_after_cutadapt;
    }

    match filter_paired_end(
        r1,
        r2,
        params.length_cutoff,
        params.max_length,
        params.max_n,
        params.unpaired,
    ) {
        PairFilterResult::Pass => {
            stats_r1.total_bp_written += r1.seq.len();
            stats_r2.total_bp_written += r2.seq.len();
            stats_r1.reads_written += 1;
            stats_r2.reads_written += 1;
            PairOutcome::Pass
        }
        PairFilterResult::TooManyN => {
            pair_stats.pairs_removed += 1;
            pair_stats.pairs_removed_n += 1;
            stats_r1.too_many_n += 1;
            stats_r2.too_many_n += 1;
            PairOutcome::Discarded
        }
        PairFilterResult::TooShort { r1_ok, r2_ok } => {
            pair_stats.pairs_removed += 1;
            stats_r1.too_short += 1;
            stats_r2.too_short += 1;
            // Exact Trim Galore 2.3.0 `--cores > 1` accounting quirk (`parallel.rs:539-544`):
            // parallel mode increments r1_unpaired / r2_unpaired even when retain_unpaired is false.
            if params.parallel_accounting || params.retain_unpaired {
                if r1_ok {
                    pair_stats.r1_unpaired += 1;
                }
                if r2_ok {
                    pair_stats.r2_unpaired += 1;
                }
            }
            PairOutcome::Unpaired { r1_ok, r2_ok }
        }
        PairFilterResult::TooLong => {
            pair_stats.pairs_removed += 1;
            pair_stats.pairs_removed_too_long += 1;
            stats_r1.too_long += 1;
            stats_r2.too_long += 1;
            PairOutcome::Discarded
        }
    }
}
