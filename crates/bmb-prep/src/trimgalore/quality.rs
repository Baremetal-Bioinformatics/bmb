//! Quality trimming (BWA / Cutadapt / Mott algorithm), NextSeq 2-colour variant,
//! and homopolymer (poly-A/T, poly-G/C) trimming matching Trim Galore 2.3.0.

/// Trim low-quality bases from the 3' end using the BWA / Cutadapt algorithm.
///
/// Walks from the 3' end, computing a running sum of `(cutoff - quality)`.
/// Stops early as soon as `running_sum < 0`. Uses strict `>` on `max_sum` so
/// ties keep the less aggressive (rightmost) trim position.
///
/// Returns the number of 5' bases to keep (`0..=qualities.len()`).
#[inline]
pub fn quality_trim_3prime(qualities: &[u8], cutoff: u8, phred_offset: u8) -> usize {
    if qualities.is_empty() {
        return 0;
    }

    let cutoff_i = cutoff as i64;
    let mut max_sum: i64 = 0;
    let mut running_sum: i64 = 0;
    let mut trim_pos = qualities.len();

    for i in (0..qualities.len()).rev() {
        let q = qualities[i].saturating_sub(phred_offset) as i64;
        running_sum += cutoff_i - q;
        if running_sum < 0 {
            break;
        }
        if running_sum > max_sum {
            max_sum = running_sum;
            trim_pos = i;
        }
    }

    if max_sum > 0 {
        trim_pos
    } else {
        qualities.len()
    }
}

/// NextSeq / 2-colour quality trimming variant (`--nextseq`).
///
/// Identical to [`quality_trim_3prime`] except literal uppercase `b'G'` bases
/// have their quality overridden to `cutoff - 1`, contributing `+1` to the
/// running sum (matching Cutadapt `--nextseq-trim` and Trim Galore 2.3.0).
#[inline]
pub fn quality_trim_3prime_nextseq(
    sequence: &[u8],
    qualities: &[u8],
    cutoff: u8,
    phred_offset: u8,
) -> usize {
    if qualities.is_empty() {
        return 0;
    }

    let cutoff_i = cutoff as i64;
    let mut max_sum: i64 = 0;
    let mut running_sum: i64 = 0;
    let mut trim_pos = qualities.len();

    for i in (0..qualities.len()).rev() {
        let q = if sequence[i] == b'G' {
            cutoff_i - 1
        } else {
            qualities[i].saturating_sub(phred_offset) as i64
        };
        running_sum += cutoff_i - q;
        if running_sum < 0 {
            break;
        }
        if running_sum > max_sum {
            max_sum = running_sum;
            trim_pos = i;
        }
    }

    if max_sum > 0 {
        trim_pos
    } else {
        qualities.len()
    }
}

/// Find the trim/clip index of a 3' homopolymer tail (`revcomp = false`) or
/// 5' complement head (`revcomp = true`).
///
/// Scoring: `+1` per match, `-2` per mismatch, max 20% error rate (`errors * 5 <= scanned_len`),
/// strict `>` on `best_score`, minimum 3 bp trimmed.
pub fn homopolymer_trim_index(sequence: &[u8], target_3prime: u8, revcomp: bool) -> usize {
    let target = if revcomp {
        match target_3prime {
            b'A' => b'T',
            b'T' => b'A',
            b'G' => b'C',
            b'C' => b'G',
            _ => target_3prime,
        }
    } else {
        target_3prime
    };

    let n = sequence.len();
    if n < 3 {
        return if revcomp { 0 } else { n };
    }

    let mut best_score: i32 = 0;
    let mut score: i32 = 0;
    let mut errors: usize = 0;

    if revcomp {
        let mut best_index: usize = 0;
        for (i, &base) in sequence.iter().enumerate() {
            if base == target {
                score += 1;
            } else {
                score -= 2;
                errors += 1;
            }
            if score > best_score && errors * 5 <= i + 1 {
                best_score = score;
                best_index = i + 1;
            }
        }
        if best_index < 3 { 0 } else { best_index }
    } else {
        let mut best_index: usize = n;
        for i in (0..n).rev() {
            if sequence[i] == target {
                score += 1;
            } else {
                score -= 2;
                errors += 1;
            }
            if score > best_score && errors * 5 <= n - i {
                best_score = score;
                best_index = i;
            }
        }
        if best_index > n - 3 { n } else { best_index }
    }
}

/// Convenience wrapper for 3' poly-A / 5' poly-T trimming.
#[inline]
pub fn poly_a_trim_index(sequence: &[u8], revcomp: bool) -> usize {
    homopolymer_trim_index(sequence, b'A', revcomp)
}
