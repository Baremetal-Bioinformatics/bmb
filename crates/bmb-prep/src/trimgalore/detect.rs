//! Adapter presets, auto-detection, and poly-G scanning matching Trim Galore 2.3.0.
//!
//! Preserves:
//! - The 4-adapter probe set (`Illumina`, `Nextera`, `smallRNA`, `BGI/DNBSEQ`) in fixed order.
//! - The exact increment-before-break 999,999-read cap quirk in `autodetect_adapter`
//!   (probes reads `1..=999_999` and returns `reads_scanned = 1_000_000` on inputs >= 1M reads).
//! - The exact probe-before-break 1,000,000-read cap in standalone `detect_poly_g`.
//! - Strict `>` poly-G activation threshold (`poly_g_count > (reads_scanned / 10_000).max(10)`).

use std::io;
use std::path::Path;

use super::fastq::open_fastq_reader;

/// Maximum number of reads to scan for auto-detection.
pub const MAX_SCAN_READS: usize = 1_000_000;

/// Built-in adapter preset.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AdapterPreset {
    pub name: &'static str,
    pub seq: &'static str,
    pub seq_r2: Option<&'static str>,
}

impl AdapterPreset {
    pub fn to_adapter_vec(&self) -> Vec<(String, String)> {
        vec![(self.name.to_string(), self.seq.to_string())]
    }

    pub fn to_r2_vec(&self) -> Vec<(String, String)> {
        self.seq_r2
            .map(|s| vec![(format!("{}_r2", self.name), s.to_string())])
            .unwrap_or_default()
    }
}

pub const ILLUMINA: AdapterPreset = AdapterPreset {
    name: "Illumina",
    seq: "AGATCGGAAGAGC",
    seq_r2: None,
};

pub const NEXTERA: AdapterPreset = AdapterPreset {
    name: "Nextera",
    seq: "CTGTCTCTTATA",
    seq_r2: None,
};

pub const SMALL_RNA: AdapterPreset = AdapterPreset {
    name: "smallRNA",
    seq: "TGGAATTCTCGG",
    seq_r2: Some("GATCGTCGGACT"),
};

pub const STRANDED_ILLUMINA: AdapterPreset = AdapterPreset {
    name: "Stranded Illumina",
    seq: "ACTGTCTCTTATA",
    seq_r2: None,
};

pub const BGISEQ: AdapterPreset = AdapterPreset {
    name: "BGI/DNBSEQ",
    seq: "AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA",
    seq_r2: Some("AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG"),
};

/// Result of adapter + piggybacked poly-G auto-detection.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DetectionResult {
    pub adapter: AdapterPreset,
    pub counts: Vec<(String, usize)>,
    pub reads_scanned: usize,
    pub message: String,
    pub suppressed: bool,
    pub poly_g_count: usize,
}

/// Auto-detect adapter and piggybacked poly-G count from the first file (R1).
pub fn autodetect_adapter(
    path: &Path,
    consider_already_trimmed: Option<usize>,
) -> io::Result<DetectionResult> {
    autodetect_adapter_with_max_scan(path, consider_already_trimmed, MAX_SCAN_READS)
}

/// Auto-detection with an explicit scan cap (exposed for boundary unit tests).
pub fn autodetect_adapter_with_max_scan(
    path: &Path,
    consider_already_trimmed: Option<usize>,
    max_scan: usize,
) -> io::Result<DetectionResult> {
    let mut reader = open_fastq_reader(path)?;

    let adapters = [
        ("Illumina", ILLUMINA.seq.as_bytes()),
        ("Nextera", NEXTERA.seq.as_bytes()),
        ("smallRNA", SMALL_RNA.seq.as_bytes()),
        ("BGI/DNBSEQ", BGISEQ.seq.as_bytes()),
    ];

    let mut counts = [0usize; 4];
    let mut reads_scanned = 0usize;
    let mut poly_g_count = 0usize;

    loop {
        let mut hit_cap = false;
        let got = reader.next_seq(|seq| {
            // Exact Trim Galore 2.3.0 quirk (`src/adapter.rs:135-138`):
            // increment and check `>= max_scan` BEFORE probing `seq`.
            reads_scanned += 1;
            if reads_scanned >= max_scan {
                hit_cap = true;
                return;
            }
            for (i, (_, needle)) in adapters.iter().enumerate() {
                if contains_subsequence(seq, needle) {
                    counts[i] += 1;
                }
            }
            if has_trailing_poly_g(seq, 10) {
                poly_g_count += 1;
            }
        })?;
        if !got || hit_cap {
            break;
        }
    }

    let counts_vec: Vec<(String, usize)> = adapters
        .iter()
        .zip(counts.iter())
        .map(|((name, _), &count)| ((*name).to_string(), count))
        .collect();

    // Maximum count wins; lower index breaks ties (Illumina > Nextera > smallRNA > BGI/DNBSEQ).
    let (winner_idx, &winner_count) = counts
        .iter()
        .enumerate()
        .max_by(|(i_a, a), (i_b, b)| a.cmp(b).then_with(|| i_b.cmp(i_a)))
        .unwrap();

    let preset = match winner_idx {
        0 => ILLUMINA,
        1 => NEXTERA,
        2 => SMALL_RNA,
        3 => BGISEQ,
        _ => ILLUMINA,
    };

    let mut sorted_counts: Vec<(usize, &str, usize)> = counts
        .iter()
        .enumerate()
        .map(|(i, &c)| (i, adapters[i].0, c))
        .collect();
    sorted_counts.sort_by_key(|entry| std::cmp::Reverse(entry.2));

    let suppressed = consider_already_trimmed.is_some_and(|threshold| winner_count <= threshold);

    let message = if suppressed {
        format!(
            "No auto-detected adapter sequence exceeded the user-specified \
             'already adapter-trimmed' limit of {} counts. \
             Only quality trimming will be carried out.",
            consider_already_trimmed.unwrap()
        )
    } else if winner_count == 0 {
        format!(
            "No adapters detected in the first {} reads. Defaulting to Illumina adapter.",
            reads_scanned
        )
    } else {
        format!(
            "Using {} adapter for trimming (count: {}). \
             Second best hit was {} (count: {}).",
            sorted_counts[0].1, sorted_counts[0].2, sorted_counts[1].1, sorted_counts[1].2,
        )
    };

    let final_preset = if suppressed {
        AdapterPreset {
            name: "already trimmed (adapter trimming suppressed)",
            seq: "",
            seq_r2: None,
        }
    } else {
        preset
    };

    Ok(DetectionResult {
        adapter: final_preset,
        counts: counts_vec,
        reads_scanned,
        message,
        suppressed,
        poly_g_count,
    })
}

/// Standalone poly-G detection scan (used when an adapter was explicitly specified).
/// Probes up to `MAX_SCAN_READS` (all 1,000,000 reads), returning `(poly_g_count, reads_scanned)`.
pub fn detect_poly_g(path: &Path) -> io::Result<(usize, usize)> {
    detect_poly_g_with_max_scan(path, MAX_SCAN_READS)
}

/// Standalone poly-G scan with configurable cap for unit tests.
pub fn detect_poly_g_with_max_scan(path: &Path, max_scan: usize) -> io::Result<(usize, usize)> {
    let mut reader = open_fastq_reader(path)?;
    let mut reads_scanned = 0usize;
    let mut poly_g_count = 0usize;

    loop {
        let got = reader.next_seq(|seq| {
            reads_scanned += 1;
            if has_trailing_poly_g(seq, 10) {
                poly_g_count += 1;
            }
        })?;
        if !got || reads_scanned >= max_scan {
            break;
        }
    }

    Ok((poly_g_count, reads_scanned))
}

/// Poly-G auto-detection threshold: `(reads_scanned / 10_000).max(10)`.
#[inline]
pub fn poly_g_threshold(reads_scanned: usize) -> usize {
    (reads_scanned / 10_000).max(10)
}

/// Strict `>` activation rule (`src/main.rs:562`).
#[inline]
pub fn should_enable_poly_g(poly_g_count: usize, reads_scanned: usize) -> bool {
    poly_g_count > poly_g_threshold(reads_scanned)
}

/// Check if `seq` ends with `min_len` or more consecutive literal uppercase `b'G'` bases.
#[inline]
pub fn has_trailing_poly_g(seq: &[u8], min_len: usize) -> bool {
    if seq.len() < min_len {
        return false;
    }
    seq[seq.len() - min_len..].iter().all(|&b| b == b'G')
}

/// Exact case-sensitive byte substring match (equivalent to `windows(needle.len()).any(|w| w == needle)`).
#[inline]
pub fn contains_subsequence(haystack: &[u8], needle: &[u8]) -> bool {
    let nlen = needle.len();
    if nlen == 0 {
        return true;
    }
    if nlen > haystack.len() {
        return false;
    }
    let first = needle[0];
    let rest = &needle[1..];
    let limit = haystack.len() - nlen + 1;
    let mut i = 0;
    while i < limit {
        let Some(rel) = haystack[i..limit].iter().position(|&b| b == first) else {
            return false;
        };
        let pos = i + rel;
        if &haystack[pos + 1..pos + nlen] == rest {
            return true;
        }
        i = pos + 1;
    }
    false
}
