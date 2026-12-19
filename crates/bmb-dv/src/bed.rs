//! Target BED interval parsing, per-contig sorting/merging, and overlap queries
//! for `bmb germline --caller deepvariant --targets <bed>`.

use std::collections::HashMap;
use std::fs;
use std::io;
use std::path::Path;

/// Parsed, sorted, and merged 0-based half-open `[start, end)` target intervals per contig.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct TargetBed {
    by_contig: HashMap<String, Vec<(u32, u32)>>,
}

impl TargetBed {
    /// Read and parse a BED file from disk.
    pub fn from_file(path: &Path) -> io::Result<Self> {
        let contents = fs::read_to_string(path)?;
        Self::parse_str(&contents, &path.display().to_string())
    }

    /// Parse 0-based half-open `[start, end)` BED intervals from text.
    ///
    /// Ignores blank lines, `#` comments, and `track` / `browser` header lines.
    /// Rejects malformed lines, invalid coordinates, or intervals with `start >= end`.
    pub fn parse_str(contents: &str, source_label: &str) -> io::Result<Self> {
        let mut by_contig: HashMap<String, Vec<(u32, u32)>> = HashMap::new();
        for (idx, raw_line) in contents.lines().enumerate() {
            let line = raw_line.trim();
            if line.is_empty()
                || line.starts_with('#')
                || line == "track"
                || line.starts_with("track ")
                || line.starts_with("track\t")
                || line == "browser"
                || line.starts_with("browser ")
                || line.starts_with("browser\t")
            {
                continue;
            }
            let lineno = idx + 1;
            let bad = |msg: String| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("{source_label}:{lineno}: {msg}"),
                )
            };
            let stripped = raw_line.trim_end_matches(['\r', '\n']);
            let (chrom, start_s, end_s) = if stripped.contains('\t') {
                let mut fields = stripped.split('\t');
                let c = fields.next().unwrap_or("").trim();
                let s = fields
                    .next()
                    .ok_or_else(|| bad(format!("malformed BED line (expected >= 3 columns): {line}")))?
                    .trim();
                let e = fields
                    .next()
                    .ok_or_else(|| bad(format!("malformed BED line (expected >= 3 columns): {line}")))?
                    .trim();
                (c, s, e)
            } else {
                let mut fields = line.split_whitespace();
                let c = fields
                    .next()
                    .ok_or_else(|| bad("missing contig name".into()))?;
                let s = fields
                    .next()
                    .ok_or_else(|| bad(format!("malformed BED line (expected >= 3 columns): {line}")))?;
                let e = fields
                    .next()
                    .ok_or_else(|| bad(format!("malformed BED line (expected >= 3 columns): {line}")))?;
                (c, s, e)
            };
            if chrom.is_empty() {
                return Err(bad("missing contig name".into()));
            }
            let start: u32 = start_s
                .parse()
                .map_err(|e| bad(format!("invalid BED start {start_s:?}: {e}")))?;
            let end: u32 = end_s
                .parse()
                .map_err(|e| bad(format!("invalid BED end {end_s:?}: {e}")))?;
            if start >= end {
                return Err(bad(format!(
                    "invalid BED interval [{start}, {end}) on {chrom}: start must be < end"
                )));
            }
            by_contig
                .entry(chrom.to_owned())
                .or_default()
                .push((start, end));
        }
        if by_contig.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("{source_label}: target BED contains no callable intervals"),
            ));
        }
        for ivs in by_contig.values_mut() {
            merge_sorted_intervals(ivs);
        }
        Ok(Self { by_contig })
    }

    /// Return sorted, disjoint intervals for `contig`, clamped to `[0, clen)`.
    pub fn intervals_for(&self, contig: &str, clen: u32) -> Vec<(u32, u32)> {
        let Some(raw) = self.by_contig.get(contig) else {
            return Vec::new();
        };
        let mut out = Vec::with_capacity(raw.len());
        for &(s, e) in raw {
            if s >= clen {
                break;
            }
            let ce = e.min(clen);
            if s < ce {
                out.push((s, ce));
            }
        }
        out
    }

    /// Total number of merged intervals across all contigs.
    pub fn total_intervals(&self) -> usize {
        self.by_contig.values().map(Vec::len).sum()
    }

    /// Return `true` if at least one interval intersects `[0, len)` of any contig in `contigs`.
    pub fn intersects_any_contig(&self, contigs: &[(&str, u32)]) -> bool {
        contigs
            .iter()
            .any(|&(name, len)| !self.intervals_for(name, len).is_empty())
    }
}

fn merge_sorted_intervals(ivs: &mut Vec<(u32, u32)>) {
    ivs.sort_unstable();
    let mut merged: Vec<(u32, u32)> = Vec::with_capacity(ivs.len());
    for (s, e) in ivs.drain(..) {
        if let Some(last) = merged.last_mut()
            && s <= last.1
        {
            last.1 = last.1.max(e);
        } else {
            merged.push((s, e));
        }
    }
    *ivs = merged;
}

/// Expand each `[start, end)` interval by `pad` bp on both sides (clamped to `[0, clen)`),
/// merging any overlapping or adjacent padded intervals.
pub fn pad_and_merge_intervals(ivs: &[(u32, u32)], pad: u32, clen: u32) -> Vec<(u32, u32)> {
    let mut padded: Vec<(u32, u32)> = ivs
        .iter()
        .filter_map(|&(s, e)| {
            let ps = s.saturating_sub(pad);
            let pe = e.saturating_add(pad).min(clen);
            (ps < pe).then_some((ps, pe))
        })
        .collect();
    merge_sorted_intervals(&mut padded);
    padded
}

/// Return `true` if half-open `[lo, hi)` overlaps at least one interval in sorted, disjoint `ivs`.
#[inline]
pub fn overlaps_intervals(lo: u32, hi: u32, ivs: &[(u32, u32)]) -> bool {
    if lo >= hi || ivs.is_empty() {
        return false;
    }
    let idx = ivs.partition_point(|&(_, end)| end <= lo);
    idx < ivs.len() && ivs[idx].0 < hi
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_bed_ignores_headers_sorts_and_merges() {
        let text = "\
# comment line
browser position chr1:1-1000
track name=\"targets\" description=\"exome\"

chr1\t500\t600\texon3
chr1\t100\t200\texon1
chr1\t200\t300\texon2_adjacent
chr1\t250\t350\texon2_overlap
chr2\t10\t20
track1\t5\t15
";
        let bed = TargetBed::parse_str(text, "test.bed").unwrap();
        assert_eq!(bed.intervals_for("chr1", 1000), vec![(100, 350), (500, 600)]);
        assert_eq!(bed.intervals_for("chr2", 1000), vec![(10, 20)]);
        assert_eq!(bed.intervals_for("track1", 1000), vec![(5, 15)]);
        assert_eq!(bed.intervals_for("chr3", 1000), Vec::<(u32, u32)>::new());
        // Clamping to contig length
        assert_eq!(bed.intervals_for("chr1", 550), vec![(100, 350), (500, 550)]);
        assert_eq!(bed.intervals_for("chr1", 400), vec![(100, 350)]);
    }

    #[test]
    fn parse_bed_rejects_malformed_lines() {
        for bad in [
            "chr1\t100\n",
            "chr1\t\t100\t200\n",
            "chr1\t-5\t100\n",
            "chr1\tabc\t100\n",
            "chr1\t100\txyz\n",
            "chr1\t200\t200\n",
            "chr1\t300\t200\n",
        ] {
            let err = TargetBed::parse_str(bad, "bad.bed").unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData, "input: {bad:?}");
        }
        let empty_err = TargetBed::parse_str("# only comment\ntrack name=t\n", "empty.bed").unwrap_err();
        assert_eq!(empty_err.kind(), io::ErrorKind::InvalidInput);
    }

    #[test]
    fn pad_merge_and_overlap_queries_handle_boundaries() {
        let ivs = vec![(100, 200), (450, 500), (950, 1000)];
        let padded = pad_and_merge_intervals(&ivs, 200, 1050);
        // [0, 400) and [250, 700) merge to [0, 700); [750, 1050) stays separate
        assert_eq!(padded, vec![(0, 700), (750, 1050)]);

        assert!(!overlaps_intervals(0, 100, &ivs));
        assert!(overlaps_intervals(0, 101, &ivs));
        assert!(overlaps_intervals(199, 250, &ivs));
        assert!(!overlaps_intervals(200, 450, &ivs));
        assert!(overlaps_intervals(200, 451, &ivs));
        assert!(overlaps_intervals(999, 1050, &ivs));
        assert!(!overlaps_intervals(1000, 1050, &ivs));
        assert!(!overlaps_intervals(150, 150, &ivs));
    }
}
