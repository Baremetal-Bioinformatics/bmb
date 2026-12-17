//! Exact single-pass `dupRadar 1.38.0` implementation (`Rsubread 2.20.0` 4-way
//! `featureCounts` with `countReadPairs = TRUE`, `requireBothEndsMapped = FALSE`,
//! `countChimericFragments = TRUE`, `primaryOnly = FALSE` + R `glm(binomial("logit"))`
//! IRLS fit via Householder QR).
//!
//! Produces:
//! - `<sample>_dupMatrix.txt` (including exact upstream column typo `PKMMulti`)
//! - `<sample>_intercept_slope.txt` (including trailing space on line 1)

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use bmb_io::bam::{RecordView, aux_value_len};

use crate::r_fmt::write_r_double;

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

// ---------------------------------------------------------------------------
// GTF exon annotation index matching Rsubread 2.20.0 `featureCounts`
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct Exon {
    start: u32,
    end: u32,   // 1-based inclusive
    strand: u8, // 0 = +, 1 = -, 255 = .
    gene_idx: u32,
}

struct ChromExons {
    exons: Vec<Exon>,
    prefix_max_end: Vec<u32>,
}

/// Immutable GTF exon annotation for `dupRadar`, preserving first-seen `gene_id` order
/// and exact Subread union `geneLength`.
pub struct DupRadarAnnotation {
    pub gene_ids: Vec<String>,
    pub gene_lengths: Vec<u32>,
    chroms: Vec<ChromExons>,
    by_name: HashMap<String, usize>,
}

impl DupRadarAnnotation {
    pub fn from_gtf_file(path: &Path, feature_type: &str) -> io::Result<Self> {
        Self::from_gtf(BufReader::new(File::open(path)?), feature_type)
    }

    pub fn from_gtf<R: BufRead>(mut reader: R, feature_type: &str) -> io::Result<Self> {
        let mut gene_ids: Vec<String> = Vec::new();
        let mut gene_map: HashMap<String, u32> = HashMap::new();
        let mut chroms: Vec<ChromExons> = Vec::new();
        let mut by_name: HashMap<String, usize> = HashMap::new();
        let mut line = String::with_capacity(1024);

        loop {
            line.clear();
            if reader.read_line(&mut line)? == 0 {
                break;
            }
            let s = line.trim_end_matches(['\r', '\n']);
            if s.is_empty() || s.starts_with('#') {
                continue;
            }
            let mut cols = s.split('\t');
            let Some(chr_name) = cols.next() else { continue };
            let Some(_source) = cols.next() else { continue };
            let Some(feat) = cols.next() else { continue };
            if !feature_type.split(',').any(|t| t == feat) {
                continue;
            }
            let Some(start_s) = cols.next() else { continue };
            let Some(end_s) = cols.next() else { continue };
            let Some(_score) = cols.next() else { continue };
            let Some(strand_s) = cols.next() else { continue };
            let Some(_frame) = cols.next() else { continue };
            let Some(attrs) = cols.next() else { continue };

            let gene_id = parse_subread_attr(attrs, "gene_id")
                .ok_or_else(|| invalid("GTF exon missing gene_id attribute"))?;
            let start: u32 = start_s
                .parse()
                .map_err(|_| invalid(format!("invalid GTF start: {start_s}")))?;
            let end: u32 = end_s
                .parse()
                .map_err(|_| invalid(format!("invalid GTF end: {end_s}")))?;
            if start == 0 || end < start {
                return Err(invalid(format!("invalid GTF interval [{start}, {end}]")));
            }
            let strand = match strand_s {
                "+" => 0u8,
                "-" => 1u8,
                _ => 255u8,
            };

            let gene_idx = if let Some(&id) = gene_map.get(&gene_id) {
                id
            } else {
                let id = gene_ids.len() as u32;
                gene_map.insert(gene_id.clone(), id);
                gene_ids.push(gene_id);
                id
            };

            let chr_idx = if let Some(&idx) = by_name.get(chr_name) {
                idx
            } else {
                let idx = chroms.len();
                by_name.insert(chr_name.to_owned(), idx);
                chroms.push(ChromExons {
                    exons: Vec::new(),
                    prefix_max_end: Vec::new(),
                });
                idx
            };

            chroms[chr_idx].exons.push(Exon {
                start,
                end,
                strand,
                gene_idx,
            });
        }

        if gene_ids.is_empty() {
            return Err(invalid("no exon features loaded from GTF for dupRadar"));
        }

        for chr in &mut chroms {
            chr.exons.sort_by_key(|e| (e.start, e.end));
            let mut max_e = 0u32;
            chr.prefix_max_end = chr
                .exons
                .iter()
                .map(|e| {
                    max_e = max_e.max(e.end);
                    max_e
                })
                .collect();
        }

        // Compute Subread exact union geneLength per gene (partitioned by (chrom, strand)).
        let mut per_gene: Vec<Vec<(usize, u8, u32, u32)>> = vec![Vec::new(); gene_ids.len()];
        for (c_idx, chr) in chroms.iter().enumerate() {
            for e in &chr.exons {
                per_gene[e.gene_idx as usize].push((c_idx, e.strand, e.start, e.end));
            }
        }
        let mut gene_lengths = Vec::with_capacity(gene_ids.len());
        for mut ivs in per_gene {
            ivs.sort_unstable();
            let mut len = 0u32;
            let mut prev_part: Option<(usize, u8)> = None;
            let mut union_end = 0u32;
            for (c_idx, strand, start, end) in ivs {
                if prev_part != Some((c_idx, strand)) {
                    prev_part = Some((c_idx, strand));
                    union_end = 0;
                }
                len = len.wrapping_add(end.saturating_sub(union_end.max(start - 1)));
                union_end = union_end.max(end);
            }
            gene_lengths.push(len);
        }

        Ok(Self {
            gene_ids,
            gene_lengths,
            chroms,
            by_name,
        })
    }

    fn resolve_chrom(&self, name: &str) -> Option<usize> {
        self.by_name.get(name).copied().or_else(|| {
            if let Some(short) = name.strip_prefix("chr") {
                self.by_name.get(short).copied()
            } else if name.len() <= 2 {
                self.by_name.get(&format!("chr{name}")).copied()
            } else {
                None
            }
        })
    }

    #[inline]
    fn query_hits(
        &self,
        chr_idx: usize,
        begin: u32,
        end: u32,
        read_strand: u8,
        strand_mode: u8,
        hits: &mut Vec<u32>,
    ) {
        let chr = &self.chroms[chr_idx];
        let lo = chr.prefix_max_end.partition_point(|&e| e < begin);
        let hi = chr.exons.partition_point(|e| e.start <= end);
        for exon in &chr.exons[lo..hi] {
            if exon.end >= begin
                && match strand_mode {
                    0 => true,
                    1 => exon.strand == read_strand,
                    _ => exon.strand != read_strand,
                }
            {
                hits.push(exon.gene_idx);
            }
        }
    }
}

/// Parse GTF/GFF attribute value matching Subread's parser (last repeated key wins).
fn parse_subread_attr(attrs: &str, key: &str) -> Option<String> {
    let mut rest = attrs.trim_end_matches(['\r', '\n']);
    let mut found = None;
    while !rest.is_empty() {
        rest = rest.trim_start_matches(' ');
        if rest.is_empty() {
            break;
        }
        let n = rest.find([' ', '=', '"'])?;
        let name = &rest[..n];
        if name.is_empty() {
            return None;
        }
        rest = rest[n..].trim_start_matches([' ', '=']);
        let value;
        if let Some(quoted) = rest.strip_prefix('"') {
            let end = quoted.find('"')?;
            value = &quoted[..end];
            rest = quoted[end + 1..].trim_start_matches(' ');
        } else {
            let end = rest.find(';').unwrap_or(rest.len());
            value = &rest[..end];
            rest = &rest[end..];
        }
        if name == key {
            found = Some(value.trim().to_owned());
        }
        rest = rest.strip_prefix(';').unwrap_or(rest);
    }
    found.filter(|v| !v.is_empty())
}

// ---------------------------------------------------------------------------
// Compact per-mate sorted unique gene set & Subread paired-end voting rule
// ---------------------------------------------------------------------------

/// Compact sorted unique set of gene indices overlapped by one read mate.
/// Avoids heap allocation for the 99.9%+ case of 0, 1, or 2 overlapped genes.
#[derive(Clone, Debug, PartialEq, Eq)]
enum MateHits {
    Empty,
    One(u32),
    Two(u32, u32),
    Many(Box<[u32]>),
}

impl MateHits {
    fn from_scratch(buf: &mut Vec<u32>) -> Self {
        if buf.is_empty() {
            return Self::Empty;
        }
        buf.sort_unstable();
        buf.dedup();
        match buf.as_slice() {
            [] => Self::Empty,
            [a] => Self::One(*a),
            [a, b] => Self::Two(*a, *b),
            slice => Self::Many(slice.into()),
        }
    }

    #[inline]
    fn unique_singleton(&self) -> Option<usize> {
        match *self {
            Self::One(g) => Some(g as usize),
            _ => None,
        }
    }

    /// Subread `readSummary.c` paired-end meta-feature voting rule (`useMetaFeatures=TRUE`,
    /// `allowMultiOverlap=FALSE`): each mate casts 1 vote for every unique gene it overlaps.
    /// A gene overlapped by both mates (2 votes) beats any gene overlapped by only one mate
    /// (1 vote); ties at the maximum vote count are `Unassigned_Ambiguity` (`None`).
    #[inline]
    fn resolve_pair(&self, other: &Self) -> Option<usize> {
        match (self, other) {
            (Self::Empty, Self::Empty) => None,
            (Self::One(a), Self::Empty) | (Self::Empty, Self::One(a)) => Some(*a as usize),
            (Self::One(a), Self::One(b)) => {
                if a == b {
                    Some(*a as usize)
                } else {
                    None
                }
            }
            (Self::Empty, _) | (_, Self::Empty) => None,
            _ => {
                let mut tmp_a = [0u32; 2];
                let mut tmp_b = [0u32; 2];
                let a = self.as_slice(&mut tmp_a);
                let b = other.as_slice(&mut tmp_b);
                let (mut i, mut j) = (0usize, 0usize);
                let mut shared_count = 0usize;
                let mut shared_gene = 0u32;
                while i < a.len() && j < b.len() {
                    match a[i].cmp(&b[j]) {
                        std::cmp::Ordering::Less => i += 1,
                        std::cmp::Ordering::Greater => j += 1,
                        std::cmp::Ordering::Equal => {
                            shared_count += 1;
                            shared_gene = a[i];
                            if shared_count >= 2 {
                                return None;
                            }
                            i += 1;
                            j += 1;
                        }
                    }
                }
                if shared_count == 1 {
                    Some(shared_gene as usize)
                } else {
                    None
                }
            }
        }
    }

    #[inline]
    fn as_slice<'a>(&'a self, tmp: &'a mut [u32; 2]) -> &'a [u32] {
        match self {
            Self::Empty => &[],
            Self::One(a) => {
                tmp[0] = *a;
                &tmp[..1]
            }
            Self::Two(a, b) => {
                tmp[0] = *a;
                tmp[1] = *b;
                &tmp[..2]
            }
            Self::Many(b) => b,
        }
    }
}

/// Read both `NH` (default 1) and `HI` (default 0) integer tags in a single aux scan.
#[inline]
fn read_nh_hi_tags(rec: RecordView<'_>) -> (i64, i32) {
    let Some(mut aux) = rec.aux() else {
        return (1, 0);
    };
    let mut nh = 1i64;
    let mut hi = 0i32;
    let mut seen_nh = false;
    let mut seen_hi = false;
    while aux.len() >= 3 {
        let ty = aux[2];
        let body = &aux[3..];
        let Some(len) = aux_value_len(ty, body).filter(|&n| n <= body.len()) else {
            break;
        };
        let tag = &aux[..2];
        if tag == b"NH" {
            nh = match ty {
                b'c' | b'C' => i64::from(body[0]),
                b's' | b'S' => i64::from(u16::from_le_bytes(body[..2].try_into().unwrap())),
                b'i' | b'I' => i64::from(i32::from_le_bytes(body[..4].try_into().unwrap())),
                _ => 1,
            };
            seen_nh = true;
            if seen_hi {
                break;
            }
        } else if tag == b"HI" {
            hi = match ty {
                b'c' | b'C' => i32::from(body[0]),
                b's' | b'S' => i32::from(u16::from_le_bytes(body[..2].try_into().unwrap())),
                b'i' | b'I' => i32::from_le_bytes(body[..4].try_into().unwrap()),
                _ => 0,
            };
            seen_hi = true;
            if seen_nh {
                break;
            }
        }
        aux = &body[len..];
    }
    (nh, hi)
}

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// Which of `of` shares a read name belongs to. Names differ mostly at the end.
#[inline]
fn share_of(name: &[u8], of: usize) -> usize {
    let tail = name.last_chunk::<8>().map_or_else(
        || name.iter().fold(0, |word, &b| word << 8 | u64::from(b)),
        |tail| u64::from_le_bytes(*tail),
    );
    (splitmix64(tail) % of as u64) as usize
}

#[inline]
fn hash_bytes_128(data: &[u8]) -> (u64, u64) {
    let mut h1 = splitmix64((data.len() as u64) ^ 0x243f_6a88_85a3_08d3);
    let mut h2 = splitmix64((data.len() as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15));
    let mut i = 0;
    while i + 8 <= data.len() {
        let word = u64::from_le_bytes(data[i..i + 8].try_into().unwrap());
        h1 = splitmix64(h1 ^ word);
        h2 = splitmix64(h2.rotate_left(17) ^ word.wrapping_mul(0xd6e8_feb8_6659_fd93));
        i += 8;
    }
    if i < data.len() {
        let mut word = 0u64;
        for (k, &b) in data[i..].iter().enumerate() {
            word |= (b as u64) << (k * 8);
        }
        h1 = splitmix64(h1 ^ word);
        h2 = splitmix64(h2.rotate_left(17) ^ word.wrapping_mul(0xd6e8_feb8_6659_fd93));
    }
    (h1, h2)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct PairKey {
    qname_h1: u64,
    qname_h2: u64,
    hi: i32,
    lo_tid: i32,
    lo_pos: i32,
    hi_tid: i32,
    hi_pos: i32,
}

#[derive(Clone, Debug)]
struct OpenMate {
    hits: MateHits,
    flags: u8, // bit 0: is_r1, bit 1: is_dup, bit 2: is_multi
}

impl OpenMate {
    #[inline]
    fn new(hits: MateHits, is_r1: bool, is_dup: bool, is_multi: bool) -> Self {
        let flags = u8::from(is_r1) | (u8::from(is_dup) << 1) | (u8::from(is_multi) << 2);
        Self { hits, flags }
    }
    #[inline]
    fn is_r1(&self) -> bool {
        (self.flags & 1) != 0
    }
    #[inline]
    fn is_dup(&self) -> bool {
        (self.flags & 2) != 0
    }
    #[inline]
    fn is_multi(&self) -> bool {
        (self.flags & 4) != 0
    }
}

/// Configuration for `dupRadar 1.38.0`.
#[derive(Clone, Debug)]
pub struct DupRadarConfig {
    pub sample_name: String,
    /// `0` = unstranded, `1` = forward, `2` = reverse.
    pub stranded: u8,
    pub paired_end: bool,
}

/// Single-pass streaming 4-way `Rsubread::featureCounts` accumulator for `dupRadar 1.38.0`.
pub struct DupRadarAccumulator<'a> {
    cfg: DupRadarConfig,
    ann: &'a DupRadarAnnotation,
    tid_to_chr: Vec<Option<usize>>,

    // 4 count vectors across all genes
    all_counts_multi: Vec<u64>,
    filtered_counts_multi: Vec<u64>,
    all_counts: Vec<u64>,
    filtered_counts: Vec<u64>,

    // Total mapped fragments (`sum(stat) - Unassigned_Unmapped`) for `mhdup` and `nomhdup`
    n_mapped_mh: u64,
    n_mapped_nomh: u64,

    // Open-mate table for coordinate-sorted PE fragment assembly (`countReadPairs = TRUE`)
    open_mates: HashMap<PairKey, OpenMate>,
    open_overflow: HashMap<PairKey, Vec<OpenMate>>,

    // Reusable per-read gene-hit scratch buffer
    hits_buf: Vec<u32>,
}

impl<'a> DupRadarAccumulator<'a> {
    pub fn new(cfg: DupRadarConfig, ann: &'a DupRadarAnnotation, chrom_names: &[String]) -> Self {
        let n_genes = ann.gene_ids.len();
        let tid_to_chr = chrom_names.iter().map(|n| ann.resolve_chrom(n)).collect();
        Self {
            cfg,
            ann,
            tid_to_chr,
            all_counts_multi: vec![0; n_genes],
            filtered_counts_multi: vec![0; n_genes],
            all_counts: vec![0; n_genes],
            filtered_counts: vec![0; n_genes],
            n_mapped_mh: 0,
            n_mapped_nomh: 0,
            open_mates: HashMap::with_capacity(16384),
            open_overflow: HashMap::new(),
            hits_buf: Vec::with_capacity(16),
        }
    }

    #[inline]
    fn eval_read_hits(&mut self, rec: RecordView<'_>) -> MateHits {
        let tid = rec.ref_id();
        let Some(chr_idx) = usize::try_from(tid)
            .ok()
            .and_then(|t| self.tid_to_chr.get(t))
            .copied()
            .flatten()
        else {
            return MateHits::Empty;
        };
        let pos = rec.pos();
        if pos < 0 {
            return MateHits::Empty;
        }
        let flag = rec.flag();
        let read_strand = u8::from((flag & 0x10) != 0) ^ u8::from((flag & 0x80) != 0);
        self.hits_buf.clear();

        let mut cursor = pos as u32 + 1;
        let mut start = cursor;
        let mut length = 0u16;
        let mut sections = 0usize;

        for c in rec.cigar() {
            let len = c >> 4;
            match c & 0xf {
                0 | 7 | 8 => {
                    cursor = cursor.wrapping_add(len);
                    length = length.wrapping_add(len as u16);
                }
                1..=3 => {
                    if sections < 65536 {
                        self.ann.query_hits(
                            chr_idx,
                            start,
                            start.wrapping_add(u32::from(length)).wrapping_sub(1),
                            read_strand,
                            self.cfg.stranded,
                            &mut self.hits_buf,
                        );
                        sections += 1;
                    }
                    if matches!(c & 0xf, 2 | 3) {
                        cursor = cursor.wrapping_add(len);
                    }
                    start = cursor;
                    length = 0;
                }
                _ => {}
            }
        }
        if length > 0 && sections < 65536 {
            self.ann.query_hits(
                chr_idx,
                start,
                start.wrapping_add(u32::from(length)).wrapping_sub(1),
                read_strand,
                self.cfg.stranded,
                &mut self.hits_buf,
            );
        }
        MateHits::from_scratch(&mut self.hits_buf)
    }

    #[inline]
    fn tally_gene(&mut self, gene: Option<usize>, is_dup: bool, is_multi: bool) {
        self.n_mapped_mh += 1;
        self.n_mapped_nomh += 1;
        if let Some(g) = gene {
            self.all_counts_multi[g] += 1;
            if !is_dup {
                self.filtered_counts_multi[g] += 1;
            }
            if !is_multi {
                self.all_counts[g] += 1;
                if !is_dup {
                    self.filtered_counts[g] += 1;
                }
            }
        }
    }

    /// An empty accumulator for the same stream.
    pub fn fresh(&self) -> Self {
        let n_genes = self.ann.gene_ids.len();
        Self {
            cfg: self.cfg.clone(),
            ann: self.ann,
            tid_to_chr: self.tid_to_chr.clone(),
            all_counts_multi: vec![0; n_genes],
            filtered_counts_multi: vec![0; n_genes],
            all_counts: vec![0; n_genes],
            filtered_counts: vec![0; n_genes],
            n_mapped_mh: 0,
            n_mapped_nomh: 0,
            open_mates: HashMap::new(),
            open_overflow: HashMap::new(),
            hits_buf: Vec::new(),
        }
    }

    /// [`Self::push_record`] for one of `of` accumulators that share the stream
    /// by read name, so mates always meet. Give each every record, then join
    /// them with [`Self::merge`].
    #[inline]
    pub fn push_share(&mut self, rec: RecordView<'_>, share: usize, of: usize) {
        if of == 1 || share_of(rec.read_name(), of) == share {
            self.push_record(rec);
        }
    }

    /// Add what another share of the same stream counted.
    pub fn merge(&mut self, other: Self) {
        for (into, from) in [
            (&mut self.all_counts_multi, &other.all_counts_multi),
            (&mut self.filtered_counts_multi, &other.filtered_counts_multi),
            (&mut self.all_counts, &other.all_counts),
            (&mut self.filtered_counts, &other.filtered_counts),
        ] {
            for (into, from) in into.iter_mut().zip(from) {
                *into += from;
            }
        }
        self.n_mapped_mh += other.n_mapped_mh;
        self.n_mapped_nomh += other.n_mapped_nomh;
        // Orphans. Two shares never hold the same read name.
        self.open_mates.extend(other.open_mates);
        self.open_overflow.extend(other.open_overflow);
    }

    /// Consume one BAM record in a streaming pass.
    #[inline]
    pub fn push_record(&mut self, rec: RecordView<'_>) {
        let flag = rec.flag();
        if (flag & 0x4) != 0 {
            // Unmapped record: excluded from N_pass (Unassigned_Unmapped).
            return;
        }
        let is_dup = (flag & 0x400) != 0;
        let (nh, hi_tag) = read_nh_hi_tags(rec);
        let is_multi = nh > 1;
        let hits = self.eval_read_hits(rec);

        if !self.cfg.paired_end || (flag & 0x1) == 0 || (flag & 0x8) != 0 {
            // Single-end, unpaired, or mate-unmapped singleton (`requireBothEndsMapped = FALSE`).
            self.tally_gene(hits.unique_singleton(), is_dup, is_multi);
            return;
        }

        let is_r1 = (flag & 0x40) != 0;
        let a = (rec.ref_id(), rec.pos());
        let b = (rec.mate_ref_id(), rec.mate_pos());
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
        let (qname_h1, qname_h2) = hash_bytes_128(rec.read_name());
        let key = PairKey {
            qname_h1,
            qname_h2,
            hi: hi_tag,
            lo_tid: lo.0,
            lo_pos: lo.1,
            hi_tid: hi.0,
            hi_pos: hi.1,
        };

        // Fast path: check single-slot map first.
        if let Some(existing_is_r1) = self.open_mates.get(&key).map(OpenMate::is_r1) {
            if existing_is_r1 != is_r1 {
                let mate = self.open_mates.remove(&key).unwrap();
                // Promote one from overflow if present.
                if let Some(vec) = self.open_overflow.get_mut(&key) {
                    if let Some(next) = vec.pop() {
                        self.open_mates.insert(key, next);
                    }
                    if vec.is_empty() {
                        self.open_overflow.remove(&key);
                    }
                }
                let gene = mate.hits.resolve_pair(&hits);
                self.tally_gene(gene, mate.is_dup() || is_dup, mate.is_multi() || is_multi);
                return;
            }
            // Same mate side already in primary slot; check overflow for opposite mate.
            if let Some(vec) = self.open_overflow.get_mut(&key)
                && let Some(idx) = vec.iter().position(|m| m.is_r1() != is_r1)
            {
                let mate = vec.swap_remove(idx);
                if vec.is_empty() {
                    self.open_overflow.remove(&key);
                }
                let gene = mate.hits.resolve_pair(&hits);
                self.tally_gene(gene, mate.is_dup() || is_dup, mate.is_multi() || is_multi);
                return;
            }
            self.open_overflow
                .entry(key)
                .or_default()
                .push(OpenMate::new(hits, is_r1, is_dup, is_multi));
        } else {
            self.open_mates
                .insert(key, OpenMate::new(hits, is_r1, is_dup, is_multi));
        }
    }

    /// Flush any remaining orphan mates as singletons, compute derived columns & GLM fit.
    pub fn finish(mut self) -> DupRadarOutput {
        // Flush any unpaired orphans remaining at EOF as singletons (`requireBothEndsMapped = FALSE`).
        let orphans: Vec<OpenMate> = self
            .open_mates
            .drain()
            .map(|(_, m)| m)
            .chain(self.open_overflow.drain().flat_map(|(_, v)| v))
            .collect();
        for m in orphans {
            self.tally_gene(m.hits.unique_singleton(), m.is_dup(), m.is_multi());
        }

        let n_genes = self.ann.gene_ids.len();
        let scale_mh = 1e6 / (self.n_mapped_mh as f64);
        let scale_nomh = 1e6 / (self.n_mapped_nomh as f64);

        let mut rows = Vec::with_capacity(n_genes);
        let mut glm_x = Vec::new();
        let mut glm_y = Vec::new();

        for g in 0..n_genes {
            let gl = self.ann.gene_lengths[g];
            let ac_m = self.all_counts_multi[g];
            let fc_m = self.filtered_counts_multi[g];
            let dups_m = ac_m - fc_m;
            let dr_m = if ac_m == 0 {
                f64::NAN
            } else {
                dups_m as f64 / ac_m as f64
            };
            let rpk_m = (ac_m as f64) * (1000.0 / (gl as f64));
            let pkm_m = rpk_m * scale_mh;

            let ac = self.all_counts[g];
            let fc = self.filtered_counts[g];
            let dups = ac - fc;
            let dr = if ac == 0 {
                f64::NAN
            } else {
                dups as f64 / ac as f64
            };
            let rpk = (ac as f64) * (1000.0 / (gl as f64));
            let rpkm = rpk * scale_nomh;

            if ac > 0 {
                glm_x.push(log10_rpk(rpk));
                glm_y.push(dr);
            }

            rows.push(DupMatrixRow {
                gene_id: self.ann.gene_ids[g].clone(),
                gene_length: gl,
                all_counts_multi: ac_m,
                filtered_counts_multi: fc_m,
                dup_rate_multi: dr_m,
                dups_per_id_multi: dups_m,
                rpk_multi: rpk_m,
                pkm_multi: pkm_m,
                all_counts: ac,
                filtered_counts: fc,
                dup_rate: dr,
                dups_per_id: dups,
                rpk,
                rpkm,
            });
        }

        let (beta0, beta1) = fit_binomial_logit_glm(&glm_x, &glm_y);
        let intercept = libm::exp(beta0);
        let slope = libm::exp(beta1);

        DupRadarOutput {
            sample_name: self.cfg.sample_name,
            n_mapped_mh: self.n_mapped_mh,
            n_mapped_nomh: self.n_mapped_nomh,
            rows,
            beta0,
            beta1,
            intercept,
            slope,
        }
    }
}

// ---------------------------------------------------------------------------
// R 4.4.3 binomial(logit) IRLS and two-column Householder least squares
// ---------------------------------------------------------------------------

/// RPK is always finite, positive and normal here. Use the range reduction
/// and split log10(2) constants from the oracle's glibc e_log10.c, with
/// portable ln for the reduced argument.
fn log10_rpk(x: f64) -> f64 {
    const LOG10_2_HI: f64 = f64::from_bits(0x3fd3_4413_509f_6000);
    const LOG10_2_LO: f64 = f64::from_bits(0x3d59_fef3_11f1_2b36);
    let bits = x.to_bits();
    let exponent = (bits >> 52) as i32 - 1023;
    let shift = i32::from(exponent < 0);
    let fraction = f64::from_bits((bits & ((1 << 52) - 1)) | ((1023 - shift) as u64) << 52);
    let n = f64::from(exponent + shift);
    let reduced = n * LOG10_2_LO + std::f64::consts::LOG10_E * libm::log(fraction);
    reduced + n * LOG10_2_HI
}

fn y_log_y(y: f64, mu: f64) -> f64 {
    if y == 0.0 {
        0.0
    } else {
        y * libm::log(y / mu)
    }
}

fn binomial_deviance(ys: &[f64], mus: &[f64]) -> f64 {
    let mut dev = crate::r_fmt::DoubleDouble::ZERO;
    for (&y, &mu) in ys.iter().zip(mus) {
        dev.add_f64(2.0 * (y_log_y(y, mu) + y_log_y(1.0 - y, 1.0 - mu)));
    }
    dev.to_f64()
}

// R's family.c uses exp(eta) / (1 + exp(eta)) and a separate derivative.
fn logit_mean(eta: f64) -> f64 {
    let t = if eta < -30.0 {
        f64::EPSILON
    } else if eta > 30.0 {
        1.0 / f64::EPSILON
    } else {
        libm::exp(eta)
    };
    t / (1.0 + t)
}

fn initial_binomial_logit(y: f64) -> (f64, f64) {
    let mustart = (y + 0.5) * 0.5;
    let eta = libm::log(mustart / (1.0 - mustart));
    // glm.fit derives its starting means from eta, rounding the link twice.
    (eta, logit_mean(eta))
}

fn logit_derivative(eta: f64) -> f64 {
    if !(-30.0..=30.0).contains(&eta) {
        f64::EPSILON
    } else {
        let t = libm::exp(eta);
        let denom = 1.0 + t;
        t / (denom * denom)
    }
}

fn norm(x: &[f64]) -> f64 {
    x.iter().map(|v| v * v).sum::<f64>().sqrt()
}

fn reflect(column: &mut [f64], signed_norm: f64) -> f64 {
    // LINPACK dqrdc2 scales by the reciprocal of the signed norm.
    let scale = 1.0 / signed_norm;
    for v in &mut *column {
        *v *= scale;
    }
    column[0] += 1.0;
    -signed_norm
}

fn apply_reflection(column: &[f64], rhs: &mut [f64]) {
    let dot: f64 = column.iter().zip(&*rhs).map(|(a, b)| a * b).sum();
    let scale = -dot / column[0];
    for (target, &v) in rhs.iter_mut().zip(column) {
        *target += scale * v;
    }
}

fn qr_solve_2(a0: &mut [f64], a1: &mut [f64], rhs: &mut [f64]) -> (f64, f64) {
    if a0.len() == 1 {
        return (rhs[0] / a0[0], f64::NAN);
    }
    let nrm1 = norm(a1);
    let nrm0 = norm(a0).copysign(a0[0]);
    let r00 = reflect(a0, nrm0);
    apply_reflection(a0, a1);
    apply_reflection(a0, rhs);

    let qr_tail = &mut a1[1..];
    let tail_norm = norm(qr_tail);
    // dqrdc2 moves a negligible column behind the rank boundary.
    if tail_norm == 0.0 || tail_norm < nrm1 * (1e-8 / 1000.0) {
        return (rhs[0] / r00, f64::NAN);
    }
    let r11 = if qr_tail.len() == 1 {
        qr_tail[0]
    } else {
        let r11 = reflect(qr_tail, tail_norm.copysign(qr_tail[0]));
        apply_reflection(qr_tail, &mut rhs[1..]);
        r11
    };
    // LINPACK dqrsl solves the upper triangular system by backward updates.
    let beta1 = rhs[1] / r11;
    let beta0 = (rhs[0] + (-beta1) * a1[0]) / r00;
    (beta0, beta1)
}

/// Fit R's unweighted binomial(logit) model. A rank-deficient slope is NA,
/// represented here as NaN, and participates in the iteration as zero.
pub fn fit_binomial_logit_glm(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    if xs.is_empty() {
        return (f64::NAN, f64::NAN);
    }
    let (mut eta, mut mus): (Vec<_>, Vec<_>) = ys.iter().copied().map(initial_binomial_logit).unzip();
    let mut dev_old = binomial_deviance(ys, &mus);
    let (mut beta0, mut beta1) = (f64::NAN, f64::NAN);

    let mut a0 = Vec::with_capacity(xs.len());
    let mut a1 = Vec::with_capacity(xs.len());
    let mut rhs = Vec::with_capacity(xs.len());
    for _ in 0..25 {
        a0.clear();
        a1.clear();
        rhs.clear();
        for ((&x, &y), (&e, &mu)) in xs.iter().zip(ys).zip(eta.iter().zip(&mus)) {
            let derivative = logit_derivative(e);
            let w = ((derivative * derivative) / (mu * (1.0 - mu))).sqrt();
            let z = e + (y - mu) / derivative;
            a0.push(w);
            a1.push(w * x);
            rhs.push(w * z);
        }
        (beta0, beta1) = qr_solve_2(&mut a0, &mut a1, &mut rhs);
        let slope = if beta1.is_nan() { 0.0 } else { beta1 };
        for ((e, mu), &x) in eta.iter_mut().zip(&mut mus).zip(xs) {
            *e = beta0 + slope * x;
            *mu = logit_mean(*e);
        }
        let dev = binomial_deviance(ys, &mus);
        if (dev - dev_old).abs() / (0.1 + dev.abs()) < 1e-8 {
            break;
        }
        dev_old = dev;
    }
    (beta0, beta1)
}

// ---------------------------------------------------------------------------
// Output structs & writers
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct DupMatrixRow {
    pub gene_id: String,
    pub gene_length: u32,
    pub all_counts_multi: u64,
    pub filtered_counts_multi: u64,
    pub dup_rate_multi: f64,
    pub dups_per_id_multi: u64,
    pub rpk_multi: f64,
    pub pkm_multi: f64,
    pub all_counts: u64,
    pub filtered_counts: u64,
    pub dup_rate: f64,
    pub dups_per_id: u64,
    pub rpk: f64,
    pub rpkm: f64,
}

#[derive(Clone, Debug)]
pub struct DupRadarOutput {
    pub sample_name: String,
    pub n_mapped_mh: u64,
    pub n_mapped_nomh: u64,
    pub rows: Vec<DupMatrixRow>,
    pub beta0: f64,
    pub beta1: f64,
    pub intercept: f64,
    pub slope: f64,
}

impl DupRadarOutput {
    /// Format `<sample>_dupMatrix.txt` with exact R `write.table` formatting and
    /// upstream `PKMMulti` column name.
    pub fn write_dup_matrix<W: Write>(&self, out: W) -> io::Result<()> {
        let mut w = BufWriter::new(out);
        w.write_all(
            b"ID\tgeneLength\tallCountsMulti\tfilteredCountsMulti\tdupRateMulti\tdupsPerIdMulti\tRPKMulti\tPKMMulti\tallCounts\tfilteredCounts\tdupRate\tdupsPerId\tRPK\tRPKM\n",
        )?;
        let mut buf = String::with_capacity(128);
        for r in &self.rows {
            buf.clear();
            buf.push_str(&r.gene_id);
            buf.push('\t');
            let _ = std::fmt::Write::write_fmt(
                &mut buf,
                format_args!(
                    "{}\t{}\t{}\t",
                    r.gene_length, r.all_counts_multi, r.filtered_counts_multi
                ),
            );
            write_r_double(&mut buf, r.dup_rate_multi);
            let _ = std::fmt::Write::write_fmt(&mut buf, format_args!("\t{}\t", r.dups_per_id_multi));
            write_r_double(&mut buf, r.rpk_multi);
            buf.push('\t');
            write_r_double(&mut buf, r.pkm_multi);
            let _ = std::fmt::Write::write_fmt(
                &mut buf,
                format_args!("\t{}\t{}\t", r.all_counts, r.filtered_counts),
            );
            write_r_double(&mut buf, r.dup_rate);
            let _ = std::fmt::Write::write_fmt(&mut buf, format_args!("\t{}\t", r.dups_per_id));
            write_r_double(&mut buf, r.rpk);
            buf.push('\t');
            write_r_double(&mut buf, r.rpkm);
            buf.push('\n');
            w.write_all(buf.as_bytes())?;
        }
        w.flush()
    }

    /// Format `<sample>_intercept_slope.txt` reproducing the exact trailing space on line 1.
    pub fn format_intercept_slope(&self) -> String {
        let mut s = String::with_capacity(180);
        s.push_str(&self.sample_name);
        s.push_str(" - dupRadar Int (duprate at low read counts): ");
        write_r_double(&mut s, self.intercept);
        s.push_str(" \n"); // Exact upstream trailing space from R `cat(..., fill=TRUE)`
        s.push_str(&self.sample_name);
        s.push_str(" - dupRadar Sl (progression of the duplication rate): ");
        write_r_double(&mut s, self.slope);
        s.push('\n');
        s
    }

    /// Write both published files into `<dupradar_dir>/{gene_data,intercepts_slope}/`.
    pub fn write_nfcore_tree(&self, dupradar_dir: &Path) -> io::Result<()> {
        let gd = dupradar_dir.join("gene_data");
        let is = dupradar_dir.join("intercepts_slope");
        std::fs::create_dir_all(&gd)?;
        std::fs::create_dir_all(&is)?;
        self.write_dup_matrix(File::create(
            gd.join(format!("{}_dupMatrix.txt", self.sample_name)),
        )?)?;
        std::fs::write(
            is.join(format!("{}_intercept_slope.txt", self.sample_name)),
            self.format_intercept_slope(),
        )?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn glm_initial_mean_rounds_through_the_link_inverse() {
        // tier0 positive-count row 44, where R and the portable log agree.
        let response = f64::from_bits(0x3f85_c988_2b93_1057);
        let (eta, mu) = initial_binomial_logit(response);
        assert_eq!(eta.to_bits(), 0xbff1_2087_2c78_aa92);
        assert_eq!(mu.to_bits(), 0x3fd0_5726_20ae_4c40);
    }

    #[test]
    fn glm_keeps_intercept_for_constant_rpk() {
        let (beta0, beta1) =
            fit_binomial_logit_glm(&[log10_rpk(0.3125); 4], &[0.0, 0.25, 0.75, 0.5]);
        // dupRadar 1.38.0 / R 4.4.3 prints this intercept and an NA slope.
        assert_eq!(crate::r_fmt::format_r_double(libm::exp(beta0)), "0.600000000003962");
        assert_eq!(crate::r_fmt::format_r_double(libm::exp(beta1)), "NA");
    }

    #[test]
    fn glm_matches_printed_r_coefficients_for_synthetic_rpk() {
        use crate::r_fmt::format_r_double;
        let xs = [0.3125, 0.5625, 0.78, 1.03, 1.5, 2.7, 6.9, 9.4].map(log10_rpk);
        let ys = [0.0, 0.25, 0.125, 0.25, 0.5, 0.625, 0.5, 0.75];
        // The glibc-backed oracle differs here from Apple's system log10.
        assert_eq!(xs[0].to_bits(), 0xbfe0_2a30_498e_b0fe);
        let (beta0, beta1) = fit_binomial_logit_glm(&xs, &ys);
        assert_eq!(format_r_double(libm::exp(beta0)), "0.355771337368453");
        assert_eq!(format_r_double(libm::exp(beta1)), "8.41021115543814");
    }

    #[test]
    fn glm_recovers_known_logistic_curve() {
        let true_b0 = -4.0f64;
        let true_b1 = 1.5f64;
        let xs: Vec<f64> = (0..50).map(|i| -1.0 + 0.1 * i as f64).collect();
        let ys: Vec<f64> = xs
            .iter()
            .map(|&x| 1.0 / (1.0 + (-(true_b0 + true_b1 * x)).exp()))
            .collect();
        let (b0, b1) = fit_binomial_logit_glm(&xs, &ys);
        assert!((b0 - true_b0).abs() < 1e-10);
        assert!((b1 - true_b1).abs() < 1e-10);
    }

    #[test]
    fn mate_hits_voting_rules() {
        let g1 = MateHits::from_scratch(&mut vec![5, 5]);
        let g1_g2 = MateHits::from_scratch(&mut vec![7, 5, 5]);
        let g1_g3 = MateHits::from_scratch(&mut vec![9, 5]);
        let g2 = MateHits::from_scratch(&mut vec![7]);
        let empty = MateHits::Empty;

        // 2 votes for gene 5 vs 1 vote for gene 7 -> gene 5 wins!
        assert_eq!(g1.resolve_pair(&g1_g2), Some(5));
        assert_eq!(g1_g2.resolve_pair(&g1_g3), Some(5));
        // Tie at 2 votes -> Ambiguous
        assert_eq!(g1_g2.resolve_pair(&g1_g2), None);
        // Tie at 1 vote -> Ambiguous
        assert_eq!(g1.resolve_pair(&g2), None);
        // One mate hits gene 5, other hits nothing -> gene 5 wins
        assert_eq!(g1.resolve_pair(&empty), Some(5));
        assert_eq!(empty.resolve_pair(&g1), Some(5));
        // One mate hits 2 genes, other hits nothing -> Ambiguous
        assert_eq!(g1_g2.resolve_pair(&empty), None);
    }
}
