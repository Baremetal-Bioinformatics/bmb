//! Clean-room Rust port of DeepVariant 1.10.0 `DirectPhasing` (`direct_phasing.h` /
//! `direct_phasing.cc`), zero `unsafe`.
//!
//! Performs read-backed haplotype phasing per genomic partition (25 kb partition
//! padded by ±20% = ±5 kb in DeepVariant 1.10.0 PacBio HiFi mode) from candidate
//! variants and read allele support, assigning each read a haplotype phase tag
//! (`0` = unphased, `1` = haplotype 1, `2` = haplotype 2).

use std::collections::{BTreeMap, BTreeSet, HashMap};

/// Minimum REF read support (including low-quality reads) required to include the
/// REF allele as a vertex and treat a 1-alt candidate as potentially heterozygous
/// (`direct_phasing.cc::kMinRefAlleleDepth`).
pub const MIN_REF_ALLELE_DEPTH: usize = 3;

/// Canonical label for the reference allele vertex (`direct_phasing.cc::kRef`).
pub const REF_ALLELE: &str = "REF";

/// Uncalled allele label excluded from DirectPhasing (`direct_phasing.h::kUncalledAllele`).
pub const UNCALLED_ALLELE: &str = "UNCALLED_ALLELE";

/// Default minimum phased alleles a read must support to receive HP=1 or HP=2
/// (`make_examples_options.py::_MIN_ALLELES_TO_PHASE`).
pub const DEFAULT_MIN_ALLELES_TO_PHASE: usize = 1;

/// Maximum candidates in an expanded partition window before skipping phasing
/// (`make_examples_options.py::_PHASE_MAX_CANDIDATES`).
pub const DEFAULT_PHASE_MAX_CANDIDATES: usize = 5_000;

/// Region padding percentage on each side of a partition
/// (`dv_constants.py::PHASE_READS_REGION_PADDING_PCT = 20`, yielding ±5 kb for 25 kb).
pub const PHASE_READS_REGION_PADDING_PCT: u32 = 20;

/// Minimum strict excess of supporting reads (`phase_1 - phase_2 > 3`, i.e. `>= 4`)
/// required to infer an allele's phase (`make_examples_core.py::MIN_DIFF_READS_FOR_ALLELE_PHASE`).
pub const MIN_DIFF_READS_FOR_ALLELE_PHASE: usize = 3;

/// Maximum supporting reads allowed on the opposite phase when inferring allele phase
/// (`make_examples_core.py::MAX_NUM_READS_FOR_OPPOSITE_PHASE`).
pub const MAX_NUM_READS_FOR_OPPOSITE_PHASE: usize = 2;

/// Options controlling `DirectPhasing` (`deepvariant.proto::DirectPhasingOptions`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DirectPhasingOptions {
    pub min_alleles_to_phase: usize,
}

impl Default for DirectPhasingOptions {
    fn default() -> Self {
        Self {
            min_alleles_to_phase: DEFAULT_MIN_ALLELES_TO_PHASE,
        }
    }
}

/// One read's support for an allele at a candidate site (`DeepVariantCall_ReadSupport`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ReadSupport {
    /// Canonical read index in `0..num_unique_reads`.
    pub read_index: usize,
    pub is_low_quality: bool,
}

/// One candidate variant passed into `DirectPhasing` (`DeepVariantCall`).
#[derive(Debug, Clone)]
pub struct PhasingCandidate {
    /// 0-based start coordinate (`variant.start`).
    pub start: u32,
    /// 0-based exclusive end coordinate (`variant.end`).
    pub end: u32,
    /// Total REF-supporting read count (HQ + LQ, canonical-key deduplicated)
    /// used for `MIN_REF_ALLELE_DEPTH` checks without requiring dummy entries
    /// when `ref_support` is omitted (e.g. for indel candidates).
    pub ref_total: usize,
    /// REF-supporting reads (including optional low-quality reads, which are
    /// filtered out during vertex construction).
    pub ref_support: Vec<ReadSupport>,
    /// `(allele_bases, supporting_reads)` for alternate alleles (may include `UNCALLED_ALLELE`).
    pub alt_support: Vec<(String, Vec<ReadSupport>)>,
}

impl PhasingCandidate {
    #[inline]
    pub fn effective_ref_total(&self) -> usize {
        self.ref_total.max(self.ref_support.len())
    }
}

/// Phased heterozygous variant summary (`direct_phasing.h::PhasedVariant`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PhasedVariant {
    pub position: u32,
    pub phase_1_bases: String,
    pub phase_2_bases: String,
    pub is_first_in_block: bool,
}

/// Exact port of `make_examples_core.py::_get_phased_genotype_from_counts` (L2636-2672).
///
/// Assigns `1` or `2` when one phase strictly exceeds the other by more than
/// `MIN_DIFF_READS_FOR_ALLELE_PHASE` (`> 3`, i.e. `>= 4`) AND the opposite phase
/// has at most `MAX_NUM_READS_FOR_OPPOSITE_PHASE` (`<= 2`) reads; otherwise `0`.
#[inline]
pub fn phased_genotype_from_counts(phase_1_count: usize, phase_2_count: usize) -> u8 {
    if phase_1_count > phase_2_count
        && phase_1_count - phase_2_count > MIN_DIFF_READS_FOR_ALLELE_PHASE
        && phase_2_count <= MAX_NUM_READS_FOR_OPPOSITE_PHASE
    {
        1
    } else if phase_2_count > phase_1_count
        && phase_2_count - phase_1_count > MIN_DIFF_READS_FOR_ALLELE_PHASE
        && phase_1_count <= MAX_NUM_READS_FOR_OPPOSITE_PHASE
    {
        2
    } else {
        0
    }
}

/// Exact port of `make_examples_core.py::add_phasing_to_candidate` (L2723-2757)
/// for a candidate present in `DirectPhasing::phased_variants()`.
///
/// Returns `Some(ALT_PS)` of length `1 + alt_alleles.len()` (index `0` is `REF`,
/// indices `1..` are `alt_alleles`) when BOTH `pv.phase_1_bases` and
/// `pv.phase_2_bases` match an entry in `["REF", alt_alleles...]`; otherwise
/// returns `None` (matching upstream omitting `ALT_PS`, which yields all 0s).
pub fn phased_genotype_from_phased_variant(
    pv: &PhasedVariant,
    alt_alleles: &[&[u8]],
) -> Option<Vec<u8>> {
    let find_order = |target: &[u8]| -> Option<usize> {
        if target == REF_ALLELE.as_bytes() {
            return Some(0);
        }
        alt_alleles
            .iter()
            .position(|&a| a == target)
            .map(|i| i + 1)
    };
    let alt_1_order = find_order(pv.phase_1_bases.as_bytes())?;
    let alt_2_order = find_order(pv.phase_2_bases.as_bytes())?;
    let mut phased_genotype = vec![0u8; 1 + alt_alleles.len()];
    phased_genotype[alt_1_order] = 1;
    phased_genotype[alt_2_order] = 2;
    Some(phased_genotype)
}

/// Exact port of `make_examples_core.py::infer_allele_phase` (L2674-2703) given
/// per-allele `(phase_1_count, phase_2_count)` pairs for `[REF, alt_0, ...]`.
pub fn infer_allele_phases_from_counts(allele_phase_counts: &[(usize, usize)]) -> Vec<u8> {
    allele_phase_counts
        .iter()
        .map(|&(p1, p2)| phased_genotype_from_counts(p1, p2))
        .collect()
}

type VertexId = usize;

/// Compact fixed-width bitset of canonical read indices in a partition.
///
/// Typical 35 kb PacBio partitions contain ~60–250 reads (1–4 `u64` words),
/// making set intersection, union, equality, and popcount orders of magnitude
/// faster than `HashSet<usize>` while remaining bit-exact.
#[derive(Debug, Clone, PartialEq, Eq)]
struct ReadBitSet {
    words: Vec<u64>,
}

impl ReadBitSet {
    #[inline]
    fn new(num_bits: usize) -> Self {
        Self {
            words: vec![0u64; num_bits.div_ceil(64)],
        }
    }

    #[inline]
    fn insert(&mut self, idx: usize) {
        self.words[idx >> 6] |= 1u64 << (idx & 63);
    }

    #[inline]
    fn contains(&self, idx: usize) -> bool {
        (self.words[idx >> 6] & (1u64 << (idx & 63))) != 0
    }

    #[inline]
    fn count_ones(&self) -> usize {
        self.words.iter().map(|w| w.count_ones() as usize).sum()
    }

    #[inline]
    fn and(&self, other: &Self) -> Self {
        let words = self
            .words
            .iter()
            .zip(other.words.iter())
            .map(|(&a, &b)| a & b)
            .collect();
        Self { words }
    }

    #[inline]
    fn or(&self, other: &Self) -> Self {
        let words = self
            .words
            .iter()
            .zip(other.words.iter())
            .map(|(&a, &b)| a | b)
            .collect();
        Self { words }
    }

    #[inline]
    fn or_count(&self, other: &Self) -> usize {
        self.words
            .iter()
            .zip(other.words.iter())
            .map(|(&a, &b)| (a | b).count_ones() as usize)
            .sum()
    }
}

#[derive(Debug, Clone)]
struct VertexInfo {
    bases: String,
    phase: u8,
    is_first_in_block: bool,
    all_reads: ReadBitSet,
    first_reads: ReadBitSet,
}

#[derive(Debug, Clone)]
struct ScoreEntry {
    score: usize,
    from: Option<(VertexId, VertexId)>,
    read_support: [ReadBitSet; 2],
}

/// Filter out homozygous candidates, indel candidates, and SNPs overlapped by a
/// preceding indel (`direct_phasing.cc::CandidateFilter`).
pub fn candidate_filter(candidate: &PhasingCandidate, indel_end: &mut u32) -> bool {
    let num_called_alleles = candidate
        .alt_support
        .iter()
        .filter(|(allele, _)| allele != UNCALLED_ALLELE)
        .count();

    if num_called_alleles <= 1 && candidate.effective_ref_total() < MIN_REF_ALLELE_DEPTH {
        return false;
    }

    let ref_span = candidate.end.saturating_sub(candidate.start) as usize;
    for (allele, _) in &candidate.alt_support {
        if allele == UNCALLED_ALLELE {
            continue;
        }
        if candidate.end <= *indel_end || allele.len() != ref_span {
            if *indel_end < candidate.end {
                *indel_end = candidate.end;
            }
            return false;
        }
    }
    true
}

/// Partition-level DirectPhasing graph & DP solver (`direct_phasing.h::DirectPhasing`).
#[derive(Debug, Default)]
pub struct DirectPhasing {
    options: DirectPhasingOptions,
    num_unique_reads: usize,
    positions: Vec<u32>,
    vertices: Vec<VertexInfo>,
    vertices_by_pos: Vec<Vec<VertexId>>,
    /// Incoming edges per vertex (deduplicated set of source `VertexId`s).
    in_edges: Vec<BTreeSet<VertexId>>,
    /// Best DP score for each `(phase_1_vertex, phase_2_vertex)` partition pair.
    scores: HashMap<(VertexId, VertexId), ScoreEntry>,
    /// Per canonical read index: `(pos_idx, vertex_id)` alleles in increasing position order.
    read_to_alleles: Vec<Vec<(usize, VertexId)>>,
}

impl DirectPhasing {
    pub fn new(options: DirectPhasingOptions) -> Self {
        Self {
            options,
            ..Self::default()
        }
    }

    fn clear(&mut self) {
        self.num_unique_reads = 0;
        self.positions.clear();
        self.vertices.clear();
        self.vertices_by_pos.clear();
        self.in_edges.clear();
        self.scores.clear();
        self.read_to_alleles.clear();
    }

    /// Run DirectPhasing on `candidates` (must be sorted by strictly increasing
    /// `start`) and return a haplotype phase (`0`, `1`, or `2`) for each entry in
    /// `read_key_ids` (where reads sharing the same `qname/read_num` share the
    /// same canonical `read_index` in `0..num_unique_reads`).
    pub fn phase_reads(
        &mut self,
        candidates: &[PhasingCandidate],
        num_unique_reads: usize,
        read_key_ids: &[usize],
    ) -> Vec<u8> {
        if read_key_ids.is_empty() {
            self.clear();
            return Vec::new();
        }
        self.build(candidates, num_unique_reads);
        if self.positions.is_empty() {
            return vec![0u8; read_key_ids.len()];
        }

        let n_pos = self.positions.len();
        for i in 0..n_pos {
            if i == 0 {
                self.update_starting_score(0);
                continue;
            }

            if !self.has_at_least_one_incoming_edge(i) {
                self.update_starting_score(i);
                continue;
            }

            // Connect any vertex lacking incoming edges to all vertices in the
            // preceding position (zero-weight broken-path bridge).
            let prev_verts = self.vertices_by_pos[i - 1].clone();
            let cur_verts = self.vertices_by_pos[i].clone();
            for &v in &cur_verts {
                if self.in_edges[v].is_empty() {
                    for &prev_v in &prev_verts {
                        self.in_edges[v].insert(prev_v);
                    }
                }
            }

            // Order incoming edges deterministically by `(source_bases, target_bases)`
            // matching `absl::btree_map<pair<string, string>, Edge>`.
            let mut keyed_edges: Vec<(VertexId, VertexId)> = Vec::new();
            for &v in &cur_verts {
                for &src in &self.in_edges[v] {
                    keyed_edges.push((src, v));
                }
            }
            keyed_edges.sort_unstable_by(|&(s1, t1), &(s2, t2)| {
                self.vertices[s1]
                    .bases
                    .cmp(&self.vertices[s2].bases)
                    .then_with(|| self.vertices[t1].bases.cmp(&self.vertices[t2].bases))
            });

            let mut found_advancing_score = false;
            for &(from1, to1) in &keyed_edges {
                for &(from2, to2) in &keyed_edges {
                    let Some(prev_score) = self.scores.get(&(from1, from2)) else {
                        continue;
                    };
                    let prev_val = prev_score.score;
                    let score = self.calculate_score(prev_score, from1, to1, from2, to2);
                    if prev_val < score.score {
                        found_advancing_score = true;
                    }
                    match self.scores.get(&(to1, to2)) {
                        None => {
                            self.scores.insert((to1, to2), score);
                        }
                        Some(existing) if existing.score < score.score => {
                            self.scores.insert((to1, to2), score);
                        }
                        Some(existing) if existing.score == score.score => {
                            if self.compare_vertex_pair_by_bases(score.from, existing.from) {
                                self.scores.insert((to1, to2), score);
                            }
                        }
                        Some(_) => {}
                    }
                }
            }

            // If no score advanced or all scores are tied (diff <= 1), restart
            // phasing at this position (except at the last position).
            if i + 1 < n_pos
                && (!found_advancing_score || self.all_scores_are_the_same(&keyed_edges))
            {
                self.update_starting_score(i);
            }
        }

        self.assign_phases_to_vertices();
        self.assign_phases_to_reads(read_key_ids)
    }

    /// Return phased heterozygous variants from the most recent `phase_reads` call
    /// (`direct_phasing.cc::GetPhasedVariants`).
    pub fn phased_variants(&self) -> Vec<PhasedVariant> {
        let mut out = Vec::new();
        for (pos_idx, &pos) in self.positions.iter().enumerate() {
            let mut p1 = "";
            let mut p2 = "";
            let mut is_first_in_block = false;
            for &v in &self.vertices_by_pos[pos_idx] {
                let vi = &self.vertices[v];
                if vi.phase == 1 {
                    p1 = vi.bases.as_str();
                } else if vi.phase == 2 {
                    p2 = vi.bases.as_str();
                }
                is_first_in_block = vi.is_first_in_block;
            }
            if !p1.is_empty() && !p2.is_empty() {
                out.push(PhasedVariant {
                    position: pos,
                    phase_1_bases: p1.to_owned(),
                    phase_2_bases: p2.to_owned(),
                    is_first_in_block,
                });
            }
        }
        out
    }

    fn build(&mut self, candidates: &[PhasingCandidate], num_unique_reads: usize) {
        self.clear();
        self.num_unique_reads = num_unique_reads;
        self.read_to_alleles = vec![Vec::new(); num_unique_reads];

        let mut indel_end = 0u32;
        for (i, cand) in candidates.iter().enumerate() {
            if i > 0 {
                debug_assert!(
                    candidates[i - 1].start < cand.start,
                    "DirectPhasing candidates must be sorted by strictly increasing start"
                );
            }
            if candidate_filter(cand, &mut indel_end) {
                let pos_idx = self.positions.len();
                self.positions.push(cand.start);
                self.vertices_by_pos.push(Vec::new());
                self.add_candidate(pos_idx, cand);
            }
        }

        // Create directed edges strictly between consecutive kept positions.
        for alleles in &self.read_to_alleles {
            for win in alleles.windows(2) {
                let (prev_pos_idx, prev_v) = win[0];
                let (cur_pos_idx, cur_v) = win[1];
                if prev_pos_idx + 1 == cur_pos_idx {
                    self.in_edges[cur_v].insert(prev_v);
                }
            }
        }
    }

    fn add_candidate(&mut self, pos_idx: usize, candidate: &PhasingCandidate) {
        if candidate.effective_ref_total() >= MIN_REF_ALLELE_DEPTH {
            self.add_vertex(pos_idx, REF_ALLELE, &candidate.ref_support);
        }

        // Sort alternate alleles lexicographically by allele string for deterministic
        // vertex order (`direct_phasing.cc::AddCandidate`).
        let mut sorted_alts: BTreeMap<&str, &[ReadSupport]> = BTreeMap::new();
        for (allele, support) in &candidate.alt_support {
            if allele != UNCALLED_ALLELE {
                sorted_alts.insert(allele.as_str(), support.as_slice());
            }
        }
        for (allele, support) in sorted_alts {
            self.add_vertex(pos_idx, allele, support);
        }
    }

    fn add_vertex(&mut self, pos_idx: usize, bases: &str, support: &[ReadSupport]) {
        let vid = self.vertices.len();
        let mut all_reads = ReadBitSet::new(self.num_unique_reads);
        let mut first_reads = ReadBitSet::new(self.num_unique_reads);

        for rs in support {
            // `direct_phasing.cc::ReadSupportFromProto` drops low-quality support.
            if rs.is_low_quality || rs.read_index >= self.num_unique_reads {
                continue;
            }
            if all_reads.contains(rs.read_index) {
                continue;
            }
            all_reads.insert(rs.read_index);
            let is_first = self.read_to_alleles[rs.read_index].is_empty();
            if is_first {
                first_reads.insert(rs.read_index);
            }
            self.read_to_alleles[rs.read_index].push((pos_idx, vid));
        }

        self.vertices.push(VertexInfo {
            bases: bases.to_owned(),
            phase: 0,
            is_first_in_block: false,
            all_reads,
            first_reads,
        });
        self.in_edges.push(BTreeSet::new());
        self.vertices_by_pos[pos_idx].push(vid);
    }

    #[inline]
    fn has_at_least_one_incoming_edge(&self, pos_idx: usize) -> bool {
        self.vertices_by_pos[pos_idx]
            .iter()
            .any(|&v| !self.in_edges[v].is_empty())
    }

    fn update_starting_score(&mut self, pos_idx: usize) {
        let verts = &self.vertices_by_pos[pos_idx];
        for &v1 in verts {
            for &v2 in verts {
                self.scores.remove(&(v1, v2));
            }
        }
        for i in 0..verts.len() {
            for j in i..verts.len() {
                let v1 = verts[i];
                let v2 = verts[j];
                let cur1 = self.vertices[v1].all_reads.clone();
                let cur2 = self.vertices[v2].all_reads.clone();
                let score = if cur1 == cur2 {
                    cur1.count_ones()
                } else {
                    cur1.count_ones() + cur2.count_ones()
                };
                self.scores.insert(
                    (v1, v2),
                    ScoreEntry {
                        score,
                        from: None,
                        read_support: [cur1, cur2],
                    },
                );
            }
        }
    }

    fn calculate_score(
        &self,
        prev_score: &ScoreEntry,
        from1: VertexId,
        to1: VertexId,
        from2: VertexId,
        to2: VertexId,
    ) -> ScoreEntry {
        let v1 = &self.vertices[to1];
        let v2 = &self.vertices[to2];

        let overlap0 = v1.all_reads.and(&prev_score.read_support[0]);
        let overlap1 = v2.all_reads.and(&prev_score.read_support[1]);
        let all_supporting = overlap0.or_count(&overlap1);
        let all_first = v1.first_reads.or_count(&v2.first_reads);

        // At least 2 overlapping reads are required on at least one phase to advance
        // (`direct_phasing.cc:551-554`).
        let score = if overlap0.count_ones() < 2 && overlap1.count_ones() < 2 {
            prev_score.score
        } else {
            prev_score.score + all_supporting + all_first / 2
        };

        let rs0 = overlap0.or(&v1.first_reads);
        let rs1 = overlap1.or(&v2.first_reads);

        ScoreEntry {
            score,
            from: Some((from1, from2)),
            read_support: [rs0, rs1],
        }
    }

    fn all_scores_are_the_same(&self, keyed_edges: &[(VertexId, VertexId)]) -> bool {
        let mut min_score = usize::MAX;
        let mut max_score = 0usize;
        for &(_, to1) in keyed_edges {
            for &(_, to2) in keyed_edges {
                if let Some(entry) = self.scores.get(&(to1, to2)) {
                    min_score = min_score.min(entry.score);
                    max_score = max_score.max(entry.score);
                }
            }
        }
        max_score.saturating_sub(min_score) <= 1
    }

    fn compare_vertex_pair_by_bases(
        &self,
        a: Option<(VertexId, VertexId)>,
        b: Option<(VertexId, VertexId)>,
    ) -> bool {
        let Some((a1, a2)) = a else {
            return false;
        };
        let Some((b1, b2)) = b else {
            return true;
        };
        match self.vertices[a1].bases.cmp(&self.vertices[b1].bases) {
            std::cmp::Ordering::Greater => true,
            std::cmp::Ordering::Less => false,
            std::cmp::Ordering::Equal => self.vertices[a2].bases > self.vertices[b2].bases,
        }
    }

    fn max_score(&self, pos_idx: usize) -> Option<(VertexId, VertexId)> {
        let verts = &self.vertices_by_pos[pos_idx];
        let mut best_key: Option<(VertexId, VertexId)> = None;
        let mut max_score = 0usize;

        for &v1 in verts {
            for &v2 in verts {
                let Some(entry) = self.scores.get(&(v1, v2)) else {
                    continue;
                };
                if entry.score > max_score
                    || (entry.score == max_score
                        && (best_key.is_none()
                            || self.compare_vertex_pair_by_bases(Some((v1, v2)), best_key)))
                {
                    best_key = Some((v1, v2));
                    max_score = entry.score;
                }
            }
        }

        // If all scores at this position are equal, this position cannot be phased.
        let mut all_scores_equal = true;
        'outer: for &v1 in verts {
            for &v2 in verts {
                if let Some(entry) = self.scores.get(&(v1, v2))
                    && entry.score != max_score
                {
                    all_scores_equal = false;
                    break 'outer;
                }
            }
        }
        if all_scores_equal { None } else { best_key }
    }

    fn assign_phases_to_vertices(&mut self) {
        if self.scores.is_empty() || self.positions.is_empty() {
            return;
        }
        let mut i = self.positions.len() as isize - 1;
        let mut prev_score: Option<(VertexId, VertexId)> = None;
        let mut last_cur: Option<(VertexId, VertexId)> = None;

        while i >= 0 {
            let mut max_score_key: Option<(VertexId, VertexId)> = None;
            while i >= 0 {
                if let Some(k) = self.max_score(i as usize) {
                    max_score_key = Some(k);
                    break;
                }
                i -= 1;
            }

            if prev_score.is_none() {
                prev_score = max_score_key;
            } else if let Some((p1, p2)) = prev_score {
                self.vertices[p1].is_first_in_block = true;
                self.vertices[p2].is_first_in_block = true;
            }

            let mut num_verts_in_block = 0usize;
            while let Some(cur_key) = max_score_key {
                last_cur = Some(cur_key);
                num_verts_in_block += 1;
                if cur_key.0 != cur_key.1 {
                    self.vertices[cur_key.0].phase = 1;
                    self.vertices[cur_key.1].phase = 2;
                } else {
                    self.vertices[cur_key.0].phase = 0;
                }

                let cur_score_val = self.scores[&cur_key].score;
                if Some(cur_key) != prev_score
                    && num_verts_in_block > 1
                    && prev_score.is_some_and(|pk| self.scores[&pk].score == cur_score_val)
                {
                    self.vertices[cur_key.0].phase = 0;
                    self.vertices[cur_key.1].phase = 0;
                    i -= 1;
                    break;
                }

                let next_key = self.scores[&cur_key]
                    .from
                    .filter(|k| self.scores.contains_key(k));
                let Some(nk) = next_key else {
                    // Single-vertex block cannot phase reads reliably.
                    if num_verts_in_block == 1 {
                        self.vertices[cur_key.0].phase = 0;
                        self.vertices[cur_key.1].phase = 0;
                    }
                    i -= 1;
                    prev_score = Some(cur_key);
                    break;
                };
                if nk == cur_key {
                    i -= 1;
                    break;
                }
                prev_score = Some(cur_key);
                max_score_key = Some(nk);
                i -= 1;
            }
        }

        // Track `last_cur` so we safely avoid upstream `direct_phasing.cc:392-397`'s
        // potentially-`scores_.end()` iterator dereference if the final unwind exits
        // with `max_score_key == None`.
        if prev_score.is_some()
            && let Some((v1, v2)) = last_cur
        {
            self.vertices[v1].is_first_in_block = true;
            self.vertices[v2].is_first_in_block = true;
        }
    }

    fn assign_phases_to_reads(&self, read_key_ids: &[usize]) -> Vec<u8> {
        let mut phases = vec![0u8; read_key_ids.len()];
        let min_alleles = self.options.min_alleles_to_phase;
        for (out, &rid) in phases.iter_mut().zip(read_key_ids.iter()) {
            if rid >= self.read_to_alleles.len() {
                continue;
            }
            let alleles = &self.read_to_alleles[rid];
            if alleles.is_empty() {
                continue;
            }
            let mut counts = [0usize; 3];
            for &(_, vid) in alleles {
                counts[usize::from(self.vertices[vid].phase)] += 1;
            }
            if counts[1] > counts[2] && counts[1] >= min_alleles {
                *out = 1;
            } else if counts[2] > counts[1] && counts[2] >= min_alleles {
                *out = 2;
            }
        }
        phases
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hq(ids: &[usize]) -> Vec<ReadSupport> {
        ids.iter()
            .map(|&read_index| ReadSupport {
                read_index,
                is_low_quality: false,
            })
            .collect()
    }

    fn snp_cand(pos: u32, ref_reads: &[usize], alts: &[(&str, &[usize])]) -> PhasingCandidate {
        PhasingCandidate {
            start: pos,
            end: pos + 1,
            ref_total: ref_reads.len(),
            ref_support: hq(ref_reads),
            alt_support: alts
                .iter()
                .map(|&(a, rs)| (a.to_owned(), hq(rs)))
                .collect(),
        }
    }

    #[test]
    fn clean_two_haplotype_phasing_partitions_reads_and_leaves_uninformative_unphased() {
        // 4 reads on haplotype A (0,1,2,3), 4 reads on haplotype B (4,5,6,7),
        // 2 reads spanning no heterozygous SNPs (8,9).
        let cands = vec![
            snp_cand(100, &[0, 1, 2, 3], &[("G", &[4, 5, 6, 7])]),
            snp_cand(500, &[4, 5, 6, 7], &[("T", &[0, 1, 2, 3])]),
            snp_cand(900, &[0, 1, 2, 3], &[("C", &[4, 5, 6, 7])]),
        ];
        let read_ids: Vec<usize> = (0..10).collect();
        let mut dp = DirectPhasing::new(DirectPhasingOptions::default());
        let phases = dp.phase_reads(&cands, 10, &read_ids);

        // Haplotype A and B must get opposite non-zero phases (1 vs 2),
        // while uninformative reads 8 and 9 stay 0.
        assert!(phases[0] == 1 || phases[0] == 2);
        let p_a = phases[0];
        let p_b = 3 - p_a;
        for &r in &[0, 1, 2, 3] {
            assert_eq!(phases[r], p_a);
        }
        for &r in &[4, 5, 6, 7] {
            assert_eq!(phases[r], p_b);
        }
        assert_eq!(phases[8], 0);
        assert_eq!(phases[9], 0);

        let pv = dp.phased_variants();
        assert_eq!(pv.len(), 3);
        assert_eq!(pv[0].position, 100);
        assert_eq!(pv[1].position, 500);
        assert_eq!(pv[2].position, 900);
    }

    #[test]
    fn candidate_filter_rejects_homozygous_indels_and_overlapped_snps() {
        // 1. Homozygous SNP (< 3 ref reads, 1 alt) -> filtered
        let hom = snp_cand(50, &[0, 1], &[("G", &[2, 3, 4, 5])]);
        // 2. Deletion spanning [100, 105) -> filtered and sets indel_end = 105
        let del = PhasingCandidate {
            start: 100,
            end: 105,
            ref_total: 4,
            ref_support: hq(&[0, 1, 2, 3]),
            alt_support: vec![("A".to_owned(), hq(&[4, 5, 6, 7]))],
        };
        // 3. SNP at 103 (end=104 <= indel_end=105) -> filtered!
        let overlapped_snp = snp_cand(103, &[0, 1, 2, 3], &[("C", &[4, 5, 6, 7])]);
        // 4. Insertion at 150 (start=150, end=151, alt len=3) -> filtered!
        let ins = PhasingCandidate {
            start: 150,
            end: 151,
            ref_total: 4,
            ref_support: hq(&[0, 1, 2, 3]),
            alt_support: vec![("ATG".to_owned(), hq(&[4, 5, 6, 7]))],
        };
        // 5. Valid heterozygous SNPs at 200 and 300 -> kept!
        let snp1 = snp_cand(200, &[0, 1, 2, 3], &[("T", &[4, 5, 6, 7])]);
        let snp2 = snp_cand(300, &[0, 1, 2, 3], &[("G", &[4, 5, 6, 7])]);

        let mut indel_end = 0u32;
        assert!(!candidate_filter(&hom, &mut indel_end));
        assert_eq!(indel_end, 0);
        assert!(!candidate_filter(&del, &mut indel_end));
        assert_eq!(indel_end, 105);
        assert!(!candidate_filter(&overlapped_snp, &mut indel_end));
        assert!(!candidate_filter(&ins, &mut indel_end));
        assert_eq!(indel_end, 151);
        assert!(candidate_filter(&snp1, &mut indel_end));
        assert!(candidate_filter(&snp2, &mut indel_end));

        let read_ids: Vec<usize> = (0..8).collect();
        let mut dp = DirectPhasing::new(DirectPhasingOptions::default());
        let phases = dp.phase_reads(
            &[hom, del, overlapped_snp, ins, snp1, snp2],
            8,
            &read_ids,
        );
        assert_eq!(dp.phased_variants().len(), 2);
        assert_eq!(dp.phased_variants()[0].position, 200);
        assert_eq!(dp.phased_variants()[1].position, 300);
        assert_eq!(&phases[0..4], &[1, 1, 1, 1]);
        assert_eq!(&phases[4..8], &[2, 2, 2, 2]);
    }

    #[test]
    fn low_quality_read_support_is_ignored_in_phasing() {
        // Reads 0,1,2 are HQ REF; read 3 is LQ REF at both sites -> read 3 gets phase 0.
        let make_mixed = |pos: u32| PhasingCandidate {
            start: pos,
            end: pos + 1,
            ref_total: 4,
            ref_support: vec![
                ReadSupport { read_index: 0, is_low_quality: false },
                ReadSupport { read_index: 1, is_low_quality: false },
                ReadSupport { read_index: 2, is_low_quality: false },
                ReadSupport { read_index: 3, is_low_quality: true },
            ],
            alt_support: vec![("G".to_owned(), hq(&[4, 5, 6]))],
        };
        let cands = vec![make_mixed(100), make_mixed(200)];
        let read_ids: Vec<usize> = (0..7).collect();
        let mut dp = DirectPhasing::new(DirectPhasingOptions::default());
        let phases = dp.phase_reads(&cands, 7, &read_ids);
        assert_eq!(phases[3], 0);
        assert_eq!(&phases[0..3], &[1, 1, 1]);
        assert_eq!(&phases[4..7], &[2, 2, 2]);
    }

    #[test]
    fn sequencing_error_read_does_not_flip_haplotype_phase() {
        // 5 clean reads on hap1 (0..5), 5 clean reads on hap2 (5..10),
        // plus read 0 has a single base error at SNP 2 (supports alt instead of ref).
        let cands = vec![
            snp_cand(100, &[0, 1, 2, 3, 4], &[("G", &[5, 6, 7, 8, 9])]),
            snp_cand(200, &[1, 2, 3, 4], &[("T", &[0, 5, 6, 7, 8, 9])]),
            snp_cand(300, &[0, 1, 2, 3, 4], &[("C", &[5, 6, 7, 8, 9])]),
        ];
        let read_ids: Vec<usize> = (0..10).collect();
        let mut dp = DirectPhasing::new(DirectPhasingOptions::default());
        let phases = dp.phase_reads(&cands, 10, &read_ids);

        // Read 0 supports phase 1 at 2/3 SNPs and phase 2 at 1/3 -> still assigned phase 1!
        assert_eq!(&phases[0..5], &[1, 1, 1, 1, 1]);
        assert_eq!(&phases[5..10], &[2, 2, 2, 2, 2]);
    }

    #[test]
    fn broken_path_and_disconnected_blocks_handled_without_corruption() {
        // Block 1: reads 0..3 vs 3..6 at pos 100 and 200.
        // Block 2 (completely disjoint reads 6..9 vs 9..12): pos 5000 and 5100.
        let cands = vec![
            snp_cand(100, &[0, 1, 2], &[("G", &[3, 4, 5])]),
            snp_cand(200, &[0, 1, 2], &[("T", &[3, 4, 5])]),
            snp_cand(5000, &[6, 7, 8], &[("C", &[9, 10, 11])]),
            snp_cand(5100, &[6, 7, 8], &[("A", &[9, 10, 11])]),
        ];
        let read_ids: Vec<usize> = (0..12).collect();
        let mut dp = DirectPhasing::new(DirectPhasingOptions::default());
        let phases = dp.phase_reads(&cands, 12, &read_ids);

        // Within each block, the two haplotypes are cleanly separated.
        assert_ne!(phases[0], 0);
        assert_eq!(&phases[0..3], &[phases[0]; 3]);
        assert_eq!(&phases[3..6], &[3 - phases[0]; 3]);

        assert_ne!(phases[6], 0);
        assert_eq!(&phases[6..9], &[phases[6]; 3]);
        assert_eq!(&phases[9..12], &[3 - phases[6]; 3]);

        // Single isolated SNP block cannot phase reads (num_verts_in_block == 1 -> phase 0).
        let single = vec![snp_cand(100, &[0, 1, 2], &[("G", &[3, 4, 5])])];
        let single_phases = dp.phase_reads(&single, 6, &(0..6).collect::<Vec<_>>());
        assert_eq!(single_phases, vec![0; 6]);
    }

    #[test]
    fn broken_path_single_haplotype_bridge_preserves_phase_continuity() {
        // Haplotype 1 (reads 0,1,2) spans all three positions 100, 200, 300.
        // Haplotype 2 has reads 3,4,5 at pos 100 and NEW reads 6,7,8 starting at pos 200 & 300
        // (zero incoming edges to the alt vertex at pos 200, while REF vertex has incoming edges!).
        let cands = vec![
            snp_cand(100, &[0, 1, 2], &[("G", &[3, 4, 5])]),
            snp_cand(200, &[0, 1, 2], &[("T", &[6, 7, 8])]),
            snp_cand(300, &[0, 1, 2], &[("C", &[6, 7, 8])]),
        ];
        let read_ids: Vec<usize> = (0..9).collect();
        let mut dp = DirectPhasing::new(DirectPhasingOptions::default());
        let phases = dp.phase_reads(&cands, 9, &read_ids);

        // Zero-weight bridge connects G@100 -> T@200, keeping hap1=[0,1,2] opposite to both [3,4,5] and [6,7,8]!
        assert_eq!(&phases[0..3], &[1, 1, 1]);
        assert_eq!(&phases[3..6], &[2, 2, 2]);
        assert_eq!(&phases[6..9], &[2, 2, 2]);
    }

    #[test]
    fn supplementary_read_key_aliasing_and_determinism() {
        // Read index 0 appears twice in `read_key_ids` (e.g., primary + supplementary alignment).
        let cands = vec![
            snp_cand(100, &[0, 1, 2], &[("G", &[3, 4, 5])]),
            snp_cand(200, &[0, 1, 2], &[("T", &[3, 4, 5])]),
        ];
        let read_key_ids = vec![0, 1, 2, 3, 4, 5, 0, 4];
        let mut dp = DirectPhasing::new(DirectPhasingOptions::default());
        let p1 = dp.phase_reads(&cands, 6, &read_key_ids);
        let p2 = dp.phase_reads(&cands, 6, &read_key_ids);
        assert_eq!(p1, p2);
        assert_eq!(p1[0], p1[6]);
        assert_eq!(p1[4], p1[7]);
        assert_ne!(p1[0], p1[4]);
    }

    #[test]
    fn all_scores_are_the_same_restarts_phasing_and_not_phasable_position() {
        // Upstream `NotPhasablePosition` / `AllScoresAreTheSame` (max - min <= 1)
        // WITHOUT hitting the `< 2 && < 2` stagnation short-circuit:
        // Position 100: REF=[0,1,2,3], G=[4,5,6,7] (4 reads each -> prev_score = 8).
        // Position 200: REF=[0,1,4,5], T=[2,3,6,7].
        //   Both orientations (REF->REF, G->T) and (REF->T, G->REF) have 2 overlapping
        //   reads on BOTH phases (`>= 2`, so stagnation does NOT trigger!) and both score
        //   `8 + 4 + 0 = 12` (max - min = 0 <= 1 -> `AllScoresAreTheSame` restarts at 200!).
        // Position 300: linked cleanly to pos 200 via [0,1,4,5] (REF) vs [2,3,6,7] (C).
        let cands = vec![
            snp_cand(100, &[0, 1, 2, 3], &[("G", &[4, 5, 6, 7])]),
            snp_cand(200, &[0, 1, 4, 5], &[("T", &[2, 3, 6, 7])]),
            snp_cand(300, &[0, 1, 4, 5], &[("C", &[2, 3, 6, 7])]),
        ];
        let read_ids: Vec<usize> = (0..8).collect();
        let mut dp = DirectPhasing::new(DirectPhasingOptions::default());
        let phases = dp.phase_reads(&cands, 8, &read_ids);

        // Pos 200 + 300 form a restarted 2-SNP phase block separating [0,1,4,5] vs [2,3,6,7],
        // while pos 100 becomes an isolated 1-vertex block and is discarded!
        let pv = dp.phased_variants();
        assert_eq!(pv.len(), 2);
        assert_eq!(pv[0].position, 200);
        assert_eq!(pv[1].position, 300);
        assert!(pv[0].is_first_in_block);
        assert_ne!(phases[0], 0);
        assert_eq!([phases[0], phases[1], phases[4], phases[5]], [phases[0]; 4]);
        assert_eq!([phases[2], phases[3], phases[6], phases[7]], [3 - phases[0]; 4]);
    }

    #[test]
    fn stagnation_fewer_than_two_overlapping_reads_does_not_advance_score() {
        // Only 1 read overlaps per phase between pos 100 and pos 200 -> `< 2 && < 2`
        // prevents score from advancing (`score == prev_score == 6`).
        // During backtracking, equal score triggers `direct_phasing.cc:357-366` and breaks
        // before phasing pos 100, leaving pos 100-only reads (1, 2, 4, 5) unphased (`0`).
        let cands_stagnant = vec![
            snp_cand(100, &[0, 1, 2], &[("G", &[3, 4, 5])]),
            snp_cand(200, &[0, 6, 7], &[("T", &[3, 8, 9])]),
        ];
        let mut dp = DirectPhasing::new(DirectPhasingOptions::default());
        let p_stag = dp.phase_reads(&cands_stagnant, 10, &(0..10).collect::<Vec<_>>());
        assert_eq!(dp.phased_variants().len(), 1);
        assert_eq!(dp.phased_variants()[0].position, 200);
        assert_eq!([p_stag[1], p_stag[2], p_stag[4], p_stag[5]], [0, 0, 0, 0]);

        // When ONE phase has >= 2 overlapping reads ([0,1]) while the other has only 1 ([3]),
        // upstream `< 2 && < 2` is FALSE so score DOES advance and phases BOTH positions!
        let cands_one_side = vec![
            snp_cand(100, &[0, 1, 2], &[("G", &[3, 4, 5])]),
            snp_cand(200, &[0, 1, 6], &[("T", &[3, 7, 8])]),
        ];
        let p_ok = dp.phase_reads(&cands_one_side, 9, &(0..9).collect::<Vec<_>>());
        assert_eq!(dp.phased_variants().len(), 2);
        assert_ne!(p_ok[0], 0);
        assert_eq!([p_ok[0], p_ok[1], p_ok[2], p_ok[6]], [p_ok[0]; 4]);
        assert_eq!([p_ok[3], p_ok[4], p_ok[5], p_ok[7], p_ok[8]], [3 - p_ok[0]; 5]);
    }

    #[test]
    fn phase_read_broken_path_no_connection_starts_new_block() {
        // Upstream `PhaseReadBrokenPathNoConnection`:
        // Block 1 (pos 100, 200) uses reads 0..6; Block 2 (pos 300, 400) has ZERO incoming
        // edges from pos 200 (disjoint reads 6..12) -> starts fresh block with `is_first_in_block`.
        let cands = vec![
            snp_cand(100, &[0, 1, 2], &[("G", &[3, 4, 5])]),
            snp_cand(200, &[0, 1, 2], &[("T", &[3, 4, 5])]),
            snp_cand(300, &[6, 7, 8], &[("C", &[9, 10, 11])]),
            snp_cand(400, &[6, 7, 8], &[("A", &[9, 10, 11])]),
        ];
        let mut dp = DirectPhasing::new(DirectPhasingOptions::default());
        let phases = dp.phase_reads(&cands, 12, &(0..12).collect::<Vec<_>>());
        let pv = dp.phased_variants();
        assert_eq!(pv.len(), 4);
        assert!(pv[0].is_first_in_block);
        assert!(!pv[1].is_first_in_block);
        assert!(pv[2].is_first_in_block);
        assert!(!pv[3].is_first_in_block);
        assert_eq!(&phases[0..3], &[1, 1, 1]);
        assert_eq!(&phases[3..6], &[2, 2, 2]);
        assert_eq!(&phases[6..9], &[1, 1, 1]);
        assert_eq!(&phases[9..12], &[2, 2, 2]);
    }

    #[test]
    fn ref_total_override_avoids_dummy_allocations_for_indel_filter() {
        // Indel with `ref_total = 4` and empty `ref_support` MUST pass the `ref >= 3` check
        // so it updates `indel_end = 105` and filters the overlapped SNP at 103.
        let del_het = PhasingCandidate {
            start: 100,
            end: 105,
            ref_total: 4,
            ref_support: Vec::new(),
            alt_support: vec![("A".to_owned(), Vec::new())],
        };
        let mut indel_end = 0u32;
        assert!(!candidate_filter(&del_het, &mut indel_end));
        assert_eq!(indel_end, 105);

        // Homozygous indel (`num_called == 1 && ref_total < 3`) returns false BEFORE updating `indel_end`.
        let del_hom = PhasingCandidate {
            start: 200,
            end: 210,
            ref_total: 2,
            ref_support: Vec::new(),
            alt_support: vec![("A".to_owned(), Vec::new())],
        };
        let mut indel_end2 = 0u32;
        assert!(!candidate_filter(&del_hom, &mut indel_end2));
        assert_eq!(indel_end2, 0);
    }

    #[test]
    fn phased_genotype_from_counts_matches_upstream_strict_thresholds() {
        // Diff <= 3 -> 0 (note strict `> MIN_DIFF_READS_FOR_ALLELE_PHASE = 3`).
        assert_eq!(phased_genotype_from_counts(3, 0), 0);
        assert_eq!(phased_genotype_from_counts(0, 3), 0);
        assert_eq!(phased_genotype_from_counts(5, 2), 0);
        assert_eq!(phased_genotype_from_counts(2, 5), 0);
        assert_eq!(phased_genotype_from_counts(4, 4), 0);

        // Diff >= 4 and opposite <= 2 -> assigned phase 1 or 2.
        assert_eq!(phased_genotype_from_counts(4, 0), 1);
        assert_eq!(phased_genotype_from_counts(0, 4), 2);
        assert_eq!(phased_genotype_from_counts(6, 2), 1);
        assert_eq!(phased_genotype_from_counts(2, 6), 2);

        // Opposite > 2 -> 0 even when diff >= 4.
        assert_eq!(phased_genotype_from_counts(10, 3), 0);
        assert_eq!(phased_genotype_from_counts(3, 10), 0);
    }

    #[test]
    fn phased_genotype_from_phased_variant_and_infer_allele_phases() {
        // DirectPhasing phased REF vs ALT ("G") -> ALT_PS = [1, 2].
        let pv_ref_alt = PhasedVariant {
            position: 100,
            phase_1_bases: "REF".to_owned(),
            phase_2_bases: "G".to_owned(),
            is_first_in_block: true,
        };
        assert_eq!(
            phased_genotype_from_phased_variant(&pv_ref_alt, &[b"G"]),
            Some(vec![1, 2])
        );

        // Multiallelic phased ALT1 ("C") vs ALT2 ("T") with unphased REF -> ALT_PS = [0, 1, 2].
        let pv_multi = PhasedVariant {
            position: 200,
            phase_1_bases: "C".to_owned(),
            phase_2_bases: "T".to_owned(),
            is_first_in_block: false,
        };
        assert_eq!(
            phased_genotype_from_phased_variant(&pv_multi, &[b"C", b"T"]),
            Some(vec![0, 1, 2])
        );

        // Missing allele (e.g., indel mismatch) -> None (ALT_PS omitted -> all 0s).
        assert_eq!(
            phased_genotype_from_phased_variant(&pv_multi, &[b"C", b"G"]),
            None
        );

        // Unphased candidate (e.g. INDEL) uses infer_allele_phases_from_counts.
        let inferred = infer_allele_phases_from_counts(&[
            (1, 8), // REF on phase 2
            (7, 1), // alt0 on phase 1
            (5, 3), // alt1 ambiguous (opp=3 > 2) -> 0
        ]);
        assert_eq!(inferred, vec![2, 1, 0]);
    }
}
