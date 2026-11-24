//! The Java PairHMM over all (read, haplotype) pairs of a region, computing
//! each distinct haplotype prefix once.
//!
//! GATK 4.6.2.0 computes every pair from scratch (its `hapStartIndex` reuse
//! is unreachable: `recacheReadValues` is always true). For a fixed read,
//! cell (i, j) depends only on the read, haplotype bases `0..j` and, through
//! row 0 of D (`2^1020 / hapLen`), the haplotype length. So for haplotypes of
//! equal length sharing a prefix of length `p`, columns `0..=p` hold the same
//! values, and so does the running final sum up to column `p`: computing them
//! once is exact. Every computed cell keeps Java's operand order and the final
//! sum stays sequential over columns, so results are bit-identical to
//! [`crate::pairhmm::PairHmm::log10_likelihood`].
//!
//! Haplotypes are grouped by length and sorted; haplotype k starts at column
//! `s[k]`, its common prefix with the previous one, from the column state of
//! the latest earlier haplotype that computed column `s[k]`. Lanes hold
//! [`LANES`] reads (each with its own per-row parameters); the haplotype base
//! of a column is shared by all lanes.

use crate::jmath;
use crate::pairhmm::{initial_condition, row_params};

/// Reads per pass.
pub const LANES: usize = 8;
type V = [f64; LANES];

/// One read's PairHMM inputs.
pub struct HmmRead<'a> {
    pub bases: &'a [u8],
    pub quals: &'a [u8],
    pub ins: &'a [u8],
    pub del: &'a [u8],
    pub gcp: &'a [u8],
}

/// Per-row parameters of a group of reads, lane-major per row.
#[derive(Default)]
struct Rows {
    /// Read base per row and lane. Values past a read's end are unused.
    x: Vec<[u8; LANES]>,
    /// `row_params` per row: m2m, m2i, m2d, i2m, i2i, p_match, p_mismatch.
    p: Vec<[V; 7]>,
    /// Row-major emission probabilities indexed by the encoded haplotype base.
    priors: Vec<V>,
}

/// Column state of all rows at one column, saved for a later haplotype.
#[derive(Clone, Default)]
struct Checkpoint {
    m: Vec<V>,
    i: Vec<V>,
    d: Vec<V>,
    /// Each lane's partial final sum up to this column.
    sum: V,
}

struct Group {
    indices: Vec<usize>,
    start: Vec<usize>,
    saves: Vec<Vec<(usize, usize)>>,
}

/// The prefix tree depends only on the region's haplotypes. Its immutable
/// plan can be shared by all parallel read chunks.
pub(crate) struct Plan {
    groups: Vec<Group>,
    alphabet: Vec<u8>,
    /// Each haplotype encoded as indices in the region alphabet.
    codes: Vec<Vec<u8>>,
}

impl Plan {
    pub(crate) fn new(haps: &[&[u8]]) -> Self {
        let mut indices: Vec<usize> = (0..haps.len()).collect();
        indices.sort_by(|&a, &b| haps[a].len().cmp(&haps[b].len()).then(haps[a].cmp(haps[b])));
        let groups = indices
            .chunk_by(|&a, &b| haps[a].len() == haps[b].len())
            .map(|group| Group::new(haps, group))
            .collect();
        let mut alphabet = Vec::new();
        let mut index = [None; 256];
        let codes = haps
            .iter()
            .map(|hap| {
                hap.iter()
                    .map(|&b| {
                        *index[b as usize].get_or_insert_with(|| {
                            let code = alphabet.len() as u8;
                            alphabet.push(b);
                            code
                        })
                    })
                    .collect()
            })
            .collect();
        Self {
            groups,
            alphabet,
            codes,
        }
    }
}

impl Group {
    fn new(haps: &[&[u8]], group: &[usize]) -> Self {
        // Start column of each haplotype, and which earlier haplotype supplies it.
        let start: Vec<usize> = (0..group.len())
            .map(|k| {
                if k == 0 {
                    0
                } else {
                    common_prefix(haps[group[k - 1]], haps[group[k]])
                }
            })
            .collect();
        let mut source = vec![usize::MAX; group.len()];
        let mut stack: Vec<usize> = Vec::new();
        for k in 0..group.len() {
            while let Some(&j) = stack.last() {
                if start[j] > start[k] {
                    stack.pop();
                } else {
                    break;
                }
            }
            if let Some(&j) = stack.last() {
                source[k] = j;
            }
            stack.push(k);
        }
        // Checkpoints each haplotype must save: (column, consumer).
        let mut saves: Vec<Vec<(usize, usize)>> = vec![Vec::new(); group.len()];
        for k in 0..group.len() {
            if start[k] > 0 {
                saves[source[k]].push((start[k], k));
            }
        }
        for columns in &mut saves {
            columns.sort_unstable_by_key(|&(col, _)| col);
        }
        Self {
            indices: group.to_vec(),
            start,
            saves,
        }
    }
}

#[derive(Default)]
struct Scratch {
    m: Vec<V>,
    ins: Vec<V>,
    del: Vec<V>,
    spare: Vec<Checkpoint>,
    origin: Checkpoint,
}

impl Checkpoint {
    fn resize(&mut self, len: usize) {
        for col in [&mut self.m, &mut self.i, &mut self.d] {
            col.resize(len, [0.0; LANES]);
        }
        self.sum = [0.0; LANES];
    }
}

/// `values[h][r]`: log10 likelihood of read `r` given haplotype `h`.
pub fn likelihoods(haps: &[&[u8]], reads: &[HmmRead]) -> Vec<Vec<f64>> {
    likelihoods_with_plan(&Plan::new(haps), reads)
}

pub(crate) fn likelihoods_with_plan(plan: &Plan, reads: &[HmmRead]) -> Vec<Vec<f64>> {
    let mut values = vec![vec![0.0; reads.len()]; plan.codes.len()];
    if reads.is_empty() || plan.codes.is_empty() {
        return values;
    }
    let mut order: Vec<usize> = (0..reads.len()).collect();
    order.sort_by_key(|&r| std::cmp::Reverse(reads[r].bases.len()));
    let mut scratch = Scratch::default();
    let mut rows = Rows::default();
    for lanes in order.chunks(LANES) {
        lane_rows(&mut rows, reads, lanes, &plan.alphabet);
        let mut lens = [0; LANES];
        for (len, &r) in lens.iter_mut().zip(lanes) {
            *len = reads[r].bases.len();
        }
        for group in &plan.groups {
            group_pass(
                &plan.codes,
                &plan.alphabet,
                group,
                &rows,
                &lens[..lanes.len()],
                &mut scratch,
                |h, sums| {
                    for (l, &r) in lanes.iter().enumerate() {
                        values[h][r] = sums[l];
                    }
                },
            );
        }
    }
    values
}

fn lane_rows(rows: &mut Rows, reads: &[HmmRead], lanes: &[usize], alphabet: &[u8]) {
    let n = lanes.iter().map(|&r| reads[r].bases.len()).max().unwrap();
    rows.x.resize(n, [0; LANES]);
    rows.p.resize(n, [[0.0; LANES]; 7]);
    for (l, &r) in lanes.iter().enumerate() {
        let read = &reads[r];
        for i in 0..read.bases.len() {
            rows.x[i][l] = read.bases[i];
            let p = row_params(read.ins[i], read.del[i], read.quals[i], read.gcp[i]);
            for k in 0..7 {
                rows.p[i][k][l] = p[k];
            }
        }
    }
    // A usual DNA region needs at most five priors per row. Bound the
    // cache for inputs containing many distinct byte values, computing the
    // same priors a row at a time for those groups.
    rows.priors.clear();
    if alphabet.len() <= 16 {
        for (bases, params) in rows.x.iter().zip(&rows.p) {
            append_priors(&mut rows.priors, alphabet, bases, params);
        }
    }
}

fn append_priors(out: &mut Vec<V>, alphabet: &[u8], bases: &[u8; LANES], params: &[V; 7]) {
    for &y in alphabet {
        out.push(std::array::from_fn(|l| {
            if bases[l] == y || bases[l] == b'N' || y == b'N' {
                params[5][l]
            } else {
                params[6][l]
            }
        }));
    }
}

/// Run one group for this pass. Row storage and spare checkpoints are local
/// to the read chunk and released when the chunk finishes.
fn group_pass(
    haps: &[Vec<u8>],
    alphabet: &[u8],
    plan: &Group,
    rows: &Rows,
    lens: &[usize],
    scratch: &mut Scratch,
    mut emit: impl FnMut(usize, V),
) {
    let group = &plan.indices;
    let hl = haps[group[0]].len();
    let n_rows = rows.x.len();
    let (init, init_log10) = initial_condition();
    let initial = init / hl as f64;
    let zero = [0.0; LANES];
    let mut checkpoints: Vec<Option<Checkpoint>> = vec![None; group.len()];
    let Scratch {
        m,
        ins,
        del,
        spare,
        origin,
    } = scratch;
    m.resize(hl + 1, zero);
    ins.resize(hl + 1, zero);
    del.resize(hl + 1, zero);
    origin.resize(n_rows + 1);
    let mut saving = Vec::new();
    let mut row_priors = Vec::new();
    for k in 0..group.len() {
        let hap = haps[group[k]].as_slice();
        let s = plan.start[k];
        let checkpoint = checkpoints[k].take();
        let from = checkpoint.as_ref().unwrap_or(origin);
        debug_assert_eq!(s > 0, checkpoint.is_some());
        for &(col, consumer) in &plan.saves[k] {
            let mut cp = spare.pop().unwrap_or_default();
            cp.resize(n_rows + 1);
            saving.push((col, consumer, cp));
        }
        // Row 0: deletions start anywhere along the haplotype.
        m[s..].fill(zero);
        ins[s..].fill(zero);
        del[s..].fill([initial; LANES]);
        if s > 0 {
            m[s] = from.m[0];
            ins[s] = from.i[0];
            del[s] = from.d[0];
        }
        for (c, _, cp) in saving.iter_mut() {
            cp.m[0] = m[*c];
            cp.i[0] = ins[*c];
            cp.d[0] = del[*c];
        }
        // Each lane's running sum over its last row, from column s.
        let mut sum = from.sum;
        for i in 0..n_rows {
            let boundary = (&from.m[i + 1], &from.i[i + 1], &from.d[i + 1]);
            let priors = if rows.priors.is_empty() {
                row_priors.clear();
                append_priors(&mut row_priors, alphabet, &rows.x[i], &rows.p[i]);
                &row_priors[..]
            } else {
                &rows.priors[i * alphabet.len()..(i + 1) * alphabet.len()]
            };
            #[cfg(target_arch = "aarch64")]
            nomics_simd::pairhmm_reads::row_in_place(
                priors,
                &rows.p[i],
                hap,
                s,
                boundary,
                (m, ins, del),
            );
            #[cfg(not(target_arch = "aarch64"))]
            row_in_place(priors, &rows.p[i], hap, s, boundary, (m, ins, del));
            for (c, _, cp) in saving.iter_mut() {
                cp.m[i + 1] = m[*c];
                cp.i[i + 1] = ins[*c];
                cp.d[i + 1] = del[*c];
            }
            // Lanes whose read ends on this row: their final sum, sequential
            // over columns, recording it at every checkpoint column.
            for (l, &len) in lens.iter().enumerate() {
                if len == i + 1 {
                    let mut acc = sum[l];
                    let mut next_save = 0;
                    while next_save < saving.len() && saving[next_save].0 == s {
                        saving[next_save].2.sum[l] = acc;
                        next_save += 1;
                    }
                    for j in s + 1..=hl {
                        acc += m[j][l] + ins[j][l];
                        while next_save < saving.len() && saving[next_save].0 == j {
                            saving[next_save].2.sum[l] = acc;
                            next_save += 1;
                        }
                    }
                    sum[l] = acc;
                }
            }
        }
        for v in &mut sum[..lens.len()] {
            *v = jmath::log10(*v) - init_log10;
        }
        emit(group[k], sum);
        if let Some(cp) = checkpoint {
            spare.push(cp);
        }
        for (_, consumer, cp) in saving.drain(..) {
            checkpoints[consumer] = Some(cp);
        }
    }
}

fn common_prefix(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).take_while(|(x, y)| x == y).count()
}

#[cfg_attr(target_arch = "aarch64", allow(dead_code))]
/// Replace the previous row with the current row, saving the previous-row
/// diagonal before overwriting each column.
fn row_in_place(
    priors: &[V],
    p: &[V; 7],
    hap: &[u8],
    s: usize,
    boundary: (&V, &V, &V),
    state: (&mut [V], &mut [V], &mut [V]),
) {
    let (m, ins, del) = state;
    let (mut md, mut id, mut dd) = (m[s], ins[s], del[s]);
    (m[s], ins[s], del[s]) = (*boundary.0, *boundary.1, *boundary.2);
    let [m2m, m2i, m2d, i2m, i2i, _, _] = p;
    for j in s + 1..=hap.len() {
        let y = hap[j - 1];
        let (mu, iu, du) = (m[j], ins[j], del[j]);
        for l in 0..LANES {
            let prior = priors[y as usize][l];
            m[j][l] = prior * (md[l] * m2m[l] + id[l] * i2m[l] + dd[l] * i2m[l]);
            ins[j][l] = mu[l] * m2i[l] + iu[l] * i2i[l];
            del[j][l] = m[j - 1][l] * m2d[l] + del[j - 1][l] * i2i[l];
        }
        (md, id, dd) = (mu, iu, du);
    }
}

#[cfg(all(test, target_arch = "aarch64"))]
mod tests {
    use super::*;

    #[test]
    fn neon_and_portable_rows_match_at_each_checkpoint() {
        let p: [V; 7] = std::array::from_fn(|r| std::array::from_fn(|l| (r + l + 1) as f64 / 17.0));
        let priors = [p[5], p[6]];
        let hap = [0, 1, 0, 1, 1, 0, 1];
        for s in 0..=hap.len() {
            let mut portable = (vec![p[0]; 8], vec![p[1]; 8], vec![p[2]; 8]);
            let mut neon = portable.clone();
            let boundary = (&p[2], &p[3], &p[4]);
            row_in_place(
                &priors,
                &p,
                &hap,
                s,
                boundary,
                (&mut portable.0, &mut portable.1, &mut portable.2),
            );
            nomics_simd::pairhmm_reads::row_in_place(
                &priors,
                &p,
                &hap,
                s,
                boundary,
                (&mut neon.0, &mut neon.1, &mut neon.2),
            );
            for (a, b) in [
                (&portable.0, &neon.0),
                (&portable.1, &neon.1),
                (&portable.2, &neon.2),
            ] {
                for (x, y) in a.iter().flatten().zip(b.iter().flatten()) {
                    assert_eq!(x.to_bits(), y.to_bits());
                }
            }
        }
    }
}
