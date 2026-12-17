//! Range-factorized equivalence classes and data-fixed VBEM reductions.
//! Set BMB_QUANT_INFERENCE_TIMING to print inference wall time (including
//! packing and the final M-step) and accumulated per-iteration phase times.
use std::io;

use bmb_mem::HostArray;
use rayon::prelude::*;
use statrs::function::gamma::digamma;

pub(crate) const RANGE_BINS: u32 = 4;

use crate::fxhash::{FxHashMap, FxHasher};

const SCALE: f64 = (1u64 << 40) as f64;
const UNIT_WEIGHT: u128 = 1u128 << 40;

#[inline]
fn hash_eq_key(tids: &[u32], bins: &[u32]) -> u64 {
    let mut h = FxHasher::default();
    h.add_word(tids.len() as u64);
    for (&t, &b) in tids.iter().zip(bins) {
        h.add_word((u64::from(t) << 32) | u64::from(b));
    }
    h.finish_u64()
}

struct EqEntry {
    hash: u64,
    offset: usize,
    len: u32,
    count: u64,
}

#[derive(Default)]
struct EqTable {
    /// Open-addressing table storing `entry_idx + 1` (0 = empty).
    buckets: Vec<u32>,
    entries: Vec<EqEntry>,
    arena_tids: Vec<u32>,
    arena_bins: Vec<u32>,
    arena_weights: Vec<u128>,
}

impl EqTable {
    fn maybe_grow(&mut self) {
        if self.buckets.is_empty() {
            self.buckets.resize(1024, 0);
            return;
        }
        if (self.entries.len() + 1) * 10 < self.buckets.len() * 6 {
            return;
        }
        let new_cap = self.buckets.len() * 2;
        let mask = new_cap - 1;
        let mut new_buckets = vec![0u32; new_cap];
        for (i, e) in self.entries.iter().enumerate() {
            let mut slot = (e.hash as usize) & mask;
            while new_buckets[slot] != 0 {
                slot = (slot + 1) & mask;
            }
            new_buckets[slot] = (i + 1) as u32;
        }
        self.buckets = new_buckets;
    }

    #[inline]
    fn add_f64(&mut self, tids: &[u32], bins: &[u32], weights: &[f64]) {
        self.maybe_grow();
        let hash = hash_eq_key(tids, bins);
        let mask = self.buckets.len() - 1;
        let mut slot = (hash as usize) & mask;
        loop {
            let idx = self.buckets[slot];
            if idx == 0 {
                let offset = self.arena_tids.len();
                self.arena_tids.extend_from_slice(tids);
                self.arena_bins.extend_from_slice(bins);
                self.arena_weights.extend(
                    weights
                        .iter()
                        .map(|&w| (w.max(0.0) * SCALE).round() as u128),
                );
                let entry_idx = self.entries.len();
                self.entries.push(EqEntry {
                    hash,
                    offset,
                    len: tids.len() as u32,
                    count: 1,
                });
                self.buckets[slot] = (entry_idx + 1) as u32;
                return;
            }
            let e = &mut self.entries[(idx - 1) as usize];
            if e.hash == hash && e.len as usize == tids.len() {
                let off = e.offset;
                let end = off + tids.len();
                if &self.arena_tids[off..end] == tids && &self.arena_bins[off..end] == bins {
                    e.count += 1;
                    for (dst, &w) in self.arena_weights[off..end].iter_mut().zip(weights) {
                        *dst += (w.max(0.0) * SCALE).round() as u128;
                    }
                    return;
                }
            }
            slot = (slot + 1) & mask;
        }
    }

    #[inline]
    fn merge_u128(&mut self, hash: u64, tids: &[u32], bins: &[u32], count: u64, weights: &[u128]) {
        self.maybe_grow();
        let mask = self.buckets.len() - 1;
        let mut slot = (hash as usize) & mask;
        loop {
            let idx = self.buckets[slot];
            if idx == 0 {
                let offset = self.arena_tids.len();
                self.arena_tids.extend_from_slice(tids);
                self.arena_bins.extend_from_slice(bins);
                self.arena_weights.extend_from_slice(weights);
                let entry_idx = self.entries.len();
                self.entries.push(EqEntry {
                    hash,
                    offset,
                    len: tids.len() as u32,
                    count,
                });
                self.buckets[slot] = (entry_idx + 1) as u32;
                return;
            }
            let e = &mut self.entries[(idx - 1) as usize];
            if e.hash == hash && e.len as usize == tids.len() {
                let off = e.offset;
                let end = off + tids.len();
                if &self.arena_tids[off..end] == tids && &self.arena_bins[off..end] == bins {
                    e.count += count;
                    for (dst, &w) in self.arena_weights[off..end].iter_mut().zip(weights) {
                        *dst += w;
                    }
                    return;
                }
            }
            slot = (slot + 1) & mask;
        }
    }
}

#[derive(Default)]
pub(crate) struct Builder {
    /// Fast-path accumulator for unit-weight singleton classes `([tid], [5])`.
    singletons: FxHashMap<u32, u64>,
    table: EqTable,
    scratch_tids: Vec<u32>,
    scratch_bins: Vec<u32>,
}

pub(crate) struct Class {
    pub tids: Vec<usize>,
    pub count: u64,
    pub weights: Vec<f64>,
}

impl Builder {
    #[cfg(test)]
    pub fn add(&mut self, tids: Vec<usize>, weights: Vec<f64>) {
        self.add_slice(&tids, &weights);
    }

    #[inline]
    pub fn add_singleton_unit(&mut self, tid: usize) {
        *self.singletons.entry(tid as u32).or_insert(0) += 1;
    }

    #[inline]
    pub fn add_slice(&mut self, tids: &[usize], weights: &[f64]) {
        if tids.len() == 1 && weights[0] == 1.0 {
            self.add_singleton_unit(tids[0]);
            return;
        }
        let ranges = (tids.len() as f64).sqrt() as u32 + RANGE_BINS;
        self.scratch_tids.clear();
        self.scratch_bins.clear();
        let ranges_f = ranges as f64;
        for (&t, &w) in tids.iter().zip(weights) {
            self.scratch_tids.push(t as u32);
            self.scratch_bins.push((w * ranges_f) as u32);
        }
        self.table
            .add_f64(&self.scratch_tids, &self.scratch_bins, weights);
    }

    #[cfg(test)]
    pub fn finish(self, effective: &[f64]) -> Vec<Class> {
        Self::merge_and_finish(vec![self], effective)
    }

    /// Merge all per-worker builders in parallel across disjoint contiguous
    /// ranges of `tids[0]`, sort each bucket lexicographically by `(tids, bins)`,
    /// and normalize effective-length weights. Because bucket ranges are
    /// monotonic in `tids[0]`, concatenating buckets 0..P produces the exact
    /// global `(tids, bins)` order of `BTreeMap`.
    pub fn merge_and_finish(builders: Vec<Builder>, effective: &[f64]) -> Vec<Class> {
        if builders
            .iter()
            .all(|b| b.singletons.is_empty() && b.table.entries.is_empty())
        {
            return Vec::new();
        }
        let num_buckets = 64usize;
        let max_tid = effective.len().max(1);
        let bucket_of = |tid0: u32| -> usize {
            ((tid0 as usize) * num_buckets / max_tid).min(num_buckets - 1)
        };

        struct Partitioned {
            entries: Vec<Vec<u32>>,
            singletons: Vec<Vec<(u32, u64)>>,
        }

        let partitioned: Vec<Partitioned> = builders
            .par_iter()
            .map(|b| {
                let mut entries = vec![Vec::new(); num_buckets];
                for (i, e) in b.table.entries.iter().enumerate() {
                    let tid0 = if e.len > 0 {
                        b.table.arena_tids[e.offset]
                    } else {
                        0
                    };
                    entries[bucket_of(tid0)].push(i as u32);
                }
                let mut singletons = vec![Vec::new(); num_buckets];
                for (&tid, &count) in &b.singletons {
                    singletons[bucket_of(tid)].push((tid, count));
                }
                Partitioned {
                    entries,
                    singletons,
                }
            })
            .collect();

        let bucket_classes: Vec<Vec<Class>> = (0..num_buckets)
            .into_par_iter()
            .map(|bucket| {
                let mut merged = EqTable::default();
                for (bi, b) in builders.iter().enumerate() {
                    for &ei in &partitioned[bi].entries[bucket] {
                        let e = &b.table.entries[ei as usize];
                        let off = e.offset;
                        let end = off + e.len as usize;
                        merged.merge_u128(
                            e.hash,
                            &b.table.arena_tids[off..end],
                            &b.table.arena_bins[off..end],
                            e.count,
                            &b.table.arena_weights[off..end],
                        );
                    }
                    for &(tid, count) in &partitioned[bi].singletons[bucket] {
                        let tids = [tid];
                        let bins = [5u32];
                        let h = hash_eq_key(&tids, &bins);
                        merged.merge_u128(h, &tids, &bins, count, &[u128::from(count) * UNIT_WEIGHT]);
                    }
                }
                let mut order: Vec<usize> = (0..merged.entries.len()).collect();
                order.sort_unstable_by(|&a, &b| {
                    let ea = &merged.entries[a];
                    let eb = &merged.entries[b];
                    let ta = &merged.arena_tids[ea.offset..ea.offset + ea.len as usize];
                    let tb = &merged.arena_tids[eb.offset..eb.offset + eb.len as usize];
                    ta.cmp(tb).then_with(|| {
                        let ba = &merged.arena_bins[ea.offset..ea.offset + ea.len as usize];
                        let bb = &merged.arena_bins[eb.offset..eb.offset + eb.len as usize];
                        ba.cmp(bb)
                    })
                });
                let mut classes = Vec::with_capacity(order.len());
                for idx in order {
                    let e = &merged.entries[idx];
                    let off = e.offset;
                    let end = off + e.len as usize;
                    let tids_u32 = &merged.arena_tids[off..end];
                    let ws = &merged.arena_weights[off..end];
                    let mut weights: Vec<f64> = ws
                        .iter()
                        .zip(tids_u32)
                        .map(|(&w, &t)| (w as f64 / SCALE) / effective[t as usize].max(1.0))
                        .collect();
                    let total: f64 = weights.iter().sum();
                    if total > 0.0 {
                        for w in &mut weights {
                            *w /= total;
                        }
                    }
                    classes.push(Class {
                        tids: tids_u32.iter().map(|&t| t as usize).collect(),
                        weights,
                        count: e.count,
                    });
                }
                classes
            })
            .collect();

        let total_classes: usize = bucket_classes.iter().map(Vec::len).sum();
        let mut out = Vec::with_capacity(total_classes);
        for mut part in bucket_classes {
            out.append(&mut part);
        }
        out
    }
}

/// The class order, incidence order, and logical shard boundaries are frozen.
/// Only independent transcripts may be scheduled in a different order.
struct Packed {
    offsets: HostArray<usize>,
    counts: HostArray<f64>,
    tids: HostArray<u32>,
    weights: HostArray<f64>,
    /// Dense inference ID -> original BAM transcript ID, in ascending order.
    active: HostArray<usize>,
}

impl Packed {
    fn new(classes: &[Class], n: usize) -> io::Result<Self> {
        let mut used = HostArray::<usize>::zeroed(n)?;
        for c in classes {
            for &t in &c.tids {
                used[t] = 1;
            }
        }
        let mut active = HostArray::zeroed(used.iter().sum())?;
        let mut rank = 0;
        for (t, used) in used.iter_mut().enumerate() {
            if *used != 0 {
                active[rank] = t;
                *used = rank;
                rank += 1;
            }
        }
        let mut offsets = HostArray::<usize>::zeroed(classes.len() + 1)?;
        for (i, c) in classes.iter().enumerate() {
            offsets[i + 1] = offsets[i] + c.tids.len();
        }
        let entries = offsets[classes.len()];
        let mut tids = HostArray::zeroed(entries)?;
        let mut weights = HostArray::zeroed(entries)?;
        for (i, c) in classes.iter().enumerate() {
            for (dst, &t) in tids[offsets[i]..offsets[i + 1]].iter_mut().zip(&c.tids) {
                *dst = used[t] as u32;
            }
            weights[offsets[i]..offsets[i + 1]].copy_from_slice(&c.weights);
        }
        Ok(Self {
            offsets,
            counts: HostArray::collect_exact(classes.iter().map(|c| c.count as f64))?,
            tids,
            weights,
            active,
        })
    }
}

/// Shared contiguous backing buffers for all shards so all 128 shards share
/// four huge-page-backed arrays instead of hundreds of sparse 2 MiB mappings.
struct ShardData {
    class_offsets: HostArray<u32>,
    class_counts: HostArray<f64>,
    locals: HostArray<u32>,
    weights: HostArray<f64>,
}

struct Shard {
    #[cfg(test)]
    start: usize,
    #[cfg(test)]
    end: usize,
    /// Original logical shard index (0..num_shards), preserved for `Merge`.
    id: usize,
    /// Range into `ShardData::{class_offsets, class_counts}`.
    class_start: usize,
    class_end: usize,
    /// Base offset into `ShardData::{locals, weights}`.
    entry_base: usize,
    /// Number of remaining incidences in this shard (used for LPT dispatch).
    entry_count: usize,
    /// Dense active transcript IDs touched by this shard, sorted ascending.
    touched: Vec<u32>,
    /// Pre-accumulated counts of leading singleton classes (those occurring
    /// before any multi-transcript class touches the same local transcript in
    /// this shard). Copying `init_sums` into `sums` at the start of each
    /// iteration preserves exact IEEE-754 addition order.
    init_sums: Vec<f64>,
    /// L1-resident per-iteration gather of `theta[touched[l]]` and output sums.
    local_theta: Vec<f64>,
    sums: Vec<f64>,
    scratch: Vec<f64>,
}

struct BuiltShard {
    #[cfg(test)]
    start: usize,
    #[cfg(test)]
    end: usize,
    id: usize,
    touched: Vec<u32>,
    init_sums: Vec<f64>,
    class_offsets: Vec<u32>,
    class_counts: Vec<f64>,
    locals: Vec<u32>,
    weights: Vec<f64>,
}

fn shard_plan_data(packed: &Packed) -> io::Result<(ShardData, Vec<Shard>)> {
    let offsets = &packed.offsets;
    let classes = packed.counts.len();
    let entries = packed.tids.len();
    let count = entries.div_ceil(4096).clamp(1, 128.min(classes.max(1)));
    let mut boundaries = vec![0];
    for i in 1..count {
        let target = (entries as u128 * i as u128).div_ceil(count as u128) as usize;
        let low = boundaries[i - 1] + 1;
        let high = classes - (count - i);
        let upper = (low + offsets[low..=high].partition_point(|&v| v < target)).min(high);
        let lower = upper.saturating_sub(1).max(low);
        boundaries.push(
            if offsets[lower].abs_diff(target) <= offsets[upper].abs_diff(target) {
                lower
            } else {
                upper
            },
        );
    }
    boundaries.push(classes);
    let pairs: Vec<(usize, usize, usize)> = boundaries
        .windows(2)
        .enumerate()
        .map(|(id, r)| (id, r[0], r[1]))
        .collect();
    let built: Vec<BuiltShard> = pairs
        .into_par_iter()
        .map(|(id, start, end)| {
            let tids = &packed.tids[offsets[start]..offsets[end]];
            let mut touched: Vec<u32> = tids.to_vec();
            touched.sort_unstable();
            touched.dedup();

            let mut init_sums = vec![0.0f64; touched.len()];
            let mut seen_multi = vec![false; touched.len()];
            let mut class_offsets = Vec::with_capacity(end - start + 1);
            let mut class_counts = Vec::with_capacity(end - start);
            let mut locals = Vec::with_capacity(tids.len());
            let mut weights = Vec::with_capacity(tids.len());
            class_offsets.push(0u32);

            for i in start..end {
                let s = offsets[i];
                let e = offsets[i + 1];
                let len = e - s;
                if len == 1 {
                    let local = touched.binary_search(&packed.tids[s]).unwrap();
                    if !seen_multi[local] {
                        init_sums[local] += packed.counts[i];
                        continue;
                    }
                    locals.push(local as u32);
                    weights.push(packed.weights[s]);
                    class_counts.push(packed.counts[i]);
                    class_offsets.push(locals.len() as u32);
                } else {
                    for k in s..e {
                        let local = touched.binary_search(&packed.tids[k]).unwrap();
                        seen_multi[local] = true;
                        locals.push(local as u32);
                        weights.push(packed.weights[k]);
                    }
                    class_counts.push(packed.counts[i]);
                    class_offsets.push(locals.len() as u32);
                }
            }

            BuiltShard {
                #[cfg(test)]
                start,
                #[cfg(test)]
                end,
                id,
                touched,
                init_sums,
                class_offsets,
                class_counts,
                locals,
                weights,
            }
        })
        .collect();

    let total_classes: usize = built.iter().map(|b| b.class_counts.len()).sum();
    let total_entries: usize = built.iter().map(|b| b.locals.len()).sum();
    let mut class_offsets = HostArray::<u32>::zeroed(total_classes + built.len())?;
    let mut class_counts = HostArray::<f64>::zeroed(total_classes)?;
    let mut locals = HostArray::<u32>::zeroed(total_entries)?;
    let mut weights = HostArray::<f64>::zeroed(total_entries)?;
    let mut shards = Vec::with_capacity(built.len());

    let mut c_cursor = 0usize;
    let mut o_cursor = 0usize;
    let mut e_cursor = 0usize;
    for b in built {
        let n_classes = b.class_counts.len();
        let n_entries = b.locals.len();
        class_offsets[o_cursor..o_cursor + n_classes + 1].copy_from_slice(&b.class_offsets);
        class_counts[c_cursor..c_cursor + n_classes].copy_from_slice(&b.class_counts);
        locals[e_cursor..e_cursor + n_entries].copy_from_slice(&b.locals);
        weights[e_cursor..e_cursor + n_entries].copy_from_slice(&b.weights);
        let touched_len = b.touched.len();
        shards.push(Shard {
            #[cfg(test)]
            start: b.start,
            #[cfg(test)]
            end: b.end,
            id: b.id,
            class_start: c_cursor,
            class_end: c_cursor + n_classes,
            entry_base: e_cursor,
            entry_count: n_entries,
            touched: b.touched,
            init_sums: b.init_sums,
            local_theta: vec![0.0; touched_len],
            sums: vec![0.0; touched_len],
            scratch: Vec::new(),
        });
        c_cursor += n_classes;
        o_cursor += n_classes + 1;
        e_cursor += n_entries;
    }

    Ok((
        ShardData {
            class_offsets,
            class_counts,
            locals,
            weights,
        },
        shards,
    ))
}

#[cfg(test)]
fn shard_plan(packed: &Packed) -> io::Result<Vec<Shard>> {
    Ok(shard_plan_data(packed)?.1)
}

/// Transpose the shard merge, preserving ascending logical shard order
/// separately for every transcript even when `shards` are dispatched in LPT
/// order. Each packed `u32` entry encodes `(physical_shard_idx << 25) | local`.
struct Merge {
    offsets: HostArray<u32>,
    packed: HostArray<u32>,
}

const LOCAL_BITS: u32 = 25;
const LOCAL_MASK: u32 = (1 << LOCAL_BITS) - 1;

impl Merge {
    fn new(shards: &[Shard], active: &[usize], n: usize) -> io::Result<Self> {
        debug_assert!(shards.len() <= 128);
        let mut by_logical = vec![0usize; shards.len()];
        for (phys, shard) in shards.iter().enumerate() {
            by_logical[shard.id] = phys;
        }
        let mut offsets = HostArray::<u32>::zeroed(n + 1)?;
        for &phys in &by_logical {
            let shard = &shards[phys];
            debug_assert!(shard.touched.len() <= LOCAL_MASK as usize);
            for &r in &shard.touched {
                offsets[active[r as usize] + 1] += 1;
            }
        }
        for t in 0..n {
            offsets[t + 1] += offsets[t];
        }
        let entries = offsets[n] as usize;
        let mut packed = HostArray::<u32>::zeroed(entries)?;
        let mut cursor = HostArray::collect_exact(offsets[..n].iter().copied())?;
        for &phys in &by_logical {
            let shard = &shards[phys];
            let s_bits = (phys as u32) << LOCAL_BITS;
            for (local, &r) in shard.touched.iter().enumerate() {
                let slot = &mut cursor[active[r as usize]];
                packed[*slot as usize] = s_bits | (local as u32);
                *slot += 1;
            }
        }
        Ok(Self { offsets, packed })
    }

    /// Reduce shard sums into length-`n` `next` (skipping permanently zero
    /// inactive transcripts) and, when `check_convergence` is true, compute
    /// the exact max relative change against `alpha` in the same parallel pass.
    fn apply(
        &self,
        shards: &[Shard],
        alpha: &[f64],
        next: &mut [f64],
        check_convergence: bool,
    ) -> f64 {
        const CHUNK: usize = 1024;
        next.par_chunks_mut(CHUNK)
            .zip(alpha.par_chunks(CHUNK))
            .enumerate()
            .map(|(chunk_idx, (dst_chunk, old_chunk))| {
                let base = chunk_idx * CHUNK;
                let mut max_diff = f64::NEG_INFINITY;
                for (j, (dst, &old_a)) in dst_chunk.iter_mut().zip(old_chunk).enumerate() {
                    let t = base + j;
                    let start = self.offsets[t] as usize;
                    let end = self.offsets[t + 1] as usize;
                    let count = end - start;
                    if count == 0 {
                        continue;
                    }
                    let sum = match count {
                        1 => {
                            let p = self.packed[start];
                            shards[(p >> LOCAL_BITS) as usize].sums[(p & LOCAL_MASK) as usize]
                        }
                        2 => {
                            let p0 = self.packed[start];
                            let p1 = self.packed[start + 1];
                            shards[(p0 >> LOCAL_BITS) as usize].sums[(p0 & LOCAL_MASK) as usize]
                                + shards[(p1 >> LOCAL_BITS) as usize].sums
                                    [(p1 & LOCAL_MASK) as usize]
                        }
                        _ => {
                            let mut s = 0.0;
                            for &p in &self.packed[start..end] {
                                s += shards[(p >> LOCAL_BITS) as usize].sums
                                    [(p & LOCAL_MASK) as usize];
                            }
                            s
                        }
                    };
                    *dst = sum;
                    if check_convergence && old_a > 0.01 && sum > 0.0 {
                        let d = (sum - old_a).abs() / sum;
                        if d > max_diff {
                            max_diff = d;
                        }
                    }
                }
                max_diff
            })
            .reduce(|| f64::NEG_INFINITY, f64::max)
    }
}

fn run_shard(shard: &mut Shard, data: &ShardData, theta: &[f64]) {
    shard.sums.copy_from_slice(&shard.init_sums);
    let mut all_pos = true;
    for (dst, &t) in shard.local_theta.iter_mut().zip(shard.touched.iter()) {
        let th = theta[t as usize];
        all_pos &= th > 0.0;
        *dst = th;
    }
    let ltheta: &[f64] = &shard.local_theta;
    let sums: &mut [f64] = &mut shard.sums;
    let n_classes = shard.class_end - shard.class_start;
    let o_base = shard.class_start + shard.id;
    let offsets: &[u32] = &data.class_offsets[o_base..o_base + n_classes + 1];
    let counts: &[f64] = &data.class_counts[shard.class_start..shard.class_end];
    let locals: &[u32] = &data.locals[shard.entry_base..shard.entry_base + shard.entry_count];
    let weights: &[f64] = &data.weights[shard.entry_base..shard.entry_base + shard.entry_count];

    if all_pos {
        let scratch = &mut shard.scratch;
        for (i, &count) in counts.iter().enumerate() {
            let s = offsets[i] as usize;
            let e = offsets[i + 1] as usize;
            match e - s {
                0 => {}
                1 => {
                    sums[locals[s] as usize] += count;
                }
                2 => {
                    let l0 = locals[s] as usize;
                    let l1 = locals[s + 1] as usize;
                    let p0 = ltheta[l0] * weights[s];
                    let p1 = ltheta[l1] * weights[s + 1];
                    let denom = p0 + p1;
                    if denom > f64::MIN_POSITIVE {
                        let factor = count / denom;
                        sums[l0] += p0 * factor;
                        sums[l1] += p1 * factor;
                    }
                }
                3 => {
                    let l0 = locals[s] as usize;
                    let l1 = locals[s + 1] as usize;
                    let l2 = locals[s + 2] as usize;
                    let p0 = ltheta[l0] * weights[s];
                    let p1 = ltheta[l1] * weights[s + 1];
                    let p2 = ltheta[l2] * weights[s + 2];
                    let denom = (p0 + p1) + p2;
                    if denom > f64::MIN_POSITIVE {
                        let factor = count / denom;
                        sums[l0] += p0 * factor;
                        sums[l1] += p1 * factor;
                        sums[l2] += p2 * factor;
                    }
                }
                4 => {
                    let l0 = locals[s] as usize;
                    let l1 = locals[s + 1] as usize;
                    let l2 = locals[s + 2] as usize;
                    let l3 = locals[s + 3] as usize;
                    let p0 = ltheta[l0] * weights[s];
                    let p1 = ltheta[l1] * weights[s + 1];
                    let p2 = ltheta[l2] * weights[s + 2];
                    let p3 = ltheta[l3] * weights[s + 3];
                    let denom = ((p0 + p1) + p2) + p3;
                    if denom > f64::MIN_POSITIVE {
                        let factor = count / denom;
                        sums[l0] += p0 * factor;
                        sums[l1] += p1 * factor;
                        sums[l2] += p2 * factor;
                        sums[l3] += p3 * factor;
                    }
                }
                len if len <= 64 => {
                    let ls = &locals[s..e];
                    let ws = &weights[s..e];
                    let mut buf = [0.0f64; 64];
                    let mut denom = 0.0;
                    for k in 0..len {
                        let p = ltheta[ls[k] as usize] * ws[k];
                        buf[k] = p;
                        denom += p;
                    }
                    if denom > f64::MIN_POSITIVE {
                        let factor = count / denom;
                        for k in 0..len {
                            sums[ls[k] as usize] += buf[k] * factor;
                        }
                    }
                }
                len => {
                    let ls = &locals[s..e];
                    let ws = &weights[s..e];
                    scratch.clear();
                    let mut denom = 0.0;
                    for k in 0..len {
                        let p = ltheta[ls[k] as usize] * ws[k];
                        scratch.push(p);
                        denom += p;
                    }
                    if denom > f64::MIN_POSITIVE {
                        let factor = count / denom;
                        for k in 0..len {
                            sums[ls[k] as usize] += scratch[k] * factor;
                        }
                    }
                }
            }
        }
    } else {
        for (i, &count) in counts.iter().enumerate() {
            let s = offsets[i] as usize;
            let e = offsets[i + 1] as usize;
            let ls = &locals[s..e];
            let ws = &weights[s..e];
            if ls.len() == 1 {
                sums[ls[0] as usize] += count;
                continue;
            }
            let mut denom = 0.0;
            for (&l, &w) in ls.iter().zip(ws) {
                let th = ltheta[l as usize];
                if th > 0.0 {
                    denom += th * w;
                }
            }
            if denom > f64::MIN_POSITIVE {
                let factor = count / denom;
                for (&l, &w) in ls.iter().zip(ws) {
                    let th = ltheta[l as usize];
                    if th > 0.0 {
                        sums[l as usize] += th * w * factor;
                    }
                }
            }
        }
    }
}

type Observer<'a> = &'a mut dyn FnMut(f64, &[f64]);

type Estimate = (HostArray<f64>, u32, bool, f64);

pub(crate) fn optimize(classes: &[Class], n: usize) -> io::Result<Estimate> {
    optimize_inner(classes, n, None)
}

#[cfg(test)]
fn optimize_observed(
    classes: &[Class],
    n: usize,
    mut observe: impl FnMut(f64, &[f64]),
) -> io::Result<Estimate> {
    optimize_inner(classes, n, Some(&mut observe))
}

fn optimize_inner(
    classes: &[Class],
    n: usize,
    mut observe: Option<Observer<'_>>,
) -> io::Result<Estimate> {
    let timer =
        std::env::var_os("BMB_QUANT_INFERENCE_TIMING").map(|_| std::time::Instant::now());
    let total: u64 = classes.iter().map(|c| c.count).sum();
    let packed = Packed::new(classes, n)?;
    let m = packed.active.len();
    let init = total as f64 / n as f64;
    let mut alpha = HostArray::<f64>::zeroed(n)?;
    alpha.fill(init);
    let mut next = HostArray::<f64>::zeroed(n)?;
    let mut theta = HostArray::<f64>::zeroed(m)?;
    // Cache digamma(x) keyed on the exact bits of `x = a + 0.01`. For any
    // decaying transcript with `a < 8.67e-19`, `a + 0.01 == 0.01` bit-for-bit,
    // so both digamma(x) and exp(digamma(x) - norm) equal the precomputed
    // `zero_theta` without calling digamma or exp.
    let mut previous = HostArray::<f64>::zeroed(m)?;
    previous.fill(f64::NAN);
    let mut psi = HostArray::<f64>::zeroed(m)?;
    let digamma_001 = digamma(0.01);

    let (data, mut shards) = shard_plan_data(&packed)?;
    // Longest-processing-time-first dispatch across shards eliminates tail
    // stalls on heterogeneous cores; `Merge` still reduces in logical `id` order.
    shards.sort_by(|a, b| b.entry_count.cmp(&a.entry_count).then_with(|| a.id.cmp(&b.id)));
    let merge = Merge::new(&shards, &packed.active, n)?;

    let mut iterations = 0;
    let mut converged = false;
    let mut phases = [std::time::Duration::ZERO; 4];
    while iterations < 10_000 {
        let phase = timer.map(|_| std::time::Instant::now());
        let norm = if iterations == 0 {
            let term = init + 0.01;
            let norm = digamma((0..n).fold(0.0f64, |s, _| s + term));
            if let Some(p) = phase {
                phases[0] += p.elapsed();
            }
            let phase = timer.map(|_| std::time::Instant::now());
            if term > 1e-10 {
                let psi0 = digamma(term);
                let theta0 = (psi0 - norm).exp();
                psi.fill(psi0);
                previous.fill(term);
                theta.fill(theta0);
            } else {
                theta.fill(0.0);
            }
            if let Some(p) = phase {
                phases[1] += p.elapsed();
            }
            norm
        } else {
            // Overlap the serial branchless `norm` sum (1 thread) with
            // parallel `digamma(x)` cache updates (other threads).
            let (norm, ()) = rayon::join(
                || digamma(alpha.iter().map(|&a| a + 0.01).sum()),
                || {
                    packed
                        .active
                        .par_iter()
                        .zip(previous.par_iter_mut())
                        .zip(psi.par_iter_mut())
                        .with_min_len(512)
                        .for_each(|((&t, prev), psi_slot)| {
                            let x = alpha[t] + 0.01;
                            if x != 0.01 && x > 1e-10 && x.to_bits() != prev.to_bits() {
                                *psi_slot = digamma(x);
                                *prev = x;
                            }
                        });
                },
            );
            if let Some(p) = phase {
                phases[0] += p.elapsed();
            }
            let phase = timer.map(|_| std::time::Instant::now());
            let zero_theta = (digamma_001 - norm).exp();
            theta
                .par_iter_mut()
                .zip(packed.active.par_iter())
                .zip(psi.par_iter())
                .with_min_len(512)
                .for_each(|((dst, &t), &psi_val)| {
                    let x = alpha[t] + 0.01;
                    *dst = if x == 0.01 {
                        zero_theta
                    } else if x > 1e-10 {
                        (psi_val - norm).exp()
                    } else {
                        0.0
                    };
                });
            if let Some(p) = phase {
                phases[1] += p.elapsed();
            }
            norm
        };
        let phase = timer.map(|_| std::time::Instant::now());
        shards
            .par_iter_mut()
            .with_max_len(1)
            .for_each(|shard| run_shard(shard, &data, &theta));
        if let Some(p) = phase {
            phases[2] += p.elapsed();
        }
        let phase = timer.map(|_| std::time::Instant::now());
        iterations += 1;
        let check_conv = iterations >= 50;
        let difference = merge.apply(&shards, &alpha, &mut next, check_conv);
        if check_conv {
            converged = difference.is_finite() && difference < 0.01;
        }
        if let Some(p) = phase {
            phases[3] += p.elapsed();
        }
        if let Some(obs) = observe.as_deref_mut() {
            obs(norm, &next);
        }
        std::mem::swap(&mut alpha, &mut next);
        if iterations == 1 {
            // Clear initial `init` values from inactive positions once;
            // thereafter both `alpha` and `next` stay permanently 0.0 there.
            next.fill(0.0);
        }
        if converged {
            break;
        }
    }
    // The last M-step retains the original sequential class/incidence order.
    // Transcripts absent from all classes never contribute to this calculation.
    theta
        .par_iter_mut()
        .zip(packed.active.par_iter())
        .zip(previous.par_iter())
        .zip(psi.par_iter())
        .with_min_len(512)
        .for_each(|(((dst, &t), &prev), &cached_psi)| {
            let a = alpha[t];
            let x = a + 0.01;
            *dst = if a < 1e-8 {
                0.0
            } else if x == 0.01 {
                digamma_001.exp()
            } else if x.to_bits() == prev.to_bits() {
                cached_psi.exp()
            } else {
                digamma(x).exp()
            };
        });
    next.fill(0.0);
    let mut dropped = 0.0;
    for i in 0..packed.counts.len() {
        let start = packed.offsets[i];
        let end = packed.offsets[i + 1];
        let tids = &packed.tids[start..end];
        let weights = &packed.weights[start..end];
        if tids.len() == 1 {
            let t = packed.active[tids[0] as usize];
            if alpha[t] >= 1e-8 {
                next[t] += packed.counts[i];
            } else {
                dropped += packed.counts[i];
            }
        } else {
            let denominator: f64 = tids
                .iter()
                .zip(weights)
                .map(|(&r, &w)| theta[r as usize] * w)
                .sum();
            if denominator > f64::MIN_POSITIVE {
                let factor = packed.counts[i] / denominator;
                for (&r, &w) in tids.iter().zip(weights) {
                    let value = theta[r as usize] * w;
                    if value > 0.0 {
                        next[packed.active[r as usize]] += value * factor;
                    }
                }
            } else {
                dropped += packed.counts[i];
            }
        }
    }
    if let Some(start) = timer {
        eprintln!(
            "bmb-quant inference: {:.6}s, {iterations} iterations, {} shards, {n} transcripts, {} active",
            start.elapsed().as_secs_f64(),
            shards.len(),
            packed.active.len()
        );
        eprintln!(
            "bmb-quant inference phases: norm+psi={:.6}s theta={:.6}s shards={:.6}s merge+conv={:.6}s",
            phases[0].as_secs_f64(),
            phases[1].as_secs_f64(),
            phases[2].as_secs_f64(),
            phases[3].as_secs_f64(),
        );
    }
    Ok((next, iterations, converged, dropped))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ambiguous_fragments_follow_unique_evidence() {
        let classes = vec![
            Class {
                tids: vec![0],
                weights: vec![1.0],
                count: 10,
            },
            Class {
                tids: vec![0, 1],
                weights: vec![0.5, 0.5],
                count: 100,
            },
            Class {
                tids: vec![1],
                weights: vec![1.0],
                count: 90,
            },
        ];
        let (counts, iterations, converged, _) = optimize(&classes, 3).unwrap();
        assert!(converged && iterations >= 50);
        assert_eq!(counts[2], 0.0);
        assert!((counts.iter().sum::<f64>() - 200.0).abs() < 1e-10);
        assert!(counts[0] < 21.0 && counts[1] > 179.0);
    }
}

#[cfg(test)]
mod determinism_tests {
    use super::*;

    #[test]
    fn multiple_shards_are_identical_at_one_and_six_threads() {
        let mut classes = Vec::new();
        for i in 0..5000 {
            classes.push(Class {
                tids: vec![i % 257, 257 + i % 251],
                weights: vec![0.3, 0.7],
                count: (1 + i % 13) as u64,
            });
        }
        classes.sort_by(|a, b| a.tids.cmp(&b.tids));
        assert!(
            shard_plan(&Packed::new(&classes, 508).unwrap())
                .unwrap()
                .len()
                > 1
        );
        let estimate = |threads| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| optimize(&classes, 508).unwrap())
        };
        let (one, it1, conv1, _) = estimate(1);
        let (six, it6, conv6, _) = estimate(6);
        assert_eq!(it1, it6);
        assert_eq!(conv1, conv6);
        assert_eq!(
            one.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            six.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
        );
        let total: u64 = classes.iter().map(|c| c.count).sum();
        assert!((one.iter().sum::<f64>() - total as f64).abs() < 1e-8);
    }

    #[test]
    fn fixed_point_classes_do_not_depend_on_fragment_order() {
        let weights: Vec<Vec<f64>> = (1..1000)
            .map(|i| {
                let a = 0.3 + i as f64 * 0.00001;
                vec![a, 1.0 - a]
            })
            .collect();
        let collapse = |reverse| {
            let mut b = Builder::default();
            let mut order: Vec<_> = weights.iter().collect();
            if reverse {
                order.reverse();
            }
            for w in order {
                b.add(vec![0, 1], w.clone());
            }
            b.finish(&[100.0, 200.0])
        };
        let a = collapse(false);
        let b = collapse(true);
        assert_eq!(a.len(), b.len());
        for (a, b) in a.iter().zip(&b) {
            assert_eq!(a.count, b.count);
            assert_eq!(
                a.weights.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
                b.weights.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
            );
        }
    }
}

#[cfg(test)]
mod reference;

#[cfg(test)]
mod equivalence_tests {
    use super::*;

    fn check(classes: &[Class], n: usize) {
        let packed = Packed::new(classes, n).unwrap();
        let shards = shard_plan(&packed).unwrap();
        assert_eq!(
            shards.iter().map(|s| (s.start, s.end)).collect::<Vec<_>>(),
            reference::boundaries(classes),
            "logical shard boundaries must never depend on worker count or layout"
        );
        let mut trace = Vec::new();
        let (expected, iterations, converged) = reference::optimize(classes, n, |norm, next| {
            trace.push((
                norm.to_bits(),
                next.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            ));
        })
        .unwrap();
        for threads in [1, 6, 20] {
            let mut step = 0;
            let (actual, actual_iterations, actual_converged, _) = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    optimize_observed(classes, n, |norm, next| {
                        assert_eq!(norm.to_bits(), trace[step].0, "norm at iteration {step}");
                        for (t, (value, &expected)) in next.iter().zip(&trace[step].1).enumerate() {
                            assert_eq!(
                                value.to_bits(),
                                expected,
                                "iteration {step}, transcript {t}, {threads} threads"
                            );
                        }
                        step += 1;
                    })
                    .unwrap()
                });
            assert_eq!(step, trace.len());
            assert_eq!(
                (actual_iterations, actual_converged),
                (iterations, converged)
            );
            assert_eq!(
                actual.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
                expected.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
                "final sequential masked M-step"
            );
        }
    }

    #[test]
    fn every_iteration_matches_original_with_sparse_and_tiny_transcripts() {
        let mut classes = Vec::new();
        let mut state = 0x428a_2f98_d728_ae22u64;
        for i in 0..1800 {
            let len = 1 + i % 23;
            let mut tids = Vec::new();
            let mut weights = Vec::new();
            for j in 0..len {
                // Nonnegative values spanning zero, subnormals, and unequal
                // weights exercise filters and the final transcript mask.
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                tids.push(((i * 17 + j * 31) % 1021) * 5);
                weights.push(match state % 13 {
                    0 => 0.0,
                    1 => 1e-320,
                    2 => 1e-20,
                    _ => (1 + state % 997) as f64 / 997.0,
                });
            }
            classes.push(Class {
                tids,
                weights,
                count: 1 + state % 10_000,
            });
        }
        // Identical transcript lists in separate classes must not be combined.
        classes.push(Class {
            tids: vec![5999],
            weights: vec![1.0],
            count: 9007199254740993,
        });
        classes.push(Class {
            tids: vec![5999],
            weights: vec![1.0],
            count: 3,
        });
        // An ambiguous transcript that falls below the last M-step's mask.
        classes.push(Class {
            tids: vec![0, 5998],
            weights: vec![1.0, 1e-100],
            count: 23,
        });
        check(&classes, 6000);
    }

    #[test]
    fn capped_shards_and_one_large_class_keep_the_original_addition_order() {
        let classes: Vec<_> = (0..520)
            .map(|i| Class {
                tids: (0..1024).map(|j| (i + j) % 1024).collect(),
                weights: (0..1024)
                    .map(|j| (1 + (i + j) % 7) as f64 / 4096.0)
                    .collect(),
                count: (1 + i % 13) as u64,
            })
            .collect();
        assert_eq!(
            shard_plan(&Packed::new(&classes, 1024).unwrap())
                .unwrap()
                .len(),
            128
        );
        check(&classes, 1024);
        check(&classes[..1], 1024);
    }

    #[test]
    fn empty_plan_and_nearest_boundary_ties_match_original() {
        for lengths in [
            vec![],
            vec![2048, 4096, 2048],
            vec![0, 8192, 0, 0],
            vec![1, 1, 1],
        ] {
            let classes: Vec<_> = lengths
                .into_iter()
                .map(|len| Class {
                    tids: vec![0; len],
                    weights: vec![1.0; len],
                    count: 1,
                })
                .collect();
            let packed = Packed::new(&classes, 1).unwrap();
            let shards = shard_plan(&packed).unwrap();
            assert_eq!(
                shards.iter().map(|s| (s.start, s.end)).collect::<Vec<_>>(),
                reference::boundaries(&classes)
            );
        }
    }
}
