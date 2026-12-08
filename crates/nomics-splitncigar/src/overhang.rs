//! Exact port of GATK 4.6.2.0 `OverhangFixingManager` with spatial bin indexing
//! that preserves identical splice windows, queue flushes, and clipping order.

use std::cmp::Ordering;
use std::collections::{BTreeSet, HashMap, HashSet};

use nomics_io::bam::{Header, Record};

use crate::cigar::{
    end_1, format_cigar_bytes, non_clipped_read_bases, set_string_tag, soft_clip_by_read_coordinates,
    soft_end_1, soft_start_1, start_1,
};
use crate::sa::repair_supplementary_tags;

const FLAG_PAIRED: u16 = 0x1;
const FLAG_UNMAPPED: u16 = 0x4;
const FLAG_REVERSE: u16 = 0x10;
const FLAG_FIRST_IN_PAIR: u16 = 0x40;
const FLAG_SECONDARY: u16 = 0x100;

const MAX_SPLICES_TO_KEEP: usize = 1000;
const BIN_SHIFT: i32 = 14; // 16 KiB genomic bins

/// Key matching `OverhangFixingManager.makeKey(name, firstOfPair, mateStart)`.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct MateKey {
    pub name: Vec<u8>,
    pub first_of_pair: bool,
    pub mate_start_1: i32,
}

/// Predicted mate info recorded in Pass 1 and applied in Pass 2.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PredictedMate {
    pub start_1: i32,
    pub cigar: Vec<u8>,
}

/// 1-based inclusive splice intron interval (exact `Splice` / `GenomeLoc` ordering).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Splice {
    pub contig_idx: i32,
    pub start: i32,
    pub end: i32,
}

impl Splice {
    #[inline]
    fn overlaps(&self, contig_idx: i32, start: i32, end: i32) -> bool {
        self.contig_idx == contig_idx && start <= self.end && self.start <= end
    }
}

/// Exact port of `OverhangFixingManager.SplitRead`.
pub struct SplitRead {
    old_cigar: Vec<u32>,
    old_start_1: i32,
    pub read: Record,
    /// 1-based inclusive `(soft_start, soft_end)` when `!is_unmapped && soft_start < soft_end`.
    pub unclipped_loc: Option<(i32, i32)>,
}

impl SplitRead {
    fn new(read: Record) -> Self {
        let old_cigar = read.cigar.clone();
        let old_start_1 = start_1(&read);
        let mut sr = Self {
            old_cigar,
            old_start_1,
            read,
            unclipped_loc: None,
        };
        sr.update_loc();
        sr
    }

    fn update_loc(&mut self) {
        if self.read.flag & FLAG_UNMAPPED == 0 && self.read.ref_id >= 0 {
            let ss = soft_start_1(&self.read);
            let se = soft_end_1(&self.read);
            if ss < se {
                self.unclipped_loc = Some((ss, se));
            }
        }
    }

    fn set_read(&mut self, read: Record) {
        self.read = read;
        self.update_loc();
    }

    fn has_been_overhang_clipped(&self) -> bool {
        self.old_cigar != self.read.cigar || self.old_start_1 != start_1(&self.read)
    }
}

/// Exact port of `ReadCoordinateComparator.compare` on two live `Record`s.
fn read_coordinate_cmp(a: &Record, b: &Record) -> Ordering {
    let ref_ord = match (a.ref_id, b.ref_id) {
        (-1, -1) => Ordering::Equal,
        (-1, _) => Ordering::Greater,
        (_, -1) => Ordering::Less,
        (x, y) => x.cmp(&y),
    };
    ref_ord
        .then_with(|| start_1(a).cmp(&start_1(b)))
        .then_with(|| ((a.flag & FLAG_REVERSE) != 0).cmp(&((b.flag & FLAG_REVERSE) != 0)))
        .then_with(|| a.read_name.cmp(&b.read_name))
        .then_with(|| a.flag.cmp(&b.flag))
        .then_with(|| a.mapq.cmp(&b.mapq))
        .then_with(|| {
            if (a.flag & FLAG_PAIRED) != 0 && (b.flag & FLAG_PAIRED) != 0 {
                a.next_ref_id
                    .cmp(&b.next_ref_id)
                    .then_with(|| (a.next_pos + 1).cmp(&(b.next_pos + 1)))
            } else {
                Ordering::Equal
            }
        })
        .then_with(|| a.tlen.cmp(&b.tlen))
}

#[inline]
fn heap_cmp(groups: &[Option<Vec<SplitRead>>], a: usize, b: usize) -> Ordering {
    let ra = &groups[a].as_ref().unwrap()[0].read;
    let rb = &groups[b].as_ref().unwrap()[0].read;
    read_coordinate_cmp(ra, rb)
}

/// Exact Java `java.util.PriorityQueue` `siftUp` / `siftDown` over group IDs.
fn heap_push(heap: &mut Vec<usize>, groups: &[Option<Vec<SplitRead>>], gid: usize) {
    let mut k = heap.len();
    heap.push(gid);
    while k > 0 {
        let parent = (k - 1) >> 1;
        let p_gid = heap[parent];
        if heap_cmp(groups, gid, p_gid) != Ordering::Less {
            break;
        }
        heap[k] = p_gid;
        k = parent;
    }
    heap[k] = gid;
}

fn heap_pop(heap: &mut Vec<usize>, groups: &[Option<Vec<SplitRead>>]) -> Option<usize> {
    if heap.is_empty() {
        return None;
    }
    let result = heap[0];
    let last = heap.pop().unwrap();
    let n = heap.len();
    if n > 0 {
        let half = n >> 1;
        let mut k = 0;
        while k < half {
            let mut child = (k << 1) + 1;
            let mut c_gid = heap[child];
            let right = child + 1;
            if right < n && heap_cmp(groups, c_gid, heap[right]) == Ordering::Greater {
                child = right;
                c_gid = heap[right];
            }
            if heap_cmp(groups, last, c_gid) != Ordering::Greater {
                break;
            }
            heap[k] = c_gid;
            k = child;
        }
        heap[k] = last;
    }
    Some(result)
}

pub struct OverhangConfig {
    pub max_records_in_memory: usize,
    pub max_mismatches_in_overhang: i32,
    pub max_bases_in_overhang: i32,
    pub do_not_fix_overhangs: bool,
    pub process_secondary_reads: bool,
}

/// Exact port of `OverhangFixingManager` scoped to one pass over a contig (or full BAM).
pub struct OverhangFixingManager<'a> {
    header: &'a Header,
    /// Reference bases for the active contig (0-based slice, upper-cased ACGTN).
    /// `None` for unmapped reads (`ref_id < 0`).
    ref_contig: Option<(i32, &'a [u8])>,
    cfg: &'a OverhangConfig,
    output_to_file: bool,

    /// Pass-1 output: overhang-clipped primary mate predictions.
    pub mate_changed_writes: HashMap<MateKey, PredictedMate>,
    /// Pass-2 input: shared read-only map of Pass-1 predictions across all contigs.
    mate_changed_reads: Option<&'a HashMap<MateKey, PredictedMate>>,

    /// Pass-2 output buffer of emitted records.
    pub emitted: Vec<Record>,

    /// PriorityQueue ordered by `ReadCoordinateComparator` on live `group[0].read`.
    queue: Vec<usize>,
    waiting_reads: usize,
    groups: Vec<Option<Vec<SplitRead>>>,
    free_slots: Vec<usize>,
    /// 16 KiB bins touched by each live group, retained until it leaves the queue.
    group_bins: HashMap<i32, HashSet<usize>>,
    bins_by_group: Vec<Vec<i32>>,

    /// Active splice window (max 1,000 splices, lowest 500 evicted on overflow).
    splices: BTreeSet<Splice>,
    splice_bins: HashMap<i32, Vec<Splice>>,

    /// Scratch buffers to avoid per-read heap allocations.
    cand_groups: Vec<usize>,
    cand_splices: Vec<Splice>,
}

impl<'a> OverhangFixingManager<'a> {
    pub fn new_pass1(
        header: &'a Header,
        ref_contig: Option<(i32, &'a [u8])>,
        cfg: &'a OverhangConfig,
    ) -> Self {
        Self {
            header,
            ref_contig,
            cfg,
            output_to_file: false,
            mate_changed_writes: HashMap::new(),
            mate_changed_reads: None,
            emitted: Vec::new(),
            queue: Vec::with_capacity(5000),
            waiting_reads: 0,
            groups: Vec::new(),
            free_slots: Vec::new(),
            group_bins: HashMap::new(),
            bins_by_group: Vec::new(),
            splices: BTreeSet::new(),
            splice_bins: HashMap::new(),
            cand_groups: Vec::new(),
            cand_splices: Vec::new(),
        }
    }

    pub fn new_pass2(
        header: &'a Header,
        ref_contig: Option<(i32, &'a [u8])>,
        cfg: &'a OverhangConfig,
        mate_changed_reads: &'a HashMap<MateKey, PredictedMate>,
        estimated_out: usize,
    ) -> Self {
        Self {
            header,
            ref_contig,
            cfg,
            output_to_file: true,
            mate_changed_writes: HashMap::new(),
            mate_changed_reads: Some(mate_changed_reads),
            emitted: Vec::with_capacity(estimated_out),
            queue: Vec::with_capacity(5000),
            waiting_reads: 0,
            groups: Vec::new(),
            free_slots: Vec::new(),
            group_bins: HashMap::new(),
            bins_by_group: Vec::new(),
            splices: BTreeSet::new(),
            splice_bins: HashMap::new(),
            cand_groups: Vec::new(),
            cand_splices: Vec::new(),
        }
    }

    /// Exact port of `OverhangFixingManager.setPredictedMateInformation`.
    pub fn set_predicted_mate_information(&self, read: &mut Record) -> bool {
        if !self.output_to_file {
            return false;
        }
        let Some(map) = self.mate_changed_reads else {
            return false;
        };
        if !read.seq.is_empty() && (read.flag & FLAG_PAIRED) != 0 {
            let key = MateKey {
                name: read.read_name.clone(),
                first_of_pair: (read.flag & FLAG_FIRST_IN_PAIR) != 0,
                mate_start_1: read.next_pos + 1,
            };
            if let Some(pred) = map.get(&key) {
                read.next_pos = pred.start_1 - 1;
                if read.tags.iter().any(|(t, _)| t == b"MC") {
                    set_string_tag(read, *b"MC", pred.cigar.clone());
                }
                return true;
            }
        }
        false
    }

    fn splice_ref(&self, splice: &Splice) -> Option<&'a [u8]> {
        let (cid, seq) = self.ref_contig?;
        if cid != splice.contig_idx || splice.start < 1 || splice.end < splice.start {
            return None;
        }
        let s = (splice.start - 1) as usize;
        let e = (splice.end as usize).min(seq.len());
        if s >= e {
            return None;
        }
        Some(&seq[s..e])
    }

    /// Exact port of `OverhangFixingManager.addSplicePosition`.
    pub fn add_splice_position(&mut self, contig_idx: i32, start: i32, end: i32) {
        if self.cfg.do_not_fix_overhangs || contig_idx < 0 || start < 1 || end < start {
            return;
        }
        let splice = Splice {
            contig_idx,
            start,
            end,
        };
        if self.splices.contains(&splice) {
            return;
        }
        let Some(ref_slice) = self.splice_ref(&splice) else {
            return;
        };

        // Clear old splices if switching contigs.
        if let Some(first) = self.splices.first()
            && first.contig_idx != contig_idx
        {
            self.splices.clear();
            self.splice_bins.clear();
        }

        // Gather candidate waiting groups touching bins [start..=end].
        self.cand_groups.clear();
        let b0 = start >> BIN_SHIFT;
        let b1 = end >> BIN_SHIFT;
        for b in b0..=b1 {
            if let Some(ids) = self.group_bins.get(&b) {
                self.cand_groups.extend(ids);
            }
        }
        if !self.cand_groups.is_empty() {
            self.cand_groups.sort_unstable();
            self.cand_groups.dedup();
            let mut newly_binned: Vec<(i32, usize)> = Vec::new();
            for &gid in &self.cand_groups {
                if let Some(Some(group)) = self.groups.get_mut(gid) {
                    for sr in group.iter_mut() {
                        let old_loc = sr.unclipped_loc;
                        fix_split(sr, &splice, ref_slice, self.cfg);
                        if sr.unclipped_loc != old_loc
                            && let Some((ns, ne)) = sr.unclipped_loc
                        {
                            for nb in (ns >> BIN_SHIFT)..=(ne >> BIN_SHIFT) {
                                newly_binned.push((nb, gid));
                            }
                        }
                    }
                }
            }
            for (nb, gid) in newly_binned {
                Self::index_group(&mut self.group_bins, &mut self.bins_by_group[gid], nb, gid);
            }
        }

        self.splices.insert(splice);
        for b in b0..=b1 {
            self.splice_bins.entry(b).or_default().push(splice);
        }

        if self.splices.len() > MAX_SPLICES_TO_KEEP {
            self.clean_splices();
        }
    }

    fn clean_splices(&mut self) {
        let target = self.splices.len() / 2;
        for _ in 0..target {
            self.splices.pop_first();
        }
        // Rebuild splice_bins cleanly from the remaining <= 500 splices.
        self.splice_bins.clear();
        for &sp in &self.splices {
            for b in (sp.start >> BIN_SHIFT)..=(sp.end >> BIN_SHIFT) {
                self.splice_bins.entry(b).or_default().push(sp);
            }
        }
    }

    /// Exact port of `OverhangFixingManager.addReadGroup`.
    pub fn add_read_group(&mut self, read_group: Vec<Record>) {
        debug_assert!(!read_group.is_empty());

        let too_many_reads = self.waiting_reads >= self.cfg.max_records_in_memory;
        let encountered_new_contig = if self.waiting_reads > 0 {
            if let Some(&top_gid) = self.queue.first() {
                let top_read = &self.groups[top_gid].as_ref().unwrap()[0].read;
                let first_new = &read_group[0];
                (top_read.flag & FLAG_UNMAPPED == 0)
                    && (first_new.flag & FLAG_UNMAPPED == 0)
                    && top_read.ref_id >= 0
                    && first_new.ref_id >= 0
                    && top_read.ref_id != first_new.ref_id
            } else {
                false
            }
        } else {
            false
        };

        if too_many_reads || encountered_new_contig {
            let target = if encountered_new_contig {
                0
            } else {
                self.cfg.max_records_in_memory / 2
            };
            self.write_reads(target);
        }

        let mut new_group: Vec<SplitRead> = read_group.into_iter().map(SplitRead::new).collect();

        // Apply every overlapping active splice in exact `TreeSet` order.
        if !self.splices.is_empty() && !self.cfg.do_not_fix_overhangs {
            for sr in &mut new_group {
                if let Some((s, e)) = sr.unclipped_loc {
                    let cid = sr.read.ref_id;
                    self.cand_splices.clear();
                    for b in (s >> BIN_SHIFT)..=(e >> BIN_SHIFT) {
                        if let Some(sps) = self.splice_bins.get(&b) {
                            for &sp in sps {
                                if sp.overlaps(cid, s, e) {
                                    self.cand_splices.push(sp);
                                }
                            }
                        }
                    }
                    if !self.cand_splices.is_empty() {
                        self.cand_splices.sort_unstable();
                        self.cand_splices.dedup();
                        for idx in 0..self.cand_splices.len() {
                            let sp = self.cand_splices[idx];
                            if let Some(ref_slice) = self.splice_ref(&sp) {
                                fix_split(sr, &sp, ref_slice, self.cfg);
                            }
                        }
                    }
                }
            }
        }

        let group_len = new_group.len();
        let gid = if let Some(slot) = self.free_slots.pop() {
            self.groups[slot] = Some(new_group);
            slot
        } else {
            let slot = self.groups.len();
            self.groups.push(Some(new_group));
            self.bins_by_group.push(Vec::new());
            slot
        };

        if !self.cfg.do_not_fix_overhangs
            && let Some(group) = &self.groups[gid]
        {
            for sr in group {
                if let Some((s, e)) = sr.unclipped_loc {
                    for b in (s >> BIN_SHIFT)..=(e >> BIN_SHIFT) {
                        Self::index_group(&mut self.group_bins, &mut self.bins_by_group[gid], b, gid);
                    }
                }
            }
        }

        heap_push(&mut self.queue, &self.groups, gid);
        self.waiting_reads += group_len;
    }

    pub fn flush(&mut self) {
        self.write_reads(0);
    }

    fn index_group(
        group_bins: &mut HashMap<i32, HashSet<usize>>,
        bins: &mut Vec<i32>,
        bin: i32,
        gid: usize,
    ) {
        if group_bins.entry(bin).or_default().insert(gid) {
            bins.push(bin);
        }
    }

    fn write_reads(&mut self, target_queue_size: usize) {
        while self.waiting_reads > target_queue_size {
            let Some(gid) = heap_pop(&mut self.queue, &self.groups) else {
                break;
            };
            let Some(group) = self.groups[gid].take() else {
                continue;
            };
            for bin in self.bins_by_group[gid].drain(..) {
                if let std::collections::hash_map::Entry::Occupied(mut entry) =
                    self.group_bins.entry(bin)
                {
                    entry.get_mut().remove(&gid);
                    if entry.get().is_empty() {
                        entry.remove();
                    }
                }
            }
            self.free_slots.push(gid);
            self.waiting_reads -= group.len();

            if self.output_to_file {
                let mut records: Vec<Record> = group.into_iter().map(|sr| sr.read).collect();
                repair_supplementary_tags(&mut records, self.header);
                self.emitted.extend(records);
            } else {
                let first = &group[0];
                if (first.read.flag & FLAG_SECONDARY) == 0
                    && first.has_been_overhang_clipped()
                    && (first.read.flag & FLAG_UNMAPPED) == 0
                {
                    let key = MateKey {
                        name: first.read.read_name.clone(),
                        first_of_pair: (first.read.flag & FLAG_FIRST_IN_PAIR) == 0,
                        mate_start_1: first.old_start_1,
                    };
                    let val = PredictedMate {
                        start_1: start_1(&first.read),
                        cigar: format_cigar_bytes(&first.read.cigar),
                    };
                    self.mate_changed_writes.insert(key, val);
                }
            }
        }

    }
}

/// Exact port of `OverhangFixingManager.isLeftOverhang`.
#[inline]
fn is_left_overhang(read_start: i32, read_end: i32, splice: &Splice) -> bool {
    read_start <= splice.end && read_start > splice.start && read_end > splice.end
}

/// Exact port of `OverhangFixingManager.isRightOverhang`.
#[inline]
fn is_right_overhang(read_start: i32, read_end: i32, splice: &Splice) -> bool {
    read_end >= splice.start && read_end < splice.end && read_start < splice.start
}

/// Exact port of `OverhangFixingManager.overhangingBasesMismatch`.
fn overhanging_bases_mismatch(
    read_bases: &[u8],
    read_start_index: i32,
    read_bases_length: i32,
    ref_bases: &[u8],
    ref_start_index: i32,
    span_to_test: i32,
    cfg: &OverhangConfig,
) -> bool {
    if span_to_test < 1
        || span_to_test > cfg.max_bases_in_overhang
        || span_to_test > read_bases_length / 2
    {
        return false;
    }
    if read_start_index < 0 || ref_start_index < 0 {
        return false;
    }
    let rs = read_start_index as usize;
    let fs = ref_start_index as usize;
    let span = span_to_test as usize;
    if rs + span > read_bases.len() || fs + span > ref_bases.len() {
        return false;
    }

    let mut mismatches = 0i32;
    for i in 0..span {
        if read_bases[rs + i] != ref_bases[fs + i] {
            mismatches += 1;
            if mismatches > cfg.max_mismatches_in_overhang {
                return true;
            }
        }
    }
    mismatches >= (span_to_test + 1) / 2
}

/// Exact port of `OverhangFixingManager.fixSplit`.
fn fix_split(sr: &mut SplitRead, splice: &Splice, ref_slice: &[u8], cfg: &OverhangConfig) {
    let Some((read_start, read_end)) = sr.unclipped_loc else {
        return;
    };
    if !splice.overlaps(sr.read.ref_id, read_start, read_end) {
        return;
    }
    if !cfg.process_secondary_reads && (sr.read.flag & FLAG_SECONDARY) != 0 {
        return;
    }

    let read_bases_len = non_clipped_read_bases(&sr.read.cigar);
    if is_left_overhang(read_start, read_end, splice) {
        let r_start = start_1(&sr.read);
        let overhang = splice.end - r_start + 1;
        if overhanging_bases_mismatch(
            &sr.read.seq,
            r_start - read_start,
            read_bases_len,
            ref_slice,
            ref_slice.len() as i32 - overhang,
            overhang,
            cfg,
        ) {
            let clipped = soft_clip_by_read_coordinates(&sr.read, 0, splice.end - read_start);
            sr.set_read(clipped);
        }
    } else if is_right_overhang(read_start, read_end, splice) {
        let overhang = read_end - splice.start + 1;
        let r_len = sr.read.seq.len() as i32;
        let span = end_1(&sr.read) - splice.start + 1;
        if overhanging_bases_mismatch(
            &sr.read.seq,
            r_len - overhang,
            read_bases_len,
            ref_slice,
            0,
            span,
            cfg,
        ) {
            let clipped = soft_clip_by_read_coordinates(&sr.read, r_len - overhang, r_len - 1);
            sr.set_read(clipped);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cigar::{format_cigar_bytes, parse_cigar_str};
    use nomics_io::bam::Reference;

    fn test_header() -> Header {
        Header {
            text: Vec::new(),
            refs: vec![Reference {
                name: b"chr1".to_vec(),
                len: 1000,
            }],
        }
    }

    #[test]
    fn deep_locus_indexes_only_live_groups_after_queue_evictions() {
        let header = test_header();
        let reference = vec![b'A'; 1000];
        let cfg = OverhangConfig {
            max_records_in_memory: 32,
            max_mismatches_in_overhang: 1,
            max_bases_in_overhang: 40,
            do_not_fix_overhangs: false,
            process_secondary_reads: false,
        };
        let record = Record {
            ref_id: 0,
            pos: 196,
            mapq: 60,
            flag: 0,
            cigar: parse_cigar_str(b"20M").unwrap(),
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"deep".to_vec(),
            seq: b"CCCCAAAAAAAAAAAAAAAA".to_vec(),
            qual: vec![30; 20],
            tags: Vec::new(),
        };
        let mut manager = OverhangFixingManager::new_pass1(&header, Some((0, &reference)), &cfg);
        for i in 0..4096 {
            let mut read = record.clone();
            read.read_name = format!("deep{i:04}").into_bytes();
            manager.add_read_group(vec![read]);
        }
        let live = manager.waiting_reads;
        assert!(live <= cfg.max_records_in_memory);
        assert_eq!(manager.group_bins[&0].len(), live);
        manager.add_splice_position(0, 101, 200);
        manager.flush();
        assert_eq!(manager.mate_changed_writes.len(), live);
        assert!(manager.group_bins.is_empty());
    }

    #[test]
    fn left_and_right_overhang_mismatch_soft_clips_intron_tail() {
        let header = test_header();
        let ref_seq = vec![b'A'; 1000];
        let cfg = OverhangConfig {
            max_records_in_memory: 150_000,
            max_mismatches_in_overhang: 1,
            max_bases_in_overhang: 40,
            do_not_fix_overhangs: false,
            process_secondary_reads: false,
        };
        let empty = HashMap::new();
        let mut mgr = OverhangFixingManager::new_pass2(&header, Some((0, &ref_seq)), &cfg, &empty, 4);

        // Intron 101..=200 (1-based inclusive).
        mgr.add_splice_position(0, 101, 200);

        // Read overhanging 4 bases into the right side of intron (97..=100 exon, 101..=104 intron),
        // with 2 mismatches in the 4-base overhang (C, C, A, A vs A, A, A, A).
        let mut seq = vec![b'A'; 20];
        seq[16] = b'C';
        seq[17] = b'C';
        let rec = Record {
            ref_id: 0,
            pos: 85 - 1, // 1-based 85..=104
            mapq: 60,
            flag: 0,
            cigar: parse_cigar_str(b"20M").unwrap(),
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"right_oh".to_vec(),
            seq,
            qual: vec![30; 20],
            tags: Vec::new(),
        };
        mgr.add_read_group(vec![rec]);
        mgr.flush();
        assert_eq!(mgr.emitted.len(), 1);
        assert_eq!(format_cigar_bytes(&mgr.emitted[0].cigar), b"16M4S");
        assert_eq!(start_1(&mgr.emitted[0]), 85);
    }
}
