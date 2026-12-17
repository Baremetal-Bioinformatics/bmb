//! Coordinate sort and duplicate marking, equivalent to GATK 4.6.2.0
//! `MarkDuplicates` (Picard 3.4.0) as run by sarek. Section numbers (§) refer
//! to `docs/spec/markdup.md`.
//!
//! Gate: `preprocessing/markduplicates/*.md.bam` records and flags.

mod header;
mod metrics;
mod optical;

use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap, HashSet};
use std::hash::{Hash, Hasher};
use std::io;
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};

use std::io::Write;

use bmb_io::bam::{self, BinRule, Header, IntType, Record, RecordSet, RecordView, Value};
use bmb_io::bamstream::{BamStream, RecordCursor};
use rayon::prelude::*;

pub use metrics::DuplicationMetrics;

fn invalid(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

/// Compatibility profile controlling tool-version differences between
/// GATK 4.6.2.0 (Picard 3.4.0) and Picard 3.5.0 (`nf-core/rnaseq 3.27.0`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum MarkdupCompat {
    /// GATK 4.6.2.0 / Picard 3.4.0 (default): `PhysicalLocationShort` 16-bit coordinate
    /// wrapping, and strict `RG` tag requirement on paired reads.
    #[default]
    Gatk4620,
    /// Picard 3.5.0 / htsjdk 5.0.0: `PhysicalLocationInt` 32-bit coordinates without
    /// 16-bit wrapping (`broadinstitute/picard#2034`). Primary mapped reads
    /// with a mapped mate must resolve to an `@RG` in the input header.
    Picard350,
}

impl MarkdupCompat {
    /// Reference `@PG VN:` string for this profile.
    pub fn default_pg_version(self) -> &'static str {
        match self {
            Self::Gatk4620 => "Version:4.6.2.0",
            Self::Picard350 => "Version:3.5.0",
        }
    }
}

pub struct Options {
    pub inputs: Vec<PathBuf>,
    pub output: PathBuf,
    pub metrics: PathBuf,
    /// `@PG VN` and `CL` of the MarkDuplicates line; header metadata only.
    pub pg_version: String,
    pub pg_command_line: String,
    /// Worker threads for re-encoding and BGZF compression.
    pub threads: usize,
}

// ---------------------------------------------------------------------------
// Input: k-way merge (§1.5)

struct Head {
    rec: Vec<u8>,
    input: usize,
    local: usize,
    original_flag: u16,
}

impl PartialEq for Head {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Head {}
impl PartialOrd for Head {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Head {
    // BinaryHeap is a max-heap: reverse so the smallest record pops first.
    // Full ties need the same read name in two inputs; fastp chunking rules
    // that out, so the input index is only a deterministic last resort.
    fn cmp(&self, other: &Self) -> Ordering {
        coordinate_cmp_with_flags(
            &other.rec,
            other.original_flag,
            &self.rec,
            self.original_flag,
        )
        .then(other.input.cmp(&self.input))
    }
}

fn coordinate_cmp_with_flags(a: &[u8], a_flag: u16, b: &[u8], b_flag: u16) -> Ordering {
    let (va, vb) = (RecordView::new(a).unwrap(), RecordView::new(b).unwrap());
    let ref_order = match (va.ref_id(), vb.ref_id()) {
        (-1, -1) => Ordering::Equal,
        (-1, _) => Ordering::Greater,
        (_, -1) => Ordering::Less,
        (x, y) => x.cmp(&y),
    };
    ref_order
        .then((va.pos() + 1).cmp(&(vb.pos() + 1)))
        .then_with(|| (a_flag & 0x10 != 0).cmp(&(b_flag & 0x10 != 0)))
        .then_with(|| va.read_name().cmp(vb.read_name()))
        .then_with(|| a_flag.cmp(&b_flag))
        .then_with(|| a[9].cmp(&b[9]))
        .then_with(|| {
            i32::from_le_bytes(a[20..24].try_into().unwrap())
                .cmp(&i32::from_le_bytes(b[20..24].try_into().unwrap()))
        })
        .then_with(|| {
            i32::from_le_bytes(a[24..28].try_into().unwrap())
                .cmp(&i32::from_le_bytes(b[24..28].try_into().unwrap()))
        })
        .then_with(|| {
            i32::from_le_bytes(a[28..32].try_into().unwrap())
                .cmp(&i32::from_le_bytes(b[28..32].try_into().unwrap()))
        })
}

/// All records of the merged stream, resident in one arena.
struct Merged {
    arena: Vec<u8>,
    offsets: Vec<usize>,
    global_indices: Vec<Vec<usize>>,
}

impl Merged {
    fn len(&self) -> usize {
        self.offsets.len() - 1
    }
    fn get(&self, i: usize) -> &[u8] {
        &self.arena[self.offsets[i]..self.offsets[i + 1]]
    }

    fn get_mut(&mut self, i: usize) -> &mut [u8] {
        &mut self.arena[self.offsets[i]..self.offsets[i + 1]]
    }
}

fn merge_sets(sets: Vec<RecordSet>) -> io::Result<Merged> {
    let flags: Vec<Vec<u16>> = sets
        .iter()
        .map(|set| {
            (0..set.len())
                .map(|i| RecordView::new(set.record(i)).map(|v| v.flag()))
                .collect()
        })
        .collect::<io::Result<_>>()?;
    merge_sets_with_flags(sets, flags)
}

fn merge_sets_with_flags(sets: Vec<RecordSet>, flags: Vec<Vec<u16>>) -> io::Result<Merged> {
    if sets.len() != flags.len()
        || sets
            .iter()
            .zip(&flags)
            .any(|(set, flags)| set.len() != flags.len())
    {
        return Err(invalid("record flags do not match input sets".into()));
    }
    let mut heap = BinaryHeap::new();
    let mut next = vec![0usize; sets.len()];
    for (i, set) in sets.iter().enumerate() {
        if !set.is_empty() {
            let rec = set.record(0).to_vec();
            RecordView::new(&rec)?;
            heap.push(Head {
                rec,
                input: i,
                local: 0,
                original_flag: flags[i][0],
            });
            next[i] = 1;
        }
    }
    let mut m = Merged {
        arena: Vec::new(),
        offsets: vec![0],
        global_indices: sets.iter().map(|set| vec![0; set.len()]).collect(),
    };
    while let Some(Head {
        rec, input, local, ..
    }) = heap.pop()
    {
        m.global_indices[input][local] = m.len();
        m.arena.extend_from_slice(&rec);
        m.offsets.push(m.arena.len());
        if next[input] < sets[input].len() {
            let local = next[input];
            let rec = sets[input].record(local).to_vec();
            RecordView::new(&rec)?;
            next[input] += 1;
            heap.push(Head {
                rec,
                input,
                local,
                original_flag: flags[input][local],
            });
        }
    }
    Ok(m)
}

// ---------------------------------------------------------------------------
// Pass 1: read ends (§2)

const F: u8 = 0;
const R: u8 = 1;
const FF: u8 = 2;
const FR: u8 = 3;
const RR: u8 = 4;
const RF: u8 = 5;

fn orientation_byte(r1_neg: bool, r2_neg: bool) -> u8 {
    match (r1_neg, r2_neg) {
        (false, false) => FF,
        (false, true) => FR,
        (true, true) => RR,
        (true, false) => RF,
    }
}

/// What fragments that duplicate each other share: library, contig, position, orientation.
type Place = (i16, i32, i32, u8);

type FxBuildHasher = std::hash::BuildHasherDefault<FxHasher>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct ReadEnds {
    library: i16,
    r1_ref: i32,
    r1_coord: i32,
    orientation: u8,
    r2_ref: i32,
    r2_coord: i32,
    r1_index: i64,
    r2_index: i64,
    score: i16,
    /// Tile, x, y from the read name and the read group's header index
    /// (Picard `PhysicalLocation`), for optical duplicates.
    loc: optical::Location,
    first_of_pair: bool,
    /// `orientationForOpticalDuplicates` of a pair (unset: 255).
    orientation_opt: u8,
}

impl ReadEnds {
    fn is_paired(&self) -> bool {
        self.r2_ref != -1
    }

    /// `ReadEndsMDComparator` (§3.1). Tile, x and y are -1 unless the read
    /// name parses (Illumina names); they then decide score ties.
    fn cmp(&self, o: &ReadEnds) -> Ordering {
        self.library
            .cmp(&o.library)
            .then(self.r1_ref.cmp(&o.r1_ref))
            .then(self.r1_coord.cmp(&o.r1_coord))
            .then(self.orientation.cmp(&o.orientation))
            .then(self.r2_ref.cmp(&o.r2_ref))
            .then(self.r2_coord.cmp(&o.r2_coord))
            .then(self.loc.tile.cmp(&o.loc.tile))
            .then(self.loc.x.cmp(&o.loc.x))
            .then(self.loc.y.cmp(&o.loc.y))
            .then(self.r1_index.cmp(&o.r1_index))
            .then(self.r2_index.cmp(&o.r2_index))
    }

    fn same_pair_key(&self, o: &ReadEnds) -> bool {
        self.same_fragment_key(o) && self.r2_ref == o.r2_ref && self.r2_coord == o.r2_coord
    }

    fn same_fragment_key(&self, o: &ReadEnds) -> bool {
        self.place() == o.place()
    }

    fn place(&self) -> Place {
        (self.library, self.r1_ref, self.r1_coord, self.orientation)
    }
}

/// POS (1-based) minus leading soft/hard clips (`SAMUtils.getUnclippedStart`).
fn unclipped_start(pos1: i32, cigar: &[u32]) -> i32 {
    let clipped: u32 = cigar
        .iter()
        .take_while(|&&c| matches!(c & 0xf, 4 | 5))
        .map(|c| c >> 4)
        .sum();
    pos1 - clipped as i32
}

/// Alignment end (1-based inclusive) plus trailing soft/hard clips.
fn unclipped_end(pos1: i32, cigar: &[u32]) -> i32 {
    let ref_len: u32 = cigar
        .iter()
        .filter(|&&c| matches!(c & 0xf, 0 | 2 | 3 | 7 | 8))
        .map(|c| c >> 4)
        .sum();
    let clipped: u32 = cigar
        .iter()
        .rev()
        .take_while(|&&c| matches!(c & 0xf, 4 | 5))
        .map(|c| c >> 4)
        .sum();
    pos1 + ref_len as i32 - 1 + clipped as i32
}

/// The sum of the base qualities of 15 and above, each read as a signed byte.
fn quality_sum(quals: &[u8]) -> i64 {
    quals
        .iter()
        .map(|&q| q as i8 as i64)
        .filter(|&q| q >= 15)
        .sum()
}

/// Check [`quality_sum`] as compiled in this binary against a loop the
/// compiler cannot vectorize, on 300 generated arrays. rustc 1.98.1 (LLVM
/// 22.1.8) miscompiled it for 256-bit SVE (`-C target-cpu=neoverse-v1`,
/// which `target-cpu=native` selects on Graviton3): arrays of 32 or more
/// qualities got a wrong sum, so MarkDuplicates kept a different read of a
/// tied set. `bmb verify` caught it on EC2 on 2026-11-11; rustc 1.99.1
/// compiles it correctly. Returns the first array length that disagrees.
pub fn quality_sum_selfcheck() -> Result<usize, usize> {
    let mut x = 0x9E37_79B9_7F4A_7C15u64;
    let mut cases = 0;
    for len in 0..300usize {
        let quals: Vec<u8> = (0..len)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                (x % 96) as u8
            })
            .collect();
        let mut plain = 0i64;
        for &q in &quals {
            let q = std::hint::black_box(q) as i8 as i64;
            if q >= 15 {
                plain += q;
            }
        }
        if quality_sum(std::hint::black_box(&quals)) != plain {
            return Err(len);
        }
        cases += 1;
    }
    Ok(cases)
}

/// SUM_OF_BASE_QUALITIES (§2.3).
fn duplicate_score(v: &RecordView, flag: u16) -> io::Result<i16> {
    let quals = v
        .quals()
        .ok_or_else(|| invalid("record truncated in qualities".into()))?;
    let sum: i64 = if quals.first() == Some(&0xff) {
        0 // missing qualities decode to an empty array
    } else {
        quality_sum(quals)
    };
    let mut score = sum.min(16383) as i16;
    if flag & 0x200 != 0 {
        score = score.wrapping_add(-16384);
    }
    Ok(score)
}

/// Read ends to select duplicates among, in lists of any length and order.
#[derive(Default)]
struct Ends {
    pairs: Vec<Vec<ReadEnds>>,
    /// Fragments without a mapped mate.
    alone: Vec<Vec<ReadEnds>>,
    /// Where the other fragments are. They only matter beside one of `alone`.
    mated: Vec<Vec<Place>>,
}

impl Ends {
    fn new(pairs: Vec<ReadEnds>, frags: Vec<ReadEnds>) -> Self {
        let mated = frags.iter().filter(|e| e.is_paired()).map(ReadEnds::place).collect();
        let alone = frags.into_iter().filter(|e| !e.is_paired()).collect();
        Self { pairs: vec![pairs], alone: vec![alone], mated: vec![mated] }
    }
}

trait Records: Sync {
    fn len(&self) -> usize;
    fn get(&self, i: usize) -> &[u8];
}

impl Records for Merged {
    fn len(&self) -> usize {
        self.len()
    }

    fn get(&self, i: usize) -> &[u8] {
        self.get(i)
    }
}

impl Records for RecordSet {
    fn len(&self) -> usize {
        self.len()
    }

    fn get(&self, i: usize) -> &[u8] {
        self.record(i)
    }
}

/// Library id per read group: ids start at 1 in order of first library (§2.4).
/// Per read-group ID: library id (ids start at 1 in order of first library,
/// §2.4) and the group's index among the header's @RG lines (Picard counts
/// `header.getReadGroups()` up to the record's RG for optical duplicates).
struct ReadGroups {
    library: HashMap<Vec<u8>, i16>,
    index: HashMap<Vec<u8>, i16>,
    count: i16,
    unknown_library_id: i16,
}

fn read_group_libraries(header: &Header) -> ReadGroups {
    let text = String::from_utf8_lossy(&header.text);
    let mut libraries: Vec<String> = Vec::new();
    let mut rg_library = HashMap::new();
    let mut rg_index = HashMap::new();
    let mut count: i16 = 0;
    for line in text.lines().filter(|l| l.starts_with("@RG")) {
        let field = |k: &str| {
            line.split('\t')
                .find_map(|f| f.strip_prefix(k))
                .map(str::to_owned)
        };
        let (Some(id), lb) = (
            field("ID:"),
            field("LB:").unwrap_or_else(|| "Unknown Library".into()),
        ) else {
            continue;
        };
        let lib_id = match libraries.iter().position(|l| *l == lb) {
            Some(p) => p as i16 + 1,
            None => {
                libraries.push(lb);
                libraries.len() as i16
            }
        };
        rg_index.entry(id.clone().into_bytes()).or_insert(count);
        count += 1;
        rg_library.insert(id.into_bytes(), lib_id);
    }
    let unknown_library_id = match libraries.iter().position(|l| l == "Unknown Library") {
        Some(p) => p as i16 + 1,
        None => libraries.len() as i16 + 1,
    };
    ReadGroups {
        library: rg_library,
        index: rg_index,
        count,
        unknown_library_id,
    }
}

/// The fragment end of a primary mapped record (§2.2 step 1).
fn fragment_end(
    v: &RecordView,
    index: usize,
    rgs: &ReadGroups,
    compat: MarkdupCompat,
) -> io::Result<ReadEnds> {
    let flag = v.flag();
    let neg = flag & 0x10 != 0;
    let pos1 = v.pos() + 1;
    let cigar: Vec<u32> = v.cigar().collect();
    let paired_mate_mapped = flag & 0x1 != 0 && flag & 0x8 == 0;
    let rg = v.string_tag(b"RG");
    if compat == MarkdupCompat::Picard350 && paired_mate_mapped {
        // Picard dereferences SAMRecord.getReadGroup() to build the mate key.
        let rg = rg.ok_or_else(|| invalid(format!("record {index} has no RG tag")))?;
        if !rgs.index.contains_key(rg) {
            return Err(invalid(format!(
                "record {index} RG tag {:?} is absent from the header",
                String::from_utf8_lossy(rg)
            )));
        }
    }
    let missing_lib = match compat {
        MarkdupCompat::Gatk4620 => 1,
        MarkdupCompat::Picard350 => rgs.unknown_library_id,
    };
    Ok(ReadEnds {
        library: rg
            .and_then(|g| rgs.library.get(g).copied())
            .unwrap_or(missing_lib),
        r1_ref: v.ref_id(),
        r1_coord: if neg {
            unclipped_end(pos1, &cigar)
        } else {
            unclipped_start(pos1, &cigar)
        },
        orientation: if neg { R } else { F },
        r2_ref: if paired_mate_mapped {
            v.mate_ref_id()
        } else {
            -1
        },
        r2_coord: -1,
        r1_index: index as i64,
        r2_index: -1,
        score: duplicate_score(v, flag)?,
        loc: match optical::parse_read_name(v.read_name()) {
            Some((tile, x, y)) => {
                // No RG tag: 0; an RG absent from the header: past the last.
                let rg_idx = rg
                    .map_or(0, |g| rgs.index.get(g).copied().unwrap_or(rgs.count));
                match compat {
                    MarkdupCompat::Gatk4620 => optical::Location::read_end(rg_idx, tile, x, y),
                    MarkdupCompat::Picard350 => optical::Location::read_end_int(rg_idx, tile, x, y),
                }
            }
            None => optical::Location::NONE,
        },
        first_of_pair: flag & 0x40 != 0,
        orientation_opt: 255,
    })
}

fn build_fragments(
    records: &impl Records,
    header: &Header,
    threads: usize,
    compat: MarkdupCompat,
) -> io::Result<Vec<ReadEnds>> {
    let rgs = read_group_libraries(header);
    // Pass 1 stops at the first unplaced unmapped record. Coordinate order puts
    // every refID -1 record last, so find that boundary by binary search.
    let ref_of = |i: usize| RecordView::new(records.get(i)).map(|v| v.ref_id());
    let (mut lo, mut hi) = (0usize, records.len());
    while lo < hi {
        let mid = (lo + hi) / 2;
        if ref_of(mid)? == -1 {
            hi = mid
        } else {
            lo = mid + 1
        }
    }
    let stop = lo;

    // Fragment ends for every primary mapped record, computed in parallel and
    // concatenated in index order.
    let threads = threads.max(1);
    let per = stop.div_ceil(threads).max(1);
    let parts: Vec<io::Result<Vec<ReadEnds>>> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..stop)
            .step_by(per)
            .map(|start| {
                let rgs = &rgs;
                scope.spawn(move || -> io::Result<Vec<ReadEnds>> {
                    let mut out = Vec::new();
                    for index in start..(start + per).min(stop) {
                        let v = RecordView::new(records.get(index))?;
                        if v.flag() & 0x904 == 0 {
                            out.push(fragment_end(&v, index, rgs, compat)?);
                        }
                    }
                    Ok(out)
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("pass-1 thread panicked"))
            .collect()
    });
    let mut frags = Vec::new();
    for p in parts {
        frags.extend(p?);
    }
    Ok(frags)
}

fn pair_fragments(
    records: &impl Records,
    frags: &[ReadEnds],
) -> io::Result<Vec<ReadEnds>> {
    let mut pairs = Vec::new();
    let mut pending: HashMap<(&[u8], &[u8]), ReadEnds> = HashMap::new();
    for frag in frags {
        if frag.r2_ref == -1 {
            continue;
        }
        let index = frag.r1_index as usize;
        let v = RecordView::new(records.get(index))?;
        let rg = v
            .string_tag(b"RG")
            .ok_or_else(|| invalid(format!("record {index} has no RG tag")))?;
        let key = (rg, v.read_name());
        let Some(pair) = pending.remove(&key) else {
            pending.insert(key, *frag);
            continue;
        };
        pairs.push(join_mates(pair, frag));
    }
    Ok(pairs)
}

/// The pair end of a fragment end whose mate (`frag`) arrives later in
/// coordinate order (`buildSortedReadEndLists`).
fn join_mates(mut pair: ReadEnds, frag: &ReadEnds) -> ReadEnds {
    {
        let (a_neg, neg) = (pair.orientation == R, frag.orientation == R);
        // orientationForOpticalDuplicates goes by first then second of pair.
        pair.orientation_opt = if frag.first_of_pair {
            orientation_byte(neg, a_neg)
        } else {
            orientation_byte(a_neg, neg)
        };
        // orientationForOpticalDuplicates is unused: no read has a location.
        let (b_ref, b_coord) = (frag.r1_ref, frag.r1_coord);
        if b_ref > pair.r1_ref || (b_ref == pair.r1_ref && b_coord >= pair.r1_coord) {
            pair.r2_ref = b_ref;
            pair.r2_coord = b_coord;
            pair.r2_index = frag.r1_index;
            pair.orientation = orientation_byte(a_neg, neg);
            if pair.r2_ref == pair.r1_ref
                && pair.r2_coord == pair.r1_coord
                && pair.orientation == RF
            {
                pair.orientation = FR;
            }
        } else {
            pair.r2_ref = pair.r1_ref;
            pair.r2_coord = pair.r1_coord;
            pair.r2_index = pair.r1_index;
            pair.r1_ref = b_ref;
            pair.r1_coord = b_coord;
            pair.r1_index = frag.r1_index;
            pair.orientation = orientation_byte(neg, a_neg);
        }
        pair.score = pair.score.wrapping_add(frag.score);
    }
    pair
}

fn build_read_ends(
    records: &impl Records,
    header: &Header,
    threads: usize,
    compat: MarkdupCompat,
) -> io::Result<Ends> {
    let frags = build_fragments(records, header, threads, compat)?;
    let pairs = pair_fragments(records, &frags)?;
    Ok(Ends::new(pairs, frags))
}

// ---------------------------------------------------------------------------
// Duplicate selection (§4)

/// `markDuplicatePairs`/fragment best: first entry with score > max so far.
fn best_of(chunk: &[ReadEnds]) -> usize {
    let mut best: Option<usize> = None;
    let mut max = 0i16;
    for (i, e) in chunk.iter().enumerate() {
        // fault-tiebreak: `>=` keeps the last of tied scores (verify's
        // negative gate); Picard keeps the first.
        let better = if cfg!(feature = "fault-tiebreak") {
            e.score >= max
        } else {
            e.score > max
        };
        if best.is_none() || better {
            max = e.score;
            best = Some(i);
        }
    }
    best.unwrap()
}

struct Selection {
    duplicate: Vec<bool>,
    hist: metrics::SetHistograms,
    /// Optical duplicate pairs (single library).
    optical: u64,
}

/// Parts that read ends are split into, to sort and search each on its own.
const END_PARTS: usize = 256;

fn part_of(place: Place) -> usize {
    let mut hash = FxHasher::default();
    place.hash(&mut hash);
    (hash.finish() >> 32) as usize % END_PARTS
}

/// Split read ends so that those in the same place share a part, with each part
/// in the order of `ReadEnds::cmp`. That order is total (it ends in record indices), so
/// how the ends arrive does not matter.
fn sorted_parts(ends: Vec<Vec<ReadEnds>>) -> Vec<Vec<ReadEnds>> {
    let split: Vec<Vec<Vec<ReadEnds>>> = ends
        .par_iter()
        .flat_map(|ends| ends.par_chunks(1 << 18))
        .map(|chunk| {
            let mut parts = vec![Vec::new(); END_PARTS];
            for end in chunk {
                parts[part_of(end.place())].push(*end);
            }
            parts
        })
        .collect();
    drop(ends);
    let part = |i: usize| {
        let pieces: Vec<&[ReadEnds]> = split.iter().map(|parts| parts[i].as_slice()).collect();
        let mut part = pieces.concat();
        part.par_sort_unstable_by(ReadEnds::cmp);
        part
    };
    (0..END_PARTS).into_par_iter().map(part).collect()
}

/// Count the duplicate sets of pairs in one sorted part, and report each duplicate's records.
fn select_pairs(
    pairs: &[ReadEnds],
    duplicate: impl Fn(i64),
) -> (metrics::SetHistograms, u64) {
    let (mut hist, mut optical) = (metrics::SetHistograms::default(), 0);
    for chunk in pairs.chunk_by(|a, b| a.same_pair_key(b)) {
        if chunk.len() == 1 {
            // addSingletonToCount
            *hist.all.entry(1).or_default() += 1;
            *hist.non_optical.entry(1).or_default() += 1;
            continue;
        }
        let best = best_of(chunk);
        // trackOpticalDuplicates, then trackDuplicateCounts.
        let locs: Vec<optical::Location> = chunk.iter().map(|e| e.loc).collect();
        let orients: Vec<u8> = chunk.iter().map(|e| e.orientation_opt).collect();
        let n_opt = optical::track_optical_duplicates(&locs, &orients, best)
            .unwrap_or_else(|| panic!("Picard: unexpected orientation in an FR/RF duplicate set"))
            as u64;
        let len = chunk.len() as u64;
        optical += n_opt;
        *hist.all.entry(len).or_default() += 1;
        if len - n_opt > 0 {
            *hist.non_optical.entry(len - n_opt).or_default() += 1;
        }
        if n_opt > 0 {
            *hist.optical.entry(n_opt + 1).or_default() += 1;
        }
        for (_, e) in chunk.iter().enumerate().filter(|(i, _)| *i != best) {
            duplicate(e.r1_index);
            duplicate(e.r2_index);
        }
    }
    (hist, optical)
}

/// Report the duplicates among the mateless fragments of one sorted part.
fn select_fragments(
    alone: &[ReadEnds],
    beside_mated: &HashSet<Place, FxBuildHasher>,
    duplicate: impl Fn(i64),
) {
    for chunk in alone.chunk_by(|a, b| a.same_fragment_key(b)) {
        // They all lose to a pair's end, and otherwise to the best of them.
        let best = (!beside_mated.contains(&chunk[0].place())).then(|| best_of(chunk));
        for (_, e) in chunk.iter().enumerate().filter(|(i, _)| Some(*i) != best) {
            duplicate(e.r1_index);
        }
    }
}

fn select_duplicates(ends: Ends, n_records: usize) -> Selection {
    let Ends { pairs, alone, mated } = ends;
    let duplicate: Vec<AtomicBool> =
        (0..n_records).into_par_iter().map(|_| AtomicBool::new(false)).collect();
    let mark = |index: i64| duplicate[index as usize].store(true, Relaxed);

    let alone = sorted_parts(alone);
    // Single-end data has nothing to look for.
    let any_mated = mated.iter().any(|places| !places.is_empty());
    let parts: Vec<HashSet<Place, FxBuildHasher>> = alone
        .par_iter()
        .map(|alone| alone.iter().filter(|_| any_mated).map(ReadEnds::place).collect())
        .collect();
    let beside_mated: HashSet<Place, FxBuildHasher> = mated
        .par_iter()
        .flat_map(|places| places.par_chunks(1 << 16))
        .flat_map_iter(|places| {
            let found = |place: &&Place| parts[part_of(**place)].contains(*place);
            places.iter().filter(found).copied().collect::<HashSet<_, FxBuildHasher>>()
        })
        .collect();
    drop((mated, parts));
    alone.par_iter().for_each(|alone| select_fragments(alone, &beside_mated, mark));

    let (hist, optical) = sorted_parts(pairs)
        .into_par_iter()
        .map(|pairs| select_pairs(&pairs, mark))
        .reduce(Default::default, |(mut hist, optical), (other, more)| {
            hist.merge(&other);
            (hist, optical + more)
        });
    Selection {
        duplicate: duplicate.into_iter().map(AtomicBool::into_inner).collect(),
        hist,
        optical,
    }
}

// ---------------------------------------------------------------------------
// Pass 2: htsjdk re-encoding (§5)

/// htsjdk `BinaryTagCodec.getIntegerType`: smallest type for the value.
fn integer_type(v: i64) -> IntType {
    if v > i32::MAX as i64 {
        IntType::U32
    } else if v > 65535 {
        IntType::I32
    } else if v > 32767 {
        IntType::U16
    } else if v > 255 {
        IntType::I16
    } else if v > 127 {
        IntType::U8
    } else if v >= -128 {
        IntType::I8
    } else if v >= -32768 {
        IntType::I16
    } else {
        IntType::I32
    }
}

fn tag_key(t: &[u8; 2]) -> u16 {
    (t[1] as u16) << 8 | t[0] as u16
}

/// Apply MarkDuplicates' record changes and htsjdk's encoding rules, and append the record
/// with its `block_size`.
fn rewrite_record(raw: &[u8], duplicate: bool, pg_id: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
    let start = out.len();
    out.extend_from_slice(&[0; 4]);
    if rewrite_undecoded(raw, duplicate, pg_id, out).is_none() {
        out.truncate(start + 4);
        rewrite_decoded(raw, duplicate, pg_id, out)?;
    }
    let size = (out.len() - start - 4) as i32;
    out[start..start + 4].copy_from_slice(&size.to_le_bytes());
    Ok(())
}

/// [`rewrite_decoded`] for records that need no more than a flag, a bin and reordered tags.
/// `None` for any other, with `out` left part-written.
fn rewrite_undecoded(raw: &[u8], duplicate: bool, pg_id: &[u8], out: &mut Vec<u8>) -> Option<()> {
    const MAX_TAGS: usize = 24;
    let rec = RecordView::new(raw).ok()?;
    let aux_offset = rec.aux_offset();
    let aux = raw.get(aux_offset..)?;
    let (bases, name_end) = (rec.len(), 32 + usize::from(raw[8]));
    // The last half byte of an odd number of bases is padding, which decoding clears, and
    // missing qualities are filled in.
    if raw[..name_end].last() != Some(&0)
        || name_end == 32
        || bases > 0 && raw[aux_offset - bases] == 0xff
        || bases % 2 == 1 && raw[aux_offset - bases - 1] & 0xf != 0
    {
        return None;
    }

    // The tags in htsjdk's order; of equal ones the first stays.
    let mut tags = [(0, 0, 0); MAX_TAGS];
    tags[0].0 = tag_key(b"PG");
    let (mut n, mut at) = (1, 0);
    while at < aux.len() {
        let tag: &[u8; 2] = aux[at..].first_chunk()?;
        let ty = *aux.get(at + 2)?;
        let end = at + 3 + bam::aux_value_len(ty, &aux[at + 3..])?;
        if end > aux.len() || ty == b'H' {
            return None;
        }
        let key = tag_key(tag);
        if tag != b"DT" && tag != b"PG" {
            let place = tags[..n].partition_point(|tag| tag.0 < key);
            if place == n || tags[place].0 != key {
                if n == MAX_TAGS {
                    return None;
                }
                tags[n] = (key, at, end);
                tags[place..=n].rotate_right(1);
                n += 1;
            }
        }
        at = end;
    }

    let flag = rec.flag() & !0x400 | if duplicate { 0x400 } else { 0 };
    let bin = if rec.pos() < 0 {
        0
    } else {
        let start = i64::from(rec.pos());
        bam::reg2bin(start, start + i64::from(rec.reference_length()).max(1))
    };
    let fixed = out.len();
    out.extend_from_slice(&raw[..aux_offset]);
    out[fixed + 10..fixed + 12].copy_from_slice(&bin.to_le_bytes());
    out[fixed + 14..fixed + 16].copy_from_slice(&flag.to_le_bytes());
    for &(key, start, end) in &tags[..n] {
        if key == tag_key(b"PG") {
            out.extend_from_slice(b"PGZ");
            out.extend_from_slice(pg_id);
            out.push(0);
        } else {
            IntType::write_htsjdk_aux(&aux[start..end], out);
        }
    }
    Some(())
}

fn rewrite_decoded(raw: &[u8], duplicate: bool, pg_id: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
    let mut rec = Record::decode(raw)?;
    rec.flag = if duplicate {
        rec.flag | 0x400
    } else {
        rec.flag & !0x400
    };
    rec.tags.retain(|(t, _)| t != b"DT");
    rec.tags.retain(|(t, _)| t != b"PG");
    rec.tags.push((*b"PG", Value::String(pg_id.to_vec())));
    // Sorted by (second char, first char); stable, so a duplicate key keeps the first.
    rec.tags.sort_by_key(|(t, _)| tag_key(t));
    rec.tags.dedup_by_key(|(t, _)| tag_key(t));
    for (_, v) in rec.tags.iter_mut() {
        match v {
            Value::Int(it, x) => *it = integer_type(*x),
            Value::Hex(_) => {
                return Err(invalid(
                    "H tags are re-encoded as B:c by htsjdk; not implemented".into(),
                ));
            }
            _ => {}
        }
    }
    if rec.qual.first() == Some(&0xff) {
        rec.qual.fill(0xff);
    }
    rec.encode(BinRule::Htsjdk, out)
}

fn pg_id(header: &Header) -> Vec<u8> {
    String::from_utf8_lossy(&header.text)
        .lines()
        .rfind(|l| l.starts_with("@PG"))
        .and_then(|l| l.split('\t').find_map(|f| f.strip_prefix("ID:")))
        .unwrap()
        .as_bytes()
        .to_vec()
}

fn rewrite_set(set: &RecordSet, pg_id: &[u8], threads: usize) -> io::Result<RecordSet> {
    let threads = threads.max(1).min(set.len().max(1));
    let per = set.len().div_ceil(threads).max(1);
    let parts: Vec<io::Result<Vec<u8>>> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..set.len())
            .step_by(per)
            .map(|start| {
                scope.spawn(move || -> io::Result<Vec<u8>> {
                    let mut part = Vec::new();
                    for i in start..(start + per).min(set.len()) {
                        rewrite_record(set.record(i), false, pg_id, &mut part)?;
                    }
                    Ok(part)
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("overlap encode thread panicked"))
            .collect()
    });
    let mut records = Vec::with_capacity(set.bytes());
    for part in parts {
        records.extend(part?);
    }
    RecordSet::from_parts(set.header.clone(), &records)
}

/// Duplicate-independent work prepared while later chunks are still in flight.
pub struct PreparedSet {
    input: usize,
    set: RecordSet,
    original_flags: Vec<u16>,
    frags: Vec<ReadEnds>,
}

/// A fixed-header plan for incremental MarkDuplicates preparation.
pub struct OverlapPlan {
    input_headers: Vec<Header>,
    header: Header,
    pg_id: Vec<u8>,
    compat: MarkdupCompat,
}

impl OverlapPlan {
    pub fn new(input_headers: Vec<Header>, opts: &Options) -> io::Result<Self> {
        Self::new_with_compat(input_headers, opts, MarkdupCompat::Gatk4620)
    }

    pub fn new_with_compat(
        input_headers: Vec<Header>,
        opts: &Options,
        compat: MarkdupCompat,
    ) -> io::Result<Self> {
        let header = header::merged_header(
            &input_headers,
            &opts.pg_version,
            &opts.pg_command_line,
        )?;
        let pg_id = pg_id(&header);
        Ok(Self {
            input_headers,
            header,
            pg_id,
            compat,
        })
    }

    pub fn prepare_set(
        &self,
        input: usize,
        set: RecordSet,
        threads: usize,
    ) -> io::Result<PreparedSet> {
        let expected = self
            .input_headers
            .get(input)
            .ok_or_else(|| invalid(format!("input index {input} is out of range")))?;
        if &set.header != expected {
            return Err(invalid(format!(
                "input {input} header changed during alignment"
            )));
        }
        let original_flags = (0..set.len())
            .map(|i| RecordView::new(set.record(i)).map(|v| v.flag()))
            .collect::<io::Result<Vec<_>>>()?;
        let frags = build_fragments(&set, &self.header, threads, self.compat)?;
        let set = rewrite_set(&set, &self.pg_id, threads)?;
        Ok(PreparedSet {
            input,
            set,
            original_flags,
            frags,
        })
    }

    pub fn finish(
        self,
        mut prepared: Vec<PreparedSet>,
        opts: &Options,
    ) -> io::Result<(RecordSet, DuplicationMetrics)> {
        prepared.sort_by_key(|p| p.input);
        if prepared.len() != self.input_headers.len()
            || prepared.iter().enumerate().any(|(i, p)| p.input != i)
        {
            return Err(invalid(
                "prepared inputs are incomplete or duplicated".into(),
            ));
        }

        let clock = std::time::Instant::now();
        let mut sets = Vec::with_capacity(prepared.len());
        let mut flags = Vec::with_capacity(prepared.len());
        let mut local_frags = Vec::with_capacity(prepared.len());
        for p in prepared {
            sets.push(p.set);
            flags.push(p.original_flags);
            local_frags.push(p.frags);
        }
        let mut merged = merge_sets_with_flags(sets, flags)?;
        eprintln!(
            "markdup stage overlap merge: {:.1}s",
            clock.elapsed().as_secs_f64()
        );

        let mut frags = Vec::new();
        for (input, mut local) in local_frags.into_iter().enumerate() {
            let map = &merged.global_indices[input];
            for end in &mut local {
                end.r1_index = map[end.r1_index as usize] as i64;
            }
            frags.append(&mut local);
        }
        frags.sort_unstable_by_key(|end| end.r1_index);
        let pairs = pair_fragments(&merged, &frags)?;
        let ends = Ends::new(pairs, frags);
        let selected_at = std::time::Instant::now();
        let sel = select_duplicates(ends, merged.len());
        eprintln!(
            "markdup stage overlap select: {:.1}s",
            selected_at.elapsed().as_secs_f64()
        );

        let finish_at = std::time::Instant::now();
        let mut metrics = metrics::Accumulator::new(&self.header);
        for (i, &duplicate) in sel.duplicate.iter().enumerate() {
            let raw = merged.get_mut(i);
            let mut flag = u16::from_le_bytes([raw[14], raw[15]]);
            if duplicate {
                flag |= 0x400;
            } else {
                flag &= !0x400;
            }
            raw[14..16].copy_from_slice(&flag.to_le_bytes());
            metrics.add(raw, duplicate)?;
        }
        let mut stream = Vec::with_capacity(
            merged.arena.len() + 4 * merged.len() + self.header.text.len() + (1 << 20),
        );
        self.header.write(&mut stream)?;
        for i in 0..merged.len() {
            let raw = merged.get(i);
            stream.extend_from_slice(&(raw.len() as i32).to_le_bytes());
            stream.extend_from_slice(raw);
        }
        let set = RecordSet::from_stream(stream)?;
        let result = metrics.finish(sel.optical);
        if !opts.metrics.as_os_str().is_empty() {
            metrics::write_file(&opts.metrics, &opts.pg_command_line, &result, &sel.hist)?;
        }
        eprintln!(
            "markdup stage overlap flags + metrics: {:.1}s",
            finish_at.elapsed().as_secs_f64()
        );
        Ok((set, result))
    }
}

/// Records re-encoded per parallel batch in pass 2.
const REWRITE_BATCH: usize = 1 << 16;

/// Pass 2 for one batch: re-encode `record(i)` for `i < duplicate.len()` on
/// `bufs.len()` threads, then add them to the metrics and append them
/// (`block_size`-prefixed) to `out` in order.
fn rewrite_batch<'a>(
    record: &(dyn Fn(usize) -> &'a [u8] + Sync),
    duplicate: &[bool],
    pg_id: &[u8],
    bufs: &mut [Vec<u8>],
    metrics: &mut metrics::Accumulator,
    out: &mut Vec<u8>,
    mut offsets: Option<&mut Vec<usize>>,
) -> io::Result<()> {
    let n = duplicate.len();
    let per = n.div_ceil(bufs.len());
    let results: Vec<io::Result<()>> = std::thread::scope(|scope| {
        let handles: Vec<_> = bufs
            .iter_mut()
            .enumerate()
            .map(|(k, buf)| {
                let (lo, hi) = ((k * per).min(n), ((k + 1) * per).min(n));
                scope.spawn(move || -> io::Result<()> {
                    buf.clear();
                    for (i, &d) in (lo..hi).zip(&duplicate[lo..hi]) {
                        rewrite_record(record(i), d, pg_id, buf)?;
                    }
                    Ok(())
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("encode thread panicked"))
            .collect()
    });
    results.into_iter().collect::<io::Result<()>>()?;
    if let Some(offsets) = &mut offsets {
        offsets.clear();
        offsets.reserve(n + 1);
        offsets.push(out.len());
    }
    let mut i = 0;
    for buf in bufs.iter() {
        let base = out.len();
        let mut at = 0;
        while at < buf.len() {
            let len = i32::from_le_bytes(buf[at..at + 4].try_into().unwrap()) as usize;
            metrics.add(&buf[at + 4..at + 4 + len], duplicate[i])?;
            at += 4 + len;
            if let Some(offsets) = &mut offsets {
                offsets.push(base + at);
            }
            i += 1;
        }
        out.extend_from_slice(buf);
    }
    Ok(())
}

/// A k-way merge head over streamed inputs; its buffer is reused for the
/// input's next record.
struct StreamHead {
    rec: Vec<u8>,
    flag: u16,
    input: usize,
}

impl PartialEq for StreamHead {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for StreamHead {}
impl PartialOrd for StreamHead {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for StreamHead {
    /// The same order as [`Head`].
    fn cmp(&self, other: &Self) -> Ordering {
        coordinate_cmp_with_flags(&other.rec, other.flag, &self.rec, self.flag)
            .then(other.input.cmp(&self.input))
    }
}

/// Visit the records of coordinate-sorted BAMs in merged order (§1.5),
/// streaming them from disk.
fn merge_files(
    inputs: &[PathBuf],
    mut visit: impl FnMut(&[u8]) -> io::Result<()>,
) -> io::Result<()> {
    let mut cursors = inputs
        .iter()
        .map(|p| BamStream::open(p, STREAM_BATCH, 2, 2).map(RecordCursor::new))
        .collect::<io::Result<Vec<_>>>()?;
    let mut heap = BinaryHeap::new();
    for (input, cursor) in cursors.iter_mut().enumerate() {
        if let Some(rec) = cursor.peek()? {
            let flag = RecordView::new(rec)?.flag();
            heap.push(StreamHead {
                rec: rec.to_vec(),
                flag,
                input,
            });
            cursor.advance();
        }
    }
    while let Some(mut head) = heap.pop() {
        visit(&head.rec)?;
        let cursor = &mut cursors[head.input];
        if let Some(rec) = cursor.peek()? {
            head.flag = RecordView::new(rec)?.flag();
            head.rec.clear();
            head.rec.extend_from_slice(rec);
            cursor.advance();
            heap.push(head);
        }
    }
    Ok(())
}

/// FxHash (rustc's hasher): fast for short keys; the pending-mate map is
/// exact either way.
#[derive(Default, Clone, Copy)]
struct FxHasher(u64);

impl std::hash::Hasher for FxHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        const K: u64 = 0x51_7c_c1_b7_27_22_0a_95;
        let (chunks, remainder) = bytes.as_chunks::<8>();
        for &c in chunks {
            let w = u64::from_le_bytes(c);
            self.0 = (self.0.rotate_left(5) ^ w).wrapping_mul(K);
        }
        for &b in remainder {
            self.0 = (self.0.rotate_left(5) ^ u64::from(b)).wrapping_mul(K);
        }
    }
}

type PendingHashTable =
    HashMap<u64, (u32, Box<[u8]>, ReadEnds), std::hash::BuildHasherDefault<FxHasher>>;

/// Mates waiting for their partner, keyed (as Picard does) by read group and
/// read name. Read groups are interned; the map is keyed by a 64-bit hash of
/// (read group, name) with the name stored to confirm, so lookups allocate
/// nothing; the rare hash collision goes to an exact overflow map.
#[derive(Default)]
struct PendingMates {
    read_groups: Vec<Vec<u8>>,
    by_hash: PendingHashTable,
    overflow: HashMap<(u32, Vec<u8>), ReadEnds>,
}

impl PendingMates {
    /// Sentinel interned RG id for records lacking an `RG` tag (Picard 3.5.0).
    const MISSING_RG: u32 = u32::MAX;

    /// The waiting mate of (rg, name), removed; or `None` after storing `frag`.
    fn take_or_insert(
        &mut self,
        rg: Option<&[u8]>,
        name: &[u8],
        frag: ReadEnds,
    ) -> Option<ReadEnds> {
        use std::hash::Hasher;
        let rg_id = match rg {
            None => Self::MISSING_RG,
            Some(rg) => match self.read_groups.iter().position(|r| r == rg) {
                Some(i) => i as u32,
                None => {
                    self.read_groups.push(rg.to_vec());
                    (self.read_groups.len() - 1) as u32
                }
            },
        };
        if !self.overflow.is_empty()
            && let Some(mate) = self.overflow.remove(&(rg_id, name.to_vec()))
        {
            return Some(mate);
        }
        let mut h = FxHasher(u64::from(rg_id));
        h.write(name);
        let key = h.finish();
        match self.by_hash.entry(key) {
            std::collections::hash_map::Entry::Occupied(e) => {
                let (r, n, _) = e.get();
                if *r == rg_id && **n == *name {
                    Some(e.remove().2)
                } else {
                    self.overflow.insert((rg_id, name.to_vec()), frag);
                    None
                }
            }
            std::collections::hash_map::Entry::Vacant(e) => {
                e.insert((rg_id, name.into(), frag));
                None
            }
        }
    }
}

/// Records per merged batch in streamed pass 1 (classified in parallel).
const PASS1_BATCH: usize = 1 << 16;

/// A pass-1 record: where the serial pass stops, records it skips, and
/// fragment ends (paired ones with the byte ranges of their optional RG value
/// and read name within the record, for mate pairing).
enum Pass1 {
    Unplaced,
    Skip,
    Frag(ReadEnds),
    Paired(
        ReadEnds,
        Option<std::ops::Range<usize>>,
        std::ops::Range<usize>,
        u64,
    ),
}

/// Only routes work; PendingMates still confirms the complete key, including
/// collisions. Hash the bytes rather than a shard-local interned RG id.
fn mate_shard_hash(rg: Option<&[u8]>, name: &[u8]) -> u64 {
    use std::hash::Hasher;
    let mut h = FxHasher::default();
    match rg {
        None => h.write(&[0]),
        Some(rg) => {
            h.write(&[1]);
            h.write(rg);
        }
    }
    h.write(name);
    h.finish()
}

#[derive(Default)]
struct MateShard {
    pending: PendingMates,
    pairs: Vec<ReadEnds>,
    alone: Vec<ReadEnds>,
    mated: Vec<Place>,
}

/// The records of a batch that each shard takes, in order.
#[derive(Default)]
struct Routes {
    shards: Vec<Vec<u32>>,
    /// The first record that a serial pass would stop at: an error, or the first unplaced
    /// one. Later ones have no route.
    stop: Option<usize>,
}

impl Routes {
    fn clear(&mut self) {
        self.shards.iter_mut().for_each(Vec::clear);
        self.stop = None;
    }

    fn push(&mut self, i: usize, record: &io::Result<Pass1>, shards: usize) {
        if self.stop.is_some() {
            return;
        }
        self.shards.resize_with(shards, Vec::new);
        let hash = match record {
            Err(_) | Ok(Pass1::Unplaced) => {
                self.stop = Some(i);
                return;
            }
            Ok(Pass1::Skip) => return,
            Ok(Pass1::Frag(_)) => i,
            Ok(Pass1::Paired(_, _, _, hash)) => *hash as usize,
        };
        self.shards[hash % shards].push(i as u32);
    }
}

/// Classified records whose indices count from `base`, with the bytes their ranges refer to.
struct Routed<'a, 'b> {
    records: &'a [io::Result<Pass1>],
    routes: &'a Routes,
    base: usize,
    record: &'a (dyn Fn(usize) -> &'b [u8] + Sync),
}

struct ShardedPendingMates {
    shards: Vec<MateShard>,
}

impl ShardedPendingMates {
    fn new(workers: usize) -> Self {
        Self { shards: (0..mate_shards(workers)).map(|_| MateShard::default()).collect() }
    }

    /// Pair the fragment ends of consecutive batches. Each shard takes its records in
    /// their order, so each key pairs occurrences 1+2, 3+4, etc., as in a serial sweep.
    fn add(&mut self, batches: &[Routed<'_, '_>]) {
        self.shards.par_iter_mut().enumerate().for_each(|(s, shard)| {
            for batch in batches {
                let Some(route) = batch.routes.shards.get(s) else { continue };
                for &i in route {
                    let i = i as usize;
                    let place = |frag: &ReadEnds| ReadEnds {
                        r1_index: frag.r1_index + batch.base as i64,
                        ..*frag
                    };
                    match &batch.records[i] {
                        Ok(Pass1::Frag(frag)) => shard.alone.push(place(frag)),
                        Ok(Pass1::Paired(frag, rg, name, _)) => {
                            let frag = place(frag);
                            shard.mated.push(frag.place());
                            let rec = (batch.record)(i);
                            let rg = rg.clone().map(|r| &rec[r]);
                            let name = &rec[name.clone()];
                            if let Some(first) = shard.pending.take_or_insert(rg, name, frag) {
                                shard.pairs.push(join_mates(first, &frag));
                            }
                        }
                        _ => unreachable!("only fragment ends are routed"),
                    }
                }
            }
        });
    }

    /// The order of shards and of the ends in them does not matter to selection.
    fn into_ends(self) -> Ends {
        let mut ends = Ends::default();
        for shard in self.shards {
            ends.pairs.push(shard.pairs);
            ends.alone.push(shard.alone);
            ends.mated.push(shard.mated);
        }
        ends
    }
}

fn mate_shards(workers: usize) -> usize {
    workers.max(1).next_power_of_two()
}

fn pass1_classify(
    rec: &[u8],
    index: usize,
    rgs: &ReadGroups,
    compat: MarkdupCompat,
) -> io::Result<Pass1> {
    let v = RecordView::new(rec)?;
    if v.ref_id() == -1 {
        return Ok(Pass1::Unplaced);
    }
    if v.flag() & 0x904 != 0 {
        return Ok(Pass1::Skip);
    }
    let frag = fragment_end(&v, index, rgs, compat)?;
    if frag.r2_ref == -1 {
        return Ok(Pass1::Frag(frag));
    }
    let rg = Some(
        v.string_tag(b"RG")
            .ok_or_else(|| invalid(format!("record {index} has no RG tag")))?,
    );
    let name = v.read_name();
    // Both are slices of `rec`; keep their offsets.
    let at = |s: &[u8]| {
        let start = s.as_ptr() as usize - rec.as_ptr() as usize;
        start..start + s.len()
    };
    Ok(Pass1::Paired(
        frag,
        rg.map(at),
        at(name),
        mate_shard_hash(rg, name),
    ))
}

/// Records per batch handed over by each input's reader thread.
const STREAM_BATCH: usize = 1 << 14;

/// [`merge_files`] on its own thread, handing `visit` batches of at most
/// `size` merged records (`batch[offsets[i]..offsets[i + 1]]` is record `i`)
/// in order, so the merge overlaps the per-record work.
fn merge_files_batched(
    inputs: &[PathBuf],
    size: usize,
    mut visit: impl FnMut(&[u8], &[usize]) -> io::Result<()>,
) -> io::Result<()> {
    type Batch = (Vec<u8>, Vec<usize>);
    let (tx, rx) = std::sync::mpsc::sync_channel::<Batch>(2);
    let (back_tx, back_rx) = std::sync::mpsc::channel::<Batch>();
    std::thread::scope(|scope| {
        let producer = scope.spawn(move || -> io::Result<()> {
            let stopped = || io::Error::other("merge consumer stopped");
            let (mut batch, mut offsets) = (Vec::new(), vec![0]);
            merge_files(inputs, |rec| {
                batch.extend_from_slice(rec);
                offsets.push(batch.len());
                if offsets.len() > size {
                    let (mut b, mut o) = back_rx.try_recv().unwrap_or_default();
                    b.clear();
                    o.clear();
                    o.push(0);
                    std::mem::swap(&mut batch, &mut b);
                    std::mem::swap(&mut offsets, &mut o);
                    tx.send((b, o)).map_err(|_| stopped())?;
                }
                Ok(())
            })?;
            if offsets.len() > 1 {
                tx.send((batch, offsets)).map_err(|_| stopped())?;
            }
            Ok(())
        });
        let mut result = Ok(());
        while let Ok((batch, offsets)) = rx.recv() {
            result = visit(&batch, &offsets);
            if result.is_err() {
                break;
            }
            let _ = back_tx.send((batch, offsets));
        }
        drop(rx);
        let produced = producer.join().expect("merge thread panicked");
        result.and(produced)
    })
}

/// MarkDuplicates over coordinate-sorted chunk BAMs on disk (`opts.inputs`,
/// in chunk order), writing `opts.output`: the same result as [`mark_sets`]
/// with only the read ends in memory, for inputs too large to hold. The
/// inputs are merged twice, once for the read ends and once to rewrite.
pub fn mark_files(opts: &Options) -> io::Result<DuplicationMetrics> {
    mark_files_with_compat(opts, MarkdupCompat::Gatk4620, |_| Ok(()))
}

/// [`mark_files`] under an explicit [`MarkdupCompat`] profile.
pub fn mark_files_compat(opts: &Options, compat: MarkdupCompat) -> io::Result<DuplicationMetrics> {
    mark_files_with_compat(opts, compat, |_| Ok(()))
}

/// md.bam's header for [`mark_files`] over `opts.inputs` (GATK 4.6.2.0 default).
pub fn files_header(opts: &Options) -> io::Result<Header> {
    files_header_with_compat(opts, MarkdupCompat::Gatk4620)
}

/// md.bam's header for [`mark_files_compat`] over `opts.inputs` under `compat`.
pub fn files_header_with_compat(opts: &Options, _compat: MarkdupCompat) -> io::Result<Header> {
    let headers = opts
        .inputs
        .iter()
        .map(|p| BamStream::open(p, 1, 1, 1).map(|s| s.header.clone()))
        .collect::<io::Result<Vec<_>>>()?;
    header::merged_header(&headers, &opts.pg_version, &opts.pg_command_line)
}

/// [`mark_files`], also handing `sink` every batch of md.bam's records as
/// they are written: `block_size`-prefixed, duplicate flags set, in file
/// order, together making up md.bam's uncompressed stream after the header
/// ([`files_header`]). `sink` may take the buffer's contents (it is cleared
/// afterwards either way).
pub fn mark_files_with(
    opts: &Options,
    sink: impl FnMut(&mut Vec<u8>) -> io::Result<()>,
) -> io::Result<DuplicationMetrics> {
    mark_files_with_compat(opts, MarkdupCompat::Gatk4620, sink)
}

/// [`mark_files_with`] under an explicit [`MarkdupCompat`] profile.
pub fn mark_files_with_compat(
    opts: &Options,
    compat: MarkdupCompat,
    mut sink: impl FnMut(&mut Vec<u8>) -> io::Result<()>,
) -> io::Result<DuplicationMetrics> {
    mark_files_impl(opts, compat, false, |stream, _| sink(stream))
}

/// Like [`mark_files_with`], with the offsets of the rewritten records.
/// The offsets start at zero, point to each record's length prefix, and
/// end at the batch length. The sink may also take the offsets buffer.
pub fn mark_files_indexed(
    opts: &Options,
    sink: impl FnMut(&mut Vec<u8>, &mut Vec<usize>) -> io::Result<()>,
) -> io::Result<DuplicationMetrics> {
    mark_files_impl(opts, MarkdupCompat::Gatk4620, true, sink)
}

fn mark_files_impl(
    opts: &Options,
    compat: MarkdupCompat,
    indexed: bool,
    sink: impl FnMut(&mut Vec<u8>, &mut Vec<usize>) -> io::Result<()>,
) -> io::Result<DuplicationMetrics> {
    let t = std::time::Instant::now();
    let mut finder = DuplicateFinder::with_header(files_header_with_compat(opts, compat)?, compat);
    let mut consumer = std::time::Duration::ZERO;
    merge_files_batched(&opts.inputs, PASS1_BATCH, |batch, offsets| {
        let started = std::time::Instant::now();
        finder.add(offsets.len() - 1, |i| &batch[offsets[i]..offsets[i + 1]])?;
        consumer += started.elapsed();
        Ok(())
    })?;
    eprintln!(
        "markdup stage stream pass1 ({} records, {} fragment ends, {} pairs): {:.1}s (consumer busy {:.1}s)",
        finder.records,
        finder.pending.shards.iter().map(|s| s.alone.len() + s.mated.len()).sum::<usize>(),
        finder.pending.shards.iter().map(|s| s.pairs.len()).sum::<usize>(),
        t.elapsed().as_secs_f64(),
        consumer.as_secs_f64()
    );
    finder.select().rewrite_files(opts, Some(&opts.output), indexed, sink)
}

/// What the duplicate search needs from consecutive records, gathered on any thread.
#[derive(Default)]
pub struct Classified {
    records: Vec<io::Result<Pass1>>,
    routes: Routes,
    /// The read group and name of each paired record.
    keys: Vec<u8>,
    /// Place and bytes of the first invalid record, to report it by its final number.
    invalid: Option<(usize, Vec<u8>)>,
}

impl Classified {
    pub fn len(&self) -> usize {
        self.records.len()
    }

    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    pub fn clear(&mut self) {
        self.records.clear();
        self.routes.clear();
        self.keys.clear();
        self.invalid = None;
    }
}

/// Classifies records for a [`DuplicateFinder`].
#[derive(Clone)]
pub struct Classifier {
    rgs: Arc<ReadGroups>,
    compat: MarkdupCompat,
    shards: usize,
}

impl Classifier {
    /// Add the next record to `batch`. An invalid one is an error only once the finder
    /// reaches it.
    pub fn classify(&self, raw: &[u8], batch: &mut Classified) {
        let Classified { records, routes, keys, invalid } = batch;
        let mut record = pass1_classify(raw, records.len(), &self.rgs, self.compat);
        if let Ok(Pass1::Paired(_, rg, name, _)) = &mut record {
            for range in rg.iter_mut().chain([name]) {
                let start = keys.len();
                keys.extend_from_slice(&raw[range.clone()]);
                *range = start..keys.len();
            }
        }
        if record.is_err() && invalid.is_none() {
            *invalid = Some((records.len(), raw.to_vec()));
        }
        routes.push(records.len(), &record, self.shards);
        records.push(record);
    }
}

/// Finds duplicates among coordinate-sorted records as they arrive: the same fragment
/// ends and mate pairs as `build_read_ends`, with only those in memory.
pub struct DuplicateFinder {
    header: Header,
    classifier: Classifier,
    pending: ShardedPendingMates,
    records: usize,
    stopped: bool,
    failed: bool,
}

impl DuplicateFinder {
    /// `input` is the header of the records to come.
    pub fn new(input: &Header, opts: &Options, compat: MarkdupCompat) -> io::Result<Self> {
        let inputs = std::slice::from_ref(input);
        let header = header::merged_header(inputs, &opts.pg_version, &opts.pg_command_line)?;
        Ok(Self::with_header(header, compat))
    }

    fn with_header(header: Header, compat: MarkdupCompat) -> Self {
        let workers = rayon::current_num_threads();
        let rgs = Arc::new(read_group_libraries(&header));
        Self {
            classifier: Classifier { rgs, compat, shards: mate_shards(workers) },
            header,
            pending: ShardedPendingMates::new(workers),
            records: 0,
            stopped: false,
            failed: false,
        }
    }

    /// Add the next `n` records. They are classified in parallel (fragment ends are
    /// independent per record), then routed in order and paired in parallel shards.
    /// Errors surface only for records that a serial pass would reach. After an error,
    /// the finder takes no more records.
    pub fn add<'a>(
        &mut self,
        n: usize,
        record: impl Fn(usize) -> &'a [u8] + Sync,
    ) -> io::Result<()> {
        self.check()?;
        let (base, Classifier { rgs, compat, shards }) = (self.records, &self.classifier);
        let mut records: Vec<io::Result<Pass1>> = (0..n)
            .into_par_iter()
            .with_min_len(1024)
            .map(|i| pass1_classify(record(i), base + i, rgs, *compat))
            .collect();
        let mut routes = Routes::default();
        for (i, record) in records.iter().enumerate() {
            routes.push(i, record, *shards);
        }
        self.records += n;
        if !self.stopped {
            self.reach(&mut records, &routes)?;
            self.pending.add(&[Routed { records: &records, routes: &routes, base: 0, record: &record }]);
        }
        Ok(())
    }

    fn check(&self) -> io::Result<()> {
        if self.failed {
            return Err(invalid("duplicate search already failed on an earlier record".into()));
        }
        Ok(())
    }

    /// Stop at the batch's first unplaced record, or fail at its first error.
    fn reach(&mut self, records: &mut [io::Result<Pass1>], routes: &Routes) -> io::Result<()> {
        let Some(stop) = routes.stop else { return Ok(()) };
        self.stopped = true;
        if let Err(error) = &mut records[stop] {
            self.failed = true;
            return Err(std::mem::replace(error, io::ErrorKind::Other.into()));
        }
        Ok(())
    }

    pub fn classifier(&self) -> Classifier {
        self.classifier.clone()
    }

    /// [`Self::add`] for consecutive batches already classified by [`Self::classifier`].
    pub fn add_classified(&mut self, batches: &mut [Classified]) -> io::Result<()> {
        self.check()?;
        let mut reached = Vec::new();
        for batch in batches {
            let base = self.records;
            self.records += batch.len();
            if self.stopped {
                continue;
            }
            if let Some((i, raw)) = batch.invalid.take() {
                let Classifier { rgs, compat, .. } = &self.classifier;
                batch.records[i] = pass1_classify(&raw, base + i, rgs, *compat);
            }
            self.reach(&mut batch.records, &batch.routes)?;
            reached.push((&*batch, base));
        }
        let keys: Vec<_> = reached.iter().map(|(batch, _)| move |_: usize| batch.keys.as_slice()).collect();
        let routed: Vec<_> = reached
            .iter()
            .zip(&keys)
            .map(|(&(Classified { records, routes, .. }, base), record)| {
                Routed { records, routes, base, record }
            })
            .collect();
        self.pending.add(&routed);
        Ok(())
    }

    pub fn select(self) -> Duplicates {
        let Self { header, pending, records, .. } = self;
        let start = std::time::Instant::now();
        let selected = select_duplicates(pending.into_ends(), records);
        eprintln!("markdup stage select: {:.1}s", start.elapsed().as_secs_f64());
        Duplicates { header, selected }
    }
}

/// Marks records in any order, each by its position among all of them.
pub struct Marker<'a> {
    duplicate: &'a [bool],
    pg_id: Vec<u8>,
    counts: MarkCounts,
}

/// The duplicate metrics' counts of some of the records.
pub struct MarkCounts(metrics::Accumulator);

impl MarkCounts {
    pub fn merge(&mut self, other: &Self) {
        self.0.merge(&other.0);
    }
}

impl Marker<'_> {
    /// Append record `index`, marked as Picard writes it and with its `block_size`, to `out`.
    pub fn mark(&mut self, index: usize, raw: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
        let duplicate = *self.duplicate.get(index).ok_or_else(|| {
            invalid(format!(
                "record {index} to mark, but duplicates were found among {}",
                self.duplicate.len()
            ))
        })?;
        rewrite_record(raw, duplicate, &self.pg_id, out)?;
        self.counts.0.add(raw, duplicate)
    }

    pub fn into_counts(self) -> MarkCounts {
        self.counts
    }
}

/// The duplicates among the records of a stream, by position. Marking them takes a
/// second look at the same records.
pub struct Duplicates {
    header: Header,
    selected: Selection,
}

impl Duplicates {
    /// The header of the marked records.
    pub fn header(&self) -> &Header {
        &self.header
    }

    /// Marks the records. Each thread can use its own; [`Self::write_metrics`] adds them up.
    pub fn marker(&self) -> Marker<'_> {
        Marker {
            duplicate: &self.selected.duplicate,
            pg_id: pg_id(&self.header),
            counts: self.counts(),
        }
    }

    pub fn counts(&self) -> MarkCounts {
        MarkCounts(metrics::Accumulator::new(&self.header))
    }

    /// Write the metrics of every record marked.
    pub fn write_metrics(
        self,
        counts: MarkCounts,
        opts: &Options,
    ) -> io::Result<DuplicationMetrics> {
        let (marked, searched) = (counts.0.records(), self.selected.duplicate.len());
        if marked != searched as u64 {
            return Err(invalid(format!(
                "duplicates were found among {searched} records, but {marked} were marked"
            )));
        }
        self.finish(counts.0, opts)
    }

    /// Merge the inputs, re-encode in parallel batches, compress as we go.
    fn rewrite_files(
        self,
        opts: &Options,
        output: Option<&std::path::Path>,
        indexed: bool,
        mut sink: impl FnMut(&mut Vec<u8>, &mut Vec<usize>) -> io::Result<()>,
    ) -> io::Result<DuplicationMetrics> {
        let t = std::time::Instant::now();
        let pg_id = pg_id(&self.header);
        let threads = opts.threads.max(1);
        let duplicate = &self.selected.duplicate;
        let mut stream = Vec::new();
        let mut out = output
            .map(|path| bmb_io::bamstream::StreamWriter::create(path, threads))
            .transpose()?;
        if let Some(out) = &mut out {
            self.header.write(out)?;
        }
        let mut m = metrics::Accumulator::new(&self.header);
        let mut bufs: Vec<Vec<u8>> = vec![Vec::new(); threads];
        let mut rewritten_offsets = Vec::new();
        let mut done = 0usize;
        merge_files_batched(&opts.inputs, REWRITE_BATCH, |batch, offsets| {
            let n = offsets.len() - 1;
            if done + n > duplicate.len() {
                return Err(invalid(format!(
                    "pass 2 saw more than pass 1's {} records",
                    duplicate.len()
                )));
            }
            rewrite_batch(
                &|i| &batch[offsets[i]..offsets[i + 1]],
                &duplicate[done..done + n],
                &pg_id,
                &mut bufs,
                &mut m,
                &mut stream,
                indexed.then_some(&mut rewritten_offsets),
            )?;
            if let Some(out) = &mut out {
                out.write_all(&stream)?;
            }
            sink(&mut stream, &mut rewritten_offsets)?;
            stream.clear();
            done += n;
            Ok(())
        })?;
        if done != duplicate.len() {
            return Err(invalid(format!(
                "pass 2 saw {done} records, pass 1 {}",
                duplicate.len()
            )));
        }
        if let Some(out) = out {
            out.finish()?;
        }
        eprintln!(
            "markdup stage stream pass2 + write ({threads} threads): {:.1}s",
            t.elapsed().as_secs_f64()
        );
        self.finish(m, opts)
    }

    fn finish(self, m: metrics::Accumulator, opts: &Options) -> io::Result<DuplicationMetrics> {
        let result = m.finish(self.selected.optical);
        if !opts.metrics.as_os_str().is_empty() {
            metrics::write_file(&opts.metrics, &opts.pg_command_line, &result, &self.selected.hist)?;
        }
        Ok(result)
    }
}

/// MarkDuplicates, then write `opts.output` (GATK 4.6.2.0 default).
pub fn run(opts: &Options) -> io::Result<DuplicationMetrics> {
    run_with_compat(opts, MarkdupCompat::Gatk4620)
}

/// [`run`] under an explicit [`MarkdupCompat`] profile.
pub fn run_with_compat(opts: &Options, compat: MarkdupCompat) -> io::Result<DuplicationMetrics> {
    let (set, metrics) = mark_with_compat(opts, compat)?;
    let t = std::time::Instant::now();
    set.write(&opts.output, opts.threads)?;
    eprintln!(
        "markdup stage write md.bam: {:.1}s",
        t.elapsed().as_secs_f64()
    );
    Ok(metrics)
}

/// MarkDuplicates in memory: returns the output records (as they would be
/// written to md.bam) and writes the metrics file (GATK 4.6.2.0 default).
pub fn mark(opts: &Options) -> io::Result<(RecordSet, DuplicationMetrics)> {
    mark_with_compat(opts, MarkdupCompat::Gatk4620)
}

/// [`mark`] under an explicit [`MarkdupCompat`] profile.
pub fn mark_with_compat(
    opts: &Options,
    compat: MarkdupCompat,
) -> io::Result<(RecordSet, DuplicationMetrics)> {
    let sets = opts
        .inputs
        .iter()
        .map(|p| RecordSet::load(p, opts.threads.max(1)))
        .collect::<io::Result<Vec<_>>>()?;
    mark_sets_with_compat(sets, opts, compat)
}

/// MarkDuplicates over coordinate-sorted record sets already in memory
/// (GATK 4.6.2.0 default).
pub fn mark_sets(
    sets: Vec<RecordSet>,
    opts: &Options,
) -> io::Result<(RecordSet, DuplicationMetrics)> {
    mark_sets_with_compat(sets, opts, MarkdupCompat::Gatk4620)
}

/// [`mark_sets`] under an explicit [`MarkdupCompat`] profile.
pub fn mark_sets_with_compat(
    sets: Vec<RecordSet>,
    opts: &Options,
    compat: MarkdupCompat,
) -> io::Result<(RecordSet, DuplicationMetrics)> {
    let headers: Vec<Header> = sets.iter().map(|set| set.header.clone()).collect();
    let header = header::merged_header(
        &headers,
        &opts.pg_version,
        &opts.pg_command_line,
    )?;
    let clock = std::time::Instant::now();
    let lap = |name: &str, t: &mut std::time::Instant| {
        eprintln!("markdup stage {name}: {:.1}s", t.elapsed().as_secs_f64());
        *t = std::time::Instant::now();
    };
    let mut t = clock;
    let merged = merge_sets(sets)?;
    lap("merge", &mut t);
    let ends = build_read_ends(&merged, &header, opts.threads, compat)?;
    lap("pass1 read ends", &mut t);
    let sel = select_duplicates(ends, merged.len());
    lap("select", &mut t);

    let pg_id = own_pg_id(&header);
    let threads = opts.threads.max(1);
    // The output stream: header, then every re-encoded record in order.
    let mut stream =
        Vec::with_capacity(merged.arena.len() + 4 * merged.len() + header.text.len() + (1 << 20));
    header.write(&mut stream)?;
    let mut m = metrics::Accumulator::new(&header);
    let mut bufs: Vec<Vec<u8>> = vec![Vec::new(); threads];
    let mut t_encode = std::time::Duration::ZERO;
    for start in (0..merged.len()).step_by(REWRITE_BATCH) {
        let end = (start + REWRITE_BATCH).min(merged.len());
        let t0 = std::time::Instant::now();
        rewrite_batch(
            &|i| merged.get(start + i),
            &sel.duplicate[start..end],
            pg_id.as_bytes(),
            &mut bufs,
            &mut m,
            &mut stream,
            None,
        )?;
        t_encode += t0.elapsed();
    }
    drop(merged);
    let set = RecordSet::from_stream(stream)?;
    eprintln!(
        "markdup stage pass2 re-encode ({threads} threads): {:.1}s",
        t_encode.as_secs_f64()
    );
    lap("pass2 total", &mut t);
    let result = m.finish(sel.optical);
    if !opts.metrics.as_os_str().is_empty() {
        metrics::write_file(&opts.metrics, &opts.pg_command_line, &result, &sel.hist)?;
    }
    Ok((set, result))
}

/// ID of the @PG line that marking added, the header's last.
fn own_pg_id(header: &Header) -> String {
    String::from_utf8_lossy(&header.text)
        .lines()
        .rfind(|l| l.starts_with("@PG"))
        .and_then(|l| {
            l.split('\t')
                .find_map(|f| f.strip_prefix("ID:"))
                .map(str::to_owned)
        })
        .unwrap()
}

#[cfg(test)]
mod tests {
    /// Meaningful in an optimized build (`cargo test --release`), where the
    /// sum is vectorized; see [`super::quality_sum_selfcheck`].
    #[test]
    fn quality_sum_matches_a_plain_loop() {
        assert_eq!(super::quality_sum_selfcheck(), Ok(300));
    }

    fn select_in_one_pass(
        mut pairs: Vec<ReadEnds>,
        mut frags: Vec<ReadEnds>,
        n_records: usize,
    ) -> Selection {
        let mut sel = Selection {
            duplicate: vec![false; n_records],
            hist: Default::default(),
            optical: 0,
        };
        // `ReadEnds::cmp` is a total order (it ends in record indices), so any
        // sort gives the same sequence.
        pairs.par_sort_unstable_by(ReadEnds::cmp);
        frags.par_sort_unstable_by(ReadEnds::cmp);
        for chunk in pairs.chunk_by(|a, b| a.same_pair_key(b)) {
            if chunk.len() == 1 {
                // addSingletonToCount
                *sel.hist.all.entry(1).or_default() += 1;
                *sel.hist.non_optical.entry(1).or_default() += 1;
            }
            if chunk.len() > 1 {
                let best = best_of(chunk);
                // trackOpticalDuplicates, then trackDuplicateCounts.
                let locs: Vec<optical::Location> = chunk.iter().map(|e| e.loc).collect();
                let orients: Vec<u8> = chunk.iter().map(|e| e.orientation_opt).collect();
                let n_opt =
                    optical::track_optical_duplicates(&locs, &orients, best).unwrap_or_else(|| {
                        panic!("Picard: unexpected orientation in an FR/RF duplicate set")
                    }) as u64;
                let len = chunk.len() as u64;
                sel.optical += n_opt;
                *sel.hist.all.entry(len).or_default() += 1;
                if len - n_opt > 0 {
                    *sel.hist.non_optical.entry(len - n_opt).or_default() += 1;
                }
                if n_opt > 0 {
                    *sel.hist.optical.entry(n_opt + 1).or_default() += 1;
                }
                for (i, e) in chunk.iter().enumerate() {
                    if i != best {
                        sel.duplicate[e.r1_index as usize] = true;
                        sel.duplicate[e.r2_index as usize] = true;
                    }
                }
            }
        }
        for chunk in frags.chunk_by(|a, b| a.same_fragment_key(b)) {
            let contains_pairs = chunk.iter().any(ReadEnds::is_paired);
            let contains_frags = chunk.iter().any(|e| !e.is_paired());
            if chunk.len() <= 1 || !contains_frags {
                continue;
            }
            if contains_pairs {
                for e in chunk.iter().filter(|e| !e.is_paired()) {
                    sel.duplicate[e.r1_index as usize] = true;
                }
            } else {
                let best = best_of(chunk);
                for (i, e) in chunk.iter().enumerate() {
                    if i != best {
                        sel.duplicate[e.r1_index as usize] = true;
                    }
                }
            }
        }
        sel
    }

    #[test]
    fn selection_in_parts_matches_one_pass() {
        let mut state = 5u64;
        let mut below = |n: u64| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) % n
        };
        for round in 0..200 {
            let places = 1 + below(300);
            // All fragments without mates, none, or a few.
            let alone = [0, 1, 20, 100][round % 4];
            let mut end = |index: u64, paired: bool| ReadEnds {
                library: 1 + below(2) as i16,
                r1_ref: below(3) as i32,
                r1_coord: below(places) as i32,
                orientation: if paired { [FR, RF][below(2) as usize] } else { below(2) as u8 },
                r2_ref: if paired { below(2) as i32 } else { -1 },
                r2_coord: if paired { below(3) as i32 } else { -1 },
                r1_index: index as i64,
                r2_index: if paired { index as i64 + 1 } else { -1 },
                score: below(4) as i16,
                loc: optical::Location {
                    read_group: 0,
                    tile: below(2) as i16,
                    x: below(300) as i32,
                    y: below(300) as i32,
                },
                first_of_pair: below(2) == 0,
                orientation_opt: [FR, RF][below(2) as usize],
            };
            let n = 2_000;
            let pairs: Vec<_> = (0..n / 2).map(|i| end(2 * i, true)).collect();
            let frags: Vec<_> = (0..n)
                .map(|i| {
                    let frag = end(i, true);
                    let alone = i * 37 % 100 < alone;
                    let r2_ref = if alone { -1 } else { 0 };
                    ReadEnds { orientation: (i % 2) as u8, r2_ref, ..frag }
                })
                .collect();
            let want = select_in_one_pass(pairs.clone(), frags.clone(), n as usize);
            let got = select_duplicates(Ends::new(pairs, frags), n as usize);
            assert_eq!(got.duplicate, want.duplicate);
            assert_eq!((got.hist, got.optical), (want.hist, want.optical));
            assert!(want.duplicate.contains(&true) && want.duplicate.contains(&false));
        }
    }

    #[test]
    fn classified_records_report_errors_by_their_final_number() {
        let record = |flag: u16| {
            // A paired record at the start of the first contig, named "a", without tags.
            let mut raw = vec![0u8; 32];
            raw[8] = 2;
            raw[14..16].copy_from_slice(&flag.to_le_bytes());
            raw.extend(b"a\0");
            raw
        };
        let header = Header { text: b"@RG\tID:rg\tLB:lib\n".to_vec(), refs: Vec::new() };
        let mut finder = DuplicateFinder::with_header(header, MarkdupCompat::default());
        let (classifier, mut batch) = (finder.classifier(), Classified::default());
        for _ in 0..3 {
            classifier.classify(&record(0x900), &mut batch);
        }
        finder.add_classified(std::slice::from_mut(&mut batch)).unwrap();
        batch.clear();
        for flag in [0x900, 0x1, 0x1] {
            classifier.classify(&record(flag), &mut batch);
        }
        let error = finder.add_classified(std::slice::from_mut(&mut batch)).unwrap_err().to_string();
        assert!(error.contains("record 4 "), "{error}");
    }

    #[test]
    fn pending_mates_pair_by_read_group_and_name_through_collisions() {
        let end = |i: i64| ReadEnds {
            library: 1,
            r1_ref: 0,
            r1_coord: 1,
            orientation: FR,
            r2_ref: 0,
            r2_coord: 5,
            r1_index: i,
            r2_index: i + 1,
            score: 1,
            loc: optical::Location::NONE,
            first_of_pair: true,
            orientation_opt: 255,
        };
        let mut p = PendingMates::default();
        assert!(p.take_or_insert(Some(b"rg1"), b"a", end(1)).is_none());
        assert!(p.take_or_insert(Some(b"rg2"), b"a", end(2)).is_none());
        // Missing RG (`None`) stays distinct from an empty RG (`Some(b"")`).
        assert!(p.take_or_insert(None, b"a", end(7)).is_none());
        assert!(p.take_or_insert(Some(b""), b"a", end(8)).is_none());
        // Force a hash collision: occupy "b"'s slot with another name.
        let mut h = FxHasher(0);
        std::hash::Hasher::write(&mut h, b"b");
        let key = std::hash::Hasher::finish(&h);
        p.by_hash.insert(key, (0, b"zzz"[..].into(), end(9)));
        assert!(p.take_or_insert(Some(b"rg1"), b"b", end(3)).is_none());
        assert_eq!(p.overflow.len(), 1);
        assert_eq!(
            p.take_or_insert(Some(b"rg1"), b"b", end(4))
                .unwrap()
                .r1_index,
            3
        );
        assert_eq!(
            p.take_or_insert(Some(b"rg2"), b"a", end(5))
                .unwrap()
                .r1_index,
            2
        );
        assert_eq!(
            p.take_or_insert(Some(b"rg1"), b"a", end(6))
                .unwrap()
                .r1_index,
            1
        );
        assert_eq!(p.take_or_insert(None, b"a", end(10)).unwrap().r1_index, 7);
        assert_eq!(
            p.take_or_insert(Some(b""), b"a", end(11)).unwrap().r1_index,
            8
        );
        assert!(p.overflow.is_empty());
    }

    #[test]
    fn sharded_pairing_matches_serial_across_batches_and_odd_counts() {
        let mut keys = Vec::new();
        for rg in 0..3 {
            for name in 0..19 {
                // Reuse names across RGs; include singletons and 3+ occurrences.
                for _ in 0..1 + (rg + name) % 7 {
                    keys.push((
                        format!("rg{rg}").into_bytes(),
                        format!("read{name}").into_bytes(),
                    ));
                }
            }
        }
        let mut seed = 123456789u64;
        for i in (1..keys.len()).rev() {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            keys.swap(i, seed as usize % (i + 1));
        }
        let frags: Vec<_> = (0..keys.len())
            .map(|i| ReadEnds {
                library: (i % 3) as i16,
                r1_ref: (i % 2) as i32,
                r1_coord: (i % 5) as i32,
                orientation: if i % 2 == 0 { F } else { R },
                r2_ref: if i % 11 == 0 { -1 } else { 0 },
                r2_coord: -1,
                r1_index: i as i64,
                r2_index: -1,
                score: (i * 127) as i16,
                loc: optical::Location {
                    read_group: (i % 3) as i16,
                    tile: (i % 7) as i16,
                    x: i as i32,
                    y: -(i as i32),
                },
                first_of_pair: i % 3 == 0,
                orientation_opt: 255,
            })
            .collect();
        let mut serial = PendingMates::default();
        let mut want_pairs = Vec::new();
        for ((rg, name), frag) in keys.iter().zip(&frags) {
            if !frag.is_paired() {
                continue;
            }
            if let Some(first) = serial.take_or_insert(Some(rg), name, *frag) {
                want_pairs.push(join_mates(first, frag));
            }
        }
        let waiting = |p: &PendingMates| {
            p.by_hash
                .values()
                .map(|(rg, name, frag)| {
                    ((p.read_groups[*rg as usize].clone(), name.to_vec()), *frag)
                })
                .chain(p.overflow.iter().map(|((rg, name), frag)| {
                    ((p.read_groups[*rg as usize].clone(), name.clone()), *frag)
                }))
                .collect::<HashMap<_, _>>()
        };
        let want_pending = waiting(&serial);
        assert!(!want_pending.is_empty());
        let want = Ends::new(want_pairs, frags.clone());
        let sorted = |ends: Ends| {
            let (mut alone, mut mated) = (ends.alone.concat(), ends.mated.concat());
            let mut pairs = ends.pairs.concat();
            alone.sort_unstable_by(ReadEnds::cmp);
            pairs.sort_unstable_by(ReadEnds::cmp);
            mated.sort_unstable();
            (pairs, alone, mated)
        };
        let want = sorted(want);
        assert!(!want.1.is_empty());

        for workers in [1, 2, 3, 4] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap();
            pool.install(|| {
                for batch_size in [1, 7, 64, keys.len()] {
                    let batches: Vec<_> = (0..keys.len())
                        .step_by(batch_size)
                        .map(|start| {
                            let (mut records, mut routes) = (Vec::new(), Routes::default());
                            for i in start..(start + batch_size).min(keys.len()) {
                                let (rg, name) = &keys[i];
                                records.push(Ok(if frags[i].is_paired() {
                                    Pass1::Paired(
                                        frags[i],
                                        Some(0..rg.len()),
                                        rg.len()..rg.len() + name.len(),
                                        mate_shard_hash(Some(rg), name),
                                    )
                                } else {
                                    Pass1::Frag(frags[i])
                                }));
                                let shards = mate_shards(workers);
                                routes.push(i - start, &records[i - start], shards);
                            }
                            assert!(routes.stop.is_none());
                            (start, records, routes)
                        })
                        .collect();
                    let bytes: Vec<_> =
                        keys.iter().map(|(rg, name)| [&rg[..], &name[..]].concat()).collect();
                    let mut sharded = ShardedPendingMates::new(workers);
                    for batches in batches.chunks(3) {
                        let bytes = &bytes;
                        let record: Vec<_> = batches
                            .iter()
                            .map(|&(start, ..)| move |i: usize| bytes[start + i].as_slice())
                            .collect();
                        let routed: Vec<_> = batches
                            .iter()
                            .zip(&record)
                            .map(|((_, records, routes), record)| {
                                Routed { records, routes, base: 0, record }
                            })
                            .collect();
                        sharded.add(&routed);
                    }
                    let got_pending: HashMap<_, _> = sharded
                        .shards
                        .iter()
                        .flat_map(|shard| waiting(&shard.pending))
                        .collect();
                    assert_eq!(got_pending, want_pending);
                    assert_eq!(sorted(sharded.into_ends()), want);
                }
            });
        }
    }

    #[test]
    fn the_search_stops_at_the_first_unplaced_record_or_error() {
        let set = pair_set(0, b"before-stop", 30);
        let want = build_read_ends(&set, &set.header, 1, MarkdupCompat::Gatk4620).unwrap();
        let finder = || DuplicateFinder::with_header(set.header.clone(), MarkdupCompat::Gatk4620);
        let unplaced = {
            let mut raw = vec![0u8; 32];
            raw[..4].copy_from_slice(&(-1i32).to_le_bytes());
            raw[8] = 2;
            raw.extend(b"u\0");
            raw
        };
        let invalid: &[u8] = &[];
        let n = set.len();
        for grouped in [false, true] {
            let add = |finder: &mut DuplicateFinder, records: &[&[u8]]| {
                if !grouped {
                    return finder.add(records.len(), |i| records[i]);
                }
                let classifier = finder.classifier();
                let batch = |records: &[&[u8]]| {
                    let mut batch = Classified::default();
                    records.iter().for_each(|raw| classifier.classify(raw, &mut batch));
                    batch
                };
                finder.add_classified(&mut records.chunks(7).map(batch).collect::<Vec<_>>())
            };
            let mut records: Vec<&[u8]> = (0..n).map(|i| set.record(i)).collect();
            records.extend([&unplaced[..], set.record(0), invalid]);
            let mut stopped = finder();
            add(&mut stopped, &records).unwrap();
            add(&mut stopped, &[invalid]).unwrap();
            assert_eq!(stopped.records, n + 4);
            let ends = stopped.pending.into_ends();
            let mut pairs = ends.pairs.concat();
            pairs.sort_unstable_by(ReadEnds::cmp);
            let mut want_pairs = want.pairs.concat();
            want_pairs.sort_unstable_by(ReadEnds::cmp);
            assert_eq!(pairs, want_pairs);
            assert_eq!(ends.alone.concat(), want.alone.concat());
            assert_eq!(ends.mated.concat().len(), want.mated.concat().len());

            records[n..].copy_from_slice(&[invalid, &unplaced, invalid]);
            let mut failed = finder();
            assert!(add(&mut failed, &records).is_err());
            let again = add(&mut failed, &records[..1]).unwrap_err().to_string();
            assert!(again.contains("already failed"), "{again}");
        }
    }

    use super::*;
    use bmb_io::bam::Reference;

    fn test_header(chunk: usize) -> Header {
        Header {
            text: format!(
                "@HD\tVN:1.5\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n\
                 @RG\tID:L1\tSM:sample\tLB:lib\n\
                 @PG\tID:bmb-align\tPN:bmb-align\tCL:chunk {chunk}\n"
            )
            .into_bytes(),
            refs: vec![Reference {
                name: b"chr1".to_vec(),
                len: 1000,
            }],
        }
    }

    fn pair_set(chunk: usize, name: &[u8], qual: u8) -> RecordSet {
        let make = |first: bool| Record {
            ref_id: 0,
            pos: if first { 99 } else { 199 },
            mapq: 60,
            flag: if first { 0x41 } else { 0x91 },
            next_ref_id: 0,
            next_pos: if first { 199 } else { 99 },
            tlen: if first { 110 } else { -110 },
            read_name: name.to_vec(),
            cigar: vec![10 << 4],
            seq: vec![b'A'; 10],
            qual: vec![qual; 10],
            tags: vec![(*b"RG", Value::String(b"L1".to_vec()))],
        };
        let mut records = Vec::new();
        let mut raw = Vec::new();
        for rec in [make(true), make(false)] {
            raw.clear();
            rec.encode(BinRule::Sam, &mut raw).unwrap();
            records.extend_from_slice(&(raw.len() as i32).to_le_bytes());
            records.extend_from_slice(&raw);
        }
        RecordSet::from_parts(test_header(chunk), &records).unwrap()
    }

    fn synthetic_sets() -> Vec<RecordSet> {
        vec![pair_set(0, b"first", 30), pair_set(1, b"second", 30)]
    }

    fn temp_metrics(label: &str) -> PathBuf {
        static NEXT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let n = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        std::env::temp_dir().join(format!(
            "bmb-markdup-{label}-{}-{n}.metrics",
            std::process::id()
        ))
    }

    #[test]
    fn unclipped_coordinates() {
        // POS=1000 CIGAR=5S146M forward -> 995; POS=1000 3H140M8S reverse -> 1147 (spec §2.2).
        assert_eq!(unclipped_start(1000, &[(5 << 4) | 4, 146 << 4]), 995);
        assert_eq!(
            unclipped_end(1000, &[(3 << 4) | 5, 140 << 4, (8 << 4) | 4]),
            1147
        );
    }

    /// A record of `bases` bases at `pos`, with `aux` as its tags.
    fn raw_record(pos: i32, cigar: &[u32], packed: &[u8], quals: &[u8], aux: &[u8]) -> Vec<u8> {
        let mut raw = Vec::new();
        raw.extend(3i32.to_le_bytes());
        raw.extend(pos.to_le_bytes());
        raw.extend([6, 60, 0xaa, 0xbb]);
        raw.extend((cigar.len() as u16).to_le_bytes());
        raw.extend((0x400u16 | 0x63).to_le_bytes());
        raw.extend((quals.len() as u32).to_le_bytes());
        for field in [3i32, pos + 100, -250] {
            raw.extend(field.to_le_bytes());
        }
        raw.extend(b"read1\0");
        raw.extend(cigar.iter().flat_map(|op| op.to_le_bytes()));
        raw.extend(packed);
        raw.extend(quals);
        raw.extend(aux);
        raw
    }

    #[test]
    fn records_are_rewritten_the_same_without_decoding() {
        let mut seed = 7u64;
        let mut random = |n: usize| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) as usize % n
        };
        let names = [
            b"NH", b"HI", b"AS", b"nM", b"NM", b"MD", b"jM", b"MC", b"RG", b"PG", b"DT", b"XS",
        ];
        let mut direct = 0;
        for round in 0..20_000 {
            let bases = random(9);
            let packed: Vec<u8> = (0..bases.div_ceil(2)).map(|_| random(256) as u8).collect();
            let quals: Vec<u8> =
                (0..bases).map(|_| if random(40) == 0 { 0xff } else { random(42) as u8 }).collect();
            let cigar: Vec<u32> =
                (0..random(4)).map(|_| (random(40_000) << 4 | random(9)) as u32).collect();
            let mut aux = Vec::new();
            for _ in 0..random(if round % 50 == 0 { 40 } else { 9 }) {
                if random(3) == 0 {
                    aux.extend([b'A' + random(26) as u8, b'A' + random(26) as u8]);
                } else {
                    aux.extend(names[random(names.len())]);
                }
                let types = if random(30) == 0 { 11 } else { 10 };
                let (ty, len) = [
                    (b'c', 1), (b'C', 1), (b's', 2), (b'S', 2), (b'i', 4), (b'I', 4), (b'f', 4),
                    (b'A', 1), (b'Z', 0), (b'B', 0), (b'H', 0),
                ][random(types)];
                aux.push(ty);
                match ty {
                    b'Z' | b'H' => {
                        aux.extend((0..random(6)).map(|_| b'!' + random(90) as u8));
                        aux.push(0);
                    }
                    b'B' => {
                        let (sub, width) =
                            [(b'c', 1), (b'S', 2), (b'i', 4), (b'f', 4)][random(4)];
                        let n = random(4);
                        aux.push(sub);
                        aux.extend((n as u32).to_le_bytes());
                        aux.extend((0..n * width).map(|_| random(256) as u8));
                    }
                    // Small values in wide types, and values at either end.
                    _ => {
                        let value = random(1 << 31) as u32 >> random(32);
                        let value = if random(2) == 0 { value } else { !value };
                        aux.extend(&value.to_le_bytes()[..len]);
                    }
                }
            }
            if random(50) == 0 {
                aux.truncate(random(aux.len() + 1));
            }
            let pos = if random(20) == 0 { -1 } else { random(1 << 28) as i32 };
            let raw = raw_record(pos, &cigar, &packed, &quals, &aux);
            let duplicate = random(2) == 0;
            let mut want = Vec::new();
            let decoded = rewrite_decoded(&raw, duplicate, b"MarkDuplicates", &mut want);
            let mut got = vec![9];
            if rewrite_undecoded(&raw, duplicate, b"MarkDuplicates", &mut got).is_some() {
                assert!(decoded.is_ok(), "{raw:?}");
                assert_eq!(got[1..], want, "{raw:?}");
                direct += 1;
            }
            let mut got = vec![9];
            let rewritten = rewrite_record(&raw, duplicate, b"MarkDuplicates", &mut got);
            assert_eq!(rewritten.is_ok(), decoded.is_ok());
            if decoded.is_ok() {
                assert_eq!(got[1..5], (want.len() as i32).to_le_bytes());
                assert_eq!(got[5..], want);
            }
        }
        assert!(direct > 8_000, "{direct}");
    }

    #[test]
    fn integer_types_follow_htsjdk() {
        let cases = [
            (0, 'c'),
            (127, 'c'),
            (128, 'C'),
            (255, 'C'),
            (256, 's'),
            (32767, 's'),
            (32768, 'S'),
            (65535, 'S'),
            (65536, 'i'),
            (-1, 'c'),
            (-128, 'c'),
            (-129, 's'),
            (-32768, 's'),
            (-32769, 'i'),
        ];
        for (v, want) in cases {
            let got = match integer_type(v) {
                IntType::I8 => 'c',
                IntType::U8 => 'C',
                IntType::I16 => 's',
                IntType::U16 => 'S',
                IntType::I32 => 'i',
                IntType::U32 => 'I',
            };
            assert_eq!(got, want, "value {v}");
        }
    }

    #[test]
    fn tag_keys_order_like_htsjdk() {
        let mut tags: Vec<[u8; 2]> = vec![
            *b"NM", *b"MD", *b"MC", *b"AS", *b"XS", *b"RG", *b"PG", *b"SA", *b"XA", *b"MQ",
        ];
        tags.sort_by_key(tag_key);
        assert_eq!(
            tags,
            [
                *b"SA", *b"XA", *b"MC", *b"MD", *b"PG", *b"RG", *b"NM", *b"MQ", *b"AS", *b"XS"
            ]
        );
    }

    #[test]
    #[cfg_attr(
        feature = "fault-tiebreak",
        ignore = "the fault build changes this on purpose"
    )]
    fn best_is_first_strict_maximum() {
        let e = |score, idx| ReadEnds {
            library: 1,
            r1_ref: 0,
            r1_coord: 1,
            orientation: FR,
            r2_ref: 0,
            r2_coord: 5,
            r1_index: idx,
            r2_index: idx + 1,
            score,
            loc: optical::Location::NONE,
            first_of_pair: true,
            orientation_opt: 255,
        };
        assert_eq!(best_of(&[e(5, 0), e(9, 2), e(9, 4)]), 1);
        assert_eq!(best_of(&[e(-3, 0), e(-5, 2)]), 0);
    }

    #[test]
    fn streamed_files_match_in_memory() {
        let one_metrics = temp_metrics("one-mem");
        let file_metrics = temp_metrics("files");
        let dir = std::env::temp_dir().join(format!("bmb-markdup-files-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let sets = synthetic_sets();
        let inputs: Vec<PathBuf> = sets
            .iter()
            .enumerate()
            .map(|(i, set)| {
                let path = dir.join(format!("{i}.bam"));
                set.write(&path, 1).unwrap();
                path
            })
            .collect();
        let opts = |metrics, inputs, output| Options {
            inputs,
            output,
            metrics,
            pg_version: "Version:test".into(),
            pg_command_line: "bmb test".into(),
            threads: 2,
        };
        let (one, one_summary) =
            mark_sets(sets, &opts(one_metrics.clone(), Vec::new(), PathBuf::new())).unwrap();
        let md = dir.join("md.bam");
        let file_summary = mark_files(&opts(file_metrics.clone(), inputs, md.clone())).unwrap();
        let streamed = RecordSet::load(&md, 1).unwrap();
        assert_eq!(one_summary, file_summary);
        assert_eq!(one.header, streamed.header);
        assert_eq!(one.len(), streamed.len());
        for i in 0..one.len() {
            assert_eq!(one.record(i), streamed.record(i), "record {i}");
        }
        assert_eq!(
            std::fs::read(&one_metrics).unwrap(),
            std::fs::read(&file_metrics).unwrap()
        );
        std::fs::remove_dir_all(dir).unwrap();
        std::fs::remove_file(one_metrics).unwrap();
        std::fs::remove_file(file_metrics).unwrap();
    }

    #[test]
    #[cfg_attr(
        feature = "fault-tiebreak",
        ignore = "the fault build changes tie-breaks on purpose"
    )]
    fn overlap_matches_one_shot_across_chunks() {
        let one_metrics = temp_metrics("one");
        let overlap_metrics = temp_metrics("overlap");
        let opts = |metrics| Options {
            inputs: Vec::new(),
            output: PathBuf::new(),
            metrics,
            pg_version: "Version:test".into(),
            pg_command_line: "bmb test".into(),
            threads: 2,
        };
        let one_opts = opts(one_metrics.clone());
        let overlap_opts = opts(overlap_metrics.clone());
        let (one, one_summary) = mark_sets(synthetic_sets(), &one_opts).unwrap();

        let overlap_sets = synthetic_sets();
        let headers = overlap_sets.iter().map(|s| s.header.clone()).collect();
        let plan = OverlapPlan::new(headers, &overlap_opts).unwrap();
        let prepared = overlap_sets
            .into_iter()
            .enumerate()
            .map(|(i, set)| plan.prepare_set(i, set, 2).unwrap())
            .collect();
        let (overlap, overlap_summary) = plan.finish(prepared, &overlap_opts).unwrap();

        assert_eq!(one_summary, overlap_summary);
        assert_eq!(one.header, overlap.header);
        assert_eq!(one.len(), overlap.len());
        for i in 0..one.len() {
            assert_eq!(one.record(i), overlap.record(i), "record {i}");
        }
        assert_eq!(
            RecordView::new(overlap.record(0)).unwrap().flag() & 0x400,
            0
        );
        assert_ne!(
            RecordView::new(overlap.record(1)).unwrap().flag() & 0x400,
            0
        );
        assert_eq!(
            std::fs::read(&one_metrics).unwrap(),
            std::fs::read(&overlap_metrics).unwrap()
        );
        std::fs::remove_file(one_metrics).unwrap();
        std::fs::remove_file(overlap_metrics).unwrap();
    }

    type PairSpec<'a> = (&'a [u8], Option<&'a [u8]>, u8);

    fn clone_record_set(set: &RecordSet) -> RecordSet {
        let mut records = Vec::new();
        for i in 0..set.len() {
            let rec = set.record(i);
            records.extend_from_slice(&(rec.len() as i32).to_le_bytes());
            records.extend_from_slice(rec);
        }
        RecordSet::from_parts(set.header.clone(), &records).unwrap()
    }

    fn custom_pair_records(pairs: &[PairSpec<'_>], header: Header) -> RecordSet {
        let mut recs = Vec::new();
        for &(name, rg, qual) in pairs {
            for first in [true, false] {
                let mut tags = Vec::new();
                if let Some(rg) = rg {
                    tags.push((*b"RG", Value::String(rg.to_vec())));
                }
                recs.push(Record {
                    ref_id: 0,
                    pos: if first { 99 } else { 199 },
                    mapq: 60,
                    flag: if first { 0x41 } else { 0x91 },
                    next_ref_id: 0,
                    next_pos: if first { 199 } else { 99 },
                    tlen: if first { 110 } else { -110 },
                    read_name: name.to_vec(),
                    cigar: vec![10 << 4],
                    seq: vec![b'A'; 10],
                    qual: vec![qual; 10],
                    tags,
                });
            }
        }
        recs.sort_by_key(|r| (r.pos, r.read_name.clone()));
        let mut records = Vec::new();
        let mut raw = Vec::new();
        for rec in &recs {
            raw.clear();
            rec.encode(BinRule::Sam, &mut raw).unwrap();
            records.extend_from_slice(&(raw.len() as i32).to_le_bytes());
            records.extend_from_slice(&raw);
        }
        RecordSet::from_parts(header, &records).unwrap()
    }

    #[test]
    #[cfg_attr(
        feature = "fault-tiebreak",
        ignore = "the fault build changes tie-breaks on purpose"
    )]
    fn gatk_4_6_wraps_i16_while_picard_3_5_keeps_i32_optical_coords() {
        let header = Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n\
                    @SQ\tSN:chr1\tLN:1000\n\
                    @RG\tID:L1\tSM:sample\tLB:lib\n\
                    @PG\tID:STAR\tPN:STAR\tVN:2.7.11b\n\
                    @PG\tID:samtools\tPN:samtools\tPP:STAR\tVN:1.24\n"
                .to_vec(),
            refs: vec![Reference {
                name: b"chr1".to_vec(),
                len: 1000,
            }],
        };
        // Two duplicate pairs with equal base quality scores and NovaSeq y
        // coordinates straddling the i16 wrap boundary (32767 vs 32768).
        let pairs: &[PairSpec<'_>] = &[
            (b"A00744:46:FC:1:1101:1000:32767", Some(b"L1"), 30),
            (b"A00744:46:FC:1:1101:1000:32768", Some(b"L1"), 30),
        ];
        let set_gatk = custom_pair_records(pairs, header.clone());
        let set_picard = custom_pair_records(pairs, header);

        let gatk_metrics = temp_metrics("gatk-i16");
        let picard_metrics = temp_metrics("picard-i32");
        let make_opts = |metrics, ver: &str| Options {
            inputs: Vec::new(),
            output: PathBuf::new(),
            metrics,
            pg_version: ver.into(),
            pg_command_line: "MarkDuplicates".into(),
            threads: 2,
        };

        // GATK 4.6.2.0 default: y=32768 wraps to -32768 -> NOT optical duplicate,
        // and tie-break keeps y=32768 (-32768 < 32767).
        let (gatk_out, gatk_m) = mark_sets(
            vec![set_gatk],
            &make_opts(
                gatk_metrics.clone(),
                MarkdupCompat::Gatk4620.default_pg_version(),
            ),
        )
        .unwrap();
        assert_eq!(gatk_m.read_pair_duplicates, 1);
        assert_eq!(gatk_m.read_pair_optical_duplicates, 0);
        let gatk_hd = String::from_utf8_lossy(&gatk_out.header.text);
        assert!(gatk_hd.starts_with("@HD\tVN:1.6\tSO:coordinate\n"));
        // Record 0 is y=32767 (marked dup), Record 1 is y=32768 (kept).
        assert_ne!(
            RecordView::new(gatk_out.record(0)).unwrap().flag() & 0x400,
            0
        );
        assert_eq!(
            RecordView::new(gatk_out.record(1)).unwrap().flag() & 0x400,
            0
        );

        // Picard 3.5.0: y=32768 stays 32768 -> 1 px apart -> optical duplicate,
        // and tie-break keeps y=32767 (32767 < 32768). Single-input @HD omits GO:none.
        let (picard_out, picard_m) = mark_sets_with_compat(
            vec![set_picard],
            &make_opts(
                picard_metrics.clone(),
                MarkdupCompat::Picard350.default_pg_version(),
            ),
            MarkdupCompat::Picard350,
        )
        .unwrap();
        assert_eq!(picard_m.read_pair_duplicates, 1);
        assert_eq!(picard_m.read_pair_optical_duplicates, 1);
        let picard_hd = String::from_utf8_lossy(&picard_out.header.text);
        assert!(picard_hd.starts_with("@HD\tVN:1.6\tSO:coordinate\n"));
        assert!(picard_hd.contains("@PG\tID:MarkDuplicates\tVN:Version:3.5.0\t"));
        assert_eq!(
            RecordView::new(picard_out.record(0)).unwrap().flag() & 0x400,
            0
        );
        assert_ne!(
            RecordView::new(picard_out.record(1)).unwrap().flag() & 0x400,
            0
        );

        std::fs::remove_file(gatk_metrics).unwrap();
        std::fs::remove_file(picard_metrics).unwrap();
    }

    #[test]
    fn picard_3_5_rejects_paired_records_without_read_group() {
        assert_picard_rejects_paired_read_group(None, "has no RG tag", "no-rg");
    }

    #[test]
    fn picard_3_5_rejects_paired_records_with_read_group_absent_from_header() {
        assert_picard_rejects_paired_read_group(Some(b"undeclared"), "absent from the header", "unlisted-rg");
    }

    fn assert_picard_rejects_paired_read_group(rg: Option<&[u8]>, message: &str, label: &str) {
        let header = Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n\
                    @PG\tID:STAR\tPN:STAR\tVN:2.7.11b\n"
                .to_vec(),
            refs: vec![Reference {
                name: b"chr1".to_vec(),
                len: 1000,
            }],
        };
        let pairs: &[PairSpec<'_>] = &[(b"read_a", rg, 35), (b"read_b", rg, 25)];
        let set = custom_pair_records(pairs, header);

        let dir = std::env::temp_dir().join(format!("bmb-markdup-{label}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let in_bam = dir.join("in.bam");
        let out_bam = dir.join("out.bam");
        set.write(&in_bam, 1).unwrap();

        let metrics_mem = dir.join("memory.metrics");
        let metrics_file = dir.join("file.metrics");
        let opts_mem = Options {
            inputs: vec![in_bam.clone()],
            output: PathBuf::new(),
            metrics: metrics_mem.clone(),
            pg_version: "Version:3.5.0".into(),
            pg_command_line: "MarkDuplicates".into(),
            threads: 2,
        };
        let opts_file = Options {
            inputs: vec![in_bam.clone()],
            output: out_bam.clone(),
            metrics: metrics_file.clone(),
            pg_version: "Version:3.5.0".into(),
            pg_command_line: "MarkDuplicates".into(),
            threads: 2,
        };

        if rg.is_none() {
            // GATK 4.6.2.0 also rejects paired records without an RG tag.
            assert!(mark_sets(vec![clone_record_set(&set)], &opts_mem).is_err());
            assert!(mark_files(&opts_file).is_err());
        }

        let err = mark_sets_with_compat(vec![set], &opts_mem, MarkdupCompat::Picard350)
            .err()
            .unwrap();
        assert!(err.to_string().contains(message));
        let err = mark_files_compat(&opts_file, MarkdupCompat::Picard350).unwrap_err();
        assert!(err.to_string().contains(message));

        std::fs::remove_dir_all(dir).unwrap();
    }
}
