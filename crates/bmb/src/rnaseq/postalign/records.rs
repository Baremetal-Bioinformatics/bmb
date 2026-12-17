//! The aligner's records, sorted by coordinate: in memory, or as shards sorted and written
//! behind the aligner, then merged in independent ranges.

use std::cmp::Reverse;
use std::collections::{BinaryHeap, VecDeque, binary_heap::PeekMut};
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::thread::{self, JoinHandle};

use bmb_io::bam::{self, RecordView};
use rayon::prelude::*;

/// Shards written at a time. Each holds up to `limit` bytes of records, so this also
/// bounds the memory they add.
const SHARD_WRITERS: usize = 3;

/// Records from one sample of a shard to the next.
const SAMPLE_RECORDS: usize = 128;

/// Record bytes in a range of the merge, give or take a sample from each shard.
const RANGE_BYTES: u64 = 32 << 20;

/// Records in a range of those in memory.
const RANGE_RECORDS: usize = 1 << 16;

/// Records in their original order, each with its `block_size`, in the buffers they were
/// encoded in.
#[derive(Default)]
pub(in crate::rnaseq) struct Chunks {
    chunks: Vec<Vec<u8>>,
    bytes: usize,
}

impl Chunks {
    pub(in crate::rnaseq) fn push(&mut self, chunk: Vec<u8>) -> io::Result<()> {
        self.push_limited(chunk, u32::MAX as usize)
    }

    /// Add a chunk, in parts of at most `limit` bytes if it is longer: [`Sorted`] has 32-bit
    /// offsets.
    fn push_limited(&mut self, chunk: Vec<u8>, limit: usize) -> io::Result<()> {
        self.bytes += chunk.len();
        if chunk.len() <= limit {
            if !chunk.is_empty() {
                self.chunks.push(chunk);
            }
            return Ok(());
        }
        let (mut part, mut rest) = (chunk.as_slice(), chunk.as_slice());
        while !rest.is_empty() {
            let (_, after) = bam::split_record(rest)?;
            if part.len() - after.len() > limit && part.len() > rest.len() {
                let (full, left) = part.split_at(part.len() - rest.len());
                self.chunks.push(full.to_vec());
                part = left;
            }
            rest = after;
        }
        self.chunks.push(part.to_vec());
        Ok(())
    }

    /// The order samtools sorts the records in. It keeps equal ones in their original order.
    fn sort(&self, pool: &rayon::ThreadPool) -> io::Result<Vec<Sorted>> {
        pool.install(|| {
            let keys = |(chunk, bytes): (usize, &Vec<u8>)| {
                let (mut keys, mut rest) = (Vec::new(), bytes.as_slice());
                while !rest.is_empty() {
                    let at = (bytes.len() - rest.len()) as u32;
                    let (raw, after) = bam::split_record(rest)?;
                    keys.push((coordinate_key(RecordView::new(raw)?), chunk as u32, at));
                    rest = after;
                }
                Ok(keys)
            };
            let keys: Vec<_> =
                self.chunks.par_iter().enumerate().map(keys).collect::<io::Result<_>>()?;
            let mut order = keys.concat();
            order.par_sort_unstable();
            Ok(order)
        })
    }

    /// A record with its `block_size`.
    fn record(&self, &(_, chunk, at): &Sorted) -> &[u8] {
        let rest = &self.chunks[chunk as usize][at as usize..];
        let len = u32::from_le_bytes(*rest.first_chunk().expect("a record starts here"));
        &rest[..4 + len as usize]
    }
}

/// A record's coordinate, its chunk, and its offset there.
type Sorted = (u64, u32, u32);

fn coordinate_key(view: RecordView<'_>) -> u64 {
    // samtools 1.24 coordinate sort compares TID, position, then BAM_FREVERSE.
    // Casting TID takes -1 (no coordinate) after every real contig.
    (u64::from(view.ref_id() as u32) << 32)
        | (u64::from(view.pos().wrapping_add(1) as u32) << 1)
        | u64::from(view.flag() & 0x10 != 0)
}

/// The place of a record among all of them: its coordinate, then its shard, as shards
/// hold consecutive runs of the original order, then its offset there.
type Place = (u64, usize, u64);

struct Shard {
    file: File,
    len: u64,
    /// Coordinate and offset of every [`SAMPLE_RECORDS`]th record, from the first.
    samples: Vec<(u64, u64)>,
    /// The same for the last record.
    last: (u64, u64),
}

pub(in crate::rnaseq) struct Shards {
    dir: PathBuf,
    pending: Chunks,
    limit: usize,
    /// Buffers of written shards, to encode into again.
    spares: Arc<Mutex<Vec<Vec<u8>>>>,
    written: Vec<Shard>,
    writers: VecDeque<JoinHandle<io::Result<Shard>>>,
}

impl Shards {
    pub(in crate::rnaseq) fn new(dir: &Path, limit: usize) -> Self {
        Self {
            dir: dir.to_owned(),
            pending: Chunks::default(),
            limit,
            spares: Arc::default(),
            written: Vec::new(),
            writers: VecDeque::new(),
        }
    }

    /// An empty buffer for the next records.
    fn spare(&self) -> Vec<u8> {
        self.spares.lock().unwrap().pop().unwrap_or_default()
    }

    /// Add the next records, and queue a shard of those so far once they reach the limit.
    /// An error from an earlier shard's writer can surface here or in [`Self::finish`].
    fn push(&mut self, chunk: Vec<u8>, pool: &Arc<rayon::ThreadPool>) -> io::Result<()> {
        self.pending.push(chunk)?;
        if self.pending.bytes >= self.limit { self.flush(pool) } else { Ok(()) }
    }

    fn flush(&mut self, pool: &Arc<rayon::ThreadPool>) -> io::Result<()> {
        let records = std::mem::take(&mut self.pending);
        if records.chunks.is_empty() {
            return Ok(());
        }
        while self.writers.len() >= SHARD_WRITERS {
            self.wait_oldest()?;
        }
        let number = self.written.len() + self.writers.len();
        let path = self.dir.join(format!("genomic.{number}.bin"));
        let (pool, spares) = (Arc::clone(pool), Arc::clone(&self.spares));
        let writer = thread::Builder::new()
            .name("star-shard".into())
            .spawn(move || {
                let shard = Shard::write(&path, &records, &pool)?;
                let mut chunks = records.chunks;
                chunks.iter_mut().for_each(Vec::clear);
                spares.lock().unwrap().append(&mut chunks);
                Ok(shard)
            })?;
        self.writers.push_back(writer);
        Ok(())
    }

    fn wait_oldest(&mut self) -> io::Result<()> {
        if let Some(writer) = self.writers.pop_front() {
            let shard = writer
                .join()
                .unwrap_or_else(|_| Err(io::Error::other("a shard writer panicked")))?;
            self.written.push(shard);
        }
        Ok(())
    }

    /// Write the records left, and wait until every shard is on disk.
    fn finish(&mut self, pool: &Arc<rayon::ThreadPool>) -> io::Result<()> {
        self.flush(pool)?;
        while !self.writers.is_empty() {
            self.wait_oldest()?;
        }
        *self.spares.lock().unwrap() = Vec::new();
        Ok(())
    }

    /// Cut the written shards into ranges.
    fn into_ranges(mut self, range_bytes: u64) -> Ranges {
        let shards = std::mem::take(&mut self.written);
        let mut samples: Vec<(Place, u64)> = Vec::new();
        for (i, shard) in shards.iter().enumerate() {
            let ends = shard.samples.iter().skip(1).map(|sample| sample.1).chain([shard.len]);
            samples.extend(
                shard.samples.iter().zip(ends).map(|(&(key, at), end)| ((key, i, at), end - at)),
            );
        }
        samples.par_sort_unstable();
        let mut cuts = Vec::new();
        let mut bytes = range_bytes;
        for (place, len) in samples {
            if bytes >= range_bytes {
                cuts.push(place);
                bytes = 0;
            }
            bytes += len;
        }
        Ranges { shards, cuts }
    }
}

impl Drop for Shards {
    /// After an error, let the writers finish before the scratch directory goes.
    fn drop(&mut self) {
        for writer in self.writers.drain(..) {
            let _ = writer.join();
        }
    }
}

impl Shard {
    fn write(path: &Path, records: &Chunks, pool: &rayon::ThreadPool) -> io::Result<Self> {
        let order = records.sort(pool)?;
        let file = File::options().read(true).write(true).create_new(true).open(path)?;
        // The open file is all that is needed, and its space is free once that is dropped.
        fs::remove_file(path)?;
        let mut samples = Vec::with_capacity(order.len().div_ceil(SAMPLE_RECORDS));
        let mut last = (0, 0);
        let mut len = 0;
        let mut writer = BufWriter::with_capacity(1 << 20, file);
        for (n, place) in order.iter().enumerate() {
            last = (place.0, len);
            if n % SAMPLE_RECORDS == 0 {
                samples.push(last);
            }
            let record = records.record(place);
            writer.write_all(record)?;
            len += record.len() as u64;
        }
        writer.flush()?;
        let file = writer.into_inner().map_err(io::IntoInnerError::into_error)?;
        Ok(Self { file, len, samples, last })
    }
}

/// Where the aligner's records go.
pub(in crate::rnaseq) enum Records {
    Memory(Chunks),
    Spill(Shards),
}

impl Records {
    /// An empty buffer for the next records.
    pub(in crate::rnaseq) fn spare(&self) -> Vec<u8> {
        match self {
            Self::Memory(_) => Vec::new(),
            Self::Spill(shards) => shards.spare(),
        }
    }

    /// Add the next records, each with its `block_size`.
    pub(in crate::rnaseq) fn push(
        &mut self,
        chunk: Vec<u8>,
        pool: &Arc<rayon::ThreadPool>,
    ) -> io::Result<()> {
        match self {
            Self::Memory(chunks) => chunks.push(chunk),
            Self::Spill(shards) => shards.push(chunk, pool),
        }
    }

    /// All records are in.
    pub(in crate::rnaseq) fn finish(&mut self, pool: &Arc<rayon::ThreadPool>) -> io::Result<()> {
        match self {
            Self::Memory(_) => Ok(()),
            Self::Spill(shards) => shards.finish(pool),
        }
    }

    pub(super) fn sort(self, pool: &rayon::ThreadPool) -> io::Result<SortedRecords> {
        Ok(match self {
            Self::Memory(chunks) => {
                let order = chunks.sort(pool)?;
                SortedRecords::Memory(chunks, order)
            }
            Self::Spill(shards) => {
                SortedRecords::Spill(pool.install(|| shards.into_ranges(RANGE_BYTES)))
            }
        })
    }
}

/// Records in samtools' coordinate order, in ranges that threads can visit on their own.
pub(super) enum SortedRecords {
    Memory(Chunks, Vec<Sorted>),
    Spill(Ranges),
}

impl SortedRecords {
    pub(super) fn ranges(&self) -> usize {
        match self {
            Self::Memory(_, order) => order.len().div_ceil(RANGE_RECORDS),
            Self::Spill(ranges) => ranges.cuts.len(),
        }
    }

    /// Visit the records of `range` in order, without their `block_size`. `buffer` is
    /// scratch space.
    pub(super) fn visit(
        &self,
        range: usize,
        buffer: &mut Vec<u8>,
        mut visit: impl FnMut(&[u8]) -> io::Result<()>,
    ) -> io::Result<()> {
        match self {
            Self::Memory(chunks, order) => {
                let start = range * RANGE_RECORDS;
                order[start..order.len().min(start + RANGE_RECORDS)]
                    .iter()
                    .try_for_each(|place| visit(&chunks.record(place)[4..]))
            }
            Self::Spill(ranges) => ranges.merge(range, buffer, visit),
        }
    }
}

/// Every shard's records in one order, cut into ranges that merge independently.
pub(super) struct Ranges {
    shards: Vec<Shard>,
    /// The first record of each range.
    cuts: Vec<Place>,
}

impl Ranges {
    /// [`SortedRecords::visit`].
    fn merge(
        &self,
        range: usize,
        buffer: &mut Vec<u8>,
        mut visit: impl FnMut(&[u8]) -> io::Result<()>,
    ) -> io::Result<()> {
        let first = self.cuts[range];
        let end = self.cuts.get(range + 1).copied();
        // Samples bound what each shard has in the range; the records decide.
        let mut runs = Vec::with_capacity(self.shards.len());
        let mut total = 0;
        for (i, shard) in self.shards.iter().enumerate() {
            let samples = &shard.samples;
            let from = samples.partition_point(|&(key, at)| (key, i, at) <= first);
            let from = if (shard.last.0, i, shard.last.1) < first {
                shard.len // Nothing is left.
            } else {
                samples[from.saturating_sub(1)].1
            };
            let to = end.map_or(samples.len(), |end| {
                samples.partition_point(|&(key, at)| (key, i, at) < end)
            });
            let to = samples.get(to).map_or(shard.len, |sample| sample.1).max(from);
            runs.push((from, total, total + (to - from) as usize));
            total += (to - from) as usize;
        }
        if buffer.len() < total {
            buffer.resize(total, 0);
        }
        for (shard, &(from, start, stop)) in self.shards.iter().zip(&runs) {
            shard.file.read_exact_at(&mut buffer[start..stop], from)?;
        }

        // With one head per shard, equal coordinates need only the shard number.
        let mut cursors = Vec::with_capacity(runs.len());
        let mut heads = BinaryHeap::with_capacity(runs.len());
        for (i, (from, start, stop)) in runs.into_iter().enumerate() {
            let mut cursor = Cursor { rest: &buffer[start..stop], head: &[], at: from, next: from };
            while let Some(key) = cursor.advance()? {
                let place = (key, i, cursor.at);
                if place >= first {
                    if end.is_none_or(|end| place < end) {
                        heads.push(Reverse((key, i)));
                    }
                    break;
                }
            }
            cursors.push(cursor);
        }
        while let Some(mut top) = heads.peek_mut() {
            let i = top.0.1;
            let cursor = &mut cursors[i];
            visit(cursor.head)?;
            match cursor.advance()? {
                Some(key) if end.is_none_or(|end| (key, i, cursor.at) < end) => top.0.0 = key,
                _ => drop(PeekMut::pop(top)),
            }
        }
        Ok(())
    }
}

/// Reads one shard's part of a range.
struct Cursor<'a> {
    rest: &'a [u8],
    head: &'a [u8],
    /// Offsets in the shard of `head` and of the record after it.
    at: u64,
    next: u64,
}

impl Cursor<'_> {
    /// Go to the next record, and return its coordinate.
    fn advance(&mut self) -> io::Result<Option<u64>> {
        if self.rest.is_empty() {
            return Ok(None);
        }
        (self.head, self.rest) = bam::split_record(self.rest)?;
        self.at = self.next;
        self.next += 4 + self.head.len() as u64;
        Ok(Some(coordinate_key(RecordView::new(self.head)?)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A mapped record whose name is its place in the original order.
    fn record(i: usize, tid: i32, pos: i32, reverse: bool) -> Vec<u8> {
        let name = format!("{i:0width$}", width = 6 + i % 5);
        let mut raw = vec![0; 32];
        raw[..4].copy_from_slice(&tid.to_le_bytes());
        raw[4..8].copy_from_slice(&pos.to_le_bytes());
        raw[8] = name.len() as u8 + 1;
        raw[14] = if reverse { 0x10 } else { 0 };
        raw.extend_from_slice(name.as_bytes());
        raw.push(0);
        raw
    }

    #[test]
    fn records_come_back_in_one_stable_sort() {
        let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap());
        let dir = std::env::temp_dir().join(format!("bmb-shards-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let mut seed = 1u64;
        let mut random = |n: u64| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) % n
        };
        // Few coordinates make long runs of ties, within and across shards. One shard holds
        // a single record, and unplaced records go last.
        for (case, (positions, sizes)) in [
            (3, vec![900, 1, 2000, 1500]),
            (400, vec![3000, 2500]),
            (1, vec![700, 700, 700]),
            (50, vec![1]),
            (50, vec![]),
        ]
        .into_iter()
        .enumerate()
        {
            let mut shards = Shards::new(&dir, usize::MAX);
            let mut memory = Records::Memory(Chunks::default());
            let mut all: Vec<Vec<u8>> = Vec::new();
            for size in sizes {
                let mut bytes = shards.spare();
                assert!(bytes.is_empty());
                for _ in 0..size {
                    let tid = random(4) as i32 - 1;
                    let pos = if tid < 0 { -1 } else { random(positions) as i32 };
                    let raw = record(all.len(), tid, pos, random(2) == 0);
                    bam::write_raw_record(&mut bytes, &raw).unwrap();
                    all.push(raw);
                    // Several chunks to a shard.
                    if random(100) == 0 {
                        memory.push(bytes.clone(), &pool).unwrap();
                        shards.push(std::mem::take(&mut bytes), &pool).unwrap();
                    }
                }
                memory.push(bytes.clone(), &pool).unwrap();
                shards.push(bytes, &pool).unwrap();
                shards.flush(&pool).unwrap();
            }
            // A long chunk goes in as several, cut between records.
            let mut whole = Vec::new();
            all.iter().try_for_each(|raw| bam::write_raw_record(&mut whole, raw)).unwrap();
            let mut cut = Chunks::default();
            cut.push_limited(whole.clone(), 1_000).unwrap();
            assert!(cut.chunks.iter().all(|part| !part.is_empty() && part.len() <= 1_000));
            assert!(cut.chunks.concat() == whole && cut.bytes == whole.len());

            let records = all.len();
            all.sort_by_key(|raw| coordinate_key(RecordView::new(raw).unwrap()));
            let range_bytes = [1, 9_000, 40_000, u64::MAX][case % 4];
            shards.finish(&pool).unwrap();
            let ranges = shards.into_ranges(range_bytes);
            assert!(fs::read_dir(&dir).unwrap().next().is_none());
            match range_bytes {
                1 => assert!(ranges.cuts.len() * SAMPLE_RECORDS >= records),
                u64::MAX => assert!(ranges.cuts.len() <= 1),
                _ => assert!(ranges.cuts.len() > 1),
            }
            let cut = Records::Memory(cut).sort(&pool).unwrap();
            for sorted in [SortedRecords::Spill(ranges), memory.sort(&pool).unwrap(), cut] {
                let (mut merged, mut buffer) = (Vec::new(), Vec::new());
                for range in 0..sorted.ranges() {
                    let before = merged.len();
                    let visit = |raw: &[u8]| {
                        merged.push(raw.to_vec());
                        Ok(())
                    };
                    sorted.visit(range, &mut buffer, visit).unwrap();
                    assert!(merged.len() > before);
                }
                assert!(merged == all, "case {case}");
            }
        }
        fs::remove_dir(&dir).unwrap();
    }
}
