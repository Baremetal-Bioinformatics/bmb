//! Sorting more records than fit in memory: shards sorted and written behind the aligner,
//! then merged in independent ranges.

use std::cmp::Reverse;
use std::collections::{BinaryHeap, VecDeque};
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::thread::{self, JoinHandle};

use bmb_io::bam::{self, Header, RecordSet, RecordView};
use rayon::prelude::*;

use super::{coordinate_key, sort_order};

/// Shards written at a time. Each holds up to `limit` bytes of records, so this also
/// bounds the memory they add.
const SHARD_WRITERS: usize = 3;

/// Records from one sample of a shard to the next.
const SAMPLE_RECORDS: usize = 128;

/// Record bytes in a range of the merge, give or take a sample from each shard.
const RANGE_BYTES: u64 = 32 << 20;

/// The place of a record among all of them: its coordinate, then its shard, as shards
/// hold consecutive runs of the original order, then its offset there.
type Place = (u64, usize, u64);

struct Shard {
    file: File,
    len: u64,
    /// Coordinate and offset of every [`SAMPLE_RECORDS`]th record, from the first.
    samples: Vec<(u64, u64)>,
}

pub(in crate::rnaseq) struct Shards {
    dir: PathBuf,
    written: Vec<Shard>,
    writers: VecDeque<JoinHandle<io::Result<Shard>>>,
    pub(in crate::rnaseq) limit: usize,
}

impl Shards {
    pub(in crate::rnaseq) fn new(dir: &Path, limit: usize) -> Self {
        Self { dir: dir.to_owned(), written: Vec::new(), writers: VecDeque::new(), limit }
    }

    /// Queue the records in `bytes`, a header and the records after it, as the
    /// next shard, and leave only the header there. An error from an earlier
    /// shard's writer can surface here or in [`Self::wait`].
    pub(in crate::rnaseq) fn flush(
        &mut self,
        header: &Header,
        bytes: &mut Vec<u8>,
        pool: &Arc<rayon::ThreadPool>,
    ) -> io::Result<()> {
        let data = std::mem::take(bytes);
        header.write(bytes)?;
        if data.len() == bytes.len() {
            return Ok(());
        }
        while self.writers.len() >= SHARD_WRITERS {
            self.wait_oldest()?;
        }
        let number = self.written.len() + self.writers.len();
        let path = self.dir.join(format!("genomic.{number}.bin"));
        let pool = Arc::clone(pool);
        let writer = thread::Builder::new()
            .name("star-shard".into())
            .spawn(move || Shard::write(&path, data, &pool))?;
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

    /// Wait until every queued shard is on disk.
    pub(in crate::rnaseq) fn wait(&mut self) -> io::Result<()> {
        while !self.writers.is_empty() {
            self.wait_oldest()?;
        }
        Ok(())
    }

    pub(super) fn into_ranges(self) -> io::Result<Ranges> {
        self.cut(RANGE_BYTES)
    }

    fn cut(mut self, range_bytes: u64) -> io::Result<Ranges> {
        self.wait()?;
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
        Ok(Ranges { shards, cuts })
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
    fn write(path: &Path, data: Vec<u8>, pool: &rayon::ThreadPool) -> io::Result<Self> {
        let set = RecordSet::from_stream(data)?;
        let order = sort_order(&set, pool)?;
        let file = File::options().read(true).write(true).create_new(true).open(path)?;
        // The open file is all that is needed, and its space is free once that is dropped.
        fs::remove_file(path)?;
        let mut samples = Vec::with_capacity(order.len().div_ceil(SAMPLE_RECORDS));
        let mut len = 0;
        let mut writer = BufWriter::with_capacity(1 << 20, file);
        for (n, &(key, i)) in order.iter().enumerate() {
            if n % SAMPLE_RECORDS == 0 {
                samples.push((key, len));
            }
            let record = set.record(i);
            bam::write_raw_record(&mut writer, record)?;
            len += 4 + record.len() as u64;
        }
        writer.flush()?;
        let file = writer.into_inner().map_err(io::IntoInnerError::into_error)?;
        Ok(Self { file, len, samples })
    }
}

/// Every shard's records in one order, cut into ranges that merge independently.
pub(super) struct Ranges {
    shards: Vec<Shard>,
    /// The first record of each range.
    cuts: Vec<Place>,
}

impl Ranges {
    pub(super) fn len(&self) -> usize {
        self.cuts.len()
    }

    /// Visit the records of `range` in order, without their `block_size`. `buffer` is
    /// scratch space.
    pub(super) fn merge(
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
            let from = samples[from.saturating_sub(1)].1;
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
                _ => drop(std::collections::binary_heap::PeekMut::pop(top)),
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
    fn ranges_merge_to_one_stable_sort_of_all_shards() {
        let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap());
        let header = Header {
            text: b"@HD\tVN:1.4\n".to_vec(),
            refs: (0..3).map(|i| bam::Reference { name: vec![b'a' + i], len: 1000 }).collect(),
        };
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
            let mut shards = Shards::new(&dir, 0);
            let mut all: Vec<Vec<u8>> = Vec::new();
            for size in sizes {
                let mut bytes = Vec::new();
                header.write(&mut bytes).unwrap();
                for _ in 0..size {
                    let tid = random(4) as i32 - 1;
                    let pos = if tid < 0 { -1 } else { random(positions) as i32 };
                    let raw = record(all.len(), tid, pos, random(2) == 0);
                    bam::write_raw_record(&mut bytes, &raw).unwrap();
                    all.push(raw);
                }
                shards.flush(&header, &mut bytes, &pool).unwrap();
            }
            let records = all.len();
            all.sort_by_key(|raw| coordinate_key(RecordView::new(raw).unwrap()));
            let range_bytes = [1, 9_000, 40_000, u64::MAX][case % 4];
            let ranges = pool.install(|| shards.cut(range_bytes)).unwrap();
            assert!(fs::read_dir(&dir).unwrap().next().is_none());
            match range_bytes {
                1 => assert!(ranges.len() * SAMPLE_RECORDS >= records),
                u64::MAX => assert!(ranges.len() <= 1),
                _ => assert!(ranges.len() > 1),
            }
            let (mut merged, mut buffer) = (Vec::new(), Vec::new());
            for range in 0..ranges.len() {
                let before = merged.len();
                let visit = |raw: &[u8]| {
                    merged.push(raw.to_vec());
                    Ok(())
                };
                ranges.merge(range, &mut buffer, visit).unwrap();
                assert!(merged.len() > before);
            }
            assert!(merged == all, "case {case}");
        }
        fs::remove_dir(&dir).unwrap();
    }
}
