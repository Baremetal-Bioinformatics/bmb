//! BAI-selected BAM stream. Chunks from all requested intervals are unioned
//! before decoding, so a record is returned at most once, in file order.
//! The caller must still test exact record/interval overlap (BAI bins are coarse).
use crate::{
    bam::{self, Header},
    bamstream::SliceBamReader,
    bgzf::{BgzfReader, ParallelBgzfReader, read_raw_block},
};
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read, Seek, SeekFrom},
    path::Path,
    sync::mpsc::{Receiver, Sender, channel},
};

/// A query is `(reference index, 0-based inclusive start, exclusive end)`.
pub struct BamQuery {
    pub header: Header,
    reader: BgzfReader<BufReader<File>>,
    chunks: Vec<(u64, u64)>,
    at: usize,
    positioned: bool,
}

fn u32le(r: &mut impl Read) -> io::Result<u32> {
    let mut b = [0; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}
fn u64le(r: &mut impl Read) -> io::Result<u64> {
    let mut b = [0; 8];
    r.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
}

/// Merged, sorted virtual-offset ranges that may hold records overlapping
/// `intervals`, from the BAM's `.bam.bai` (or sibling `.bai`).
fn select_chunks(
    path: &Path,
    header: &Header,
    intervals: &[(usize, u32, u32)],
) -> io::Result<Vec<(u64, u64)>> {
    if intervals
        .iter()
        .any(|&(tid, beg, end)| tid >= header.refs.len() || beg >= end || end > 1 << 29)
    {
        return Err(io::Error::other("invalid BAI query interval"));
    }
    let mut index_path = path.as_os_str().to_owned();
    index_path.push(".bai");
    let index = File::open(Path::new(&index_path)).or_else(|e| {
        if e.kind() == io::ErrorKind::NotFound {
            File::open(path.with_extension("bai"))
        } else {
            Err(e)
        }
    })?;
    let mut index = BufReader::new(index);
    if u32le(&mut index)? != u32::from_le_bytes(*b"BAI\x01") {
        return Err(io::Error::other("not a BAI index"));
    }
    let nref = u32le(&mut index)? as usize;
    if nref != header.refs.len() {
        return Err(io::Error::other("BAI reference count mismatch"));
    }
    let mut chunks = Vec::new();
    for tid in 0..nref {
        // No linear-index cutoff: retaining coarse-bin chunks is conservative
        // for long alignments and sparse intervals, with exact filtering later.
        let mut wanted_bins = std::collections::BTreeSet::new();
        for &(_, beg, end) in intervals.iter().filter(|i| i.0 == tid) {
            wanted_bins.insert(0);
            for (shift, offset) in [(26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)] {
                wanted_bins.extend(offset + (beg >> shift)..=offset + ((end - 1) >> shift));
            }
        }
        for _ in 0..u32le(&mut index)? {
            let bin = u32le(&mut index)?;
            let wanted = wanted_bins.contains(&bin);
            for _ in 0..u32le(&mut index)? {
                let chunk = (u64le(&mut index)?, u64le(&mut index)?);
                if wanted && chunk.0 < chunk.1 {
                    chunks.push(chunk);
                }
            }
        }
        for _ in 0..u32le(&mut index)? {
            u64le(&mut index)?;
        }
    }
    chunks.sort_unstable();
    let mut merged: Vec<(u64, u64)> = Vec::new();
    for (beg, end) in chunks {
        if let Some(last) = merged.last_mut().filter(|last| beg <= last.1) {
            last.1 = last.1.max(end);
        } else {
            merged.push((beg, end));
        }
    }
    Ok(merged)
}

impl BamQuery {
    /// Open the BAM and its `.bam.bai` (or sibling `.bai`). Empty queries
    /// return no records. Coordinates must be nonempty and fit BAI's 2^29 range.
    pub fn open(path: &Path, intervals: &[(usize, u32, u32)]) -> io::Result<Self> {
        let mut reader = BgzfReader::new(BufReader::new(File::open(path)?));
        let header = Header::read(&mut reader)?;
        let chunks = select_chunks(path, &header, intervals)?;
        Ok(Self {
            header,
            reader,
            chunks,
            at: 0,
            positioned: false,
        })
    }
    /// Virtual offset immediately after the most recently returned record.
    /// Together with the source file, this identifies an input record exactly.
    pub fn virtual_offset(&self) -> u64 {
        self.reader.virtual_offset()
    }
    /// Raw BAM records without block_size, borrowing the caller's reusable buffer.
    pub fn next_record(&mut self, raw: &mut Vec<u8>) -> io::Result<bool> {
        while let Some(&(beg, end)) = self.chunks.get(self.at) {
            if !self.positioned {
                self.reader.seek_virtual(beg)?;
                self.positioned = true;
            }
            if self.reader.virtual_offset() < end {
                return bam::read_raw_record(&mut self.reader, raw);
            }
            self.at += 1;
            self.positioned = false;
        }
        Ok(false)
    }
}

/// [`BamQuery`] with blocks inflated on several threads: the same records in
/// the same order, borrowed from the decoded buffers. It has no
/// `virtual_offset`. Unlike `BamQuery`, a file that ends inside a selected
/// chunk is an error rather than a short result. Block offsets in decoding
/// errors count selected blocks only, so they are not file offsets.
pub struct ParallelBamQuery {
    records: SliceBamReader<ChunkBytes>,
}

impl ParallelBamQuery {
    /// As [`BamQuery::open`], inflating on `threads` threads.
    pub fn open(path: &Path, intervals: &[(usize, u32, u32)], threads: usize) -> io::Result<Self> {
        let mut file = BufReader::with_capacity(1 << 20, File::open(path)?);
        let header = Header::read(&mut BgzfReader::new(&mut file))?;
        let chunks = select_chunks(path, &header, intervals)?;
        let (plan, spans) = channel();
        let blocks = ChunkBlocks {
            file,
            chunks: chunks.into_iter(),
            chunk: None,
            coffset: 0,
            raw: Vec::new(),
            at: 0,
            skip: 0,
            plan,
        };
        let input = ChunkBytes {
            decoded: ParallelBgzfReader::new(blocks, threads),
            spans,
            pending: None,
            left: 0,
        };
        Ok(Self {
            records: SliceBamReader::with_header(header, input),
        })
    }

    pub fn header(&self) -> &Header {
        &self.records.header
    }

    /// The next raw record, without its `block_size`.
    pub fn next_record(&mut self) -> io::Result<Option<&[u8]>> {
        self.records.next_record()
    }
}

/// The compressed blocks covering the selected chunks, back to back. For each
/// block it sends which decoded bytes lie inside a chunk, before the block.
struct ChunkBlocks {
    file: BufReader<File>,
    chunks: std::vec::IntoIter<(u64, u64)>,
    /// The chunk being read; `coffset` is its next block.
    chunk: Option<(u64, u64)>,
    coffset: u64,
    raw: Vec<u8>,
    at: usize,
    /// Decoded bytes to drop before the next kept one.
    skip: usize,
    plan: Sender<(usize, usize)>,
}

impl ChunkBlocks {
    /// Load the next block into `raw`. False after the last chunk.
    fn next_block(&mut self) -> io::Result<bool> {
        while self.chunk.is_none_or(|(_, end)| self.coffset << 16 >= end) {
            let Some(chunk) = self.chunks.next() else {
                return Ok(false);
            };
            let start = chunk.0 >> 16;
            if start != self.coffset || self.chunk.is_none() {
                self.file.seek(SeekFrom::Start(start))?;
            }
            (self.chunk, self.coffset) = (Some(chunk), start);
        }
        let (beg, end) = self.chunk.expect("chunk selected above");
        self.at = 0;
        if !read_raw_block(&mut self.file, &mut self.raw, self.coffset)? {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "BAM ends inside a chunk its index points to",
            ));
        }
        // ISIZE is the member's last four bytes; decoding checks it.
        let n = self.raw.len();
        let size = u32::from_le_bytes(self.raw[n - 4..].try_into().unwrap()) as usize;
        let within = |voffset: u64| (voffset >> 16 == self.coffset).then_some((voffset & 0xffff) as usize);
        let from = within(beg).unwrap_or(0);
        let to = within(end).unwrap_or(size);
        if from > size || to > size {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BGZF virtual offset",
            ));
        }
        // The receiver outlives us unless the query was dropped.
        let keep = to.saturating_sub(from);
        if keep > 0 {
            let _ = self.plan.send((self.skip + from, keep));
            self.skip = size - to;
        } else {
            self.skip += size;
        }
        self.coffset += n as u64;
        Ok(true)
    }
}

impl Read for ChunkBlocks {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.at == self.raw.len() && !self.next_block()? {
            // Stay at the end if asked again.
            return Ok(0);
        }
        let n = buf.len().min(self.raw.len() - self.at);
        buf[..n].copy_from_slice(&self.raw[self.at..self.at + n]);
        self.at += n;
        Ok(n)
    }
}

/// The decoded bytes of [`ChunkBlocks`] that lie inside the chunks.
struct ChunkBytes {
    decoded: ParallelBgzfReader,
    /// `(decoded bytes to drop, bytes to keep after them)`, in order.
    spans: Receiver<(usize, usize)>,
    /// A span received early.
    pending: Option<(usize, usize)>,
    /// Bytes left in the current span.
    left: usize,
}

impl ChunkBytes {
    fn drop_decoded(&mut self, mut n: usize) -> io::Result<()> {
        while n > 0 {
            let have = self.decoded.fill_buf()?.len().min(n);
            if have == 0 {
                return Err(io::ErrorKind::UnexpectedEof.into());
            }
            self.decoded.consume(have);
            n -= have;
        }
        Ok(())
    }
}

impl BufRead for ChunkBytes {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.left == 0 {
            match self.pending.take().map_or_else(|| self.spans.recv(), Ok) {
                Ok((skip, keep)) => {
                    self.drop_decoded(skip)?;
                    self.left = keep;
                }
                // No more spans: the reader is done or has failed. Run its
                // output dry so that a failure is reported.
                Err(_) => {
                    loop {
                        let n = self.decoded.fill_buf()?.len();
                        if n == 0 {
                            return Ok(&[]);
                        }
                        self.decoded.consume(n);
                    }
                }
            }
        }
        let bytes = self.decoded.fill_buf()?;
        if bytes.is_empty() {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        // Join spans already announced, so that slices are as long as possible.
        while self.left < bytes.len() && self.pending.is_none() {
            match self.spans.try_recv() {
                Ok((0, keep)) => self.left += keep,
                Ok((skip, keep)) => {
                    self.pending = Some((skip, keep));
                }
                Err(_) => break,
            }
        }
        Ok(&bytes[..bytes.len().min(self.left)])
    }

    fn consume(&mut self, amount: usize) {
        let n = amount.min(self.left);
        self.decoded.consume(n);
        self.left -= n;
    }
}

impl Read for ChunkBytes {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let bytes = self.fill_buf()?;
        let n = buf.len().min(bytes.len());
        buf[..n].copy_from_slice(&bytes[..n]);
        self.consume(n);
        Ok(n)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam::{BinRule, Record, RecordView};
    #[test]
    fn indexed_union_matches_sequential_and_crosses_blocks() {
        let path = std::env::temp_dir().join(format!("bmb-query-{}.bam", std::process::id()));
        let header = Header {
            text: b"@HD\tSO:coordinate\n".to_vec(),
            refs: vec![bam::Reference {
                name: b"chr1".to_vec(),
                len: 100000,
            }],
        };
        let mut w = crate::bgzf::BgzfWriter::new(
            File::create(&path).unwrap(),
            crate::bgzf::Stored,
            crate::bgzf::Profile::HTSJDK,
        );
        header.write(&mut w).unwrap();
        let mut record = Record {
            ref_id: 0,
            pos: 0,
            mapq: 60,
            flag: 0,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"r".to_vec(),
            cigar: vec![100 << 4],
            seq: vec![b'A'; 100],
            qual: vec![30; 100],
            tags: vec![],
        };
        let mut raw = Vec::new();
        for pos in (0..100000).step_by(10) {
            record.pos = pos;
            raw.clear();
            record.encode(BinRule::Htsjdk, &mut raw).unwrap();
            bam::write_raw_record(&mut w, &raw).unwrap();
        }
        w.finish().unwrap();
        let mut bai = path.as_os_str().to_owned();
        bai.push(".bai");
        crate::htsjdk_index::write_bai_htsjdk(&path, Path::new(&bai)).unwrap();
        let intervals = [(0, 16380, 16400), (0, 16390, 16450), (0, 99999, 100000)];
        let mut q = BamQuery::open(&path, &intervals).unwrap();
        let mut found = Vec::new();
        let mut prev = -1;
        while q.next_record(&mut raw).unwrap() {
            let r = RecordView::new(&raw).unwrap();
            assert!(r.pos() > prev);
            prev = r.pos();
            if intervals.iter().any(|&(_, b, e)| {
                r.pos() < e as i32 && r.pos() + r.reference_length() as i32 > b as i32
            }) {
                found.push(r.pos());
            }
        }
        let expected: Vec<_> = (0..100000)
            .step_by(10)
            .filter(|&p| {
                intervals
                    .iter()
                    .any(|&(_, b, e)| p < e as i32 && p + 100 > b as i32)
            })
            .collect();
        assert_eq!(found, expected);
        assert!(
            !BamQuery::open(&path, &[])
                .unwrap()
                .next_record(&mut raw)
                .unwrap()
        );
        std::fs::remove_file(path).unwrap();
        std::fs::remove_file(bai).unwrap();
    }

    /// Every record of a multi-contig file with records spanning blocks, for
    /// dense, sparse and empty queries: parallel equals sequential.
    #[test]
    fn parallel_query_matches_sequential() {
        let path = std::env::temp_dir().join(format!("bmb-pquery-{}.bam", std::process::id()));
        let refs = [b"chr1", b"chr2", b"chr3"].map(|n| bam::Reference {
            name: n.to_vec(),
            len: 1_000_000,
        });
        let header = Header {
            text: b"@HD\tSO:coordinate\n".to_vec(),
            refs: refs.to_vec(),
        };
        let mut w = crate::bgzf::BgzfWriter::new(
            File::create(&path).unwrap(),
            crate::bgzf::Stored,
            crate::bgzf::Profile::HTSJDK,
        );
        header.write(&mut w).unwrap();
        let mut raw = Vec::new();
        for ref_id in [0, 2] {
            for i in 0..1200usize {
                // Mostly short records, some longer than a BGZF block.
                let len = if i % 97 == 5 { 90_000 } else { 50 + i * 37 % 3000 };
                let record = Record {
                    ref_id,
                    pos: (i * 700) as i32,
                    mapq: 60,
                    flag: 0,
                    next_ref_id: -1,
                    next_pos: -1,
                    tlen: 0,
                    read_name: format!("r{ref_id}_{i}").into_bytes(),
                    cigar: vec![(len as u32) << 4],
                    seq: vec![b"ACGT"[i % 4]; len],
                    qual: vec![(i % 60) as u8; len],
                    tags: vec![],
                };
                raw.clear();
                record.encode(BinRule::Htsjdk, &mut raw).unwrap();
                bam::write_raw_record(&mut w, &raw).unwrap();
            }
        }
        w.finish().unwrap();
        let mut bai = path.as_os_str().to_owned();
        bai.push(".bai");
        crate::htsjdk_index::write_bai_htsjdk(&path, Path::new(&bai)).unwrap();
        let sparse: Vec<_> = (0..40u32).map(|i| (2, i * 20_000, i * 20_000 + 1)).collect();
        let queries: Vec<Vec<(usize, u32, u32)>> = vec![
            vec![],
            vec![(0, 0, 1_000_000)],
            vec![(1, 0, 1_000_000)],
            vec![(2, 0, 1_000_000)],
            vec![(0, 0, 1_000_000), (2, 0, 1_000_000)],
            vec![(0, 300_000, 300_100), (2, 700_000, 700_100)],
            sparse,
        ];
        for q in &queries {
            let mut want = Vec::new();
            let mut one = BamQuery::open(&path, q).unwrap();
            while one.next_record(&mut raw).unwrap() {
                want.push(raw.clone());
            }
            for threads in [1, 4] {
                let mut many = ParallelBamQuery::open(&path, q, threads).unwrap();
                assert_eq!(many.header().refs.len(), 3);
                let mut got = Vec::new();
                while let Some(r) = many.next_record().unwrap() {
                    got.push(r.to_vec());
                }
                assert!(got == want, "{q:?} on {threads} threads");
                assert!(many.next_record().unwrap().is_none());
            }
        }
        assert_eq!(
            {
                let mut n = 0;
                let mut q = ParallelBamQuery::open(&path, &queries[4], 3).unwrap();
                while q.next_record().unwrap().is_some() {
                    n += 1;
                }
                n
            },
            2400
        );
        // Dropping a query early must not hang.
        let mut q = ParallelBamQuery::open(&path, &queries[1], 2).unwrap();
        q.next_record().unwrap();
        drop(q);

        // A damaged block and a file cut short are errors, not fewer records.
        let good = std::fs::read(&path).unwrap();
        let drain = |bytes: &[u8]| -> io::Result<()> {
            std::fs::write(&path, bytes).unwrap();
            let mut q = ParallelBamQuery::open(&path, &queries[3], 2)?;
            while q.next_record()?.is_some() {}
            Ok(())
        };
        drain(&good).unwrap();
        let mut bad = good.clone();
        let at = good.len() * 9 / 10;
        bad[at] ^= 1;
        assert!(drain(&bad).is_err());
        assert!(drain(&good[..at]).is_err());
        let blocks = crate::bgzf::split_blocks(&good).unwrap();
        let clean = blocks[blocks.len() * 9 / 10].start;
        assert!(drain(&good[..clean]).is_err());
        std::fs::remove_file(path).unwrap();
        std::fs::remove_file(bai).unwrap();
    }
}
