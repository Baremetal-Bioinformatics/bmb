use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::sync::mpsc::{Receiver, Sender, channel};

use nomics_io::bgzf::{BlockInfo, ParallelBgzfWriter, Profile};
use nomics_io::samtools_bai::StreamBaiBuilder;

/// Pairs the writer's compressed member lengths with the same uncompressed
/// blocks. ParallelBgzfWriter emits members in input order, so the BAI
/// builder gets real file offsets without reading the BAM back or inflating it.
pub(super) struct IndexedBam {
    bgzf: ParallelBgzfWriter<IndexedOutput>,
    payloads: Sender<Vec<u8>>,
    block: Vec<u8>,
}

const BLOCK_PAYLOAD: usize = Profile::HTSJDK.block_payload;

impl IndexedBam {
    pub(super) fn create(path: &Path, threads: usize) -> io::Result<Self> {
        let (payloads, rx) = channel();
        let output = IndexedOutput {
            file: BufWriter::with_capacity(1 << 20, File::create(path)?),
            payloads: rx,
            offset: 0,
            index: StreamBaiBuilder::new(),
        };
        Ok(Self {
            bgzf: ParallelBgzfWriter::for_bam(output, threads),
            payloads,
            block: Vec::with_capacity(BLOCK_PAYLOAD),
        })
    }

    fn commit_block(&mut self) -> io::Result<()> {
        // BGZF's bounded compression queue limits pending payloads. Send
        // after write_all accepts the bytes, when its compression worker
        // can already be waiting for the matching payload.
        self.bgzf.write_all(&self.block)?;
        let block = std::mem::replace(&mut self.block, Vec::with_capacity(BLOCK_PAYLOAD));
        self.payloads
            .send(block)
            .map_err(|_| io::Error::other("BAM index writer stopped"))
    }

    pub(super) fn finish(mut self, bai: &Path) -> io::Result<()> {
        if !self.block.is_empty() {
            self.commit_block()?;
        }
        drop(self.payloads);
        let output = self.bgzf.finish()?;
        let mut file = BufWriter::new(File::create(bai)?);
        output.index.write_finish(&mut file)?;
        file.flush()
    }
}

impl Write for IndexedBam {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let n = bytes.len().min(BLOCK_PAYLOAD - self.block.len());
        self.block.extend_from_slice(&bytes[..n]);
        if self.block.len() == BLOCK_PAYLOAD {
            self.commit_block()?;
        }
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        // Flush the downstream completed blocks without changing the block
        // boundaries. The final partial block is submitted only in finish.
        self.bgzf.flush()
    }
}

struct IndexedOutput {
    file: BufWriter<File>,
    payloads: Receiver<Vec<u8>>,
    offset: u64,
    index: StreamBaiBuilder,
}

impl Write for IndexedOutput {
    fn write(&mut self, member: &[u8]) -> io::Result<usize> {
        // ParallelBgzfWriter supplies one complete member per write_all.
        let len = member.len();
        let footer = member
            .get(len.saturating_sub(4)..)
            .and_then(|v| v.try_into().ok())
            .ok_or_else(|| io::Error::other("BGZF writer supplied a truncated member"))?;
        let isize = u32::from_le_bytes(footer);
        let payload = if isize == 0 {
            Vec::new()
        } else {
            self.payloads
                .recv()
                .map_err(|_| io::Error::other("missing uncompressed BAM block"))?
        };
        if payload.len() != isize as usize {
            return Err(io::Error::other(
                "compressed and uncompressed BAM block lengths differ",
            ));
        }
        self.index.push_block(
            BlockInfo {
                coffset: self.offset,
                csize: len as u32,
                isize,
            },
            &payload,
        )?;
        self.file.write_all(member)?;
        self.offset += len as u64;
        Ok(len)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.file.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use nomics_io::bam::{self, BinRule, Header, Record, Reference};

    #[test]
    fn fused_index_matches_disk_index_across_multiple_compression_batches() -> io::Result<()> {
        let dir = super::super::super::ScratchDir::new()?;
        let bam_path = dir.0.join("test.bam");
        let bai_path = dir.0.join("test.bam.bai");
        let mut writer = IndexedBam::create(&bam_path, 2)?;
        let header = Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000000\n".to_vec(),
            refs: vec![Reference {
                name: b"chr1".to_vec(),
                len: 1_000_000,
            }],
        };
        header.write(&mut writer)?;
        let mut record = Record {
            ref_id: 0,
            pos: 0,
            mapq: 255,
            flag: 0,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"read1".to_vec(),
            cigar: vec![400 << 4],
            seq: vec![b'A'; 400],
            qual: vec![35; 400],
            tags: Vec::new(),
        };
        let mut raw = Vec::new();
        for pos in 0..6000 {
            record.pos = pos * 80;
            raw.clear();
            record.encode(BinRule::Htsjdk, &mut raw)?;
            bam::write_raw_record(&mut writer, &raw)?;
        }
        writer.finish(&bai_path)?;
        assert_eq!(
            std::fs::read(bai_path)?,
            nomics_io::samtools_bai::build_from_bam_threads(&bam_path, 2)?
        );
        assert_eq!(bam::RecordSet::load(&bam_path, 2)?.len(), 6000);
        Ok(())
    }
}
