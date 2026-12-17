use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use bmb_io::bgzf::{BlockInfo, BlockOutput, ParallelBgzfWriter};
use bmb_io::samtools_bai::StreamBaiBuilder;

/// A BAM file whose index is built from the blocks as they are written, so without reading
/// the file back or inflating it.
pub(super) struct IndexedBam(ParallelBgzfWriter<IndexedOutput>);

impl IndexedBam {
    pub(super) fn create(path: &Path, threads: usize) -> io::Result<Self> {
        let output = IndexedOutput {
            file: BufWriter::with_capacity(1 << 20, File::create(path)?),
            offset: 0,
            index: StreamBaiBuilder::new(),
        };
        Ok(Self(ParallelBgzfWriter::for_bam(output, threads)))
    }

    pub(super) fn finish(self, bai: &Path) -> io::Result<()> {
        let output = self.0.finish()?;
        let mut file = BufWriter::new(File::create(bai)?);
        output.index.write_finish(&mut file)?;
        file.flush()
    }
}

impl Write for IndexedBam {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0.write(bytes)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.0.flush()
    }
}

struct IndexedOutput {
    file: BufWriter<File>,
    offset: u64,
    index: StreamBaiBuilder,
}

impl BlockOutput for IndexedOutput {
    fn block(&mut self, member: &[u8], payload: &[u8]) -> io::Result<()> {
        let block = BlockInfo {
            coffset: self.offset,
            csize: member.len() as u32,
            isize: payload.len() as u32,
        };
        self.index.push_block(block, payload)?;
        self.file.write_all(member)?;
        self.offset += member.len() as u64;
        Ok(())
    }

    fn complete(&mut self) -> io::Result<()> {
        self.file.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use bmb_io::bam::{self, BinRule, Header, Record, Reference};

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
            bmb_io::samtools_bai::build_from_bam_threads(&bam_path, 2)?
        );
        assert_eq!(bam::RecordSet::load(&bam_path, 2)?.len(), 6000);
        Ok(())
    }
}
