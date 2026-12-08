//! Exact `samtools 1.24 idxstats` (`bam_index.c:231-310`, `htslib 1.24 hts.c:2560-2642,3117-3142`).
//!
//! Emits one tab-separated line per header reference (`name\tlength\tmapped\tunmapped`)
//! followed by `*\t0\t0\t<unplaced>` for records with `ref_id == -1` (`n_no_coor`).
//! Supports both zero-extra-I/O streaming over BAM records and fast O(contigs) reads from `.bai`.

use std::fmt::Write as _;
use std::fs::File;
use std::io::{self, BufReader, Read};
use std::path::Path;

use nomics_io::{bam, bgzf::ParallelBgzfReader};

const BAM_FUNMAP: u16 = 0x4;
const BAI_MAGIC: &[u8; 4] = b"BAI\x01";
const BAI_META_BIN: u32 = 37450;

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// Per-contig mapped and placed-unmapped alignment counts.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ContigCount {
    pub name: String,
    pub len: u32,
    pub mapped: u64,
    pub unmapped: u64,
}

/// Accumulator for `samtools 1.24 idxstats`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Idxstats {
    contigs: Vec<ContigCount>,
    /// Records with `ref_id == -1` (`hts_idx_get_n_no_coor`).
    unplaced: u64,
}

impl Idxstats {
    /// Initialise zeroed counters in BAM header reference order.
    pub fn new(header: &bam::Header) -> Self {
        Self::from_refs(&header.refs)
    }

    /// Initialise zeroed counters from a slice of BAM header references.
    pub fn from_refs(refs: &[bam::Reference]) -> Self {
        let contigs = refs
            .iter()
            .map(|r| ContigCount {
                name: String::from_utf8_lossy(&r.name).into_owned(),
                len: r.len,
                mapped: 0,
                unmapped: 0,
            })
            .collect();
        Self {
            contigs,
            unplaced: 0,
        }
    }

    /// Update counters for one BAM alignment (`hts_idx_push`, `hts.c:2607-2639`).
    ///
    /// Every alignment record (primary, secondary, supplementary, duplicate, QC-fail)
    /// is counted. Records with `tid == -1` increment the `*` unplaced count; records
    /// with `tid >= 0` increment that contig's `mapped` (`flag & 0x4 == 0`) or
    /// `unmapped` (`flag & 0x4 != 0`) count.
    #[inline]
    pub fn add(&mut self, tid: i32, flag: u16) -> io::Result<()> {
        if tid < 0 {
            if tid != -1 {
                return Err(invalid(format!("invalid BAM ref_id: {tid}")));
            }
            self.unplaced += 1;
            return Ok(());
        }
        let contig = self
            .contigs
            .get_mut(tid as usize)
            .ok_or_else(|| invalid(format!("BAM ref_id {tid} out of header bounds")))?;
        if flag & BAM_FUNMAP == 0 {
            contig.mapped += 1;
        } else {
            contig.unmapped += 1;
        }
        Ok(())
    }

    /// Update counters from a zero-copy BAM record view.
    #[inline]
    pub fn add_record_view(&mut self, v: &bam::RecordView<'_>) -> io::Result<()> {
        self.add(v.ref_id(), v.flag())
    }

    /// Update counters from a raw BAM record payload (without `block_size`).
    #[inline]
    pub fn add_raw_record(&mut self, raw: &[u8]) -> io::Result<()> {
        let v = bam::RecordView::new(raw)?;
        self.add_record_view(&v)
    }

    /// Merge another accumulator with identical reference sequence list into `self`.
    pub fn merge(&mut self, other: &Self) -> io::Result<()> {
        if self.contigs.len() != other.contigs.len()
            || self
                .contigs
                .iter()
                .zip(&other.contigs)
                .any(|(a, b)| a.name != b.name || a.len != b.len)
        {
            return Err(invalid("cannot merge Idxstats with differing headers"));
        }
        for (a, b) in self.contigs.iter_mut().zip(&other.contigs) {
            a.mapped += b.mapped;
            a.unmapped += b.unmapped;
        }
        self.unplaced += other.unplaced;
        Ok(())
    }

    pub fn contigs(&self) -> &[ContigCount] {
        &self.contigs
    }

    pub fn unplaced(&self) -> u64 {
        self.unplaced
    }

    /// Render exact `samtools 1.24 idxstats` tabular output (`bam_index.c:294-303`).
    pub fn render(&self) -> String {
        let mut out = String::with_capacity(self.contigs.len() * 32 + 16);
        for c in &self.contigs {
            let _ = writeln!(out, "{}\t{}\t{}\t{}", c.name, c.len, c.mapped, c.unmapped);
        }
        let _ = writeln!(out, "*\t0\t0\t{}", self.unplaced);
        out
    }
}

fn read_u32_le<R: Read>(r: &mut R) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

fn read_i32_le<R: Read>(r: &mut R) -> io::Result<i32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(i32::from_le_bytes(b))
}

fn read_u64_le<R: Read>(r: &mut R) -> io::Result<u64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
}

/// Read `samtools 1.24 idxstats` directly from a `.bai` index file and BAM header
/// (`bam_idxstats`, `bam_index.c:286-305`).
pub fn from_bai_reader<R: Read>(header: &bam::Header, mut r: R) -> io::Result<Idxstats> {
    let mut magic = [0u8; 4];
    r.read_exact(&mut magic)?;
    if &magic != BAI_MAGIC {
        return Err(invalid("not a BAI file (bad magic)"));
    }
    let n_ref = read_i32_le(&mut r)?;
    let n_ref = usize::try_from(n_ref).map_err(|_| invalid(format!("negative BAI n_ref: {n_ref}")))?;
    if n_ref != header.refs.len() {
        return Err(invalid(format!(
            "BAI n_ref ({n_ref}) does not match BAM header ({})",
            header.refs.len()
        )));
    }
    let mut stats = Idxstats::new(header);
    for contig in &mut stats.contigs {
        let n_bin = read_i32_le(&mut r)?;
        let n_bin =
            usize::try_from(n_bin).map_err(|_| invalid(format!("negative BAI n_bin: {n_bin}")))?;
        for _ in 0..n_bin {
            let bin = read_u32_le(&mut r)?;
            let n_chunk = read_i32_le(&mut r)?;
            let n_chunk = usize::try_from(n_chunk)
                .map_err(|_| invalid(format!("negative BAI n_chunk: {n_chunk}")))?;
            for c in 0..n_chunk {
                let u = read_u64_le(&mut r)?;
                let v = read_u64_le(&mut r)?;
                // Meta pseudo-bin 37450 stores chunk[0]=(off_beg, off_end) and
                // chunk[1]=(n_mapped, n_unmapped) (htslib hts.c:3127-3131).
                if bin == BAI_META_BIN && c == 1 {
                    contig.mapped = u;
                    contig.unmapped = v;
                }
            }
        }
        let n_intv = read_i32_le(&mut r)?;
        let n_intv = usize::try_from(n_intv)
            .map_err(|_| invalid(format!("negative BAI n_intv: {n_intv}")))?;
        for _ in 0..n_intv {
            let _ = read_u64_le(&mut r)?;
        }
    }
    // Optional trailing uint64_t n_no_coor (SAMv1 §5.2; defaults to 0 if absent).
    let mut tail = [0u8; 8];
    let mut got = 0;
    while got < 8 {
        match r.read(&mut tail[got..])? {
            0 if got == 0 => break,
            0 => return Err(invalid("truncated BAI n_no_coor field")),
            n => got += n,
        }
    }
    if got == 8 {
        stats.unplaced = u64::from_le_bytes(tail);
    }
    Ok(stats)
}

/// Read `samtools 1.24 idxstats` from a `.bai` file on disk using a BAM header.
pub fn from_bai(header: &bam::Header, bai_path: &Path) -> io::Result<Idxstats> {
    let file = BufReader::with_capacity(1 << 16, File::open(bai_path)?);
    from_bai_reader(header, file)
}

/// Compute `samtools 1.24 idxstats` by streaming a BAM file through `nomics-io`.
pub fn from_bam(bam_path: &Path) -> io::Result<Idxstats> {
    let file = BufReader::with_capacity(1 << 20, File::open(bam_path)?);
    let mut reader = ParallelBgzfReader::new(file, 2);
    let header = bam::Header::read(&mut reader)?;
    let mut stats = Idxstats::new(&header);
    let mut raw = Vec::new();
    while bam::read_raw_record(&mut reader, &mut raw)? {
        stats.add_raw_record(&raw)?;
    }
    Ok(stats)
}

/// Compute `samtools 1.24 idxstats` from a BAM file and write the report to `out`.
pub fn write_from_bam(bam_path: &Path, out: &Path) -> io::Result<()> {
    let stats = from_bam(bam_path)?;
    std::fs::write(out, stats.render())
}

#[cfg(test)]
mod tests {
    use super::*;
    use nomics_io::{
        bam::{BinRule, Header, Record, Reference},
        bgzf::{BgzfWriter, Profile, Stored},
    };
    use std::io::Write;

    fn sample_header() -> Header {
        Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:500\n@SQ\tSN:chrM\tLN:16569\n".to_vec(),
            refs: vec![
                Reference {
                    name: b"chr1".to_vec(),
                    len: 1000,
                },
                Reference {
                    name: b"chr2".to_vec(),
                    len: 500,
                },
                Reference {
                    name: b"chrM".to_vec(),
                    len: 16569,
                },
            ],
        }
    }

    #[test]
    fn empty_idxstats_renders_all_contigs_and_star() {
        let s = Idxstats::new(&sample_header());
        assert_eq!(
            s.render(),
            "chr1\t1000\t0\t0\nchr2\t500\t0\t0\nchrM\t16569\t0\t0\n*\t0\t0\t0\n"
        );
    }

    #[test]
    fn counts_mapped_placed_unmapped_secondary_and_unplaced() {
        let mut s = Idxstats::new(&sample_header());
        // Primary mapped on chr1
        s.add(0, 0x63).unwrap();
        // Secondary mapped on chr1 (counted in mapped)
        s.add(0, 0x163).unwrap();
        // Supplementary + duplicate + QC-fail mapped on chr1 (still counted in mapped)
        s.add(0, 0xe00).unwrap();
        // Placed unmapped mate on chr1 (tid=0, BAM_FUNMAP set)
        s.add(0, 0x4 | 0x1).unwrap();
        // Unplaced unmapped (tid=-1)
        s.add(-1, 0x4).unwrap();
        s.add(-1, 0x4 | 0x1).unwrap();
        // Out of range / invalid tid rejected
        assert!(s.add(3, 0).is_err());
        assert!(s.add(-2, 0x4).is_err());

        assert_eq!(
            s.render(),
            "chr1\t1000\t3\t1\nchr2\t500\t0\t0\nchrM\t16569\t0\t0\n*\t0\t0\t2\n"
        );
    }

    #[test]
    fn merge_combines_counts_and_checks_header() {
        let h = sample_header();
        let mut a = Idxstats::new(&h);
        let mut b = Idxstats::new(&h);
        a.add(0, 0).unwrap();
        a.add(-1, BAM_FUNMAP).unwrap();
        b.add(0, BAM_FUNMAP).unwrap();
        b.add(2, 0x100).unwrap();
        b.add(-1, BAM_FUNMAP).unwrap();
        a.merge(&b).unwrap();
        assert_eq!(
            a.render(),
            "chr1\t1000\t1\t1\nchr2\t500\t0\t0\nchrM\t16569\t1\t0\n*\t0\t0\t2\n"
        );

        let other_h = Header {
            text: Vec::new(),
            refs: vec![Reference {
                name: b"chr1".to_vec(),
                len: 1000,
            }],
        };
        assert!(a.merge(&Idxstats::new(&other_h)).is_err());
    }

    #[test]
    fn from_bam_and_from_bai_match() {
        let dir = std::env::temp_dir().join(format!("nomics-idxstats-test-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let bam_path = dir.join("sample.bam");
        let out_path = dir.join("sample.idxstats");
        let header = sample_header();

        let mut stream = Vec::new();
        header.write(&mut stream).unwrap();
        let make_rec = |ref_id, flag| Record {
            ref_id,
            pos: if ref_id >= 0 { 10 } else { -1 },
            mapq: 60,
            flag,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"r".to_vec(),
            cigar: if flag & BAM_FUNMAP == 0 {
                vec![4 << 4]
            } else {
                vec![]
            },
            seq: b"ACGT".to_vec(),
            qual: vec![30; 4],
            tags: vec![],
        };
        let mut raw = Vec::new();
        for (ref_id, flag) in [(0, 0), (0, 0x100), (0, BAM_FUNMAP), (2, 0), (-1, BAM_FUNMAP)] {
            raw.clear();
            make_rec(ref_id, flag).encode(BinRule::Sam, &mut raw).unwrap();
            bam::write_raw_record(&mut stream, &raw).unwrap();
        }
        let mut writer = BgzfWriter::new(Vec::new(), Stored, Profile::HTSJDK);
        writer.write_all(&stream).unwrap();
        std::fs::write(&bam_path, writer.finish().unwrap()).unwrap();

        write_from_bam(&bam_path, &out_path).unwrap();
        let expected = "chr1\t1000\t2\t1\nchr2\t500\t0\t0\nchrM\t16569\t1\t0\n*\t0\t0\t1\n";
        assert_eq!(std::fs::read_to_string(&out_path).unwrap(), expected);

        // Build matching BAI bytes (with unsorted khash-style bin order on chr1, empty chr2, meta-only chrM).
        let mut bai = Vec::new();
        bai.extend_from_slice(BAI_MAGIC);
        bai.extend_from_slice(&3i32.to_le_bytes()); // n_ref
        // ref 0 (chr1): 2 bins (4681, 37450), 1 intv
        bai.extend_from_slice(&2i32.to_le_bytes());
        bai.extend_from_slice(&4681u32.to_le_bytes());
        bai.extend_from_slice(&1i32.to_le_bytes());
        bai.extend_from_slice(&100u64.to_le_bytes());
        bai.extend_from_slice(&200u64.to_le_bytes());
        bai.extend_from_slice(&BAI_META_BIN.to_le_bytes());
        bai.extend_from_slice(&2i32.to_le_bytes());
        bai.extend_from_slice(&100u64.to_le_bytes());
        bai.extend_from_slice(&200u64.to_le_bytes());
        bai.extend_from_slice(&2u64.to_le_bytes()); // mapped
        bai.extend_from_slice(&1u64.to_le_bytes()); // unmapped
        bai.extend_from_slice(&1i32.to_le_bytes()); // n_intv
        bai.extend_from_slice(&100u64.to_le_bytes());
        // ref 1 (chr2): 0 bins, 0 intv
        bai.extend_from_slice(&0i32.to_le_bytes());
        bai.extend_from_slice(&0i32.to_le_bytes());
        // ref 2 (chrM): 1 bin (37450), 0 intv
        bai.extend_from_slice(&1i32.to_le_bytes());
        bai.extend_from_slice(&BAI_META_BIN.to_le_bytes());
        bai.extend_from_slice(&2i32.to_le_bytes());
        bai.extend_from_slice(&200u64.to_le_bytes());
        bai.extend_from_slice(&300u64.to_le_bytes());
        bai.extend_from_slice(&1u64.to_le_bytes()); // mapped
        bai.extend_from_slice(&0u64.to_le_bytes()); // unmapped
        bai.extend_from_slice(&0i32.to_le_bytes());
        // trailing n_no_coor = 1
        bai.extend_from_slice(&1u64.to_le_bytes());

        let from_index = from_bai_reader(&header, &bai[..]).unwrap();
        assert_eq!(from_index.render(), expected);

        std::fs::remove_dir_all(dir).unwrap();
    }
}
