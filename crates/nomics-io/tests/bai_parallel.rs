use std::io::Write;
use std::path::{Path, PathBuf};
use nomics_io::bam::{self, BinRule, Header, Record, Reference};
use nomics_io::bgzf::{BgzfWriter, Profile, Stored, EOF_BLOCK, split_blocks};
use nomics_io::htsjdk_index::{bai_htsjdk, bai_htsjdk_threads, write_bai_htsjdk_threads};
#[path = "../../../test-support/fixtures.rs"]
mod fixtures;

fn counts() -> [usize; 4] {
    [1, 2, 4, std::thread::available_parallelism().map_or(1, usize::from)]
}

struct Temp(PathBuf);
impl Temp {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("nomics-bai-{}-{name}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }
}
impl Drop for Temp {
    fn drop(&mut self) { std::fs::remove_dir_all(&self.0).unwrap(); }
}

fn compare(path: &Path, golden: Option<&Path>) {
    let serial = bai_htsjdk_threads(path, 1).unwrap();
    // Check the oracle first: a serial/oracle disagreement must stop the test.
    if let Some(golden) = golden {
        assert_eq!(serial, std::fs::read(golden).unwrap(), "htsjdk oracle: {}", path.display());
    }
    for threads in counts().into_iter().filter(|&n| n != 1) {
        assert_eq!(serial, bai_htsjdk_threads(path, threads).unwrap(), "{} threads={threads}", path.display());
    }
    eprintln!("compared {} bytes={} oracle={} threads={:?}", path.display(),
        path.metadata().unwrap().len(), golden.is_some(), counts());
}

fn member(data: &[u8]) -> Vec<u8> {
    let mut w = BgzfWriter::new(Vec::new(), Stored, Profile::HTSJDK);
    w.write_all(data).unwrap();
    let mut bytes = w.finish().unwrap();
    bytes.truncate(bytes.len() - EOF_BLOCK.len());
    bytes
}

fn synthetic(records: bool) -> Vec<u8> {
    let header = Header {
        text: b"@HD\tSO:coordinate\n".to_vec(),
        refs: (0..100).map(|i| Reference { name: format!("chr{i}").into_bytes(), len: 1000000 }).collect(),
    };
    let mut raw = Vec::new();
    header.write(&mut raw).unwrap();
    let mut file = member(&raw);
    if records {
        let mut record = Record {
            ref_id: 0, pos: 0, mapq: 60, flag: 0, next_ref_id: -1, next_pos: -1,
            tlen: 0, read_name: b"r".to_vec(), cigar: vec![100 << 4],
            seq: vec![b'A'; 100], qual: vec![30; 100], tags: vec![],
        };
        // One record across three members; another ending exactly at a
        // member boundary, then enough members to cycle the worker queues.
        for i in 0..600 {
            record.pos = i * 200;
            let bases = if i == 0 { 100000 } else { 100 };
            record.seq.resize(bases, b'A');
            record.qual.resize(bases, 30);
            record.cigar[0] = (bases as u32) << 4;
            if i == 599 { record.ref_id = -1; record.pos = -1; record.flag = 4; }
            raw.clear();
            let mut body = Vec::new();
            record.encode(BinRule::Htsjdk, &mut body).unwrap();
            bam::write_raw_record(&mut raw, &body).unwrap();
            if i == 0 {
                for part in raw.chunks(raw.len().div_ceil(3)) { file.extend(member(part)); }
            } else { file.extend(member(&raw)); }
            if i % 7 == 0 { file.extend(EOF_BLOCK); }
        }
    }
    file.extend(EOF_BLOCK);
    file
}

#[test]
fn synthetic_boundaries_and_errors() {
    let temp = Temp::new("synthetic");
    let path = temp.0.join("input.bam");
    for records in [false, true] {
        std::fs::write(&path, synthetic(records)).unwrap();
        compare(&path, None);
        assert_eq!(bai_htsjdk_threads(&path, 1).unwrap(), bai_htsjdk(&path).unwrap());
    }
    let good = synthetic(true);
    let blocks = split_blocks(&good).unwrap();
    let mut corrupt = good.clone();
    let middle = &blocks[blocks.len() / 2];
    corrupt[middle.end - 8] ^= 1; // CRC of a middle data member.
    let truncated = good[..middle.start + 20].to_vec();
    for bad in [corrupt, truncated, good[..good.len() - 1].to_vec()] {
        std::fs::write(&path, bad).unwrap();
        let serial = bai_htsjdk_threads(&path, 1).unwrap_err();
        for threads in counts() {
            let error = bai_htsjdk_threads(&path, threads).unwrap_err();
            assert_eq!(error.kind(), serial.kind());
            assert_eq!(error.to_string(), serial.to_string());
            let out = temp.0.join("failed.bai");
            assert!(write_bai_htsjdk_threads(&path, &out, threads).is_err());
            assert!(!out.exists());
        }
    }
    // Historical behavior: physical EOF at a member boundary is accepted.
    // Preserve this rather than silently tightening the serial API contract.
    std::fs::write(&path, &good[..good.len() - EOF_BLOCK.len()]).unwrap();
    compare(&path, None);
}

/// Real BAMs at one and several threads; the sarek run's own indexes are the oracle.
/// `NOMICS_TIER0_RUN` is a sarek tier0 run directory and `NOMICS_TIER1_RECAL_BAM` a
/// tier1 recalibrated BAM; both default to the fixture layout under the home directory.
#[test]
fn fixture_bams() {
    let home = PathBuf::from(std::env::var_os("HOME").unwrap());
    let place = |variable: &str, default: &str| {
        std::env::var_os(variable).map_or_else(|| home.join(default), PathBuf::from)
    };
    let tier0 = place("NOMICS_TIER0_RUN", "omics-fixtures/sarek-tier0/r1").join("results/preprocessing");
    let cases = [
        (tier0.join("markduplicates/HG002_WES/HG002_WES.md.bam"), true),
        (tier0.join("recalibrated/HG002_WES/HG002_WES.recal.bam"), true),
        (place("NOMICS_TIER1_RECAL_BAM", "omics-fixtures/gvcf-tier1/recal/HG002_WES.recal.bam"), false),
        (home.join("omics/runs/somatic/m2-chr19/HCC1395_WES.chr19.bam"), false),
        (home.join("omics/runs/somatic/m2-chr19/HCC1395BL_WES.chr19.bam"), false),
        (home.join("omics/runs/somatic/m2-chr13/HCC1395_WES.chr13.bam"), false),
        (home.join("omics/runs/somatic/m2-chr13/HCC1395BL_WES.chr13.bam"), false),
    ];
    for (path, oracle) in cases {
        if !fixtures::check(path.is_file(), path.display()) { continue; }
        let golden = path.with_extension("bam.bai");
        if oracle && !fixtures::check(golden.is_file(), golden.display()) { continue; }
        compare(&path, oracle.then_some(golden.as_path()));
    }
}
