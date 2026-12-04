use std::fs::{self, File};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

use nomics_hc::activity::{Region, RegionSink, traverse};
use nomics_hc::jrandom::JavaRandom;
use nomics_hc::reads::{Intervals, MAX_READS_PER_START, read_stream};
use nomics_io::bam::{BinRule, Header, Record, RecordSet, Reference, Value, write_raw_record};
use nomics_io::bgzf::{ParallelBgzfReader, ParallelBgzfWriter};

const STARTS: [usize; 4] = [100, 700, 1300, 1900];
const CONTIG_LENGTH: usize = 2200;

struct Fixture(PathBuf);

impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn bgzf(path: &Path, data: &[u8]) {
    let mut writer = ParallelBgzfWriter::new(File::create(path).unwrap(), 1);
    writer.write_all(data).unwrap();
    writer.finish().unwrap();
}

fn fixture() -> Fixture {
    let root = std::env::temp_dir().join(format!("nomics-hc-overlap-{}", std::process::id()));
    let _ = fs::remove_dir_all(&root);
    fs::create_dir(&root).unwrap();
    let fixture = Fixture(root);
    let root = &fixture.0;
    let mut state = 1u32;
    let reference: Vec<_> = (0..CONTIG_LENGTH)
        .map(|_| {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            b"ACGT"[(state >> 30) as usize]
        })
        .collect();

    let mut fasta = b">chr1\n".to_vec();
    fasta.extend(&reference);
    fasta.push(b'\n');
    fs::write(root.join("ref.fa"), fasta).unwrap();
    fs::write(
        root.join("ref.fa.fai"),
        format!(
            "chr1\t{CONTIG_LENGTH}\t6\t{CONTIG_LENGTH}\t{}\n",
            CONTIG_LENGTH + 1
        ),
    )
    .unwrap();

    let mut records = Vec::new();
    let mut raw = Vec::new();
    for (group, start) in STARTS.into_iter().enumerate() {
        fs::write(
            root.join(format!("{group}.bed")),
            format!("chr1\t{}\t{}\n", start - 25, start + 150),
        )
        .unwrap();
        let mut seq = reference[start..start + 100].to_vec();
        seq[55] = if seq[55] == b'A' { b'C' } else { b'A' };
        for read in 0..MAX_READS_PER_START + 20 {
            let record = Record {
                ref_id: 0,
                pos: start as i32,
                mapq: 60,
                flag: if read % 2 == 0 { 0 } else { 16 },
                next_ref_id: -1,
                next_pos: -1,
                tlen: 0,
                read_name: format!("r{group}-{read}").into_bytes(),
                cigar: vec![100 << 4],
                seq: seq.clone(),
                qual: vec![40; 100],
                tags: vec![(*b"RG", Value::String(b"sample".to_vec()))],
            };
            raw.clear();
            record.encode(BinRule::Sam, &mut raw).unwrap();
            write_raw_record(&mut records, &raw).unwrap();
        }
    }
    let bam = RecordSet::from_parts(
        Header {
            text: format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{CONTIG_LENGTH}\n@RG\tID:sample\tSM:sample\n").into_bytes(),
            refs: vec![Reference { name: b"chr1".to_vec(), len: CONTIG_LENGTH as u32 }],
        },
        &records,
    )
    .unwrap();
    bam.write(&root.join("reads.bam"), 1).unwrap();

    // Empty dbSNP VCF and a TBI header with no indexed references.
    bgzf(
        &root.join("sites.vcf.gz"),
        b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    );
    let mut tbi = b"TBI\x01".to_vec();
    for field in [0i32, 2, 1, 2, 0, i32::from(b'#'), 0, 0] {
        tbi.extend(field.to_le_bytes());
    }
    bgzf(&root.join("sites.vcf.gz.tbi"), &tbi);

    // Verify that the fixture reaches the downsampler, even if its read
    // filters change in the future.
    struct IgnoreCalls;
    impl RegionSink for IgnoreCalls {
        fn on_call(&mut self, _: &Region, _: &[u32], _: &mut JavaRandom) -> std::io::Result<()> {
            Ok(())
        }
    }
    let contigs = [(b"chr1".to_vec(), CONTIG_LENGTH as i64)];
    let lens = [CONTIG_LENGTH as i64];
    let intervals = Intervals::from_bed(&root.join("0.bed"), &contigs).unwrap();
    let reads = read_stream(&bam, &intervals, &lens).unwrap();
    let traversal = traverse(
        &bam,
        &reads,
        &intervals.unpadded,
        &|_, pos| reference[pos as usize - 1],
        &lens,
        &mut JavaRandom::gatk(),
        &mut IgnoreCalls,
        1,
    )
    .unwrap();
    assert_eq!(traversal.draws, 20);
    fixture
}

fn run_with_timeout(command: &mut Command, log: &Path) -> std::process::ExitStatus {
    let mut process = command
        .stdout(Stdio::null())
        .stderr(File::create(log).unwrap())
        .spawn()
        .unwrap();
    let deadline = Instant::now() + Duration::from_secs(20);
    loop {
        if let Some(status) = process.try_wait().unwrap() {
            return status;
        }
        if Instant::now() >= deadline {
            process.kill().unwrap();
            process.wait().unwrap();
            panic!(
                "HaplotypeCaller timed out: {}",
                fs::read_to_string(log).unwrap()
            );
        }
        std::thread::sleep(Duration::from_millis(10));
    }
}

#[test]
fn vcf_and_gvcf_bytes_match_across_depths_with_downsampling() {
    let fixture = fixture();
    let root = &fixture.0;
    for mode in ["vcf", "gvcf"] {
        let mut baseline = None;
        for depth in ["1", "4"] {
            for timing in [false, true] {
                let output = format!("{mode}-{depth}-{timing}.gz");
                let log = root.join("hc.log");
                let mut command = Command::new(env!("CARGO_BIN_EXE_nomics"));
                command
                    .current_dir(root)
                    .args([
                        "hc",
                        "--input",
                        "reads.bam",
                        "--reference",
                        "ref.fa",
                        "--dbsnp",
                        "sites.vcf.gz",
                        "--threads",
                        "2",
                        "--output",
                        &output,
                    ])
                    .env_remove("NOMICS_HC_OVERLAP")
                    .env_remove("NOMICS_GVCF_SERIAL")
                    .env_remove("NOMICS_TIMING")
                    .env("NOMICS_HC_OVERLAP_DEPTH", depth)
                    .env("NOMICS_HC_GROUP_THREADS", "2");
                for group in 0..STARTS.len() {
                    command.args(["--intervals", &format!("{group}.bed")]);
                }
                if mode == "gvcf" {
                    command.arg("--emit-gvcf");
                }
                if timing {
                    command.env("NOMICS_TIMING", "1");
                }
                let status = run_with_timeout(&mut command, &log);
                let log = fs::read_to_string(log).unwrap();
                assert!(status.success(), "{output}: {log}");
                assert!(log.contains(&format!("haplotypecaller overlap depth {depth}")));
                assert_eq!(
                    log.matches("hc group index=").count(),
                    if timing { 4 } else { 0 }
                );
                let bytes = fs::read(root.join(&output)).unwrap();
                if let Some(expected) = &baseline {
                    assert!(
                        &bytes == expected,
                        "{output} differs from depth 1, timing off"
                    );
                } else {
                    let mut text = Vec::new();
                    ParallelBgzfReader::new(File::open(root.join(&output)).unwrap(), 1)
                        .read_to_end(&mut text)
                        .unwrap();
                    assert!(
                        text.split(|&b| b == b'\n')
                            .any(|l| l.starts_with(b"chr1\t"))
                    );
                    baseline = Some(bytes);
                }
            }
        }
    }
}
