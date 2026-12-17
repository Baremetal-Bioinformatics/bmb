//! The in-memory intake must be bit-identical to the BAM path: the same
//! records pushed as `TranscriptAlignment` groups give the same
//! `Quantification` (floats compared by bits) and the same output bytes.
#[path = "../../../test-support/fixtures.rs"]
mod fixture;
use std::path::{Path, PathBuf};

use bmb_io::bam::{BinRule, Header, IntType, Record, RecordSet, Reference, Value};
use bmb_quant::{
    FragmentBatch, FragmentSink, GeneMap, GeneMapSource, InMemoryOptions, LibraryType, Options,
    Quantification, TranscriptAlignment, TranscriptInfo, quantify, quantify_in_memory, run,
    run_in_memory, run_star_salmon, validate_transcripts_fasta,
};

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    fn range(&mut self, lo: i64, hi: i64) -> i64 {
        lo + self.below((hi - lo) as u64) as i64
    }
}

/// Transcript lengths, including a very short one and one that gets no reads.
const LENGTHS: [u32; 12] = [
    1500, 900, 2400, 3000, 60, 1200, 700, 2000, 1800, 450, 2600, 1000,
];
const READ: i32 = 75;

fn transcripts() -> Vec<TranscriptInfo> {
    LENGTHS
        .iter()
        .enumerate()
        .map(|(i, &len)| TranscriptInfo {
            name: format!("tx{i}"),
            len,
        })
        .collect()
}

struct Builder {
    rng: Lcg,
    records: Vec<Record>,
    /// Read 1 / read 2 strand of a correctly oriented fragment.
    read1_forward: bool,
    read2_forward: bool,
}

impl Builder {
    fn record(&self, name: &str, tid: i32, pos: i32, flag: u16) -> Record {
        Record {
            ref_id: tid,
            pos,
            mapq: 255,
            flag,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: name.as_bytes().to_vec(),
            cigar: vec![(READ as u32) << 4],
            seq: vec![b'A'; READ as usize],
            qual: vec![30; READ as usize],
            tags: vec![],
        }
    }

    fn tags(record: &mut Record, hi: Option<i64>, score: Option<i64>) {
        if let Some(hi) = hi {
            record.tags.push((*b"NH", Value::Int(IntType::U8, 3)));
            record.tags.push((*b"HI", Value::Int(IntType::U8, hi)));
        }
        if let Some(s) = score {
            let ty = if s < 0 { IntType::I8 } else { IntType::U8 };
            record.tags.push((*b"AS", Value::Int(ty, s)));
        }
    }

    /// A proper pair on `tid`; `flip` swaps both strands (an incompatible pair).
    #[allow(clippy::too_many_arguments)]
    fn pair(
        &mut self,
        name: &str,
        tid: usize,
        hi: Option<i64>,
        score: Option<(i64, i64)>,
        flip: bool,
        long: bool,
    ) -> [Record; 2] {
        let len = LENGTHS[tid] as i64;
        let max_tlen = if long { 1400 } else { 650 };
        let tlen =
            self.rng
                .range(READ as i64 + 5, max_tlen.min(len).max(READ as i64 + 6)) as i32;
        let start = self.rng.range(0, (len - tlen as i64).max(1)) as i32;
        let end = start + tlen - READ;
        let (fw1, fw2) = if flip {
            (!self.read1_forward, !self.read2_forward)
        } else {
            (self.read1_forward, self.read2_forward)
        };
        // The forward-strand mate of an inward pair is the leftmost one.
        let (pos1, pos2) = if fw1 { (start, end) } else { (end, start) };
        let strands =
            |own: bool, mate: bool| (if own { 0 } else { 16 }) | (if mate { 0 } else { 32 });
        let mut a = self.record(name, tid as i32, pos1, 1 | 2 | 64 | strands(fw1, fw2));
        let mut b = self.record(name, tid as i32, pos2, 1 | 2 | 128 | strands(fw2, fw1));
        a.next_ref_id = tid as i32;
        b.next_ref_id = tid as i32;
        a.next_pos = pos2;
        b.next_pos = pos1;
        let signed = if pos1 <= pos2 { tlen } else { -tlen };
        a.tlen = signed;
        b.tlen = -signed;
        Self::tags(&mut a, hi, score.map(|s| s.0));
        Self::tags(&mut b, hi, score.map(|s| s.1));
        [a, b]
    }

    fn orphan(
        &mut self,
        name: &str,
        tid: usize,
        read1: bool,
        forward: bool,
        hi: Option<i64>,
    ) -> Record {
        let pos = self.rng.range(0, (LENGTHS[tid] as i64 - 10).max(1)) as i32;
        let mut r = self.record(
            name,
            tid as i32,
            pos,
            1 | 8 | if read1 { 64 } else { 128 } | if forward { 0 } else { 16 },
        );
        Self::tags(
            &mut r,
            hi,
            if self.rng.below(2) == 0 {
                Some(-(self.rng.below(5) as i64))
            } else {
                None
            },
        );
        r
    }

    fn tid(&mut self) -> usize {
        // tx11 gets no reads; tx4 (60 bp) only occasionally.
        loop {
            let t = self.rng.below(11) as usize;
            if t != 4 || self.rng.below(8) == 0 {
                return t;
            }
        }
    }

    fn paired_fragment(&mut self, i: usize) {
        let name = format!("frag{i}");
        let kind = self.rng.below(100);
        let score =
            |rng: &mut Lcg| (rng.below(2) == 0).then(|| (rng.range(-6, 1), rng.range(-6, 1)));
        match kind {
            0..=49 => {
                let tid = self.tid();
                let s = score(&mut self.rng);
                let long = self.rng.below(20) == 0;
                let p = self.pair(&name, tid, None, s, false, long);
                self.records.extend(p);
            }
            50..=64 => {
                // Multi-mapper with HI, scores differing per placement.
                let k = 2 + self.rng.below(3) as i64;
                for hi in 1..=k {
                    let tid = self.tid();
                    let s = score(&mut self.rng);
                    let p = self.pair(&name, tid, Some(hi), s, false, false);
                    self.records.extend(p);
                }
            }
            65..=70 => {
                // Multi-mapper without HI, mates interleaved r1 r1 r2 r2.
                let t1 = self.tid();
                let t2 = self.tid();
                let [a1, b1] = self.pair(&name, t1, None, None, false, false);
                let [a2, b2] = self.pair(&name, t2, None, None, false, false);
                self.records.extend([a1, a2, b1, b2]);
            }
            71..=78 => {
                let tid = self.tid();
                let read1 = self.rng.below(2) == 0;
                let fw = self.rng.below(2) == 0;
                let r = self.orphan(&name, tid, read1, fw, None);
                self.records.push(r);
            }
            79..=82 => {
                // Mates on different transcripts: two orphans.
                let (t1, t2) = (self.tid(), self.tid());
                let mut a = self.orphan(&name, t1, true, self.read1_forward, None);
                let mut b = self.orphan(&name, t2, false, self.read2_forward, None);
                a.flag &= !8;
                b.flag &= !8;
                a.next_ref_id = t2 as i32;
                a.next_pos = b.pos;
                b.next_ref_id = t1 as i32;
                b.next_pos = a.pos;
                self.records.extend([a, b]);
            }
            83..=89 => {
                // Incompatible orientation, sometimes alongside a compatible placement.
                let tid = self.tid();
                let p = self.pair(&name, tid, Some(1), None, true, false);
                self.records.extend(p);
                if self.rng.below(2) == 0 {
                    let tid = self.tid();
                    let p = self.pair(&name, tid, Some(2), None, false, false);
                    self.records.extend(p);
                }
            }
            90..=93 => {
                // A pair plus an orphan placement: RAD status becomes Pair.
                let tid = self.tid();
                let p = self.pair(&name, tid, Some(1), Some((0, 0)), false, false);
                self.records.extend(p);
                let tid = self.tid();
                let r = self.orphan(&name, tid, false, self.read2_forward, Some(2));
                self.records.push(r);
            }
            94..=96 => {
                // Mapped pair plus an unmapped record in the same group.
                let tid = self.tid();
                let p = self.pair(&name, tid, None, None, false, false);
                self.records.extend(p);
                let mut u = self.record(&name, -1, -1, 1 | 4 | 8 | 128);
                u.cigar.clear();
                self.records.push(u);
            }
            _ => {
                // An all-unmapped group still counts as processed.
                for flag in [1 | 4 | 8 | 64, 1 | 4 | 8 | 128] {
                    let mut u = self.record(&name, -1, -1, flag);
                    u.cigar.clear();
                    self.records.push(u);
                }
            }
        }
    }

    fn single_fragment(&mut self, i: usize) {
        let name = format!("read{i}");
        let kind = self.rng.below(100);
        let single = |b: &mut Self, tid: usize, forward: bool, hi: Option<i64>| {
            let pos = b.rng.range(0, (LENGTHS[tid] as i64 - READ as i64).max(1)) as i32;
            let mut r = b.record(&name, tid as i32, pos, if forward { 0 } else { 16 });
            let s = (b.rng.below(2) == 0).then(|| b.rng.range(-8, 1));
            Self::tags(&mut r, hi, s);
            if b.rng.below(10) == 0 {
                r.cigar = vec![40 << 4, 200 << 4 | 3, 35 << 4];
            }
            b.records.push(r);
        };
        let sense = self.read1_forward;
        match kind {
            0..=59 => {
                let tid = self.tid();
                single(self, tid, sense, None);
            }
            60..=79 => {
                let k = 2 + self.rng.below(3) as i64;
                for hi in 1..=k {
                    let tid = self.tid();
                    single(self, tid, sense, Some(hi));
                }
            }
            80..=91 => {
                let tid = self.tid();
                single(self, tid, !sense, Some(1));
                if self.rng.below(2) == 0 {
                    let tid = self.tid();
                    single(self, tid, sense, Some(2));
                }
            }
            _ => {
                let mut u = self.record(&name, -1, -1, 4);
                u.cigar.clear();
                self.records.push(u);
            }
        }
    }
}

fn records(seed: u64, fragments: usize, paired: bool, read1_forward: bool) -> Vec<Record> {
    let mut b = Builder {
        rng: Lcg(seed),
        records: Vec::new(),
        read1_forward,
        read2_forward: !read1_forward,
    };
    for i in 0..fragments {
        if paired {
            b.paired_fragment(i);
        } else {
            b.single_fragment(i);
        }
    }
    b.records
}

/// The BAM reader's integer-tag rule: the first occurrence, as `i32`.
fn int_tag(r: &Record, key: &[u8; 2]) -> Option<i32> {
    match &r.tags.iter().find(|(k, _)| k == key)?.1 {
        Value::Int(_, v) => i32::try_from(*v).ok(),
        _ => None,
    }
}

fn twin(r: &Record) -> TranscriptAlignment {
    TranscriptAlignment {
        tid: r.ref_id as u32,
        pos: r.pos,
        flag: r.flag,
        mate_tid: r.next_ref_id,
        mate_pos: r.next_pos,
        tlen: r.tlen,
        ref_span: bmb_io::bam::reference_length(&r.cigar),
        score: int_tag(r, b"AS"),
        hi: int_tag(r, b"HI"),
    }
}

/// Consecutive same-QNAME groups, as the BAM scanner forms fragments.
fn groups(records: &[Record]) -> Vec<Vec<TranscriptAlignment>> {
    records
        .chunk_by(|a, b| a.read_name == b.read_name)
        .map(|g| g.iter().map(twin).collect())
        .collect()
}

fn sink(groups: &[Vec<TranscriptAlignment>], n: usize) -> FragmentSink {
    let mut sink = FragmentSink::new(n);
    for g in groups {
        sink.push_fragment(g).unwrap();
    }
    sink
}

/// Workers encode contiguous chunks; one thread commits them in order.
fn parallel_sink(groups: &[Vec<TranscriptAlignment>], n: usize, chunk: usize) -> FragmentSink {
    let batches: Vec<FragmentBatch> = std::thread::scope(|s| {
        let handles: Vec<_> = groups
            .chunks(chunk)
            .map(|part| {
                s.spawn(move || {
                    let mut batch = FragmentBatch::new(n);
                    for g in part {
                        batch.push_fragment(g).unwrap();
                    }
                    batch
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut sink = FragmentSink::new(n);
    for mut b in batches {
        sink.commit(&mut b).unwrap();
    }
    sink
}

struct Fixture {
    dir: PathBuf,
}

impl Fixture {
    fn new(tag: &str, records: &[Record]) -> Self {
        let dir =
            std::env::temp_dir().join(format!("bmb-quant-mem-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let mut fa = String::new();
        for t in transcripts() {
            fa.push_str(&format!(
                ">{} desc\n{}\n",
                t.name,
                "ACGT".repeat(t.len as usize / 4 + 1)
            ));
        }
        std::fs::write(dir.join("tx.fa"), fa).unwrap();
        // tx7 and tx10 are absent, so genemap_unmatched_txps.json is written.
        let mut gtf = String::from("#!genome-build test\n");
        for i in [0usize, 1, 2, 3, 4, 5, 6, 8, 9, 11] {
            gtf.push_str(&format!(
                "chr1\tsrc\texon\t1\t10\t.\t+\t.\tgene_id \"g{}\"; transcript_id \"tx{i}\";\n",
                i / 3
            ));
        }
        std::fs::write(dir.join("genes.gtf"), gtf).unwrap();
        let header = Header {
            text: b"@HD\tVN:1.4\n".to_vec(),
            refs: transcripts()
                .into_iter()
                .map(|t| Reference {
                    name: t.name.into_bytes(),
                    len: t.len,
                })
                .collect(),
        };
        let mut bytes = Vec::new();
        for r in records {
            let mut raw = Vec::new();
            r.encode(BinRule::Sam, &mut raw).unwrap();
            bytes.extend_from_slice(&(raw.len() as i32).to_le_bytes());
            bytes.extend(raw);
        }
        RecordSet::from_parts(header, &bytes)
            .unwrap()
            .write(&dir.join("aln.bam"), 2)
            .unwrap();
        Self { dir }
    }

    fn options(&self, lib: &str, prior: f64, out: &str) -> Options {
        Options {
            transcripts: self.dir.join("tx.fa"),
            alignments: self.dir.join("aln.bam"),
            gene_map: Some(self.dir.join("genes.gtf")),
            output: self.dir.join(out),
            lib_type: lib.to_owned(),
            incompat_prior: prior,
            threads: 3,
        }
    }

    fn in_memory(&self, lib: &str, prior: f64, out: &str) -> InMemoryOptions {
        InMemoryOptions {
            output: self.dir.join(out),
            lib_type: lib.to_owned(),
            incompat_prior: prior,
            threads: 3,
        }
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        if !std::thread::panicking() {
            let _ = std::fs::remove_dir_all(&self.dir);
        }
    }
}

fn bits(values: &[f64]) -> Vec<u64> {
    values.iter().map(|v| v.to_bits()).collect()
}

fn assert_same(a: &Quantification, b: &Quantification, what: &str) {
    assert_eq!(a.names, b.names, "{what}: names");
    assert_eq!(&a.lengths[..], &b.lengths[..], "{what}: lengths");
    assert_eq!(
        bits(&a.effective_lengths),
        bits(&b.effective_lengths),
        "{what}: effective lengths"
    );
    assert_eq!(bits(&a.counts), bits(&b.counts), "{what}: counts");
    assert_eq!(bits(&a.tpm), bits(&b.tpm), "{what}: tpm");
    assert_eq!(bits(&a.fragment_pmf), bits(&b.fragment_pmf), "{what}: fld");
    assert_eq!(&a.unique[..], &b.unique[..], "{what}: unique");
    assert_eq!(&a.ambiguous[..], &b.ambiguous[..], "{what}: ambiguous");
    assert_eq!(
        (
            a.num_processed,
            a.num_mapped,
            a.num_compatible,
            a.num_incompatible
        ),
        (
            b.num_processed,
            b.num_mapped,
            b.num_compatible,
            b.num_incompatible
        ),
        "{what}: fragment counts"
    );
    assert_eq!(a.format_counts, b.format_counts, "{what}: format counts");
    assert_eq!(
        a.expected_format, b.expected_format,
        "{what}: expected format"
    );
    assert_eq!(
        (a.num_eq_classes, a.iterations, a.converged),
        (b.num_eq_classes, b.iterations, b.converged),
        "{what}: inference"
    );
}

/// Written by `run` and `run_star_salmon` but not by `run_in_memory`.
const REPORTS: [&str; 4] = [
    "aux_info/meta_info.json",
    "cmd_info.json",
    "libParams/flenDist.txt",
    "logs/salmon_quant.log",
];

/// The run reports agree except for run times, memory, paths and the BAM's
/// program records, which only the BAM path can know.
fn assert_same_reports(a: &Path, b: &Path) {
    let read = |dir: &Path, f: &str| std::fs::read_to_string(dir.join(f)).unwrap();
    let meta = |dir: &Path| {
        let mut v: serde_json::Value =
            serde_json::from_str(&read(dir, "aux_info/meta_info.json")).unwrap();
        let fields = v.as_object_mut().unwrap();
        for key in ["start_time", "end_time", "total_time_seconds", "peak_rss_kb"] {
            assert!(fields.remove(key).is_some(), "{key}");
        }
        for key in ["meta_info_complete", "incomplete_meta_info_fields", "alignment_provenance"] {
            fields.remove(key);
        }
        v
    };
    assert_eq!(meta(a), meta(b), "{} vs {}", a.display(), b.display());
    let log = |dir: &Path| {
        let text = read(dir, "logs/salmon_quant.log");
        let timed = |l: &&str| !l.starts_with("start:") && !l.starts_with("end:");
        text.lines().filter(timed).map(str::to_owned).collect::<Vec<_>>()
    };
    assert_eq!(log(a), log(b), "{} vs {}", a.display(), b.display());
    assert!(read(a, "libParams/flenDist.txt") == read(b, "libParams/flenDist.txt"));
    assert!(b.join("cmd_info.json").is_file());
}

/// Every file under `a` exists under `b` with the same bytes, and vice versa.
/// Leaves out the run reports, which `assert_same_reports` compares.
fn assert_same_files(a: &Path, b: &Path) {
    fn walk(root: &Path, dir: &Path, out: &mut Vec<PathBuf>) {
        for entry in std::fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                walk(root, &path, out);
            } else {
                out.push(path.strip_prefix(root).unwrap().to_owned());
            }
        }
    }
    let (mut fa, mut fb) = (Vec::new(), Vec::new());
    walk(a, a, &mut fa);
    walk(b, b, &mut fb);
    for files in [&mut fa, &mut fb] {
        files.retain(|f| !REPORTS.iter().any(|r| f == Path::new(r)));
        files.sort();
    }
    assert_eq!(fa, fb, "{} vs {}", a.display(), b.display());
    for f in &fa {
        assert!(
            std::fs::read(a.join(f)).unwrap() == std::fs::read(b.join(f)).unwrap(),
            "{} differs between {} and {}",
            f.display(),
            a.display(),
            b.display()
        );
    }
}

fn check_library(fx: &Fixture, records: &[Record], lib: &str, prior: f64) {
    let tag = format!("{lib}-{prior}");
    let n = LENGTHS.len();
    let groups = groups(records);
    let bam = run(&fx.options(lib, prior, &format!("bam-{tag}"))).unwrap();
    for f in [
        "quant.sf",
        "quant.genes.sf",
        "lib_format_counts.json",
        "aux_info/ambig_info.tsv",
        "aux_info/fld.gz",
        "aux_info/genemap_unmatched_txps.json",
    ] {
        assert!(fx.dir.join(format!("bam-{tag}")).join(f).is_file(), "{f}");
    }

    // Sequential push with the gene map parsed during inference.
    let mem = run_in_memory(
        &transcripts(),
        sink(&groups, n),
        &fx.in_memory(lib, prior, &format!("mem-{tag}")),
        Some(GeneMapSource::Path(&fx.dir.join("genes.gtf"))),
    )
    .unwrap();
    assert_same(&bam, &mem, &tag);
    assert_same_files(
        &fx.dir.join(format!("bam-{tag}")),
        &fx.dir.join(format!("mem-{tag}")),
    );

    // Parallel batches with a preloaded, shared gene map.
    let map = GeneMap::load(&fx.dir.join("genes.gtf")).unwrap();
    for chunk in [1, 7, 500] {
        let par = run_in_memory(
            &transcripts(),
            parallel_sink(&groups, n, chunk),
            &fx.in_memory(lib, prior, &format!("par-{tag}-{chunk}")),
            Some(GeneMapSource::Loaded(&map)),
        )
        .unwrap();
        assert_same(&bam, &par, &format!("{tag} chunk {chunk}"));
        assert_same_files(
            &fx.dir.join(format!("bam-{tag}")),
            &fx.dir.join(format!("par-{tag}-{chunk}")),
        );
    }

    // The nf-core entry point writes the same files and the same reports.
    let star = run_star_salmon(
        &transcripts(),
        sink(&groups, n),
        &fx.in_memory(lib, prior, &format!("star-{tag}")),
        &map,
        "sample",
    )
    .unwrap();
    assert_same(&bam, &star, &format!("{tag} star_salmon"));
    let dirs = ["bam", "star"].map(|d| fx.dir.join(format!("{d}-{tag}")));
    assert_same_files(&dirs[0], &dirs[1]);
    assert_same_reports(&dirs[0], &dirs[1]);

    // Quantify-only entry points agree too.
    let q = quantify(&fx.options(lib, prior, "unused")).unwrap();
    let m = quantify_in_memory(
        &transcripts(),
        sink(&groups, n),
        &fx.in_memory(lib, prior, "unused"),
    )
    .unwrap();
    assert_same(&q, &m, &format!("{tag} quantify"));
    assert!(!fx.dir.join("unused").exists());
}

#[test]
fn paired_end_libraries_match_the_bam_path_bit_for_bit() {
    // ISR-oriented data: read 1 reverse, read 2 forward (dUTP).
    let records = records(11, 4000, true, false);
    let fx = Fixture::new("pe-isr", &records);
    let s = sink(&groups(&records), LENGTHS.len());
    assert_eq!(s.detected_library_type(), Some(LibraryType::Isr));
    let formats = s.unique_pair_formats();
    let (sense, antisense) =
        (formats[LibraryType::Isf as usize], formats[LibraryType::Isr as usize]);
    let bias = s.strand_mapping_bias().unwrap();
    assert_eq!(bias, sense as f64 / (sense + antisense) as f64);
    assert!(bias < 0.5);
    assert!(s.unique_pair_formats()[LibraryType::Isr as usize] > 1000);
    for (lib, prior) in [
        ("ISR", 0.0),
        ("ISF", 0.0),
        ("IU", 0.0),
        ("A", 0.0),
        ("a", 0.0),
        ("ISR", 0.05),
        ("SR", 0.0),
    ] {
        check_library(&fx, &records, lib, prior);
    }
    let a = quantify(&fx.options("A", 0.0, "unused")).unwrap();
    assert_eq!(a.expected_format, "ISR");
    assert!(a.num_incompatible > 0 && a.num_compatible > 0);
    assert!(a.ambiguous.iter().any(|&c| c > 0));
    assert!(a.counts[11] == 0.0 && a.counts.iter().filter(|&&c| c > 0.0).count() >= 10);
}

#[test]
fn isf_oriented_auto_detection_matches() {
    let records = records(23, 2500, true, true);
    let fx = Fixture::new("pe-isf", &records);
    let s = sink(&groups(&records), LENGTHS.len());
    assert_eq!(s.detected_library_type(), Some(LibraryType::Isf));
    let formats = s.unique_pair_formats();
    let (sense, antisense) =
        (formats[LibraryType::Isf as usize], formats[LibraryType::Isr as usize]);
    let bias = s.strand_mapping_bias().unwrap();
    assert_eq!(bias, sense as f64 / (sense + antisense) as f64);
    assert!(bias > 0.5);
    for (lib, prior) in [("A", 0.0), ("ISF", 0.0), ("IU", 0.01)] {
        check_library(&fx, &records, lib, prior);
    }
}

#[test]
fn single_end_libraries_match_the_bam_path_bit_for_bit() {
    let records = records(5, 3000, false, false);
    let fx = Fixture::new("se-sr", &records);
    // Alignment-mode A resolves only from unique proper pairs.
    assert_eq!(
        sink(&groups(&records), LENGTHS.len()).detected_library_type(),
        None
    );
    for (lib, prior) in [
        ("SR", 0.0),
        ("SF", 0.0),
        ("U", 0.0),
        ("SR", 0.2),
        ("A", 0.0),
    ] {
        check_library(&fx, &records, lib, prior);
    }
    let q = quantify(&fx.options("SR", 0.0, "unused")).unwrap();
    assert!(q.num_incompatible > 0 && q.ambiguous.iter().any(|&c| c > 0));
}

#[test]
fn rejects_mismatched_inputs_and_validates_the_fasta() {
    let records = records(3, 50, true, false);
    let fx = Fixture::new("errors", &records);
    let n = LENGTHS.len();
    let opts = fx.in_memory("ISR", 0.0, "err");
    let short = &transcripts()[..n - 1];
    assert_eq!(
        quantify_in_memory(short, sink(&groups(&records), n), &opts)
            .unwrap_err()
            .kind(),
        std::io::ErrorKind::InvalidInput
    );
    assert!(quantify_in_memory(&[], FragmentSink::new(0), &opts).is_err());
    let mut bad = opts.clone();
    bad.threads = 0;
    assert!(quantify_in_memory(&transcripts(), FragmentSink::new(n), &bad).is_err());
    bad.threads = 1;
    bad.lib_type = "XYZ".into();
    assert!(quantify_in_memory(&transcripts(), FragmentSink::new(n), &bad).is_err());
    // An empty preloaded map is rejected like an empty -g file.
    let empty: GeneMap = std::iter::empty().collect();
    assert!(
        run_in_memory(
            &transcripts(),
            sink(&groups(&records), n),
            &opts,
            Some(GeneMapSource::Loaded(&empty))
        )
        .is_err()
    );
    assert!(!fx.dir.join("err").exists());

    validate_transcripts_fasta(&fx.dir.join("tx.fa"), &transcripts()).unwrap();
    let mut extra = transcripts();
    extra.push(TranscriptInfo {
        name: "missing_tx".into(),
        len: 10,
    });
    let err = validate_transcripts_fasta(&fx.dir.join("tx.fa"), &extra).unwrap_err();
    assert_eq!(err.to_string(), "transcript missing_tx absent from FASTA");

    // A collected map with the same pairs writes the same gene table.
    let pairs: GeneMap = [0usize, 1, 2, 3, 4, 5, 6, 8, 9, 11]
        .iter()
        .map(|i| (format!("tx{i}"), format!("g{}", i / 3)))
        .collect();
    assert_eq!(pairs, GeneMap::load(&fx.dir.join("genes.gtf")).unwrap());
    assert_eq!(pairs.get("tx8"), Some("g2"));
}

/// The real nf-core test BAMs, when present: decoded records pushed in memory
/// reproduce the BAM path's outputs byte for byte.
#[test]
fn rnaseq_fixture_bams_match_in_memory() {
    let root = match std::env::var_os("BMB_RNASEQ_FIXTURE") {
        Some(p) => PathBuf::from(p),
        None => match std::env::var_os("HOME") {
            Some(h) => PathBuf::from(h).join("omics-fixtures/rnaseq-test"),
            None => {
                fixture::check(false, "set BMB_RNASEQ_FIXTURE or HOME");
                return;
            }
        },
    };
    if !fixture::check(
        root.is_dir(),
        format!("{}; provide rnaseq-test fixture", root.display()),
    ) {
        return;
    }
    let out = std::env::temp_dir().join(format!("bmb-quant-mem-fixture-{}", std::process::id()));
    for (sample, lib) in [
        ("WT_REP1", "ISR"),
        ("RAP1_UNINDUCED_REP1", "SR"),
        ("WT_REP2", "A"),
    ] {
        let bam_path = root
            .join("results/star_salmon")
            .join(format!("{sample}.Aligned.toTranscriptome.out.bam"));
        let set = RecordSet::load(&bam_path, 4).unwrap();
        let transcripts: Vec<TranscriptInfo> = set
            .header
            .refs
            .iter()
            .map(|r| TranscriptInfo {
                name: String::from_utf8(r.name.clone()).unwrap(),
                len: r.len,
            })
            .collect();
        let n = transcripts.len();
        let mut sink = FragmentSink::new(n);
        let mut group = Vec::new();
        let mut name: Vec<u8> = Vec::new();
        for i in 0..set.len() {
            let r = Record::decode(set.record(i)).unwrap();
            let mut qname = r.read_name.as_slice();
            if qname.len() > 2 && qname[qname.len() - 2] == b'/' {
                qname = &qname[..qname.len() - 2];
            }
            if i > 0 && qname != name.as_slice() {
                sink.push_fragment(&group).unwrap();
                group.clear();
            }
            name.clear();
            name.extend_from_slice(qname);
            group.push(twin(&r));
        }
        sink.push_fragment(&group).unwrap();
        validate_transcripts_fasta(&root.join("transcriptome.fasta"), &transcripts).unwrap();
        let bam = run(&Options {
            transcripts: root.join("transcriptome.fasta"),
            alignments: bam_path,
            gene_map: Some(root.join("genome_gfp.gtf")),
            output: out.join(format!("{sample}-bam")),
            lib_type: lib.to_owned(),
            incompat_prior: 0.0,
            threads: 4,
        })
        .unwrap();
        let mem = run_in_memory(
            &transcripts,
            sink,
            &InMemoryOptions {
                output: out.join(format!("{sample}-mem")),
                lib_type: lib.to_owned(),
                incompat_prior: 0.0,
                threads: 4,
            },
            Some(GeneMapSource::Path(&root.join("genome_gfp.gtf"))),
        )
        .unwrap();
        assert_same(&bam, &mem, sample);
        assert_same_files(
            &out.join(format!("{sample}-bam")),
            &out.join(format!("{sample}-mem")),
        );
    }
    std::fs::remove_dir_all(out).unwrap();
}
