//! Comprehensive unit tests for Trim Galore 2.3.0 exact parity.

use std::io::Read;
use std::path::PathBuf;

use nomics_io::deflate::FastDeflater;
use nomics_io::gzip::GzReader;

use super::align::{CompiledAdapter, DpScratch, find_3prime_adapter};
use super::detect::{
    BGISEQ, ILLUMINA, NEXTERA, SMALL_RNA, autodetect_adapter_with_max_scan, contains_subsequence,
    detect_poly_g_with_max_scan, has_trailing_poly_g, poly_g_threshold, should_enable_poly_g,
};
use super::fastq::{
    MutableRecord, RecordSlab, compress_gzip_member, paired_end_output_names, report_name,
    strip_fastq_extensions,
};
use super::quality::{homopolymer_trim_index, quality_trim_3prime, quality_trim_3prime_nextseq};
use super::report::{
    JsonReportParams, ReportConfig, format_number, json_escape_string, write_json_report,
    write_text_report,
};
use super::trim::{
    MaxNFilter, PairFilterResult, PairValidationStats, TrimStats, UnpairedLengths,
    filter_paired_end,
};
use super::{
    CallbackSink, Config, DiskFastqSink, NullSink, VecSink, run_paired_files, run_paired_streaming,
};

fn make_temp_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "nomics-trimgalore-test-{tag}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn write_gz_fastq(path: &std::path::Path, content: &[u8]) {
    let mut deflater = FastDeflater::new();
    let mut gz = Vec::new();
    compress_gzip_member(&mut deflater, content, &mut gz);
    std::fs::write(path, gz).unwrap();
}

fn read_gz_to_vec(path: &std::path::Path) -> Vec<u8> {
    let mut out = Vec::new();
    GzReader::open(path).unwrap().read_to_end(&mut out).unwrap();
    out
}

// ── Auto-detection & 999,999 off-by-one boundary ────────────────────────────

#[test]
fn autodetect_999999_cap_quirk_and_polyg_boundary() {
    let dir = make_temp_dir("cap-quirk");
    let fq = dir.join("r1.fq");
    let mut text = String::new();
    // Reads 1..=9: normal ACGT; read 10 (at max_scan=10) has Nextera + poly-G tail.
    // Because autodetect increments and breaks BEFORE probing when reads_scanned >= max_scan,
    // read 10 must NOT be inspected by autodetect, while standalone detect_poly_g DOES inspect it.
    for i in 1..=9 {
        text.push_str(&format!(
            "@r{i}\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n"
        ));
    }
    text.push_str("@r10\nCTGTCTCTTATAGGGGGGGGGG\n+\nIIIIIIIIIIIIIIIIIIIIII\n");
    std::fs::write(&fq, text).unwrap();

    let det = autodetect_adapter_with_max_scan(&fq, None, 10).unwrap();
    assert_eq!(det.reads_scanned, 10);
    assert_eq!(det.adapter, ILLUMINA); // 0 matches -> Illumina fallback
    assert_eq!(det.counts[1].1, 0); // Nextera on read 10 was NOT probed
    assert_eq!(det.poly_g_count, 0); // Poly-G on read 10 was NOT probed

    // Standalone detect_poly_g checks cap AFTER probing, so read 10 IS counted.
    let (pg_count, pg_scanned) = detect_poly_g_with_max_scan(&fq, 10).unwrap();
    assert_eq!(pg_scanned, 10);
    assert_eq!(pg_count, 1);

    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn autodetect_tie_break_order_and_suppression() {
    let dir = make_temp_dir("tiebreak");
    let fq = dir.join("ties.fq");
    // 1 read with Nextera + smallRNA + BGI -> tie between Nextera (1), smallRNA (2), BGI (3);
    // lower index (Nextera) must win.
    let seq = format!("{}{}{}", NEXTERA.seq, SMALL_RNA.seq, BGISEQ.seq);
    let qual = "I".repeat(seq.len());
    let text = format!("@r1\n{seq}\n+\n{qual}\n");
    std::fs::write(&fq, &text).unwrap();

    let det = autodetect_adapter_with_max_scan(&fq, None, 100).unwrap();
    assert_eq!(det.adapter, NEXTERA);
    assert_eq!(det.reads_scanned, 1);
    assert_eq!(det.counts[0].1, 0);
    assert_eq!(det.counts[1].1, 1);
    assert_eq!(det.counts[2].1, 1);
    assert_eq!(det.counts[3].1, 1);

    // Suppression uses inclusive `<=`: winner_count == 1 <= threshold 1 -> suppressed.
    let sup = autodetect_adapter_with_max_scan(&fq, Some(1), 100).unwrap();
    assert!(sup.suppressed);
    assert_eq!(sup.adapter.seq, "");

    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn poly_g_strict_greater_than_threshold() {
    // Golden NA12716_20M boundary: reads_scanned = 1_000_000 -> threshold = 100.
    // poly_g_count == 100 MUST be false; 101 MUST be true.
    assert_eq!(poly_g_threshold(1_000_000), 100);
    assert!(!should_enable_poly_g(100, 1_000_000));
    assert!(should_enable_poly_g(101, 1_000_000));

    // Small file floor: threshold = max(reads / 10_000, 10) = 10.
    assert_eq!(poly_g_threshold(500), 10);
    assert!(!should_enable_poly_g(10, 500));
    assert!(should_enable_poly_g(11, 500));

    // Exact trailing 10 uppercase Gs only.
    assert!(has_trailing_poly_g(b"ACGTGGGGGGGGGG", 10));
    assert!(!has_trailing_poly_g(b"ACGTGGGGGGGGG", 10));
    assert!(!has_trailing_poly_g(b"ACGTgggggggggg", 10));
    assert!(!has_trailing_poly_g(b"ACGTGGGGAGGGGGGGGG", 10));
}

#[test]
fn contains_subsequence_matches_windows() {
    let haystack = b"AAAAGATCGGAAGAGCGGG";
    assert!(contains_subsequence(haystack, b"AGATCGGAAGAGC"));
    assert!(!contains_subsequence(haystack, b"agatcggaagagc"));
    assert!(!contains_subsequence(b"short", b"AGATCGGAAGAGC"));
    assert!(contains_subsequence(b"AGATCGGAAGAGC", b"AGATCGGAAGAGC"));
    assert!(contains_subsequence(b"ACGT", b""));
}

// ── Quality & Homopolymer Trimming ──────────────────────────────────────────

#[test]
fn quality_trim_bwa_ties_and_early_break() {
    // Q30, Q25, Q20, Q15, Q10, Q5 -> strict `>` keeps Q20 (trim_pos = 3).
    let qual = [63u8, 58, 53, 48, 43, 38];
    assert_eq!(quality_trim_3prime(&qual, 20, 33), 3);

    // Early break on running_sum < 0: Q40 at 3' end immediately gives -20 -> break.
    assert_eq!(quality_trim_3prime(b"IIII#IIII", 20, 33), 9);

    // Underflow safety: byte < phred_offset clamps to Q=0.
    assert_eq!(quality_trim_3prime(&[10, 10], 20, 33), 0);

    // NextSeq: trailing Gs contribute +1, not +cutoff, so interior Gs don't overwhelm high-Q A.
    assert_eq!(quality_trim_3prime_nextseq(b"AGGAGG", b"IIIIII", 20, 33), 4);
    assert_eq!(
        quality_trim_3prime_nextseq(b"ACGTGGGG", b"IIIIIIII", 20, 33),
        4
    );

    // Homopolymer poly-A / poly-T / poly-G.
    assert_eq!(homopolymer_trim_index(b"ACGTACGTAAA", b'A', false), 8);
    assert_eq!(homopolymer_trim_index(b"ACGTACGTAA", b'A', false), 10);
    assert_eq!(homopolymer_trim_index(b"TTTTTTTTTTACGT", b'A', true), 10);
    assert_eq!(homopolymer_trim_index(b"ACGTGGGGGAGGGGG", b'G', false), 4);
}

// ── Adapter Alignment & Myers-vs-Scalar Equivalence Fuzz ────────────────────

#[test]
fn adapter_alignment_edge_cases() {
    let adapter = b"AGATCGGAAGAGC";
    // Exact full match.
    let m = find_3prime_adapter(b"ACGTACGTAAGAGATCGGAAGAGC", adapter, 0.1, 1).unwrap();
    assert_eq!((m.read_start, m.read_end, m.overlap, m.errors), (11, 24, 13, 0));

    // Leftmost valid match with 1 error beats later exact match.
    let read = b"CTGTGCCTCTTCCGATTCAGATCGGAAGAGAGTAGAAGCTACACG";
    let m = find_3prime_adapter(read, adapter, 0.1, 1).unwrap();
    assert_eq!((m.read_start, m.overlap, m.errors), (18, 13, 1));

    // 1-base 3' partial match (`--stringency 1`).
    let m = find_3prime_adapter(b"CCCCCCCCCCA", adapter, 0.1, 1).unwrap();
    assert_eq!((m.read_start, m.read_end, m.overlap, m.errors), (10, 11, 1, 0));

    // Full beats partial on tie (or earlier start).
    let m = find_3prime_adapter(b"XXXXXAGATCGGAAGAGCXXXXXAGA", adapter, 0.1, 1).unwrap();
    assert_eq!((m.read_start, m.overlap, m.errors), (5, 13, 0));

    // N is a literal mismatch (cost 1), not a wildcard.
    let m = find_3prime_adapter(b"TTTTTTTTTN", adapter, 0.1, 1);
    assert!(m.is_none());
    let m = find_3prime_adapter(b"TTTTTAGATCNGAAGANC", adapter, 0.1, 1);
    assert!(m.is_none()); // 2 mismatches (N vs G at pos 5 and N vs G at pos 11) > 1
    let m = find_3prime_adapter(b"TTTTTAGATCGGAAGANC", adapter, 0.1, 1).unwrap();
    assert_eq!((m.read_start, m.overlap, m.errors), (5, 13, 1));
}

#[test]
fn myers_fast_path_matches_scalar_dp_exhaustively() {
    // Deterministic xorshift64 PRNG so the test is 100% reproducible and covers
    // full matches, partial matches, indels, Ns, varying error rates, and 64-bp adapters.
    let mut state: u64 = 0xDEAD_BEEF_CAFE_BABEu64;
    let mut next_u64 = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let alphabet = b"ACGTN";

    let adapters: Vec<&[u8]> = vec![
        b"AGATCGGAAGAGC",
        b"CTGTCTCTTATA",
        b"TGGAATTCTCGG",
        b"AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA",
        b"A",
        b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT", // 64 bp
    ];
    let error_rates = [0.0, 0.1, 0.15, 0.2];
    let min_overlaps = [1usize, 3, 5, 10];
    let mut scratch = DpScratch::new();

    for &adapter in &adapters {
        for &er in &error_rates {
            let compiled = CompiledAdapter::new("t".into(), adapter.to_vec(), er);
            for _ in 0..400 {
                let len = (next_u64() % 80) as usize + 1;
                let mut read = vec![0u8; len];
                for b in &mut read {
                    *b = alphabet[(next_u64() as usize) % alphabet.len()];
                }
                // Inject near-adapter fragments ~40% of the time to stress full/partial boundaries.
                if next_u64() % 5 < 2 && len >= 3 {
                    let frag_len = ((next_u64() as usize) % adapter.len()).max(1).min(len);
                    let start = if next_u64() % 2 == 0 {
                        len - frag_len
                    } else {
                        (next_u64() as usize) % (len - frag_len + 1)
                    };
                    read[start..start + frag_len].copy_from_slice(&adapter[..frag_len]);
                    if next_u64() % 2 == 0 {
                        let mut_pos = start + ((next_u64() as usize) % frag_len);
                        read[mut_pos] = b'N';
                    }
                }
                for &mo in &min_overlaps {
                    let fast = compiled.find_3prime_adapter(&read, mo, &mut scratch);
                    let scalar = compiled.scalar_dp(&read, mo, &mut scratch);
                    assert_eq!(
                        fast, scalar,
                        "mismatch for adapter={} er={} mo={} read={}",
                        String::from_utf8_lossy(adapter),
                        er,
                        mo,
                        String::from_utf8_lossy(&read)
                    );
                }
            }
        }
    }
}

// ── Filters & Naming ────────────────────────────────────────────────────────

#[test]
fn paired_filter_and_naming_rules() {
    let mut r1 = MutableRecord::new();
    let mut r2 = MutableRecord::new();
    r1.set_from(b"@r1", b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT", &[b'I'; 40]);
    r2.set_from(b"@r2", b"ACGT", &[b'I'; 4]);

    // R1 >= 35 rescues, R2 < 20 triggers TooShort.
    assert_eq!(
        filter_paired_end(&r1, &r2, 20, None, None, UnpairedLengths::default()),
        PairFilterResult::TooShort {
            r1_ok: true,
            r2_ok: false
        }
    );

    // N-filter rejects whole pair with no rescue.
    r2.set_from(b"@r2", b"NNNNNNNNNNNNNNNNNNNN", &[b'I'; 20]);
    assert_eq!(
        filter_paired_end(
            &r1,
            &r2,
            20,
            None,
            Some(MaxNFilter::Count(2)),
            UnpairedLengths::default()
        ),
        PairFilterResult::TooManyN
    );

    assert_eq!(
        strip_fastq_extensions(std::path::Path::new("NA12716_20M_trimmed_1.fastq.gz")),
        "NA12716_20M_trimmed_1"
    );
    let (v1, v2) = paired_end_output_names(
        std::path::Path::new("/tmp/s_1.fastq.gz"),
        std::path::Path::new("/tmp/s_2.fastq.gz"),
        Some(std::path::Path::new("/out")),
        None,
        true,
    );
    assert_eq!(v1, PathBuf::from("/out/s_1_val_1.fq.gz"));
    assert_eq!(v2, PathBuf::from("/out/s_2_val_2.fq.gz"));
    assert_eq!(
        report_name(
            std::path::Path::new("/tmp/s_1.fastq.gz"),
            Some(std::path::Path::new("/out"))
        ),
        PathBuf::from("/out/s_1.fastq.gz_trimming_report.txt")
    );
}

// ── End-to-End Serial vs Parallel Parity, Streaming Sinks, and Reports ──────

#[test]
fn paired_end_streaming_disk_and_serial_vs_parallel_parity() {
    let dir = make_temp_dir("e2e-parity");
    let r1_in = dir.join("sample_1.fastq.gz");
    let r2_in = dir.join("sample_2.fastq.gz");

    let mut fq1 = Vec::new();
    let mut fq2 = Vec::new();
    // Create 10,000 synthetic pairs (> 2 batches of 4096) exercising:
    // - clean reads
    // - full Illumina adapter hits
    // - 1-bp trailing 'A' adapter hits
    // - 3' low-quality tails
    // - reads that become too short (< 20 bp) while mate is >= 35 bp (triggers parallel unpaired quirk!)
    for i in 0..10_000usize {
        let (s1, q1, s2, q2) = match i % 5 {
            0 => (
                "CGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT",
                "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
                "GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCT",
                "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
            ),
            1 => (
                "CGTACGTACGTACGTACGTACGTACGTACGAGATCGGAAGAGC",
                "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
                "GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCAGATCGGAAGAGC",
                "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
            ),
            2 => (
                "CGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTA",
                "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
                "GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTA",
                "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
            ),
            3 => (
                "CGTACGTACGTACGTACGTACGTACGTACGTACGTACGT",
                "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII#########",
                "GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCT",
                "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII###",
            ),
            _ => (
                // R1 stays 40 bp (>= 35), R2 trims to 10 bp (< 20 -> pair dropped, r1_unpaired += 1 in parallel mode)
                "CGTACGTACGTACGTACGTACGTACGTACGTACGTACGTC",
                "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
                "GCTAGCTAGCAGATCGGAAGAGC",
                "IIIIIIIIII#############",
            ),
        };
        fq1.extend_from_slice(format!("@read_{i}/1\n{s1}\n+read_{i}/1 extra\n{q1}\n").as_bytes());
        fq2.extend_from_slice(format!("@read_{i}/2\n{s2}\n+read_{i}/2 extra\n{q2}\n").as_bytes());
    }
    write_gz_fastq(&r1_in, &fq1);
    write_gz_fastq(&r2_in, &fq2);

    // 1. Run parallel files mode (--cores 4)
    let out_par = dir.join("out_par");
    let cfg_par = Config {
        cores: 4,
        output_dir: Some(out_par.clone()),
        command_line: "trim_galore --cores 4 --paired --gzip sample_1.fastq.gz sample_2.fastq.gz"
            .into(),
        ..Config::default()
    };
    let res_par = run_paired_files(&r1_in, &r2_in, &cfg_par).unwrap();
    let outs_par = res_par.outputs.as_ref().unwrap();
    let par_r1_bytes = read_gz_to_vec(&outs_par.val_1);
    let par_r2_bytes = read_gz_to_vec(&outs_par.val_2);

    // Verify parallel unpaired-counter bug is reproduced: 2,000 pairs had R1=40 >= 35, R2=10 < 20.
    assert_eq!(res_par.pair_stats.pairs_analyzed, 10_000);
    assert_eq!(res_par.pair_stats.pairs_removed, 2_000);
    assert_eq!(res_par.pair_stats.r1_unpaired, 2_000);
    assert_eq!(res_par.pair_stats.r2_unpaired, 0);
    assert_eq!(res_par.stats_r1.reads_written, 8_000);
    assert_eq!(res_par.stats_r2.reads_written, 8_000);

    // 2. Run serial files mode (--cores 1) -> decompressed FASTQ MUST be byte-identical,
    //    while r1_unpaired is 0 (matching Trim Galore serial mode without --retain_unpaired).
    let out_ser = dir.join("out_ser");
    let cfg_ser = Config {
        cores: 1,
        output_dir: Some(out_ser.clone()),
        ..Config::default()
    };
    let res_ser = run_paired_files(&r1_in, &r2_in, &cfg_ser).unwrap();
    let outs_ser = res_ser.outputs.as_ref().unwrap();
    assert_eq!(read_gz_to_vec(&outs_ser.val_1), par_r1_bytes);
    assert_eq!(read_gz_to_vec(&outs_ser.val_2), par_r2_bytes);
    assert_eq!(res_ser.stats_r1, res_par.stats_r1);
    assert_eq!(res_ser.stats_r2, res_par.stats_r2);
    assert_eq!(res_ser.pair_stats.r1_unpaired, 0);

    // 3. Run streaming VecSink + CallbackSink + DiskFastqSink + NullSink
    let mut vec_sink = VecSink::new();
    let res_vec = run_paired_streaming(&r1_in, &r2_in, &cfg_par, &mut vec_sink).unwrap();
    assert_eq!(res_vec.stats_r1, res_par.stats_r1);
    assert_eq!(res_vec.pair_stats, res_par.pair_stats);
    let mut formatted_r1 = Vec::new();
    let mut formatted_r2 = Vec::new();
    vec_sink.r1.format_fastq(&mut formatted_r1);
    vec_sink.r2.format_fastq(&mut formatted_r2);
    assert_eq!(formatted_r1, par_r1_bytes);
    assert_eq!(formatted_r2, par_r2_bytes);

    // CallbackSink verifies strict monotonic seq ordering 0, 1, 2.
    let mut seqs = Vec::new();
    let mut cb_sink = CallbackSink::new(|b| {
        seqs.push(b.seq);
        Ok(())
    });
    run_paired_streaming(&r1_in, &r2_in, &cfg_par, &mut cb_sink).unwrap();
    assert_eq!(seqs, vec![0, 1, 2]);

    // DiskFastqSink produces byte-identical decompressed FASTQs.
    let ds1 = dir.join("disk_sink_1.fq.gz");
    let ds2 = dir.join("disk_sink_2.fq.gz");
    let mut disk_sink = DiskFastqSink::create(&ds1, &ds2, None, None, true).unwrap();
    run_paired_streaming(&r1_in, &r2_in, &cfg_par, &mut disk_sink).unwrap();
    assert_eq!(read_gz_to_vec(&ds1), par_r1_bytes);
    assert_eq!(read_gz_to_vec(&ds2), par_r2_bytes);

    // NullSink counts all surviving pairs.
    let mut null_sink = NullSink::default();
    run_paired_streaming(&r1_in, &r2_in, &cfg_par, &mut null_sink).unwrap();
    assert_eq!(null_sink.pairs_seen, 8_000);

    // Verify line 3 was normalized to bare `+\n` (extra text after `+` stripped).
    let r1_text = String::from_utf8(par_r1_bytes).unwrap();
    assert!(!r1_text.contains("+read_"));
    assert!(r1_text.contains("\n+\n"));

    // Verify reports were written and contain expected sections.
    let txt1 = std::fs::read_to_string(&outs_par.report_r1_txt).unwrap();
    let txt2 = std::fs::read_to_string(&outs_par.report_r2_txt).unwrap();
    let json1 = std::fs::read_to_string(&outs_par.report_r1_json).unwrap();
    let json2 = std::fs::read_to_string(&outs_par.report_r2_json).unwrap();
    assert!(!txt1.contains("=== Paired-end validation ==="));
    assert!(txt2.contains("=== Paired-end validation ==="));
    assert!(txt2.contains("Unpaired read 1 kept:"));
    assert!(json1.contains("\"r1_unpaired\": 2000"));
    assert!(json2.contains("\"r1_unpaired\": 2000"));
    assert!(json1.contains("\"read_number\": 1"));
    assert!(json2.contains("\"read_number\": 2"));

    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn report_formatting_helpers_and_structure() {
    assert_eq!(format_number(0), "0");
    assert_eq!(format_number(1_500_000_000), "1,500,000,000");
    assert_eq!(json_escape_string("a\"b\\c\n\t\x01"), "a\\\"b\\\\c\\n\\t\\u0001");

    let cfg = ReportConfig {
        version: "2.3.0".into(),
        quality_cutoff: 20,
        adapters: vec![("Illumina".into(), "AGATCGGAAGAGC".into())],
        adapters_r2: Vec::new(),
        times: 1,
        error_rate: 0.1,
        stringency: 1,
        length_cutoff: 20,
        max_length: None,
        paired: true,
        gzip: true,
        trim_n: false,
        nextseq: false,
        rrbs: false,
        non_directional: false,
        phred_encoding: 33,
        poly_a: false,
        poly_g: false,
        command_line: "trim_galore --paired r1.fq.gz r2.fq.gz".into(),
        input_filename: "r2.fq.gz".into(),
        input_filenames: vec!["r1.fq.gz".into(), "r2.fq.gz".into()],
    };
    let mut stats = TrimStats::with_adapter_count(1);
    stats.total_reads = 100;
    stats.total_bp_processed = 7500;
    stats.total_bp_after_trim = 7400;
    stats.total_bp_written = 7350;
    stats.reads_written = 99;
    stats.too_short = 1;
    let ps = PairValidationStats {
        pairs_analyzed: 100,
        pairs_removed: 1,
        ..Default::default()
    };

    let mut txt = Vec::new();
    write_text_report(&mut txt, &cfg, &stats, Some(&ps), 2).unwrap();
    let txt_s = String::from_utf8(txt).unwrap();
    assert!(txt_s.contains("1-9 bp: 0; 10-13 bp: 1\n"));
    assert!(txt_s.contains("Trim Galore 2.3.0 — adapter trimming built in\n"));

    let mut js = Vec::new();
    write_json_report(
        &mut js,
        &cfg,
        &stats,
        Some(&ps),
        2,
        &JsonReportParams::default(),
    )
    .unwrap();
    let js_s = String::from_utf8(js).unwrap();
    assert!(js_s.contains("\"length_distribution\": {}"));
    assert!(js_s.contains("\"passthrough\": null"));
}

#[test]
fn record_slab_round_trip() {
    let mut slab = RecordSlab::new();
    slab.push(b"@a", b"ACGT", b"IIII");
    slab.push(b"@b desc", b"TGCA", b"####");
    assert_eq!(slab.len(), 2);
    assert_eq!(slab.get(0), (b"@a".as_slice(), b"ACGT".as_slice(), b"IIII".as_slice()));
    assert_eq!(
        slab.get(1),
        (b"@b desc".as_slice(), b"TGCA".as_slice(), b"####".as_slice())
    );
    let mut out = Vec::new();
    slab.format_fastq(&mut out);
    assert_eq!(out, b"@a\nACGT\n+\nIIII\n@b desc\nTGCA\n+\n####\n");
}
