//! Compare both nomics intake paths with frozen STAR 2.7.11b output.
use super::{build_mini_star_index, revcomp_ascii, to_ascii};
use nomics_solo::{Config, run};
use nomics_star::{
    fastq::SoloFastqSource, index::StarIndex, params::StarParams, runner::MappingOptions,
    seed::CpuSeedBatcher, solo::run_solo,
};
use std::{fmt::Write, fs, num::NonZeroUsize};

#[test]
fn two_lane_solo_matches_oracle_bam() {
    let tmp = std::env::temp_dir().join(format!("nomics-solo-align-{}", std::process::id()));
    let idx = tmp.join("index");
    let (chr1, _) = build_mini_star_index(&idx);
    let gtf = tmp.join("annot.gtf");
    let mut annot = String::new();
    for (chr, s, e, strand, g) in [
        ("chr1", 1, 200, '+', "Z"),
        ("chr1", 401, 545, '+', "Z"),
        ("chr1", 460, 545, '+', "A"),
        ("chr2", 51, 170, '-', "B"),
    ] {
        writeln!(
            annot,
            "{chr}\tTEST\texon\t{s}\t{e}\t.\t{strand}\t.\tgene_id \"{g}\"; transcript_id \"T{g}\";"
        )
        .unwrap();
    }
    fs::write(&gtf, annot).unwrap();
    let cb = "ACGTACGTACGTACGT";
    let umi = "ACGTACGTACGT";
    let whitelist = tmp.join("wl");
    fs::write(&whitelist, format!("{cb}\n")).unwrap();
    let slice = |s, e| to_ascii(&chr1[s..e]);
    // The second locus of the duplicated sequence lies on chr2, where B is minus.
    // First lane starts with a 1MM read whose exact prior appears later.
    let lanes = [
        [
            (slice(400, 450), "CCGTACGTACGTACGT", umi),
            (slice(175, 200) + &slice(400, 425), cb, umi),
            (slice(465, 515), cb, umi),
            (slice(35, 85), cb, umi),
        ],
        [
            (revcomp_ascii(&slice(35, 85)), cb, umi),
            (slice(650, 700), cb, umi),
            ("N".repeat(50), cb, umi),
            (slice(400, 450), cb, "AAAAAAAAAAAA"),
        ],
    ];
    let mut r1 = Vec::new();
    let mut r2 = Vec::new();
    for (lane, items) in lanes.iter().enumerate() {
        let mut cdna = String::new();
        let mut barcode = String::new();
        for (i, (seq, barcode_seq, umi)) in items.iter().enumerate() {
            let name = format!("read{lane}_{i}");
            let q = if i == 2 { b'!' } else { b'I' };
            let qual = (q as char).to_string();
            writeln!(cdna, "@{name}/2\n{seq}\n+\n{}", qual.repeat(seq.len())).unwrap();
            writeln!(
                barcode,
                "@{name}/1\n{barcode_seq}{umi}\n+\n{}",
                qual.repeat(28)
            )
            .unwrap();
        }
        let p = tmp.join(format!("L{lane}R1.fq"));
        fs::write(&p, barcode).unwrap();
        r1.push(p);
        let p = tmp.join(format!("L{lane}R2.fq"));
        fs::write(&p, cdna).unwrap();
        r2.push(p);
    }
    let reference = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/solo");
    let config = Config {
        bam: reference.join("oracle.bam"),
        whitelist: whitelist.clone(),
        features: reference.join("Solo.out/Gene/raw/features.tsv"),
        output: tmp.join("oracle"),
        threads: 1,
    };
    let oracle = run(&config).unwrap();
    assert_eq!((oracle.reads, oracle.counted_reads, oracle.umis), (8, 4, 2));
    let mut params = StarParams::scrnaseq_preset();
    params.genome_dir = idx.clone();
    params.sjdb_gtf_file = Some(gtf);
    params.limit_sjdb_insert_nsj = 100;
    params.run_thread_n = 2;
    let mut index = StarIndex::load(&idx, &mut params).unwrap();
    let output = tmp.join("stream");
    let mut source = SoloFastqSource::new(r2, r1).unwrap();
    let (alignment, report) = run_solo(
        &mut index,
        &mut params,
        &mut source,
        whitelist,
        output.clone(),
        1000,
        MappingOptions {
            batch_size: NonZeroUsize::new(3).unwrap(),
            wavefront: Some(&CpuSeedBatcher),
        },
    )
    .unwrap();
    assert!(alignment.pass1_stats.is_some());
    assert_eq!(report.reads, oracle.reads);
    for path in [
        "Barcodes.stats",
        "Gene/Features.stats",
        "Gene/Summary.csv",
        "Gene/UMIperCellSorted.txt",
        "Gene/raw/matrix.mtx",
        "Gene/raw/barcodes.tsv",
        "Gene/raw/features.tsv",
        "Gene/filtered/matrix.mtx",
        "Gene/filtered/barcodes.tsv",
        "Gene/filtered/features.tsv",
    ] {
        let expected = fs::read(reference.join("Solo.out").join(path)).unwrap();
        assert_eq!(
            fs::read(output.join(path)).unwrap(),
            expected,
            "stream {path}"
        );
        assert_eq!(
            fs::read(config.output.join(path)).unwrap(),
            expected,
            "BAM {path}"
        );
    }
    fs::remove_dir_all(tmp).unwrap();
}

#[test]
fn gene_requires_exonic_blocks_and_exact_splice_boundaries() {
    use nomics_star::{
        gtf::parse_gtf,
        stitch::{Exon, Transcript},
        transcriptome::Transcriptome,
    };
    let tmp = std::env::temp_dir().join(format!("nomics-solo-concordance-{}", std::process::id()));
    let index_path = tmp.join("index");
    build_mini_star_index(&index_path);
    let mut params = StarParams::scrnaseq_preset();
    let index = StarIndex::load(&index_path, &mut params).unwrap();
    let gtf = tmp.join("test.gtf");
    fs::write(
        &gtf,
        concat!(
            "chr1\tt\texon\t101\t200\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\";\n",
            "chr1\tt\texon\t401\t500\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\";\n",
            "chr1\tt\texon\t101\t200\t.\t+\t.\tgene_id \"G\"; transcript_id \"T2\";\n",
            "chr1\tt\texon\t101\t200\t.\t.\t.\tgene_id \"U\"; transcript_id \"TU\";\n"
        ),
    )
    .unwrap();
    let tx = Transcriptome::from_gtf_tables(&parse_gtf(&gtf, &index, &params).unwrap());
    let classify = |strand, blocks: &[(u64, usize)], gap| {
        let mut tr = Transcript {
            strand,
            n_exons: blocks.len(),
            ..Default::default()
        };
        for (i, &(g_start, len)) in blocks.iter().enumerate() {
            tr.exons[i] = Exon {
                g_start,
                len,
                ..Default::default()
            };
        }
        tr.canon_sj[0] = gap;
        let mut genes = Vec::new();
        tx.solo_gene_ids(&tr, &mut genes);
        genes
    };
    assert_eq!(classify(0, &[(199, 1)], 0), [0]); // duplicate isoforms, inclusive exon end
    assert_eq!(classify(1, &[(199, 1)], 0), [1]); // STAR treats strand '.' as non-plus
    assert!(classify(0, &[(199, 2)], 0).is_empty());
    assert!(classify(0, &[(230, 40)], 0).is_empty());
    assert_eq!(classify(0, &[(175, 25), (400, 25)], 1), [0]);
    assert!(classify(0, &[(175, 24), (400, 25)], 1).is_empty());
    assert!(classify(0, &[(175, 25), (401, 25)], 1).is_empty());
    assert_eq!(classify(0, &[(150, 5), (158, 8)], -1), [0]);
    assert!(classify(0, &[(175, 25), (400, 25)], -1).is_empty());
    fs::remove_dir_all(tmp).unwrap();
}
