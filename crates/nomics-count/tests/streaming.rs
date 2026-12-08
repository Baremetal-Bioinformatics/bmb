use std::fs;

use nomics_count::{
    Annotation, CountOptions, FeatureCountsAccumulator, Options, run, write_multiqc,
};
use nomics_io::bam::{
    BinRule, Header, IntType, Record, RecordSet, RecordView, Reference, Value, write_raw_record,
};

#[test]
fn streamed_records_match_all_four_bam_outputs() {
    let temp = std::env::temp_dir().join(format!("nomics-count-streaming-{}", std::process::id()));
    fs::create_dir(&temp).unwrap();
    let annotation_path = temp.join("annotation.gtf");
    fs::write(
        &annotation_path,
        concat!(
            "I\ttest\texon\t1\t20\t.\t+\t.\tgene_biotype \"rRNA\";\n",
            "II\ttest\texon\t31\t50\t.\t+\t.\tgene_biotype \"protein_coding\";\n",
        ),
    )
    .unwrap();
    let header = Header {
        text: Vec::new(),
        refs: [b"II".to_vec(), b"chrI".to_vec()]
            .map(|name| Reference { name, len: 100 })
            .to_vec(),
    };
    let annotation = Annotation::read(&annotation_path, "gene_biotype", "exon").unwrap();
    let counting = CountOptions::default();
    let mut accumulator =
        FeatureCountsAccumulator::new(&annotation, &header.refs, &counting).unwrap();
    let mut framed = Vec::new();
    for (i, (ref_id, pos, flag, nh)) in [
        (1, 0, 1 | 16 | 64, 1),
        (1, 5, 1 | 128, 1),
        (0, 30, 1 | 128, 1),
        (0, 35, 1 | 128, 2),
        (0, 35, 0, 1),
        (-1, -1, 1 | 4, 1),
    ]
    .into_iter()
    .enumerate()
    {
        let record = Record {
            ref_id,
            pos,
            mapq: 60,
            flag,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: format!("read{i}").into_bytes(),
            cigar: if flag & 4 == 0 {
                vec![10 << 4]
            } else {
                Vec::new()
            },
            seq: vec![b'A'; 10],
            qual: vec![30; 10],
            tags: vec![(*b"NH", Value::Int(IntType::U8, nh))],
        };
        let mut raw = Vec::new();
        record.encode(BinRule::Sam, &mut raw).unwrap();
        write_raw_record(&mut framed, &raw).unwrap();
        if i % 2 == 0 {
            accumulator.add_raw_record(&raw).unwrap();
        } else {
            accumulator
                .add_record_view(&RecordView::new(&raw).unwrap())
                .unwrap();
        }
    }

    let bam = temp.join("sample.markdup.sorted.bam");
    RecordSet::from_parts(header, &framed)
        .unwrap()
        .write(&bam, 2)
        .unwrap();
    let input_name = bam.to_string_lossy().into_owned();
    let command = vec!["featureCounts".into(), input_name.clone()];
    let bam_prefix = temp.join("bam");
    let streamed_prefix = temp.join("streamed");
    let expected = run(&Options {
        annotation: annotation_path,
        inputs: vec![bam],
        output: bam_prefix.with_extension("featureCounts.tsv"),
        attribute: "gene_biotype".into(),
        feature_type: "exon".into(),
        counting,
        command: command.clone(),
    })
    .unwrap();
    write_multiqc(&annotation, &expected[0], "sample", &bam_prefix).unwrap();

    let streamed = accumulator
        .finish_to_files(
            &streamed_prefix.with_extension("featureCounts.tsv"),
            input_name,
            &command,
            "sample",
            &streamed_prefix,
        )
        .unwrap();
    assert_eq!(streamed, expected[0]);
    assert_eq!(streamed.groups, [2, 1]);
    for extension in [
        "featureCounts.tsv",
        "featureCounts.tsv.summary",
        "biotype_counts_mqc.tsv",
        "biotype_counts_rrna_mqc.tsv",
    ] {
        assert_eq!(
            fs::read(streamed_prefix.with_extension(extension)).unwrap(),
            fs::read(bam_prefix.with_extension(extension)).unwrap(),
            "{extension}"
        );
    }
    fs::remove_dir_all(temp).unwrap();
}
