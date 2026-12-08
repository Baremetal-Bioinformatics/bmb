//! Byte-exact gates for `samtools 1.24 flagstat` and `samtools 1.24 idxstats`
//! against `nf-core/rnaseq 3.27.0` golden BAMs under `NOMICS_RUNS`.
#[path = "../../../test-support/fixtures.rs"]
mod fixture;

use std::{
    fs::{self, File},
    io::BufReader,
    path::PathBuf,
    process::Command,
    time::{Instant, SystemTime, UNIX_EPOCH},
};

use nomics_io::{bam, bgzf::ParallelBgzfReader};
use nomics_qc::{
    samtools_flagstat::{self, Flagstat},
    samtools_idxstats::{self, Idxstats},
};

#[test]
fn rnaseq_flagstat_and_idxstats_byte_gates() {
    let runs = std::env::var_os("NOMICS_RUNS")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(std::env::var_os("HOME").unwrap()).join("omics/runs"));
    let run_root = runs.join("expr-decision/rnaseq-r1");
    let stats_dir = run_root.join("results/star_salmon/samtools_stats");
    let sorted_bam =
        run_root.join("work/91/220a0053d6ec4dfeb5cbeac47d8e42/NA12716_20M.sorted.bam");
    let markdup_bam = run_root.join("results/star_salmon/NA12716_20M.markdup.sorted.bam");
    let markdup_bai = run_root.join("results/star_salmon/NA12716_20M.markdup.sorted.bam.bai");

    let cases = [
        ("NA12716_20M.sorted.bam", &sorted_bam, None),
        (
            "NA12716_20M.markdup.sorted.bam",
            &markdup_bam,
            Some(&markdup_bai),
        ),
    ];

    let dir = std::env::temp_dir().join(format!(
        "nomics-flagstat-idxstats-{}-{}",
        std::process::id(),
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    fs::create_dir_all(&dir).unwrap();

    let mut compared = 0;
    for (name, bam_path, bai_path) in cases {
        let golden_flagstat = stats_dir.join(format!("{name}.flagstat"));
        let golden_idxstats = stats_dir.join(format!("{name}.idxstats"));
        if !fixture::check(
            bam_path.is_file() && golden_flagstat.is_file() && golden_idxstats.is_file(),
            format!(
                "{name}: missing {}, {}, or {}; set NOMICS_RUNS",
                bam_path.display(),
                golden_flagstat.display(),
                golden_idxstats.display()
            ),
        ) {
            continue;
        }

        // Single-pass fused stream (as `nomics rnaseq` will use):
        let t0 = Instant::now();
        let file = BufReader::with_capacity(1 << 20, File::open(bam_path).unwrap());
        let mut reader = ParallelBgzfReader::new(file, 2);
        let header = bam::Header::read(&mut reader).unwrap();
        let mut flagstat = Flagstat::new();
        let mut idxstats = Idxstats::new(&header);
        let mut raw = Vec::new();
        while bam::read_raw_record(&mut reader, &mut raw).unwrap() {
            let v = bam::RecordView::new(&raw).unwrap();
            flagstat.add_record_view(&v);
            idxstats.add_record_view(&v).unwrap();
        }
        let elapsed = t0.elapsed();

        let out_flagstat = dir.join(format!("{name}.flagstat"));
        let out_idxstats = dir.join(format!("{name}.idxstats"));
        fs::write(&out_flagstat, flagstat.render()).unwrap();
        fs::write(&out_idxstats, idxstats.render()).unwrap();

        assert!(
            Command::new("cmp")
                .arg(&out_flagstat)
                .arg(&golden_flagstat)
                .status()
                .unwrap()
                .success(),
            "{name}.flagstat differs from golden"
        );
        assert!(
            Command::new("cmp")
                .arg(&out_idxstats)
                .arg(&golden_idxstats)
                .status()
                .unwrap()
                .success(),
            "{name}.idxstats differs from golden"
        );

        // Also verify standalone `from_bam` helpers on the smaller check or both:
        assert_eq!(
            samtools_flagstat::from_bam(bam_path).unwrap(),
            flagstat,
            "{name}: standalone flagstat::from_bam mismatch"
        );
        assert_eq!(
            samtools_idxstats::from_bam(bam_path).unwrap(),
            idxstats,
            "{name}: standalone idxstats::from_bam mismatch"
        );

        if let Some(bai) = bai_path
            && bai.is_file()
        {
            let from_index = samtools_idxstats::from_bai(&header, bai).unwrap();
            let out_bai_idxstats = dir.join(format!("{name}.bai.idxstats"));
            fs::write(&out_bai_idxstats, from_index.render()).unwrap();
            assert!(
                Command::new("cmp")
                    .arg(&out_bai_idxstats)
                    .arg(&golden_idxstats)
                    .status()
                    .unwrap()
                    .success(),
                "{name}.idxstats (from .bai) differs from golden"
            );
        }

        eprintln!(
            "{name}: flagstat + idxstats BYTE-IDENTICAL (cmp), fused pass {:.3}s",
            elapsed.as_secs_f64()
        );
        compared += 1;
    }

    fs::remove_dir_all(dir).unwrap();
    eprintln!("RNA-seq flagstat/idxstats gates: {compared} BAM(s) verified");
}
