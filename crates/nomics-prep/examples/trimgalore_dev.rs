//! Standalone dev runner & benchmark harness for Trim Galore 2.3.0 in `nomics-prep`.
//!
//! Usage:
//!   trimgalore_dev --r1 <R1.fq.gz> --r2 <R2.fq.gz> --out-dir <DIR>
//!                  [--cores 4] [--sink-only] [--dont-gzip]
//!                  [--r1-name <NAME>] [--r2-name <NAME>]
//!                  [--command-line <STR>]

use std::path::PathBuf;
use std::time::Instant;

use nomics_prep::trimgalore::{Config, NullSink, run_paired_files, run_paired_streaming};

fn main() {
    let mut args = std::env::args().skip(1);
    let mut r1: Option<PathBuf> = None;
    let mut r2: Option<PathBuf> = None;
    let mut out_dir: Option<PathBuf> = None;
    let mut cores: usize = 4;
    let mut sink_only = false;
    let mut gzip: Option<bool> = None;
    let mut r1_name: Option<String> = None;
    let mut r2_name: Option<String> = None;
    let mut command_line = String::new();
    let mut parallel_accounting: Option<bool> = None;

    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--r1" => r1 = Some(PathBuf::from(args.next().expect("--r1 value"))),
            "--r2" => r2 = Some(PathBuf::from(args.next().expect("--r2 value"))),
            "--out-dir" => out_dir = Some(PathBuf::from(args.next().expect("--out-dir value"))),
            "--cores" => {
                cores = args
                    .next()
                    .expect("--cores value")
                    .parse()
                    .expect("invalid --cores")
            }
            "--sink-only" => sink_only = true,
            "--dont-gzip" => gzip = Some(false),
            "--gzip" => gzip = Some(true),
            "--r1-name" => r1_name = Some(args.next().expect("--r1-name value")),
            "--r2-name" => r2_name = Some(args.next().expect("--r2-name value")),
            "--command-line" => command_line = args.next().expect("--command-line value"),
            "--parallel-accounting" => parallel_accounting = Some(true),
            other => {
                eprintln!("Unknown argument: {other}");
                std::process::exit(2);
            }
        }
    }

    let r1 = r1.expect("missing --r1");
    let r2 = r2.expect("missing --r2");

    let report_input_names = match (r1_name, r2_name) {
        (Some(a), Some(b)) => Some((a, b)),
        (None, None) => None,
        _ => panic!("must provide both --r1-name and --r2-name"),
    };

    let cfg = Config {
        cores,
        gzip,
        output_dir: out_dir.clone(),
        command_line,
        report_input_names,
        parallel_accounting_override: parallel_accounting,
        ..Config::default()
    };

    let t0 = Instant::now();
    let res = if sink_only {
        let mut sink = NullSink::default();
        let res = run_paired_streaming(&r1, &r2, &cfg, &mut sink).expect("streaming failed");
        if let Some(dir) = out_dir.as_deref() {
            res.write_reports(&r1, &r2, Some(dir))
                .expect("write_reports failed");
        }
        eprintln!(
            "sink_only batches={} surviving_pairs={}",
            sink.batches_seen, sink.pairs_seen
        );
        res
    } else {
        run_paired_files(&r1, &r2, &cfg).expect("run_paired_files failed")
    };
    let elapsed = t0.elapsed();

    if let Some(det) = &res.detection {
        eprintln!("autodetect: {}", det.message);
        eprintln!(
            "poly_g: enabled={} count={:?} scanned={:?}",
            res.resolved.poly_g, res.resolved.poly_g_count, res.resolved.poly_g_reads_scanned
        );
    }
    eprintln!(
        "mode={} cores={} wall_ms={} ({:.3}s) pairs_analyzed={} written={} removed={} r1_unpaired={} r2_unpaired={}",
        if sink_only { "sink-only" } else { "files" },
        cores,
        elapsed.as_millis(),
        elapsed.as_secs_f64(),
        res.pair_stats.pairs_analyzed,
        res.stats_r1.reads_written,
        res.pair_stats.pairs_removed,
        res.pair_stats.r1_unpaired,
        res.pair_stats.r2_unpaired,
    );
}
