//! `bmb germline --reference <fasta>`: the flat FASTA layout against the
//! iGenomes directory layout, through the CLI.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use serde_json::Value;

struct Scratch(PathBuf);

impl Scratch {
    fn new() -> Self {
        let path = std::env::temp_dir().join(format!("bmb-flat-reference-cli-{}", std::process::id()));
        let _ = fs::remove_dir_all(&path);
        fs::create_dir(&path).unwrap();
        Self(path)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn bmb() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_bmb"));
    command
        .env_remove("BMB_STOP_AFTER")
        .env_remove("BMB_GPU_SEED")
        .env_remove("BMB_PROFILE_APPLIED")
        .env("BMB_GPU", "0")
        .env("BMB_GPU_RESCUE", "0")
        .env("BMB_GPU_EXTEND", "0");
    command
}

fn expect_code(output: &Output, code: i32) {
    assert_eq!(
        output.status.code(),
        Some(code),
        "stdout: {}\nstderr: {}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
}

const BWA_EXTS: [&str; 5] = ["bwt", "sa", "ann", "amb", "pac"];

/// A flat copy of the fixture reference: `<dir>/genome.fa` with `.fai`,
/// `.dict` and the `.64` BWA index beside it.
fn flat_copy(tree: &Path, dir: &Path) -> PathBuf {
    fs::create_dir_all(dir).unwrap();
    let fasta_dir = tree.join("Sequence/WholeGenomeFasta");
    let fa = dir.join("genome.fa");
    fs::copy(fasta_dir.join("Homo_sapiens_assembly38.fasta"), &fa).unwrap();
    fs::copy(fasta_dir.join("Homo_sapiens_assembly38.fasta.fai"), dir.join("genome.fa.fai")).unwrap();
    fs::copy(fasta_dir.join("Homo_sapiens_assembly38.dict"), dir.join("genome.dict")).unwrap();
    for ext in BWA_EXTS {
        fs::copy(
            tree.join(format!("Sequence/BWAIndex/Homo_sapiens_assembly38.fasta.64.{ext}")),
            dir.join(format!("genome.fa.64.{ext}")),
        )
        .unwrap();
    }
    fa
}

#[test]
fn flat_fasta_reference_plans_runs_and_fails_cleanly() {
    let scratch = Scratch::new();
    let bench = scratch.0.join("bench");
    let output = bmb()
        .args(["bench", "--tier", "quick", "--threads", "2", "--workdir"])
        .arg(&bench)
        .env("BMB_MACHINE_ID_FILE", scratch.0.join("machine-id"))
        .output()
        .unwrap();
    expect_code(&output, 0);
    let fixture = bench.join("fixture");
    let tree = fixture.join("ref");
    let bundle = tree.join("Annotation/GATKBundle");
    let dbsnp = bundle.join("dbsnp_146.hg38.vcf.gz");
    let known_sites = [
        dbsnp.clone(),
        bundle.join("beta/Homo_sapiens_assembly38.known_indels.vcf.gz"),
        bundle.join("Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"),
    ];
    let fa = flat_copy(&tree, &scratch.0.join("flat"));

    let germline = |reference: &Path, out: &Path, dbsnp_flag: bool, known: bool| {
        let mut command = bmb();
        command
            .arg("germline")
            .arg("--fastq1")
            .arg(fixture.join("quick_R1.fastq.gz"))
            .arg("--fastq2")
            .arg(fixture.join("quick_R2.fastq.gz"))
            .arg("--reference")
            .arg(reference)
            .arg("--targets")
            .arg(fixture.join("targets.bed"))
            .arg("--outdir")
            .arg(out)
            .args([
                "--sample",
                "QUICK_S1",
                "--prefix",
                "S1",
                "--threads",
                "2",
                "--dense-sa-interval",
                "0",
                "--read-group-ds",
                "quick-synthetic-v1/Homo_sapiens_assembly38.fasta",
            ]);
        if dbsnp_flag {
            command.arg("--dbsnp").arg(&dbsnp);
        }
        if known {
            for path in &known_sites {
                command.arg("--known-sites").arg(path);
            }
        }
        command
    };
    let plan = |mut command: Command| -> (Output, Value) {
        let output = command.args(["--plan", "--json"]).output().unwrap();
        let json = serde_json::from_slice(&output.stdout).unwrap_or(Value::Null);
        (output, json)
    };

    // Both layouts plan cleanly and write nothing.
    let planned = scratch.0.join("planned");
    for reference in [&tree, &fa] {
        let (output, json) = plan(germline(reference, &planned, true, true));
        expect_code(&output, 0);
        assert_eq!(json["status"], "ready");
        assert_eq!(json["stages"][0], "prep");
        assert!(!planned.exists());
    }
    // The iGenomes layout still defaults dbSNP and the known sites.
    let (output, _) = plan(germline(&tree, &planned, false, false));
    expect_code(&output, 0);

    // Same inputs through both layouts: identical, non-empty VCF bytes.
    let tree_out = scratch.0.join("tree-run");
    let flat_out = scratch.0.join("flat-run");
    expect_code(&germline(&tree, &tree_out, true, true).output().unwrap(), 0);
    expect_code(&germline(&fa, &flat_out, true, true).output().unwrap(), 0);
    let tree_vcf = fs::read(tree_out.join("S1.haplotypecaller.vcf.gz")).unwrap();
    assert!(!tree_vcf.is_empty());
    assert_eq!(fs::read(flat_out.join("S1.haplotypecaller.vcf.gz")).unwrap(), tree_vcf);

    // Each failure exits 3 (bad input) in plan mode, before writing anything.
    let expect_input_error = |reference: &Path, dbsnp_flag: bool, known: bool, needle: &str| {
        let (output, json) = plan(germline(reference, &planned, dbsnp_flag, known));
        expect_code(&output, 3);
        assert_eq!(json["status"], "failed");
        let error = json["error"].as_str().unwrap();
        assert!(error.contains(needle), "{needle:?} not in {error:?}");
        assert!(!planned.exists());
    };
    expect_input_error(&fa, false, true, "--dbsnp");
    expect_input_error(&fa, true, false, "--known-sites");

    for (name, broken) in [
        ("fai", (|dir: &Path| fs::remove_file(dir.join("genome.fa.fai")).unwrap()) as fn(&Path)),
        ("dict", |dir: &Path| fs::remove_file(dir.join("genome.dict")).unwrap()),
        ("bwa", |dir: &Path| {
            for ext in BWA_EXTS {
                fs::remove_file(dir.join(format!("genome.fa.64.{ext}"))).unwrap();
            }
        }),
        ("alt", |dir: &Path| fs::write(dir.join("genome.fa.64.alt"), "").unwrap()),
    ] {
        let dir = scratch.0.join(format!("broken-{name}"));
        let fa = flat_copy(&tree, &dir);
        broken(&dir);
        let needle = match name {
            "fai" => "genome.fa.fai",
            "dict" => "genome.dict",
            "bwa" => "no BWA index",
            _ => ".alt",
        };
        expect_input_error(&fa, true, true, needle);
        // Without --plan: exit 3 and a failed run.json.
        let out = scratch.0.join(format!("broken-{name}-run"));
        let output = germline(&fa, &out, true, true).output().unwrap();
        expect_code(&output, 3);
        let report: Value =
            serde_json::from_slice(&fs::read(out.join("run.json")).unwrap()).unwrap();
        assert_eq!(report["exit_code"], 3);
        assert!(!out.join("S1.haplotypecaller.vcf.gz").exists());
    }

    // --bwa-index points at a prefix elsewhere; deepvariant rejects it.
    let index = scratch.0.join("index");
    fs::create_dir_all(&index).unwrap();
    for ext in BWA_EXTS {
        fs::copy(scratch.0.join(format!("flat/genome.fa.64.{ext}")), index.join(format!("other.{ext}"))).unwrap();
    }
    let mut command = germline(&scratch.0.join("broken-bwa/genome.fa"), &planned, true, true);
    command.arg("--bwa-index").arg(index.join("other"));
    let (output, _) = plan(command);
    expect_code(&output, 0);
    let mut command = germline(&scratch.0.join("broken-bwa/genome.fa"), &planned, true, true);
    command.arg("--bwa-index").arg(index.join("missing"));
    let (output, _) = plan(command);
    expect_code(&output, 3);
    // Two equal-sized sequences make a swapped index invisible to size checks.
    let tiny = scratch.0.join("tiny");
    let reference = flat_copy(&tree, &tiny);
    fs::write(&reference, ">chr1\nACGT\n>chr2\nTGCA\n").unwrap();
    let fai = tiny.join("genome.fa.fai");
    let dict = tiny.join("genome.dict");
    let ann = index.join("other.ann");
    fs::write(&fai, "chr1\t4\t6\t4\t5\nchr2\t4\t17\t4\t5\n").unwrap();
    fs::write(&dict, "@SQ\tSN:chr1\tLN:4\n@SQ\tSN:chr2\tLN:4\n").unwrap();
    fs::write(&ann, "8 2 11\n0 chr1\n0 4 0\n0 chr2\n4 4 0\n").unwrap();
    for (i, (path, bad)) in [
        (&fai, "chr2\t4\t6\t4\t5\nchr1\t4\t17\t4\t5\n"),
        (&fai, "chr1\t4\t6\t4\t5\nchr2\t4\t16\t4\t5\n"),
        (&fai, "chr1\t4\t6\t4\t5\n"),
        (&dict, "@SQ\tSN:chr1\tLN:4\n@SQ\tSN:chr1\tLN:4\n"),
        (&dict, "@SQ\tSN:chr1\tLN:5\n@SQ\tSN:chr2\tLN:4\n"),
        (&dict, "@SQ\tSN:chr1\tLN:4\tLN:4\n"),
        (&ann, "8 2 11\n0 chr1\n0 4 0\n0 chr3\n4 4 0\n"),
        (&ann, "8 2 11\n0 chr1\n0 4 0\n0 chr2\n3 4 0\n"),
        (&ann, "8 2 11\n0 chr1\n0 4 0\n0 chr2\n"),
    ].into_iter().enumerate() {
        let original = fs::read(path).unwrap();
        fs::write(path, bad).unwrap();
        let out = scratch.0.join(format!("mismatch-{i}"));
        for planning in [true, false] {
            let mut cmd = germline(&reference, &out, true, true);
            cmd.arg("--bwa-index").arg(index.join("other"));
            if planning {
                cmd.args(["--plan", "--json"]);
            }
            let output = cmd.output().unwrap();
            expect_code(&output, 3);
            let diagnostic = String::from_utf8_lossy(if planning { &output.stdout } else { &output.stderr });
            assert!(diagnostic.contains(path.to_str().unwrap()), "{diagnostic}");
            assert!(!out.join("mapped").exists() && !out.join("stages.tsv").exists());
            assert_eq!(out.exists(), !planning);
        }
        fs::write(path, original).unwrap();
    }
    let output = bmb()
        .args(["germline", "--caller", "deepvariant", "--fastq1", "a", "--fastq2", "b"])
        .arg("--reference")
        .arg(&fa)
        .arg("--bwa-index")
        .arg(index.join("other"))
        .args(["--sample", "S", "--prefix", "S", "--outdir"])
        .arg(&planned)
        .args(["--plan", "--json"])
        .output()
        .unwrap();
    expect_code(&output, 3);
    assert!(String::from_utf8_lossy(&output.stdout).contains("--bwa-index"));
}
