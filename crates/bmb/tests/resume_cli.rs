//! Reusing an outdir: `--resume-from` must not call variants from a stream made
//! with other inputs, and a new run must not leave an earlier run's outputs
//! beside its own.
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

struct Scratch(PathBuf);

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

struct Fixture {
    scratch: Scratch,
    dir: PathBuf,
}

impl Fixture {
    /// The embedded quick fixture, written by `bmb bench --tier quick`.
    fn new(label: &str) -> Self {
        let root = std::env::temp_dir().join(format!("bmb-resume-cli-{label}-{}", std::process::id()));
        fs::create_dir(&root).unwrap();
        let scratch = Scratch(root);
        let bench = scratch.0.join("bench");
        let output = bmb()
            .args(["bench", "--tier", "quick", "--threads", "2", "--profile", "cpu-workstation", "--workdir"])
            .arg(&bench)
            .env("BMB_MACHINE_ID_FILE", scratch.0.join("machine-id"))
            .output()
            .unwrap();
        expect(&output, 0, "");
        Self { dir: bench.join("fixture"), scratch }
    }

    fn path(&self, name: &str) -> PathBuf {
        self.scratch.0.join(name)
    }

    fn reads(&self) -> [PathBuf; 2] {
        ["quick_R1.fastq.gz", "quick_R2.fastq.gz"].map(|name| self.dir.join(name))
    }

    /// The fixture's reads cut short: readable at first, then a runtime failure.
    fn truncated_reads(&self) -> [PathBuf; 2] {
        let mut mate = 0;
        self.reads().map(|path| {
            mate += 1;
            let bytes = fs::read(path).unwrap();
            let cut = self.path(&format!("cut_R{mate}.fastq.gz"));
            fs::write(&cut, &bytes[..bytes.len() / 2]).unwrap();
            cut
        })
    }

    fn targets(&self) -> PathBuf {
        self.dir.join("targets.bed")
    }

    /// The first half of each target interval.
    fn half_targets(&self) -> PathBuf {
        let half: String = fs::read_to_string(self.targets())
            .unwrap()
            .lines()
            .map(|line| {
                let f: Vec<&str> = line.split('\t').collect();
                let (start, end): (u64, u64) = (f[1].parse().unwrap(), f[2].parse().unwrap());
                format!("{}\t{start}\t{}\n", f[0], start + (end - start) / 2)
            })
            .collect();
        let path = self.path("half.bed");
        fs::write(&path, half).unwrap();
        path
    }

    fn germline(&self, out: &Path, reads: &[PathBuf; 2], targets: &Path, extra: &[&str]) -> Output {
        bmb()
            .arg("germline")
            .arg("--fastq1").arg(&reads[0])
            .arg("--fastq2").arg(&reads[1])
            .arg("--reference").arg(self.dir.join("ref"))
            .arg("--targets").arg(targets)
            .arg("--outdir").arg(out)
            .args(["--sample", "QUICK_S1", "--prefix", "S1", "--threads", "2", "--dense-sa-interval", "0"])
            .args(extra)
            .output()
            .unwrap()
    }
}

fn bmb() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_bmb"));
    command
        .env_remove("BMB_STOP_AFTER")
        .env_remove("BMB_GPU_SEED")
        .env("BMB_GPU", "0")
        .env("BMB_GPU_RESCUE", "0")
        .env("BMB_GPU_EXTEND", "0");
    command
}

fn expect(output: &Output, code: i32, message: &str) {
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(code), "{stderr}");
    assert!(stderr.contains(message), "expected {message:?} in: {stderr}");
}

fn records(out: &Path) -> Vec<String> {
    use std::io::Read;
    let mut text = String::new();
    bmb_io::gzip::GzReader::open(&out.join("S1.haplotypecaller.vcf.gz"))
        .unwrap()
        .read_to_string(&mut text)
        .unwrap();
    text.lines().filter(|l| !l.starts_with('#')).map(str::to_owned).collect()
}

#[test]
fn hc_resume_needs_the_targets_recal_was_made_with() {
    let f = Fixture::new("targets");
    let (out, reads) = (f.path("out"), f.reads());
    let (half, full) = (f.half_targets(), f.targets());
    expect(&f.germline(&out, &reads, &half, &["--alignments", "bam"]), 0, "");
    let of_half = records(&out);
    // The same targets resume to the same calls.
    expect(&f.germline(&out, &reads, &half, &["--alignments", "bam", "--resume-from", "hc"]), 0, "");
    assert_eq!(records(&out), of_half);
    // Others are refused before any output changes.
    for plan in [&["--plan"][..], &[]] {
        let flags = [&["--alignments", "bam", "--resume-from", "hc"], plan].concat();
        expect(&f.germline(&out, &reads, &full, &flags), 3, "different --targets; resume from bqsr");
        assert_eq!(records(&out), of_half);
    }
    // The advice works, and gives what a fresh run gives.
    expect(&f.germline(&out, &reads, &full, &["--alignments", "bam", "--resume-from", "bqsr"]), 0, "");
    let fresh = f.path("fresh");
    expect(&f.germline(&fresh, &reads, &full, &[]), 0, "");
    assert_eq!(records(&out), records(&fresh));
    assert!(records(&fresh).len() > of_half.len(), "the two target sets must call differently");
}

#[test]
fn a_failed_rerun_does_not_resume_the_earlier_reads() {
    let f = Fixture::new("restart");
    let (out, reads, cut, bed) = (f.path("out"), f.reads(), f.truncated_reads(), f.targets());
    let mode = ["--alignments", "bam"];
    expect(&f.germline(&out, &reads, &bed, &mode), 0, "");
    let before = records(&out);
    let failed = f.germline(&out, &cut, &bed, &mode);
    assert_eq!(failed.status.code(), Some(1), "{}", String::from_utf8_lossy(&failed.stderr));
    for from in ["bqsr", "hc"] {
        for plan in [&["--plan"][..], &[]] {
            let flags = [&["--alignments", "bam", "--resume-from", from], plan].concat();
            expect(&f.germline(&out, &cut, &bed, &flags), 3, "started over and stopped");
        }
    }
    // Nothing of the earlier run was lost: without the marker it still resumes.
    let marker = out.join("S1.restarted");
    fs::remove_file(&marker).unwrap();
    expect(&f.germline(&out, &reads, &bed, &["--alignments", "bam", "--resume-from", "hc"]), 0, "");
    assert_eq!(records(&out), before);
    // A rerun that completes leaves no marker, in every mode.
    for (mode, dir) in [
        (&["--alignments", "bam"][..], "bam"),
        (&["--alignments", "bam", "--spill-prep"], "bam-spill"),
        (&["--alignments", "cram", "--spill-prep", "--keep-bams"], "cram-spill"),
    ] {
        let out = f.path(dir);
        for _ in 0..2 {
            expect(&f.germline(&out, &reads, &bed, mode), 0, "");
            assert!(!out.join("S1.restarted").exists(), "{dir}");
        }
        assert_eq!(records(&out), before, "{dir}");
    }
}

#[test]
fn a_run_refuses_outputs_it_would_leave_stale() {
    let f = Fixture::new("stale");
    let (out, reads, bed) = (f.path("out"), f.reads(), f.targets());
    expect(&f.germline(&out, &reads, &bed, &["--emit-gvcf"]), 0, "");
    let gvcf = out.join("S1.haplotypecaller.g.vcf.gz");
    let joint = out.join("joint_variant_calling/joint_germline.vcf.gz");
    let kept = fs::read(&gvcf).unwrap();
    for extra in [&["--plan"][..], &[]] {
        let output = f.germline(&out, &reads, &bed, extra);
        expect(&output, 3, "would not replace");
        expect(&output, 3, "S1.haplotypecaller.g.vcf.gz");
        expect(&output, 3, "joint_germline.vcf.gz");
    }
    assert!(!out.join("S1.haplotypecaller.vcf.gz").exists());
    assert_eq!(fs::read(&gvcf).unwrap(), kept);
    // The same mode replaces its own outputs; another prefix isn't concerned.
    expect(&f.germline(&out, &reads, &bed, &["--emit-gvcf"]), 0, "");
    fs::remove_file(&gvcf).unwrap();
    expect(&f.germline(&out, &reads, &bed, &[]), 0, "");
    assert!(joint.exists(), "without this prefix's gVCF the joint VCF may be another sample's");

    let cram = f.path("cram");
    expect(&f.germline(&cram, &reads, &bed, &["--alignments", "cram"]), 0, "");
    expect(&f.germline(&cram, &reads, &bed, &[]), 3, "S1.recal.cram");
}

#[test]
fn write_intermediates_needs_published_alignments() {
    let f = Fixture::new("diag");
    let out = f.path("out");
    let flags = ["--write-intermediates", "--alignments", "none"];
    expect(&f.germline(&out, &f.reads(), &f.targets(), &flags), 3, "cannot be combined with --alignments none");
    assert!(!out.join("stages.tsv").exists());
}
