//! Exercise tier0 extraction through the developer CLI on a tiny paired fixture.

use std::fs::{self, File};
use std::io::Write;
use std::process::Command;

use bmb_io::bgzf::{BgzfWriter, Profile, Stored};
use bmb_io::cram::md5::file_md5;

#[test]
fn extracts_selected_pairs_in_source_order_with_exact_bgzf_bytes() {
    let d = std::env::temp_dir().join(format!("bmb-fetch-extract-{}", std::process::id()));
    fs::create_dir(&d).unwrap();
    let (r1, r2) = (d.join("r1.fastq.gz"), d.join("r2.fastq.gz"));
    let fixture = [(7, "ACGT", "TGCA"), (3, "GGGG", "CCCC"), (11, "GATT", "AATC"), (2, "CAAA", "TTTG")];
    for (mate, path) in [(1, &r1), (2, &r2)] {
        let mut w = BgzfWriter::new(File::create(path).unwrap(), Stored, Profile::HTSJDK);
        for (spot, a, b) in fixture {
            let seq = if mate == 1 { a } else { b };
            write!(w, "@SRR14724482.{spot} {spot}/{mate}\n{seq}\n+metadata\nI#HH\n").unwrap();
        }
        w.finish().unwrap().flush().unwrap();
    }
    let keep = d.join("keep.txt");
    fs::write(&keep, "2\n7\n11\n").unwrap();
    let outdir = d.join("out");
    let output = Command::new(env!("CARGO_BIN_EXE_bmb"))
        .args(["dev", "extract-tier0", "--fastq1"]).arg(&r1)
        .arg("--fastq2").arg(&r2)
        .arg("--keep-list").arg(&keep)
        .arg("--outdir").arg(&outdir)
        .output().unwrap();
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    assert_eq!(output.stdout, b"Extracted 3 pairs\n");

    // Independently calculated for spots 7, 11, 2 with zlib level 2, the
    // HTSJDK BGZF member header and the standard BGZF EOF member.
    for (mate, expected) in [
        (1, "b29f096c6f7320d3f203a71c90a06480"),
        (2, "8a605d6a8c88714f204ae5088b8de5d3"),
    ] {
        let (md5, _) = file_md5(&outdir.join(format!("tier0_{mate}.fastq.gz"))).unwrap();
        assert_eq!(md5, expected);
    }
    fs::remove_dir_all(&d).unwrap();
}
