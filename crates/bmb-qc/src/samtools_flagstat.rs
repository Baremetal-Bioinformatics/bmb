//! Exact `samtools 1.24 flagstat` (`bam_stat.c`, commit `dc71c7274`).
//!
//! Accumulates QC-passed (`flag & 0x200 == 0`) and QC-failed (`flag & 0x200 != 0`)
//! alignment counts with identical branching, percentage arithmetic (`(float)n / total * 100.0`),
//! and default/TSV/JSON rendering.

use std::fmt::Write as _;
use std::fs::File;
use std::io::{self, BufReader};
use std::path::Path;

use bmb_io::{bam, bgzf::ParallelBgzfReader};

const BAM_FPAIRED: u16 = 0x1;
const BAM_FPROPER_PAIR: u16 = 0x2;
const BAM_FUNMAP: u16 = 0x4;
const BAM_FMUNMAP: u16 = 0x8;
const BAM_FREAD1: u16 = 0x40;
const BAM_FREAD2: u16 = 0x80;
const BAM_FSECONDARY: u16 = 0x100;
const BAM_FQCFAIL: u16 = 0x200;
const BAM_FDUP: u16 = 0x400;
const BAM_FSUPPLEMENTARY: u16 = 0x800;

/// Counters accumulated by `samtools 1.24 flagstat`.
///
/// Each pair stores `[qc_passed, qc_failed]`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Flagstat {
    pub reads: [u64; 2],
    pub primary: [u64; 2],
    pub secondary: [u64; 2],
    pub supplementary: [u64; 2],
    pub duplicates: [u64; 2],
    pub primary_duplicates: [u64; 2],
    pub mapped: [u64; 2],
    pub primary_mapped: [u64; 2],
    pub paired: [u64; 2],
    pub read1: [u64; 2],
    pub read2: [u64; 2],
    pub properly_paired: [u64; 2],
    pub with_itself_and_mate_mapped: [u64; 2],
    pub singletons: [u64; 2],
    pub with_mate_mapped_to_diff_chr: [u64; 2],
    pub with_mate_mapped_to_diff_chr_mapq5: [u64; 2],
}

impl Flagstat {
    pub fn new() -> Self {
        Self::default()
    }

    /// Update counters for one BAM alignment (`flagstat_loop`, `bam_stat.c:48-79`).
    #[inline]
    pub fn add(&mut self, flag: u16, tid: i32, mtid: i32, mapq: u8) {
        let w = usize::from(flag & BAM_FQCFAIL != 0);
        self.reads[w] += 1;
        if flag & BAM_FSECONDARY != 0 {
            self.secondary[w] += 1;
        } else if flag & BAM_FSUPPLEMENTARY != 0 {
            self.supplementary[w] += 1;
        } else {
            self.primary[w] += 1;

            if flag & BAM_FPAIRED != 0 {
                self.paired[w] += 1;
                if flag & BAM_FPROPER_PAIR != 0 && flag & BAM_FUNMAP == 0 {
                    self.properly_paired[w] += 1;
                }
                if flag & BAM_FREAD1 != 0 {
                    self.read1[w] += 1;
                }
                if flag & BAM_FREAD2 != 0 {
                    self.read2[w] += 1;
                }
                if flag & BAM_FMUNMAP != 0 && flag & BAM_FUNMAP == 0 {
                    self.singletons[w] += 1;
                }
                if flag & BAM_FUNMAP == 0 && flag & BAM_FMUNMAP == 0 {
                    self.with_itself_and_mate_mapped[w] += 1;
                    if mtid != tid {
                        self.with_mate_mapped_to_diff_chr[w] += 1;
                        if mapq >= 5 {
                            self.with_mate_mapped_to_diff_chr_mapq5[w] += 1;
                        }
                    }
                }
            }

            if flag & BAM_FUNMAP == 0 {
                self.primary_mapped[w] += 1;
            }
            if flag & BAM_FDUP != 0 {
                self.primary_duplicates[w] += 1;
            }
        }
        if flag & BAM_FUNMAP == 0 {
            self.mapped[w] += 1;
        }
        if flag & BAM_FDUP != 0 {
            self.duplicates[w] += 1;
        }
    }

    /// Update counters from a zero-copy BAM record view.
    #[inline]
    pub fn add_record_view(&mut self, v: &bam::RecordView<'_>) {
        self.add(v.flag(), v.ref_id(), v.mate_ref_id(), v.mapq());
    }

    /// Update counters from a raw BAM record payload (without `block_size`).
    #[inline]
    pub fn add_raw_record(&mut self, raw: &[u8]) -> io::Result<()> {
        let v = bam::RecordView::new(raw)?;
        self.add_record_view(&v);
        Ok(())
    }

    /// What the same records would have given with no duplicate flag set, as
    /// before duplicate marking.
    pub fn without_duplicates(&self) -> Self {
        Self {
            duplicates: [0; 2],
            primary_duplicates: [0; 2],
            ..self.clone()
        }
    }

    /// Merge another accumulator into `self`.
    pub fn merge(&mut self, other: &Self) {
        for w in 0..2 {
            self.reads[w] += other.reads[w];
            self.primary[w] += other.primary[w];
            self.secondary[w] += other.secondary[w];
            self.supplementary[w] += other.supplementary[w];
            self.duplicates[w] += other.duplicates[w];
            self.primary_duplicates[w] += other.primary_duplicates[w];
            self.mapped[w] += other.mapped[w];
            self.primary_mapped[w] += other.primary_mapped[w];
            self.paired[w] += other.paired[w];
            self.read1[w] += other.read1[w];
            self.read2[w] += other.read2[w];
            self.properly_paired[w] += other.properly_paired[w];
            self.with_itself_and_mate_mapped[w] += other.with_itself_and_mate_mapped[w];
            self.singletons[w] += other.singletons[w];
            self.with_mate_mapped_to_diff_chr[w] += other.with_mate_mapped_to_diff_chr[w];
            self.with_mate_mapped_to_diff_chr_mapq5[w] +=
                other.with_mate_mapped_to_diff_chr_mapq5[w];
        }
    }

    /// Render the default human-readable `samtools flagstat` output (`out_fmt_default`,
    /// `bam_stat.c:124-143`).
    pub fn render(&self) -> String {
        let mut out = String::with_capacity(640);
        let _ = writeln!(
            out,
            "{} + {} in total (QC-passed reads + QC-failed reads)",
            self.reads[0], self.reads[1]
        );
        let _ = writeln!(out, "{} + {} primary", self.primary[0], self.primary[1]);
        let _ = writeln!(
            out,
            "{} + {} secondary",
            self.secondary[0], self.secondary[1]
        );
        let _ = writeln!(
            out,
            "{} + {} supplementary",
            self.supplementary[0], self.supplementary[1]
        );
        let _ = writeln!(
            out,
            "{} + {} duplicates",
            self.duplicates[0], self.duplicates[1]
        );
        let _ = writeln!(
            out,
            "{} + {} primary duplicates",
            self.primary_duplicates[0], self.primary_duplicates[1]
        );
        let _ = writeln!(
            out,
            "{} + {} mapped ({} : {})",
            self.mapped[0],
            self.mapped[1],
            percent(self.mapped[0], self.reads[0]),
            percent(self.mapped[1], self.reads[1])
        );
        let _ = writeln!(
            out,
            "{} + {} primary mapped ({} : {})",
            self.primary_mapped[0],
            self.primary_mapped[1],
            percent(self.primary_mapped[0], self.primary[0]),
            percent(self.primary_mapped[1], self.primary[1])
        );
        let _ = writeln!(
            out,
            "{} + {} paired in sequencing",
            self.paired[0], self.paired[1]
        );
        let _ = writeln!(out, "{} + {} read1", self.read1[0], self.read1[1]);
        let _ = writeln!(out, "{} + {} read2", self.read2[0], self.read2[1]);
        let _ = writeln!(
            out,
            "{} + {} properly paired ({} : {})",
            self.properly_paired[0],
            self.properly_paired[1],
            percent(self.properly_paired[0], self.paired[0]),
            percent(self.properly_paired[1], self.paired[1])
        );
        let _ = writeln!(
            out,
            "{} + {} with itself and mate mapped",
            self.with_itself_and_mate_mapped[0], self.with_itself_and_mate_mapped[1]
        );
        let _ = writeln!(
            out,
            "{} + {} singletons ({} : {})",
            self.singletons[0],
            self.singletons[1],
            percent(self.singletons[0], self.paired[0]),
            percent(self.singletons[1], self.paired[1])
        );
        let _ = writeln!(
            out,
            "{} + {} with mate mapped to a different chr",
            self.with_mate_mapped_to_diff_chr[0], self.with_mate_mapped_to_diff_chr[1]
        );
        let _ = writeln!(
            out,
            "{} + {} with mate mapped to a different chr (mapQ>=5)",
            self.with_mate_mapped_to_diff_chr_mapq5[0], self.with_mate_mapped_to_diff_chr_mapq5[1]
        );
        out
    }

    /// Render `-O tsv` format (`out_fmt_tsv`, `bam_stat.c:235-257`).
    pub fn render_tsv(&self) -> String {
        let mut out = String::with_capacity(640);
        let _ = writeln!(
            out,
            "{}\t{}\ttotal (QC-passed reads + QC-failed reads)",
            self.reads[0], self.reads[1]
        );
        let _ = writeln!(out, "{}\t{}\tprimary", self.primary[0], self.primary[1]);
        let _ = writeln!(
            out,
            "{}\t{}\tsecondary",
            self.secondary[0], self.secondary[1]
        );
        let _ = writeln!(
            out,
            "{}\t{}\tsupplementary",
            self.supplementary[0], self.supplementary[1]
        );
        let _ = writeln!(
            out,
            "{}\t{}\tduplicates",
            self.duplicates[0], self.duplicates[1]
        );
        let _ = writeln!(
            out,
            "{}\t{}\tprimary duplicates",
            self.primary_duplicates[0], self.primary_duplicates[1]
        );
        let _ = writeln!(out, "{}\t{}\tmapped", self.mapped[0], self.mapped[1]);
        let _ = writeln!(
            out,
            "{}\t{}\tmapped %",
            percent(self.mapped[0], self.reads[0]),
            percent(self.mapped[1], self.reads[1])
        );
        let _ = writeln!(
            out,
            "{}\t{}\tprimary mapped",
            self.primary_mapped[0], self.primary_mapped[1]
        );
        let _ = writeln!(
            out,
            "{}\t{}\tprimary mapped %",
            percent(self.primary_mapped[0], self.primary[0]),
            percent(self.primary_mapped[1], self.primary[1])
        );
        let _ = writeln!(
            out,
            "{}\t{}\tpaired in sequencing",
            self.paired[0], self.paired[1]
        );
        let _ = writeln!(out, "{}\t{}\tread1", self.read1[0], self.read1[1]);
        let _ = writeln!(out, "{}\t{}\tread2", self.read2[0], self.read2[1]);
        let _ = writeln!(
            out,
            "{}\t{}\tproperly paired",
            self.properly_paired[0], self.properly_paired[1]
        );
        let _ = writeln!(
            out,
            "{}\t{}\tproperly paired %",
            percent(self.properly_paired[0], self.paired[0]),
            percent(self.properly_paired[1], self.paired[1])
        );
        let _ = writeln!(
            out,
            "{}\t{}\twith itself and mate mapped",
            self.with_itself_and_mate_mapped[0], self.with_itself_and_mate_mapped[1]
        );
        let _ = writeln!(
            out,
            "{}\t{}\tsingletons",
            self.singletons[0], self.singletons[1]
        );
        let _ = writeln!(
            out,
            "{}\t{}\tsingletons %",
            percent(self.singletons[0], self.paired[0]),
            percent(self.singletons[1], self.paired[1])
        );
        let _ = writeln!(
            out,
            "{}\t{}\twith mate mapped to a different chr",
            self.with_mate_mapped_to_diff_chr[0], self.with_mate_mapped_to_diff_chr[1]
        );
        let _ = writeln!(
            out,
            "{}\t{}\twith mate mapped to a different chr (mapQ>=5)",
            self.with_mate_mapped_to_diff_chr_mapq5[0], self.with_mate_mapped_to_diff_chr_mapq5[1]
        );
        out
    }
}

/// Exact `bam_stat.c:100-105` percentage: `(float)n / total * 100.0` formatted as `%.2f%%`.
///
/// In C, `(float)n / total` converts `total` to `float` (single precision) before dividing,
/// then promotes the quotient to `double` for `* 100.0`.
fn percent(n: u64, total: u64) -> String {
    if total == 0 {
        "N/A".to_owned()
    } else {
        let pct = f64::from(n as f32 / total as f32) * 100.0;
        format!("{pct:.2}%")
    }
}

/// Compute `samtools 1.24 flagstat` counters by streaming a BAM file through `bmb-io`.
pub fn from_bam(bam_path: &Path) -> io::Result<Flagstat> {
    let file = BufReader::with_capacity(1 << 20, File::open(bam_path)?);
    let mut reader = ParallelBgzfReader::new(file, 2);
    let _header = bam::Header::read(&mut reader)?;
    let mut stats = Flagstat::new();
    let mut raw = Vec::new();
    while bam::read_raw_record(&mut reader, &mut raw)? {
        stats.add_raw_record(&raw)?;
    }
    Ok(stats)
}

/// Compute `samtools 1.24 flagstat` from a BAM file and write the default report to `out`.
pub fn write_from_bam(bam_path: &Path, out: &Path) -> io::Result<()> {
    let stats = from_bam(bam_path)?;
    std::fs::write(out, stats.render())
}

#[cfg(test)]
mod tests {
    use super::*;
    use bmb_io::{
        bam::{BinRule, Header, Record, Reference},
        bgzf::{BgzfWriter, Profile, Stored},
    };
    use std::io::Write;

    #[test]
    fn empty_flagstat_formats_na() {
        let s = Flagstat::new();
        assert_eq!(
            s.render(),
            concat!(
                "0 + 0 in total (QC-passed reads + QC-failed reads)\n",
                "0 + 0 primary\n",
                "0 + 0 secondary\n",
                "0 + 0 supplementary\n",
                "0 + 0 duplicates\n",
                "0 + 0 primary duplicates\n",
                "0 + 0 mapped (N/A : N/A)\n",
                "0 + 0 primary mapped (N/A : N/A)\n",
                "0 + 0 paired in sequencing\n",
                "0 + 0 read1\n",
                "0 + 0 read2\n",
                "0 + 0 properly paired (N/A : N/A)\n",
                "0 + 0 with itself and mate mapped\n",
                "0 + 0 singletons (N/A : N/A)\n",
                "0 + 0 with mate mapped to a different chr\n",
                "0 + 0 with mate mapped to a different chr (mapQ>=5)\n",
            )
        );
    }

    #[test]
    fn all_flag_categories_and_edge_cases() {
        let mut s = Flagstat::new();
        // 1. Primary paired, read1, properly paired, mapped, same chr, duplicate
        s.add(
            BAM_FPAIRED | BAM_FPROPER_PAIR | BAM_FREAD1 | BAM_FDUP,
            0,
            0,
            60,
        );
        // 2. Primary paired, read2, mapped, mate mapped on diff chr, mapq=4 (below 5)
        s.add(BAM_FPAIRED | BAM_FREAD2, 0, 1, 4);
        // 3. Primary paired, read1, mapped, mate mapped on diff chr, mapq=5 (at threshold)
        s.add(BAM_FPAIRED | BAM_FREAD1, 1, 0, 5);
        // 4. Primary paired, read2, singleton (self mapped, mate unmapped)
        s.add(BAM_FPAIRED | BAM_FREAD2 | BAM_FMUNMAP, 0, 0, 20);
        // 5. Primary paired, unmapped even with PROPER_PAIR + MUNMAP set (must NOT count
        //    as properly paired, singleton, or mapped)
        s.add(
            BAM_FPAIRED | BAM_FPROPER_PAIR | BAM_FUNMAP | BAM_FMUNMAP | BAM_FREAD1,
            -1,
            -1,
            0,
        );
        // 6. Secondary + paired + mapped + duplicate (must NOT increment paired/read1/primary_dup/primary_mapped)
        s.add(
            BAM_FPAIRED | BAM_FPROPER_PAIR | BAM_FREAD1 | BAM_FSECONDARY | BAM_FDUP,
            0,
            0,
            60,
        );
        // 7. Secondary AND supplementary both set: bam_stat.c counts ONLY secondary (else-if)
        s.add(BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FUNMAP, -1, -1, 0);
        // 8. Supplementary + mapped + duplicate
        s.add(BAM_FSUPPLEMENTARY | BAM_FDUP, 0, 0, 30);
        // 9. QC-failed primary paired singleton
        s.add(
            BAM_FQCFAIL | BAM_FPAIRED | BAM_FREAD2 | BAM_FMUNMAP,
            0,
            0,
            10,
        );
        // 10. QC-failed primary unmapped
        s.add(BAM_FQCFAIL | BAM_FUNMAP, -1, -1, 0);

        assert_eq!(s.reads, [8, 2]);
        assert_eq!(s.primary, [5, 2]);
        assert_eq!(s.secondary, [2, 0]);
        assert_eq!(s.supplementary, [1, 0]);
        assert_eq!(s.duplicates, [3, 0]);
        assert_eq!(s.primary_duplicates, [1, 0]);
        assert_eq!(s.mapped, [6, 1]);
        assert_eq!(s.primary_mapped, [4, 1]);
        assert_eq!(s.paired, [5, 1]);
        assert_eq!(s.read1, [3, 0]);
        assert_eq!(s.read2, [2, 1]);
        assert_eq!(s.properly_paired, [1, 0]);
        assert_eq!(s.with_itself_and_mate_mapped, [3, 0]);
        assert_eq!(s.singletons, [1, 1]);
        assert_eq!(s.with_mate_mapped_to_diff_chr, [2, 0]);
        assert_eq!(s.with_mate_mapped_to_diff_chr_mapq5, [1, 0]);

        let rendered = s.render();
        assert!(rendered.contains("8 + 2 in total (QC-passed reads + QC-failed reads)\n"));
        assert!(rendered.contains("6 + 1 mapped (75.00% : 50.00%)\n"));
        assert!(rendered.contains("4 + 1 primary mapped (80.00% : 50.00%)\n"));
        assert!(rendered.contains("1 + 0 properly paired (20.00% : 0.00%)\n"));
        assert!(rendered.contains("1 + 1 singletons (20.00% : 100.00%)\n"));
        assert!(rendered.contains("2 + 0 with mate mapped to a different chr\n"));
        assert!(rendered.contains("1 + 0 with mate mapped to a different chr (mapQ>=5)\n"));
    }

    #[test]
    fn percent_matches_c_float_division() {
        // Golden NA12716_20M counts:
        assert_eq!(percent(38_815_480, 38_848_867), "99.91%");
        assert_eq!(percent(33_387, 38_848_867), "0.09%");
        assert_eq!(percent(0, 0), "N/A");
        // Verify single-precision division path: 16_777_216 / 16_777_217 rounds to 1.0f32 -> 100.00%.
        assert_eq!(percent(16_777_216, 16_777_217), "100.00%");
    }

    #[test]
    fn merge_matches_sequential() {
        let records = [
            (BAM_FPAIRED | BAM_FPROPER_PAIR | BAM_FREAD1, 0, 0, 60),
            (BAM_FPAIRED | BAM_FREAD2 | BAM_FMUNMAP, 0, 0, 12),
            (BAM_FSECONDARY | BAM_FDUP, 0, 0, 0),
            (BAM_FQCFAIL | BAM_FPAIRED | BAM_FREAD1, 0, 1, 5),
        ];
        let mut seq = Flagstat::new();
        let mut a = Flagstat::new();
        let mut b = Flagstat::new();
        for (i, &(flag, tid, mtid, mapq)) in records.iter().enumerate() {
            seq.add(flag, tid, mtid, mapq);
            if i % 2 == 0 {
                a.add(flag, tid, mtid, mapq);
            } else {
                b.add(flag, tid, mtid, mapq);
            }
        }
        a.merge(&b);
        assert_eq!(a, seq);
    }

    #[test]
    fn from_bam_round_trip() {
        let dir = std::env::temp_dir().join(format!("bmb-flagstat-test-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let bam_path = dir.join("sample.bam");
        let out_path = dir.join("sample.flagstat");

        let mut stream = Vec::new();
        Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:500\n"
                .to_vec(),
            refs: vec![
                Reference {
                    name: b"chr1".to_vec(),
                    len: 1000,
                },
                Reference {
                    name: b"chr2".to_vec(),
                    len: 500,
                },
            ],
        }
        .write(&mut stream)
        .unwrap();

        let make_rec = |ref_id, next_ref_id, mapq, flag| Record {
            ref_id,
            pos: if ref_id >= 0 { 10 } else { -1 },
            mapq,
            flag,
            next_ref_id,
            next_pos: if next_ref_id >= 0 { 20 } else { -1 },
            tlen: 0,
            read_name: b"r1".to_vec(),
            cigar: if flag & BAM_FUNMAP == 0 {
                vec![4 << 4]
            } else {
                vec![]
            },
            seq: b"ACGT".to_vec(),
            qual: vec![30; 4],
            tags: vec![],
        };
        let recs = [
            make_rec(0, 0, 60, BAM_FPAIRED | BAM_FPROPER_PAIR | BAM_FREAD1),
            make_rec(0, 1, 5, BAM_FPAIRED | BAM_FREAD2 | BAM_FDUP),
            make_rec(1, -1, 0, BAM_FSECONDARY),
        ];
        let mut raw = Vec::new();
        for r in &recs {
            raw.clear();
            r.encode(BinRule::Sam, &mut raw).unwrap();
            bam::write_raw_record(&mut stream, &raw).unwrap();
        }
        let mut writer = BgzfWriter::new(Vec::new(), Stored, Profile::HTSJDK);
        writer.write_all(&stream).unwrap();
        std::fs::write(&bam_path, writer.finish().unwrap()).unwrap();

        write_from_bam(&bam_path, &out_path).unwrap();
        let text = std::fs::read_to_string(&out_path).unwrap();
        assert!(text.starts_with("3 + 0 in total (QC-passed reads + QC-failed reads)\n"));
        assert!(text.contains("2 + 0 primary\n1 + 0 secondary\n0 + 0 supplementary\n"));
        assert!(text.contains("1 + 0 duplicates\n1 + 0 primary duplicates\n"));
        assert!(text.contains("1 + 0 with mate mapped to a different chr\n"));
        assert!(text.contains("1 + 0 with mate mapped to a different chr (mapQ>=5)\n"));

        std::fs::remove_dir_all(dir).unwrap();
    }
}
