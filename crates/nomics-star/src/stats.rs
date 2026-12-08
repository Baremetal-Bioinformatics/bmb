//! STAR 2.7.11b mapping statistics and `Log.final.out` formatter (`Stats.cpp`).

use std::fmt::Write as _;
use std::fs::File;
use std::io::{self, Write};
use std::path::Path;

use crate::params::SJ_MOTIF_SIZE;
use crate::stitch::Transcript;

/// Alignment statistics accumulated across all reads (`Stats` in `Stats.h`).
#[derive(Debug, Clone, Default)]
pub struct StarStats {
    pub read_n: u64,
    pub read_bases: u64,
    pub mapped_mismatches_n: u64,
    pub mapped_ins_n: u64,
    pub mapped_del_n: u64,
    pub mapped_ins_l: u64,
    pub mapped_del_l: u64,
    pub mapped_bases: u64,
    pub mapped_portion: f64,
    pub mapped_reads_u: u64,
    pub mapped_reads_m: u64,
    pub unmapped_other: u64,
    pub unmapped_short: u64,
    pub unmapped_mismatch: u64,
    pub unmapped_multi: u64,
    pub unmapped_all: u64,
    pub chimeric_all: u64,
    pub splices_n: [u64; SJ_MOTIF_SIZE],
    pub splices_n_sjdb: u64,
}

impl StarStats {
    /// Merge worker/batch stats into `self` (`Stats::addStats`).
    pub fn add_assign(&mut self, other: &StarStats) {
        self.read_n += other.read_n;
        self.read_bases += other.read_bases;
        self.mapped_mismatches_n += other.mapped_mismatches_n;
        self.mapped_ins_n += other.mapped_ins_n;
        self.mapped_del_n += other.mapped_del_n;
        self.mapped_ins_l += other.mapped_ins_l;
        self.mapped_del_l += other.mapped_del_l;
        self.mapped_bases += other.mapped_bases;
        self.mapped_portion += other.mapped_portion;
        self.mapped_reads_u += other.mapped_reads_u;
        self.mapped_reads_m += other.mapped_reads_m;
        self.unmapped_other += other.unmapped_other;
        self.unmapped_short += other.unmapped_short;
        self.unmapped_mismatch += other.unmapped_mismatch;
        self.unmapped_multi += other.unmapped_multi;
        self.unmapped_all += other.unmapped_all;
        self.chimeric_all += other.chimeric_all;
        self.splices_n_sjdb += other.splices_n_sjdb;
        for i in 0..SJ_MOTIF_SIZE {
            self.splices_n[i] += other.splices_n[i];
        }
    }

    /// Accumulate unique-read transcript stats (`Stats::transcriptStats`, `Stats.cpp` L35–56).
    pub fn record_unique_transcript(&mut self, tr: &Transcript, l_read: usize) {
        self.mapped_mismatches_n += tr.n_mm as u64;
        self.mapped_ins_n += tr.n_ins as u64;
        self.mapped_del_n += tr.n_del as u64;
        self.mapped_ins_l += tr.l_ins;
        self.mapped_del_l += tr.l_del;

        if tr.n_exons == 0 {
            return;
        }
        let mut mapped_l = 0u64;
        for ex in tr.exons.iter().take(tr.n_exons) {
            mapped_l += ex.len as u64;
        }
        for i in 0..tr.n_exons - 1 {
            if tr.canon_sj[i] >= 0 {
                self.splices_n[tr.canon_sj[i] as usize] += 1;
            }
            if tr.sj_annot[i] == 1 {
                self.splices_n_sjdb += 1;
            }
        }
        self.mapped_bases += mapped_l;
        self.mapped_portion += mapped_l as f64 / l_read as f64;
    }

    /// Format `Log.final.out` matching `Stats::reportFinal` (`Stats.cpp` L99–145).
    pub fn format_log_final(&self, elapsed_secs: f64) -> String {
        let mut s = String::new();
        let speed_m_hr = if elapsed_secs > 0.0 {
            (self.read_n as f64) / 1e6 / elapsed_secs * 3600.0
        } else {
            0.0
        };
        let rn = self.read_n as f64;
        let mb = self.mapped_bases as f64;
        let pct = |v: u64| {
            if self.read_n > 0 {
                v as f64 / rn * 100.0
            } else {
                0.0
            }
        };

        let _ = writeln!(s, "{:>50}nomics-star", "Started job on |\t");
        let _ = writeln!(s, "{:>50}nomics-star", "Started mapping on |\t");
        let _ = writeln!(s, "{:>50}nomics-star", "Finished on |\t");
        let _ = writeln!(
            s,
            "{:>50}{:.2}",
            "Mapping speed, Million of reads per hour |\t", speed_m_hr
        );
        s.push('\n');
        let _ = writeln!(s, "{:>50}{}", "Number of input reads |\t", self.read_n);
        let _ = writeln!(
            s,
            "{:>50}{}",
            "Average input read length |\t",
            self.read_bases.checked_div(self.read_n).unwrap_or(0)
        );
        let _ = write!(s, "{:>50}", "UNIQUE READS:\n");
        let _ = writeln!(
            s,
            "{:>50}{}",
            "Uniquely mapped reads number |\t", self.mapped_reads_u
        );
        let _ = writeln!(
            s,
            "{:>50}{:.2}%",
            "Uniquely mapped reads % |\t",
            pct(self.mapped_reads_u)
        );
        let _ = writeln!(
            s,
            "{:>50}{:.2}",
            "Average mapped length |\t",
            if self.mapped_reads_u > 0 {
                mb / self.mapped_reads_u as f64
            } else {
                0.0
            }
        );
        let splices_total: u64 = self.splices_n.iter().sum();
        let _ = writeln!(s, "{:>50}{}", "Number of splices: Total |\t", splices_total);
        let _ = writeln!(
            s,
            "{:>50}{}",
            "Number of splices: Annotated (sjdb) |\t", self.splices_n_sjdb
        );
        let _ = writeln!(
            s,
            "{:>50}{}",
            "Number of splices: GT/AG |\t",
            self.splices_n[1] + self.splices_n[2]
        );
        let _ = writeln!(
            s,
            "{:>50}{}",
            "Number of splices: GC/AG |\t",
            self.splices_n[3] + self.splices_n[4]
        );
        let _ = writeln!(
            s,
            "{:>50}{}",
            "Number of splices: AT/AC |\t",
            self.splices_n[5] + self.splices_n[6]
        );
        let _ = writeln!(
            s,
            "{:>50}{}",
            "Number of splices: Non-canonical |\t", self.splices_n[0]
        );
        let _ = writeln!(
            s,
            "{:>50}{:.2}%",
            "Mismatch rate per base, % |\t",
            if self.mapped_bases > 0 {
                self.mapped_mismatches_n as f64 / mb * 100.0
            } else {
                0.0
            }
        );
        let _ = writeln!(
            s,
            "{:>50}{:.2}%",
            "Deletion rate per base |\t",
            if self.mapped_bases > 0 {
                self.mapped_del_l as f64 / mb * 100.0
            } else {
                0.0
            }
        );
        let _ = writeln!(
            s,
            "{:>50}{:.2}",
            "Deletion average length |\t",
            if self.mapped_del_n > 0 {
                self.mapped_del_l as f64 / self.mapped_del_n as f64
            } else {
                0.0
            }
        );
        let _ = writeln!(
            s,
            "{:>50}{:.2}%",
            "Insertion rate per base |\t",
            if self.mapped_bases > 0 {
                self.mapped_ins_l as f64 / mb * 100.0
            } else {
                0.0
            }
        );
        let _ = writeln!(
            s,
            "{:>50}{:.2}",
            "Insertion average length |\t",
            if self.mapped_ins_n > 0 {
                self.mapped_ins_l as f64 / self.mapped_ins_n as f64
            } else {
                0.0
            }
        );
        let _ = write!(s, "{:>50}", "MULTI-MAPPING READS:\n");
        let _ = writeln!(
            s,
            "{:>50}{}",
            "Number of reads mapped to multiple loci |\t", self.mapped_reads_m
        );
        let _ = writeln!(
            s,
            "{:>50}{:.2}%",
            "% of reads mapped to multiple loci |\t",
            pct(self.mapped_reads_m)
        );
        let _ = writeln!(
            s,
            "{:>50}{}",
            "Number of reads mapped to too many loci |\t", self.unmapped_multi
        );
        let _ = writeln!(
            s,
            "{:>50}{:.2}%",
            "% of reads mapped to too many loci |\t",
            pct(self.unmapped_multi)
        );
        let _ = write!(s, "{:>50}", "UNMAPPED READS:\n");
        let _ = writeln!(
            s,
            "{:>50}{}",
            "Number of reads unmapped: too many mismatches |\t", self.unmapped_mismatch
        );
        let _ = writeln!(
            s,
            "{:>50}{:.2}%",
            "% of reads unmapped: too many mismatches |\t",
            pct(self.unmapped_mismatch)
        );
        let _ = writeln!(
            s,
            "{:>50}{}",
            "Number of reads unmapped: too short |\t", self.unmapped_short
        );
        let _ = writeln!(
            s,
            "{:>50}{:.2}%",
            "% of reads unmapped: too short |\t",
            pct(self.unmapped_short)
        );
        let _ = writeln!(
            s,
            "{:>50}{}",
            "Number of reads unmapped: other |\t", self.unmapped_other
        );
        let _ = writeln!(
            s,
            "{:>50}{:.2}%",
            "% of reads unmapped: other |\t",
            pct(self.unmapped_other)
        );
        let _ = write!(s, "{:>50}", "CHIMERIC READS:\n");
        let _ = writeln!(
            s,
            "{:>50}{}",
            "Number of chimeric reads |\t", self.chimeric_all
        );
        let _ = writeln!(
            s,
            "{:>50}{:.2}%",
            "% of chimeric reads |\t",
            pct(self.chimeric_all)
        );
        s
    }

    pub fn write_log_final(&self, path: &Path, elapsed_secs: f64) -> io::Result<()> {
        let mut f = File::create(path)?;
        f.write_all(self.format_log_final(elapsed_secs).as_bytes())
    }
}
