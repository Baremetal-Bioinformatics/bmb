//! DeepVariant 1.10.0 reference-confidence gVCF block calling and variant interleaving.
//!
//! Matches DeepVariant's non-variant reference-confidence model (`p_error = 0.05`,
//! depth rescaling above 100x, GQ capped at 50, default `binsize = 1` block merging
//! split on variant spans, target interval boundaries, and `DP == 0` transitions)
//! and GLnexus-compatible `<*>` VCF 4.2 formatting.

use std::fmt::Write as _;
use std::io;

use crate::align::ContigManifest;

/// Per-base `(ref_n, total_n)` counts over a contiguous 0-based half-open span `[start, end)`.
#[derive(Debug, Clone)]
pub struct GvcfSpanCounts {
    pub start: u32,
    pub end: u32,
    pub counts: Vec<(u16, u16)>,
}

/// Compact per-contig base counts for gVCF emission (empty when `--emit-gvcf` is disabled).
#[derive(Debug, Clone, Default)]
pub enum GvcfCounts {
    #[default]
    None,
    /// Sorted, disjoint spans with zero aligned reads (emits `./.:0:0:0,0,0` blocks in O(1)).
    ZeroSpans(Vec<(u32, u32)>),
    /// Sorted, disjoint spans with per-base `(ref_n, total_n)` counts.
    Spans(Vec<GvcfSpanCounts>),
}

/// One emitted variant record formatted for `.g.vcf.gz` (with `<*>` appended to ALT,
/// `0` appended to AD/VAF, and `990` appended to PL for `<*>` genotypes).
#[derive(Debug, Clone)]
pub struct EmittedVariant {
    /// 0-based start position.
    pub start: u32,
    /// 0-based exclusive end position (`start + ref_len` after allele simplification).
    pub end: u32,
    /// Complete newline-terminated gVCF line.
    pub gvcf_line: String,
}

const P_ERROR: f64 = 0.05;
const P_MATCH: f64 = 1.0 - P_ERROR;

/// Compute DeepVariant non-variant reference-confidence `(gq, [pl0, pl1, pl2])`
/// from `(ref_n, total_n)` at a position with reference base `ref_base`.
#[inline]
pub fn compute_ref_confidence(ref_base: u8, ref_n: u16, total_n: u16) -> (u8, [i32; 3]) {
    if total_n == 0 || !matches!(ref_base.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T') {
        return (0, [0, 0, 0]);
    }
    let (rn, tn) = if total_n > 100 {
        let scaled = ((f64::from(ref_n) / f64::from(total_n)) * 100.0).ceil() as u32;
        (scaled.min(100), 100u32)
    } else {
        (u32::from(ref_n).min(u32::from(total_n)), u32::from(total_n))
    };

    let log10_match = P_MATCH.log10();
    let log10_err = P_ERROR.log10();
    let log10_half = 0.5_f64.log10();

    let rf = f64::from(rn);
    let nonref = f64::from(tn - rn);
    let tf = f64::from(tn);

    let l_ref = rf * log10_match + nonref * log10_err;
    let l_het = tf * log10_half;
    let l_hom = rf * log10_err + nonref * log10_match;

    let l_max = l_ref.max(l_het).max(l_hom);
    let w_ref = 10.0_f64.powf(l_ref - l_max);
    let w_het = 10.0_f64.powf(l_het - l_max);
    let w_hom = 10.0_f64.powf(l_hom - l_max);
    let w_sum = w_ref + w_het + w_hom;

    // `(w_het + w_hom) / w_sum` equals `1 - p_ref` without catastrophic cancellation near `p_ref = 1`.
    let one_minus_p_ref = ((w_het + w_hom) / w_sum).max(1e-10);
    let gq = (-10.0 * one_minus_p_ref.log10()).round().clamp(0.0, 50.0) as u8;

    let pl0 = (-10.0 * (l_ref - l_max)).round().max(0.0) as i32;
    let pl1 = (-10.0 * (l_het - l_max)).round().max(0.0) as i32;
    let pl2 = (-10.0 * (l_hom - l_max)).round().max(0.0) as i32;
    (gq, [pl0, pl1, pl2])
}

/// Write the VCF 4.2 gVCF header (matching DeepVariant + GLnexus schema).
pub fn write_gvcf_header(
    hdr: &mut String,
    backend_label: &str,
    manifest: &[ContigManifest],
    sample_name: &str,
    pcr_filter: bool,
) {
    hdr.push_str("##fileformat=VCFv4.2\n");
    let _ = writeln!(
        hdr,
        "##source=bmb-dv (native GPU minimizer + DeepVariant 1.10.0 weights; {backend_label} inference)"
    );
    hdr.push_str("##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
    hdr.push_str("##FILTER=<ID=RefCall,Description=\"Genotyping model thinks this site is reference.\">\n");
    hdr.push_str("##FILTER=<ID=LowQual,Description=\"Confidence in this variant being real is below calling threshold.\">\n");
    hdr.push_str("##FILTER=<ID=NoCall,Description=\"Site has depth=0 resulting in no call.\">\n");
    if pcr_filter {
        hdr.push_str("##FILTER=<ID=PcrHomopolymer,Description=\"PCR WGS: biallelic heterozygous 1 bp indel in a reference homopolymer of at least 8 bases with unrounded QUAL below 10\">\n");
    }
    hdr.push_str("##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position (for use with symbolic alleles)\">\n");
    hdr.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    hdr.push_str("##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Conditional genotype quality\">\n");
    hdr.push_str("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n");
    hdr.push_str("##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum DP observed within the GVCF block.\">\n");
    hdr.push_str("##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Read depth for each allele\">\n");
    hdr.push_str("##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"Variant allele fractions.\">\n");
    hdr.push_str("##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods rounded to the closest integer\">\n");
    for m in manifest {
        let _ = writeln!(hdr, "##contig=<ID={},length={}>", m.name, m.len);
    }
    let _ = writeln!(
        hdr,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}"
    );
}

#[derive(Clone, Copy)]
struct RefBlock {
    start: u32,
    end: u32,
    gq: u8,
    is_zero_dp: bool,
    min_dp: u16,
    pl: [i32; 3],
}

#[inline]
fn flush_ref_block(out: &mut String, chrom: &str, refseq: &[u8], blk: RefBlock) {
    let raw_ref = refseq
        .get(blk.start as usize)
        .copied()
        .unwrap_or(b'N')
        .to_ascii_uppercase();
    let ref_ch = if raw_ref.is_ascii_alphabetic() {
        raw_ref as char
    } else {
        'N'
    };
    let gt = if blk.is_zero_dp { "./." } else { "0/0" };
    let _ = writeln!(
        out,
        "{chrom}\t{}\t.\t{ref_ch}\t<*>\t.\t.\tEND={}\tGT:GQ:MIN_DP:PL\t{gt}:{}:{}:{},{},{}",
        blk.start + 1,
        blk.end,
        blk.gq,
        blk.min_dp,
        blk.pl[0],
        blk.pl[1],
        blk.pl[2],
    );
}

struct NonVariantSpan<'a> {
    start: u32,
    counts: Option<&'a [(u16, u16)]>,
}

fn emit_nonvariant_run(
    out: &mut String,
    chrom: &str,
    refseq: &[u8],
    span: NonVariantSpan<'_>,
    run_range: std::ops::Range<u32>,
    write_chunk: &mut impl FnMut(&str) -> io::Result<()>,
) -> io::Result<()> {
    let (run_start, run_end) = (run_range.start, run_range.end);
    if run_start >= run_end {
        return Ok(());
    }
    let Some(slice) = span.counts else {
        flush_ref_block(
            out,
            chrom,
            refseq,
            RefBlock {
                start: run_start,
                end: run_end,
                gq: 0,
                is_zero_dp: true,
                min_dp: 0,
                pl: [0, 0, 0],
            },
        );
        if out.len() >= 4 << 20 {
            write_chunk(out)?;
            out.clear();
        }
        return Ok(());
    };

    let mut open: Option<RefBlock> = None;
    for pos in run_start..run_end {
        let (ref_n, total_n) = slice[(pos - span.start) as usize];
        let ref_b = refseq.get(pos as usize).copied().unwrap_or(b'N');
        let (gq, pl) = compute_ref_confidence(ref_b, ref_n, total_n);
        let is_zero_dp = total_n == 0;
        match &mut open {
            Some(blk) if blk.gq == gq && blk.is_zero_dp == is_zero_dp => {
                blk.end = pos + 1;
                if total_n < blk.min_dp {
                    blk.min_dp = total_n;
                    blk.pl = pl;
                }
            }
            _ => {
                if let Some(prev) = open.take() {
                    flush_ref_block(out, chrom, refseq, prev);
                    if out.len() >= 4 << 20 {
                        write_chunk(out)?;
                        out.clear();
                    }
                }
                open = Some(RefBlock {
                    start: pos,
                    end: pos + 1,
                    gq,
                    is_zero_dp,
                    min_dp: total_n,
                    pl,
                });
            }
        }
    }
    if let Some(prev) = open {
        flush_ref_block(out, chrom, refseq, prev);
        if out.len() >= 4 << 20 {
            write_chunk(out)?;
            out.clear();
        }
    }
    Ok(())
}

/// Interleave emitted variant records and merged non-variant `<*>` reference blocks
/// in strict coordinate order for one contig.
pub fn write_gvcf_contig(
    chrom: &str,
    refseq: &[u8],
    counts: &GvcfCounts,
    variants: &[EmittedVariant],
    write_chunk: &mut impl FnMut(&str) -> io::Result<()>,
) -> io::Result<()> {
    let mut out = String::with_capacity(1 << 20);
    let mut vi = 0usize;
    let mut covered_until = 0u32;

    let mut process_span =
        |span_start: u32, span_end: u32, span_counts: Option<&[(u16, u16)]>| -> io::Result<()> {
            if span_start >= span_end {
                return Ok(());
            }
            // Emit any variants starting at or before `max(span_start, covered_until)`.
            while vi < variants.len() && variants[vi].start <= span_start.max(covered_until) {
                out.push_str(&variants[vi].gvcf_line);
                covered_until = covered_until.max(variants[vi].end);
                vi += 1;
                if out.len() >= 4 << 20 {
                    write_chunk(&out)?;
                    out.clear();
                }
            }

            let mut cur = span_start.max(covered_until);
            while cur < span_end {
                let next_v_start = if vi < variants.len() && variants[vi].start < span_end {
                    variants[vi].start
                } else {
                    span_end
                };
                if cur < next_v_start {
                    emit_nonvariant_run(
                        &mut out,
                        chrom,
                        refseq,
                        NonVariantSpan {
                            start: span_start,
                            counts: span_counts,
                        },
                        cur..next_v_start,
                        write_chunk,
                    )?;
                }
                cur = next_v_start;
                if cur < span_end {
                    while vi < variants.len() && variants[vi].start <= cur.max(covered_until) {
                        out.push_str(&variants[vi].gvcf_line);
                        covered_until = covered_until.max(variants[vi].end);
                        cur = cur.max(covered_until);
                        vi += 1;
                        if out.len() >= 4 << 20 {
                            write_chunk(&out)?;
                            out.clear();
                        }
                    }
                }
            }
            Ok(())
        };

    match counts {
        GvcfCounts::None => {}
        GvcfCounts::ZeroSpans(spans) => {
            for &(s, e) in spans {
                process_span(s, e, None)?;
            }
        }
        GvcfCounts::Spans(spans) => {
            for sp in spans {
                process_span(sp.start, sp.end, Some(&sp.counts))?;
            }
        }
    }

    while vi < variants.len() {
        out.push_str(&variants[vi].gvcf_line);
        vi += 1;
        if out.len() >= 4 << 20 {
            write_chunk(&out)?;
            out.clear();
        }
    }
    if !out.is_empty() {
        write_chunk(&out)?;
    }
    Ok(())
}

/// Append `,990` to `out` for all genotype combinations involving the `<*>` allele
/// appended after `num_alts` observed alternate alleles (`num_alts + 2` entries).
#[inline]
pub fn write_gvcf_nonref_pl_tail(out: &mut String, num_alts: usize) {
    for _ in 0..(num_alts + 2) {
        out.push_str(",990");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use bmb_io::bgzf::ParallelBgzfWriter;
    use bmb_io::htsjdk_index::write_tbi_htsjdk_vcf;
    use std::fs::File;
    use std::io::Write as _;

    #[test]
    fn ref_confidence_matches_deepvariant_model() {
        // Zero depth -> GQ 0, PL 0,0,0
        assert_eq!(compute_ref_confidence(b'A', 0, 0), (0, [0, 0, 0]));
        // Non-ACGT ref base -> GQ 0, PL 0,0,0 even with reads
        assert_eq!(compute_ref_confidence(b'N', 30, 30), (0, [0, 0, 0]));

        // 10/10 ref matches: l_ref = 10*log10(0.95), l_het = 10*log10(0.5), l_hom = 10*log10(0.05)
        let (gq10, pl10) = compute_ref_confidence(b'A', 10, 10);
        assert_eq!(gq10, 28);
        assert_eq!(pl10, [0, 28, 128]);

        // 30/30 ref matches: raw GQ ~84 -> clamped to 50
        let (gq30, pl30) = compute_ref_confidence(b'C', 30, 30);
        assert_eq!(gq30, 50);
        assert_eq!(pl30[0], 0);
        assert_eq!(pl30[1], 84);
        assert_eq!(pl30[2], 384);

        // Depth > 100 rescaling: (199, 200) -> ceil(199/200 * 100) = 100 -> same as (100, 100)
        assert_eq!(
            compute_ref_confidence(b'G', 199, 200),
            compute_ref_confidence(b'G', 100, 100)
        );
        // (150, 200) -> (75, 100)
        assert_eq!(
            compute_ref_confidence(b'T', 150, 200),
            compute_ref_confidence(b'T', 75, 100)
        );

        // 0/10 ref matches (all mismatches): hom-alt is best -> GQ 0, pl2 = 0
        let (gq_alt, pl_alt) = compute_ref_confidence(b'A', 0, 10);
        assert_eq!(gq_alt, 0);
        assert_eq!(pl_alt[2], 0);
        assert!(pl_alt[0] > 100);
    }

    #[test]
    fn gvcf_merges_blocks_splits_on_dp0_intervals_and_interleaves_variants() {
        let refseq = b"ACGTACGTACGTACGTACGT"; // 20 bp
        // Two target intervals: [0, 10) and [12, 20)
        // Span 1 [0, 10):
        //   0..2: DP=0 (should become ./.:0:0:0,0,0 END=2)
        //   2..5: (30, 30), (25, 25), (40, 40) -> all GQ=50, min_dp=25, representative PL from DP=25
        //   5..8: covered by deletion variant at pos=5 REF=CGT ([5, 8))
        //   8..9: (10, 10) -> GQ=28
        //   9..10: (0, 10) -> GQ=0, DP=10 (NOT zero DP -> GT=0/0, must split from DP=0)
        // Span 2 [12, 20):
        //   12..14: (30, 30) -> GQ=50 (separate block because of interval boundary)
        //   14..15: SNP variant at pos=14 REF=G
        //   15..16: overlapping/adjacent SNP at pos=15 REF=T
        //   16..20: DP=0 -> ./.:0:0:0,0,0 END=20
        let span1 = GvcfSpanCounts {
            start: 0,
            end: 10,
            counts: vec![
                (0, 0),
                (0, 0),
                (30, 30),
                (25, 25),
                (40, 40),
                (15, 30),
                (15, 30),
                (15, 30),
                (10, 10),
                (0, 10),
            ],
        };
        let span2 = GvcfSpanCounts {
            start: 12,
            end: 20,
            counts: vec![
                (30, 30),
                (30, 30),
                (15, 30),
                (15, 30),
                (0, 0),
                (0, 0),
                (0, 0),
                (0, 0),
            ],
        };
        let counts = GvcfCounts::Spans(vec![span1, span2]);
        let variants = vec![
            EmittedVariant {
                start: 5,
                end: 8,
                gvcf_line: "chr1\t6\t.\tCGT\tC,<*>\t40.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:40:30:15,15,0:0.5,0:40,0,42,990,990,990\n".into(),
            },
            // Variant nested inside deletion span [5, 8) to test overlap ordering!
            EmittedVariant {
                start: 6,
                end: 7,
                gvcf_line: "chr1\t7\t.\tG\tA,<*>\t12.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:12:30:20,10,0:0.3333,0:12,0,30,990,990,990\n".into(),
            },
            EmittedVariant {
                start: 14,
                end: 15,
                gvcf_line: "chr1\t15\t.\tG\tA,<*>\t35.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:35:30:15,15,0:0.5,0:35,0,35,990,990,990\n".into(),
            },
            EmittedVariant {
                start: 15,
                end: 16,
                gvcf_line: "chr1\t16\t.\tT\tC,<*>\t35.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:35:30:15,15,0:0.5,0:35,0,35,990,990,990\n".into(),
            },
        ];

        let mut out = String::new();
        write_gvcf_contig("chr1", refseq, &counts, &variants, &mut |chunk| {
            out.push_str(chunk);
            Ok(())
        })
        .unwrap();

        let lines: Vec<&str> = out.lines().collect();
        let (_, pl25) = compute_ref_confidence(b'G', 25, 25);
        let (_, pl10) = compute_ref_confidence(b'A', 10, 10);
        let (_, pl0_10) = compute_ref_confidence(b'C', 0, 10);
        let (_, pl30) = compute_ref_confidence(b'A', 30, 30);

        assert_eq!(lines.len(), 10, "lines:\n{out}");
        assert_eq!(lines[0], "chr1\t1\t.\tA\t<*>\t.\t.\tEND=2\tGT:GQ:MIN_DP:PL\t./.:0:0:0,0,0");
        assert_eq!(
            lines[1],
            format!("chr1\t3\t.\tG\t<*>\t.\t.\tEND=5\tGT:GQ:MIN_DP:PL\t0/0:50:25:{},{},{}", pl25[0], pl25[1], pl25[2])
        );
        assert!(lines[2].starts_with("chr1\t6\t.\tCGT\tC,<*>\t"));
        assert!(lines[3].starts_with("chr1\t7\t.\tG\tA,<*>\t"));
        assert_eq!(
            lines[4],
            format!("chr1\t9\t.\tA\t<*>\t.\t.\tEND=9\tGT:GQ:MIN_DP:PL\t0/0:28:10:{},{},{}", pl10[0], pl10[1], pl10[2])
        );
        assert_eq!(
            lines[5],
            format!("chr1\t10\t.\tC\t<*>\t.\t.\tEND=10\tGT:GQ:MIN_DP:PL\t0/0:0:10:{},{},{}", pl0_10[0], pl0_10[1], pl0_10[2])
        );
        assert_eq!(
            lines[6],
            format!("chr1\t13\t.\tA\t<*>\t.\t.\tEND=14\tGT:GQ:MIN_DP:PL\t0/0:50:30:{},{},{}", pl30[0], pl30[1], pl30[2])
        );
        assert!(lines[7].starts_with("chr1\t15\t.\tG\tA,<*>\t"));
        assert!(lines[8].starts_with("chr1\t16\t.\tT\tC,<*>\t"));
        assert_eq!(lines[9], "chr1\t17\t.\tA\t<*>\t.\t.\tEND=20\tGT:GQ:MIN_DP:PL\t./.:0:0:0,0,0");

        // Verify strict coordinate ordering across all emitted records
        let positions: Vec<u32> = lines
            .iter()
            .map(|l| l.split('\t').nth(1).unwrap().parse().unwrap())
            .collect();
        assert!(positions.windows(2).all(|w| w[0] < w[1]), "positions: {positions:?}");

        // Verify BGZF + TBI index generation succeeds on this exact gVCF output
        let dir = std::env::temp_dir().join(format!("bmb_dv_gvcf_tbi_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let gvcf_gz = dir.join("sample.deepvariant.g.vcf.gz");
        let tbi = dir.join("sample.deepvariant.g.vcf.gz.tbi");
        let manifest = [ContigManifest {
            cid: 0,
            name: "chr1".into(),
            len: 20,
            n_reads: 10,
        }];
        let mut hdr = String::new();
        write_gvcf_header(&mut hdr, "FP16 Metal MPSGraph", &manifest, "HG002", false);
        {
            let f = File::create(&gvcf_gz).unwrap();
            let mut w = ParallelBgzfWriter::new(f, 2);
            w.write_all(hdr.as_bytes()).unwrap();
            w.write_all(out.as_bytes()).unwrap();
            w.finish().unwrap();
        }
        write_tbi_htsjdk_vcf(&gvcf_gz, &tbi).unwrap();
        let tbi_bytes = std::fs::read(&tbi).unwrap();
        assert!(tbi_bytes.len() > 28);
        assert_eq!(&tbi_bytes[..2], &[0x1f, 0x8b]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn gvcf_handles_variant_straddling_target_start_and_zero_spans() {
        let refseq = b"ACGTACGTACGT";
        let counts = GvcfCounts::ZeroSpans(vec![(4, 12)]);
        // Deletion starting at pos 2, REF="GTAC" ([2, 6)) straddling target start 4!
        let variants = vec![EmittedVariant {
            start: 2,
            end: 6,
            gvcf_line: "chr1\t3\t.\tGTAC\tG,<*>\t30.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:20:10,10,0:0.5,0:30,0,30,990,990,990\n".into(),
        }];
        let mut out = String::new();
        write_gvcf_contig("chr1", refseq, &counts, &variants, &mut |chunk| {
            out.push_str(chunk);
            Ok(())
        })
        .unwrap();
        let lines: Vec<&str> = out.lines().collect();
        assert_eq!(lines.len(), 2, "lines:\n{out}");
        assert!(lines[0].starts_with("chr1\t3\t.\tGTAC\tG,<*>\t"));
        assert_eq!(lines[1], "chr1\t7\t.\tG\t<*>\t.\t.\tEND=12\tGT:GQ:MIN_DP:PL\t./.:0:0:0,0,0");
    }

    #[test]
    fn nonref_pl_tail_has_exact_cardinality() {
        let mut s = String::from("40,0,42");
        write_gvcf_nonref_pl_tail(&mut s, 1);
        assert_eq!(s, "40,0,42,990,990,990");

        let mut s2 = String::from("50,0,50,50,10,50");
        write_gvcf_nonref_pl_tail(&mut s2, 2);
        assert_eq!(s2, "50,0,50,50,10,50,990,990,990,990");
    }
}
