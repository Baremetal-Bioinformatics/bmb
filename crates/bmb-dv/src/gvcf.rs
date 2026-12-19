//! DeepVariant 1.10.0 reference-confidence gVCF block calling and variant interleaving.
//!
//! Per-site reference confidence matches upstream DeepVariant `r1.10`
//! (`make_examples_options.py`, `variant_caller.py`, and
//! `third_party/nucleus/io/vcf_conversion.cc`):
//! - `p_error = 0.001`, `gvcf_gq_binsize = 5`, `max_gq = 50`, depth rescaling above `100x`
//!   (`ceil(ref_n / total_n * 100)`), cached in an exact 5,151-entry lookup table.
//! - Floored GQ (`floor`) and truncated zero-shifted Phred PLs (`as i32`).
//! - Zero-depth sites (`DP = 0`) yield `0/0`, `GQ = 1`, `MIN_DP = 0`, `PL = 0,0,0`.
//! - Ambiguous / non-ACGT reference bases (`N`) are skipped and split reference blocks.
//! - Sites with contradictory likelihoods (where hom-ref is not maximal) are emitted as
//!   individual 1 bp `./.` records (`variant_caller.py:384-410`).
//! - Contiguous valid non-variant sites with matching quantized GQ merge into `0/0` blocks
//!   reporting `QUAL = 0`, `GQ = min(raw_gq)`, `MIN_DP = min(dp)`, and `PL` from the first
//!   position achieving `min(raw_gq)`. Note: unlike upstream `merge_variants.cc` (which
//!   splits blocks at 1,000 bp partition boundaries and trims pre-built blocks around
//!   variants), blocks here span contiguous non-variant runs directly.
//! - Variant rows extend `ALT` with `<*>`, `AD`/`VAF` with `,0`, and `PL` with `num_alts + 2`
//!   copies of `,990`.

use std::fmt::Write as _;
use std::io;
use std::sync::OnceLock;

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
    /// Sorted, disjoint spans with zero aligned reads (emits `0/0:1:0:0,0,0` blocks over ACGT runs).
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

/// DeepVariant `r1.10` `make_examples_options.py` defaults.
pub const P_ERROR: f64 = 0.001;
pub const GVCF_GQ_BINSIZE: u8 = 5;
pub const GVCF_MAX_GQ: u8 = 50;
const MAX_CACHE_COVERAGE: usize = 100;
const CACHE_ENTRIES: usize = (MAX_CACHE_COVERAGE + 1) * (MAX_CACHE_COVERAGE + 2) / 2;

/// Cached reference-confidence result for one `(ref_n, total_n)` pair at a canonical DNA base.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RefConfidence {
    pub raw_gq: u8,
    pub quantized_gq: u8,
    pub has_valid_gl: bool,
    pub pl: [i32; 3],
}

#[inline]
pub fn quantize_gq(raw_gq: u8, binsize: u8) -> u8 {
    if raw_gq < 1 {
        0
    } else {
        let bs = binsize.max(1);
        ((raw_gq - 1) / bs) * bs + 1
    }
}

fn compute_ref_confidence_uncached(rn: u32, tn: u32) -> RefConfidence {
    if tn == 0 {
        // Upstream `variant_caller.py:236-238`: `normalize_log10_probs([-1, -1, -1])`
        // -> log10(1/3) each -> raw_gq = floor(-10 * log10(2/3)) = 1, PL = [0, 0, 0].
        return RefConfidence {
            raw_gq: 1,
            quantized_gq: quantize_gq(1, GVCF_GQ_BINSIZE),
            has_valid_gl: true,
            pl: [0, 0, 0],
        };
    }

    let log10_match = (1.0 - P_ERROR).log10();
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

    // `p_error = 1 - p_ref = (w_het + w_hom) / w_sum`, avoiding cancellation near `p_ref = 1`.
    let one_minus_p_ref = (w_het + w_hom) / w_sum;
    let raw_gq = if one_minus_p_ref <= 0.0 {
        GVCF_MAX_GQ
    } else {
        ((-10.0 * one_minus_p_ref.log10()).floor().clamp(0.0, f64::from(GVCF_MAX_GQ))) as u8
    };
    let quantized_gq = quantize_gq(raw_gq, GVCF_GQ_BINSIZE);
    let has_valid_gl = l_ref >= l_het && l_ref >= l_hom;

    // Upstream `vcf_conversion.cc:1220-1229`: truncate zero-shifted Phred values to integer.
    let pl0 = (-10.0 * (l_ref - l_max)).max(0.0) as i32;
    let pl1 = (-10.0 * (l_het - l_max)).max(0.0) as i32;
    let pl2 = (-10.0 * (l_hom - l_max)).max(0.0) as i32;

    RefConfidence {
        raw_gq,
        quantized_gq,
        has_valid_gl,
        pl: [pl0, pl1, pl2],
    }
}

fn ref_conf_table() -> &'static [RefConfidence; CACHE_ENTRIES] {
    static TABLE: OnceLock<Box<[RefConfidence; CACHE_ENTRIES]>> = OnceLock::new();
    TABLE.get_or_init(|| {
        let mut arr = Box::new(
            [RefConfidence {
                raw_gq: 0,
                quantized_gq: 0,
                has_valid_gl: false,
                pl: [0, 0, 0],
            }; CACHE_ENTRIES],
        );
        for tn in 0..=MAX_CACHE_COVERAGE {
            let base = tn * (tn + 1) / 2;
            for rn in 0..=tn {
                arr[base + rn] = compute_ref_confidence_uncached(rn as u32, tn as u32);
            }
        }
        arr
    })
}

/// Look up DeepVariant 1.10.0 reference-confidence for `(ref_base, ref_n, total_n)`.
/// Returns `None` for ambiguous / non-ACGT reference bases (skipped per `variant_caller.py:354`).
#[inline]
pub fn compute_ref_confidence(ref_base: u8, ref_n: u16, total_n: u16) -> Option<RefConfidence> {
    if !matches!(ref_base.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T') {
        return None;
    }
    let (rn, tn) = if usize::from(total_n) > MAX_CACHE_COVERAGE {
        let scaled =
            ((f64::from(ref_n) / f64::from(total_n)) * (MAX_CACHE_COVERAGE as f64)).ceil() as usize;
        (scaled.min(MAX_CACHE_COVERAGE), MAX_CACHE_COVERAGE)
    } else {
        let t = usize::from(total_n);
        (usize::from(ref_n).min(t), t)
    };
    let idx = tn * (tn + 1) / 2 + rn;
    Some(ref_conf_table()[idx])
}

/// Write the VCF 4.2 gVCF header (matching DeepVariant + GLnexus schema).
pub fn write_gvcf_header(
    hdr: &mut String,
    backend_label: &str,
    manifest: &[ContigManifest],
    sample_name: &str,
    pcr_filter: bool,
    wes: bool,
) {
    hdr.push_str("##fileformat=VCFv4.2\n");
    hdr.push_str("##DeepVariant_version=1.10.0\n");
    if wes {
        let _ = writeln!(
            hdr,
            "##source=bmb-dv (native GPU minimizer + DeepVariant 1.10.0 WES weights; {backend_label} inference)"
        );
    } else {
        let _ = writeln!(
            hdr,
            "##source=bmb-dv (native GPU minimizer + DeepVariant 1.10.0 weights; {backend_label} inference)"
        );
    }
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
    quantized_gq: u8,
    min_raw_gq: u8,
    min_dp: u16,
    /// PL taken from the first site in the block achieving `min_raw_gq`
    /// (independent of `min_dp`, matching `variant_caller.py:363-376`).
    pl: [i32; 3],
}

#[inline]
fn ref_base_char(refseq: &[u8], pos: u32) -> char {
    let b = refseq
        .get(pos as usize)
        .copied()
        .unwrap_or(b'N')
        .to_ascii_uppercase();
    if b.is_ascii_alphabetic() {
        b as char
    } else {
        'N'
    }
}

#[inline]
fn flush_ref_block(out: &mut String, chrom: &str, refseq: &[u8], blk: RefBlock) {
    let ref_ch = ref_base_char(refseq, blk.start);
    let _ = writeln!(
        out,
        "{chrom}\t{}\t.\t{ref_ch}\t<*>\t0\t.\tEND={}\tGT:GQ:MIN_DP:PL\t0/0:{}:{}:{},{},{}",
        blk.start + 1,
        blk.end,
        blk.min_raw_gq,
        blk.min_dp,
        blk.pl[0],
        blk.pl[1],
        blk.pl[2],
    );
}

#[inline]
fn flush_contradictory_site(
    out: &mut String,
    chrom: &str,
    refseq: &[u8],
    pos: u32,
    dp: u16,
    rc: RefConfidence,
) {
    let ref_ch = ref_base_char(refseq, pos);
    let _ = writeln!(
        out,
        "{chrom}\t{}\t.\t{ref_ch}\t<*>\t0\t.\tEND={}\tGT:GQ:MIN_DP:PL\t./.:{}:{}:{},{},{}",
        pos + 1,
        pos + 1,
        rc.raw_gq,
        dp,
        rc.pl[0],
        rc.pl[1],
        rc.pl[2],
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
        // Zero-depth span: skip non-ACGT bases and emit `0/0:1:0:0,0,0` blocks over ACGT runs.
        let mut blk_start: Option<u32> = None;
        for pos in run_start..run_end {
            let is_acgt = matches!(
                refseq.get(pos as usize).copied().unwrap_or(b'N').to_ascii_uppercase(),
                b'A' | b'C' | b'G' | b'T'
            );
            if is_acgt {
                if blk_start.is_none() {
                    blk_start = Some(pos);
                }
            } else if let Some(s) = blk_start.take() {
                flush_ref_block(
                    out,
                    chrom,
                    refseq,
                    RefBlock {
                        start: s,
                        end: pos,
                        quantized_gq: 1,
                        min_raw_gq: 1,
                        min_dp: 0,
                        pl: [0, 0, 0],
                    },
                );
                if out.len() >= 4 << 20 {
                    write_chunk(out)?;
                    out.clear();
                }
            }
        }
        if let Some(s) = blk_start {
            flush_ref_block(
                out,
                chrom,
                refseq,
                RefBlock {
                    start: s,
                    end: run_end,
                    quantized_gq: 1,
                    min_raw_gq: 1,
                    min_dp: 0,
                    pl: [0, 0, 0],
                },
            );
            if out.len() >= 4 << 20 {
                write_chunk(out)?;
                out.clear();
            }
        }
        return Ok(());
    };

    let mut open: Option<RefBlock> = None;
    for pos in run_start..run_end {
        let (ref_n, total_n) = slice[(pos - span.start) as usize];
        let ref_b = refseq.get(pos as usize).copied().unwrap_or(b'N');
        let Some(rc) = compute_ref_confidence(ref_b, ref_n, total_n) else {
            // Ambiguous / N reference base: flush open block and skip.
            if let Some(prev) = open.take() {
                flush_ref_block(out, chrom, refseq, prev);
                if out.len() >= 4 << 20 {
                    write_chunk(out)?;
                    out.clear();
                }
            }
            continue;
        };
        if !rc.has_valid_gl {
            // Contradictory GL (hom-ref is not maximal): emit individual 1 bp `./.` record.
            if let Some(prev) = open.take() {
                flush_ref_block(out, chrom, refseq, prev);
            }
            flush_contradictory_site(out, chrom, refseq, pos, total_n, rc);
            if out.len() >= 4 << 20 {
                write_chunk(out)?;
                out.clear();
            }
            continue;
        }
        match &mut open {
            Some(blk) if blk.quantized_gq == rc.quantized_gq => {
                blk.end = pos + 1;
                if total_n < blk.min_dp {
                    blk.min_dp = total_n;
                }
                // Strictly `<` preserves the FIRST site achieving `min_raw_gq` (`variant_caller.py:365`).
                if rc.raw_gq < blk.min_raw_gq {
                    blk.min_raw_gq = rc.raw_gq;
                    blk.pl = rc.pl;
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
                    quantized_gq: rc.quantized_gq,
                    min_raw_gq: rc.raw_gq,
                    min_dp: total_n,
                    pl: rc.pl,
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
    fn ref_confidence_matches_deepvariant_r110_goldens() {
        // Zero depth -> GQ 1, quantized 1, valid GL, PL 0,0,0 (variant_caller.py:236-238)
        let z = compute_ref_confidence(b'A', 0, 0).unwrap();
        assert_eq!(
            z,
            RefConfidence {
                raw_gq: 1,
                quantized_gq: 1,
                has_valid_gl: true,
                pl: [0, 0, 0],
            }
        );

        // Non-ACGT ref base -> skipped (None)
        assert!(compute_ref_confidence(b'N', 30, 30).is_none());

        // DeepVariant 1.10.0 golden gVCF block: 45/45 ref reads -> 0/0:50:45:0,135,1349
        let g45 = compute_ref_confidence(b'A', 45, 45).unwrap();
        assert_eq!(g45.raw_gq, 50);
        assert_eq!(g45.quantized_gq, 46);
        assert!(g45.has_valid_gl);
        assert_eq!(g45.pl, [0, 135, 1349]);

        // 10/10 ref matches at p_error=0.001: floor GQ = 30, truncated PL = [0, 30, 299]
        let g10 = compute_ref_confidence(b'A', 10, 10).unwrap();
        assert_eq!(g10.raw_gq, 30);
        assert_eq!(g10.quantized_gq, 26);
        assert!(g10.has_valid_gl);
        assert_eq!(g10.pl, [0, 30, 299]);

        // 1/1 ref match at p_error=0.001: p_ref=0.999/1.500=0.666 -> 1-p_ref=0.334 ->
        // floor GQ = floor(4.7625) = 4, truncated PL = [0, 3, 29] (not rounded to 30!)
        let g1 = compute_ref_confidence(b'C', 1, 1).unwrap();
        assert_eq!(g1.raw_gq, 4);
        assert_eq!(g1.quantized_gq, 1);
        assert!(g1.has_valid_gl);
        assert_eq!(g1.pl, [0, 3, 29]);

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

        // Contradictory GL: 0/10 ref matches (hom-alt best) and 5/10 (het best) -> has_valid_gl = false
        let c0 = compute_ref_confidence(b'A', 0, 10).unwrap();
        assert!(!c0.has_valid_gl);
        assert_eq!(c0.raw_gq, 0);
        assert_eq!(c0.pl[2], 0);
        let c5 = compute_ref_confidence(b'A', 5, 10).unwrap();
        assert!(!c5.has_valid_gl);
        assert_eq!(c5.raw_gq, 0);
        assert_eq!(c5.pl[1], 0);
    }

    #[test]
    fn gvcf_blocks_match_upstream_quantization_min_gq_pl_contradictory_and_n_skip() {
        // 22 bp contig with an N at pos 10:
        //   0..2: DP=0 (raw_gq=1, q=1) + pos 2: (1,1) (raw_gq=2, q=1) -> merged in q=1 block!
        //         min_dp=0, min_raw_gq=1 (from pos 0) -> PL=[0,0,0]
        //   3..5: pos 3 (16,16 -> raw_gq=48, q=46), pos 4 (16,16 -> raw_gq=48, q=46),
        //         pos 5 (45,45 -> raw_gq=50, q=46) -> merged in q=46 block!
        //         Wait: put (45,45) at pos 3 (dp=45, raw_gq=50), (16,16) at pos 4 (dp=16, raw_gq=48),
        //         and (16,16) at pos 5? Even better: test min_dp != first min_raw_gq!
        //         - pos 3: (20, 21) -> total_n=21, raw_gq=29 (q=26), pl from (20,21)
        //         - pos 4: (10, 10) -> total_n=10 (LOWER dp!), raw_gq=30 (q=26)
        //         Block [3,5): quantized_gq=26, min_raw_gq=29 (from pos 3), min_dp=10 (from pos 4),
        //         PL MUST come from pos 3 (first min_raw_gq), NOT pos 4 (min_dp)!
        //   5..8: covered by deletion variant at pos=5 REF=CGT ([5, 8))
        //   8..10: pos 8 (0,10) and pos 9 (5,10) -> BOTH contradictory GL -> two separate 1 bp `./.` rows!
        //   10..11: 'N' base -> skipped completely!
        //   11..13: (45,45), (45,45) -> golden 0/0:50:45:0,135,1349 END=13
        let refseq = b"ACGTACGTACNGTACGTACGTA";
        let span = GvcfSpanCounts {
            start: 0,
            end: 13,
            counts: vec![
                (0, 0),   // pos 0: q=1, raw=1, dp=0
                (0, 0),   // pos 1: q=1, raw=1, dp=0
                (1, 1),   // pos 2: q=1, raw=2, dp=1 -> merges with pos 0..2
                (18, 19), // pos 3: q=26, raw=27, dp=19 (first min_raw_gq!)
                (10, 10), // pos 4: q=26, raw=30, dp=10 (smaller dp, higher gq!)
                (15, 30), // pos 5: covered by del
                (15, 30), // pos 6: covered by del
                (15, 30), // pos 7: covered by del
                (0, 10),  // pos 8: contradictory GL -> 1 bp ./.
                (5, 10),  // pos 9: contradictory GL -> 1 bp ./.
                (30, 30), // pos 10: 'N' -> skipped!
                (45, 45), // pos 11: golden 0/0:50:45:0,135,1349
                (45, 45), // pos 12: merges with pos 11
            ],
        };
        let variants = vec![
            EmittedVariant {
                start: 5,
                end: 8,
                gvcf_line: "chr1\t6\t.\tCGT\tC,<*>\t40.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:40:30:15,15,0:0.5,0:40,0,42,990,990,990\n".into(),
            },
            EmittedVariant {
                start: 6,
                end: 7,
                gvcf_line: "chr1\t7\t.\tG\tA,<*>\t12.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:12:30:20,10,0:0.3333,0:12,0,30,990,990,990\n".into(),
            },
        ];

        let mut out = String::new();
        write_gvcf_contig(
            "chr1",
            refseq,
            &GvcfCounts::Spans(vec![span]),
            &variants,
            &mut |chunk| {
                out.push_str(chunk);
                Ok(())
            },
        )
        .unwrap();

        let lines: Vec<&str> = out.lines().collect();
        let rc_18_19 = compute_ref_confidence(b'T', 18, 19).unwrap();
        let rc_10_10 = compute_ref_confidence(b'A', 10, 10).unwrap();
        assert_eq!(rc_18_19.quantized_gq, rc_10_10.quantized_gq);
        assert!(rc_18_19.raw_gq < rc_10_10.raw_gq);
        assert_ne!(rc_18_19.pl, rc_10_10.pl);

        let rc_0_10 = compute_ref_confidence(b'A', 0, 10).unwrap();
        let rc_5_10 = compute_ref_confidence(b'C', 5, 10).unwrap();

        assert_eq!(lines.len(), 7, "lines:\n{out}");
        assert_eq!(
            lines[0],
            "chr1\t1\t.\tA\t<*>\t0\t.\tEND=3\tGT:GQ:MIN_DP:PL\t0/0:1:0:0,0,0"
        );
        // PL MUST come from pos 3 (18,19), while MIN_DP is 10 from pos 4!
        assert_eq!(
            lines[1],
            format!(
                "chr1\t4\t.\tT\t<*>\t0\t.\tEND=5\tGT:GQ:MIN_DP:PL\t0/0:{}:10:{},{},{}",
                rc_18_19.raw_gq, rc_18_19.pl[0], rc_18_19.pl[1], rc_18_19.pl[2]
            )
        );
        assert!(lines[2].starts_with("chr1\t6\t.\tCGT\tC,<*>\t"));
        assert!(lines[3].starts_with("chr1\t7\t.\tG\tA,<*>\t"));
        assert_eq!(
            lines[4],
            format!(
                "chr1\t9\t.\tA\t<*>\t0\t.\tEND=9\tGT:GQ:MIN_DP:PL\t./.:0:10:{},{},{}",
                rc_0_10.pl[0], rc_0_10.pl[1], rc_0_10.pl[2]
            )
        );
        assert_eq!(
            lines[5],
            format!(
                "chr1\t10\t.\tC\t<*>\t0\t.\tEND=10\tGT:GQ:MIN_DP:PL\t./.:0:10:{},{},{}",
                rc_5_10.pl[0], rc_5_10.pl[1], rc_5_10.pl[2]
            )
        );
        // pos 10 ('N') skipped; pos 11..13 emits golden block
        assert_eq!(
            lines[6],
            "chr1\t12\t.\tG\t<*>\t0\t.\tEND=13\tGT:GQ:MIN_DP:PL\t0/0:50:45:0,135,1349"
        );
    }

    #[test]
    fn gvcf_two_contig_bgzf_tbi_supports_end_block_query() {
        let dir = std::env::temp_dir().join(format!("bmb_dv_gvcf_tbi2_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let gvcf_gz = dir.join("two_contig.g.vcf.gz");
        let tbi = dir.join("two_contig.g.vcf.gz.tbi");
        let manifest = [
            ContigManifest {
                cid: 0,
                name: "chr1".into(),
                len: 20_000,
                n_reads: 10,
            },
            ContigManifest {
                cid: 1,
                name: "chr2".into(),
                len: 5_000,
                n_reads: 10,
            },
        ];
        let mut hdr = String::new();
        write_gvcf_header(&mut hdr, "FP16 Metal MPSGraph", &manifest, "HG002", false, true);
        assert!(hdr.contains("##DeepVariant_version=1.10.0\n"));
        assert!(hdr.contains("DeepVariant 1.10.0 WES weights"));

        // Long reference block on chr1: [0, 20_000) -> POS=1, END=20000 (crosses 16384-bp TBI bin!)
        let ref1 = vec![b'A'; 20_000];
        let ref2 = vec![b'C'; 5_000];
        let mut body = String::new();
        write_gvcf_contig(
            "chr1",
            &ref1,
            &GvcfCounts::ZeroSpans(vec![(0, 20_000)]),
            &[],
            &mut |c| {
                body.push_str(c);
                Ok(())
            },
        )
        .unwrap();
        write_gvcf_contig(
            "chr2",
            &ref2,
            &GvcfCounts::ZeroSpans(vec![(0, 5_000)]),
            &[],
            &mut |c| {
                body.push_str(c);
                Ok(())
            },
        )
        .unwrap();

        {
            let f = File::create(&gvcf_gz).unwrap();
            let mut w = ParallelBgzfWriter::new(f, 2);
            w.write_all(hdr.as_bytes()).unwrap();
            w.write_all(body.as_bytes()).unwrap();
            w.finish().unwrap();
        }
        write_tbi_htsjdk_vcf(&gvcf_gz, &tbi).unwrap();

        // Parse the written TBI and confirm both contigs are indexed and that the
        // long END=20000 block on chr1 is placed in a covering parent bin (not only bin 4681).
        let tbi_reader = bmb_io::bgzf::BgzfReader::new(File::open(&tbi).unwrap());
        let mut tbi_raw = Vec::new();
        std::io::Read::read_to_end(&mut std::io::BufReader::new(tbi_reader), &mut tbi_raw).unwrap();
        assert_eq!(&tbi_raw[..4], b"TBI\x01");
        let n_ref = i32::from_le_bytes(tbi_raw[4..8].try_into().unwrap());
        assert_eq!(n_ref, 2);
        // Header layout: magic(4) n_ref(4) format(4) col_seq(4) col_beg(4) col_end(4) meta(4) skip(4) l_nm(4)
        let l_nm = u32::from_le_bytes(tbi_raw[32..36].try_into().unwrap()) as usize;
        let names = &tbi_raw[36..36 + l_nm];
        assert_eq!(names, b"chr1\0chr2\0");
        // Verify chr1 bins include parent bin covering [0, 20000) and linear index has >= 2 windows,
        // and verify chr2 also has populated bins and linear index.
        let mut off = 36 + l_nm;
        let parse_contig_idx = |buf: &[u8], off: &mut usize| -> (Vec<u32>, usize) {
            let n_bin = i32::from_le_bytes(buf[*off..*off + 4].try_into().unwrap()) as usize;
            *off += 4;
            let mut bin_ids = Vec::with_capacity(n_bin);
            for _ in 0..n_bin {
                let bin = u32::from_le_bytes(buf[*off..*off + 4].try_into().unwrap());
                bin_ids.push(bin);
                *off += 4;
                let n_chunk = i32::from_le_bytes(buf[*off..*off + 4].try_into().unwrap()) as usize;
                *off += 4 + n_chunk * 16;
            }
            let n_intv = i32::from_le_bytes(buf[*off..*off + 4].try_into().unwrap()) as usize;
            *off += 4 + n_intv * 8;
            (bin_ids, n_intv)
        };
        let (chr1_bins, chr1_intvs) = parse_contig_idx(&tbi_raw, &mut off);
        assert!(
            chr1_bins.contains(&585),
            "END=20000 spanning [0, 20000) must sit in parent reg2bin=585, got {chr1_bins:?}"
        );
        assert!(
            chr1_intvs >= 2,
            "END=20000 block must populate >= 2 16kb linear-index intervals (got {chr1_intvs})"
        );
        let (chr2_bins, chr2_intvs) = parse_contig_idx(&tbi_raw, &mut off);
        assert!(!chr2_bins.is_empty(), "chr2 must have populated TBI bins");
        assert!(chr2_intvs >= 1, "chr2 must have >= 1 linear-index interval");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn gvcf_handles_variant_straddling_target_start_and_zero_spans_skip_n() {
        let refseq = b"ACGTACGNACGT";
        let counts = GvcfCounts::ZeroSpans(vec![(4, 12)]);
        // Deletion starting at pos 2, REF="GTAC" ([2, 6)) straddling target start 4;
        // pos 7 is 'N' so ZeroSpans splits into [6, 7) and [8, 12)!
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
        assert_eq!(lines.len(), 3, "lines:\n{out}");
        assert!(lines[0].starts_with("chr1\t3\t.\tGTAC\tG,<*>\t"));
        assert_eq!(
            lines[1],
            "chr1\t7\t.\tG\t<*>\t0\t.\tEND=7\tGT:GQ:MIN_DP:PL\t0/0:1:0:0,0,0"
        );
        assert_eq!(
            lines[2],
            "chr1\t9\t.\tA\t<*>\t0\t.\tEND=12\tGT:GQ:MIN_DP:PL\t0/0:1:0:0,0,0"
        );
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
