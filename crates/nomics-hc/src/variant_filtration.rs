//! GATK 4.6.2.0 `VariantFiltration` (`org.broadinstitute.hellbender.tools.walkers.filters.VariantFiltration`),
//! targeting `nf-core/rnavar 1.3.0`'s filter set:
//! `--cluster-size 3 --cluster-window-size 35 --filter-name FS --filter-expression "FS > 30.0" --filter-name QD --filter-expression "QD < 2.0"`.
//!
//! Exact GATK 4.6.2.0 / htsjdk 4.2.0 semantics:
//! - `areClusteredSNPs` (`VariantFiltration.java:474-510`): applies only when
//!   `cluster_window >= 1` and `current.isSNP()` (single-base REF, non-empty ALT,
//!   every ALT a single standard base distinct from REF and not `*`/symbolic).
//!   Collects all SNPs on the same contig within `[pos - window, pos + window]`
//!   sorted by start position, then scans `first_index` while
//!   `snps[first_index] <= current.pos && first_index + (cluster_size - 1) < snps.len()`,
//!   returning `true` if `snps[first_index + cluster_size - 1] - snps[first_index] < cluster_window`.
//!   (Matches GATK's exact vicinity behavior, including SNPs within `window` to the
//!   right of an existing cluster.)
//! - Numeric INFO/QUAL expressions (`<`, `<=`, `>`, `>=`, `==`, `!=`): missing values
//!   evaluate as non-matching (`missingValuesEvaluateAsFailing = false`). Comparisons
//!   operate on the VCF-formatted numeric values (matching `VariantFiltration` reading
//!   the VCF produced by `HaplotypeCaller`).
//! - FILTER column: `PASS` when no filters match; otherwise matching filter IDs in
//!   htsjdk `VCFEncoder` sorted (lexicographical) order, `;`-delimited.
//! - Header: appends `##FILTER` lines for `SnpCluster` and each configured filter,
//!   `##GATKCommandLine=<ID=VariantFiltration,...>`, and `##source=VariantFiltration`.

use std::collections::BTreeSet;
use std::io;

use crate::vcf::{Header, InfoValue, Record, format_qual, format_vcf_double};

/// Comparison operator supported in a simple GATK JEXL filter expression.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CmpOp {
    Lt,
    Le,
    Gt,
    Ge,
    Eq,
    Ne,
}

impl CmpOp {
    fn eval(self, lhs: f64, rhs: f64) -> bool {
        match self {
            CmpOp::Lt => lhs < rhs,
            CmpOp::Le => lhs <= rhs,
            CmpOp::Gt => lhs > rhs,
            CmpOp::Ge => lhs >= rhs,
            CmpOp::Eq => lhs == rhs,
            CmpOp::Ne => lhs != rhs,
        }
    }
}

/// One `--filter-name <name> --filter-expression "<expr>"` pair.
#[derive(Debug, Clone, PartialEq)]
pub struct FilterRule {
    pub name: String,
    pub expression: String,
    pub key: String,
    pub op: CmpOp,
    pub threshold: f64,
}

impl FilterRule {
    /// Parse a single comparison expression like `"FS > 30.0"` or `"QD < 2.0"`.
    pub fn parse(name: impl Into<String>, expression: impl Into<String>) -> io::Result<Self> {
        let name = name.into();
        let expression = expression.into();
        let (key, op, rhs_str) = parse_simple_expr(&expression).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("unsupported filter expression: {expression:?}"),
            )
        })?;
        let key = key.to_owned();
        let threshold = rhs_str.parse::<f64>().map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("non-numeric threshold in filter expression: {expression:?}"),
            )
        })?;
        Ok(Self {
            name,
            expression,
            key,
            op,
            threshold,
        })
    }
}

fn parse_simple_expr(expr: &str) -> Option<(&str, CmpOp, &str)> {
    let trimmed = expr.trim();
    for (tok, op) in [
        ("<=", CmpOp::Le),
        (">=", CmpOp::Ge),
        ("==", CmpOp::Eq),
        ("!=", CmpOp::Ne),
        ("<", CmpOp::Lt),
        (">", CmpOp::Gt),
    ] {
        if let Some((lhs, rhs)) = trimmed.split_once(tok) {
            let lhs = lhs.trim();
            let rhs = rhs.trim();
            if !lhs.is_empty() && !rhs.is_empty() {
                return Some((lhs, op, rhs));
            }
        }
    }
    None
}

/// GATK `VariantFiltration` options.
#[derive(Debug, Clone)]
pub struct Options {
    /// `--cluster-size` (default 3 in `nf-core/rnavar`).
    pub cluster_size: usize,
    /// `--cluster-window-size` (default 35 in `nf-core/rnavar`; `< 1` disables).
    pub cluster_window: i64,
    /// `--filter-name` / `--filter-expression` rules.
    pub filters: Vec<FilterRule>,
    /// Text placed in `##GATKCommandLine=<ID=VariantFiltration,CommandLine="...">`.
    pub command_line: String,
}

impl Options {
    /// `nf-core/rnavar 1.3.0` defaults:
    /// `--cluster-size 3 --cluster-window-size 35 --filter-name FS --filter-expression "FS > 30.0" --filter-name QD --filter-expression "QD < 2.0"`.
    pub fn rnavar_default() -> Self {
        Self::rnavar(3, 35, Some(30.0), Some(2.0))
    }

    /// Parameterized `nf-core/rnavar` defaults.
    pub fn rnavar(
        cluster_size: usize,
        cluster_window: i64,
        fs_filter: Option<f64>,
        qd_filter: Option<f64>,
    ) -> Self {
        let mut filters = Vec::new();
        if let Some(fs) = fs_filter {
            let expr = format!("FS > {}", format_gatk_float(fs));
            filters.push(FilterRule::parse("FS", expr).expect("valid FS filter"));
        }
        if let Some(qd) = qd_filter {
            let expr = format!("QD < {}", format_gatk_float(qd));
            filters.push(FilterRule::parse("QD", expr).expect("valid QD filter"));
        }
        Self {
            cluster_size,
            cluster_window,
            filters,
            command_line: "nomics rnavar VariantFiltration".to_owned(),
        }
    }
}

fn format_gatk_float(v: f64) -> String {
    if v.fract() == 0.0 {
        format!("{v:.1}")
    } else {
        format!("{v}")
    }
}

/// Summary counts from filtering a record slice.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Summary {
    pub total: usize,
    pub pass: usize,
    pub filtered: usize,
    pub snp_cluster: usize,
}

/// htsjdk `VariantContext.isSNP()` semantics (`VariantContext.computeType()`):
/// single-base REF, at least one non-spanning-deletion ALT, and every non-`*`
/// ALT is a single standard base distinct from REF (not `.` or symbolic).
/// Spanning deletion (`*`, `Allele.SPAN_DEL`) is ignored when classifying SNP type,
/// so e.g. `T -> *,C` is classified as a SNP (verified against GATK 4.6.2.0).
pub fn is_snp(ref_allele: &str, alts: &[String]) -> bool {
    if ref_allele.len() != 1 || alts.is_empty() {
        return false;
    }
    let mut saw_non_span = false;
    for alt in alts {
        if alt == "*" {
            continue;
        }
        saw_non_span = true;
        if alt.len() != 1
            || alt == "."
            || alt.starts_with('<')
            || alt.eq_ignore_ascii_case(ref_allele)
        {
            return false;
        }
    }
    saw_non_span
}

/// Exact reproduction of `VariantFiltration.areClusteredSNPs` (`VariantFiltration.java:474-510`).
/// `contig_snps` must contain the sorted 1-based start positions of all SNPs on `current`'s contig.
pub fn are_clustered_snps(
    contig_snps: &[i64],
    current_pos: i64,
    cluster_size: usize,
    cluster_window: i64,
) -> bool {
    if cluster_window < 1 || cluster_size == 0 {
        return false;
    }
    let lo_bound = current_pos.saturating_sub(cluster_window);
    let hi_bound = current_pos.saturating_add(cluster_window);
    let start = contig_snps.partition_point(|&p| p < lo_bound);
    let end = contig_snps.partition_point(|&p| p <= hi_bound);
    let vicinity = &contig_snps[start..end];
    if vicinity.len() < cluster_size {
        return false;
    }
    let n = cluster_size - 1;
    let mut first_index = 0usize;
    while first_index + n < vicinity.len() && vicinity[first_index] <= current_pos {
        if vicinity[first_index + n] - vicinity[first_index] < cluster_window {
            return true;
        }
        first_index += 1;
    }
    false
}

/// Extract a single numeric value for `key` from `rec` as GATK's VCFCodec parses it
/// after `HaplotypeCaller` writes it.
fn record_numeric_value(rec: &Record, key: &str) -> Option<f64> {
    if key == "QUAL" {
        return format_qual(rec.qual).parse::<f64>().ok();
    }
    let (_, val) = rec.info.iter().find(|(k, _)| k == key)?;
    match val {
        InfoValue::Flag => None,
        InfoValue::Str(s) => s.parse::<f64>().ok(),
        InfoValue::Ints(xs) => (xs.len() == 1).then_some(xs[0] as f64),
        InfoValue::Doubles(xs) => {
            if xs.len() == 1 {
                format_vcf_double(xs[0]).parse::<f64>().ok()
            } else {
                None
            }
        }
    }
}

/// Compute the FILTER column string for every record in `records` (assumed coordinate-sorted
/// by `(contig, pos)`, as emitted by `HaplotypeCaller`).
pub fn filter_records(records: &[Record], opts: &Options) -> (Vec<String>, Summary) {
    let n_contigs = records
        .iter()
        .map(|r| r.contig + 1)
        .max()
        .unwrap_or(0);
    let mut snps_by_contig: Vec<Vec<i64>> = vec![Vec::new(); n_contigs];
    if opts.cluster_window >= 1 && opts.cluster_size >= 1 {
        for rec in records {
            if is_snp(&rec.ref_allele, &rec.alts) {
                snps_by_contig[rec.contig].push(rec.pos);
            }
        }
        for pos in &mut snps_by_contig {
            pos.sort_unstable();
        }
    }

    let mut out = Vec::with_capacity(records.len());
    let mut summary = Summary {
        total: records.len(),
        ..Summary::default()
    };
    let mut active: BTreeSet<&str> = BTreeSet::new();

    for rec in records {
        active.clear();
        if opts.cluster_window >= 1
            && opts.cluster_size >= 1
            && is_snp(&rec.ref_allele, &rec.alts)
            && are_clustered_snps(
                &snps_by_contig[rec.contig],
                rec.pos,
                opts.cluster_size,
                opts.cluster_window,
            )
        {
            active.insert("SnpCluster");
            summary.snp_cluster += 1;
        }
        for rule in &opts.filters {
            if let Some(v) = record_numeric_value(rec, &rule.key)
                && rule.op.eval(v, rule.threshold)
            {
                active.insert(rule.name.as_str());
            }
        }
        if active.is_empty() {
            summary.pass += 1;
            out.push("PASS".to_owned());
        } else {
            summary.filtered += 1;
            let joined = active.iter().copied().collect::<Vec<_>>().join(";");
            out.push(joined);
        }
    }
    (out, summary)
}

/// Build the filtered VCF header matching GATK 4.6.2.0 `VariantFiltration`.
pub fn filtered_header(base: &Header, opts: &Options) -> Header {
    let mut h = base.clone();
    let mut push_unique = |line: String| {
        if !h.meta.contains(&line) {
            h.meta.push(line);
        }
    };
    if opts.cluster_window >= 1 && opts.cluster_size >= 1 {
        push_unique(r#"FILTER=<ID=SnpCluster,Description="SNPs found in clusters">"#.to_owned());
    }
    for rule in &opts.filters {
        push_unique(format!(
            r#"FILTER=<ID={},Description="{}">"#,
            rule.name, rule.expression
        ));
    }
    push_unique(format!(
        r#"GATKCommandLine=<ID=VariantFiltration,CommandLine="{}",Version="4.6.2.0",Date="">"#,
        opts.command_line
    ));
    push_unique("source=VariantFiltration".to_owned());
    h
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vcf::Genotype;

    fn mk_rec(contig: usize, pos: i64, r: &str, alts: &[&str], info: Vec<(&str, &str)>) -> Record {
        Record {
            contig,
            pos,
            id: None,
            ref_allele: r.to_owned(),
            alts: alts.iter().map(|s| (*s).to_owned()).collect(),
            qual: 100.0,
            info: info
                .into_iter()
                .map(|(k, v)| (k.to_owned(), InfoValue::Str(v.to_owned())))
                .collect(),
            genotype: Genotype {
                alleles: vec![0, 1],
                ad: vec![10, 10],
                dp: 20,
                gq: 99,
                pl: vec![100, 0, 100],
                gvcf: None,
            },
        }
    }

    #[test]
    fn snp_cluster_matches_gatk_vicinity_semantics() {
        // Cluster of 3 SNPs at 100, 110, 120 (span 20 < 35).
        // 134 has vicinity [99, 169] containing [100, 110, 120, 134]; firstIndex=0 (100 <= 134),
        // 120 - 100 = 20 < 35 -> GATK tags 134 as SnpCluster even though 134-110=24<35 too.
        // For [100, 110, 120, 134, 156, 200], 156 has vicinity [121, 191] -> [134, 156] -> not clustered.
        // Also test the exact GATK right-vicinity quirk: [100, 101, 102, 134] -> 134 has vicinity [99, 169],
        // firstIndex=0 (100 <= 134), 102 - 100 = 2 < 35 -> GATK tags 134 even though 134 itself is >32bp from 102.
        let snps = [100, 110, 120, 134, 156, 200];
        assert!(are_clustered_snps(&snps, 100, 3, 35));
        assert!(are_clustered_snps(&snps, 110, 3, 35));
        assert!(are_clustered_snps(&snps, 120, 3, 35));
        assert!(are_clustered_snps(&snps, 134, 3, 35));
        assert!(!are_clustered_snps(&snps, 156, 3, 35));
        assert!(!are_clustered_snps(&snps, 200, 3, 35));
        assert!(are_clustered_snps(&[100, 101, 102, 134], 134, 3, 35));
        assert!(!are_clustered_snps(&[100, 101, 102, 136], 136, 3, 35));

        // Strict `< cluster_window`: 135 - 100 == 35 is NOT clustered.
        let boundary = [100, 115, 135];
        assert!(!are_clustered_snps(&boundary, 100, 3, 35));
        assert!(!are_clustered_snps(&boundary, 115, 3, 35));
        assert!(!are_clustered_snps(&boundary, 135, 3, 35));
    }

    #[test]
    fn indels_and_spanning_deletions_classification() {
        assert!(is_snp("A", &["G".into()]));
        assert!(is_snp("A", &["G".into(), "T".into()]));
        // htsjdk ignores `*` (`Allele.SPAN_DEL`) when classifying SNP vs MIXED.
        assert!(is_snp("A", &["*".into(), "G".into()]));
        assert!(!is_snp("A", &["*".into()]));
        assert!(!is_snp("AT", &["A".into()]));
        assert!(!is_snp("A", &["AT".into()]));
        assert!(!is_snp("A", &["<NON_REF>".into()]));
    }

    #[test]
    fn filters_sort_alphabetically_and_missing_values_pass() {
        let opts = Options::rnavar_default();
        let recs = vec![
            // Clustered + FS + QD -> FS;QD;SnpCluster
            mk_rec(0, 100, "A", &["G"], vec![("FS", "35.000"), ("QD", "1.50")]),
            // Clustered + QD -> QD;SnpCluster (matches GATK golden order)
            mk_rec(0, 110, "C", &["T"], vec![("FS", "30.000"), ("QD", "1.99")]),
            // Clustered only (FS == 30.0 and QD == 2.0 do NOT trigger strict > / <)
            mk_rec(0, 120, "G", &["A"], vec![("FS", "30.000"), ("QD", "2.00")]),
            // Indel at 115 inside cluster -> NOT SnpCluster; missing FS/QD -> PASS
            mk_rec(0, 115, "GA", &["G"], vec![]),
            // Standalone SNP passing
            mk_rec(0, 500, "T", &["C"], vec![("FS", "0.000"), ("QD", "25.00")]),
        ];
        let (filters, summary) = filter_records(&recs, &opts);
        assert_eq!(
            filters,
            vec!["FS;QD;SnpCluster", "QD;SnpCluster", "SnpCluster", "PASS", "PASS"]
        );
        assert_eq!(summary.total, 5);
        assert_eq!(summary.pass, 2);
        assert_eq!(summary.filtered, 3);
        assert_eq!(summary.snp_cluster, 3);
    }

    #[test]
    fn filtered_header_adds_exact_gatk_lines() {
        let base = Header {
            meta: vec![
                r#"FILTER=<ID=LowQual,Description="Low quality">"#.into(),
                "source=HaplotypeCaller".into(),
            ],
            contigs: vec![("chr20".into(), 64444167)],
            sample: "tier0".into(),
        };
        let hdr = filtered_header(&base, &Options::rnavar_default());
        let text = hdr.text();
        assert!(text.contains("##FILTER=<ID=FS,Description=\"FS > 30.0\">\n"));
        assert!(text.contains("##FILTER=<ID=LowQual,Description=\"Low quality\">\n"));
        assert!(text.contains("##FILTER=<ID=QD,Description=\"QD < 2.0\">\n"));
        assert!(text.contains("##FILTER=<ID=SnpCluster,Description=\"SNPs found in clusters\">\n"));
        assert!(text.contains("##source=VariantFiltration\n"));
    }
}
