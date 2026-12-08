use std::cmp::Ordering;
use std::collections::HashSet;
use std::fs;
use std::io;
use std::path::{Path, PathBuf};

use nomics_rnaseq_qc::tximport::SampleQuant;

use super::Strandedness;

/// One logical paired-end sample resolved from `--samplesheet` or single-sample CLI flags.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct SampleInput {
    pub(super) name: String,
    pub(super) r1: Vec<PathBuf>,
    pub(super) r2: Vec<PathBuf>,
    pub(super) strandedness: Strandedness,
}

fn bad(row: usize, message: impl std::fmt::Display) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("samplesheet row {row}: {message}"),
    )
}

/// Read and parse an `nf-core/rnaseq` CSV samplesheet from disk.
pub(super) fn load(path: &Path) -> io::Result<Vec<SampleInput>> {
    let text = fs::read_to_string(path)?;
    parse(&text)
}

/// Parse single-line RFC 4180 CSV fields, allowing optional horizontal whitespace
/// outside quotes (and around unquoted values). Multiline fields are rejected.
fn parse_csv_row(line: &str, row: usize) -> io::Result<Vec<String>> {
    let mut fields = Vec::new();
    let mut chars = line.trim_end_matches('\r').chars().peekable();
    loop {
        while chars.peek().is_some_and(|c| matches!(c, ' ' | '\t')) {
            chars.next();
        }
        let mut field = String::new();
        if chars.peek() == Some(&'"') {
            chars.next();
            loop {
                match chars.next() {
                    Some('"') if chars.peek() == Some(&'"') => {
                        chars.next();
                        field.push('"');
                    }
                    Some('"') => break,
                    Some(c) => field.push(c),
                    None => {
                        return Err(bad(
                            row,
                            "unterminated quote / multiline CSV is unsupported",
                        ));
                    }
                }
            }
            while chars.peek().is_some_and(|c| matches!(c, ' ' | '\t')) {
                chars.next();
            }
            if chars.peek().is_some_and(|c| *c != ',') {
                return Err(bad(row, "unexpected characters after closing quote"));
            }
        } else {
            while chars.peek().is_some_and(|c| *c != ',') {
                let c = chars.next().unwrap();
                if c == '"' {
                    return Err(bad(row, "quote inside unquoted field"));
                }
                field.push(c);
            }
            let trimmed_len = field.trim_end_matches([' ', '\t']).len();
            field.truncate(trimmed_len);
        }
        fields.push(field);
        match chars.next() {
            Some(',') => continue,
            None => break,
            Some(_) => unreachable!(),
        }
    }
    Ok(fields)
}

/// Parse an `nf-core/rnaseq` CSV samplesheet (`sample,fastq_1,fastq_2,strandedness`).
///
/// - Preserves first-seen sample order for cohort execution.
/// - Multiple rows sharing a `sample` name concatenate their `(fastq_1, fastq_2)`
///   lanes in row order and must agree on `strandedness`.
/// - Tolerates arbitrary column order, extra metadata columns, optional whitespace
///   and CSV quoting, UTF-8 BOM, CRLF line endings, and empty/whitespace-only lines.
pub(super) fn parse(text: &str) -> io::Result<Vec<SampleInput>> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut lines = text
        .lines()
        .enumerate()
        .filter(|(_, line)| !line.trim().is_empty());

    let (header_idx, header_line) = lines
        .next()
        .ok_or_else(|| bad(1, "empty samplesheet"))?;
    let header_row = header_idx + 1;
    let raw_header = parse_csv_row(header_line, header_row)?;
    let header: Vec<&str> = raw_header.iter().map(|s| s.trim()).collect();

    let mut seen_cols = HashSet::with_capacity(header.len());
    for &col in &header {
        if !col.is_empty() && !seen_cols.insert(col) {
            return Err(bad(header_row, format!("duplicate header column '{col}'")));
        }
    }

    const REQUIRED: [&str; 4] = ["sample", "fastq_1", "fastq_2", "strandedness"];
    let mut missing = Vec::new();
    let mut col_idx = [0usize; 4];
    for (slot, &name) in col_idx.iter_mut().zip(&REQUIRED) {
        match header.iter().position(|&h| h == name) {
            Some(pos) => *slot = pos,
            None => missing.push(name),
        }
    }
    if !missing.is_empty() {
        return Err(bad(
            header_row,
            format!("missing required column(s): {}", missing.join(", ")),
        ));
    }
    let [sample_col, fq1_col, fq2_col, strand_col] = col_idx;

    let mut samples: Vec<SampleInput> = Vec::new();
    for (index, line) in lines {
        let row = index + 1;
        let fields = parse_csv_row(line, row)?;
        if fields.len() != header.len() {
            return Err(bad(
                row,
                format!(
                    "wrong number of columns: expected {}, found {}",
                    header.len(),
                    fields.len()
                ),
            ));
        }

        let sample = fields[sample_col].trim();
        crate::pipeline::check_identifier("sample", sample).map_err(|e| bad(row, e))?;

        let fq1 = &fields[fq1_col];
        let fq2 = &fields[fq2_col];
        if fq1.is_empty() || fq1.chars().any(char::is_control) {
            return Err(bad(row, "empty or control-containing fastq_1 path"));
        }
        if fq2.is_empty() {
            return Err(bad(
                row,
                "empty fastq_2 (single-end rows are not supported by `nomics rnaseq`)",
            ));
        }
        if fq2.chars().any(char::is_control) {
            return Err(bad(row, "control-containing fastq_2 path"));
        }
        if fq1 == fq2 {
            return Err(bad(row, "fastq_1 and fastq_2 must name different FASTQs"));
        }

        let strandedness = Strandedness::parse_csv(&fields[strand_col])
            .map_err(|msg| bad(row, msg))?;

        if let Some(existing) = samples.iter_mut().find(|s| s.name == sample) {
            if existing.strandedness != strandedness {
                return Err(bad(
                    row,
                    format!("sample '{sample}' has conflicting strandedness across rows"),
                ));
            }
            existing.r1.push(PathBuf::from(fq1));
            existing.r2.push(PathBuf::from(fq2));
        } else {
            samples.push(SampleInput {
                name: sample.to_owned(),
                r1: vec![PathBuf::from(fq1)],
                r2: vec![PathBuf::from(fq2)],
                strandedness,
            });
        }
    }

    if samples.is_empty() {
        return Err(bad(header_row, "samplesheet contains no sample rows"));
    }
    Ok(samples)
}

/// Compare two sample names by `nf-core/rnaseq 3.27.0`'s `TXIMETA_TXIMPORT` order:
/// C-locale ASCII byte order of `quants/<sample>/quant.sf`
/// (`Sys.setlocale("LC_COLLATE", "C"); list.files("quants", pattern = "quant.sf", recursive = TRUE, full.names = TRUE)`).
pub(super) fn tximport_sample_cmp(a: &str, b: &str) -> Ordering {
    a.as_bytes()
        .iter()
        .chain(b"/quant.sf")
        .cmp(b.as_bytes().iter().chain(b"/quant.sf"))
}

/// Sort `SampleQuant`s into `nf-core/rnaseq 3.27.0` `TXIMETA_TXIMPORT` column order.
pub(super) fn sort_quants_nfcore_order(quants: &mut [SampleQuant]) {
    quants.sort_by(|a, b| tximport_sample_cmp(&a.sample_name, &b.sample_name));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn single_sample_csv() {
        let csv = concat!(
            "sample,fastq_1,fastq_2,strandedness\n",
            "SAMPLE_A,/data/a_1.fastq.gz,/data/a_2.fastq.gz,auto\n",
        );
        let samples = parse(csv).unwrap();
        assert_eq!(
            samples,
            vec![SampleInput {
                name: "SAMPLE_A".to_owned(),
                r1: vec![PathBuf::from("/data/a_1.fastq.gz")],
                r2: vec![PathBuf::from("/data/a_2.fastq.gz")],
                strandedness: Strandedness::Auto,
            }]
        );
    }

    #[test]
    fn multi_sample_preserves_first_seen_order_and_trailing_blank_lines() {
        let csv = concat!(
            "sample,fastq_1,fastq_2,strandedness\n",
            "SAMPLE_B,/data/b_1.fastq.gz,/data/b_2.fastq.gz,reverse\n",
            "SAMPLE_A,/data/a_1.fastq.gz,/data/a_2.fastq.gz,forward\n",
            "SAMPLE_C,/data/c_1.fastq.gz,/data/c_2.fastq.gz,unstranded\n",
            "\n",
            "   \r\n",
        );
        let samples = parse(csv).unwrap();
        let names: Vec<&str> = samples.iter().map(|s| s.name.as_str()).collect();
        assert_eq!(names, ["SAMPLE_B", "SAMPLE_A", "SAMPLE_C"]);
        assert_eq!(samples[0].strandedness, Strandedness::Reverse);
        assert_eq!(samples[1].strandedness, Strandedness::Forward);
        assert_eq!(samples[2].strandedness, Strandedness::Unstranded);
    }

    #[test]
    fn reordered_and_extra_columns_with_whitespace_and_bom() {
        let csv = concat!(
            "\u{feff} strandedness , group , fastq_2 , sample , fastq_1 \r\n",
            " Reverse , ctrl , /data/a_2.fq.gz , SAMPLE_A , /data/a_1.fq.gz \r\n",
            " auto , treat , /data/b_2.fq.gz , SAMPLE_B , /data/b_1.fq.gz \r\n",
        );
        let samples = parse(csv).unwrap();
        assert_eq!(samples.len(), 2);
        assert_eq!(samples[0].name, "SAMPLE_A");
        assert_eq!(samples[0].r1, vec![PathBuf::from("/data/a_1.fq.gz")]);
        assert_eq!(samples[0].r2, vec![PathBuf::from("/data/a_2.fq.gz")]);
        assert_eq!(samples[0].strandedness, Strandedness::Reverse);
        assert_eq!(samples[1].name, "SAMPLE_B");
        assert_eq!(samples[1].strandedness, Strandedness::Auto);
    }

    #[test]
    fn quoted_fields_with_commas_spaces_and_escaped_quotes() {
        let csv = concat!(
            "\"sample\",\"fastq_1\",\"fastq_2\",\"strandedness\"\n",
            " \"SAMPLE_A\" , \"/data/dir,1/a \"\"1\"\".fastq.gz\" , \"/data/dir 2/a_2.fastq.gz\" , \"forward\" \n",
        );
        let samples = parse(csv).unwrap();
        assert_eq!(samples.len(), 1);
        assert_eq!(samples[0].name, "SAMPLE_A");
        assert_eq!(
            samples[0].r1,
            vec![PathBuf::from("/data/dir,1/a \"1\".fastq.gz")]
        );
        assert_eq!(
            samples[0].r2,
            vec![PathBuf::from("/data/dir 2/a_2.fastq.gz")]
        );
        assert_eq!(samples[0].strandedness, Strandedness::Forward);
    }

    #[test]
    fn duplicate_sample_rows_concatenate_lanes_in_order() {
        let csv = concat!(
            "sample,fastq_1,fastq_2,strandedness\n",
            "S_TWO,/data/two_L1_1.fq.gz,/data/two_L1_2.fq.gz,reverse\n",
            "S_ONE,/data/one_L1_1.fq.gz,/data/one_L1_2.fq.gz,auto\n",
            "S_TWO,/data/two_L2_1.fq.gz,/data/two_L2_2.fq.gz,reverse\n",
            "S_TWO,/data/two_L3_1.fq.gz,/data/two_L3_2.fq.gz,reverse\n",
        );
        let samples = parse(csv).unwrap();
        assert_eq!(samples.len(), 2);
        assert_eq!(samples[0].name, "S_TWO");
        assert_eq!(
            samples[0].r1,
            vec![
                PathBuf::from("/data/two_L1_1.fq.gz"),
                PathBuf::from("/data/two_L2_1.fq.gz"),
                PathBuf::from("/data/two_L3_1.fq.gz"),
            ]
        );
        assert_eq!(
            samples[0].r2,
            vec![
                PathBuf::from("/data/two_L1_2.fq.gz"),
                PathBuf::from("/data/two_L2_2.fq.gz"),
                PathBuf::from("/data/two_L3_2.fq.gz"),
            ]
        );
        assert_eq!(samples[1].name, "S_ONE");
        assert_eq!(samples[1].r1.len(), 1);
    }

    #[test]
    fn missing_required_columns_and_invalid_rows() {
        let err = parse("sample,fastq_1,strandedness\nS1,a.fq.gz,auto\n")
            .unwrap_err()
            .to_string();
        assert!(err.contains("missing required column(s): fastq_2"), "{err}");

        let err = parse("sample,fastq_1,fastq_2\nS1,a.fq.gz,b.fq.gz\n")
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("missing required column(s): strandedness"),
            "{err}"
        );

        let err = parse("").unwrap_err().to_string();
        assert!(err.contains("empty samplesheet"), "{err}");

        let err = parse("sample,fastq_1,fastq_2,strandedness\n\n")
            .unwrap_err()
            .to_string();
        assert!(err.contains("no sample rows"), "{err}");

        let err = parse(concat!(
            "sample,fastq_1,fastq_2,strandedness\n",
            "S1,a1.fq.gz,a2.fq.gz,forward\n",
            "S1,b1.fq.gz,b2.fq.gz,reverse\n",
        ))
        .unwrap_err()
        .to_string();
        assert!(
            err.contains("row 3:") && err.contains("conflicting strandedness"),
            "{err}"
        );

        for (csv, row, needle) in [
            (
                "sample,fastq_1,fastq_2,strandedness\nS1,a1.fq.gz,,auto\n",
                2,
                "single-end",
            ),
            (
                "sample,fastq_1,fastq_2,strandedness\nS1,a1.fq.gz,a1.fq.gz,auto\n",
                2,
                "different FASTQs",
            ),
            (
                "sample,fastq_1,fastq_2,strandedness\n../bad,a1.fq.gz,a2.fq.gz,auto\n",
                2,
                "sample",
            ),
            (
                "sample,fastq_1,fastq_2,strandedness\nS1,a1.fq.gz,a2.fq.gz,bogus\n",
                2,
                "invalid strandedness",
            ),
            (
                "sample,fastq_1,fastq_2,strandedness\nS1,a1.fq.gz,a2.fq.gz\n",
                2,
                "wrong number of columns",
            ),
            (
                "sample,fastq_1,fastq_2,strandedness\n\"S1,a1.fq.gz,a2.fq.gz,auto\n",
                2,
                "unterminated quote",
            ),
            (
                "sample,fastq_1,fastq_2,strandedness\n\"S1\"x,a1.fq.gz,a2.fq.gz,auto\n",
                2,
                "after closing quote",
            ),
            (
                "sample,fastq_1,fastq_2,strandedness\nS\"1,a1.fq.gz,a2.fq.gz,auto\n",
                2,
                "quote inside unquoted field",
            ),
        ] {
            let e = parse(csv).unwrap_err().to_string();
            assert!(
                e.contains(&format!("row {row}:")) && e.contains(needle),
                "unexpected error: {e}"
            );
        }
    }

    #[test]
    fn tximport_order_matches_nfcore_path_c_locale() {
        let mut names = ["S1", "S10", "S1-a", "ERR188217", "ERR188140"];
        names.sort_by(|a, b| tximport_sample_cmp(a, b));
        // Under C-locale byte order on `quants/<sample>/quant.sf`:
        // '-' (0x2d) < '/' (0x2f) < '0' (0x30), so S1-a < S1 < S10.
        assert_eq!(names, ["ERR188140", "ERR188217", "S1-a", "S1", "S10"]);
    }
}
