//! Byte-exact Trim Galore 2.3.0 text (`*_trimming_report.txt`) and JSON
//! (`*_trimming_report.json`) report writers.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use super::trim::{PairValidationStats, TrimStats};

/// Configuration metadata written into text and JSON reports.
#[derive(Debug, Clone)]
pub struct ReportConfig {
    pub version: String,
    pub quality_cutoff: u8,
    pub adapters: Vec<(String, String)>,
    pub adapters_r2: Vec<(String, String)>,
    pub times: usize,
    pub error_rate: f64,
    pub stringency: usize,
    pub length_cutoff: usize,
    pub max_length: Option<usize>,
    pub paired: bool,
    pub gzip: bool,
    pub trim_n: bool,
    pub nextseq: bool,
    pub rrbs: bool,
    pub non_directional: bool,
    pub phred_encoding: u8,
    pub poly_a: bool,
    pub poly_g: bool,
    pub command_line: String,
    /// Basename for this side's text report (`Input filename:` and Cutadapt command line).
    pub input_filename: String,
    /// Both basenames `[r1, r2]` for paired-end JSON reports.
    pub input_filenames: Vec<String>,
}

/// Additional parameters emitted in the JSON report's `parameters` object.
#[derive(Debug, Clone, Default)]
pub struct JsonReportParams {
    pub clip_r1: Option<usize>,
    pub clip_r2: Option<usize>,
    pub three_prime_clip_r1: Option<usize>,
    pub three_prime_clip_r2: Option<usize>,
    pub max_n: Option<f64>,
    pub discard_untrimmed: bool,
    pub consider_already_trimmed: Option<usize>,
}

/// Write the `SUMMARISING RUN PARAMETERS` header.
pub fn write_report_header<W: Write>(w: &mut W, config: &ReportConfig) -> io::Result<()> {
    writeln!(w, "SUMMARISING RUN PARAMETERS")?;
    writeln!(w, "=========================")?;
    writeln!(w, "Input filename: {}", config.input_filename)?;
    writeln!(
        w,
        "Trimming mode: {}",
        if config.paired {
            "paired-end"
        } else {
            "single-end"
        }
    )?;
    writeln!(w, "Trim Galore version: {}", config.version)?;
    if config.nextseq {
        writeln!(
            w,
            "2-colour high quality G-trimming enabled, with quality cutoff: --nextseq-trim={}",
            config.quality_cutoff
        )?;
    } else {
        writeln!(w, "Quality Phred score cutoff: {}", config.quality_cutoff)?;
    }
    writeln!(
        w,
        "Quality encoding type selected: ASCII+{}",
        config.phred_encoding
    )?;
    if config.adapters.len() == 1 {
        writeln!(
            w,
            "Adapter sequence: '{}' (user-specified or auto-detected)",
            config.adapters[0].1
        )?;
    } else {
        write!(w, "Adapter sequence(s):")?;
        for (name, seq) in &config.adapters {
            write!(w, " '{}' [{}]", seq, name)?;
        }
        writeln!(w, " (user-specified)")?;
    }
    if !config.adapters_r2.is_empty() {
        if config.adapters_r2.len() == 1 {
            writeln!(
                w,
                "Optional adapter 2 sequence (Read 2): '{}'",
                config.adapters_r2[0].1
            )?;
        } else {
            write!(w, "Adapter 2 sequence(s) (Read 2):")?;
            for (name, seq) in &config.adapters_r2 {
                write!(w, " '{}' [{}]", seq, name)?;
            }
            writeln!(w)?;
        }
    }
    if config.times > 1 {
        writeln!(w, "Trimming rounds per read (-n): {}", config.times)?;
    }
    writeln!(w, "Maximum trimming error rate: {}", config.error_rate)?;
    writeln!(
        w,
        "Minimum required adapter overlap (stringency): {} bp",
        config.stringency
    )?;
    if config.paired {
        writeln!(
            w,
            "Minimum required sequence length for both reads before a sequence pair gets removed: {} bp",
            config.length_cutoff
        )?;
    } else {
        writeln!(
            w,
            "Minimum required sequence length single-end: {} bp",
            config.length_cutoff
        )?;
    }
    if config.trim_n {
        writeln!(w, "Removing Ns from the end of reads")?;
    }
    if config.rrbs {
        writeln!(
            w,
            "File was specified to be an MspI-digested RRBS sample. Read 1 sequences with adapter contamination will be trimmed a further 2 bp from their 3' end, and Read 2 sequences will be trimmed by 2 bp from their 5' end to remove potential methylation-biased bases from the end-repair reaction"
        )?;
    }
    if config.non_directional {
        writeln!(
            w,
            "File was specified to be a non-directional MspI-digested RRBS sample. Sequences starting with either 'CAA' or 'CGA' will have the first 2 bp trimmed off to remove potential methylation-biased bases from the end-repair reaction"
        )?;
    }
    if config.poly_a {
        writeln!(
            w,
            "Poly-A trimming enabled: removing poly-A tails from 3' end of R1/SE reads, and poly-T heads from 5' end of R2 reads"
        )?;
    }
    if config.poly_g {
        writeln!(
            w,
            "Poly-G trimming enabled: removing poly-G tails from 3' end of both R1 and R2 (2-colour sequencer artifact)"
        )?;
    }
    if config.gzip {
        writeln!(w, "Output file will be GZIP compressed")?;
    }
    writeln!(w)?;
    Ok(())
}

/// Write the Cutadapt-compatible summary and per-adapter overview section.
pub fn write_cutadapt_compatible_section<W: Write>(
    w: &mut W,
    config: &ReportConfig,
    stats: &TrimStats,
    read_number: u8,
) -> io::Result<()> {
    let adapters = if read_number == 2 && !config.adapters_r2.is_empty() {
        &config.adapters_r2
    } else {
        &config.adapters
    };

    writeln!(w)?;
    writeln!(
        w,
        "Trim Galore {} — adapter trimming built in",
        config.version
    )?;
    writeln!(
        w,
        "This is cutadapt 4.0 (compatible; for MultiQC backwards compatibility)"
    )?;
    let first_adapter_seq = adapters.first().map(|(_, s)| s.as_str()).unwrap_or("");
    writeln!(
        w,
        "Command line parameters: -j 1 -e {} -q {} -O {} -a {} {}",
        config.error_rate,
        config.quality_cutoff,
        config.stringency,
        first_adapter_seq,
        config.input_filename
    )?;
    writeln!(w, "Processing reads on 1 core in single-end mode ...")?;
    writeln!(w)?;

    writeln!(w, "=== Summary ===")?;
    writeln!(w)?;
    writeln!(
        w,
        "Total reads processed:           {:>10}",
        format_number(stats.total_reads)
    )?;
    writeln!(
        w,
        "Reads with adapters:             {:>10} ({:.1}%)",
        format_number(stats.total_reads_with_adapter),
        percentage(stats.total_reads_with_adapter, stats.total_reads)
    )?;
    if stats.discarded_untrimmed > 0 {
        writeln!(
            w,
            "Reads discarded as untrimmed:    {:>10} ({:.1}%)",
            format_number(stats.discarded_untrimmed),
            percentage(stats.discarded_untrimmed, stats.total_reads)
        )?;
    }
    let cutadapt_reads_written = stats.total_reads - stats.discarded_untrimmed;
    writeln!(
        w,
        "Reads written (passing filters): {:>10} ({:.1}%)",
        format_number(cutadapt_reads_written),
        percentage(cutadapt_reads_written, stats.total_reads)
    )?;
    writeln!(w)?;

    writeln!(
        w,
        "Total basepairs processed:   {:>12} bp",
        format_number(stats.total_bp_processed)
    )?;
    writeln!(
        w,
        "Quality-trimmed:             {:>12} bp ({:.1}%)",
        format_number(stats.bases_quality_trimmed),
        percentage(stats.bases_quality_trimmed, stats.total_bp_processed)
    )?;
    writeln!(
        w,
        "Total written (filtered):    {:>12} bp ({:.1}%)",
        format_number(stats.total_bp_after_trim),
        percentage(stats.total_bp_after_trim, stats.total_bp_processed)
    )?;
    writeln!(w)?;

    for (idx, (_name, seq)) in adapters.iter().enumerate() {
        let times_trimmed = stats.reads_with_adapter.get(idx).copied().unwrap_or(0);
        let length_counts = stats.adapter_length_counts.get(idx);

        writeln!(w, "=== Adapter {} ===", idx + 1)?;
        writeln!(w)?;
        writeln!(
            w,
            "Sequence: {}; Type: regular 3'; Length: {}; Trimmed: {} times.",
            seq,
            seq.len(),
            times_trimmed
        )?;
        writeln!(w)?;

        write_allowed_errors(w, seq.len(), config.error_rate)?;
        writeln!(w)?;

        writeln!(w, "Overview of removed sequences")?;
        writeln!(w, "length\tcount\texpect\tmax.err\terror counts")?;

        if let Some(counts) = length_counts {
            for (length, &count) in counts.iter().enumerate() {
                if length == 0 || count == 0 {
                    continue;
                }
                let expect = stats.total_reads as f64 / 4f64.powi(length as i32);
                let max_err = (length as f64 * config.error_rate).floor() as usize;
                writeln!(
                    w,
                    "{}\t{}\t{:.1}\t{}\t{}",
                    length, count, expect, max_err, count
                )?;
            }
        }
        writeln!(w)?;
        writeln!(w)?;
    }

    Ok(())
}

/// Write the `RUN STATISTICS FOR INPUT FILE` footer.
pub fn write_run_footer<W: Write>(
    w: &mut W,
    config: &ReportConfig,
    stats: &TrimStats,
) -> io::Result<()> {
    writeln!(
        w,
        "RUN STATISTICS FOR INPUT FILE: {}",
        config.input_filename
    )?;
    writeln!(w, "=============================================")?;
    writeln!(w, "{} sequences processed in total", stats.total_reads)?;
    writeln!(
        w,
        "Sequences removed because they became shorter than the length cutoff of {} bp:\t{} ({:.1}%)",
        config.length_cutoff,
        stats.too_short,
        percentage(stats.too_short, stats.total_reads)
    )?;
    writeln!(
        w,
        "Sequences removed because they were longer than the upper length cutoff:\t{} ({:.1}%)",
        stats.too_long,
        percentage(stats.too_long, stats.total_reads)
    )?;
    writeln!(
        w,
        "Sequences removed because of too many N bases:\t{} ({:.1}%)",
        stats.too_many_n,
        percentage(stats.too_many_n, stats.total_reads)
    )?;

    if stats.rrbs_trimmed_3prime > 0 {
        writeln!(
            w,
            "RRBS reads trimmed by additional 2 bp when adapter contamination was detected:\t{} ({:.1}%)",
            stats.rrbs_trimmed_3prime,
            percentage(stats.rrbs_trimmed_3prime, stats.total_reads)
        )?;
    }
    if stats.rrbs_trimmed_5prime > 0 {
        writeln!(
            w,
            "RRBS reads trimmed by 2 bp at the start when read started with CAA or CGA in total:\t{} ({:.1}%)",
            stats.rrbs_trimmed_5prime,
            percentage(stats.rrbs_trimmed_5prime, stats.total_reads)
        )?;
    }
    if stats.poly_a_trimmed > 0 {
        writeln!(
            w,
            "Reads with poly-A/T trimmed:\t{} ({:.1}%); {} bp removed",
            stats.poly_a_trimmed,
            percentage(stats.poly_a_trimmed, stats.total_reads),
            format_number(stats.poly_a_bases_trimmed)
        )?;
    }
    if stats.poly_g_trimmed > 0 {
        writeln!(
            w,
            "Reads with poly-G/C trimmed:\t{} ({:.1}%); {} bp removed",
            stats.poly_g_trimmed,
            percentage(stats.poly_g_trimmed, stats.total_reads),
            format_number(stats.poly_g_bases_trimmed)
        )?;
    }

    writeln!(w)?;
    Ok(())
}

/// Write the `=== Paired-end validation ===` section (emitted in R2 text report only).
pub fn write_pair_validation_stats<W: Write>(
    w: &mut W,
    stats: &PairValidationStats,
) -> io::Result<()> {
    writeln!(w, "=== Paired-end validation ===")?;
    writeln!(w)?;
    writeln!(
        w,
        "Number of sequence pairs analysed:  {:>10}",
        format_number(stats.pairs_analyzed)
    )?;
    writeln!(w)?;
    writeln!(
        w,
        "Number of sequence pairs removed because at least one read was shorter than the length cutoff ({:.2}%):",
        percentage(stats.pairs_removed, stats.pairs_analyzed)
    )?;
    writeln!(
        w,
        "                             {:>10}",
        format_number(stats.pairs_removed)
    )?;
    writeln!(
        w,
        "Number of pairs removed for N content ({:.2}%):",
        percentage(stats.pairs_removed_n, stats.pairs_analyzed)
    )?;
    writeln!(
        w,
        "                             {:>10}",
        format_number(stats.pairs_removed_n)
    )?;

    if stats.r1_unpaired > 0 || stats.r2_unpaired > 0 {
        writeln!(w)?;
        writeln!(
            w,
            "Unpaired read 1 kept:        {:>10}",
            format_number(stats.r1_unpaired)
        )?;
        writeln!(
            w,
            "Unpaired read 2 kept:        {:>10}",
            format_number(stats.r2_unpaired)
        )?;
    }

    writeln!(w)?;
    Ok(())
}

/// Write a complete Trim Galore 2.3.0 text report for one mate (`read_number` = 1 or 2).
pub fn write_text_report<W: Write>(
    w: &mut W,
    config: &ReportConfig,
    stats: &TrimStats,
    pair_stats: Option<&PairValidationStats>,
    read_number: u8,
) -> io::Result<()> {
    write_report_header(w, config)?;
    write_cutadapt_compatible_section(w, config, stats, read_number)?;
    write_run_footer(w, config, stats)?;
    if read_number == 2
        && let Some(ps) = pair_stats
    {
        write_pair_validation_stats(w, ps)?;
    }
    Ok(())
}

/// Write a byte-exact Trim Galore 2.3.0 JSON trimming report (`schema_version: 1`).
pub fn write_json_report<W: Write>(
    w: &mut W,
    config: &ReportConfig,
    stats: &TrimStats,
    pair_stats: Option<&PairValidationStats>,
    read_number: u8,
    extra: &JsonReportParams,
) -> io::Result<()> {
    let i1 = "  ";
    let i2 = "    ";
    let i3 = "      ";

    writeln!(w, "{{")?;

    json_str(w, i1, "tool", "Trim Galore", true)?;
    writeln!(w, "{}\"schema_version\": 1,", i1)?;
    json_str(w, i1, "trim_galore_version", &config.version, true)?;
    write!(w, "{}\"input_filenames\": [", i1)?;
    for (i, fname) in config.input_filenames.iter().enumerate() {
        write!(w, "\"{}\"", json_escape_string(fname))?;
        if i + 1 < config.input_filenames.len() {
            write!(w, ", ")?;
        }
    }
    writeln!(w, "],")?;
    json_str(
        w,
        i1,
        "mode",
        if config.paired {
            "paired-end"
        } else {
            "single-end"
        },
        true,
    )?;
    writeln!(w, "{}\"read_number\": {},", i1, read_number)?;
    json_str(w, i1, "command_line", &config.command_line, true)?;

    // parameters
    writeln!(w, "{}\"parameters\": {{", i1)?;
    writeln!(w, "{}\"quality_cutoff\": {},", i2, config.quality_cutoff)?;
    write!(w, "{}\"adapters\": [", i2)?;
    for (i, (name, seq)) in config.adapters.iter().enumerate() {
        write!(
            w,
            "{{\"name\": \"{}\", \"sequence\": \"{}\"}}",
            json_escape_string(name),
            json_escape_string(seq)
        )?;
        if i + 1 < config.adapters.len() {
            write!(w, ", ")?;
        }
    }
    writeln!(w, "],")?;
    write!(w, "{}\"adapters_r2\": [", i2)?;
    for (i, (name, seq)) in config.adapters_r2.iter().enumerate() {
        write!(
            w,
            "{{\"name\": \"{}\", \"sequence\": \"{}\"}}",
            json_escape_string(name),
            json_escape_string(seq)
        )?;
        if i + 1 < config.adapters_r2.len() {
            write!(w, ", ")?;
        }
    }
    writeln!(w, "],")?;
    json_int(w, i2, "times", config.times, true)?;
    json_float(w, i2, "error_rate", config.error_rate, true)?;
    json_int(w, i2, "stringency", config.stringency, true)?;
    json_int(w, i2, "length_cutoff", config.length_cutoff, true)?;
    json_opt_int(w, i2, "max_length", config.max_length, true)?;
    writeln!(w, "{}\"phred_encoding\": {},", i2, config.phred_encoding)?;
    json_bool(w, i2, "trim_n", config.trim_n, true)?;
    json_bool(w, i2, "nextseq", config.nextseq, true)?;
    json_bool(w, i2, "rrbs", config.rrbs, true)?;
    json_bool(w, i2, "non_directional", config.non_directional, true)?;
    json_bool(w, i2, "poly_a", config.poly_a, true)?;
    json_bool(w, i2, "poly_g", config.poly_g, true)?;
    json_opt_int(w, i2, "clip_r1", extra.clip_r1, true)?;
    json_opt_int(w, i2, "clip_r2", extra.clip_r2, true)?;
    json_opt_int(
        w,
        i2,
        "three_prime_clip_r1",
        extra.three_prime_clip_r1,
        true,
    )?;
    json_opt_int(
        w,
        i2,
        "three_prime_clip_r2",
        extra.three_prime_clip_r2,
        true,
    )?;
    json_opt_float(w, i2, "max_n", extra.max_n, true)?;
    json_bool(w, i2, "discard_untrimmed", extra.discard_untrimmed, true)?;
    json_opt_int(
        w,
        i2,
        "consider_already_trimmed",
        extra.consider_already_trimmed,
        false,
    )?;
    writeln!(w, "{}}},", i1)?;

    // read_processing
    writeln!(w, "{}\"read_processing\": {{", i1)?;
    json_int(w, i2, "total_reads", stats.total_reads, true)?;
    json_int(
        w,
        i2,
        "reads_with_adapter",
        stats.total_reads_with_adapter,
        true,
    )?;
    json_int(w, i2, "reads_written", stats.reads_written, true)?;
    json_int(w, i2, "reads_too_short", stats.too_short, true)?;
    json_int(w, i2, "reads_too_long", stats.too_long, true)?;
    json_int(w, i2, "reads_too_many_n", stats.too_many_n, true)?;
    json_int(
        w,
        i2,
        "reads_discarded_untrimmed",
        stats.discarded_untrimmed,
        false,
    )?;
    writeln!(w, "{}}},", i1)?;

    // basepair_processing
    writeln!(w, "{}\"basepair_processing\": {{", i1)?;
    json_int(w, i2, "total_bp_processed", stats.total_bp_processed, true)?;
    json_int(
        w,
        i2,
        "quality_trimmed_bp",
        stats.bases_quality_trimmed,
        true,
    )?;
    json_int(w, i2, "total_bp_written", stats.total_bp_written, false)?;
    writeln!(w, "{}}},", i1)?;

    // adapter_trimming
    let adapters = if read_number == 2 && !config.adapters_r2.is_empty() {
        &config.adapters_r2
    } else {
        &config.adapters
    };
    writeln!(w, "{}\"adapter_trimming\": [", i1)?;
    for (adapter_idx, (name, seq)) in adapters.iter().enumerate() {
        let times_trimmed = stats
            .reads_with_adapter
            .get(adapter_idx)
            .copied()
            .unwrap_or(0);
        writeln!(w, "{}{{", i2)?;
        json_str(w, i3, "name", name, true)?;
        json_str(w, i3, "sequence", seq, true)?;
        json_str(w, i3, "type", "regular 3'", true)?;
        json_int(w, i3, "length", seq.len(), true)?;
        json_int(w, i3, "times_trimmed", times_trimmed, true)?;

        let entries: Vec<(usize, usize)> = stats
            .adapter_length_counts
            .get(adapter_idx)
            .map(|counts| {
                counts
                    .iter()
                    .enumerate()
                    .filter(|&(i, &count)| i > 0 && count > 0)
                    .map(|(i, &count)| (i, count))
                    .collect()
            })
            .unwrap_or_default();

        if entries.is_empty() {
            writeln!(w, "{}\"length_distribution\": {{}}", i3)?;
        } else {
            writeln!(w, "{}\"length_distribution\": {{", i3)?;
            let i4 = "        ";
            for (entry_idx, &(length, count)) in entries.iter().enumerate() {
                let comma = if entry_idx < entries.len() - 1 {
                    ","
                } else {
                    ""
                };
                writeln!(w, "{}\"{}\": {}{}", i4, length, count, comma)?;
            }
            writeln!(w, "{}}}", i3)?;
        }
        let comma = if adapter_idx < adapters.len() - 1 {
            ","
        } else {
            ""
        };
        writeln!(w, "{}}}{}", i2, comma)?;
    }
    writeln!(w, "{}],", i1)?;

    // poly_a_trimming
    writeln!(w, "{}\"poly_a_trimming\": {{", i1)?;
    json_int(w, i2, "reads_trimmed", stats.poly_a_trimmed, true)?;
    json_int(w, i2, "bases_removed", stats.poly_a_bases_trimmed, false)?;
    writeln!(w, "{}}},", i1)?;

    // poly_g_trimming
    writeln!(w, "{}\"poly_g_trimming\": {{", i1)?;
    json_int(w, i2, "reads_trimmed", stats.poly_g_trimmed, true)?;
    json_int(w, i2, "bases_removed", stats.poly_g_bases_trimmed, false)?;
    writeln!(w, "{}}},", i1)?;

    // rrbs
    writeln!(w, "{}\"rrbs\": {{", i1)?;
    json_int(w, i2, "trimmed_3prime", stats.rrbs_trimmed_3prime, true)?;
    json_int(w, i2, "trimmed_5prime", stats.rrbs_trimmed_5prime, true)?;
    json_int(
        w,
        i2,
        "r2_clipped_5prime",
        stats.rrbs_r2_clipped_5prime,
        false,
    )?;
    writeln!(w, "{}}},", i1)?;

    // pair_validation (present in BOTH R1 and R2 JSON reports)
    match pair_stats {
        Some(ps) => {
            writeln!(w, "{}\"pair_validation\": {{", i1)?;
            json_int(w, i2, "pairs_analyzed", ps.pairs_analyzed, true)?;
            json_int(w, i2, "pairs_removed", ps.pairs_removed, true)?;
            json_int(w, i2, "pairs_removed_n", ps.pairs_removed_n, true)?;
            json_int(
                w,
                i2,
                "pairs_removed_too_long",
                ps.pairs_removed_too_long,
                true,
            )?;
            json_int(w, i2, "r1_unpaired", ps.r1_unpaired, true)?;
            json_int(w, i2, "r2_unpaired", ps.r2_unpaired, false)?;
            writeln!(w, "{}}},", i1)?;
        }
        None => {
            json_null(w, i1, "pair_validation", true)?;
        }
    }

    // passthrough
    match pair_stats {
        Some(ps) if ps.passthrough_records_checked > 0 => {
            writeln!(w, "{}\"passthrough\": {{", i1)?;
            json_int(w, i2, "records_kept", ps.passthrough_records_kept, true)?;
            json_int(
                w,
                i2,
                "records_dropped",
                ps.passthrough_records_dropped,
                true,
            )?;
            json_int(
                w,
                i2,
                "records_checked",
                ps.passthrough_records_checked,
                false,
            )?;
            writeln!(w, "{}}}", i1)?;
        }
        _ => {
            json_null(w, i1, "passthrough", false)?;
        }
    }

    writeln!(w, "}}")?;
    Ok(())
}

/// Write R1 + R2 text and JSON report files to disk.
#[allow(clippy::too_many_arguments)]
pub fn write_paired_report_files(
    r1_txt: &Path,
    r1_json: &Path,
    r2_txt: &Path,
    r2_json: &Path,
    base_config: &ReportConfig,
    r1_input_filename: &str,
    r2_input_filename: &str,
    stats_r1: &TrimStats,
    stats_r2: &TrimStats,
    pair_stats: &PairValidationStats,
    json_extra: &JsonReportParams,
) -> io::Result<()> {
    let sides = [
        (1u8, r1_txt, r1_json, r1_input_filename, stats_r1),
        (2u8, r2_txt, r2_json, r2_input_filename, stats_r2),
    ];
    for (read_num, txt_path, json_path, input_filename, stats) in sides {
        let mut cfg = base_config.clone();
        cfg.input_filename = input_filename.to_string();
        cfg.input_filenames = vec![r1_input_filename.to_string(), r2_input_filename.to_string()];

        let mut tw = BufWriter::new(File::create(txt_path)?);
        write_text_report(&mut tw, &cfg, stats, Some(pair_stats), read_num)?;
        tw.flush()?;

        let mut jw = BufWriter::new(File::create(json_path)?);
        write_json_report(&mut jw, &cfg, stats, Some(pair_stats), read_num, json_extra)?;
        jw.flush()?;
    }
    Ok(())
}

fn write_allowed_errors<W: Write>(
    w: &mut W,
    adapter_len: usize,
    error_rate: f64,
) -> io::Result<()> {
    writeln!(w, "No. of allowed errors:")?;
    let mut parts = Vec::new();
    let mut range_start = 1;
    let mut current_max_err = 0usize;

    for len in 1..=adapter_len {
        let max_err = (len as f64 * error_rate).floor() as usize;
        if max_err != current_max_err {
            if range_start < len {
                parts.push(format!(
                    "{}-{} bp: {}",
                    range_start,
                    len - 1,
                    current_max_err
                ));
            }
            range_start = len;
            current_max_err = max_err;
        }
    }
    parts.push(format!(
        "{}-{} bp: {}",
        range_start, adapter_len, current_max_err
    ));
    writeln!(w, "{}", parts.join("; "))?;
    Ok(())
}

pub(crate) fn json_escape_string(s: &str) -> String {
    let mut escaped = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '"' => escaped.push_str("\\\""),
            '\\' => escaped.push_str("\\\\"),
            '\n' => escaped.push_str("\\n"),
            '\r' => escaped.push_str("\\r"),
            '\t' => escaped.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                escaped.push_str(&format!("\\u{:04x}", c as u32));
            }
            c => escaped.push(c),
        }
    }
    escaped
}

fn json_str<W: Write>(
    w: &mut W,
    indent: &str,
    key: &str,
    value: &str,
    comma: bool,
) -> io::Result<()> {
    writeln!(
        w,
        "{}\"{}\": \"{}\"{}",
        indent,
        key,
        json_escape_string(value),
        if comma { "," } else { "" }
    )
}

fn json_int<W: Write>(
    w: &mut W,
    indent: &str,
    key: &str,
    value: usize,
    comma: bool,
) -> io::Result<()> {
    writeln!(
        w,
        "{}\"{}\": {}{}",
        indent,
        key,
        value,
        if comma { "," } else { "" }
    )
}

fn json_float<W: Write>(
    w: &mut W,
    indent: &str,
    key: &str,
    value: f64,
    comma: bool,
) -> io::Result<()> {
    if !value.is_finite() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("non-finite float value for JSON key \"{}\": {}", key, value),
        ));
    }
    writeln!(
        w,
        "{}\"{}\": {}{}",
        indent,
        key,
        value,
        if comma { "," } else { "" }
    )
}

fn json_bool<W: Write>(
    w: &mut W,
    indent: &str,
    key: &str,
    value: bool,
    comma: bool,
) -> io::Result<()> {
    writeln!(
        w,
        "{}\"{}\": {}{}",
        indent,
        key,
        if value { "true" } else { "false" },
        if comma { "," } else { "" }
    )
}

fn json_null<W: Write>(w: &mut W, indent: &str, key: &str, comma: bool) -> io::Result<()> {
    writeln!(
        w,
        "{}\"{}\": null{}",
        indent,
        key,
        if comma { "," } else { "" }
    )
}

fn json_opt_int<W: Write>(
    w: &mut W,
    indent: &str,
    key: &str,
    value: Option<usize>,
    comma: bool,
) -> io::Result<()> {
    match value {
        Some(v) => json_int(w, indent, key, v, comma),
        None => json_null(w, indent, key, comma),
    }
}

fn json_opt_float<W: Write>(
    w: &mut W,
    indent: &str,
    key: &str,
    value: Option<f64>,
    comma: bool,
) -> io::Result<()> {
    match value {
        Some(v) => json_float(w, indent, key, v, comma),
        None => json_null(w, indent, key, comma),
    }
}

pub(crate) fn percentage(part: usize, total: usize) -> f64 {
    if total == 0 {
        0.0
    } else {
        part as f64 / total as f64 * 100.0
    }
}

pub(crate) fn format_number(n: usize) -> String {
    let s = n.to_string();
    let mut result = String::with_capacity(s.len() + s.len() / 3);
    for (i, ch) in s.chars().rev().enumerate() {
        if i > 0 && i % 3 == 0 {
            result.push(',');
        }
        result.push(ch);
    }
    result.chars().rev().collect()
}
