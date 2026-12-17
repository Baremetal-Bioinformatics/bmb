//! Alignment-mode reports for the deterministic Salmon 2.7.0 workflow.
use std::fmt::Write as _;
use std::io;
use std::path::Path;
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use serde::Serialize;
use serde::ser::{SerializeMap, Serializer as _};

use crate::{LibraryType, Quantification};

const VERSION: &str = "2.7.0";

pub(crate) struct Clock(SystemTime, Instant);

pub(crate) struct Run {
    start: String,
    end: String,
    seconds: f64,
    rss_kib: u64,
}

impl Clock {
    pub fn start() -> Self {
        Self(SystemTime::now(), Instant::now())
    }

    pub fn finish(self) -> Run {
        Run {
            seconds: self.1.elapsed().as_secs_f64(),
            start: asctime_utc(self.0),
            end: asctime_utc(SystemTime::now()),
            rss_kib: bmb_mem::peak_rss_bytes().unwrap_or(0) / 1024,
        }
    }
}

// Same layout as Salmon's asctime. Use UTC consistently without a timezone
// database dependency. Calendar conversion is Howard Hinnant's civil_from_days.
fn asctime_utc(time: SystemTime) -> String {
    let seconds = time.duration_since(UNIX_EPOCH).unwrap_or_default().as_secs();
    let days = (seconds / 86400) as i64;
    let clock = seconds % 86400;
    let weekday = ["Sun", "Mon", "Tue", "Wed", "Thu", "Fri", "Sat"][(days + 4).rem_euclid(7) as usize];
    let months = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
    let z = days + 719468;
    let era = z.div_euclid(146097);
    let doe = z.rem_euclid(146097);
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = yoe + era * 400 + i64::from(month <= 2);
    format!("{weekday} {} {day:2} {:02}:{:02}:{:02} {year:04}",
        months[(month - 1) as usize], clock / 3600, clock / 60 % 60, clock % 60)
}

#[derive(Debug, Default, Serialize)]
pub(crate) struct Program {
    id: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    program_name: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    version: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    command_line: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    previous_id: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    description: Option<String>,
}

pub(crate) fn programs(header: &[u8]) -> Vec<Program> {
    String::from_utf8_lossy(header).lines().filter_map(|line| {
        let fields = line.strip_prefix("@PG\t")?;
        let mut program = Program::default();
        for (tag, value) in fields.split('\t').filter_map(|field| field.split_once(':')) {
            match tag {
                "ID" => program.id = value.to_owned(),
                "PN" => program.program_name = Some(value.to_owned()),
                "VN" => program.version = Some(value.to_owned()),
                "CL" => program.command_line = Some(value.to_owned()),
                "PP" => program.previous_id = Some(value.to_owned()),
                "DS" => program.description = Some(value.to_owned()),
                _ => {}
            }
        }
        Some(program)
    }).collect()
}

#[derive(Serialize)]
struct Missing {
    field: &'static str,
    source: &'static str,
    reason: &'static str,
}

fn missing_provenance(q: &Quantification) -> Option<Missing> {
    if q.programs.is_empty() {
        Some(Missing {
            field: "alignment_provenance",
            source: "bam",
            reason: "the source BAM's header carries no @PG records, so how its alignments were produced is not recorded anywhere in the file",
        })
    } else if q.programs.iter().all(|p| p.command_line.is_none()) {
        Some(Missing {
            field: "alignment_provenance[].command_line",
            source: "bam",
            reason: "the source BAM's @PG records name the programs but none carries a CL field, so the commands that produced the alignments are not recorded in the file",
        })
    } else {
        None
    }
}

#[derive(Serialize)]
struct Diagnostic {
    code: &'static str,
    severity: &'static str,
    message: String,
}

fn diagnostics(q: &Quantification, percent: f64, library: &str) -> Vec<Diagnostic> {
    let mut out = Vec::new();
    let mut push = |code, severity, message| out.push(Diagnostic { code, severity, message });
    if q.num_processed == 0 {
        push("no_input_fragments", "error",
             "no input fragments were processed — check that the input is non-empty and readable".into());
    } else if q.num_mapped == 0 {
        push("no_fragments_mapped", "error",
             "0 fragments mapped — the reference almost certainly does not match these reads (wrong reference/organism)".into());
    } else if percent < 10.0 {
        push("very_low_mapping_rate", "warning", format!(
            "very low mapping rate ({percent:.1}%): the reference likely does not match these reads (wrong reference/organism or heavy contamination)"));
    } else if percent < 30.0 {
        push("low_mapping_rate", "warning", format!(
            "low mapping rate ({percent:.1}%): verify the reference matches the sample and that adapter/quality trimming was applied"));
    }
    let expected = q.expected_format.as_str();
    if !library.eq_ignore_ascii_case("A")
        && let Some(detected) = q.detected_format
        && detected.as_str() != expected
    {
        let detected = detected.as_str();
        push("library_type_mismatch", "warning", format!(
            "specified library type '{expected}' disagrees with the observed format '{detected}' — check the -l strandedness setting"));
    }
    if (q.num_mapped > 0 || q.num_incompatible > 0)
        && let Ok(format) = expected.parse::<LibraryType>()
        && format != LibraryType::Auto
    {
        if matches!(format, LibraryType::Iu | LibraryType::Ou | LibraryType::Mu | LibraryType::U) {
            let (concordant, _, bias) = format.summary(&q.format_counts);
            if concordant == 0 {
                push("no_concordant_mappings", "warning", "found no concordant and consistent mappings; if this is a paired-end library, are you sure the reads are properly paired? See lib_format_counts.json for details".into());
            } else if (bias - 0.5).abs() > 0.01 {
                push("strand_bias_unstranded", "warning", format!(
                    "detected a *potential* strand bias > 1% in an unstranded protocol (strand_mapping_bias = {bias:.4}); see lib_format_counts.json for details"));
            }
        }
        let judged = q.num_compatible + q.num_incompatible;
        if judged > 0 && 1.0 - q.num_compatible as f64 / judged as f64 > 0.05 {
            push("high_incompatible_fraction", "warning", format!(
                "greater than 5% of the fragments disagreed with the expected library type ({expected}); see lib_format_counts.json for details"));
        }
    }
    let tags = &q.scores;
    if tags.records > 0 {
        let lead = if tags.tagged == 0 {
            Some(format!("no alignment in this BAM carries an AS tag ({} records read)", tags.records))
        } else if tags.tagged < tags.records {
            Some(format!("{} of {} alignment records carry no AS tag: those score 0 while the rest keep the aligner's score, which is not a comparison between them", tags.records - tags.tagged, tags.records))
        } else if tags.min == tags.max {
            Some(format!("every alignment in this BAM reports the same AS ({}), which can be legitimate for error-free reads of uniform length, but means the scores cannot distinguish one placement from another", tags.min))
        } else {
            None
        };
        if let Some(lead) = lead {
            push("bam_score_tags_unusable", "warning", format!(
                "{lead}: scoring falls back to equal weights for every placement of a fragment, so multireads are apportioned by effective length alone; pass --errorModel with -t <transcripts.fa> to score the alignments from their own bases instead"));
        }
    }
    out
}

fn length_classes(lengths: &[u32]) -> Vec<u32> {
    let mut sorted = lengths.to_vec();
    sorted.sort_unstable();
    let n = sorted.len();
    const CLASSES: usize = 5;
    if n <= CLASSES {
        return sorted;
    }
    (1..=CLASSES).map(|i| sorted[(i * (n / CLASSES)).min(n - 1)]).collect()
}

pub(crate) fn write(
    output_dir: &Path,
    alignments: &str,
    targets: &str,
    output: &str,
    library: &str,
    q: &Quantification,
    run: Run,
) -> io::Result<()> {
    let percent = if q.num_processed == 0 { 0.0 } else {
        100.0 * q.num_mapped as f64 / q.num_processed as f64
    };
    let mean = q.fragment_mean;
    let pmf = &q.fragment_pmf;
    // Salmon's reported mean is the pre-cache log-domain mean. Its SD is
    // centered on the mean of the cached, normalized PMF instead.
    let cached_mean = pmf.iter().enumerate().map(|(i, p)| i as f64 * p).sum::<f64>();
    let sd = pmf.iter().enumerate().map(|(i, p)| {
        let d = i as f64 - cached_mean;
        d * d * p
    }).sum::<f64>().max(0.0).sqrt();

    let mut cmd = serde_json::Serializer::pretty(Vec::new());
    let mut fields = cmd.serialize_map(None)?;
    fields.serialize_entry("salmon_version", VERSION)?;
    fields.serialize_entry("alignments", alignments)?;
    fields.serialize_entry("targets", targets)?;
    fields.serialize_entry("libType", library)?;
    fields.serialize_entry("output", output)?;
    fields.serialize_entry("auxDir", "aux_info")?;
    fields.end()?;
    std::fs::write(output_dir.join("cmd_info.json"), cmd.into_inner())?;

    let mut meta = serde_json::Serializer::pretty(Vec::new());
    let mut fields = meta.serialize_map(None)?;
    macro_rules! fields {
        ($($key:literal => $value:expr),* $(,)?) => {
            $(fields.serialize_entry($key, &$value)?;)*
        };
    }
    fields! {
        "salmon_version" => VERSION,
        "samp_type" => "none",
        "opt_type" => "vb",
        "quant_errors" => <[&str; 0]>::default(),
        "num_libraries" => 1,
        "library_types" => [&q.expected_format],
        "frag_dist_length" => pmf.len(),
        "frag_length_mean" => mean,
        "frag_length_sd" => sd,
        "frag_length_source" => if matches!(library, "U" | "SF" | "SR" | "S") { "prior" } else { "alignments" },
        "seq_bias_correct" => false,
        "gc_bias_correct" => false,
        "pos_bias_correct" => false,
        "num_bias_bins" => 0,
        "mapping_type" => "alignment",
        "index_seq_hash" => "",
        "index_name_hash" => "",
        "index_seq_hash512" => "",
        "index_name_hash512" => "",
        "index_decoy_seq_hash" => "",
        "index_decoy_name_hash" => "",
        "num_valid_targets" => q.names.len(),
        "num_decoy_targets" => 0,
        "num_eq_classes" => q.num_eq_classes,
        "serialized_eq_classes" => false,
        "eq_class_properties" => ["range_factorized", "gzipped"],
        "length_classes" => length_classes(&q.lengths),
        "num_processed" => q.num_processed,
        "num_mapped" => q.num_mapped,
        "num_dovetail_fragments" => 0,
        "num_fragments_filtered_vm" => 0,
        "num_alignments_below_threshold_for_mapped_fragments_vm" => 0,
        "percent_mapped" => percent,
        "num_decoy_fragments" => 0,
        "inference_truncated_mass" => q.dropped_mass,
        "num_bootstraps" => 0,
        "num_orphan" => q.num_orphans,
        "range_factorization_bins" => crate::inference::RANGE_BINS,
    }
    let missing = missing_provenance(q);
    fields!("meta_info_complete" => missing.is_none());
    if let Some(missing) = missing {
        fields!("incomplete_meta_info_fields" => [missing]);
    }
    if !q.programs.is_empty() {
        fields!("alignment_provenance" => &q.programs);
    }
    fields! {
        "num_em_iterations" => q.iterations,
        "em_converged" => q.converged,
        "detected_library_type" => q.detected_format.map(LibraryType::as_str),
        "inference_path" => "deterministic",
        "total_time_seconds" => run.seconds,
        "peak_rss_kb" => run.rss_kib,
        "diagnostics" => diagnostics(q, percent, library),
        "call" => "quant",
        "start_time" => &run.start,
        "end_time" => &run.end,
    }
    fields.end()?;
    std::fs::write(output_dir.join("aux_info/meta_info.json"), meta.into_inner())?;

    std::fs::create_dir_all(output_dir.join("libParams"))?;
    let mut text = String::new();
    for (i, value) in pmf.iter().enumerate() {
        if i != 0 {
            text.push('\t');
        }
        write!(text, "{value:e}").unwrap();
    }
    text.push('\n');
    std::fs::write(output_dir.join("libParams/flenDist.txt"), text)?;

    std::fs::create_dir_all(output_dir.join("logs"))?;
    let log = format!(
        "salmon (rust port, alignment mode) v{VERSION}\nstart: {}\nend:   {}\n\
         library type: {library}\nmapping type: alignment\naligned fragments: {}\n\
         strand-compatible (quantified): {}\ncompatible rate: {percent:.4}%\n\
         number of equivalence classes: {}\nfragment length mean (sd): {mean:.2} ({sd:.2})\n",
        run.start, run.end, q.num_processed, q.num_mapped, q.num_eq_classes,
    );
    std::fs::write(output_dir.join("logs/salmon_quant.log"), log)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn length_boundaries_and_timestamp_follow_stock_format() {
        assert_eq!(length_classes(&[7, 1, 8, 3, 3, 4, 9, 6, 10, 2, 5]), [3, 4, 6, 8, 10]);
        assert_eq!(length_classes(&[7, 3, 1]), [1, 3, 7]);
        assert_eq!(asctime_utc(UNIX_EPOCH), "Thu Jan  1 00:00:00 1970");
        let pg = programs(b"@SQ\tSN:tx\tLN:103\n@PG\tID:sorter\tPN:SORT\tCL:sort a.bam\n");
        assert_eq!(pg[0].command_line.as_deref(), Some("sort a.bam"));
        assert!(programs(b"@SQ\tSN:tx\tLN:103\n").is_empty());
    }
}
