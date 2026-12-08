//! Standalone verification and benchmarking runner for `nomics-rnaseq-qc`.
//!
//! Subcommands:
//!   ref-prep  <raw.gtf> <genome.fa> <out_dir> [--golden-gtf P --golden-fa P --golden-bed P]
//!   tximport  <filtered.gtf> <out_dir> <sample=quant.sf>... [--golden-dir P]
//!   bam-qc    <markdup.bam> <filtered.gtf> <filtered.bed> <sample> <out_dir>
//!             [--stranded 0|1|2] [--threads N] [--saturation-seed K]
//!             [--golden-star-salmon P] [--accepted-residuals TSV]

use std::collections::{BTreeMap, HashMap};
use std::env;
use std::fs::{self, File};
use std::io::{self, BufReader};
use std::path::{Path, PathBuf};
use std::time::Instant;

use nomics_rnaseq_qc::bigwig::{decode_bigwig, write_bigwig};
use nomics_rnaseq_qc::dupradar::{DupRadarAnnotation, DupRadarConfig};
use nomics_rnaseq_qc::ref_prep::{
    filter_gtf, gtf_to_bed12, make_transcripts_fasta, parse_bed12,
};
use nomics_rnaseq_qc::rseqc::{DEFAULT_SATURATION_SEED, RseqcBedModel, RseqcConfig};
use nomics_rnaseq_qc::tximport::{SampleQuant, build_tx2gene, merge_salmon};
use nomics_rnaseq_qc::{RnaseqBamQc, RnaseqBamQcConfig};

fn cmp_files(label: &str, actual: &Path, golden: &Path) -> io::Result<bool> {
    let a = fs::read(actual)?;
    let g = fs::read(golden)?;
    if a == g {
        println!("  [PASS BYTE-EXACT] {label} ({} bytes)", a.len());
        return Ok(true);
    }
    let first_diff = a
        .iter()
        .zip(g.iter())
        .position(|(x, y)| x != y)
        .unwrap_or_else(|| a.len().min(g.len()));
    println!(
        "  [DIFF] {label}: actual={} bytes, golden={} bytes, first diff at byte {}",
        a.len(),
        g.len(),
        first_diff
    );
    // Show first differing line for text files
    if let (Ok(sa), Ok(sg)) = (std::str::from_utf8(&a), std::str::from_utf8(&g)) {
        let mut diffs = 0usize;
        for (idx, (la, lg)) in sa.lines().zip(sg.lines()).enumerate() {
            if la != lg {
                if diffs < 5 {
                    println!("    line {}: actual={la:?} vs golden={lg:?}", idx + 1);
                }
                diffs += 1;
            }
        }
        let na = sa.lines().count();
        let ng = sg.lines().count();
        println!("    differing lines: {diffs} (line counts: actual={na}, golden={ng})");
    }
    Ok(false)
}

fn cmd_ref_prep(args: &[String]) -> io::Result<()> {
    if args.len() < 3 {
        eprintln!(
            "usage: ref-prep <raw.gtf> <genome.fa> <out_dir> [--golden-gtf P] [--golden-fa P] [--golden-bed P]"
        );
        std::process::exit(2);
    }
    let raw_gtf = PathBuf::from(&args[0]);
    let genome_fa = PathBuf::from(&args[1]);
    let out_dir = PathBuf::from(&args[2]);
    fs::create_dir_all(&out_dir)?;

    let mut golden_gtf: Option<PathBuf> = None;
    let mut golden_fa: Option<PathBuf> = None;
    let mut golden_bed: Option<PathBuf> = None;
    let mut i = 3;
    while i < args.len() {
        match args[i].as_str() {
            "--golden-gtf" => {
                golden_gtf = Some(PathBuf::from(&args[i + 1]));
                i += 2;
            }
            "--golden-fa" => {
                golden_fa = Some(PathBuf::from(&args[i + 1]));
                i += 2;
            }
            "--golden-bed" => {
                golden_bed = Some(PathBuf::from(&args[i + 1]));
                i += 2;
            }
            other => {
                eprintln!("unknown arg: {other}");
                std::process::exit(2);
            }
        }
    }

    let filt_gtf = out_dir.join("filtered.gtf");
    let tx_fa = out_dir.join("genome.transcripts.fa");
    let bed12 = out_dir.join("filtered.bed");

    let t0 = Instant::now();
    let kept = filter_gtf(
        BufReader::new(File::open(&raw_gtf)?),
        BufReader::new(File::open(&genome_fa)?),
        File::create(&filt_gtf)?,
    )?;
    println!(
        "CUSTOM_GTFFILTER: {kept} lines in {:.3}s",
        t0.elapsed().as_secs_f64()
    );

    let t1 = Instant::now();
    let n_tx = make_transcripts_fasta(
        BufReader::new(File::open(&filt_gtf)?),
        BufReader::new(File::open(&genome_fa)?),
        File::create(&tx_fa)?,
    )?;
    println!(
        "MAKE_TRANSCRIPTS_FASTA: {n_tx} transcripts in {:.3}s",
        t1.elapsed().as_secs_f64()
    );

    let t2 = Instant::now();
    let n_bed = gtf_to_bed12(
        BufReader::new(File::open(&filt_gtf)?),
        File::create(&bed12)?,
    )?;
    println!(
        "EAUTILS_GTF2BED: {n_bed} BED12 records in {:.3}s",
        t2.elapsed().as_secs_f64()
    );

    if let Some(g) = golden_gtf {
        cmp_files("filtered.gtf", &filt_gtf, &g)?;
    }
    if let Some(g) = golden_fa {
        cmp_files("genome.transcripts.fa", &tx_fa, &g)?;
    }
    if let Some(g) = golden_bed {
        cmp_files("filtered.bed", &bed12, &g)?;
    }
    Ok(())
}

fn cmd_tximport(args: &[String]) -> io::Result<()> {
    if args.len() < 3 {
        eprintln!(
            "usage: tximport <filtered.gtf> <out_dir> <sample=quant.sf>... [--golden-dir P]"
        );
        std::process::exit(2);
    }
    let filtered_gtf = PathBuf::from(&args[0]);
    let out_dir = PathBuf::from(&args[1]);
    let mut samples_spec: Vec<(String, PathBuf)> = Vec::new();
    let mut golden_dir: Option<PathBuf> = None;

    let mut i = 2;
    while i < args.len() {
        if args[i] == "--golden-dir" {
            golden_dir = Some(PathBuf::from(&args[i + 1]));
            i += 2;
        } else if let Some((name, path)) = args[i].split_once('=') {
            samples_spec.push((name.to_owned(), PathBuf::from(path)));
            i += 1;
        } else {
            eprintln!("bad sample spec (expected NAME=PATH): {}", args[i]);
            std::process::exit(2);
        }
    }

    let t0 = Instant::now();
    let tx2gene = build_tx2gene(BufReader::new(File::open(&filtered_gtf)?))?;
    let mut samples = Vec::with_capacity(samples_spec.len());
    for (name, path) in &samples_spec {
        samples.push(SampleQuant::read_file(name, path)?);
    }
    let merged = merge_salmon(tx2gene, &samples)?;
    merged.write_all(&out_dir)?;
    println!(
        "TXIMETA_TXIMPORT: {} tx -> {} genes ({} samples) in {:.3}s",
        merged.tx2gene_augmented.len(),
        merged.genes.len(),
        samples.len(),
        t0.elapsed().as_secs_f64()
    );

    if let Some(gdir) = golden_dir {
        const FILES: [&str; 10] = [
            "salmon.merged.tx2gene.tsv",
            "salmon.merged.tx2gene_augmented.tsv",
            "salmon.merged.transcript_counts.tsv",
            "salmon.merged.transcript_tpm.tsv",
            "salmon.merged.transcript_lengths.tsv",
            "salmon.merged.gene_counts.tsv",
            "salmon.merged.gene_tpm.tsv",
            "salmon.merged.gene_lengths.tsv",
            "salmon.merged.gene_counts_scaled.tsv",
            "salmon.merged.gene_counts_length_scaled.tsv",
        ];
        let mut passed = 0usize;
        for f in FILES {
            if cmp_files(f, &out_dir.join(f), &gdir.join(f))? {
                passed += 1;
            }
        }
        println!("tximport gate summary: {passed}/10 byte-exact");
    }
    Ok(())
}

fn gate_bigwig(actual_path: &Path, golden_path: &Path) -> io::Result<bool> {
    let actual_bytes = fs::read(actual_path)?;
    let golden_bytes = fs::read(golden_path)?;
    let byte_exact = actual_bytes == golden_bytes;
    let (asum, aiv) = decode_bigwig(&actual_bytes)?;
    let (gsum, giv) = decode_bigwig(&golden_bytes)?;

    let summary_eq = asum == gsum;
    let intervals_eq = aiv == giv;
    let mut base_err: u64 = 0;
    if !intervals_eq {
        let mut amap: HashMap<(&str, u32, u32), f32> = HashMap::with_capacity(aiv.len());
        for iv in &aiv {
            amap.insert((iv.chrom.as_str(), iv.start, iv.end), iv.value);
        }
        for iv in &giv {
            if amap.get(&(iv.chrom.as_str(), iv.start, iv.end)) != Some(&iv.value) {
                base_err += (iv.end - iv.start) as u64;
            }
        }
        if aiv.len() != giv.len() && base_err == 0 {
            base_err = aiv.len().abs_diff(giv.len()) as u64;
        }
    }

    println!(
        "  [{}] bigWig: byte_exact={byte_exact} (actual={}B, golden={}B), summary_eq={summary_eq}, intervals_eq={intervals_eq} ({} vs {} intervals, base_err={base_err})",
        if byte_exact { "PASS BYTE-EXACT" } else { "DIFF" },
        actual_bytes.len(),
        golden_bytes.len(),
        aiv.len(),
        giv.len(),
    );
    if !summary_eq {
        println!("    actual summary: {asum:?}");
        println!("    golden summary: {gsum:?}");
    }
    Ok(byte_exact)
}

#[derive(Default)]
struct AcceptedResiduals(HashMap<String, BTreeMap<usize, Vec<u8>>>);

impl AcceptedResiduals {
    fn read(path: &Path) -> io::Result<Self> {
        let mut residuals = Self::default();
        let input = fs::read_to_string(path)?;
        for (index, line) in input.lines().enumerate() {
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let invalid = || io::Error::new(io::ErrorKind::InvalidData,
                format!("{}:{}: expected unique relative path, positive line number, and hex-encoded line, tab separated",
                    path.display(), index + 1));
            let mut fields = line.split('\t');
            let (Some(file), Some(number), Some(encoded), None) =
                (fields.next(), fields.next(), fields.next(), fields.next())
            else {
                return Err(invalid());
            };
            let number = number.parse::<usize>().ok().filter(|&n| n > 0).ok_or_else(invalid)?;
            if encoded.is_empty() || encoded.len() % 2 != 0
                || !encoded.bytes().all(|b| b.is_ascii_hexdigit())
            {
                return Err(invalid());
            }
            let bytes = (0..encoded.len()).step_by(2)
                .map(|i| u8::from_str_radix(&encoded[i..i + 2], 16))
                .collect::<Result<Vec<_>, _>>().map_err(|_| invalid())?;
            if file.is_empty() || !Path::new(file).components().all(|part| {
                matches!(part, std::path::Component::Normal(_))
            }) || residuals.0.entry(file.to_owned()).or_default().insert(number, bytes).is_some() {
                return Err(invalid());
            }
        }
        Ok(residuals)
    }

    fn compare(&mut self, rel: &str, actual: &Path, golden: &Path) -> io::Result<bool> {
        let Some(allowed) = self.0.remove(rel) else {
            return cmp_files(rel, actual, golden);
        };
        compare_pinned_lines(rel, &fs::read(actual)?, &fs::read(golden)?, &allowed)
    }
}

fn compare_pinned_lines(
    rel: &str, actual: &[u8], golden: &[u8], pins: &BTreeMap<usize, Vec<u8>>,
) -> io::Result<bool> {
    let a: Vec<_> = actual.split_inclusive(|&b| b == b'\n').collect();
    let g: Vec<_> = golden.split_inclusive(|&b| b == b'\n').collect();
    if pins.last_key_value().is_some_and(|(&last, _)| last > a.len().min(g.len())) {
        return Err(io::Error::new(io::ErrorKind::InvalidData,
            format!("{rel}: accepted residual line is absent from one or both files")));
    }
    let mut exact = true;
    let mut differences = 0;
    for i in 0..a.len().max(g.len()) {
        let (actual, golden) = (a.get(i), g.get(i));
        let line = i + 1;
        let pin = pins.get(&line);
        let matches_pin = pin.is_some_and(|bytes| actual == Some(&bytes.as_slice()));
        if actual == golden && (pin.is_none() || matches_pin) {
            continue;
        }
        exact &= matches_pin;
        differences += 1;
        let status = if matches_pin { "ACCEPTED RESIDUAL" } else { "DIFF" };
        let actual = actual.map(|bytes| String::from_utf8_lossy(bytes));
        let golden = golden.map(|bytes| String::from_utf8_lossy(bytes));
        println!("  [{status}] {rel}:{line}: actual={actual:?} vs golden={golden:?}");
    }
    if differences == 0 {
        println!("  [PASS BYTE-EXACT] {rel}");
    }
    Ok(exact)
}

#[cfg(test)]
#[test]
fn accepted_residual_requires_the_exact_nomics_line() {
    let pins = BTreeMap::from([(1, b"0.1234\n".to_vec())]);
    let compare = |actual: &[u8]| compare_pinned_lines("fit.txt", actual, b"0.1235\nother\n", &pins);
    assert!(compare(b"0.1234\nother\n").unwrap());
    assert!(!compare(b"0.1236\nother\n").unwrap());
    assert!(!compare(b"0.1235\nother\n").unwrap());
    assert!(!compare(b"0.1234\nnew difference\n").unwrap());
    assert!(compare(b"").is_err());
}

fn cmd_bam_qc(args: &[String]) -> io::Result<()> {
    if args.len() < 5 {
        eprintln!(
            "usage: bam-qc <markdup.bam> <filtered.gtf> <filtered.bed> <sample> <out_dir> [--stranded 0|1|2] [--threads N] [--saturation-seed K] [--golden-star-salmon P] [--accepted-residuals TSV]"
        );
        std::process::exit(2);
    }
    let bam_path = PathBuf::from(&args[0]);
    let gtf_path = PathBuf::from(&args[1]);
    let bed_path = PathBuf::from(&args[2]);
    let sample = args[3].clone();
    let out_dir = PathBuf::from(&args[4]);

    let mut stranded: u8 = 0;
    let mut threads: usize = 6;
    let mut golden_dir: Option<PathBuf> = None;
    let mut residuals = None;

    let mut i = 5;
    let mut saturation_seed = DEFAULT_SATURATION_SEED;
    while i < args.len() {
        let value = args.get(i + 1).ok_or_else(|| io::Error::new(
            io::ErrorKind::InvalidInput, format!("{} requires a value", args[i]),
        ))?;
        match args[i].as_str() {
            "--stranded" => {
                stranded = value.parse().expect("stranded 0|1|2");
                i += 2;
            }
            "--threads" => {
                threads = value.parse().expect("threads");
                i += 2;
            }
            "--golden-star-salmon" => {
                golden_dir = Some(PathBuf::from(value));
                i += 2;
            }
            "--saturation-seed" => {
                saturation_seed = value.parse().expect("signed 128-bit saturation seed");
                i += 2;
            }
            "--accepted-residuals" => {
                residuals = Some(AcceptedResiduals::read(Path::new(value))?);
                i += 2;
            }
            other => {
                eprintln!("unknown arg: {other}");
                std::process::exit(2);
            }
        }
    }
    if residuals.is_some() && golden_dir.is_none() {
        return Err(io::Error::new(io::ErrorKind::InvalidInput,
            "--accepted-residuals requires --golden-star-salmon"));
    }

    let t_prep = Instant::now();
    let bed_records = parse_bed12(BufReader::new(File::open(&bed_path)?))?;
    let bed_model = RseqcBedModel::from_bed12(&bed_records);
    let dupradar_ann = DupRadarAnnotation::from_gtf_file(&gtf_path, "exon")?;
    println!(
        "Loaded BED12 ({} tx) & GTF ({} genes) in {:.3}s",
        bed_records.len(),
        dupradar_ann.gene_ids.len(),
        t_prep.elapsed().as_secs_f64()
    );

    let bam_basename = bam_path
        .file_name()
        .unwrap_or_default()
        .to_string_lossy()
        .into_owned();
    let bed_basename = bed_path
        .file_name()
        .unwrap_or_default()
        .to_string_lossy()
        .into_owned();

    let cfg = RnaseqBamQcConfig {
        rseqc: RseqcConfig {
            sample_name: sample.clone(),
            bam_basename,
            bed_basename,
            emit_inner_distance_txt: true,
            saturation_seed,
        },
        dupradar: DupRadarConfig {
            sample_name: sample.clone(),
            stranded,
            paired_end: true,
        },
    };

    let res = RnaseqBamQc::run_bam(&bam_path, threads, cfg, &bed_model, &dupradar_ann)?;
    let sweep_s = res.elapsed.as_secs_f64();
    println!(
        "Single-pass fused BAM sweep ({} records): {:.3}s (peak RSS: {:.1} MiB)",
        res.records_processed,
        sweep_s,
        res.peak_rss_bytes.unwrap_or(0) as f64 / (1024.0 * 1024.0)
    );
    let endpoint = res.rseqc.junction_saturation[19];
    println!(
        "  junction_saturation 100% endpoint: y(known)={}, z(all)={}, w(novel)={}",
        endpoint.known, endpoint.all, endpoint.novel
    );
    println!(
        "  dupRadar: N_mapped={}, intercept={}, slope={}",
        res.dupradar.n_mapped_nomh, res.dupradar.intercept, res.dupradar.slope
    );

    let t_write = Instant::now();
    let bw_dir = out_dir.join("bigwig");
    fs::create_dir_all(&bw_dir)?;
    let bw_path = bw_dir.join(format!("{sample}.bigWig"));
    let bw_summary = write_bigwig(&res.coverage, File::create(&bw_path)?)?;
    res.rseqc.write_nfcore_tree(&out_dir.join("rseqc"), &sample)?;
    res.dupradar.write_nfcore_tree(&out_dir.join("dupradar"))?;
    println!(
        "Wrote bigWig ({} covered bases) + RSeQC + dupRadar outputs in {:.3}s",
        bw_summary.bases_covered,
        t_write.elapsed().as_secs_f64()
    );

    if let Some(gdir) = golden_dir {
        let mut residuals = residuals.unwrap_or_default();
        println!("\n=== GATE RESULTS vs {} ===", gdir.display());
        let mut exact = gate_bigwig(&bw_path, &gdir.join(format!("bigwig/{sample}.bigWig")))?;

        let pairs: Vec<(String, String)> = vec![
            (
                format!("rseqc/bam_stat/{sample}.bam_stat.txt"),
                format!("rseqc/bam_stat/{sample}.bam_stat.txt"),
            ),
            (
                format!("rseqc/infer_experiment/{sample}.infer_experiment.txt"),
                format!("rseqc/infer_experiment/{sample}.infer_experiment.txt"),
            ),
            (
                format!("rseqc/inner_distance/txt/{sample}.inner_distance.txt"),
                format!("rseqc/inner_distance/txt/{sample}.inner_distance.txt"),
            ),
            (
                format!("rseqc/inner_distance/txt/{sample}.inner_distance_freq.txt"),
                format!("rseqc/inner_distance/txt/{sample}.inner_distance_freq.txt"),
            ),
            (
                format!("rseqc/inner_distance/txt/{sample}.inner_distance_mean.txt"),
                format!("rseqc/inner_distance/txt/{sample}.inner_distance_mean.txt"),
            ),
            (
                format!("rseqc/inner_distance/rscript/{sample}.inner_distance_plot.r"),
                format!("rseqc/inner_distance/rscript/{sample}.inner_distance_plot.r"),
            ),
            (
                format!("rseqc/junction_annotation/log/{sample}.junction_annotation.log"),
                format!("rseqc/junction_annotation/log/{sample}.junction_annotation.log"),
            ),
            (
                format!("rseqc/junction_annotation/xls/{sample}.junction.xls"),
                format!("rseqc/junction_annotation/xls/{sample}.junction.xls"),
            ),
            (
                format!("rseqc/junction_annotation/bed/{sample}.junction.bed"),
                format!("rseqc/junction_annotation/bed/{sample}.junction.bed"),
            ),
            (
                format!("rseqc/junction_annotation/bed/{sample}.junction.Interact.bed"),
                format!("rseqc/junction_annotation/bed/{sample}.junction.Interact.bed"),
            ),
            (
                format!("rseqc/junction_annotation/rscript/{sample}.junction_plot.r"),
                format!("rseqc/junction_annotation/rscript/{sample}.junction_plot.r"),
            ),
            (
                format!("rseqc/read_distribution/{sample}.read_distribution.txt"),
                format!("rseqc/read_distribution/{sample}.read_distribution.txt"),
            ),
            (
                format!("rseqc/read_duplication/xls/{sample}.pos.DupRate.xls"),
                format!("rseqc/read_duplication/xls/{sample}.pos.DupRate.xls"),
            ),
            (
                format!("rseqc/read_duplication/xls/{sample}.seq.DupRate.xls"),
                format!("rseqc/read_duplication/xls/{sample}.seq.DupRate.xls"),
            ),
            (
                format!("rseqc/read_duplication/rscript/{sample}.DupRate_plot.r"),
                format!("rseqc/read_duplication/rscript/{sample}.DupRate_plot.r"),
            ),
            (
                format!("dupradar/gene_data/{sample}_dupMatrix.txt"),
                format!("dupradar/gene_data/{sample}_dupMatrix.txt"),
            ),
            (
                format!("dupradar/intercepts_slope/{sample}_intercept_slope.txt"),
                format!("dupradar/intercepts_slope/{sample}_intercept_slope.txt"),
            ),
        ];
        for (a_rel, g_rel) in pairs {
            exact &= residuals.compare(&a_rel, &out_dir.join(&a_rel), &gdir.join(&g_rel))?;
        }

        // Check junction_saturation 100% endpoint in golden rscript
        let sat_rel = format!("rseqc/junction_saturation/rscript/{sample}.junctionSaturation_plot.r");
        let sat_r = gdir.join(&sat_rel);
        exact &= residuals.compare(&sat_rel, &out_dir.join(&sat_rel), &sat_r)?;
        if !residuals.0.is_empty() {
            return Err(io::Error::new(io::ErrorKind::InvalidData,
                format!("accepted residuals name files outside this text gate: {:?}", residuals.0.keys())));
        }
        let txt = fs::read_to_string(&sat_r)?;
        let last_num = |prefix: &str| -> Option<u64> {
            let line = txt.lines().find(|l| l.starts_with(prefix))?;
            let inner = line.strip_prefix(prefix)?.strip_suffix(')')?;
            inner.rsplit(',').next()?.trim().parse().ok()
        };
        let gy = last_num("y=c(");
        let gz = last_num("z=c(");
        let gw = last_num("w=c(");
        let endpoint_exact = last_num("x=c(") == Some(100)
            && gy == Some(endpoint.known)
            && gz == Some(endpoint.all)
            && gw == Some(endpoint.novel);
        println!(
            "  [{}] junction_saturation 100% endpoint: actual=({},{},{}) vs golden=({:?},{:?},{:?})",
            if endpoint_exact { "PASS EXACT" } else { "DIFF" },
            endpoint.known,
            endpoint.all,
            endpoint.novel,
            gy,
            gz,
            gw
        );
        if !exact || !endpoint_exact {
            return Err(io::Error::other("RNA-seq QC golden comparison failed"));
        }
    }
    Ok(())
}

fn main() -> io::Result<()> {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() {
        eprintln!("usage: rnaseq_qc_dev <ref-prep|tximport|bam-qc> ...");
        std::process::exit(2);
    }
    match args[0].as_str() {
        "ref-prep" => cmd_ref_prep(&args[1..]),
        "tximport" => cmd_tximport(&args[1..]),
        "bam-qc" => cmd_bam_qc(&args[1..]),
        other => {
            eprintln!("unknown subcommand: {other}");
            std::process::exit(2);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn acceptance_covers_only_the_listed_file_and_line() {
        let dir = env::temp_dir().join(format!("nomics-rna-qc-residuals-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let (actual, golden, list) = (dir.join("actual"), dir.join("golden"), dir.join("list"));
        fs::write(&golden, "first\ncoefficient\nlast\n").unwrap();
        fs::write(&actual, "first\nresidual\nlast\n").unwrap();
        fs::write(&list, "# measured residual\nrseqc/coefficient.txt\t2\t726573696475616c0a\n").unwrap();

        let mut strict = AcceptedResiduals::default();
        assert!(!strict.compare("rseqc/coefficient.txt", &actual, &golden).unwrap());
        let mut listed = AcceptedResiduals::read(&list).unwrap();
        assert!(!listed.compare("rseqc/other.txt", &actual, &golden).unwrap());
        assert!(listed.compare("rseqc/coefficient.txt", &actual, &golden).unwrap());

        fs::write(&actual, "first\nresidual\nlast").unwrap();
        let mut listed = AcceptedResiduals::read(&list).unwrap();
        assert!(!listed.compare("rseqc/coefficient.txt", &actual, &golden).unwrap());
        fs::write(&list, "rseqc/coefficient.txt\t0\t726573696475616c0a\n").unwrap();
        assert!(AcceptedResiduals::read(&list).is_err());
        fs::remove_dir_all(dir).unwrap();
    }
}
