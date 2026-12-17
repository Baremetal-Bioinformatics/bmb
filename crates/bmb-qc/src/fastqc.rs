//! FastQC 0.12.1 default FASTQ text reports. See docs/spec/qc-fastqc.md.
mod contaminants;
mod counts;
mod distribution;
mod duplication;
mod float;
mod java_map;

use float::java;
use bmb_io::gzip::GzReader;
pub use counts::Counts;
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

// FastQC v0.12.1 Configuration/adapter_list.txt, in upstream order.
const ADAPTERS: [(&str, &[u8]); 6] = [
    ("Illumina Universal Adapter", b"AGATCGGAAGAG"),
    ("Illumina Small RNA 3' Adapter", b"TGGAATTCTCGG"),
    ("Illumina Small RNA 5' Adapter", b"GATCGTCGGACT"),
    ("Nextera Transposase Sequence", b"CTGTCTCTTATA"),
    ("PolyA", b"AAAAAAAAAAAA"),
    ("PolyG", b"GGGGGGGGGGGG"),
];
fn invalid(s: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, s)
}

/// Write `fastqc_data.txt` and `summary.txt` into `outdir`, one input/mate per call.
pub fn fastqc(input: &Path, outdir: &Path, input_name: Option<&str>) -> io::Result<()> {
    let name = input_name
        .or_else(|| input.file_name()?.to_str())
        .ok_or_else(|| invalid("input filename must be UTF-8"))?;
    let mut file = File::open(input)?;
    let mut magic = [0; 2];
    let n = file.read(&mut magic)?;
    let reader: Box<dyn Read> = if n == 2 && magic == [31, 139] {
        Box::new(GzReader::open(input)?)
    } else {
        Box::new(File::open(input)?)
    };
    write(reports(BufReader::with_capacity(1 << 20, reader), name)?, outdir)
}

fn write([data, summary]: [String; 2], outdir: &Path) -> io::Result<()> {
    fs::create_dir_all(outdir)?;
    fs::write(outdir.join("fastqc_data.txt"), data)?;
    fs::write(outdir.join("summary.txt"), summary)
}

/// A report on reads that arrive in batches, in file order.
/// Other threads can make the [`Counts`], which are most of the work.
#[derive(Default)]
pub struct Accumulator {
    stats: Stats,
    /// Whether the first read looks like colorspace.
    colorspace: Option<bool>,
}

impl Accumulator {
    /// Add the name, bases and qualities of some reads. `counts` must be for the same reads.
    pub fn add<'a>(
        &mut self,
        records: impl IntoIterator<Item = (&'a [u8], &'a [u8], &'a [u8])>,
        mut counts: Counts,
    ) -> io::Result<()> {
        if counts.reads == 0 {
            return Ok(());
        }
        let colorspace = *self.colorspace.get_or_insert(counts.colorspace);
        self.stats.colorspace = colorspace;
        if colorspace {
            counts = Counts::default();
        }
        let mut bases = Vec::new();
        for (id, seq, qual) in records {
            let (mut seq, qual) = (trim_cr(seq), trim_cr(qual));
            if colorspace {
                bases.clear();
                bases.extend_from_slice(seq);
                convert_colorspace(&mut bases)?;
                seq = &bases;
                counts.add(seq, qual)?;
            }
            self.stats.add_in_order(trim_cr(id), seq, qual);
        }
        self.stats.add_counts(&counts);
        Ok(())
    }

    /// Write the same files as [`fastqc`].
    pub fn write(self, name: &str, outdir: &Path) -> io::Result<()> {
        write(self.stats.render(name)?, outdir)
    }
}

fn trim_cr(mut line: &[u8]) -> &[u8] {
    while let [rest @ .., b'\r'] = line {
        line = rest;
    }
    line
}

fn looks_like_colorspace(seq: &[u8]) -> bool {
    seq.len() > 1
        && b"GATCN".contains(&seq[0].to_ascii_uppercase())
        && seq[1..].iter().all(|b| b".0123456".contains(b))
}

/// FastQFile.convertColorspaceToBases: missing colour poisons the rest.
fn convert_colorspace(seq: &mut Vec<u8>) -> io::Result<()> {
    seq.make_ascii_uppercase();
    let Some(&first) = seq.first() else {
        return Ok(());
    };
    let mut base = first;
    if !b"ACGT".contains(&base) {
        return Err(invalid("invalid colorspace primer"));
    }
    for i in 1..seq.len() {
        base = if base == b'N' || b".456".contains(&seq[i]) {
            b'N'
        } else if let Some(color) = seq[i].checked_sub(b'0').filter(|&v| v < 4) {
            let b = b"ACGT"
                .iter()
                .position(|&v| v == base)
                .ok_or_else(|| invalid("invalid colorspace primer"))?;
            b"ACGT"[b ^ color as usize]
        } else {
            return Err(invalid("invalid colorspace base"));
        };
        seq[i - 1] = base;
    }
    seq.pop();
    Ok(())
}

/// Reusable four-line buffers, as in bmb-prep's private `Fastq` reader;
/// decoding is the existing bmb-io reader. FastQC permits blank inter-record lines.
pub fn reports(mut reader: impl BufRead, name: &str) -> io::Result<[String; 2]> {
    let mut lines: [Vec<u8>; 4] = std::array::from_fn(|_| Vec::new());
    let mut stats = Stats::default();
    let mut counts = Counts::default();
    let mut colorspace = None;
    loop {
        for (i, line) in lines.iter_mut().enumerate() {
            loop {
                line.clear();
                if reader.read_until(b'\n', line)? == 0 {
                    if i == 0 {
                        stats.add_counts(&counts);
                        return stats.render(name);
                    }
                    return Err(invalid("truncated FASTQ record"));
                }
                while matches!(line.last(), Some(b'\n' | b'\r')) {
                    line.pop();
                }
                if i != 0 || !line.is_empty() {
                    break;
                }
            }
        }
        if !lines[0].starts_with(b"@") || !lines[2].starts_with(b"+") {
            return Err(invalid("malformed FASTQ record"));
        }
        let cs = *colorspace.get_or_insert_with(|| looks_like_colorspace(&lines[1]));
        if cs {
            convert_colorspace(&mut lines[1])?;
        }
        stats.colorspace = cs;
        counts.add(&lines[1], &lines[3])?;
        stats.add_in_order(&lines[0], &lines[1], &lines[3]);
        // The counters are small.
        if counts.reads == 1 << 20 {
            stats.add_counts(&std::mem::take(&mut counts));
        }
    }
}

#[derive(Clone)]
struct Quality {
    counts: [u64; 150],
    total: u64,
}
impl Default for Quality {
    fn default() -> Self {
        Self {
            counts: [0; 150],
            total: 0,
        }
    }
}
impl Quality {
    fn add(&mut self, q: u8) {
        self.counts[q as usize] += 1;
        self.total += 1;
    }
    fn min(&self) -> usize {
        self.counts.iter().position(|&v| v > 0).unwrap_or(1000)
    }
    fn mean(&self, offset: usize) -> f64 {
        let mut total = 0;
        let mut n = 0;
        for (q, &v) in self.counts.iter().enumerate().skip(offset) {
            total += v * (q - offset) as u64;
            n += v;
        }
        total as f64 / n as f64
    }
    fn percentile(&self, offset: usize, p: u64) -> f64 {
        let threshold = self.total * p / 100;
        let mut n = 0;
        for (q, &v) in self.counts.iter().enumerate().skip(offset) {
            n += v;
            if n >= threshold {
                return (q - offset) as f64;
            }
        }
        -1.0
    }
}
fn encoding(low: usize) -> io::Result<(usize, &'static str)> {
    match low {
        33..64 => Ok((33, "Sanger / Illumina 1.9")),
        65 => Ok((64, "Illumina 1.3")),
        64..=126 => Ok((64, "Illumina 1.5")),
        _ => Err(invalid("no known FASTQ quality encoding")),
    }
}

#[derive(Default)]
struct Stats {
    count: u64,
    total_bases: u64,
    colorspace: bool,
    bases: Vec<[u64; 6]>, // G A T C N other
    quals: Vec<Quality>,
    lengths: Vec<u64>,
    averages: BTreeMap<usize, u64>,
    gc: distribution::Gc,
    dup: duplication::Dup,
    /// Reads whose first hit of each adapter starts at this position.
    adapter_starts: Vec<[u64; ADAPTERS.len()]>,
    /// Length of the longest read, if that is over 12.
    longest: usize,
    tiles: BTreeMap<i32, Vec<Quality>>,
    tile_ignore: bool,
    tile_count: u64,
    tile_split: Option<usize>,
    tile_length: usize,
}
impl Stats {
    /// Add a read to the statistics that depend on the order of the reads.
    fn add_in_order(&mut self, id: &[u8], seq: &[u8], qual: &[u8]) {
        self.gc.add(seq);
        self.dup.add(seq);
        self.add_tile(id, qual);
    }
    /// Add the counts for the reads that follow those counted so far.
    fn add_counts(&mut self, counts: &Counts) {
        fn grow<T: Clone + Default>(totals: &mut Vec<T>, len: usize) {
            totals.resize(totals.len().max(len), T::default());
        }
        self.count += counts.reads;
        self.total_bases += counts.total_bases;
        grow(&mut self.bases, counts.bases.len());
        for (totals, counts) in self.bases.iter_mut().zip(&counts.bases) {
            for (total, &n) in totals.iter_mut().zip(counts) {
                *total += n as u64;
            }
        }
        grow(&mut self.quals, counts.quals.len());
        for (quality, counts) in self.quals.iter_mut().zip(&counts.quals) {
            for (total, &n) in quality.counts.iter_mut().zip(counts) {
                *total += n as u64;
                quality.total += n as u64;
            }
        }
        grow(&mut self.lengths, counts.lengths.len());
        for (total, &n) in self.lengths.iter_mut().zip(&counts.lengths) {
            *total += n as u64;
        }
        for (average, &n) in counts.averages.iter().enumerate().filter(|(_, n)| **n > 0) {
            *self.averages.entry(average).or_default() += n as u64;
        }
        // Adapter.java has nowhere to count a hit in a read of 12 bases
        // until it has seen a longer read.
        if self.longest > 0 {
            for (total, n) in self.adapter_starts[0].iter_mut().zip(counts.early_hits) {
                *total += n as u64;
            }
        }
        self.longest = self.longest.max(counts.longest);
        grow(&mut self.adapter_starts, counts.adapter_starts.len());
        for (totals, counts) in self.adapter_starts.iter_mut().zip(&counts.adapter_starts) {
            for (total, &n) in totals.iter_mut().zip(counts) {
                *total += n as u64;
            }
        }
    }
    fn add_tile(&mut self, id: &[u8], qual: &[u8]) {
        if self.tile_ignore || qual.is_empty() {
            return;
        }
        self.tile_count += 1;
        if self.tile_count > 10000 && !self.tile_count.is_multiple_of(10) {
            return;
        }
        // String.split(":") discards empty trailing fields.
        let end = id.iter().rposition(|&b| b != b':').map_or(0, |i| i + 1);
        let fields = id[..end].split(|&b| b == b':');
        let count = fields.clone().count();
        let index = *self.tile_split.get_or_insert(if count >= 7 {
            4
        } else if count >= 5 {
            2
        } else {
            usize::MAX
        });
        let tile = fields
            .clone()
            .nth(index)
            .and_then(|v| std::str::from_utf8(v).ok()?.parse::<i32>().ok());
        let Some(tile) = tile else {
            self.tile_ignore = true;
            return;
        };
        if qual.len() > self.tile_length {
            self.tile_length = qual.len();
            for v in self.tiles.values_mut() {
                v.resize_with(qual.len(), Quality::default);
            }
        }
        if !self.tiles.contains_key(&tile) && self.tiles.len() > 2500 {
            self.tile_ignore = true;
            self.tiles.clear();
            return;
        }
        let counts = self
            .tiles
            .entry(tile)
            .or_insert_with(|| vec![Quality::default(); self.tile_length]);
        for (q, &v) in counts.iter_mut().zip(qual) {
            q.add(v);
        }
    }
    fn render(self, name: &str) -> io::Result<[String; 2]> {
        let low = self.quals.iter().map(Quality::min).min().unwrap_or(126);
        let (offset, enc) = encoding(low)?;
        let mut report = Report {
            data: "##FastQC\t0.12.1\n".into(),
            summary: String::new(),
            name,
        };
        let minlen = self.lengths.iter().position(|&v| v > 0).unwrap_or(0);
        let maxlen = self.lengths.len().saturating_sub(1);
        let length = label(minlen, maxlen);
        let mut totals = [0u64; 6];
        for b in &self.bases {
            for (a, b) in totals.iter_mut().zip(b) {
                *a += b;
            }
        }
        let called: u64 = totals[..4].iter().sum();
        let gc = ((totals[0] + totals[3]) * 100)
            .checked_div(called)
            .unwrap_or(0);
        let basic = format!(
            "#Measure\tValue\nFilename\t{}\nFile type\t{}\nEncoding\t{enc}\nTotal Sequences\t{}\nTotal Bases\t{}\nSequences flagged as poor quality\t0\nSequence length\t{length}\n%GC\t{gc}\n",
            name.replacen("stdin:", "", 1),
            if self.count == 0 {
                "null"
            } else if self.colorspace {
                "Colorspace converted to bases"
            } else {
                "Conventional base calls"
            },
            self.count,
            format_length(self.total_bases)
        );
        report.module("Basic Statistics", 0, &basic);
        let quality_groups = groups(self.quals.len());
        if !self.quals.is_empty() {
            let mut body = "#Base\tMean\tMedian\tLower Quartile\tUpper Quartile\t10th Percentile\t90th Percentile\n".to_owned();
            let mut status = 0;
            for &(a, b) in &quality_groups {
                let mean = group_mean(&self.quals, a, b, offset);
                let pct = |p| {
                    let mut sum = 0.0;
                    let mut count = 0;
                    for q in &self.quals[a - 1..b] {
                        if q.total > 100 {
                            sum += q.percentile(offset, p);
                            count += 1;
                        }
                    }
                    if count > 0 {
                        sum / count as f64
                    } else {
                        f64::NAN
                    }
                };
                let median = pct(50);
                let lower = pct(25);
                // Configuration/limits.txt: strict lower/median comparisons.
                if !lower.is_nan() {
                    status = status.max(if lower < 5.0 || median < 20.0 {
                        2
                    } else if lower < 10.0 || median < 25.0 {
                        1
                    } else {
                        0
                    });
                }
                write!(body, "{}", label(a, b)).unwrap();
                for v in [mean, median, lower, pct(75), pct(10), pct(90)] {
                    write!(body, "\t{}", java(v)).unwrap();
                }
                body.push('\n');
            }
            report.module("Per base sequence quality", status, &body);
        }
        if !self.tile_ignore && self.tile_length > 0 {
            let tile_offset = encoding(
                self.tiles
                    .values()
                    .flatten()
                    .map(Quality::min)
                    .min()
                    .unwrap_or(126),
            )?
            .0;
            let g = groups(self.tile_length);
            let mut means: Vec<_> = self
                .tiles
                .values()
                .map(|q| {
                    g.iter()
                        .map(|&(a, b)| group_mean(q, a, b, tile_offset))
                        .collect::<Vec<_>>()
                })
                .collect();
            let mut body = "#Tile\tBase\tMean\n".to_owned();
            let mut max = 0.0f64;
            for i in 0..g.len() {
                let mut sum = 0.0;
                for m in &means {
                    sum += m[i];
                }
                sum /= means.len() as f64;
                for m in &mut means {
                    m[i] -= sum;
                    if m[i].abs() > max {
                        max = m[i].abs();
                    }
                }
            }
            for ((tile, _), m) in self.tiles.iter().zip(means) {
                for ((a, b), v) in g.iter().zip(m) {
                    writeln!(body, "{tile}\t{}\t{}", label(*a, *b), java(v)).unwrap();
                }
            }
            report.module("Per tile sequence quality", above(max, 5.0, 10.0), &body);
        }
        if let (Some((&lo, _)), Some((&hi, _))) = (
            self.averages.first_key_value(),
            self.averages.last_key_value(),
        ) {
            let mut body = "#Quality\tCount\n".to_owned();
            let mut best = 0;
            let mut mode = 0;
            for q in lo..=hi {
                let n = *self.averages.get(&q).unwrap_or(&0);
                if n > best {
                    best = n;
                    mode = q - offset;
                }
                writeln!(body, "{}\t{}", q - offset, java(n as f64)).unwrap();
            }
            report.module(
                "Per sequence quality scores",
                if mode <= 20 {
                    2
                } else if mode <= 27 {
                    1
                } else {
                    0
                },
                &body,
            );
        }
        let mut body = "#Base\tG\tA\tT\tC\n".to_owned();
        let mut ns = "#Base\tN-Count\n".to_owned();
        let mut status = 0;
        let mut nstatus = 0;
        for (a, b) in groups(self.bases.len()) {
            let mut counts = [0u64; 6];
            for c in &self.bases[a - 1..b] {
                for (d, v) in counts.iter_mut().zip(c) {
                    *d += v;
                }
            }
            let called: u64 = counts[..4].iter().sum();
            let pct = counts[..4]
                .iter()
                .map(|&v| (v as f64 / called as f64) * 100.0)
                .collect::<Vec<_>>();
            for diff in [(pct[0] - pct[3]).abs(), (pct[1] - pct[2]).abs()] {
                status = status.max(above(diff, 10.0, 20.0));
            }
            write!(body, "{}", label(a, b)).unwrap();
            for p in pct {
                write!(body, "\t{}", java(p)).unwrap();
            }
            body.push('\n');
            let n = 100.0 * (counts[4] as f64 / counts.iter().sum::<u64>() as f64);
            nstatus = nstatus.max(above(n, 5.0, 20.0));
            writeln!(ns, "{}\t{}", label(a, b), java(n)).unwrap();
        }
        report.module("Per base sequence content", status, &body);
        let (body, status) = self.gc.render();
        report.module("Per sequence GC content", status, &body);
        report.module("Per base N content", nstatus, &ns);
        report.module(
            "Sequence Length Distribution",
            if self.lengths.first().copied().unwrap_or(0) > 0 {
                2
            } else if self.lengths.iter().filter(|&&n| n > 0).count() > 1 {
                1
            } else {
                0
            },
            &distribution::lengths(&self.lengths),
        );
        let (dup, status, overrep, overstatus) = self.dup.render(self.count);
        report.module("Sequence Duplication Levels", status, &dup);
        report.module("Overrepresented sequences", overstatus, &overrep);
        let mut body = String::new();
        let mut status = 0;
        if self.longest >= 12 {
            body.push_str("#Position");
            for (name, _) in ADAPTERS {
                write!(body, "\t{name}").unwrap();
            }
            body.push('\n');
            // Each position counts the adapters that start there or before.
            let mut adapters = self.adapter_starts;
            for i in 1..adapters.len() {
                for a in 0..ADAPTERS.len() {
                    adapters[i][a] += adapters[i - 1][a];
                }
            }
            for (a, b) in groups(adapters.len()) {
                write!(body, "{}", label(a, b)).unwrap();
                for adapter in 0..ADAPTERS.len() {
                    let mut total = 0.0;
                    for counts in &adapters[a - 1..b] {
                        total += (counts[adapter] as f64 * 100.0) / self.count as f64;
                    }
                    total /= (b - a + 1) as f64;
                    status = status.max(above(total, 5.0, 10.0));
                    write!(body, "\t{}", java(total)).unwrap();
                }
                body.push('\n');
            }
        } else {
            status = 1;
        }
        report.module("Adapter Content", status, &body);
        Ok([report.data, report.summary])
    }
}
fn group_mean(q: &[Quality], a: usize, b: usize, offset: usize) -> f64 {
    let mut sum = 0.0;
    let mut n = 0;
    for q in &q[a - 1..b] {
        if q.total > 0 {
            sum += q.mean(offset);
            n += 1;
        }
    }
    if n > 0 { sum / n as f64 } else { 0.0 }
}
fn above(v: f64, warn: f64, fail: f64) -> u8 {
    if v > fail {
        2
    } else if v > warn {
        1
    } else {
        0
    }
}
fn label(a: usize, b: usize) -> String {
    if a == b {
        a.to_string()
    } else {
        format!("{a}-{b}")
    }
}
fn groups(n: usize) -> Vec<(usize, usize)> {
    let mut interval = 1;
    if n > 75 {
        let mut multiplier = 1;
        'outer: loop {
            for base in [2, 5, 10] {
                interval = base * multiplier;
                if 9 + (n - 9).div_ceil(interval) < 75 {
                    break 'outer;
                }
            }
            multiplier *= 10;
        }
    }
    let mut out = Vec::new();
    let mut a = 1;
    while a <= n {
        let b = if a < 10 {
            a
        } else if a == 10 && interval > 10 {
            interval - 1
        } else {
            a + interval - 1
        };
        let b = b.min(n);
        out.push((a, b));
        a = b + 1;
    }
    out
}
fn format_length(n: u64) -> String {
    let (scale, unit) = if n >= 1_000_000_000 {
        (1e9, "Gbp")
    } else if n >= 1_000_000 {
        (1e6, "Mbp")
    } else if n >= 1000 {
        (1e3, "kbp")
    } else {
        (1.0, "bp")
    };
    let raw = java(n as f64 / scale);
    let dot = raw.find('.').unwrap_or(raw.len() - 1);
    let end = if raw.as_bytes().get(dot + 1).is_some_and(|&c| c != b'0') {
        dot + 2
    } else {
        dot
    };
    format!("{} {unit}", &raw[..end])
}
struct Report<'a> {
    data: String,
    summary: String,
    name: &'a str,
}
impl Report<'_> {
    fn module(&mut self, name: &str, status: u8, body: &str) {
        let status = ["pass", "warn", "fail"][status as usize];
        writeln!(self.data, ">>{name}\t{status}").unwrap();
        self.data.push_str(body);
        self.data.push_str(">>END_MODULE\n");
        writeln!(
            self.summary,
            "{}\t{name}\t{}",
            status.to_uppercase(),
            self.name
        )
        .unwrap();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn sparse_qualities_and_encoding_are_inferred_from_characters() {
        // PerBaseQualityScores excludes positions with <=100 observations
        // from percentiles, but still reports their means.
        let record = b"@r\nACGT\n+\n!!!!\n";
        let [data, summary] = reports(record.as_slice(), "staged.gz").unwrap();
        assert!(data.contains("1\t0.0\tNaN\tNaN\tNaN\tNaN\tNaN\n"));
        assert!(summary.starts_with("PASS\tBasic Statistics\tstaged.gz\n"));
        assert!(!data.contains(">>Per tile"));
        assert!(!data.contains(">>Kmer"));
        let mut reads = Vec::new();
        for _ in 0..101 {
            reads.extend_from_slice(record);
        }
        let [data, _] = reports(reads.as_slice(), "x").unwrap();
        assert!(data.contains(">>Per base sequence quality\tfail\n"));
        assert!(data.contains("1\t0.0\t0.0\t0.0\t0.0\t0.0\t0.0\n"));
        assert_eq!(encoding(64).unwrap(), (64, "Illumina 1.5"));
        assert_eq!(encoding(65).unwrap(), (64, "Illumina 1.3"));
        assert!(reports(b"@r\nA\n+\n".as_slice(), "x").is_err());
    }
    #[test]
    fn linear_bins_have_first_nine_and_fewer_than_75_groups() {
        assert_eq!(groups(75).len(), 75);
        assert_eq!(&groups(151)[8..11], [(9, 9), (10, 14), (15, 19)]);
        assert_eq!(groups(151).last(), Some(&(150, 151)));
        assert_eq!(&groups(1001)[8..11], [(9, 9), (10, 19), (20, 39)]);
    }
    #[test]
    fn batches_give_the_same_report_as_one_stream() {
        let adapter = ADAPTERS[0].1;
        let mixed = (0..12_000usize).map(|i| {
            // Reads of 12 bases come first: FastQC ignores their adapters.
            let len = if i < 50 { 12 } else { 8 + i * 7 % 120 };
            let mut seq: Vec<u8> = (0..len).map(|j| b"ACGTacgtN"[(i * 31 + j * j) % 9]).collect();
            if i % 3 == 0 && len >= 12 {
                let at = i % (len - 11);
                seq[at..at + 12].copy_from_slice(adapter);
            }
            seq
        });
        let colors = (0..300usize).map(|i| {
            let colors = (0..20).map(|j| b"0123."[(i * 7 + j * j) % 5]);
            std::iter::once(b'T').chain(colors).collect()
        });
        for seqs in [mixed.collect::<Vec<_>>(), colors.collect(), Vec::new()] {
            let records: Vec<_> = seqs
                .iter()
                .enumerate()
                .map(|(i, seq)| {
                    let id = format!("@a:1:f:1:{}:2:{i}", 1101 + i / 500).into_bytes();
                    let qual = (0..seq.len()).map(|j| b'#' + ((i + j * 5) % 40) as u8);
                    (id, seq, qual.collect::<Vec<_>>())
                })
                .collect();
            let mut file = Vec::new();
            for (id, seq, qual) in &records {
                file.extend([id, *seq, &b"+".to_vec(), qual].map(|l| [l, &b"\n"[..]].concat()).concat());
            }
            let expected = reports(file.as_slice(), "x").unwrap();
            assert!(records.is_empty() || expected[0].contains(">>Adapter Content"));
            for size in [1, 7, 60, 4096] {
                let mut report = Accumulator::default();
                for batch in records.chunks(size) {
                    let batch = || batch.iter().map(|(id, seq, qual)| (&id[..], &seq[..], &qual[..]));
                    report.add(batch(), Counts::of(batch()).unwrap()).unwrap();
                    report.add([], Counts::default()).unwrap();
                }
                assert!(report.stats.render("x").unwrap() == expected, "batches of {size}");
            }
        }
        assert!(Counts::of([(&b"@r"[..], &b"A"[..], &b" "[..])]).is_err());
    }
    #[test]
    fn tile_sampling_uses_first_10000_then_each_tenth() {
        let mut s = Stats::default();
        for _ in 0..10000 {
            s.add_tile(b"@a:1:f:1:1101:2:3", b"!!");
        }
        for _ in 0..9 {
            s.add_tile(b"@a:1:f:1:1102:2:3", b"II");
        }
        assert!(!s.tiles.contains_key(&1102));
        s.add_tile(b"@a:1:f:1:1102:2:3", b"II");
        assert_eq!(s.tiles[&1102][0].total, 1);
        for _ in 0..10 {
            s.add_tile(b"@invalid", b"II");
        }
        assert!(s.tile_ignore);
    }
}
