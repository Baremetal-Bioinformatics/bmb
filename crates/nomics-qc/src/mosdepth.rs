//! mosdepth 0.3.14's BED/window reports. Source ledger: docs/spec/qc-mosdepth.md.
pub mod csi;
use nomics_io::bam::{self, RecordView};
use nomics_io::bgzf::{BgzfWriter, ParallelBgzfReader, Profile};
use nomics_io::deflate::FastDeflater;
use nomics_mem::HostArray;
use std::collections::{HashMap, VecDeque};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

static TEMP_SEQ: AtomicU64 = AtomicU64::new(0);

fn invalid(s: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, s)
}
fn path(prefix: &Path, suffix: &str) -> PathBuf {
    let mut s = prefix.as_os_str().to_owned();
    s.push(suffix);
    PathBuf::from(s)
}
fn remove_if_exists(p: &Path) -> io::Result<()> {
    match fs::remove_file(p) {
        Ok(()) => Ok(()),
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(()),
        Err(e) => Err(e),
    }
}
type BedWriter = BgzfWriter<BufWriter<File>, FastDeflater>;
fn writer(dest: &Path) -> io::Result<BedWriter> {
    Ok(BgzfWriter::new(
        BufWriter::new(File::create(dest)?),
        FastDeflater::default(),
        Profile {
            block_payload: 65_280,
        },
    ))
}
#[derive(Debug)]
struct Region {
    start: usize,
    stop: usize,
    name: String,
}
fn bed_integer(s: &str) -> io::Result<i64> {
    let digits = s.strip_prefix(['+', '-']).unwrap_or(s);
    if !digits.as_bytes().first().is_some_and(u8::is_ascii_digit)
        || !digits.bytes().all(|c| c.is_ascii_digit() || c == b'_')
    {
        return Err(invalid("invalid BED integer"));
    }
    s.replace('_', "")
        .parse()
        .map_err(|_| invalid("BED integer outside signed 64-bit range"))
}
fn bed(file: &Path) -> io::Result<HashMap<String, Vec<Region>>> {
    let mut magic = [0; 2];
    let n = File::open(file)?.read(&mut magic)?;
    let r: Box<dyn BufRead> = if n == 2 && magic == [31, 139] {
        Box::new(BufReader::new(nomics_io::gzip::GzReader::open(file)?))
    } else {
        Box::new(BufReader::new(File::open(file)?))
    };
    let mut regions: HashMap<String, Vec<Region>> = HashMap::new();
    for line in r.lines() {
        let line = line?;
        // hts_getline's >0 loop terminates at an empty line.
        if line.is_empty() {
            break;
        }
        if line.starts_with('#') || line.starts_with("track ") {
            continue;
        }
        let f: Vec<_> = line.splitn(6, '\t').collect();
        if f.len() < 3 {
            eprintln!("mosdepth: skipping bad BED line: {line}");
            continue;
        }
        let start = bed_integer(f[1])?;
        let stop = bed_integer(f[2])?;
        if start > stop {
            return Err(invalid("BED start > end"));
        }
        regions.entry(f[0].into()).or_default().push(Region {
            start: start as u32 as usize,
            stop: stop as u32 as usize,
            name: f
                .get(3)
                .unwrap_or(&"")
                .trim_matches(|c| matches!(c, ' ' | '\t' | '\n' | '\r' | '\u{b}' | '\u{c}'))
                .into(),
        });
    }
    for regions in regions.values_mut() {
        regions.sort_by_key(|r| r.start);
    }
    Ok(regions)
}
#[derive(Clone, Copy)]
struct Stats {
    length: u64,
    bases: u64,
    min: u32,
    max: u32,
}
impl Default for Stats {
    fn default() -> Self {
        Self {
            length: 0,
            bases: 0,
            min: u32::MAX,
            max: 0,
        }
    }
}
impl Stats {
    fn add(&mut self, values: &[u32]) {
        for &d in values {
            self.length += 1;
            self.bases = self.bases.wrapping_add((d as i32) as u64);
            self.min = self.min.min(d);
            self.max = self.max.max(d);
        }
    }
    fn merge(&mut self, other: Self) {
        self.length += other.length;
        self.bases = self.bases.wrapping_add(other.bases);
        self.min = self.min.min(other.min);
        self.max = self.max.max(other.max);
    }
    fn write(self, name: &str, w: &mut impl Write) -> io::Result<()> {
        let mean = if self.length > 0 {
            self.bases as f64 / self.length as f64
        } else {
            0.0
        };
        writeln!(
            w,
            "{name}\t{}\t{}\t{mean:.2}\t{}\t{}",
            self.length,
            self.bases,
            if self.min == u32::MAX { 0 } else { self.min },
            self.max
        )
    }
}
fn increment(hist: &mut Vec<u64>, values: &[u32]) {
    for &d in values {
        // Nim first clamps >400000, then ignores signed-negative coverage.
        let d = d as i32;
        let d = if d > 400_000 { 399_990 } else { d };
        if d < 0 {
            continue;
        }
        let d = d as usize;
        if d >= hist.len() - 1 {
            hist.resize(d + 10, 0);
        }
        hist[d] += 1;
    }
}
fn distribution(name: &str, hist: &[u64], w: &mut impl Write) -> io::Result<()> {
    let sum: u64 = hist.iter().sum();
    if sum == 0 {
        return Ok(());
    }
    let mut cum = 0.0;
    for i in (0..hist.len()).rev() {
        let v = hist[i];
        if i > 300 && v == 0 {
            continue;
        }
        cum += v as f64 / sum as f64;
        if cum < 8e-5 {
            continue;
        }
        writeln!(w, "{name}\t{i}\t{cum:.2}")?;
    }
    Ok(())
}
fn sum_into(total: &mut Vec<u64>, hist: &[u64]) {
    if total.len() < hist.len() {
        total.resize(hist.len(), 0);
    }
    for (a, b) in total.iter_mut().zip(hist) {
        *a += b;
    }
}

#[derive(Clone)]
struct Mate {
    pos: usize,
    stop: usize,
    cigar: Vec<u32>,
}
fn segments(cigar: impl IntoIterator<Item = u32>, start: usize) -> Vec<(usize, usize)> {
    let mut intervals: Vec<(usize, usize)> = Vec::new();
    let mut pos = start;
    for c in cigar {
        let len = (c >> 4) as usize;
        match c & 15 {
            0 | 7 | 8 => {
                if let Some(last) = intervals.last_mut()
                    && last.1 == pos
                {
                    last.1 += len;
                } else {
                    intervals.push((pos, pos + len));
                }
                pos += len;
            }
            2 | 3 => pos += len,
            _ => {}
        }
    }
    intervals
}
fn change(arr: &mut [u32], start: usize, stop: usize, subtract: bool) -> io::Result<()> {
    if start >= arr.len() || stop >= arr.len() {
        return Err(invalid("alignment extends outside chromosome depth array"));
    }
    let v = if subtract { u32::MAX } else { 1 };
    arr[start] = arr[start].wrapping_add(v);
    arr[stop] = arr[stop].wrapping_sub(v);
    Ok(())
}
// htslib expands a soft-clip placeholder from CG:B:I/i before mosdepth
// sees it. Keep this local to QC; the raw BAM codec stays lossless.
fn decoded_cigar(rec: RecordView<'_>) -> io::Result<Vec<u32>> {
    let cigar: Vec<_> = rec.cigar().collect();
    if cigar.first().copied() != Some(((rec.len() as u32) << 4) | 4) {
        return Ok(cigar);
    }
    let mut aux = rec.aux().ok_or_else(|| invalid("truncated BAM sequence"))?;
    while aux.len() >= 3 {
        let ty = aux[2];
        let body = &aux[3..];
        let len = bam::aux_value_len(ty, body).ok_or_else(|| invalid("invalid BAM aux tag"))?;
        if len > body.len() {
            return Err(invalid("truncated BAM aux tag"));
        }
        if aux[..2] == *b"CG" && ty == b'B' && matches!(body[0], b'I' | b'i') {
            let n = u32::from_le_bytes(body[1..5].try_into().unwrap()) as usize;
            if n >= cigar.len() && n < 1 << 29 {
                return Ok(body[5..len]
                    .as_chunks::<4>()
                    .0
                    .iter()
                    .map(|b| u32::from_le_bytes(*b))
                    .collect());
            }
            return Ok(cigar);
        }
        aux = &body[len..];
    }
    Ok(cigar)
}
fn add_read(
    arr: &mut [u32],
    rec: RecordView<'_>,
    seen: &mut HashMap<Vec<u8>, Mate>,
    fast: bool,
) -> io::Result<()> {
    let start = rec.pos() as usize;
    let cigar = decoded_cigar(rec)?;
    let stop = start + bam::reference_length(&cigar).max(1) as usize;
    if !fast && rec.flag() & 2 != 0 && rec.flag() & 2048 == 0 {
        let mpos = rec.mate_pos();
        if rec.ref_id() == rec.mate_ref_id()
            && stop as i64 > i64::from(mpos)
            && (rec.pos() < mpos || (rec.pos() == mpos && !seen.contains_key(rec.read_name())))
        {
            seen.insert(
                rec.read_name().to_vec(),
                Mate {
                    pos: start,
                    stop,
                    cigar: cigar.clone(),
                },
            );
        } else if let Some(mate) = seen.remove(rec.read_name()) {
            // Upstream's single-CIGAR shortcut does not test the opcode or
            // use min(mate.stop, rec.stop), including for contained mates.
            if cigar.len() == 1 && mate.cigar.len() == 1 {
                change(arr, start, mate.stop, true)?;
            } else {
                let a = segments(cigar.iter().copied(), start);
                let b = segments(mate.cigar, mate.pos);
                for &(s, e) in &a {
                    for &(ms, me) in &b {
                        let lo = s.max(ms);
                        let hi = e.min(me);
                        if lo < hi {
                            change(arr, lo, hi, true)?;
                        }
                    }
                }
            }
        }
    }
    if fast {
        change(arr, start, stop, false)?;
    } else {
        for (s, e) in segments(cigar, start) {
            change(arr, s, e, false)?;
        }
    }
    Ok(())
}

/// Streaming accumulator for mosdepth 0.3.14's BED/window reports.
///
/// Records must arrive in coordinate order (matching [`run`]). Every output
/// (`global.dist.txt`, `region.dist.txt`, `summary.txt`, `regions.bed.gz`,
/// optional `per-base.bed.gz`, and their `.csi` indices) is staged to sibling
/// temp files and atomically renamed into place on [`Mosdepth::finish`], so a
/// mid-stream error never leaves partial BEDs paired with stale `.csi` indices.
pub struct Mosdepth {
    prefix: PathBuf,
    temp_tag: String,
    staged: VecDeque<(PathBuf, PathBuf)>,
    targets: Vec<(String, usize)>,
    levels: u32,
    window: Option<usize>,
    regions: Option<HashMap<String, Vec<Region>>>,
    no_per_base: bool,
    fast_mode: bool,
    base: Option<BedWriter>,
    region: Option<BedWriter>,
    summary: Option<BufWriter<File>>,
    global_dist: Option<BufWriter<File>>,
    region_dist: Option<BufWriter<File>>,
    global: Stats,
    global_region: Stats,
    ghist: Vec<u64>,
    rhist: Vec<u64>,
    chist: Vec<u64>,
    crhist: Vec<u64>,
    cur_tid: usize,
    cur_skipped: bool,
    found: bool,
    arr: Option<HostArray<u32>>,
    seen: HashMap<Vec<u8>, Mate>,
    finished_placed: bool,
}

impl Drop for Mosdepth {
    fn drop(&mut self) {
        self.base = None;
        self.region = None;
        self.summary = None;
        self.global_dist = None;
        self.region_dist = None;
        for (tmp, _) in self.staged.drain(..) {
            let _ = fs::remove_file(tmp);
        }
    }
}

impl Mosdepth {
    fn stage_path(
        prefix: &Path,
        suffix: &str,
        temp_tag: &str,
        staged: &mut VecDeque<(PathBuf, PathBuf)>,
    ) -> PathBuf {
        let final_path = path(prefix, suffix);
        let tmp = path(&final_path, temp_tag);
        staged.push_back((tmp.clone(), final_path));
        tmp
    }

    /// Start a streaming mosdepth run for a BAM with `header`. `by` is a
    /// positive integer window size or a BED filename.
    pub fn new(
        header: &bam::Header,
        prefix: &Path,
        by: &str,
        no_per_base: bool,
        fast_mode: bool,
    ) -> io::Result<Self> {
        let window = if !by.is_empty() && by.bytes().all(|c| c.is_ascii_digit()) {
            Some(by.parse::<i64>().map_err(|_| invalid("invalid window"))? as u32 as usize)
        } else {
            None
        };
        if window == Some(0) {
            return Err(invalid("window must be positive"));
        }
        let regions = if window.is_none() {
            Some(bed(Path::new(by))?)
        } else {
            None
        };
        let targets = header
            .refs
            .iter()
            .map(|r| {
                let name = std::str::from_utf8(&r.name)
                    .map_err(|_| invalid("non-UTF8 chromosome name"))?
                    .to_owned();
                Ok((name, r.len as usize))
            })
            .collect::<io::Result<Vec<_>>>()?;
        if let Some(parent) = prefix.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent)?;
        }
        let max_len = header.refs.iter().map(|r| r.len).max().unwrap_or(0);
        let mut levels = 0;
        while u64::from(max_len) > 1u64 << (14 + 3 * levels) {
            levels += 1;
        }
        let seq = TEMP_SEQ.fetch_add(1, Ordering::Relaxed);
        let temp_tag = format!(".tmp.{}.{seq}", std::process::id());
        let cur_skipped = targets
            .first()
            .is_some_and(|(name, _)| Self::is_skipped(no_per_base, &regions, name));
        let mut acc = Self {
            prefix: prefix.to_path_buf(),
            temp_tag,
            staged: VecDeque::new(),
            targets,
            levels,
            window,
            regions,
            no_per_base,
            fast_mode,
            base: None,
            region: None,
            summary: None,
            global_dist: None,
            region_dist: None,
            global: Stats::default(),
            global_region: Stats::default(),
            ghist: vec![0; 512],
            rhist: vec![0; 512],
            chist: vec![0; 512],
            crhist: vec![0; 512],
            cur_tid: 0,
            cur_skipped,
            found: false,
            arr: None,
            seen: HashMap::new(),
            finished_placed: false,
        };
        // Stage `.txt` summaries first, then `.bed.gz` files, then `.csi` indices
        // (in `finish_staging`) so FIFO publish always renames every BED before its CSI.
        let tmp = Self::stage_path(
            &acc.prefix,
            ".mosdepth.summary.txt",
            &acc.temp_tag,
            &mut acc.staged,
        );
        let mut summary = BufWriter::new(File::create(&tmp)?);
        writeln!(summary, "chrom\tlength\tbases\tmean\tmin\tmax")?;
        acc.summary = Some(summary);
        let tmp = Self::stage_path(
            &acc.prefix,
            ".mosdepth.global.dist.txt",
            &acc.temp_tag,
            &mut acc.staged,
        );
        acc.global_dist = Some(BufWriter::new(File::create(&tmp)?));
        let tmp = Self::stage_path(
            &acc.prefix,
            ".mosdepth.region.dist.txt",
            &acc.temp_tag,
            &mut acc.staged,
        );
        acc.region_dist = Some(BufWriter::new(File::create(&tmp)?));
        let tmp = Self::stage_path(&acc.prefix, ".regions.bed.gz", &acc.temp_tag, &mut acc.staged);
        acc.region = Some(writer(&tmp)?);
        if !no_per_base {
            let tmp = Self::stage_path(
                &acc.prefix,
                ".per-base.bed.gz",
                &acc.temp_tag,
                &mut acc.staged,
            );
            acc.base = Some(writer(&tmp)?);
        }
        Ok(acc)
    }

    fn is_skipped(
        no_per_base: bool,
        regions: &Option<HashMap<String, Vec<Region>>>,
        name: &str,
    ) -> bool {
        no_per_base && regions.as_ref().is_some_and(|r| !r.contains_key(name))
    }

    fn flush_current(&mut self) -> io::Result<()> {
        let (name, len) = &self.targets[self.cur_tid];
        let len = *len;
        let found = self.found;
        let mut arr = self.arr.take();
        self.seen.clear();
        self.found = false;
        if self.cur_skipped {
            return Ok(());
        }
        if let Some(arr) = &mut arr {
            let mut depth = 0u32;
            for d in arr.iter_mut() {
                depth = depth.wrapping_add(*d);
                *d = depth;
            }
        }
        self.chist.fill(0);
        self.crhist.fill(0);
        let values = arr.as_deref().unwrap_or(&[]);
        let rs: Box<dyn Iterator<Item = Region>> = if let Some(size) = self.window {
            Box::new((0..len).step_by(size).map(move |start| Region {
                start,
                stop: (start + size).min(len),
                name: String::new(),
            }))
        } else {
            Box::new(
                self.regions
                    .as_mut()
                    .unwrap()
                    .remove(name.as_str())
                    .unwrap_or_default()
                    .into_iter(),
            )
        };
        let mut stat = Stats::default();
        for r in rs {
            let start = r.start.min(values.len());
            let stop = r.stop.min(values.len());
            let vals = if start <= stop {
                &values[start..stop]
            } else {
                &[]
            };
            let mut mean = 0.0;
            if found {
                let length = (r.stop - r.start) as f64;
                for &v in vals {
                    mean += (v as i32) as f64 / length;
                }
                stat.add(vals);
                if self.window.is_some() {
                    let bin = (mean.round() as usize).min(self.crhist.len() - 1);
                    self.crhist[bin] += 1;
                } else {
                    increment(&mut self.crhist, vals);
                }
            }
            let region_w = self.region.as_mut().unwrap();
            if r.name.is_empty() {
                writeln!(region_w, "{name}\t{}\t{}\t{mean:.2}", r.start, r.stop)?;
            } else {
                writeln!(
                    region_w,
                    "{name}\t{}\t{}\t{}\t{mean:.2}",
                    r.start, r.stop, r.name
                )?;
            }
        }
        if found {
            increment(&mut self.chist, &values[..len]);
            let mut cstat = Stats::default();
            cstat.add(&values[..len]);
            let summary = self.summary.as_mut().unwrap();
            cstat.write(name, summary)?;
            stat.write(&format!("{name}_region"), summary)?;
            self.global.merge(cstat);
            self.global_region.merge(stat);
        }
        distribution(name, &self.chist, self.global_dist.as_mut().unwrap())?;
        distribution(name, &self.crhist, self.region_dist.as_mut().unwrap())?;
        if found {
            sum_into(&mut self.ghist, &self.chist);
            sum_into(&mut self.rhist, &self.crhist);
        }
        if let Some(base) = &mut self.base {
            if !found {
                writeln!(base, "{name}\t0\t{len}\t0")?;
            } else {
                let mut start = 0;
                for i in 1..=len {
                    if i == len || values[i] != values[start] {
                        writeln!(base, "{name}\t{start}\t{i}\t{}", values[start])?;
                        start = i;
                    }
                }
            }
        }
        Ok(())
    }

    fn flush_through(&mut self, end_tid: usize) -> io::Result<()> {
        while self.cur_tid < end_tid {
            self.flush_current()?;
            self.cur_tid += 1;
            if let Some((name, _)) = self.targets.get(self.cur_tid) {
                self.cur_skipped = Self::is_skipped(self.no_per_base, &self.regions, name);
            }
        }
        Ok(())
    }

    /// Consume one raw BAM record (without its 4-byte `block_size`).
    pub fn add_raw_bam(&mut self, raw: &[u8]) -> io::Result<()> {
        if self.finished_placed {
            return Ok(());
        }
        let rec = RecordView::new(raw)?;
        let ref_id = rec.ref_id();
        if ref_id < 0 || ref_id as usize >= self.targets.len() {
            // Unplaced records are outside every indexed chromosome query.
            self.finished_placed = true;
            return self.flush_through(self.targets.len());
        }
        let tid = ref_id as usize;
        if tid < self.cur_tid {
            return Err(invalid("BAM chromosomes out of order"));
        }
        if tid > self.cur_tid {
            self.flush_through(tid)?;
        }
        let len = self.targets[tid].1;
        if !self.cur_skipped && rec.pos() >= 0 && (rec.pos() as usize) < len {
            if !self.found {
                self.arr = Some(HostArray::zeroed(len + 1)?);
                self.found = true;
            }
            if rec.flag() & 1796 == 0 {
                add_read(
                    self.arr.as_mut().unwrap(),
                    rec,
                    &mut self.seen,
                    self.fast_mode,
                )?;
            }
        }
        Ok(())
    }

    fn finish_staging(&mut self) -> io::Result<()> {
        self.flush_through(self.targets.len())?;
        for (name, rs) in self.regions.take().unwrap_or_default() {
            eprintln!(
                "mosdepth: BED chromosome {name} ({} regions) not found",
                rs.len()
            );
        }
        let mut summary = self.summary.take().unwrap();
        self.global.write("total", &mut summary)?;
        self.global_region.write("total_region", &mut summary)?;
        summary.flush()?;
        drop(summary);
        let mut global_dist = self.global_dist.take().unwrap();
        distribution("total", &self.ghist, &mut global_dist)?;
        global_dist.flush()?;
        drop(global_dist);
        let mut region_dist = self.region_dist.take().unwrap();
        distribution("total", &self.rhist, &mut region_dist)?;
        region_dist.flush()?;
        drop(region_dist);

        self.region.take().unwrap().finish()?;
        let regions_tmp = path(&path(&self.prefix, ".regions.bed.gz"), &self.temp_tag);
        let regions_csi_tmp = Self::stage_path(
            &self.prefix,
            ".regions.bed.gz.csi",
            &self.temp_tag,
            &mut self.staged,
        );
        csi::build(&regions_tmp, &regions_csi_tmp, self.levels)?;

        if let Some(base) = self.base.take() {
            base.finish()?;
            let base_tmp = path(&path(&self.prefix, ".per-base.bed.gz"), &self.temp_tag);
            let base_csi_tmp = Self::stage_path(
                &self.prefix,
                ".per-base.bed.gz.csi",
                &self.temp_tag,
                &mut self.staged,
            );
            csi::build(&base_tmp, &base_csi_tmp, self.levels)?;
        }
        Ok(())
    }

    fn publish_staged(
        &mut self,
        mut rename: impl FnMut(&Path, &Path) -> io::Result<()>,
    ) -> io::Result<()> {
        // Rename in FIFO order: `.txt`s, then `.bed.gz`s, then `.csi`s, so every
        // `.bed.gz` is atomically published strictly before its paired `.csi`.
        while let Some((tmp, dest)) = self.staged.pop_front() {
            if let Err(e) = rename(&tmp, &dest) {
                let _ = fs::remove_file(&tmp);
                return Err(e);
            }
        }
        // In WGS (`no_per_base`) mode, remove stale WES per-base outputs only
        // after all staged outputs have been published successfully.
        if self.no_per_base {
            remove_if_exists(&path(&self.prefix, ".per-base.bed.gz.csi"))?;
            remove_if_exists(&path(&self.prefix, ".per-base.bed.gz"))?;
        }
        Ok(())
    }

    /// Flush remaining chromosomes, write totals, close BGZF BEDs, build
    /// their `.csi` indices, and atomically publish all outputs.
    pub fn finish(mut self) -> io::Result<()> {
        self.finish_staging()?;
        self.publish_staged(|tmp, dest| fs::rename(tmp, dest))
    }
}

/// Emit the two sarek forms. `by` is an integer window or a BED filename.
/// BAM decoding uses nomics-io; no reference sequence is consulted.
pub fn run(
    bam_path: &Path,
    prefix: &Path,
    by: &str,
    no_per_base: bool,
    fast_mode: bool,
    threads: usize,
) -> io::Result<()> {
    let mut reader = ParallelBgzfReader::new(File::open(bam_path)?, threads);
    let header = bam::Header::read(&mut reader)?;
    let mut acc = Mosdepth::new(&header, prefix, by, no_per_base, fast_mode)?;
    let mut raw = Vec::new();
    while bam::read_raw_record(&mut reader, &mut raw)? {
        acc.add_raw_bam(&raw)?;
    }
    acc.finish()
}

#[cfg(test)]
mod tests {
    use super::*;
    fn record(pos: i32, mpos: i32, cigar: Vec<u32>, flag: u16) -> Vec<u8> {
        let r = bam::Record {
            ref_id: 0,
            pos,
            mapq: 0,
            flag,
            next_ref_id: 0,
            next_pos: mpos,
            tlen: 0,
            read_name: b"pair".to_vec(),
            cigar,
            seq: vec![],
            qual: vec![],
            tags: vec![],
        };
        let mut raw = Vec::new();
        r.encode(bam::BinRule::Sam, &mut raw).unwrap();
        raw
    }
    fn depth(mut d: Vec<u32>) -> Vec<u32> {
        let mut n = 0u32;
        for x in &mut d {
            n = n.wrapping_add(*x);
            *x = n;
        }
        d
    }
    #[test]
    fn cigar_and_overlap_rules() {
        // Insertion and clipping leave a continuous match; D/N create gaps.
        assert_eq!(
            segments(
                [
                    2 << 4,
                    (1 << 4) | 1,
                    3 << 4,
                    (2 << 4) | 2,
                    1 << 4,
                    (3 << 4) | 3,
                    (1 << 4) | 7,
                    (1 << 4) | 8
                ],
                0
            ),
            [(0, 5), (7, 8), (11, 13)]
        );
        let first = record(2, 5, vec![8 << 4], 2);
        let second = record(5, 2, vec![2 << 4], 2);
        let mut arr = vec![0; 13];
        let mut seen = HashMap::new();
        for r in [&first, &second] {
            add_read(&mut arr, RecordView::new(r).unwrap(), &mut seen, false).unwrap();
        }
        // The single-op shortcut subtracts through first.stop=10 even though
        // the contained second ends at 7. This upstream quirk must survive.
        assert_eq!(depth(arr), [0, 0, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0]);
        let mut arr = vec![0; 13];
        for r in [&first, &second] {
            add_read(
                &mut arr,
                RecordView::new(r).unwrap(),
                &mut HashMap::new(),
                true,
            )
            .unwrap();
        }
        assert_eq!(depth(arr), [0, 0, 1, 1, 1, 2, 2, 1, 1, 1, 0, 0, 0]);
        let first = record(1, 3, vec![2 << 4, (1 << 4) | 2, 3 << 4], 2);
        let second = record(3, 1, vec![4 << 4], 2);
        let mut arr = vec![0; 10];
        let mut seen = HashMap::new();
        for r in [&first, &second] {
            add_read(&mut arr, RecordView::new(r).unwrap(), &mut seen, false).unwrap();
        }
        assert_eq!(depth(arr), [0, 1, 1, 1, 1, 1, 1, 0, 0, 0]);
    }
    #[test]
    fn histogram_clamp_and_empty_stats() {
        let mut h = vec![0; 512];
        increment(&mut h, &[511, 512, 400_000, 400_001, u32::MAX]);
        assert_eq!(h[511], 1);
        assert_eq!(h[512], 1);
        assert_eq!(h[400_000], 1);
        assert_eq!(h[399_990], 1);
        assert_eq!(h.iter().sum::<u64>(), 4);
        let mut w = Vec::new();
        Stats::default().write("empty", &mut w).unwrap();
        assert_eq!(w, b"empty\t0\t0\t0.00\t0\t0\n");
        // No reads => no distribution row, including at zero depth.
        let mut w = Vec::new();
        distribution("empty", &[0; 512], &mut w).unwrap();
        assert!(w.is_empty());
    }
    #[test]
    fn bed_stable_sort_names_and_empty_line_termination() {
        let dir = std::env::temp_dir().join(format!("nomics-mosdepth-bed-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let p = dir.join("regions.bed");
        fs::write(&p,"track name=test\n#comment\nchrA\t7\t9\t last \nchrA\t2\t5\tone\nchrA\t2\t4\ttwo\textra\nchrB\t1\t1\n\nchrA\t0\t2\n").unwrap();
        let regions = bed(&p).unwrap();
        let a = &regions["chrA"];
        assert_eq!(
            a.iter()
                .map(|r| (r.start, r.stop, r.name.as_str()))
                .collect::<Vec<_>>(),
            [(2, 5, "one"), (2, 4, "two"), (7, 9, "last")]
        );
        assert_eq!(regions["chrB"][0].start, 1);
        fs::remove_dir_all(dir).unwrap();
    }
    #[test]
    fn absent_and_filtered_contigs_and_overlapping_targets() {
        use nomics_io::bgzf::{BgzfReader, Stored};
        let dir =
            std::env::temp_dir().join(format!("nomics-mosdepth-small-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let bam = dir.join("small.bam");
        let refs = ["A", "absent", "filtered"]
            .map(|s| bam::Reference {
                name: s.as_bytes().to_vec(),
                len: 10,
            })
            .to_vec();
        let mut w = BgzfWriter::new(
            File::create(&bam).unwrap(),
            Stored,
            Profile {
                block_payload: 65280,
            },
        );
        bam::Header { text: vec![], refs }.write(&mut w).unwrap();
        let a = record(2, -1, vec![4 << 4], 0);
        bam::write_raw_record(&mut w, &a).unwrap();
        let mut f = record(2, -1, vec![4 << 4], 1024);
        f[..4].copy_from_slice(&2i32.to_le_bytes());
        bam::write_raw_record(&mut w, &f).unwrap();
        w.finish().unwrap();
        let targets = dir.join("targets.bed");
        fs::write(&targets,"A\t4\t8\tlater\nA\t1\t5\tearlier\nabsent\t1\t8\tmissing\nfiltered\t0\t11\tfiltered\nunknown\t0\t3\n").unwrap();
        let prefix = dir.join("out");
        run(&bam, &prefix, targets.to_str().unwrap(), false, false, 1).unwrap();
        let summary = fs::read_to_string(path(&prefix, ".mosdepth.summary.txt")).unwrap();
        assert_eq!(
            summary,
            "chrom\tlength\tbases\tmean\tmin\tmax\nA\t10\t4\t0.40\t0\t1\nA_region\t8\t5\t0.62\t0\t1\nfiltered\t10\t0\t0.00\t0\t0\nfiltered_region\t11\t0\t0.00\t0\t0\ntotal\t20\t4\t0.20\t0\t1\ntotal_region\t19\t5\t0.26\t0\t1\n"
        );
        let mut text = String::new();
        BgzfReader::new(File::open(path(&prefix, ".regions.bed.gz")).unwrap())
            .read_to_string(&mut text)
            .unwrap();
        assert_eq!(
            text,
            "A\t1\t5\tearlier\t0.75\nA\t4\t8\tlater\t0.50\nabsent\t1\t8\tmissing\t0.00\nfiltered\t0\t11\tfiltered\t0.00\n"
        );
        let dist = fs::read_to_string(path(&prefix, ".mosdepth.global.dist.txt")).unwrap();
        assert!(!dist.contains("absent"));
        assert!(dist.contains("filtered\t0\t1.00\n"));
        let mut text = String::new();
        BgzfReader::new(File::open(path(&prefix, ".per-base.bed.gz")).unwrap())
            .read_to_string(&mut text)
            .unwrap();
        assert_eq!(
            text,
            "A\t0\t2\t0\nA\t2\t6\t1\nA\t6\t10\t0\nabsent\t0\t10\t0\nfiltered\t0\t10\t0\n"
        );
        fs::remove_dir_all(dir).unwrap();
    }
    #[test]
    fn long_cigar_placeholder_is_expanded_from_cg() {
        let r = bam::Record {
            ref_id: 0,
            pos: 1,
            mapq: 0,
            flag: 0,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"long".to_vec(),
            cigar: vec![(8 << 4) | 4, (6 << 4) | 3],
            seq: vec![b'A'; 8],
            qual: vec![30; 8],
            tags: vec![(
                *b"CG",
                bam::Value::Array(bam::ArrayValue::Int(
                    bam::IntType::U32,
                    vec![2 << 4, (2 << 4) | 1, 4 << 4],
                )),
            )],
        };
        let mut raw = Vec::new();
        r.encode(bam::BinRule::Sam, &mut raw).unwrap();
        let cigar = decoded_cigar(RecordView::new(&raw).unwrap()).unwrap();
        assert_eq!(cigar, [2 << 4, (2 << 4) | 1, 4 << 4]);
        assert_eq!(segments(cigar, 1), [(1, 7)]);
    }
    #[test]
    fn streaming_accumulator_matches_run_in_bed_and_window_modes_and_rejects_out_of_order() {
        use nomics_io::bgzf::Stored;
        let dir = std::env::temp_dir().join(format!(
            "nomics-mosdepth-stream-{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let bam = dir.join("in.bam");
        let header = bam::Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n".to_vec(),
            refs: ["chr1", "chr2", "chr3"]
                .map(|s| bam::Reference {
                    name: s.as_bytes().to_vec(),
                    len: 20,
                })
                .to_vec(),
        };
        let mut r1 = record(2, 5, vec![6 << 4], 2);
        let mut r2 = record(5, 2, vec![6 << 4], 2);
        let mut r3 = record(4, -1, vec![5 << 4], 0);
        r3[..4].copy_from_slice(&2i32.to_le_bytes()); // chr3 (skips chr2)
        let mut unplaced = record(-1, -1, vec![], 4);
        unplaced[..4].copy_from_slice(&(-1i32).to_le_bytes());
        let records = vec![r1.clone(), r2.clone(), r3.clone(), unplaced.clone()];
        let mut w = BgzfWriter::new(
            File::create(&bam).unwrap(),
            Stored,
            Profile {
                block_payload: 65280,
            },
        );
        header.write(&mut w).unwrap();
        for raw in &records {
            bam::write_raw_record(&mut w, raw).unwrap();
        }
        w.finish().unwrap();

        let targets = dir.join("targets.bed");
        fs::write(&targets, "chr1\t0\t12\tt1\nchr3\t2\t15\tt3\n").unwrap();

        // Exome (BED + per-base) and genome (window + no-per-base + fast-mode).
        for (tag, by, no_per_base, fast_mode, suffixes) in [
            (
                "wes",
                targets.to_str().unwrap(),
                false,
                false,
                &[
                    ".mosdepth.summary.txt",
                    ".mosdepth.global.dist.txt",
                    ".mosdepth.region.dist.txt",
                    ".regions.bed.gz",
                    ".regions.bed.gz.csi",
                    ".per-base.bed.gz",
                    ".per-base.bed.gz.csi",
                ][..],
            ),
            (
                "wgs",
                "5",
                true,
                true,
                &[
                    ".mosdepth.summary.txt",
                    ".mosdepth.global.dist.txt",
                    ".mosdepth.region.dist.txt",
                    ".regions.bed.gz",
                    ".regions.bed.gz.csi",
                ][..],
            ),
        ] {
            let file_prefix = dir.join(format!("file-{tag}"));
            let stream_prefix = dir.join(format!("stream-{tag}"));
            run(&bam, &file_prefix, by, no_per_base, fast_mode, 1).unwrap();
            let mut acc = Mosdepth::new(&header, &stream_prefix, by, no_per_base, fast_mode).unwrap();
            for raw in &records {
                acc.add_raw_bam(raw).unwrap();
            }
            acc.finish().unwrap();
            for suffix in suffixes {
                assert_eq!(
                    fs::read(path(&stream_prefix, suffix)).unwrap(),
                    fs::read(path(&file_prefix, suffix)).unwrap(),
                    "{tag}{suffix}"
                );
            }
        }

        // Out-of-order chromosomes fail immediately and clean up staged temp files.
        let ooo_prefix = dir.join("ooo");
        let mut acc = Mosdepth::new(&header, &ooo_prefix, "5", true, true).unwrap();
        acc.add_raw_bam(&r3).unwrap();
        r1[..4].copy_from_slice(&0i32.to_le_bytes());
        r2[..4].copy_from_slice(&0i32.to_le_bytes());
        assert!(acc.add_raw_bam(&r1).is_err());
        drop(acc);
        for entry in fs::read_dir(&dir).unwrap() {
            let name = entry.unwrap().file_name().to_string_lossy().into_owned();
            assert!(!name.starts_with("ooo"), "unexpected leftover file: {name}");
        }

        // Failing mid-stream on a rerun must preserve earlier published BED + CSI intact.
        let rerun_prefix = dir.join("rerun");
        run(&bam, &rerun_prefix, targets.to_str().unwrap(), false, false, 1).unwrap();
        let prev_regions = fs::read(path(&rerun_prefix, ".regions.bed.gz")).unwrap();
        let prev_csi = fs::read(path(&rerun_prefix, ".regions.bed.gz.csi")).unwrap();
        let prev_per_base = fs::read(path(&rerun_prefix, ".per-base.bed.gz")).unwrap();
        {
            let mut acc = Mosdepth::new(&header, &rerun_prefix, "5", true, true).unwrap();
            acc.add_raw_bam(&r3).unwrap();
            assert!(acc.add_raw_bam(&r1).is_err());
        }
        assert_eq!(fs::read(path(&rerun_prefix, ".regions.bed.gz")).unwrap(), prev_regions);
        assert_eq!(fs::read(path(&rerun_prefix, ".regions.bed.gz.csi")).unwrap(), prev_csi);
        assert_eq!(fs::read(path(&rerun_prefix, ".per-base.bed.gz")).unwrap(), prev_per_base);
        for entry in fs::read_dir(&dir).unwrap() {
            let name = entry.unwrap().file_name().to_string_lossy().into_owned();
            assert!(!name.contains(".tmp."), "leftover temp file: {name}");
        }

        // Succeeding in WGS mode into a directory with prior WES outputs removes stale per-base files.
        assert!(path(&rerun_prefix, ".per-base.bed.gz").exists());
        assert!(path(&rerun_prefix, ".per-base.bed.gz.csi").exists());
        run(&bam, &rerun_prefix, "5", true, true, 1).unwrap();
        assert!(!path(&rerun_prefix, ".per-base.bed.gz").exists());
        assert!(!path(&rerun_prefix, ".per-base.bed.gz.csi").exists());
        assert_eq!(
            fs::read(path(&rerun_prefix, ".regions.bed.gz")).unwrap(),
            fs::read(path(&dir.join("file-wgs"), ".regions.bed.gz")).unwrap()
        );
        assert_eq!(
            fs::read(path(&rerun_prefix, ".regions.bed.gz.csi")).unwrap(),
            fs::read(path(&dir.join("file-wgs"), ".regions.bed.gz.csi")).unwrap()
        );

        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn publish_order_is_bed_before_csi_and_failure_keeps_per_base() {
        let dir = std::env::temp_dir().join(format!(
            "nomics-mosdepth-publish-{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let header = bam::Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n".to_vec(),
            refs: vec![bam::Reference {
                name: b"chr1".to_vec(),
                len: 20,
            }],
        };
        let r1 = record(2, -1, vec![6 << 4], 0);
        let targets = dir.join("targets.bed");
        fs::write(&targets, "chr1\t0\t12\tt1\n").unwrap();
        let prefix = dir.join("sample");

        // 1. Verify WES publish order: `.txt`s, then `.bed.gz`s, then `.csi`s.
        let mut published = Vec::new();
        {
            let mut acc =
                Mosdepth::new(&header, &prefix, targets.to_str().unwrap(), false, false).unwrap();
            acc.add_raw_bam(&r1).unwrap();
            acc.finish_staging().unwrap();
            acc.publish_staged(|tmp, dest| {
                let name = dest
                    .file_name()
                    .unwrap()
                    .to_string_lossy()
                    .strip_prefix("sample")
                    .unwrap()
                    .to_owned();
                published.push(name);
                fs::rename(tmp, dest)
            })
            .unwrap();
        }
        assert_eq!(
            published,
            [
                ".mosdepth.summary.txt",
                ".mosdepth.global.dist.txt",
                ".mosdepth.region.dist.txt",
                ".regions.bed.gz",
                ".per-base.bed.gz",
                ".regions.bed.gz.csi",
                ".per-base.bed.gz.csi",
            ]
        );
        let pos = |suffix: &str| published.iter().position(|s| s == suffix).unwrap();
        assert!(pos(".regions.bed.gz") < pos(".regions.bed.gz.csi"));
        assert!(pos(".per-base.bed.gz") < pos(".per-base.bed.gz.csi"));

        // 2. If publishing `.regions.bed.gz` fails in WGS mode, neither `.regions.bed.gz.csi`
        //    nor the prior WES `.per-base.bed.gz{,.csi}` files are clobbered or removed, and
        //    no staged temp files leak.
        let prev_regions_csi = fs::read(path(&prefix, ".regions.bed.gz.csi")).unwrap();
        let prev_per_base = fs::read(path(&prefix, ".per-base.bed.gz")).unwrap();
        let prev_per_base_csi = fs::read(path(&prefix, ".per-base.bed.gz.csi")).unwrap();
        let regions_dest = path(&prefix, ".regions.bed.gz");
        fs::remove_file(&regions_dest).unwrap();
        fs::create_dir(&regions_dest).unwrap();

        let mut acc = Mosdepth::new(&header, &prefix, "5", true, true).unwrap();
        acc.add_raw_bam(&r1).unwrap();
        assert!(acc.finish().is_err());

        assert_eq!(
            fs::read(path(&prefix, ".regions.bed.gz.csi")).unwrap(),
            prev_regions_csi
        );
        assert_eq!(
            fs::read(path(&prefix, ".per-base.bed.gz")).unwrap(),
            prev_per_base
        );
        assert_eq!(
            fs::read(path(&prefix, ".per-base.bed.gz.csi")).unwrap(),
            prev_per_base_csi
        );
        for entry in fs::read_dir(&dir).unwrap() {
            let name = entry.unwrap().file_name().to_string_lossy().into_owned();
            assert!(!name.contains(".tmp."), "leftover temp file: {name}");
        }

        fs::remove_dir_all(dir).unwrap();
    }
}
