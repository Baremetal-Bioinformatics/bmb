//! Base quality score recalibration, equivalent to GATK 4.6.2.0
//! `BaseRecalibrator` + `ApplyBQSR` as run by sarek (one interval group, three
//! known-sites VCFs, default arguments). Section numbers (§) refer to
//! `docs/spec/bqsr.md`.
//!
//! Gates: `preprocessing/recal_table/*.recal.table` (bytes) and
//! `preprocessing/recalibrated/*.recal.bam` (records).

mod merge;
pub use merge::{CramMerge, add_samtools_pg};
mod reads;
mod stats;
mod tables;

use std::collections::{HashMap, VecDeque};
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
use std::sync::mpsc::sync_channel;
use std::time::{Duration, Instant};

use nomics_io::bam::{Header, IntType, RecordSet, aux_value_len, htsjdk_ordered_header};
use nomics_io::bamstream::{BamStream, Batch};
use nomics_io::fasta::Fasta;
use nomics_io::vcf::for_each_record;
use rayon::prelude::*;

use reads::{
    Read, clip_for_recalibration, context_keys, context_keys_into, cycle_key, is_regular_base,
    known_site_mask, snp_errors,
};
use tables::{Counts, N_QUAL, Recalibration, Tables, build_report, gathered_estimates};

fn invalid(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

const PRESERVE_QSCORES_LESS_THAN: u8 = 6;
const LOW_QUAL_TAIL: u8 = 2;

/// Sarek's interval scatter (§9): BaseRecalibrator and ApplyBQSR run once per
/// group, GatherBQSRReports combines the reports, and `samtools merge` joins
/// the BAMs. Both orders are Nextflow's task-completion order, recorded from
/// the reference run's command lines; they are indices into `groups`.
pub struct Scatter {
    pub groups: Vec<PathBuf>,
    pub gather_order: Vec<usize>,
    pub merge_order: Vec<usize>,
    /// samtools merge's `time(NULL)` seed for its @RG/@PG ID suffixes.
    pub merge_seed: i64,
}

pub struct Options {
    pub input: PathBuf,
    pub reference: PathBuf,
    pub known_sites: Vec<PathBuf>,
    /// The one interval group when `scatter` is `None`.
    pub intervals: PathBuf,
    pub scatter: Option<Scatter>,
    /// Binary cache of parsed known sites (created or refreshed as needed).
    pub known_sites_cache: Option<PathBuf>,
    pub output_table: PathBuf,
    /// ApplyBQSR output; `None` runs BaseRecalibrator only.
    pub output_bam: Option<PathBuf>,
    /// `@PG CL` of the `GATK ApplyBQSR` line; header metadata only.
    pub pg_command_line: String,
    pub threads: usize,
}

// ---------------------------------------------------------------------------
// Intervals and known sites

/// Merged 1-based closed intervals per contig, from a BED (§1.1).
struct Intervals(Vec<Vec<(i64, i64)>>);

impl Intervals {
    fn load(
        path: &Path,
        contig_index: &HashMap<&[u8], usize>,
        n_contigs: usize,
    ) -> io::Result<Intervals> {
        let mut per: Vec<Vec<(i64, i64)>> = vec![Vec::new(); n_contigs];
        for line in std::fs::read_to_string(path)?.lines() {
            if line.is_empty()
                || line.starts_with('#')
                || line.starts_with("track")
                || line.starts_with("browser")
            {
                continue;
            }
            let f: Vec<&str> = line.split('\t').collect();
            let parse = |s: &str| {
                s.trim()
                    .parse::<i64>()
                    .map_err(|_| invalid(format!("bad BED line: {line}")))
            };
            let (Some(&chrom), Some(a), Some(b)) = (f.first(), f.get(1), f.get(2)) else {
                return Err(invalid(format!("bad BED line: {line}")));
            };
            let c = *contig_index
                .get(chrom.as_bytes())
                .ok_or_else(|| invalid(format!("BED contig {chrom} not in BAM header")))?;
            per[c].push((parse(a)? + 1, parse(b)?));
        }
        for iv in &mut per {
            iv.sort_unstable();
            let mut merged: Vec<(i64, i64)> = Vec::with_capacity(iv.len());
            for &(a, b) in iv.iter() {
                match merged.last_mut() {
                    Some(last) if a <= last.1 + 1 => last.1 = last.1.max(b),
                    _ => merged.push((a, b)),
                }
            }
            *iv = merged;
        }
        Ok(Intervals(per))
    }

    fn overlaps(&self, contig: usize, start: i64, end: i64) -> bool {
        let iv = &self.0[contig];
        let i = iv.partition_point(|&(_, e)| e < start);
        i < iv.len() && iv[i].0 <= end
    }
}

/// Known-site extents (1-based closed, VCF `POS..POS+len(REF)-1` or `INFO/END`;
/// FILTER ignored), sorted by start per contig, duplicates removed (§2.2).
struct KnownSites {
    sites: Vec<Vec<(u32, u32)>>,
    max_len: Vec<u32>,
}

/// Cache format (little-endian): magic, contig count, then per contig its name,
/// site count and `(start, end)` pairs; validated by the source files' sizes and
/// mtimes and by the contig names. Known sites are static, and parsing dbSNP
/// takes ~37 s while reading this takes ~1 s.
const CACHE_MAGIC: &[u8; 8] = b"NKSITES1";

/// Write `bytes` to `path` through a temporary file of its own in the same
/// directory, synced before the rename. The cache is shared between runs, so
/// two runs building it at once must not write the same temporary file, and
/// a reader must never see a partly written cache.
fn publish_atomically(path: &Path, bytes: &[u8]) -> io::Result<()> {
    static SEQ: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    let name = path
        .file_name()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "cache path has no file name"))?;
    let mut tmp_name = name.to_os_string();
    tmp_name.push(format!(
        ".tmp.{}.{}",
        std::process::id(),
        SEQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
    ));
    let tmp = path.with_file_name(tmp_name);
    let written = (|| {
        let mut file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&tmp)?;
        file.write_all(bytes)?;
        file.sync_all()?;
        std::fs::rename(&tmp, path)
    })();
    if written.is_err() {
        let _ = std::fs::remove_file(&tmp);
    }
    written
}

fn cache_key(vcfs: &[PathBuf]) -> io::Result<String> {
    let mut key = String::new();
    for v in vcfs {
        let m = std::fs::metadata(v)?;
        let mtime = m
            .modified()?
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |d| d.as_nanos());
        key += &format!("{}\t{}\t{}\n", v.canonicalize()?.display(), m.len(), mtime);
    }
    Ok(key)
}

impl KnownSites {
    /// Load from `cache` if it matches the sources and contigs; otherwise parse
    /// the VCFs and (re)write the cache.
    fn load_cached(
        vcfs: &[PathBuf],
        cache: Option<&Path>,
        contigs: &[&[u8]],
        contig_index: &HashMap<&[u8], usize>,
        threads: usize,
    ) -> io::Result<KnownSites> {
        let key = cache_key(vcfs)?;
        if let Some(path) = cache
            && let Ok(bytes) = std::fs::read(path)
            && let Some(ks) = KnownSites::decode(&bytes, &key, contigs)
        {
            return Ok(ks);
        }
        let ks = KnownSites::load(vcfs, contig_index, contigs.len(), threads)?;
        if let Some(path) = cache {
            publish_atomically(path, &ks.encode(&key, contigs))?;
        }
        Ok(ks)
    }

    fn encode(&self, key: &str, contigs: &[&[u8]]) -> Vec<u8> {
        let mut out = CACHE_MAGIC.to_vec();
        out.extend_from_slice(&(key.len() as u64).to_le_bytes());
        out.extend_from_slice(key.as_bytes());
        out.extend_from_slice(&(contigs.len() as u64).to_le_bytes());
        for (name, sites) in contigs.iter().zip(&self.sites) {
            out.extend_from_slice(&(name.len() as u64).to_le_bytes());
            out.extend_from_slice(name);
            out.extend_from_slice(&(sites.len() as u64).to_le_bytes());
            for &(a, b) in sites {
                out.extend_from_slice(&a.to_le_bytes());
                out.extend_from_slice(&b.to_le_bytes());
            }
        }
        out
    }

    fn decode(bytes: &[u8], key: &str, contigs: &[&[u8]]) -> Option<KnownSites> {
        let mut at = 0usize;
        let mut take = |n: usize| -> Option<&[u8]> {
            let s = bytes.get(at..at + n)?;
            at += n;
            Some(s)
        };
        let u64_at = |s: &[u8]| u64::from_le_bytes(s.try_into().unwrap()) as usize;
        if take(8)? != CACHE_MAGIC {
            return None;
        }
        let klen = u64_at(take(8)?);
        if take(klen)? != key.as_bytes() || u64_at(take(8)?) != contigs.len() {
            return None;
        }
        let mut sites = Vec::with_capacity(contigs.len());
        for name in contigs {
            let nlen = u64_at(take(8)?);
            if take(nlen)? != *name {
                return None;
            }
            let n = u64_at(take(8)?);
            let raw = take(n.checked_mul(8)?)?;
            sites.push(
                raw.as_chunks::<8>()
                    .0
                    .iter()
                    .map(|c| {
                        (
                            u32::from_le_bytes([c[0], c[1], c[2], c[3]]),
                            u32::from_le_bytes([c[4], c[5], c[6], c[7]]),
                        )
                    })
                    .collect::<Vec<_>>(),
            );
        }
        let max_len = sites
            .iter()
            .map(|s: &Vec<(u32, u32)>| s.iter().map(|(a, b)| b - a).max().unwrap_or(0))
            .collect();
        Some(KnownSites { sites, max_len })
    }

    fn load(
        vcfs: &[PathBuf],
        contig_index: &HashMap<&[u8], usize>,
        n_contigs: usize,
        threads: usize,
    ) -> io::Result<KnownSites> {
        let mut sites: Vec<Vec<(u32, u32)>> = vec![Vec::new(); n_contigs];
        for vcf in vcfs {
            for_each_record(vcf, threads, &mut |r| {
                let Some(&c) = contig_index.get(r.chrom) else {
                    return Ok(());
                };
                let start = r.pos as u32;
                let end = if r.info.windows(4).any(|w| w == b"END=") {
                    r.info
                        .split(|&b| b == b';')
                        .find_map(|f| f.strip_prefix(b"END="))
                        .and_then(|v| std::str::from_utf8(v).ok()?.parse::<u32>().ok())
                        .unwrap_or(start + r.ref_allele.len() as u32 - 1)
                } else {
                    start + r.ref_allele.len() as u32 - 1
                };
                sites[c].push((start, end));
                Ok(())
            })?;
        }
        let mut max_len = vec![0u32; n_contigs];
        for (c, s) in sites.iter_mut().enumerate() {
            s.sort_unstable();
            s.dedup();
            max_len[c] = s.iter().map(|(a, b)| b - a).max().unwrap_or(0);
        }
        Ok(KnownSites { sites, max_len })
    }

    /// Sites overlapping `[start, end]` on `contig`.
    fn overlapping(
        &self,
        contig: usize,
        start: i64,
        end: i64,
    ) -> impl Iterator<Item = (i64, i64)> + '_ {
        let s = &self.sites[contig];
        let hi = s.partition_point(|&(a, _)| a as i64 <= end);
        let lo_start = start - self.max_len[contig] as i64;
        let lo = s.partition_point(|&(a, _)| (a as i64) < lo_start);
        s[lo..hi]
            .iter()
            .filter(move |&&(_, b)| b as i64 >= start)
            .map(|&(a, b)| (a as i64, b as i64))
    }
}

/// `@RG` identifiers (PU if present, else ID) in header order, and ID -> index (§3.1).
fn read_groups(header: &Header) -> (Vec<String>, HashMap<Vec<u8>, usize>) {
    let mut names = Vec::new();
    let mut by_id = HashMap::new();
    for line in String::from_utf8_lossy(&header.text)
        .lines()
        .filter(|l| l.starts_with("@RG"))
    {
        let field = |k: &str| {
            line.split('\t')
                .find_map(|f| f.strip_prefix(k))
                .map(str::to_owned)
        };
        let Some(id) = field("ID:") else { continue };
        let ident = field("PU:").unwrap_or_else(|| id.clone());
        let idx = match names.iter().position(|n| *n == ident) {
            Some(i) => i,
            None => {
                names.push(ident);
                names.len() - 1
            }
        };
        by_id.insert(id.into_bytes(), idx);
    }
    (names, by_id)
}

/// Run `f(k, range)` over record indices `[0, n)` split into contiguous
/// chunks, one per thread; `k < threads` is the chunk's index.
fn par_chunks<T: Send>(
    n: usize,
    threads: usize,
    f: impl Fn(usize, std::ops::Range<usize>) -> io::Result<T> + Sync,
) -> io::Result<Vec<T>> {
    let per = n.div_ceil(threads.max(1)).max(1);
    std::thread::scope(|scope| {
        let handles: Vec<_> = (0..n)
            .step_by(per)
            .enumerate()
            .map(|(k, s)| {
                scope.spawn({
                    let f = &f;
                    move || f(k, s..(s + per).min(n))
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("worker panicked"))
            .collect()
    })
}

/// Where the input records come from: a set in memory, or `opts.input`
/// streamed from disk (whole genomes).
enum Input<'a> {
    Set(&'a RecordSet),
    File(&'a Path),
}

/// A contiguous run of input records.
trait Records: Sync {
    fn len(&self) -> usize;
    fn record(&self, i: usize) -> &[u8];
}

struct SetSlice<'a>(&'a RecordSet, usize, usize);

impl Records for SetSlice<'_> {
    fn len(&self) -> usize {
        self.2 - self.1
    }
    fn record(&self, i: usize) -> &[u8] {
        self.0.record(self.1 + i)
    }
}

impl Records for Batch {
    fn len(&self) -> usize {
        Batch::len(self)
    }
    fn record(&self, i: usize) -> &[u8] {
        Batch::record(self, i)
    }
}

impl Input<'_> {
    fn header(&self) -> io::Result<Header> {
        match self {
            Input::Set(set) => Ok(set.header.clone()),
            Input::File(path) => {
                // Standalone BQSR may be fed any BAM; the pipeline checks its
                // own streams before it gets here.
                nomics_io::bamstream::warn_if_incomplete(path);
                Ok(BamStream::open(path, 1, 1, 1)?.header)
            }
        }
    }

    /// Call `f(first, records)` on consecutive batches of at most `size`
    /// records, in order; `first` is the index of the batch's first record.
    fn batches(
        &self,
        size: usize,
        mut f: impl FnMut(usize, &dyn Records) -> io::Result<()>,
    ) -> io::Result<()> {
        match self {
            Input::Set(set) => {
                for start in (0..set.len()).step_by(size) {
                    f(start, &SetSlice(set, start, (start + size).min(set.len())))?;
                }
            }
            Input::File(path) => {
                let mut stream = BamStream::open(path, size.min(STREAM_BATCH), 2, INFLATE_THREADS)?;
                let mut first = 0;
                while let Some(batch) = stream.next_batch()? {
                    f(first, &batch)?;
                    first += batch.len();
                }
            }
        }
        Ok(())
    }
}

/// Records per batch when streaming from disk.
const STREAM_BATCH: usize = 1 << 17;
/// Threads inflating the input when streaming from disk.
const INFLATE_THREADS: usize = 8;

/// BaseRecalibrator + ApplyBQSR streaming `opts.input` from disk and writing
/// `opts.output_bam` as it goes, for inputs too large to hold in memory.
pub fn run_streaming(opts: &Options) -> io::Result<()> {
    run_streaming_with(opts, |_| Ok(()))
}

/// [`run_streaming`], also handing `sink` the uncompressed stream written to
/// `opts.output_bam` as it goes: the header's bytes first, then
/// `block_size`-prefixed records, in file order. `sink` may take the
/// buffer's contents. `opts.output_bam` with the spill extension
/// (`nomics_io::spill`) writes the light format instead of BGZF.
pub fn run_streaming_with(
    opts: &Options,
    mut sink: impl FnMut(&mut Vec<u8>) -> io::Result<()>,
) -> io::Result<()> {
    run_on_impl(
        Input::File(&opts.input),
        opts,
        true,
        true,
        TableSource::Build,
        &mut sink,
    )
    .map(|_| ())
}

/// Whether a BaseRecalibrator report is one [`apply_from_report`] implements:
/// the five standard tables with exactly this port's `Arguments` values.
pub fn check_report(text: &str) -> Result<(), String> {
    tables::check_report_arguments(text)
}

/// ApplyBQSR alone (`gatk ApplyBQSR --bqsr-recal-file`): recalibrate
/// `opts.input` (streamed) with the report at `report`, parsed back as GATK's
/// `RecalibrationReport` does (§8.2), and write `opts.output_bam`.
/// `known_sites`, `reference` and `output_table` are not used.
pub fn apply_from_report(opts: &Options, report: &Path) -> io::Result<()> {
    if opts.scatter.is_some() || opts.output_bam.is_none() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "apply_from_report needs one interval group and output_bam",
        ));
    }
    let text = std::fs::read_to_string(report)?;
    run_on_impl(
        Input::File(&opts.input),
        opts,
        true,
        true,
        TableSource::Report(&text),
        &mut |_| Ok(()),
    )
    .map(|_| ())
}

/// Load `opts.input` and recalibrate it.
pub fn run(opts: &Options) -> io::Result<()> {
    let t = Instant::now();
    let bam = RecordSet::load(&opts.input, opts.threads.max(1))?;
    eprintln!(
        "bqsr stage load+decode BAM: {:.1}s",
        t.elapsed().as_secs_f64()
    );
    run_on(&bam, opts)
}

/// BaseRecalibrator + ApplyBQSR over records already in memory (`opts.input` unused).
pub fn run_on(bam: &RecordSet, opts: &Options) -> io::Result<()> {
    run_on_impl(Input::Set(bam), opts, true, true, TableSource::Build, &mut |_| {
        Ok(())
    })
    .map(|_| ())
}

/// BaseRecalibrator + ApplyBQSR in memory. The recalibration table is written,
/// but `output_bam` is left for the caller to write concurrently with its next stage.
pub fn run_on_set(bam: &RecordSet, opts: &Options) -> io::Result<RecordSet> {
    run_on_set_impl(bam, opts, true, TableSource::Build)
}

/// BaseRecalibrator + ApplyBQSR in memory for direct consumption by HaplotypeCaller:
/// skips `samtools merge` `@RG`/`@PG` ID rewriting while keeping exact interval
/// filtering, recalibration, multi-group multiplicity and merge tie-break order.
pub fn run_on_set_fused(bam: &RecordSet, opts: &Options) -> io::Result<RecordSet> {
    run_on_set_impl(bam, opts, false, TableSource::Build)
}

/// RNA-seq BaseRecalibrator and ApplyBQSR with GATK's original-quality and
/// tag serialization rules on resumed BAMs.
pub fn run_on_rnavar_set(bam: &RecordSet, opts: &Options) -> io::Result<RecordSet> {
    run_on_set_impl(bam, opts, true, TableSource::BuildRnavar)
}

fn run_on_set_impl(
    bam: &RecordSet,
    opts: &Options,
    translate_ids: bool,
    source: TableSource<'_>,
) -> io::Result<RecordSet> {
    run_on_impl(
        Input::Set(bam),
        opts,
        false,
        translate_ids,
        source,
        &mut |_| Ok(()),
    )?
    .ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "run_on_set requires output_bam",
        )
    })
}

/// Interval groups, scatter orders and read groups for a run over a BAM
/// with header `in_header`.
struct Setup {
    contig_lens: Vec<u32>,
    groups: Vec<Intervals>,
    gather_order: Vec<usize>,
    merge_order: Vec<usize>,
    merge_seed: i64,
    rg_names: Vec<String>,
    rg_by_id: HashMap<Vec<u8>, usize>,
}

impl Setup {
    fn new(in_header: &Header, opts: &Options) -> io::Result<Setup> {
        let contig_lens: Vec<u32> = in_header.refs.iter().map(|r| r.len).collect();
        let contig_index = contig_index(in_header);
        let (groups, gather_order, merge_order, merge_seed) = match &opts.scatter {
            None => (
                vec![Intervals::load(
                    &opts.intervals,
                    &contig_index,
                    contig_lens.len(),
                )?],
                vec![0],
                vec![0],
                0,
            ),
            Some(sc) => (
                sc.groups
                    .iter()
                    .map(|p| Intervals::load(p, &contig_index, contig_lens.len()))
                    .collect::<io::Result<Vec<_>>>()?,
                sc.gather_order.clone(),
                sc.merge_order.clone(),
                sc.merge_seed,
            ),
        };
        let n_groups = groups.len();
        if n_groups > 64 {
            return Err(invalid(format!(
                "{n_groups} interval groups; at most 64 are supported"
            )));
        }
        for order in [&gather_order, &merge_order] {
            let mut seen = order.clone();
            seen.sort_unstable();
            if seen != (0..n_groups).collect::<Vec<_>>() {
                return Err(invalid(
                    "scatter order is not a permutation of the groups".into(),
                ));
            }
        }
        let (rg_names, rg_by_id) = read_groups(in_header);
        Ok(Setup {
            contig_lens,
            groups,
            gather_order,
            merge_order,
            merge_seed,
            rg_names,
            rg_by_id,
        })
    }

    /// The groups whose runs visit a record: it overlaps one of the group's
    /// intervals under htsjdk's rule and passes Wellformed (§1.2-1.3).
    fn visiting(&self, r: &Read) -> u64 {
        let Some((s, e)) = r.query_span() else {
            return 0;
        };
        if !r.is_wellformed(&self.contig_lens) {
            return 0;
        }
        self.groups
            .iter()
            .enumerate()
            .filter(|(_, g)| g.overlaps(r.ref_id as usize, s, e))
            .fold(0, |m, (g, _)| m | 1 << g)
    }
}

fn contig_index(header: &Header) -> HashMap<&[u8], usize> {
    header
        .refs
        .iter()
        .enumerate()
        .map(|(i, r)| (&r.name[..], i))
        .collect()
}

/// BaseRecalibrator's finished tables (already written to `output_table`),
/// for [`apply_streaming`].
pub struct BuiltTables {
    tables: Tables,
    quantized: Vec<u8>,
}

/// BaseRecalibrator (§2-§5) over records fed in input order, batch by batch:
/// the same tables whether the records are read back from the BAM or come
/// straight from the stage that writes it.
///
/// Every count is an integer (`Counts { obs: u64, err: u64 }`), with one
/// accumulator per shard kept across batches and summed at the end, so how
/// the records are split into batches and shards never changes the sums.
/// Floating point (`qual_summary`, `gathered_estimates`, `build_report`,
/// `Recalibration::new`) only ever sees the final merged integers.
pub struct TableBuilder {
    setup: Setup,
    known: KnownSites,
    fasta: Fasta,
    /// Reference contigs in BAM header order.
    reference: Vec<Option<usize>>,
    accumulators: Vec<TableShard>,
    /// Records added so far (for error messages).
    seen: usize,
    /// Set while a batch is being counted and left set if it fails (error or
    /// unwind): the shards may then hold part of a batch, so the builder
    /// refuses further batches and never writes a report.
    failed: bool,
    pool: rayon::ThreadPool,
    output_table: PathBuf,
    use_original_qualities: bool,
    timing: Option<BatchTiming>,
}

#[derive(Default)]
struct BatchTiming {
    batches: usize,
    scan: Duration,
    validate: Duration,
    add: Duration,
}

struct TableShard {
    tables: Tables,
    /// Quality rows (`[group][rg][q]`) for GatherBQSRReports' read-group estimates.
    group_qual: Vec<Counts>,
    context: Vec<i32>,
}

/// The record bodies of a `block_size`-prefixed record stream.
struct StreamRecords<'a> {
    data: &'a [u8],
    /// Includes each length prefix's offset and the final end offset.
    offsets: &'a [usize],
}

fn stream_record_len(data: &[u8]) -> Option<usize> {
    let prefix = data.first_chunk::<4>()?;
    usize::try_from(i32::from_le_bytes(*prefix)).ok()
}

impl Records for StreamRecords<'_> {
    fn len(&self) -> usize {
        self.offsets.len() - 1
    }
    fn record(&self, i: usize) -> &[u8] {
        &self.data[self.offsets[i] + 4..self.offsets[i + 1]]
    }
}

impl TableBuilder {
    /// Load the known sites and the reference for a BAM with header `header`.
    pub fn new(header: &Header, opts: &Options) -> io::Result<TableBuilder> {
        Self::new_with_quality_source(header, opts, false)
    }

    fn new_with_quality_source(
        header: &Header,
        opts: &Options,
        use_original_qualities: bool,
    ) -> io::Result<TableBuilder> {
        let threads = opts.threads.max(1);
        let mut t = Instant::now();
        let setup = Setup::new(header, opts)?;
        let contig_index = contig_index(header);
        let contig_names: Vec<&[u8]> = header.refs.iter().map(|r| &r.name[..]).collect();
        let known = KnownSites::load_cached(
            &opts.known_sites,
            opts.known_sites_cache.as_deref(),
            &contig_names,
            &contig_index,
            threads,
        )?;
        lap("known sites", &mut t);
        let mut fasta = Fasta::load(&opts.reference, threads)?;
        fasta.normalize_upper_acgtn();
        let reference: Vec<Option<usize>> = header
            .refs
            .iter()
            .map(|r| fasta.index_of(&String::from_utf8_lossy(&r.name)))
            .collect();
        lap("reference", &mut t);
        let n = setup.groups.len() * setup.rg_names.len() * N_QUAL;
        let accumulators = (0..threads)
            .map(|_| TableShard {
                tables: Tables::new(setup.rg_names.clone()),
                group_qual: vec![Counts::default(); n],
                context: Vec::new(),
            })
            .collect();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .thread_name(|i| format!("bqsr-table-{i}"))
            .build()
            .map_err(io::Error::other)?;
        Ok(TableBuilder {
            setup,
            known,
            fasta,
            reference,
            accumulators,
            seen: 0,
            failed: false,
            pool,
            output_table: opts.output_table.clone(),
            use_original_qualities,
            timing: std::env::var_os("NOMICS_TIMING")
                .is_some()
                .then(BatchTiming::default),
        })
    }

    /// Add the next records: `block_size`-prefixed BAM records, as they
    /// follow the header in the uncompressed BAM.
    pub fn add_stream(&mut self, data: &[u8]) -> io::Result<()> {
        let started = self.timing.as_ref().map(|_| Instant::now());
        let offsets = self.scan_stream(data)?;
        if let (Some(timing), Some(started)) = (&mut self.timing, started) {
            timing.scan += started.elapsed();
        }
        self.add(&StreamRecords {
            data,
            offsets: &offsets,
        })
    }

    /// Add pre-indexed `block_size`-prefixed BAM records. Offsets start at
    /// zero, point to each length prefix, and end at `data.len()`.
    ///
    /// If the offsets fail validation, a serial rescan checks the record
    /// framing. If the rescan succeeds, this returns `InvalidData` with
    /// "BQSR record offsets do not match the stream" before counting any
    /// records. The builder is not poisoned and can retry with correct offsets.
    pub fn add_indexed_stream(&mut self, data: &[u8], offsets: &[usize]) -> io::Result<()> {
        let started = self.timing.as_ref().map(|_| Instant::now());
        let valid = offsets.first() == Some(&0)
            && offsets.last() == Some(&data.len())
            && self.pool.install(|| {
                offsets.par_windows(2).with_min_len(512).all(|pair| {
                    data.get(pair[0]..pair[1]).is_some_and(|record| {
                        stream_record_len(record).is_some_and(|len| len == record.len() - 4)
                    })
                })
            });
        if !valid {
            // On malformed bytes, report the same record index as the
            // unindexed path, regardless of where the offsets disagree.
            self.scan_stream(data)?;
            return Err(invalid(
                "BQSR record offsets do not match the stream".into(),
            ));
        }
        if let (Some(timing), Some(started)) = (&mut self.timing, started) {
            timing.validate += started.elapsed();
        }
        self.add(&StreamRecords { data, offsets })
    }

    fn scan_stream(&self, data: &[u8]) -> io::Result<Vec<usize>> {
        let mut offsets = vec![0];
        let mut at = 0;
        while at < data.len() {
            let len = stream_record_len(&data[at..])
                .filter(|&n| n <= data.len() - at - 4)
                .ok_or_else(|| {
                    invalid(format!(
                        "record {} truncated",
                        self.seen + offsets.len() - 1
                    ))
                })?;
            at += 4 + len;
            offsets.push(at);
        }
        Ok(offsets)
    }

    fn add(&mut self, bam: &dyn Records) -> io::Result<()> {
        let started = self.timing.as_ref().map(|_| Instant::now());
        self.check_not_failed()?;
        self.failed = true;
        let first = self.seen;
        let (setup, known, fasta, reference) =
            (&self.setup, &self.known, &self.fasta, &self.reference);
        let n = bam.len();
        let per = n.div_ceil(self.accumulators.len()).max(1);
        let accumulators = &mut self.accumulators[..n.div_ceil(per)];
        let n_rg = setup.rg_names.len();
        let use_original_qualities = self.use_original_qualities;
        let count = |(shard, acc): (usize, &mut TableShard)| -> io::Result<()> {
            let TableShard {
                tables,
                group_qual,
                context,
            } = acc;
            let start = shard * per;
            let mut oq = Vec::new();
            for i in start..(start + per).min(n) {
                let raw = bam.record(i);
                let Some(r) = Read::decode(raw, use_original_qualities) else {
                    return Err(invalid(format!("record {} undecodable", first + i)));
                };
                let groups_visiting = setup.visiting(&r);
                if groups_visiting == 0 || !r.passes_recalibrator_filters(&setup.contig_lens) {
                    continue;
                }
                let Some(rg) = r.rg.and_then(|g| setup.rg_by_id.get(g)).copied() else {
                    return Err(invalid(format!("record {}: unknown read group", first + i)));
                };
                let Some(c) = clip_for_recalibration(&r) else {
                    continue;
                };
                let refseq = reference[r.ref_id as usize]
                    .map(|ci| fasta.contig(ci))
                    .ok_or_else(|| {
                        invalid(format!("contig {} missing from reference", r.ref_id))
                    })?;
                let bases = &r.bases[c.lo..c.hi];
                let quals = if use_original_qualities {
                    r.original_qualities(raw, &mut oq)?
                } else {
                    r.quals
                };
                let quals = &quals[c.lo..c.hi];
                let snp = snp_errors(bases, &c, refseq);
                let mask = known_site_mask(
                    &c,
                    known.overlapping(r.ref_id as usize, r.pos1, r.alignment_end()),
                );
                context_keys_into(bases, quals, r.reverse(), LOW_QUAL_TAIL, context);
                let len = c.len();
                let visits = groups_visiting.count_ones() as u64;
                for k in 0..len {
                    if !is_regular_base(bases[k])
                        || quals[k] < PRESERVE_QSCORES_LESS_THAN
                        || mask[k]
                    {
                        continue;
                    }
                    let error = snp[k] == 1;
                    let q = quals[k] as usize;
                    tables.add_base(rg, q, context[k], cycle_key(k, len, r.flag), error, visits);
                    let mut m = groups_visiting;
                    while m != 0 {
                        let g = m.trailing_zeros() as usize;
                        m &= m - 1;
                        let c = &mut group_qual[(g * n_rg + rg) * N_QUAL + q];
                        c.obs += 1;
                        c.err += error as u64;
                    }
                }
            }
            Ok(())
        };
        // Each job borrows its shard exclusively. Collect in shard order so
        // malformed records still surface the earliest chunk's error.
        let results: Vec<_> = self
            .pool
            .install(|| accumulators.par_iter_mut().enumerate().map(count).collect());
        for result in results {
            result?;
        }
        self.seen += n;
        self.failed = false;
        if let (Some(timing), Some(started)) = (&mut self.timing, started) {
            timing.batches += 1;
            timing.add += started.elapsed();
        }
        Ok(())
    }

    fn check_not_failed(&self) -> io::Result<()> {
        if self.failed {
            return Err(io::Error::other(
                "BQSR table builder: an earlier batch failed; its tables are partial",
            ));
        }
        Ok(())
    }

    /// Records added so far.
    pub fn records(&self) -> usize {
        self.seen
    }

    /// Sum the shards' tables and write the report to `output_table`.
    pub fn finish(self) -> io::Result<BuiltTables> {
        self.check_not_failed()?;
        if let Some(timing) = &self.timing {
            eprintln!(
                "bqsr table summary batches={} records={} threads={} scan_s={:.6} validate_s={:.6} add_s={:.6}",
                timing.batches,
                self.seen,
                self.accumulators.len(),
                timing.scan.as_secs_f64(),
                timing.validate.as_secs_f64(),
                timing.add.as_secs_f64(),
            );
        }
        let mut t = Instant::now();
        let n_rg = self.setup.rg_names.len();
        let mut parts = self.accumulators.into_iter();
        let TableShard {
            mut tables,
            mut group_qual,
            ..
        } = parts.next().expect("at least one shard");
        for part in parts {
            tables.merge(&part.tables);
            for (a, b) in group_qual.iter_mut().zip(part.group_qual) {
                a.obs += b.obs;
                a.err += b.err;
            }
        }
        if self.setup.groups.len() > 1 {
            tables.gathered_estimates = Some(gathered_estimates(
                &group_qual,
                n_rg,
                &self.setup.gather_order,
            ));
        }
        let report = build_report(&tables);
        if !self.output_table.as_os_str().is_empty() {
            std::fs::write(&self.output_table, &report.text)?;
        }
        lap("report", &mut t);
        Ok(BuiltTables {
            tables,
            quantized: report.quantized,
        })
    }
}

fn lap(what: &str, t: &mut Instant) {
    eprintln!("bqsr stage {what}: {:.1}s", t.elapsed().as_secs_f64());
    *t = Instant::now();
}

/// Where ApplyBQSR's tables come from.
enum TableSource<'a> {
    /// BaseRecalibrator over the input first.
    Build,
    /// BaseRecalibrator and ApplyBQSR as used by rnavar.
    BuildRnavar,
    /// A report, parsed back as GATK's `RecalibrationReport` does.
    Report(&'a str),
    /// Built from the same records as they were written ([`TableBuilder`]).
    Built(BuiltTables),
}

/// ApplyBQSR alone over `opts.input` streamed from disk, with the tables a
/// [`TableBuilder`] built from the same records (it already wrote
/// `opts.output_table`); writes `opts.output_bam`.
pub fn apply_streaming(opts: &Options, built: BuiltTables) -> io::Result<()> {
    apply_streaming_with(opts, built, |_| Ok(()))
}

/// [`apply_streaming`], also handing `sink` the uncompressed output stream
/// as [`run_streaming_with`] does.
pub fn apply_streaming_with(
    opts: &Options,
    built: BuiltTables,
    mut sink: impl FnMut(&mut Vec<u8>) -> io::Result<()>,
) -> io::Result<()> {
    if opts.output_bam.is_none() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "apply_streaming needs output_bam",
        ));
    }
    run_on_impl(
        Input::File(&opts.input),
        opts,
        true,
        true,
        TableSource::Built(built),
        &mut sink,
    )
    .map(|_| ())
}

/// Merges records sharing one `(ref_id, pos1)` across `n_groups` in exact
/// `samtools 1.24 merge` order: each group emits its records in input order,
/// and among non-empty group heads the minimum by `(is_rev, merge_pos[g])` is
/// emitted next.
///
/// Fast path: when every record in the bucket belongs to a single group (the
/// common case away from scatter-group split boundaries), records are emitted
/// straight from the arena in input order.
struct CoordMerger {
    coord: u64,
    arena: Vec<u8>,
    entries: Vec<(usize, bool, usize, usize)>,
    queues: Vec<VecDeque<usize>>,
}

impl CoordMerger {
    fn new(n_groups: usize) -> Self {
        Self {
            coord: u64::MAX,
            arena: Vec::new(),
            entries: Vec::new(),
            queues: (0..n_groups).map(|_| VecDeque::new()).collect(),
        }
    }

    fn push_and_flush(
        &mut self,
        coord: u64,
        group_pos: usize,
        is_rev: bool,
        rec: &[u8],
        emit: &mut impl FnMut(&[u8]),
    ) {
        if coord != self.coord {
            self.flush(emit);
            self.coord = coord;
        }
        let start = self.arena.len();
        self.arena.extend_from_slice(rec);
        self.entries
            .push((group_pos, is_rev, start, self.arena.len()));
    }

    fn flush(&mut self, emit: &mut impl FnMut(&[u8])) {
        if self.entries.is_empty() {
            return;
        }
        let first_k = self.entries[0].0;
        if self.entries.iter().all(|&(k, _, _, _)| k == first_k) {
            for &(_, _, a, b) in &self.entries {
                emit(&self.arena[a..b]);
            }
        } else {
            for q in &mut self.queues {
                q.clear();
            }
            for (idx, &(k, _, _, _)) in self.entries.iter().enumerate() {
                self.queues[k].push_back(idx);
            }
            let mut remaining = self.entries.len();
            while remaining > 0 {
                let mut best_k = None;
                let mut best_rev = true;
                for (k, q) in self.queues.iter().enumerate() {
                    let Some(&idx) = q.front() else { continue };
                    let rev = self.entries[idx].1;
                    if best_k.is_none() || (!rev && best_rev) {
                        best_k = Some(k);
                        best_rev = rev;
                        if !rev {
                            break;
                        }
                    }
                }
                let k = best_k.expect("remaining > 0 guarantees a non-empty queue");
                let idx = self.queues[k].pop_front().unwrap();
                let (_, _, a, b) = self.entries[idx];
                emit(&self.arena[a..b]);
                remaining -= 1;
            }
        }
        self.entries.clear();
        self.arena.clear();
    }
}

/// Events delivered to an observer attached to [`open_recalibrated_stream_with`].
pub enum RecalEvent<'a> {
    /// The stream header, emitted once before any recalibrated records.
    Header(&'a Header),
    /// A non-empty batch of recalibrated records in final merge order.
    Batch(&'a Batch),
    /// Normal end of stream (not emitted if the stream is cancelled or dropped early).
    Eof,
}

/// Stream `input` (a duplicate-marked BAM or `.nspill`) through ApplyBQSR on
/// the fly, yielding recalibrated [`Batch`]es directly to HaplotypeCaller
/// without writing a `recal.bam` or `recal.nspill` to disk.
///
/// Preserves exact ApplyBQSR `--intervals` filtering, base quality
/// recalibration, multi-group overlap duplication and `samtools 1.24 merge`
/// `(contig, pos, strand)` tie-break ordering, while skipping `@RG`/`@PG`
/// suffix rewriting (which HaplotypeCaller never reads).
///
/// When `built` is `None`, runs the `BaseRecalibrator` table pass over `input`
/// first.
pub fn open_recalibrated_stream(
    input: &Path,
    opts: &Options,
    built: Option<BuiltTables>,
    recal_threads: usize,
) -> io::Result<BamStream> {
    open_recalibrated_stream_with(input, opts, built, recal_threads, |_| Ok(()))
}

/// [`open_recalibrated_stream`], also handing `on_stream` the stream header,
/// each recalibrated [`Batch`] as it is produced, and [`RecalEvent::Eof`] on
/// clean completion (for in-flight QC consumers).
pub fn open_recalibrated_stream_with(
    input: &Path,
    opts: &Options,
    built: Option<BuiltTables>,
    recal_threads: usize,
    on_stream: impl FnMut(RecalEvent<'_>) -> io::Result<()> + Send + 'static,
) -> io::Result<BamStream> {
    open_recalibrated_stream_with_batch_and_observer(
        input,
        opts,
        built,
        recal_threads,
        STREAM_BATCH,
        on_stream,
    )
}

#[cfg(test)]
fn open_recalibrated_stream_with_batch(
    input: &Path,
    opts: &Options,
    built: Option<BuiltTables>,
    recal_threads: usize,
    batch_records: usize,
) -> io::Result<BamStream> {
    open_recalibrated_stream_with_batch_and_observer(
        input,
        opts,
        built,
        recal_threads,
        batch_records,
        |_| Ok(()),
    )
}

fn open_recalibrated_stream_with_batch_and_observer(
    input: &Path,
    opts: &Options,
    built: Option<BuiltTables>,
    recal_threads: usize,
    batch_records: usize,
    mut on_stream: impl FnMut(RecalEvent<'_>) -> io::Result<()> + Send + 'static,
) -> io::Result<BamStream> {
    let built = match built {
        Some(b) => b,
        None => {
            let mut t = Instant::now();
            let src = Input::File(input);
            let in_header = src.header()?;
            let mut builder = TableBuilder::new(&in_header, opts)?;
            src.batches(batch_records, |_, bam| builder.add(bam))?;
            lap("recalibrator pass", &mut t);
            builder.finish()?
        }
    };
    let workers = recal_threads.max(1);
    let inflate_threads = workers.min(8);
    let mut input_stream = BamStream::open(input, batch_records, 2, inflate_threads)?;
    let header = input_stream.header.clone();
    let observer_header = header.clone();
    let setup = Setup::new(&header, opts)?;
    let n_groups = setup.groups.len();
    let mut merge_pos = vec![0usize; n_groups];
    for (k, &g) in setup.merge_order.iter().enumerate() {
        merge_pos[g] = k;
    }
    let recal = Recalibration::new(&built.tables, &built.quantized);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(workers)
        .thread_name(|i| format!("bqsr-apply-{i}"))
        .build()
        .map_err(io::Error::other)?;
    let (tx, rx) = sync_channel::<io::Result<Batch>>(2);
    let shutdown = Arc::new(AtomicBool::new(false));
    let stop = shutdown.clone();
    let reader = std::thread::Builder::new()
        .name("bqsr-recal-stream".into())
        .spawn(move || {
            let result = (|| -> io::Result<()> {
                on_stream(RecalEvent::Header(&observer_header))?;
                let mut start = 0usize;
                let mut emitted = 0usize;
                let mut busy = Duration::ZERO;
                let mut merger = (n_groups > 1).then(|| CoordMerger::new(n_groups));
                let max_batch_bytes = 16usize << 20;
                loop {
                    if stop.load(Relaxed) {
                        return Ok(());
                    }
                    let in_batch = match input_stream.next_batch_cancellable(&stop) {
                        Ok(Some(batch)) => batch,
                        Ok(None) => break,
                        Err(_) if stop.load(Relaxed) => return Ok(()),
                        Err(e) => return Err(e),
                    };
                    let batch_started = Instant::now();
                    let n = in_batch.len();
                    let chunk_len = n.div_ceil(workers).max(1);
                    let chunk_ranges: Vec<(usize, usize)> = (0..n)
                        .step_by(chunk_len)
                        .map(|a| (a, (a + chunk_len).min(n)))
                        .collect();
                    type Part = (Vec<u8>, Vec<(u64, usize, bool, usize, usize)>);
                    let parts: Vec<Part> = pool.install(|| {
                        chunk_ranges
                            .into_par_iter()
                            .map(|(a, b)| -> io::Result<Part> {
                                let mut out = Vec::new();
                                let mut meta = Vec::new();
                                let mut rec = Vec::new();
                                let mut ctx = Vec::new();
                                for i in a..b {
                                    if (i - a).is_multiple_of(2048) && stop.load(Relaxed) {
                                        return Ok((Vec::new(), Vec::new()));
                                    }
                                    let raw = in_batch.record(i);
                                    let Some(r) = Read::decode(raw, false) else {
                                        return Err(invalid(format!(
                                            "record {} undecodable",
                                            start + i
                                        )));
                                    };
                                    let mask = setup.visiting(&r);
                                    if mask == 0 {
                                        continue;
                                    }
                                    let rg = r
                                        .rg
                                        .and_then(|g| setup.rg_by_id.get(g))
                                        .copied()
                                        .ok_or_else(|| {
                                            invalid(format!(
                                                "record {}: unknown read group",
                                                start + i
                                            ))
                                        })?;
                                    context_keys_into(
                                        &r.bases,
                                        r.quals,
                                        r.reverse(),
                                        LOW_QUAL_TAIL,
                                        &mut ctx,
                                    );
                                    let len = r.bases.len();
                                    rec.clear();
                                    rec.extend_from_slice(raw);
                                    for k in 0..len {
                                        let q = r.quals[k];
                                        if q < PRESERVE_QSCORES_LESS_THAN {
                                            continue;
                                        }
                                        if let Some(nq) = recal.recalibrate(
                                            rg,
                                            q as usize,
                                            ctx[k],
                                            cycle_key(k, len, r.flag),
                                        ) {
                                            rec[r.qual_offset + k] = nq;
                                        }
                                    }
                                    let coord = (r.ref_id as u64) << 32 | (r.pos1 as u64);
                                    let is_rev = r.reverse();
                                    let at = out.len();
                                    out.extend_from_slice(&rec);
                                    let end = out.len();
                                    if n_groups == 1 {
                                        meta.push((coord, 0, is_rev, at, end));
                                    } else {
                                        let mut bits = mask;
                                        while bits != 0 {
                                            let g = bits.trailing_zeros() as usize;
                                            bits &= bits - 1;
                                            meta.push((coord, merge_pos[g], is_rev, at, end));
                                        }
                                    }
                                }
                                Ok((out, meta))
                            })
                            .collect::<io::Result<Vec<_>>>()
                    })?;
                    if stop.load(Relaxed) {
                        return Ok(());
                    }
                    start += n;
                    let total_records: usize = parts.iter().map(|(_, m)| m.len()).sum();
                    let total_bytes: usize = parts.iter().map(|(b, _)| b.len()).sum();
                    struct BatchEmitter<'a, F> {
                        batch: Batch,
                        bytes: usize,
                        max_bytes: usize,
                        hint_bytes: usize,
                        emitted: &'a mut usize,
                        send_wait: std::time::Duration,
                        tx: &'a std::sync::mpsc::SyncSender<io::Result<Batch>>,
                        on_stream: &'a mut F,
                        send_failed: bool,
                        observer_err: Option<io::Error>,
                    }
                    impl<F: FnMut(RecalEvent<'_>) -> io::Result<()>> BatchEmitter<'_, F> {
                        fn push(&mut self, rec: &[u8]) {
                            if self.send_failed || self.observer_err.is_some() {
                                return;
                            }
                            if !self.batch.is_empty() && self.bytes + rec.len() > self.max_bytes {
                                let full = std::mem::replace(
                                    &mut self.batch,
                                    Batch::with_capacity(self.hint_bytes, 4096),
                                );
                                self.bytes = 0;
                                if let Err(e) = (self.on_stream)(RecalEvent::Batch(&full)) {
                                    self.observer_err = Some(e);
                                    return;
                                }
                                let send_started = std::time::Instant::now();
                                let res = self.tx.send(Ok(full));
                                self.send_wait += send_started.elapsed();
                                if res.is_err() {
                                    self.send_failed = true;
                                    return;
                                }
                            }
                            self.batch.push(rec);
                            self.bytes += rec.len();
                            *self.emitted += 1;
                        }
                        fn finish(self) -> io::Result<bool> {
                            if let Some(e) = self.observer_err {
                                return Err(e);
                            }
                            if self.send_failed {
                                return Ok(false);
                            }
                            if !self.batch.is_empty() {
                                (self.on_stream)(RecalEvent::Batch(&self.batch))?;
                                if self.tx.send(Ok(self.batch)).is_err() {
                                    return Ok(false);
                                }
                            }
                            Ok(true)
                        }
                    }
                    let mut emitter = BatchEmitter {
                        batch: Batch::with_capacity(total_bytes.min(max_batch_bytes), total_records),
                        bytes: 0,
                        max_bytes: max_batch_bytes,
                        hint_bytes: max_batch_bytes.min(total_bytes),
                        emitted: &mut emitted,
                        send_wait: std::time::Duration::ZERO,
                        tx: &tx,
                        on_stream: &mut on_stream,
                        send_failed: false,
                        observer_err: None,
                    };
                    if let Some(m) = &mut merger {
                        for (buf, meta) in &parts {
                            for &(coord, k, is_rev, a, b) in meta {
                                m.push_and_flush(coord, k, is_rev, &buf[a..b], &mut |rec| {
                                    emitter.push(rec);
                                });
                                if let Some(e) = emitter.observer_err.take() {
                                    return Err(e);
                                }
                                if emitter.send_failed {
                                    return Ok(());
                                }
                            }
                        }
                    } else {
                        for (buf, meta) in &parts {
                            for &(_, _, _, a, b) in meta {
                                emitter.push(&buf[a..b]);
                                if let Some(e) = emitter.observer_err.take() {
                                    return Err(e);
                                }
                                if emitter.send_failed {
                                    return Ok(());
                                }
                            }
                        }
                    }
                    busy += batch_started.elapsed().saturating_sub(emitter.send_wait);
                    if !emitter.finish()? {
                        return Ok(());
                    }
                }
                if let Some(m) = &mut merger {
                    let tail_started = std::time::Instant::now();
                    let mut tail_send_wait = std::time::Duration::ZERO;
                    let mut out_batch = Batch::default();
                    let mut out_bytes = 0usize;
                    let mut send_failed = false;
                    let mut observer_err: Option<io::Error> = None;
                    m.flush(&mut |rec| {
                        if send_failed || observer_err.is_some() {
                            return;
                        }
                        if !out_batch.is_empty() && out_bytes + rec.len() > max_batch_bytes {
                            let full = std::mem::take(&mut out_batch);
                            out_bytes = 0;
                            if let Err(e) = on_stream(RecalEvent::Batch(&full)) {
                                observer_err = Some(e);
                                return;
                            }
                            let send_started = std::time::Instant::now();
                            let res = tx.send(Ok(full));
                            tail_send_wait += send_started.elapsed();
                            if res.is_err() {
                                send_failed = true;
                                return;
                            }
                        }
                        out_batch.push(rec);
                        out_bytes += rec.len();
                        emitted += 1;
                    });
                    busy += tail_started.elapsed().saturating_sub(tail_send_wait);
                    if let Some(e) = observer_err {
                        return Err(e);
                    }
                    if send_failed {
                        return Ok(());
                    }
                    if !out_batch.is_empty() {
                        on_stream(RecalEvent::Batch(&out_batch))?;
                        if tx.send(Ok(out_batch)).is_err() {
                            return Ok(());
                        }
                    }
                }
                if !stop.load(Relaxed) {
                    on_stream(RecalEvent::Eof)?;
                }
                eprintln!(
                    "bqsr fused apply: {start} read, {emitted} emitted ({workers} threads, busy {:.1}s)",
                    busy.as_secs_f64()
                );
                Ok(())
            })();
            if let Err(e) = result {
                let _ = tx.send(Err(e));
            }
        })?;
    Ok(BamStream::from_producer(header, rx, shutdown, reader))
}

/// With `write_output`, `output_bam` is written and no set is returned for an
/// `Input::File`; for an `Input::Set` the set is returned either way.
/// `sink` sees what is streamed to `output_bam` (`Input::File` only).
fn run_on_impl(
    input: Input,
    opts: &Options,
    write_output: bool,
    translate_ids: bool,
    source: TableSource,
    sink: &mut dyn FnMut(&mut Vec<u8>) -> io::Result<()>,
) -> io::Result<Option<RecordSet>> {
    let in_header = input.header()?;
    let threads = opts.threads.max(1);
    let mut t = Instant::now();
    let setup = Setup::new(&in_header, opts)?;
    let n_groups = setup.groups.len();
    let (merge_order, merge_seed) = (&setup.merge_order, setup.merge_seed);
    let rg_by_id = &setup.rg_by_id;
    let visiting = |r: &Read| setup.visiting(r);
    let rnavar = matches!(source, TableSource::BuildRnavar);
    let (tables, quantized) = match source {
        TableSource::Report(text) => {
            let parsed = tables::parse_report(text, setup.rg_names.clone()).map_err(invalid)?;
            lap("parse recal table", &mut t);
            parsed
        }
        TableSource::Built(b) => (b.tables, b.quantized),
        TableSource::Build | TableSource::BuildRnavar => {
            let mut builder = TableBuilder::new_with_quality_source(&in_header, opts, rnavar)?;
            t = Instant::now();
            // In memory the whole set is one batch.
            let pass1_batch = match input {
                Input::Set(_) => usize::MAX,
                Input::File(_) => STREAM_BATCH,
            };
            input.batches(pass1_batch, |_, bam| builder.add(bam))?;
            lap("recalibrator pass", &mut t);
            let built = builder.finish()?;
            t = Instant::now();
            (built.tables, built.quantized)
        }
    };

    // --- ApplyBQSR
    let output_bam = match (&opts.output_bam, write_output, translate_ids) {
        (Some(p), _, _) => Some(p),
        (None, false, false) => None,
        (None, _, _) => return Ok(None),
    };
    let recal = Recalibration::new(&tables, &quantized);
    let mut header = in_header.clone();
    let merged = if translate_ids {
        let mut text = String::from_utf8_lossy(&header.text)
            .trim_end_matches('\0')
            .to_owned();
        if !text.ends_with('\n') && !text.is_empty() {
            text.push('\n');
        }
        text.push_str(&format!(
            "@PG\tID:GATK ApplyBQSR\tVN:4.6.2.0\tCL:{}\tPN:GATK ApplyBQSR\n",
            opts.pg_command_line
        ));
        if rnavar {
            text = htsjdk_ordered_header(&text);
        }
        // Every group's BAM has this header; merging translates their IDs.
        let merged =
            (n_groups > 1).then(|| merge::merge_headers(&vec![text.clone(); n_groups], merge_seed));
        header.text = match &merged {
            Some(m) => m.header_text.clone().into_bytes(),
            None => text.into_bytes(),
        };
        merged
    } else {
        None
    };
    let mut stream = Vec::new();
    header.write(&mut stream)?;
    // Streaming input writes the output as it goes; in memory it is returned.
    let mut writer = match input {
        // recal.bam, or the same stream as a light spill file.
        Input::File(_) if write_output => Some(nomics_io::bamstream::StreamWriter::create(
            output_bam.expect("write_output requires output_bam"),
            threads,
        )?),
        Input::File(_) => {
            return Err(invalid("streaming BQSR must write output_bam".into()));
        }
        Input::Set(_) => None,
    };
    // Each group's ApplyBQSR writes the records its run visits, recalibrated
    // identically. samtools merge then interleaves the group BAMs by
    // (contig, position, strand), breaking ties by input position, so a run
    // of equal keys is emitted group by group in `merge_order`, each group's
    // records in input order. A record visited by two groups appears twice.
    // The workers write each copy already translated for its group, tagged
    // with the group's position in `merge_order`; the serial step only
    // orders a run's copies (a stable sort keeps input order within a group).
    // The open run is carried across batches, owned, since it may continue.
    let mut merge_pos = vec![0usize; n_groups];
    for (k, &g) in merge_order.iter().enumerate() {
        merge_pos[g] = k;
    }
    let mut merger = (n_groups > 1).then(|| CoordMerger::new(n_groups));
    const BATCH: usize = 1 << 17;
    input.batches(BATCH, |start, bam| {
        let end = start + bam.len();
        type Part = (Vec<u8>, Vec<(u64, usize, bool, usize, usize)>);
        let parts = par_chunks(end - start, threads, |_, range| -> io::Result<Part> {
            let mut out = Vec::new();
            let mut meta = Vec::new();
            let mut rec = Vec::new();
            let mut oq = Vec::new();
            let mut tags = Vec::new();
            for i in range {
                let raw = bam.record(i);
                let Some(r) = Read::decode(raw, rnavar) else {
                    return Err(invalid(format!("record {} undecodable", start + i)));
                };
                let mask = visiting(&r);
                if mask == 0 {
                    continue;
                }
                let rg =
                    r.rg.and_then(|g| rg_by_id.get(g)).copied().ok_or_else(|| {
                        invalid(format!("record {}: unknown read group", start + i))
                    })?;
                let quals = if rnavar {
                    r.original_qualities(raw, &mut oq)?
                } else {
                    r.quals
                };
                let ctx = context_keys(&r.bases, quals, r.reverse(), LOW_QUAL_TAIL);
                let len = r.bases.len();
                rec.clear();
                if rnavar {
                    let aux_offset = r.qual_offset + len;
                    rec.extend_from_slice(&raw[..r.qual_offset]);
                    rec.extend_from_slice(quals);
                    canonical_apply_tags(&raw[aux_offset..], &mut tags, &mut rec)?;
                } else {
                    rec.extend_from_slice(raw);
                }
                for k in 0..len {
                    let q = quals[k];
                    if q < PRESERVE_QSCORES_LESS_THAN {
                        continue;
                    }
                    if let Some(nq) =
                        recal.recalibrate(rg, q as usize, ctx[k], cycle_key(k, len, r.flag))
                    {
                        rec[r.qual_offset + k] = nq;
                    }
                }
                let coord = (r.ref_id as u64) << 32 | (r.pos1 as u64);
                let is_rev = r.reverse();
                match &merged {
                    None if n_groups == 1 => {
                        let at = out.len();
                        out.extend_from_slice(&(rec.len() as i32).to_le_bytes());
                        out.extend_from_slice(&rec);
                        meta.push((coord, 0, is_rev, at, out.len()));
                    }
                    None => {
                        let at = out.len();
                        out.extend_from_slice(&(rec.len() as i32).to_le_bytes());
                        out.extend_from_slice(&rec);
                        let end = out.len();
                        let mut bits = mask;
                        while bits != 0 {
                            let g = bits.trailing_zeros() as usize;
                            bits &= bits - 1;
                            meta.push((coord, merge_pos[g], is_rev, at, end));
                        }
                    }
                    Some(m) => {
                        let mut bits = mask;
                        while bits != 0 {
                            let g = bits.trailing_zeros() as usize;
                            bits &= bits - 1;
                            let k = merge_pos[g];
                            let at = out.len();
                            merge::translate_record(&rec, &m.rg[k], &m.pg[k], &mut out);
                            meta.push((coord, k, is_rev, at, out.len()));
                        }
                    }
                }
            }
            Ok((out, meta))
        })?;
        let mut emit = |rec: &[u8]| stream.extend_from_slice(rec);
        if let Some(m) = &mut merger {
            for (buf, meta) in &parts {
                for &(coord, k, is_rev, a, b) in meta {
                    m.push_and_flush(coord, k, is_rev, &buf[a..b], &mut emit);
                }
            }
        } else {
            for (buf, meta) in &parts {
                for &(_, _, _, a, b) in meta {
                    emit(&buf[a..b]);
                }
            }
        }
        if let Some(w) = &mut writer {
            w.write_all(&stream)?;
            sink(&mut stream)?;
            stream.clear();
        }
        Ok(())
    })?;
    if let Some(m) = &mut merger {
        let mut emit = |rec: &[u8]| stream.extend_from_slice(rec);
        m.flush(&mut emit);
    }
    if let Some(mut w) = writer {
        w.write_all(&stream)?;
        sink(&mut stream)?;
        w.finish()?;
        lap("apply pass", &mut t);
        return Ok(None);
    }
    let set = RecordSet::from_stream(stream)?;
    if write_output {
        set.write(output_bam.expect("write_output requires output_bam"), threads)?;
    }
    lap("apply pass", &mut t);
    Ok(Some(set))
}

/// ApplyBQSR removes BI/BD and rewrites the remaining attributes in htsjdk
/// binary tag order (second byte first). Duplicate tags resolve to the last
/// value and scalar integer types are chosen by value.
fn canonical_apply_tags<'a>(
    mut aux: &'a [u8],
    tags: &mut Vec<(u16, &'a [u8])>,
    out: &mut Vec<u8>,
) -> io::Result<()> {
    tags.clear();
    while !aux.is_empty() {
        let Some(&[a, b, ty]) = aux.first_chunk::<3>() else {
            return Err(invalid("truncated BAM auxiliary tag".into()));
        };
        let len = aux_value_len(ty, &aux[3..])
            .filter(|&len| len <= aux.len() - 3)
            .ok_or_else(|| invalid("invalid BAM auxiliary tag".into()))?;
        let (tag, rest) = aux.split_at(len + 3);
        if !matches!([a, b], [b'B', b'I' | b'D']) {
            tags.push((u16::from_le_bytes([a, b]), tag));
        }
        aux = rest;
    }
    tags.sort_by_key(|entry| entry.0);
    for run in tags.chunk_by(|a, b| a.0 == b.0) {
        let (_, tag) = run.last().unwrap();
        IntType::write_htsjdk_aux(tag, out);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{
        Options, RecalEvent, Scatter, TableBuilder, open_recalibrated_stream_with,
        publish_atomically, run_on_rnavar_set, run_on_set, run_on_set_fused,
    };
    use nomics_io::bam::{BinRule, Header, IntType, Record, RecordSet, RecordView, Reference, Value};

    fn table_fixture(test: &str) -> (Header, Options) {
        let dir = std::env::temp_dir().join(format!("nomics-bqsr-{test}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("ref.fa"), ">chr1\nACGTACGT\n").unwrap();
        std::fs::write(dir.join("ref.fa.fai"), "chr1\t8\t6\t8\t9\n").unwrap();
        std::fs::write(dir.join("t.bed"), "chr1\t0\t8\n").unwrap();
        let header = Header {
            text: b"@RG\tID:rg1\tSM:s\n".to_vec(),
            refs: vec![Reference {
                name: b"chr1".to_vec(),
                len: 8,
            }],
        };
        let opts = Options {
            input: dir.join("in.bam"),
            reference: dir.join("ref.fa"),
            known_sites: Vec::new(),
            intervals: dir.join("t.bed"),
            scatter: None,
            known_sites_cache: None,
            output_table: dir.join("out.table"),
            output_bam: None,
            pg_command_line: String::new(),
            threads: 2,
        };
        (header, opts)
    }

    #[test]
    fn rnavar_restores_oq_in_both_passes_and_writes_htsjdk_aux_order() {
        let (mut header, mut opts) = table_fixture("rnavar-oq");
        header.text = b"@PG\tID:markdup\n@RG\tID:rg1\tSM:s\n".to_vec();
        let mut record = Record {
            ref_id: 0,
            pos: 0,
            flag: 0,
            mapq: 60,
            cigar: vec![8 << 4],
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"original-qualities".to_vec(),
            seq: b"ACGTACGT".to_vec(),
            qual: vec![12; 8],
            tags: vec![
                (*b"PG", Value::String(b"markdup".to_vec())),
                (*b"HI", Value::Int(IntType::U32, 255)),
                (*b"AS", Value::Int(IntType::I32, -128)),
                (*b"RG", Value::String(b"rg1".to_vec())),
                (*b"OQ", Value::String(b"IIIIIIII".to_vec())),
                (*b"OQ", Value::String(b"$IIIIIII".to_vec())),
                (*b"BI", Value::String(b"IIIIIIII".to_vec())),
                (*b"BD", Value::String(b"IIIIIIII".to_vec())),
            ],
        };
        let encode = |read: &Record| {
            let mut stream = Vec::new();
            header.write(&mut stream).unwrap();
            let mut raw = Vec::new();
            read.encode(BinRule::Htsjdk, &mut raw).unwrap();
            nomics_io::bam::write_raw_record(&mut stream, &raw).unwrap();
            RecordSet::from_stream(stream).unwrap()
        };
        opts.output_bam = Some(opts.output_table.with_extension("bam"));
        let ordinary = run_on_set(&encode(&record), &opts).unwrap();
        let ordinary_table = std::fs::read(&opts.output_table).unwrap();
        let rna = run_on_rnavar_set(&encode(&record), &opts).unwrap();
        let rna_table = std::fs::read(&opts.output_table).unwrap();

        // A QUAL-only input carrying the OQ values is an independent control
        // for both stages, including an original quality below the preserve threshold.
        record.qual = vec![3, 40, 40, 40, 40, 40, 40, 40];
        let control = run_on_set(&encode(&record), &opts).unwrap();
        assert_eq!(rna_table, std::fs::read(&opts.output_table).unwrap());
        assert_ne!(rna_table, ordinary_table);
        let output = Record::decode(rna.record(0)).unwrap();
        assert_eq!(output.qual, Record::decode(control.record(0)).unwrap().qual);
        assert_eq!(output.qual[0], 3);
        assert_eq!(Record::decode(ordinary.record(0)).unwrap().tags, record.tags);
        assert_eq!(
            output.tags.iter().map(|(tag, _)| *tag).collect::<Vec<_>>(),
            [*b"PG", *b"RG", *b"HI", *b"OQ", *b"AS"]
        );
        assert_eq!(output.tags[2], (*b"HI", Value::Int(IntType::U8, 255)));
        assert_eq!(output.tags[4], (*b"AS", Value::Int(IntType::I8, -128)));
        assert!(rna.header.text.starts_with(b"@RG\tID:rg1\tSM:s\n@PG\tID:markdup\n"));
        std::fs::remove_dir_all(opts.output_table.parent().unwrap()).unwrap();
    }

    #[test]
    fn indexed_stream_matches_scanned_stream() {
        let (header, mut opts) = table_fixture("indexed");
        let scanned_path = opts.output_table.clone();
        let mut scanned = TableBuilder::new(&header, &opts).unwrap();
        opts.output_table.set_file_name("indexed.table");
        let mut indexed = TableBuilder::new(&header, &opts).unwrap();
        let mut rec = Record {
            ref_id: 0,
            pos: 0,
            mapq: 60,
            flag: 0,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"read".to_vec(),
            cigar: vec![4 << 4],
            seq: b"AGGT".to_vec(),
            qual: vec![30; 4],
            tags: vec![(*b"RG", Value::String(b"rg1".to_vec()))],
        };
        let mut data = Vec::new();
        let mut offsets = vec![0];
        for i in 0..1030 {
            rec.read_name = format!("read{i}").into_bytes();
            let mut body = Vec::new();
            rec.encode(BinRule::Htsjdk, &mut body).unwrap();
            data.extend_from_slice(&(body.len() as i32).to_le_bytes());
            data.extend_from_slice(&body);
            offsets.push(data.len());
        }
        // Count one batch so the next errors must use the global record index.
        scanned.add_stream(&data).unwrap();
        indexed.add_indexed_stream(&data, &offsets).unwrap();
        let last = offsets[offsets.len() - 2];
        for end in [last + 3, data.len() - 1] {
            let truncated = &data[..end];
            let old_error = scanned.add_stream(truncated).unwrap_err();
            assert_eq!(old_error.to_string(), "record 2059 truncated");
            let mut truncated_offsets = offsets.clone();
            *truncated_offsets.last_mut().unwrap() = end;
            for candidates in [&offsets, &truncated_offsets] {
                let new_error = indexed
                    .add_indexed_stream(truncated, candidates)
                    .unwrap_err();
                assert_eq!(new_error.kind(), old_error.kind());
                assert_eq!(new_error.to_string(), old_error.to_string());
            }
        }
        let mut bad_offsets = offsets.clone();
        bad_offsets[1] += 1;
        let error = indexed.add_indexed_stream(&data, &bad_offsets).unwrap_err();
        assert_eq!(error.kind(), std::io::ErrorKind::InvalidData);
        assert_eq!(
            error.to_string(),
            "BQSR record offsets do not match the stream"
        );
        assert_eq!(scanned.records(), 1030);
        assert_eq!(indexed.records(), scanned.records());
        // Framing errors leave the previous counts intact and permit a retry.
        scanned.add_stream(&data).unwrap();
        indexed.add_indexed_stream(&data, &offsets).unwrap();
        let expected = scanned.finish().unwrap();
        assert_eq!(expected.tables.qual[30].obs, 8240);
        assert_eq!(expected.tables.qual[30].err, 2060);
        indexed.finish().unwrap();
        assert_eq!(
            std::fs::read(&scanned_path).unwrap(),
            std::fs::read(&opts.output_table).unwrap(),
        );
        std::fs::remove_dir_all(scanned_path.parent().unwrap()).unwrap();
    }

    /// A batch that fails part-way leaves the builder refusing more batches
    /// and refusing to write a report from partial tables.
    #[test]
    fn failed_batch_poisons_builder() {
        let (header, opts) = table_fixture("failed");
        let mut b = TableBuilder::new(&header, &opts).unwrap();
        // One 4-byte record body: too short to decode.
        assert!(
            b.add_indexed_stream(&[4, 0, 0, 0, 0, 0, 0, 0], &[0, 8])
                .is_err()
        );
        let again = b.add_stream(&[]).unwrap_err();
        assert!(
            again.to_string().contains("earlier batch failed"),
            "{again}"
        );
        let again = b.add_indexed_stream(&[], &[0]).unwrap_err();
        assert!(again.to_string().contains("earlier batch failed"), "{again}");
        let fin = b.finish().err().expect("finish must refuse partial tables");
        assert!(fin.to_string().contains("earlier batch failed"), "{fin}");
        assert!(!opts.output_table.exists());
        std::fs::remove_dir_all(opts.output_table.parent().unwrap()).unwrap();
    }

    /// Concurrent builders of one cache each write their own temporary file;
    /// the cache ends whole (one builder's bytes) and no temporary file is left.
    #[test]
    fn concurrent_cache_publication_is_whole() {
        let dir = std::env::temp_dir().join(format!("nomics-bqsr-cache-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("known_sites.cache");
        let payloads: Vec<Vec<u8>> = (0..8u8).map(|i| vec![i; 1 << 20]).collect();
        std::thread::scope(|s| {
            for p in &payloads {
                let path = &path;
                s.spawn(move || publish_atomically(path, p).unwrap());
            }
        });
        let got = std::fs::read(&path).unwrap();
        assert!(payloads.contains(&got));
        let left: Vec<_> = std::fs::read_dir(&dir)
            .unwrap()
            .map(|e| e.unwrap().file_name())
            .filter(|n| n != "known_sites.cache")
            .collect();
        assert!(left.is_empty(), "left behind: {left:?}");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// Fused in-memory and streaming ApplyBQSR match standard ApplyBQSR in record
    /// order, multiplicity and recalibrated base qualities across both single-group
    /// and multi-group overlapping scatter layouts, without writing recal.bam or
    /// recal.table when omitted.
    #[test]
    fn fused_apply_matches_standard_single_and_multi_group() {
        let (header, mut opts) = table_fixture("fused-apply");
        let dir = opts.output_table.parent().unwrap().to_path_buf();
        std::fs::write(dir.join("g0.bed"), "chr1\t0\t4\n").unwrap();
        std::fs::write(dir.join("g1.bed"), "chr1\t2\t6\n").unwrap();
        let make_read = |name: &[u8], pos: i32, flag: u16, seq: &[u8]| Record {
            ref_id: 0,
            pos,
            flag,
            mapq: 60,
            cigar: vec![(seq.len() as u32) << 4],
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: name.to_vec(),
            seq: seq.to_vec(),
            qual: vec![30; seq.len()],
            tags: vec![(*b"RG", Value::String(b"rg1".to_vec()))],
        };
        // Read 0 overlaps g0 only; read 1 overlaps g0+g1 (forward); read 2 overlaps g0+g1 (reverse);
        // read 3 overlaps g1 only; read 4 is outside both intervals (dropped by ApplyBQSR).
        let reads = [
            make_read(b"r0", 0, 0, b"AC"),
            make_read(b"r1", 1, 0, b"CGTA"),
            make_read(b"r2", 1, 0x10, b"CGTA"),
            make_read(b"r3", 4, 0, b"AC"),
            make_read(b"r4", 6, 0, b"GT"),
        ];
        let mut raw_stream = Vec::new();
        header.write(&mut raw_stream).unwrap();
        let mut raw = Vec::new();
        for r in &reads {
            raw.clear();
            r.encode(BinRule::Htsjdk, &mut raw).unwrap();
            nomics_io::bam::write_raw_record(&mut raw_stream, &raw).unwrap();
        }
        let set = RecordSet::from_stream(raw_stream).unwrap();
        let md_spill = dir.join("md.nspill");
        nomics_io::bamstream::write_set(&set, &md_spill, 2).unwrap();

        let project = |records: &[Vec<u8>]| -> Vec<(Vec<u8>, i32, i32, u16, Vec<u8>)> {
            records
                .iter()
                .map(|r| {
                    let v = RecordView::new(r).unwrap();
                    (
                        v.read_name().to_vec(),
                        v.ref_id(),
                        v.pos(),
                        v.flag(),
                        v.quals().unwrap().to_vec(),
                    )
                })
                .collect()
        };

        for multi in [false, true] {
            opts.scatter = multi.then(|| Scatter {
                groups: vec![dir.join("g0.bed"), dir.join("g1.bed")],
                gather_order: vec![1, 0],
                merge_order: vec![1, 0],
                merge_seed: 42,
            });
            opts.intervals = if multi {
                dir.join("t.bed")
            } else {
                dir.join("g0.bed")
            };
            opts.output_bam = Some(dir.join(format!("recal-{multi}.bam")));
            opts.output_table = dir.join(format!("recal-{multi}.table"));
            let standard = run_on_set(&set, &opts).unwrap();
            let std_recs: Vec<Vec<u8>> = (0..standard.len())
                .map(|i| standard.record(i).to_vec())
                .collect();

            // Fused in-memory (no output_bam, no output_table)
            let mut fused_opts = Options {
                input: md_spill.clone(),
                reference: opts.reference.clone(),
                known_sites: Vec::new(),
                intervals: opts.intervals.clone(),
                scatter: opts.scatter.as_ref().map(|s| Scatter {
                    groups: s.groups.clone(),
                    gather_order: s.gather_order.clone(),
                    merge_order: s.merge_order.clone(),
                    merge_seed: s.merge_seed,
                }),
                known_sites_cache: None,
                output_table: std::path::PathBuf::new(),
                output_bam: None,
                pg_command_line: String::new(),
                threads: 2,
            };
            let fused_mem = run_on_set_fused(&set, &fused_opts).unwrap();
            let mem_recs: Vec<Vec<u8>> = (0..fused_mem.len())
                .map(|i| fused_mem.record(i).to_vec())
                .collect();
            assert_eq!(project(&mem_recs), project(&std_recs));

            // Fused streaming from md.nspill, both with built=None and pre-built tables.
            for prebuilt in [false, true] {
                let built = if prebuilt {
                    let mut tb = TableBuilder::new(&header, &fused_opts).unwrap();
                    tb.add(&super::SetSlice(&set, 0, set.len())).unwrap();
                    Some(tb.finish().unwrap())
                } else {
                    None
                };
                let observed = std::sync::Arc::new(std::sync::Mutex::new((
                    0usize,
                    Vec::<Vec<u8>>::new(),
                    0usize,
                )));
                let obs = observed.clone();
                let mut stream =
                    open_recalibrated_stream_with(&md_spill, &fused_opts, built, 2, move |event| {
                        let mut g = obs.lock().unwrap();
                        match event {
                            RecalEvent::Header(h) => {
                                assert_eq!(h.refs.len(), 1);
                                g.0 += 1;
                            }
                            RecalEvent::Batch(b) => {
                                for i in 0..b.len() {
                                    g.1.push(b.record(i).to_vec());
                                }
                            }
                            RecalEvent::Eof => g.2 += 1,
                        }
                        Ok(())
                    })
                    .unwrap();
                let mut got = Vec::new();
                while let Some(batch) = stream.next_batch().unwrap() {
                    for i in 0..batch.len() {
                        got.push(batch.record(i).to_vec());
                    }
                }
                assert_eq!(project(&got), project(&std_recs));
                let obs = observed.lock().unwrap();
                assert_eq!(obs.0, 1);
                assert_eq!(obs.2, 1);
                assert_eq!(obs.1, got);
            }
            fused_opts.output_table = dir.join(format!("never-{multi}.table"));
            assert!(!fused_opts.output_table.exists());
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// Exact `samtools 1.24 merge` order on interleaved-strand coordinate-sorted
    /// inputs (`F1, R, F2` at one coordinate across two overlapping groups split
    /// across a batch seam), plus placed unmapped, unplaced, and unknown-RG error
    /// propagation.
    #[test]
    fn fused_stream_matches_samtools_merge_across_batch_seams_and_edge_cases() {
        let (header, mut opts) = table_fixture("fused-seam");
        let dir = opts.output_table.parent().unwrap().to_path_buf();
        std::fs::write(dir.join("g0.bed"), "chr1\t0\t6\n").unwrap();
        std::fs::write(dir.join("g1.bed"), "chr1\t1\t6\n").unwrap();
        let make = |name: &[u8], ref_id: i32, pos: i32, flag: u16, rg: &[u8]| Record {
            ref_id,
            pos,
            flag,
            mapq: 60,
            cigar: if flag & 0x4 != 0 {
                Vec::new()
            } else {
                vec![4 << 4]
            },
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: name.to_vec(),
            seq: b"ACGT".to_vec(),
            qual: vec![30; 4],
            tags: vec![(*b"RG", Value::String(rg.to_vec()))],
        };
        let reads = [
            make(b"F1", 0, 1, 0, b"rg1"),
            make(b"R", 0, 1, 0x10, b"rg1"),
            make(b"F2", 0, 1, 0, b"rg1"),
            make(b"placed_unmapped", 0, 1, 0x4, b"rg1"),
            make(b"unplaced", -1, -1, 0x4, b"rg1"),
        ];
        let mut raw_stream = Vec::new();
        header.write(&mut raw_stream).unwrap();
        let mut raw = Vec::new();
        for r in &reads {
            raw.clear();
            r.encode(BinRule::Htsjdk, &mut raw).unwrap();
            nomics_io::bam::write_raw_record(&mut raw_stream, &raw).unwrap();
        }
        let set = RecordSet::from_stream(raw_stream).unwrap();
        let md_spill = dir.join("md.nspill");
        nomics_io::bamstream::write_set(&set, &md_spill, 2).unwrap();

        opts.scatter = Some(Scatter {
            groups: vec![dir.join("g0.bed"), dir.join("g1.bed")],
            gather_order: vec![0, 1],
            merge_order: vec![0, 1],
            merge_seed: 7,
        });
        opts.output_table = std::path::PathBuf::new();
        opts.output_bam = None;

        let mut stream =
            super::open_recalibrated_stream_with_batch(&md_spill, &opts, None, 2, 2).unwrap();
        let mut names = Vec::new();
        while let Some(batch) = stream.next_batch().unwrap() {
            for i in 0..batch.len() {
                let v = RecordView::new(batch.record(i)).unwrap();
                names.push(String::from_utf8_lossy(v.read_name()).into_owned());
            }
        }
        assert_eq!(
            names,
            vec![
                "F1",
                "F1",
                "R",
                "F2",
                "placed_unmapped",
                "R",
                "F2",
                "placed_unmapped",
            ]
        );
        opts.output_bam = Some(dir.join("staged.bam"));
        let staged = run_on_set(&set, &opts).unwrap();
        let staged_names: Vec<String> = (0..staged.len())
            .map(|i| {
                String::from_utf8_lossy(RecordView::new(staged.record(i)).unwrap().read_name())
                    .into_owned()
            })
            .collect();
        assert_eq!(names, staged_names);

        let bad = make(b"bad_rg", 0, 1, 0, b"unknown");
        let mut bad_stream = Vec::new();
        header.write(&mut bad_stream).unwrap();
        raw.clear();
        bad.encode(BinRule::Htsjdk, &mut raw).unwrap();
        nomics_io::bam::write_raw_record(&mut bad_stream, &raw).unwrap();
        let bad_set = RecordSet::from_stream(bad_stream).unwrap();
        let bad_spill = dir.join("bad.nspill");
        nomics_io::bamstream::write_set(&bad_set, &bad_spill, 1).unwrap();
        let mut tb = TableBuilder::new(&header, &opts).unwrap();
        tb.add(&super::SetSlice(&set, 0, set.len())).unwrap();
        let built = tb.finish().unwrap();
        let mut err_stream =
            super::open_recalibrated_stream_with_batch(&bad_spill, &opts, Some(built), 1, 2)
                .unwrap();
        let err = err_stream
            .next_batch()
            .err()
            .expect("unknown read group should return an error");
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("unknown read group"), "{err}");

        std::fs::remove_dir_all(&dir).unwrap();
    }
}
