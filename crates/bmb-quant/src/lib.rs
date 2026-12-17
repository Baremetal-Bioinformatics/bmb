//! Fresh alignment-mode quantifier for the nf-core/rnaseq 3.27.0 Salmon 2.7.0
//! command. The spec is upstream tag v2.7.0, commit d3be8b31d31242683c01fc5510c48fbd8bc917fb.
//! See `docs/research/pipelines/bmb-quant.md` for the source ledger and gate.
//!
//! Supported scope: name-grouped transcriptome BAM, all Salmon library types, deterministic
//! AS-score weights (missing AS = 0), VBEM, default fragment model, no bias flags.
//! Unsupported options are rejected by the CLI rather than silently ignored.
//!
//! Two intakes feed the same weighting, VBEM and writers: the BAM file
//! ([`quantify`], [`run`]) and, with no BAM at all, transcriptome alignments
//! pushed in memory by a fused aligner ([`FragmentSink`], [`quantify_in_memory`],
//! [`run_in_memory`]). Both give bit-identical results for the same records.
use std::io;
use std::path::{Path, PathBuf};

mod fld;
mod fragment;
mod fxhash;
mod inference;
mod input;
mod intake;
mod library;
mod metadata;
pub use intake::{FragmentBatch, FragmentSink, TranscriptAlignment};
pub use library::LibraryType;
mod output;
pub use output::GeneMap;

use fragment::{Hit, Status};
pub use fragment::fragment_name;
use bmb_mem::HostArray;

/// The nf-core alignment quantification inputs. `threads` controls inference
/// scheduling, never reduction boundaries. BGZF inflate, the BAM scan workers,
/// the placement-weight pass and the gene-map parse use all available cores;
/// their integer/keyed reductions are exact in any grouping.
#[derive(Clone, Debug)]
pub struct Options {
    pub transcripts: PathBuf,
    pub alignments: PathBuf,
    pub gene_map: Option<PathBuf>,
    pub output: PathBuf,
    pub lib_type: String,
    /// Incompatible placements are dropped when <= 0; otherwise weighted by this prior.
    pub incompat_prior: f64,
    pub threads: usize,
}

/// One transcriptome reference, in the order transcript ids index (BAM `@SQ`
/// order; STAR's `transcriptInfo.tab` order for its transcriptome BAM).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TranscriptInfo {
    pub name: String,
    pub len: u32,
}

/// Quantification settings for the in-memory intake: [`Options`] without the
/// BAM and FASTA paths. `lib_type` is the raw `--libType` string (its exact
/// spelling matters, as it does for Salmon: lowercase `a` stays unresolved).
#[derive(Clone, Debug)]
pub struct InMemoryOptions {
    pub output: PathBuf,
    pub lib_type: String,
    /// Incompatible placements are dropped when <= 0; otherwise weighted by this prior.
    pub incompat_prior: f64,
    pub threads: usize,
}

/// Where [`run_in_memory`] gets transcript-to-gene mappings for `quant.genes.sf`.
#[derive(Clone, Copy, Debug)]
pub enum GeneMapSource<'a> {
    /// A GTF/GFF or two-column TSV (optionally gzipped), parsed during inference
    /// exactly as `-g` is.
    Path(&'a Path),
    /// A map already loaded once (for example while STAR ran) and shared.
    Loaded(&'a GeneMap),
}

/// Unrounded transcript estimates, in BAM `@SQ` (transcript id) order.
#[derive(Debug)]
pub struct Quantification {
    pub names: Vec<String>,
    pub lengths: HostArray<u32>,
    pub effective_lengths: HostArray<f64>,
    pub counts: HostArray<f64>,
    pub tpm: HostArray<f64>,
    pub num_processed: u64,
    pub num_mapped: u64,
    pub num_compatible: u64,
    pub num_incompatible: u64,
    pub format_counts: [u64; 12],
    /// Canonical format used by filtering; A (or a) if detection was unresolved.
    pub expected_format: String,
    pub num_eq_classes: usize,
    pub iterations: u32,
    pub converged: bool,
    pub unique: HostArray<u32>,
    pub ambiguous: HostArray<u32>,
    /// Normalized fragment probabilities indexed by lengths 0..=1000.
    pub fragment_pmf: Vec<f64>,
    fragment_mean: f64,
    detected_format: Option<LibraryType>,
    num_orphans: u64,
    dropped_mass: f64,
    scores: fragment::ScoreTags,
    programs: Vec<metadata::Program>,
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

/// Quantify without writing files. One BAM pass tallies the fragment model and
/// retains compact placements in HostBuf-backed chunks; no BAM records, FASTA
/// sequences, or intermediate RAD need to stay in memory.
pub fn quantify(options: &Options) -> io::Result<Quantification> {
    let (q, ()) = quantify_inner(options, || Ok(()))?;
    Ok(q)
}

/// The quantification inputs both intakes share.
struct Settings<'a> {
    lib_type: &'a str,
    requested: LibraryType,
    incompat_prior: f64,
    threads: usize,
}

impl<'a> Settings<'a> {
    fn new(lib_type: &'a str, incompat_prior: f64, threads: usize) -> io::Result<Self> {
        let requested: LibraryType = lib_type.parse()?;
        if threads == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "threads must be positive",
            ));
        }
        Ok(Self {
            lib_type,
            requested,
            incompat_prior,
            threads,
        })
    }
}

fn quantify_inner<T, F>(options: &Options, during_inference: F) -> io::Result<(Quantification, T)>
where
    T: Send,
    F: FnOnce() -> io::Result<T> + Send,
{
    let settings = Settings::new(&options.lib_type, options.incompat_prior, options.threads)?;
    // BMB_QUANT_INFERENCE_TIMING also prints input and output phase times.
    let mut clock =
        std::env::var_os("BMB_QUANT_INFERENCE_TIMING").map(|_| std::time::Instant::now());
    let phase = |label: &str, start: &mut Option<std::time::Instant>| {
        if let Some(t) = start {
            eprintln!(
                "salmon-quant timing: {label} {:.3}s",
                t.elapsed().as_secs_f64()
            );
            *t = std::time::Instant::now();
        }
    };
    let (header, fragments, tally) = fragment::scan_with_header_hook(&options.alignments, |h| {
        input::validate_fasta(&options.transcripts, h)
    })?;
    phase("input scan + validate fasta", &mut clock);
    let lengths = HostArray::collect_exact(header.refs.iter().map(|r| r.len))?;
    let names = header
        .refs
        .iter()
        .map(|r| String::from_utf8_lossy(&r.name).into_owned())
        .collect();
    let (mut quantification, side) = quantify_fragments(
        &settings,
        names,
        lengths,
        fragments,
        tally,
        &mut clock,
        during_inference,
    )?;
    quantification.programs = metadata::programs(&header.text);
    Ok((quantification, side))
}

/// Quantify fragments pushed in memory, without writing files. `transcripts`
/// are indexed by the pushed transcript ids; `options.output` is not used.
pub fn quantify_in_memory(
    transcripts: &[TranscriptInfo],
    sink: FragmentSink,
    options: &InMemoryOptions,
) -> io::Result<Quantification> {
    let (q, ()) = quantify_in_memory_inner(transcripts, sink, options, || Ok(()))?;
    Ok(q)
}

/// Quantify fragments pushed in memory and write the same files as [`run`]:
/// `quant.sf`, optional `quant.genes.sf`, `lib_format_counts.json` and `aux_info`.
pub fn run_in_memory(
    transcripts: &[TranscriptInfo],
    sink: FragmentSink,
    options: &InMemoryOptions,
    gene_map: Option<GeneMapSource<'_>>,
) -> io::Result<Quantification> {
    run_in_memory_with_reports(transcripts, sink, options, gene_map, None)
}

/// Publish Salmon's alignment-mode reports using the nf-core staged names.
/// STAR TranscriptomeSAM has no program records in its header.
pub fn run_star_salmon(
    transcripts: &[TranscriptInfo],
    sink: FragmentSink,
    options: &InMemoryOptions,
    gene_map: &GeneMap,
    sample: &str,
) -> io::Result<Quantification> {
    run_in_memory_with_reports(
        transcripts, sink, options, Some(GeneMapSource::Loaded(gene_map)), Some(sample),
    )
}

fn run_in_memory_with_reports(
    transcripts: &[TranscriptInfo],
    sink: FragmentSink,
    options: &InMemoryOptions,
    gene_map: Option<GeneMapSource<'_>>,
    sample: Option<&str>,
) -> io::Result<Quantification> {
    let reporting = sample.map(|_| metadata::Clock::start());
    if let Some(GeneMapSource::Loaded(map)) = gene_map {
        map.check_nonempty()?;
    }
    let path = match gene_map {
        Some(GeneMapSource::Path(path)) => Some(path),
        _ => None,
    };
    let (quantification, parsed) =
        quantify_in_memory_inner(transcripts, sink, options, move || {
            path.map(GeneMap::load).transpose()
        })?;
    let map = match gene_map {
        Some(GeneMapSource::Loaded(map)) => Some(map),
        _ => parsed.as_ref(),
    };
    let run = reporting.map(metadata::Clock::finish);
    write_outputs(&options.output, &quantification, map)?;
    if let Some((sample, run)) = sample.zip(run) {
        metadata::write(
            &options.output,
            &format!("{sample}.Aligned.toTranscriptome.out.bam"),
            "genome.transcripts.fa",
            sample,
            &options.lib_type,
            &quantification,
            run,
        )?;
    }
    Ok(quantification)
}

fn quantify_in_memory_inner<T, F>(
    transcripts: &[TranscriptInfo],
    sink: FragmentSink,
    options: &InMemoryOptions,
    during_inference: F,
) -> io::Result<(Quantification, T)>
where
    T: Send,
    F: FnOnce() -> io::Result<T> + Send,
{
    let settings = Settings::new(&options.lib_type, options.incompat_prior, options.threads)?;
    if transcripts.is_empty() {
        return Err(invalid("transcriptome has no transcripts"));
    }
    if sink.num_transcripts() != transcripts.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "fragment sink built for {} transcripts, given {}",
                sink.num_transcripts(),
                transcripts.len()
            ),
        ));
    }
    let mut clock =
        std::env::var_os("BMB_QUANT_INFERENCE_TIMING").map(|_| std::time::Instant::now());
    let lengths = HostArray::collect_exact(transcripts.iter().map(|t| t.len))?;
    let names = transcripts.iter().map(|t| t.name.clone()).collect();
    let (fragments, tally) = sink.into_parts();
    quantify_fragments(
        &settings,
        names,
        lengths,
        fragments,
        tally,
        &mut clock,
        during_inference,
    )
}

/// Check that every transcript appears in the transcriptome FASTA, as the BAM
/// path checks every `@SQ` name. Run it alongside alignment; it scans the file once.
pub fn validate_transcripts_fasta(fasta: &Path, transcripts: &[TranscriptInfo]) -> io::Result<()> {
    let names: Vec<&[u8]> = transcripts.iter().map(|t| t.name.as_bytes()).collect();
    input::validate_fasta_names(fasta, &names, "transcript")
}

/// Write `quant.sf`, optional `quant.genes.sf`, `lib_format_counts.json` and
/// the `aux_info` files for a finished quantification into `output`.
pub fn write_outputs(
    output: &Path,
    q: &Quantification,
    gene_map: Option<&GeneMap>,
) -> io::Result<()> {
    if let Some(map) = gene_map {
        map.check_nonempty()?;
    }
    output::write_with_gene_map(output, q, gene_map)
}

/// Core quantification from transcript names and lengths, the compact
/// fragment store, and pre-RAD tallies. Both intakes (the BAM scanner and the
/// in-memory sink) end here, so weighting, equivalence classes, VBEM and the
/// outputs cannot differ between them.
fn quantify_fragments<T, F>(
    settings: &Settings<'_>,
    names: Vec<String>,
    lengths: HostArray<u32>,
    fragments: fragment::Fragments,
    tally: fragment::Tally,
    clock: &mut Option<std::time::Instant>,
    during_inference: F,
) -> io::Result<(Quantification, T)>
where
    T: Send,
    F: FnOnce() -> io::Result<T> + Send,
{
    let phase = |label: &str, start: &mut Option<std::time::Instant>| {
        if let Some(t) = start {
            eprintln!(
                "salmon-quant timing: {label} {:.3}s",
                t.elapsed().as_secs_f64()
            );
            *t = std::time::Instant::now();
        }
    };
    let fragment::Tally {
        num_processed,
        opposite,
        same,
        detection: detection_counts,
        scores,
    } = tally;
    let distribution =
        fld::Distribution::new(if opposite.iter().sum::<u64>() >= same.iter().sum() {
            &opposite
        } else {
            &same
        });
    let requested = settings.requested;
    let effective_lengths = HostArray::collect_exact(
        lengths
            .iter()
            .map(|&l| distribution.effective_length(l as usize)),
    )?;
    // Keep the upstream raw-string mode decisions (including lowercase A's
    // unresolved behavior), separately from its case-insensitive format parser.
    let paired = !matches!(settings.lib_type, "U" | "SF" | "SR" | "S");
    let detected = library::detect(&detection_counts);
    let expected = if settings.lib_type == "A" {
        detected
    } else if requested == LibraryType::Auto {
        None
    } else {
        Some(requested)
    };
    let expected_format = if requested == LibraryType::Auto {
        expected
            .map(|f| f.as_str().to_owned())
            .unwrap_or_else(|| settings.lib_type.to_owned())
    } else {
        requested.as_str().to_owned()
    };
    // Each fragment's weights are a pure function of the frozen model; every
    // accumulator is an integer (or a key-ordered integer class map), so
    // fragment ranges are processed in parallel by a fixed per-core worker pool
    // (avoiding excess partial hash tables) and merged exactly.
    let second = Second {
        expected,
        incompat_prior: settings.incompat_prior,
        incompat_prior_ln: if settings.incompat_prior > 0.0 {
            settings.incompat_prior.ln()
        } else {
            0.0
        },
        lengths: &lengths,
        distribution: &distribution,
        paired,
    };
    let ranges = fragments.ranges();
    let num_workers = std::thread::available_parallelism()
        .map_or(1, usize::from)
        .min(ranges.len().max(1));
    let next_range = std::sync::atomic::AtomicUsize::new(0);
    let partials: Vec<Visited> = std::thread::scope(|s| {
        let handles: Vec<_> = (0..num_workers)
            .map(|_| {
                let fragments = &fragments;
                let ranges = &ranges;
                let second = &second;
                let next_range = &next_range;
                s.spawn(move || {
                    let mut acc = Visited::default();
                    loop {
                        let idx = next_range.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if idx >= ranges.len() {
                            break;
                        }
                        fragments
                            .visit_range(ranges[idx].clone(), |hits| second.visit(hits, &mut acc));
                    }
                    acc
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("second-pass worker panicked"))
            .collect()
    });
    phase("placement weights + eq-class build", clock);
    drop(fragments);
    let mut format_counts = [0u64; 12];
    let mut num_mapped = 0u64;
    let mut num_compatible = 0u64;
    let mut num_incompatible = 0u64;
    let mut num_orphans = 0;
    let mut builders = Vec::with_capacity(partials.len());
    for part in partials {
        for (a, b) in format_counts.iter_mut().zip(part.format_counts) {
            *a += b;
        }
        num_mapped += part.num_mapped;
        num_compatible += part.num_compatible;
        num_incompatible += part.num_incompatible;
        num_orphans += part.num_orphans;
        builders.push(part.builder);
    }
    let classes = inference::Builder::merge_and_finish(builders, &effective_lengths);
    phase("eq-class finish", clock);
    let n = lengths.len();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(settings.threads)
        .build()
        .map_err(io::Error::other)?;
    let (infer_res, side_res) = std::thread::scope(|s| {
        let side = s.spawn(during_inference);
        let infer = pool.install(|| inference::optimize(&classes, n));
        (infer, side.join().expect("inference side task panicked"))
    });
    let (counts, iterations, converged, dropped_mass) = infer_res?;
    let side_val = side_res?;
    phase("inference", clock);
    let mut unique = HostArray::<u32>::zeroed(n)?;
    let mut ambiguous = HostArray::<u32>::zeroed(n)?;
    for c in &classes {
        let bins = if c.tids.len() == 1 {
            &mut unique
        } else {
            &mut ambiguous
        };
        for &t in &c.tids {
            bins[t] = bins[t].wrapping_add(c.count as u32);
        }
    }
    let rates = HostArray::collect_exact(
        counts
            .iter()
            .zip(effective_lengths.iter())
            .map(|(c, l)| if *l > 0.0 { c / l } else { 0.0 }),
    )?;
    let total: f64 = rates.iter().sum();
    let tpm = HostArray::collect_exact(
        rates
            .iter()
            .map(|r| if total > 0.0 { r / total * 1e6 } else { 0.0 }),
    )?;
    Ok((
        Quantification {
            names,
            lengths,
            effective_lengths,
            counts,
            tpm,
            num_processed,
            num_mapped,
            num_compatible,
            num_incompatible,
            format_counts,
            expected_format,
            num_eq_classes: classes.len(),
            iterations,
            converged,
            unique,
            ambiguous,
            fragment_pmf: distribution.pmf.iter().map(|p| p.exp()).collect(),
            fragment_mean: distribution.mean,
            detected_format: (if paired { detected } else { None }).or_else(|| {
                (!matches!(settings.lib_type, "A" | "IU" | "U")).then_some(requested)
                    .filter(|f| *f != LibraryType::Auto)
            }),
            num_orphans,
            dropped_mass,
            scores,
            programs: Vec::new(),
        },
        side_val,
    ))
}

/// The frozen inputs of the second (placement-weight) pass.
struct Second<'a> {
    expected: Option<LibraryType>,
    incompat_prior: f64,
    incompat_prior_ln: f64,
    lengths: &'a [u32],
    distribution: &'a fld::Distribution,
    paired: bool,
}

/// Reusable per-worker scratch buffers so `Second::visit` performs zero
/// per-fragment heap allocations.
#[derive(Default)]
struct SecondScratch {
    raw_weights: Vec<(usize, f64)>,
    tids: Vec<usize>,
    logs: Vec<f64>,
    norm_weights: Vec<f64>,
}

/// Second-pass accumulators: all integer, merged exactly in any grouping.
#[derive(Default)]
struct Visited {
    builder: inference::Builder,
    scratch: SecondScratch,
    format_counts: [u64; 12],
    num_mapped: u64,
    num_compatible: u64,
    num_incompatible: u64,
    num_orphans: u64,
}

#[inline]
fn stable_sort_by_tid(weights: &mut [(usize, f64)]) {
    if weights.len() <= 1 || weights.is_sorted_by_key(|w| w.0) {
        return;
    }
    if weights.len() <= 24 {
        for i in 1..weights.len() {
            let mut j = i;
            while j > 0 && weights[j - 1].0 > weights[j].0 {
                weights.swap(j - 1, j);
                j -= 1;
            }
        }
    } else {
        weights.sort_by_key(|w| w.0);
    }
}

impl Second<'_> {
    fn visit(&self, hits: &[Hit], acc: &mut Visited) {
        let expected = self.expected;
        if hits.is_empty() {
            return;
        }
        let mut mask = 0u16;
        let mut compatible = false;
        let mut best = i32::MIN;
        for hit in hits {
            mask |= 1 << hit.format();
            compatible |= expected.is_some_and(|f| f.compatible(hit));
            if hit.score > best {
                best = hit.score;
            }
        }
        while mask != 0 {
            let i = mask.trailing_zeros() as usize;
            acc.format_counts[i] += 1;
            mask &= mask - 1;
        }
        if expected.is_some() {
            if compatible {
                acc.num_compatible += 1;
            } else {
                acc.num_incompatible += 1;
            }
        }
        let scratch = &mut acc.scratch;
        scratch.raw_weights.clear();
        let mut any_pair = false;
        let mut any_orphan = false;
        for hit in hits {
            let incompatible = expected.is_some_and(|f| !f.compatible(hit));
            if incompatible && self.incompat_prior <= 0.0 {
                continue;
            }
            let mut weight =
                placement_log_weight(hit, best, self.lengths, self.distribution, self.paired);
            if incompatible {
                weight += self.incompat_prior_ln;
            }
            any_pair |= hit.status == Status::Pair;
            any_orphan |= matches!(hit.status, Status::Left | Status::Right);
            scratch.raw_weights.push((hit.tid, weight));
        }
        if scratch.raw_weights.is_empty() {
            return;
        }
        acc.num_mapped += 1;
        acc.num_orphans += u64::from(any_orphan && !any_pair);
        if scratch.raw_weights.len() == 1 {
            let (tid, w) = scratch.raw_weights[0];
            if w.is_finite() {
                acc.builder.add_singleton_unit(tid);
                return;
            }
        }
        stable_sort_by_tid(&mut scratch.raw_weights);
        scratch.tids.clear();
        scratch.logs.clear();
        for run in scratch.raw_weights.chunk_by(|a, b| a.0 == b.0) {
            scratch.tids.push(run[0].0);
            if run.len() == 1 {
                let w = run[0].1;
                scratch.logs.push(if w.is_finite() {
                    w + 0.0
                } else if w == f64::NEG_INFINITY {
                    w
                } else {
                    f64::NAN
                });
            } else {
                let max = run.iter().map(|w| w.1).fold(f64::NEG_INFINITY, f64::max);
                scratch.logs.push(if max == f64::NEG_INFINITY {
                    max
                } else {
                    max + run.iter().map(|w| (w.1 - max).exp()).sum::<f64>().ln()
                });
            }
        }
        if scratch.logs.len() == 1 && scratch.logs[0].is_finite() {
            acc.builder.add_singleton_unit(scratch.tids[0]);
            return;
        }
        let max = scratch
            .logs
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max);
        scratch.norm_weights.clear();
        let mut total = 0.0f64;
        for &l in &scratch.logs {
            let e = (l - max).exp();
            scratch.norm_weights.push(e);
            total += e;
        }
        if total > 0.0 {
            for w in &mut scratch.norm_weights {
                *w /= total;
            }
        }
        acc.builder.add_slice(&scratch.tids, &scratch.norm_weights);
    }
}

fn placement_log_weight(
    h: &Hit,
    best: i32,
    lengths: &[u32],
    d: &fld::Distribution,
    paired: bool,
) -> f64 {
    let len = lengths[h.tid] as usize;
    let score = -(best - h.score) as f64;
    let reference_mass = d.cmf[len.clamp(1, fld::MAX)];
    let fragment_mass = if h.status == Status::Pair && h.length > 0 && h.length != u16::MAX as usize
    {
        d.pmf[h.length.min(len.max(1)).min(fld::MAX)] - reference_mass
    } else if !paired {
        0.0
    } else {
        let read_length = if h.length == u16::MAX as usize {
            0
        } else {
            h.length
        };
        let bound = if h.forward {
            len.saturating_sub(h.pos)
        } else {
            (h.pos + read_length).min(len)
        };
        if reference_mass == f64::NEG_INFINITY {
            -1e10
        } else {
            d.cmf[bound.min(fld::MAX)] - reference_mass
        }
    };
    score + fragment_mass
}

/// Quantify and write quant.sf, optional quant.genes.sf, and auxiliary files.
pub fn run(options: &Options) -> io::Result<Quantification> {
    let reporting = metadata::Clock::start();
    let gene_map_path = options.gene_map.as_deref();
    let (quantification, gene_map) = quantify_inner(options, move || {
        gene_map_path.map(GeneMap::load).transpose()
    })?;
    let start =
        std::env::var_os("BMB_QUANT_INFERENCE_TIMING").map(|_| std::time::Instant::now());
    let run = reporting.finish();
    output::write_with_gene_map(&options.output, &quantification, gene_map.as_ref())?;
    metadata::write(
        &options.output,
        &options.alignments.to_string_lossy(),
        &options.transcripts.to_string_lossy(),
        &options.output.to_string_lossy(),
        &options.lib_type,
        &quantification,
        run,
    )?;
    if let Some(t) = start {
        eprintln!(
            "salmon-quant timing: output {:.3}s",
            t.elapsed().as_secs_f64()
        );
    }
    Ok(quantification)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn as_penalty_and_orphan_bounds_affect_likelihoods() {
        let d = fld::Distribution::new(&vec![0; fld::MAX + 1]);
        let mut h = Hit {
            tid: 0,
            pos: 100,
            forward: false,
            mate_forward: true,
            length: 250,
            score: 100,
            status: Status::Pair,
        };
        let best = placement_log_weight(&h, 100, &[2000], &d, true);
        h.score = 97;
        let worse = placement_log_weight(&h, 100, &[2000], &d, true);
        assert_eq!(worse, best - 3.0);
        h.status = Status::Left;
        h.length = 75;
        h.pos = 1000;
        let ample = placement_log_weight(&h, 100, &[2000], &d, true);
        h.pos = 0;
        let bounded = placement_log_weight(&h, 100, &[2000], &d, true);
        assert!(bounded < ample - 1.0);
        // A saturated proper-pair length becomes RAD's unpaired sentinel;
        // the ambiguous length bound then has no read-length information.
        h.status = Status::Pair;
        h.length = u16::MAX as usize;
        assert!(placement_log_weight(&h, 100, &[2000], &d, true) < ample - 1.0);
        // Single-end libraries do not use an orphan-length penalty.
        h.status = Status::Single;
        assert_eq!(placement_log_weight(&h, 100, &[2000], &d, false), -3.0);
    }
}
