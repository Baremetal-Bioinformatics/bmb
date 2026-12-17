//! Deterministic parallel STAR 2.7.11b alignment orchestrator (Phases 1–4).
//!
//! Supports:
//! - Startup GTF / SJDB junction insertion (`--sjdbGTFfile`, `--sjdbFileChrStartEnd`)
//! - Single-pass (`--twopassMode None`) and two-pass (`--twopassMode Basic`) alignment
//! - Transcriptome projection (`--quantMode TranscriptomeSAM`) with exact `std::mt19937`
//!   primary-flag schedule in deterministic input read order
//! - Both disk FASTQ input ([`DiskFastxSource`]) and in-memory trimmed read pairs
//!   ([`crate::fastq::InMemoryReadPairSource`])
//! - Pluggable output sinks ([`AlignOutputSink`]: [`DiskBamSink`], [`NoopSink`], or in-memory
//!   fused pipelines)

use std::fs;
use std::io;
use std::num::NonZeroUsize;
use std::path::PathBuf;
use std::sync::{Mutex, mpsc};
use std::thread;
use std::time::{Duration, Instant};

use rayon::{iter::Either, prelude::*};

use crate::fastq::{DiskFastxSource, ReadBatchSource};
use crate::filter::{AlignResult, MapOutcome, select_and_filter};
use crate::gtf::{GtfTables, parse_gtf, write_gtf_tables};
use crate::index::StarIndex;
use crate::params::{StarParams, TwoPassMode};
use crate::seed::{
    EncodedRead, SEED_GROUP_READS, SeedResult, SeedWorkspace, WaveSeedBatcher, WaveSeedTiming, WaveSeedWorkspace,
    seed_reads,
};
use crate::sink::{AlignOutputSink, AlignmentOutput, DiskBamSink, MappedRead, NoopSink};
use crate::sj::{OutSj, SjEntry, filter_sj, write_sj_out_tab};
use crate::sjdb_insert::{SjdbInsertReport, SjdbLoci, sjdb_insert_pass2, sjdb_insert_startup};
use crate::stats::StarStats;
use crate::stitch::{StitchResult, Transcript, stitch_windows_that_matter};
use crate::transcriptome::{
    Mt19937, Transcriptome, assign_transcriptome_primary, project_read_to_transcriptome,
};
use crate::window::{WindowWorkspace, warm_index};

pub const DEFAULT_BATCH_SIZE: NonZeroUsize = NonZeroUsize::new(8192).unwrap();
/// Reads whose index entries are loaded together, few enough to stay in the cache.
const WARM_READS: usize = 32;
pub const DEFAULT_GPU_BATCH_SIZE: NonZeroUsize = NonZeroUsize::new(16384).unwrap();

/// Mapping execution settings. The default uses the per-worker CPU seed loop.
#[derive(Clone, Copy)]
pub struct MappingOptions<'a> {
    pub batch_size: NonZeroUsize,
    pub wavefront: Option<&'a dyn WaveSeedBatcher>,
}

impl Default for MappingOptions<'_> {
    fn default() -> Self {
        Self {
            batch_size: DEFAULT_BATCH_SIZE,
            wavefront: None,
        }
    }
}

/// Wall time of one pass, including input, alignment, and pass output.
#[derive(Debug, Default)]
pub struct MappingPassTiming {
    pub wall: Duration,
    pub wavefront: Option<WaveSeedTiming>,
    // Sum of batch durations for each stage. Prefetched input and GPU seeding can
    // overlap CPU mapping, so their sum can exceed pass wall time.
    pub read: Duration,
    pub seed: Duration,
    pub stitch_tx: Duration,
    /// Statistics, primary draws and the sink, which overlap the next batch's mapping.
    pub commit_and_sink: Duration,
    /// Time within commit spent merging statistics and reducing junctions.
    pub stats_and_junctions: Duration,
}

/// Output summary of a single-pass STAR alignment run (`run_single_pass`).
#[derive(Debug)]
pub struct SinglePassSummary {
    pub stats: StarStats,
    pub junctions: Vec<SjEntry>,
    pub elapsed_secs: f64,
}

/// Output summary of a full single-pass or two-pass + transcriptome STAR alignment run.
#[derive(Debug)]
pub struct AlignRunSummary {
    pub stats: StarStats,
    pub junctions: Vec<SjEntry>,
    pub pass1_stats: Option<StarStats>,
    pub pass1_junctions: Option<Vec<SjEntry>>,
    pub startup_insert: Option<SjdbInsertReport>,
    pub pass2_insert: Option<SjdbInsertReport>,
    pub pass1_timing: Option<MappingPassTiming>,
    pub final_pass_timing: MappingPassTiming,
    pub sjdb_insert_time: Duration,
    pub elapsed_secs: f64,
}

/// Reusable scratch for a mapping chunk.
struct WorkerScratch {
    window_ws: WindowWorkspace,
    stitch_res: StitchResult,
    stitch_buffers: Vec<Vec<Transcript>>,
    align_res: AlignResult,
    /// Seeds of the chunk's reads, unless a wavefront found them.
    seeds: Vec<SeedResult>,
    seeding: SeedWorkspace,
    /// Genome positions to load ahead of stitching.
    starts: Vec<usize>,
}

impl WorkerScratch {
    fn new(win_bin_n: usize) -> Self {
        Self {
            window_ws: WindowWorkspace::new(win_bin_n),
            stitch_res: StitchResult::default(),
            stitch_buffers: Vec::new(),
            align_res: AlignResult::default(),
            seeds: Vec::new(),
            seeding: SeedWorkspace::default(),
            starts: Vec::new(),
        }
    }
}

/// Per-sub-chunk alignment output collected before deterministic ordered commit.
#[derive(Default)]
struct ChunkOutput {
    sj: OutSj,
    stats: StarStats,
    seed_time: Duration,
    stitch_time: Duration,
}

/// A stitched batch on its way to the sink, or its buffers on their way back.
#[derive(Default)]
struct StitchedBatch {
    reads: Vec<EncodedRead>,
    /// At least one slot per read.
    mapped: Vec<MappedRead>,
    /// Mapped reads in each chunk, which is how many primary draws it makes.
    draws: Vec<usize>,
}

/// Align one read using reusable thread-local scratch (`ReadAlign_oneRead.cpp` + `mapOneRead` +
/// `multMapSelect` + `mappedFilter` + `quantTranscriptome` projection).
#[allow(clippy::too_many_arguments)]
fn align_one_read_into(
    read_idx: usize,
    read: &EncodedRead,
    index: &StarIndex,
    transcriptome: Option<&Transcriptome>,
    params: &StarParams,
    scratch: &mut WorkerScratch,
    seed: &SeedResult,
    output: AlignmentOutput,
    mapped_out: Option<&mut MappedRead>,
    sj_out: &mut OutSj,
    stats: &mut StarStats,
) {
    stats.read_n += 1;
    stats.read_bases += (read.read_length[0] + read.read_length[1]) as u64;

    if read.l_read >= params.out_filter_match_nmin && seed.n_split > 0 && seed.n_a > 0 {
        scratch
            .window_ws
            .build_windows(index, &seed.pieces, read.l_read, params);
        stitch_windows_that_matter(
            &scratch.window_ws,
            read,
            index,
            params,
            &mut scratch.stitch_res,
            &mut scratch.stitch_buffers,
        );
    } else {
        scratch
            .stitch_res
            .recycle_windows(&mut scratch.stitch_buffers);
    }

    let outcome = select_and_filter(
        &scratch.stitch_res,
        read,
        index,
        params,
        &mut scratch.align_res,
    );

    match outcome {
        MapOutcome::Mapped => {
            let n_tr = scratch.align_res.n_tr;
            if n_tr > 1 {
                stats.mapped_reads_m += 1;
            } else if n_tr == 1 {
                stats.mapped_reads_u += 1;
                stats.record_unique_transcript(&scratch.align_res.alignments[0], read.l_read);
            }
            sj_out.record_read(&scratch.align_res.alignments, params);
        }
        MapOutcome::UnmappedOther => stats.unmapped_other += 1,
        MapOutcome::UnmappedShort => stats.unmapped_short += 1,
        MapOutcome::UnmappedMismatch => stats.unmapped_mismatch += 1,
        MapOutcome::UnmappedMulti => stats.unmapped_multi += 1,
    }

    if outcome != MapOutcome::Mapped {
        stats.unmapped_all += 1;
    }
    if let Some(mapped) = mapped_out {
        mapped.reset(read_idx, outcome);
        if outcome == MapOutcome::Mapped {
            if let Some(tr) = transcriptome {
                project_read_to_transcriptome(
                    tr,
                    read,
                    &scratch.align_res.alignments,
                    index,
                    params,
                    &mut mapped.transcriptome,
                );
            }
            if output.genomic() {
                mapped.genomic.clone_from(&scratch.align_res.alignments);
            }
        }
    }
}

struct BatchReader {
    batch_size: usize,
    remaining: Option<u64>,
}

#[derive(Default)]
struct MappingBatch {
    reads: Vec<EncodedRead>,
    seeds: Vec<SeedResult>,
    read_time: Duration,
    wave_time: Option<WaveSeedTiming>,
}

impl BatchReader {
    fn read(
        &mut self,
        source: &mut dyn ReadBatchSource,
        params: &StarParams,
        batch: &mut MappingBatch,
    ) -> io::Result<bool> {
        let want = self
            .remaining
            .unwrap_or(u64::MAX)
            .min(self.batch_size as u64) as usize;
        if want == 0 {
            return Ok(false);
        }
        let start = Instant::now();
        let n = source.next_batch(want, params, &mut batch.reads)?;
        batch.read_time = start.elapsed();
        if let Some(remaining) = &mut self.remaining {
            *remaining = remaining.saturating_sub(n as u64);
        }
        Ok(n != 0)
    }
}

impl MappingBatch {
    fn seed_wavefront(
        &mut self,
        backend: &dyn WaveSeedBatcher,
        workspace: &mut WaveSeedWorkspace,
        index: &StarIndex,
        params: &StarParams,
    ) -> io::Result<()> {
        // The device takes 16-bit lengths, and no piece with an N in it, which only a limit on
        // the search length can cut. The mapper finds the seeds of such batches itself.
        let too_long = |read: &EncodedRead| read.l_read > usize::from(u16::MAX);
        if params.seed_search_lmax > 0 || self.reads.iter().any(too_long) {
            self.wave_time = None;
            return Ok(());
        }
        let (_, timing) = workspace.seed_batch(backend, index, params, &self.reads)?;
        workspace.swap_results(&mut self.seeds);
        self.wave_time = Some(timing);
        Ok(())
    }
}

/// Prefetched input, wavefront seeding, and ordered mapping/sink each own their batch.
/// The backend's workers take batches in turn and the mapper collects them in
/// the same turn, so batches stay in input order. Rendezvous channels bound work
/// ahead to one batch per thread and propagate downstream cancellation when
/// the receivers are dropped.
fn map_pipelined_batches<R>(
    source: &mut (dyn ReadBatchSource + Send),
    mut reader: BatchReader,
    index: &StarIndex,
    params: &StarParams,
    backend: Option<&dyn WaveSeedBatcher>,
    consume: impl FnOnce(&mut dyn FnMut(&mut MappingBatch) -> io::Result<bool>) -> io::Result<R>,
) -> io::Result<R> {
    let workers = backend.map_or(1, |backend| {
        backend.workers().clamp(1, params.run_thread_n.max(1))
    });
    thread::scope(|scope| {
        let (read_tx, read_rx): (Vec<_>, Vec<_>) =
            (0..workers).map(|_| mpsc::sync_channel(0)).unzip();
        let (reads_return, reads_reuse) = mpsc::sync_channel(workers + 1);
        thread::Builder::new()
            .name("star-read".into())
            .spawn_scoped(scope, move || {
                for read_tx in read_tx.iter().cycle() {
                    let mut batch = MappingBatch {
                        reads: reads_reuse.try_recv().unwrap_or_default(),
                        ..MappingBatch::default()
                    };
                    match reader.read(source, params, &mut batch) {
                        Ok(true) => {
                            if read_tx.send(Ok(batch)).is_err() {
                                break;
                            }
                        }
                        Ok(false) => break,
                        Err(err) => {
                            let _ = read_tx.send(Err(err));
                            break;
                        }
                    }
                }
            })?;

        let mut seeds_return = Vec::new();
        let ready = if let Some(backend) = backend {
            let mut ready = Vec::with_capacity(workers);
            for read_rx in read_rx {
                let (seed_tx, seed_rx) = mpsc::sync_channel(0);
                let (seeds_tx, seeds_reuse) = mpsc::sync_channel(1);
                ready.push(seed_rx);
                seeds_return.push(seeds_tx);
                thread::Builder::new()
                    .name("star-wavefront".into())
                    .spawn_scoped(scope, move || {
                        let mut workspace = WaveSeedWorkspace::default();
                        for batch in read_rx {
                            let prepared = batch.and_then(|mut batch| {
                                batch.seeds = seeds_reuse.try_recv().unwrap_or_default();
                                batch.seed_wavefront(backend, &mut workspace, index, params)?;
                                Ok(batch)
                            });
                            let failed = prepared.is_err();
                            if seed_tx.send(prepared).is_err() || failed {
                                break;
                            }
                        }
                    })?;
            }
            ready
        } else {
            read_rx
        };

        let mut turn = 0;
        consume(&mut |batch| {
            let _ = reads_return.try_send(std::mem::take(&mut batch.reads));
            if let Some(seeds_return) = seeds_return.get(turn) {
                let _ = seeds_return.try_send(std::mem::take(&mut batch.seeds));
            }
            let next = ready[turn].recv();
            turn = (turn + 1) % workers;
            match next {
                Ok(prepared) => {
                    *batch = prepared?;
                    Ok(true)
                }
                Err(_) => Ok(false),
            }
        })
    })
}

/// Internal mapping pass over `source`, streaming aligned batches into `sink`.
#[allow(clippy::too_many_arguments)]
fn execute_mapping_pass(
    index: &StarIndex,
    transcriptome: Option<&Transcriptome>,
    params: &StarParams,
    source: &mut dyn ReadBatchSource,
    sink: &mut dyn AlignOutputSink,
    max_reads: Option<u64>,
    pool: &rayon::ThreadPool,
    options: MappingOptions<'_>,
) -> io::Result<(StarStats, OutSj, MappingPassTiming)> {
    let start = Instant::now();
    let mut total_stats = StarStats::default();
    let mut total_sj = OutSj::new();
    let output = sink.alignment_output();
    let mut timing = MappingPassTiming {
        wavefront: options.wavefront.map(|_| WaveSeedTiming::default()),
        ..MappingPassTiming::default()
    };
    let batch_size = options.batch_size.get();
    let threads = params.run_thread_n.max(1);
    // Every batch waits for its last chunk, so keep chunks short, but not below what is searched
    // or loaded together.
    let group = if options.wavefront.is_some() { WARM_READS } else { SEED_GROUP_READS };
    let sub_chunk = (batch_size / (threads * 64)).next_multiple_of(group).max(group);
    let idle_scratch = Mutex::new(Vec::new());
    let mut chunk_outputs = Vec::new();

    // Send stitched batches through the sink in order, behind the mapper.
    let mut commit = |batches: mpsc::Receiver<StitchedBatch>, spare: mpsc::Sender<StitchedBatch>| {
        let mut rng = Mt19937::new(params.run_rng_seed);
        let mut busy = Duration::ZERO;
        for mut batch in batches {
            let start = Instant::now();
            let mapped = &mut batch.mapped[..batch.reads.len()];
            if transcriptome.is_some() {
                // One draw per mapped read, including empty projections.
                let mut chunk_rngs: Vec<_> = batch
                    .draws
                    .iter()
                    .map(|&draws| {
                        let chunk_rng = rng.clone();
                        rng.advance_uniform_draws(draws);
                        chunk_rng
                    })
                    .collect();
                pool.install(|| {
                    mapped
                        .par_chunks_mut(sub_chunk)
                        .zip(&mut chunk_rngs)
                        .for_each(|(reads, rng)| {
                            for m in reads {
                                if m.outcome == MapOutcome::Mapped {
                                    assign_transcriptome_primary(rng, &mut m.transcriptome);
                                }
                            }
                        });
                });
            }
            sink.on_batch(&batch.reads, mapped, index, transcriptome, params)?;
            busy += start.elapsed();
            let _ = spare.send(batch);
        }
        Ok::<_, io::Error>(busy)
    };

    let consume = |next: &mut dyn FnMut(&mut MappingBatch) -> io::Result<bool>| {
        thread::scope(|scope| {
            let (stitched, batches) = mpsc::sync_channel(0);
            let (spare_tx, spares) = mpsc::channel();
            let committer = output
                .collect()
                .then(|| {
                    thread::Builder::new()
                        .name("star-commit".into())
                        .spawn_scoped(scope, move || commit(batches, spare_tx))
                })
                .transpose()?;

            let mut batch = MappingBatch::default();
            let mut buffers = StitchedBatch::default();
            let result = loop {
                match next(&mut batch) {
                    Ok(true) => {}
                    Ok(false) => break Ok(()),
                    Err(err) => break Err(err),
                }
                timing.read += batch.read_time;
                if let Some(wave) = batch.wave_time {
                    timing.wavefront.as_mut().unwrap().accumulate(wave);
                    timing.seed += wave.wall;
                }
                let wave_seeds = batch.wave_time.map(|_| batch.seeds.as_slice());

                let map_start = Instant::now();
                let read_count = batch.reads.len();
                let chunk_count = read_count.div_ceil(sub_chunk);
                if chunk_count > chunk_outputs.len() {
                    chunk_outputs.resize_with(chunk_count, ChunkOutput::default);
                }
                if output.collect() && read_count > buffers.mapped.len() {
                    buffers.mapped.resize_with(read_count, MappedRead::empty);
                }
                let mapped = if output.collect() {
                    &mut buffers.mapped[..read_count]
                } else {
                    &mut []
                };
                pool.install(|| {
                    let mapped_chunks = if output.collect() {
                        Either::Left(mapped.par_chunks_mut(sub_chunk))
                    } else {
                        Either::Right((0..chunk_count).into_par_iter().map(|_| &mut [][..]))
                    };
                    batch
                        .reads
                        .par_chunks(sub_chunk)
                        .zip(&mut chunk_outputs)
                        .zip(mapped_chunks)
                        .enumerate()
                        // Or a thread keeps several chunks that no other can take from it.
                        .with_max_len(1)
                        .for_each(|(chunk_idx, ((slice, chunk), mapped))| {
                            let mut scratch = idle_scratch
                                .lock()
                                .unwrap()
                                .pop()
                                .unwrap_or_else(|| WorkerScratch::new(params.win_bin_n));
                            let base_idx = chunk_idx * sub_chunk;
                            let start = Instant::now();
                            let mut own_seeds = std::mem::take(&mut scratch.seeds);
                            let seeds = match wave_seeds {
                                Some(seeds) => &seeds[base_idx..base_idx + slice.len()],
                                None => {
                                    if own_seeds.len() < slice.len() {
                                        own_seeds.resize_with(slice.len(), SeedResult::default);
                                    }
                                    let seeds = &mut own_seeds[..slice.len()];
                                    seed_reads(index, slice, params, seeds, &mut scratch.seeding);
                                    seeds
                                }
                            };
                            chunk.seed_time = start.elapsed();

                            let mut mapped = mapped.iter_mut();
                            chunk.sj.entries.clear();
                            chunk.stats = StarStats::default();
                            for (local_i, (read, seed)) in slice.iter().zip(seeds).enumerate() {
                                if local_i.is_multiple_of(WARM_READS) {
                                    let ahead = seeds[local_i..].iter().take(WARM_READS);
                                    let pieces = ahead.flat_map(|seed| &seed.pieces);
                                    warm_index(index, pieces, &mut scratch.starts);
                                }
                                align_one_read_into(
                                    base_idx + local_i,
                                    read,
                                    index,
                                    transcriptome,
                                    params,
                                    &mut scratch,
                                    seed,
                                    output,
                                    mapped.next(),
                                    &mut chunk.sj,
                                    &mut chunk.stats,
                                );
                            }
                            chunk.sj.collapse();
                            chunk.stitch_time = start.elapsed() - chunk.seed_time;
                            scratch.seeds = own_seeds;
                            idle_scratch.lock().unwrap().push(scratch);
                        });
                });
                let map_time = map_start.elapsed();

                let commit_start = Instant::now();
                let chunks = &chunk_outputs[..chunk_count];
                let (mut seed_time, mut chunk_time) = (Duration::ZERO, Duration::ZERO);
                for chunk in chunks {
                    total_stats.add_assign(&chunk.stats);
                    total_sj.extend_from(&chunk.sj);
                    seed_time += chunk.seed_time;
                    chunk_time += chunk.seed_time + chunk.stitch_time;
                }
                if total_sj.entries.len() > 2_000_000 {
                    total_sj.collapse();
                }
                // Both run in the same tasks. Divide the wall time by the CPU time of each.
                let seed_wall = if wave_seeds.is_none() && !chunk_time.is_zero() {
                    map_time.mul_f64(seed_time.as_secs_f64() / chunk_time.as_secs_f64())
                } else {
                    Duration::ZERO
                };
                timing.seed += seed_wall;
                timing.stitch_tx += map_time.saturating_sub(seed_wall);
                timing.stats_and_junctions += commit_start.elapsed();

                if output.collect() {
                    buffers.reads = std::mem::take(&mut batch.reads);
                    buffers.draws.clear();
                    buffers.draws.extend(
                        chunks.iter().map(|c| (c.stats.read_n - c.stats.unmapped_all) as usize),
                    );
                    if stitched.send(std::mem::take(&mut buffers)).is_err() {
                        break Ok(()); // The committer stopped. Its error is below.
                    }
                    // The batch before the one just taken is finished.
                    buffers = spares.try_recv().unwrap_or_default();
                    batch.reads = std::mem::take(&mut buffers.reads);
                }
            };
            drop(stitched);
            let committed = committer.map(|committer| {
                committer
                    .join()
                    .unwrap_or_else(|panic| std::panic::resume_unwind(panic))
            });
            // Release the retained buffers on the mapping pool as well.
            let retained: Vec<_> =
                spares.try_iter().chain([buffers]).flat_map(|b| b.mapped).collect();
            if !retained.is_empty() {
                pool.install(|| {
                    retained.into_par_iter().with_min_len(sub_chunk).for_each(drop)
                });
            }
            timing.commit_and_sink =
                timing.stats_and_junctions + committed.transpose()?.unwrap_or_default();
            result
        })
    };

    let mut reader = BatchReader {
        batch_size,
        remaining: max_reads,
    };
    let shared = options.wavefront.map_or(Vec::new(), |backend| backend.index_buffers(index));
    bmb_gpu::with_registered(&shared, || match source.as_sendable() {
        Some(source) => {
            map_pipelined_batches(source, reader, index, params, options.wavefront, consume)
        }
        None => {
            let mut workspace = WaveSeedWorkspace::default();
            consume(&mut |batch| {
                if !reader.read(source, params, batch)? {
                    return Ok(false);
                }
                if let Some(backend) = options.wavefront {
                    batch.seed_wavefront(backend, &mut workspace, index, params)?;
                }
                Ok(true)
            })
        }
    })?;
    timing.wall = start.elapsed();
    Ok((total_stats, total_sj, timing))
}

/// Run full STAR 2.7.11b alignment (startup GTF/SJDB insertion, optional two-pass Pass 1 +
/// `sjdbInsertJunctions`, optional `TranscriptomeSAM` projection, and pluggable [`AlignOutputSink`]).
///
/// Works with either disk FASTQ ([`DiskFastxSource`]) or in-memory trimmed read pairs
/// ([`crate::fastq::InMemoryReadPairSource`]).
pub fn run_alignment(
    index: &mut StarIndex,
    params: &mut StarParams,
    source: &mut dyn ReadBatchSource,
    sink: &mut dyn AlignOutputSink,
    write_text_outputs: bool,
) -> io::Result<AlignRunSummary> {
    run_alignment_with_options(
        index,
        params,
        source,
        sink,
        write_text_outputs,
        MappingOptions::default(),
    )
}

/// Run STAR with explicit batch size and seed backend for every mapping pass.
pub fn run_alignment_with_options(
    index: &mut StarIndex,
    params: &mut StarParams,
    source: &mut dyn ReadBatchSource,
    sink: &mut dyn AlignOutputSink,
    write_text_outputs: bool,
    options: MappingOptions<'_>,
) -> io::Result<AlignRunSummary> {
    run_alignment_impl(index, params, source, sink, write_text_outputs, options)
}

fn run_alignment_impl(
    index: &mut StarIndex,
    params: &mut StarParams,
    source: &mut dyn ReadBatchSource,
    sink: &mut dyn AlignOutputSink,
    write_text_outputs: bool,
    options: MappingOptions<'_>,
) -> io::Result<AlignRunSummary> {
    let t0 = Instant::now();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(params.run_thread_n.max(1))
        .build()
        .map_err(io::Error::other)?;

    // 1. Parse `--sjdbGTFfile` if provided and perform startup SJDB insertion (`STAR.cpp` L147–150).
    let mut sjdb_loci = SjdbLoci::default();
    let write_sjdb_dir = params.write_sjdb_dir.clone();
    let gtf_tables: Option<GtfTables> = if let Some(gtf_path) = params.sjdb_gtf_file.clone() {
        let tables = pool.install(|| parse_gtf(&gtf_path, index, params))?;
        if let Some(dir) = write_sjdb_dir.as_deref() {
            write_gtf_tables(&tables, dir)?;
        }
        Some(tables)
    } else {
        None
    };

    let startup_insert_start = Instant::now();
    let startup_insert = if params.sjdb_insert_pass1() {
        let report = sjdb_insert_startup(
            index,
            params,
            &mut sjdb_loci,
            gtf_tables.as_ref(),
            write_sjdb_dir.as_deref(),
        )?;
        Some(report)
    } else {
        None
    };

    let mut sjdb_insert_time = if startup_insert.is_some() {
        startup_insert_start.elapsed()
    } else {
        Duration::ZERO
    };

    // 2. Two-pass Pass 1 (`STAR.cpp` L170, `twoPassRunPass1.cpp`).
    let (pass1_stats, pass1_junctions, pass2_insert, pass1_timing) =
        if params.twopass_mode == TwoPassMode::Basic {
            let pass1_start = Instant::now();
            let mut noop = NoopSink;
            let (p1_stats, p1_raw_sj, mut p1_timing) = execute_mapping_pass(
                index,
                None,
                params,
                source,
                &mut noop,
                params.twopass1_reads_n,
                &pool,
                options,
            )?;
            let pass1_output = Instant::now();
            let p1_junctions = filter_sj(p1_raw_sj, params);
            p1_timing.stats_and_junctions += pass1_output.elapsed();
            if let Some(p1_path) = params.write_pass1_sj_path.as_deref() {
                if let Some(parent) = p1_path.parent()
                    && !parent.as_os_str().is_empty()
                {
                    fs::create_dir_all(parent)?;
                }
                write_sj_out_tab(p1_path, &p1_junctions, index)?;
            }
            p1_timing.wall = pass1_start.elapsed();
            p1_timing.commit_and_sink += pass1_output.elapsed();
            let insert_start = Instant::now();
            let report = sjdb_insert_pass2(
                index,
                params,
                &mut sjdb_loci,
                &p1_junctions,
                write_sjdb_dir.as_deref(),
            )?;
            sjdb_insert_time += insert_start.elapsed();
            source.rewind()?;
            (
                Some(p1_stats),
                Some(p1_junctions),
                Some(report),
                Some(p1_timing),
            )
        } else {
            (None, None, None, None)
        };

    // 3. Build or load `Transcriptome` (`STAR.cpp` L172–175, `Transcriptome.cpp` L13).
    let transcriptome: Option<Transcriptome> =
        if params.quant_tr_sam && sink.alignment_output().transcriptome() {
            if let Some(tables) = gtf_tables.as_ref() {
                Some(Transcriptome::from_gtf_tables(tables))
            } else {
                Some(Transcriptome::load_from_dir(&index.genome_dir)?)
            }
        } else {
            None
        };

    // 4. Start sink (writes BAM headers when writing to disk) and run Pass 2 (or single pass).
    let final_pass_start = Instant::now();
    sink.on_annotation(gtf_tables.as_ref())?;
    sink.on_start(index, transcriptome.as_ref(), params)?;
    let sink_start_time = final_pass_start.elapsed();
    let (total_stats, total_sj, mut final_pass_timing) = execute_mapping_pass(
        index,
        transcriptome.as_ref(),
        params,
        source,
        sink,
        None,
        &pool,
        options,
    )?;
    let final_output = Instant::now();
    sink.finish()?;

    // 5. Collapse/filter final SJ.out.tab and write text outputs if requested.
    let final_junctions = Instant::now();
    let junctions = filter_sj(total_sj, params);
    final_pass_timing.stats_and_junctions += final_junctions.elapsed();
    if write_text_outputs && params.out_sj_yes {
        let sj_path = PathBuf::from(format!("{}SJ.out.tab", params.out_file_name_prefix));
        write_sj_out_tab(&sj_path, &junctions, index)?;
    }
    final_pass_timing.wall = final_pass_start.elapsed();
    let elapsed_secs = t0.elapsed().as_secs_f64();
    if write_text_outputs {
        let log_path = PathBuf::from(format!("{}Log.final.out", params.out_file_name_prefix));
        total_stats.write_log_final(&log_path, elapsed_secs)?;
    }

    final_pass_timing.commit_and_sink += sink_start_time + final_output.elapsed();
    Ok(AlignRunSummary {
        stats: total_stats,
        junctions,
        pass1_stats,
        pass1_junctions,
        startup_insert,
        pass2_insert,
        pass1_timing,
        final_pass_timing,
        sjdb_insert_time,
        elapsed_secs,
    })
}

/// Convenience driver for standard disk FASTQ -> disk BAM (`Aligned.out.bam`, optional
/// `Aligned.toTranscriptome.out.bam`), `SJ.out.tab`, and `Log.final.out`.
pub fn run_star_to_disk(
    index: &mut StarIndex,
    params: &mut StarParams,
    emit_genomic_bam: bool,
) -> io::Result<AlignRunSummary> {
    run_star_to_disk_with_options(index, params, emit_genomic_bam, MappingOptions::default())
}

/// Disk FASTQ and BAM driver with explicit mapping options.
pub fn run_star_to_disk_with_options(
    index: &mut StarIndex,
    params: &mut StarParams,
    emit_genomic_bam: bool,
    options: MappingOptions<'_>,
) -> io::Result<AlignRunSummary> {
    let mut source = DiskFastxSource::new(params.read_files_in.clone())?;
    let mut sink = DiskBamSink::new(emit_genomic_bam, params.quant_tr_sam);
    run_alignment_impl(index, params, &mut source, &mut sink, true, options)
}

/// Run single-pass STAR alignment (`--twopassMode None`) against an immutable [`StarIndex`],
/// writing `<prefix>Aligned.out.bam`, `<prefix>SJ.out.tab`, and `<prefix>Log.final.out`.
pub fn run_single_pass(
    index: &StarIndex,
    params: &StarParams,
    emit_bam: bool,
) -> io::Result<SinglePassSummary> {
    let t0 = Instant::now();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(params.run_thread_n.max(1))
        .build()
        .map_err(io::Error::other)?;
    let mut source = DiskFastxSource::new(params.read_files_in.clone())?;
    let transcriptome = if params.quant_tr_sam {
        if let Some(gtf_path) = params.sjdb_gtf_file.as_deref() {
            let tables = pool.install(|| parse_gtf(gtf_path, index, params))?;
            Some(Transcriptome::from_gtf_tables(&tables))
        } else {
            Some(Transcriptome::load_from_dir(&index.genome_dir)?)
        }
    } else {
        None
    };

    let mut sink = DiskBamSink::new(emit_bam, params.quant_tr_sam);
    sink.on_start(index, transcriptome.as_ref(), params)?;
    let (total_stats, total_sj, _) = execute_mapping_pass(
        index,
        transcriptome.as_ref(),
        params,
        &mut source,
        &mut sink,
        None,
        &pool,
        MappingOptions::default(),
    )?;
    sink.finish()?;

    let junctions = filter_sj(total_sj, params);
    if params.out_sj_yes {
        let sj_path = PathBuf::from(format!("{}SJ.out.tab", params.out_file_name_prefix));
        write_sj_out_tab(&sj_path, &junctions, index)?;
    }
    let elapsed_secs = t0.elapsed().as_secs_f64();
    let log_path = PathBuf::from(format!("{}Log.final.out", params.out_file_name_prefix));
    total_stats.write_log_final(&log_path, elapsed_secs)?;

    Ok(SinglePassSummary {
        stats: total_stats,
        junctions,
        elapsed_secs,
    })
}
