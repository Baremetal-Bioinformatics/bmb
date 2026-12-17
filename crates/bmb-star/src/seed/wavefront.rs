//! Wavefront scheduling for STAR's stateful per-read seed search.

use std::io;
use std::time::{Duration, Instant};

use bmb_gpu::{
    GpuError, HostRegistration, StarIndexGpuView, StarSeedHit, StarSeedQuery, device_info, star_seed_search_batch,
};
use bmb_mem::HostBuf;

use super::{
    CpuSeedBatcher, EncodedRead, SeedHit, SeedResult, SplitPiece, mmp_search_single, quality_split_into,
    seed_multiplicity,
};
use crate::index::StarIndex;
use crate::params::{GENOME_GUARD_LEN, StarParams};

/// Batch storage shared by every wave. Each offset points to a read's
/// `Read1[0]`. The GPU kernel computes complementary bases on demand.
pub struct WaveReadBatch<'a> {
    reads: &'a [EncodedRead],
    offsets: &'a [u64],
    flat: &'a [u8],
}

impl WaveReadBatch<'_> {
    pub fn as_bytes(&self) -> &[u8] {
        self.flat
    }

    fn read_at_offset(&self, offset: u64) -> &EncodedRead {
        // Empty reads can share an offset with the next read. Only nonempty
        // reads can produce queries, so take the last read at this offset.
        let i = self.offsets.partition_point(|&start| start <= offset) - 1;
        assert_eq!(self.offsets[i], offset);
        &self.reads[i]
    }
}

/// Search one wave and return the GPU kernel time in milliseconds.
pub trait WaveSeedBatcher: Send + Sync {
    fn search_wave(
        &self,
        index: &StarIndex,
        params: &StarParams,
        batch: &WaveReadBatch<'_>,
        queries: &[StarSeedQuery],
        hits: &mut [StarSeedHit],
    ) -> Result<f32, GpuError>;

    /// Register the index storage the device reads, for a whole mapping pass.
    /// The index cannot change while the result is held.
    fn register_index<'a>(&self, _index: &'a StarIndex) -> Vec<HostRegistration<'a>> {
        Vec::new()
    }

    /// Batches worth seeding at once, each on its own thread. Scheduling and
    /// applying a wave is single-threaded, so one thread can leave the device
    /// idle between waves.
    fn workers(&self) -> usize {
        1
    }
}

impl WaveSeedBatcher for CpuSeedBatcher {
    fn search_wave(
        &self,
        index: &StarIndex,
        params: &StarParams,
        batch: &WaveReadBatch<'_>,
        queries: &[StarSeedQuery],
        hits: &mut [StarSeedHit],
    ) -> Result<f32, GpuError> {
        for (&query, hit) in queries.iter().zip(hits) {
            *hit = self.search_wave_query(index, params, batch, query);
        }
        Ok(0.0)
    }
}

impl CpuSeedBatcher {
    fn search_wave_query(
        &self,
        index: &StarIndex,
        params: &StarParams,
        batch: &WaveReadBatch<'_>,
        query: StarSeedQuery,
    ) -> StarSeedHit {
        let read = batch.read_at_offset(query.read_offset);
        let hit = mmp_search_single(
            index,
            &read.read1,
            usize::from(query.piece_start),
            usize::from(query.piece_len),
            query.dir_r == 1,
        );
        StarSeedHit {
            sa_start: hit.sa_start,
            sa_end: hit.sa_end,
            max_len: hit.max_len,
            mult_overflow: u8::from(
                seed_multiplicity(hit.sa_start, hit.sa_end) > params.seed_multimap_nmax as u64,
            ),
        }
    }
}

/// Execute STAR MMP queries on the GPU (CUDA or Metal) using the active host index slices.
#[derive(Debug)]
pub struct GpuSeedBatcher {
    max_buffer_bytes: usize,
}

impl GpuSeedBatcher {
    /// Probe the device before opening input or producing alignment output.
    pub fn new() -> io::Result<Self> {
        if !cfg!(any(feature = "cuda", feature = "metal")) {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "STAR GPU seeding requires a build with --features cuda or --features metal",
            ));
        }
        let device = device_info(0).map_err(seed_backend_error)?;
        if !device.pageable_memory_access {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "STAR GPU seeding requires CUDA pageable host memory access",
            ));
        }
        Ok(Self { max_buffer_bytes: device.max_buffer_bytes })
    }
}

impl WaveSeedBatcher for GpuSeedBatcher {
    fn search_wave(
        &self,
        index: &StarIndex,
        params: &StarParams,
        batch: &WaveReadBatch<'_>,
        queries: &[StarSeedQuery],
        hits: &mut [StarSeedHit],
    ) -> Result<f32, GpuError> {
        // The device maps the suffix array, the largest part of the index, as one buffer.
        if index.sa.as_bytes().len() > self.max_buffer_bytes {
            return Err(GpuError::InvalidInput(
                "the STAR index is too large for this GPU; use --no-gpu",
            ));
        }
        let view = StarIndexGpuView {
            genome: &index.genome_raw()[..index.n_genome as usize + 2 * GENOME_GUARD_LEN],
            n_genome: index.n_genome,
            sa_data: index.sa.as_bytes(),
            sa_word_bits: index.sa.word_length(),
            sa_bit_mask: index.sa.bit_rec_mask(),
            n_sa: index.n_sa,
            sai_data: index.sa_i.as_bytes(),
            sai_word_bits: index.sa_i.word_length(),
            sai_bit_mask: index.sa_i.bit_rec_mask(),
            sai_nbases: index.g_sa_index_nbases,
            sai_start: &index.sa_index_start,
            sai_n_mask: index.sa_i_mark_n_mask,
            g_strand_bit: index.g_strand_bit,
            g_strand_mask: index.g_strand_mask,
            seed_multimap_nmax: params.seed_multimap_nmax as u64,
        };
        let elapsed = star_seed_search_batch(&view, batch.as_bytes(), queries, hits)?;
        if !queries.is_empty() {
            bmb_gpu::record_pipeline_gpu_use();
        }
        Ok(elapsed)
    }

    fn register_index<'a>(&self, index: &'a StarIndex) -> Vec<HostRegistration<'a>> {
        [index.genome_host_buf(), index.sa.host_buf(), index.sa_i.host_buf()]
            .map(HostRegistration::new)
            .into()
    }

    fn workers(&self) -> usize {
        // Measured on an M5 Ultra only.
        if cfg!(feature = "metal") { 4 } else { 1 }
    }
}

/// Compare every GPU hit to the CPU before allowing the wavefront to advance.
#[derive(Debug)]
pub struct VerifyingGpuSeedBatcher(pub GpuSeedBatcher);

impl WaveSeedBatcher for VerifyingGpuSeedBatcher {
    fn search_wave(
        &self,
        index: &StarIndex,
        params: &StarParams,
        batch: &WaveReadBatch<'_>,
        queries: &[StarSeedQuery],
        hits: &mut [StarSeedHit],
    ) -> Result<f32, GpuError> {
        let kernel_ms = self.0.search_wave(index, params, batch, queries, hits)?;
        for (&query, hit) in queries.iter().zip(hits) {
            let cpu = CpuSeedBatcher.search_wave_query(index, params, batch, query);
            assert_eq!(
                *hit,
                cpu,
                "STAR GPU seed mismatch on read {:?}, query {query:?}",
                String::from_utf8_lossy(&batch.read_at_offset(query.read_offset).name),
            );
        }
        Ok(kernel_ms)
    }

    fn register_index<'a>(&self, index: &'a StarIndex) -> Vec<HostRegistration<'a>> {
        self.0.register_index(index)
    }

    fn workers(&self) -> usize {
        self.0.workers()
    }
}

fn seed_backend_error(error: GpuError) -> io::Error {
    let kind = match error {
        GpuError::Unavailable => io::ErrorKind::Unsupported,
        GpuError::InvalidInput(_) => io::ErrorKind::InvalidData,
        _ => io::ErrorKind::Other,
    };
    io::Error::new(kind, format!("STAR GPU seeding: {error}"))
}

/// Time and work counters for one or more wavefront batches.
#[derive(Debug, Default, Clone, Copy)]
pub struct WaveSeedTiming {
    pub wall: Duration,
    pub prepare: Duration,
    pub schedule: Duration,
    pub backend_wall: Duration,
    pub apply_hits: Duration,
    pub kernel_ms: f64,
    pub waves: u64,
    pub queries: u64,
}

impl WaveSeedTiming {
    pub(crate) fn accumulate(&mut self, other: Self) {
        self.wall += other.wall;
        self.prepare += other.prepare;
        self.schedule += other.schedule;
        self.backend_wall += other.backend_wall;
        self.apply_hits += other.apply_hits;
        self.kernel_ms += other.kernel_ms;
        self.waves += other.waves;
        self.queries += other.queries;
    }
}

/// Reusable wavefront state and output storage for a mapping pass.
#[derive(Default)]
pub struct WaveSeedWorkspace {
    flat: Option<HostBuf>,
    offsets: Vec<u64>,
    states: Vec<ReadSeedState>,
    active: Vec<usize>,
    pending: Vec<PendingSearch>,
    queries: Vec<StarSeedQuery>,
    hits: Vec<StarSeedHit>,
    results: Vec<SeedResult>,
}

impl WaveSeedWorkspace {
    /// Produce the same ordered seed pieces and counters as `seed_read`, one
    /// logical search per active read per wave. Sparse indexes put all offsets
    /// for that search in the same wave so ties can be resolved in STAR order.
    pub fn seed_batch(
        &mut self,
        backend: &dyn WaveSeedBatcher,
        index: &StarIndex,
        params: &StarParams,
        reads: &[EncodedRead],
    ) -> io::Result<(&[SeedResult], WaveSeedTiming)> {
        let start = Instant::now();
        let mut timing = WaveSeedTiming::default();

        let sparse_d = index.g_sa_sparse_d as usize;
        if sparse_d == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "STAR wavefront requires a nonzero suffix array stride",
            ));
        }
        if reads.iter().any(|read| read.l_read > usize::from(u16::MAX)) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "STAR wavefront read length exceeds the seed query format",
            ));
        }
        let bytes = reads.iter().map(|read| read.l_read).sum();
        if self.flat.as_ref().is_none_or(|flat| flat.len() < bytes) {
            let capacity = bytes.checked_next_power_of_two().unwrap_or(bytes);
            self.flat = Some(HostBuf::new(capacity)?);
        }
        let flat = &mut self.flat.as_mut().unwrap().as_mut_slice()[..bytes];
        self.offsets.clear();
        self.states.resize_with(reads.len(), ReadSeedState::default);
        self.active.clear();
        self.results.resize_with(reads.len(), SeedResult::default);
        let mut offset = 0;
        for (i, read) in reads.iter().enumerate() {
            let end = offset + read.l_read;
            flat[offset..end].copy_from_slice(&read.read1[0]);
            self.offsets.push(offset as u64);
            offset = end;

            let state = &mut self.states[i];
            state.begin_read(read, params, &mut self.results[i])?;
            if !state.splits.is_empty() {
                self.active.push(i);
            }
        }

        let batch = WaveReadBatch {
            reads,
            offsets: &self.offsets,
            flat,
        };
        timing.prepare = start.elapsed();
        while !self.active.is_empty() {
            let stage = Instant::now();
            self.queries.clear();
            self.pending.clear();
            // Keep surviving reads in order, in place, across waves.
            self.active.retain(|&read_idx| {
                let state = &mut self.states[read_idx];
                if let Some(search) = state.next_search(params) {
                    let start = self.queries.len();
                    for dist in 0..search.len.min(sparse_d) {
                        self.queries.push(StarSeedQuery {
                            read_offset: batch.offsets[read_idx],
                            piece_start: search.shift_at(dist) as u16,
                            piece_len: (search.len - dist) as u16,
                            l_start: search.stride as u16,
                            dir_r: u8::from(search.i_dir == 0),
                        });
                    }
                    self.pending.push(PendingSearch {
                        read_idx,
                        search,
                        hits: start..self.queries.len(),
                    });
                    true
                } else {
                    false
                }
            });
            if self.queries.is_empty() {
                timing.schedule += stage.elapsed();
                break;
            }

            self.hits.resize(self.queries.len(), StarSeedHit::default());
            timing.schedule += stage.elapsed();
            let stage = Instant::now();
            timing.kernel_ms += f64::from(
                backend
                    .search_wave(index, params, &batch, &self.queries, &mut self.hits)
                    .map_err(seed_backend_error)?,
            );
            timing.backend_wall += stage.elapsed();
            timing.waves += 1;
            timing.queries += self.queries.len() as u64;

            let stage = Instant::now();
            for pending in &self.pending {
                let i = pending.read_idx;
                self.states[i].apply_hits(
                    pending.search,
                    &self.hits[pending.hits.clone()],
                    params,
                    &mut self.results[i],
                )?;
            }
            timing.apply_hits += stage.elapsed();
        }
        timing.wall = start.elapsed();
        Ok((&self.results, timing))
    }

    /// Return an owned batch to the pipeline while recycling the previous buffer.
    pub(crate) fn swap_results(&mut self, results: &mut Vec<SeedResult>) {
        std::mem::swap(&mut self.results, results);
    }
}

struct PendingSearch {
    read_idx: usize,
    search: ScheduledSearch,
    hits: std::ops::Range<usize>,
}

#[derive(Clone, Copy)]
pub(super) struct ScheduledSearch {
    pub(super) shift: usize,
    pub(super) len: usize,
    pub(super) i_dir: u8,
    i_frag: u8,
    stride: usize,
    capped: bool,
}

impl ScheduledSearch {
    fn shift_at(self, dist: usize) -> usize {
        if self.i_dir == 0 {
            self.shift + dist
        } else {
            self.shift - dist
        }
    }
}

#[derive(Default)]
pub(super) struct ReadSeedState {
    splits: Vec<SplitPiece>,
    start_lmax: usize,
    split_idx: usize,
    i_dir: u8,
    i_start: usize,
    l_mapped: usize,
    flag_dir_map: bool,
    n_start: usize,
    stride: usize,
}

impl ReadSeedState {
    /// Split a read and go to its first search. Clears `out`.
    pub(super) fn begin_read(
        &mut self,
        read: &EncodedRead,
        params: &StarParams,
        out: &mut SeedResult,
    ) -> io::Result<()> {
        out.clear();
        out.longest_good_run = quality_split_into(
            &read.read1[0],
            params.max_n_split,
            params.seed_split_min,
            &mut self.splits,
        );
        out.n_split = self.splits.len();
        let start_lmax = params.seed_search_start_lmax.min(
            (params.seed_search_start_lmax_over_lread * read.l_read.saturating_sub(1) as f64)
                as usize,
        );
        if !self.splits.is_empty() && params.seed_search_start_lmax > 0 && start_lmax == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "STAR seedSearchStartLmax resolves to zero for a read with seed pieces",
            ));
        }
        self.reset(start_lmax);
        Ok(())
    }

    /// [`Self::apply_hits`] for an index without gaps between suffixes.
    pub(super) fn apply_hit(
        &mut self,
        search: ScheduledSearch,
        hit: SeedHit,
        params: &StarParams,
        out: &mut SeedResult,
    ) -> io::Result<()> {
        let SeedHit { sa_start, sa_end, max_len } = hit;
        let hit = StarSeedHit { sa_start, sa_end, max_len, mult_overflow: 0 };
        self.apply_hits(search, &[hit], params, out)
    }

    fn reset(&mut self, start_lmax: usize) {
        self.start_lmax = start_lmax;
        self.split_idx = 0;
        self.i_dir = 0;
        self.i_start = 0;
        self.l_mapped = 0;
        self.begin_split();
    }

    fn begin_split(&mut self) {
        self.flag_dir_map = true;
        if let Some(sp) = self.splits.get(self.split_idx) {
            self.n_start = if self.start_lmax > 0 && self.start_lmax < sp.len {
                sp.len / self.start_lmax + 1
            } else {
                1
            };
            self.stride = sp.len / self.n_start;
        }
    }

    pub(super) fn next_search(&mut self, params: &StarParams) -> Option<ScheduledSearch> {
        while let Some(sp) = self.splits.get(self.split_idx) {
            let stride = self.stride;
            let start = self.i_start * stride;
            // STAR checks flagDirMap on entry to a start. A partial hit may
            // clear it, but an ordinary search already in progress continues.
            let ordinary = (self.flag_dir_map || self.i_start > 0 || self.l_mapped > 0)
                && start + self.l_mapped + params.seed_map_min < sp.len;
            if ordinary || params.seed_search_lmax > 0 {
                let dist = start + if ordinary { self.l_mapped } else { 0 };
                let shift = if self.i_dir == 0 {
                    sp.start + dist
                } else {
                    sp.start + sp.len - 1 - dist
                };
                let len = if ordinary {
                    sp.len - dist
                } else {
                    params.seed_search_lmax.min(if self.i_dir == 0 {
                        sp.len - dist
                    } else {
                        shift + 1
                    })
                };
                return Some(ScheduledSearch {
                    shift,
                    len,
                    i_dir: self.i_dir,
                    i_frag: sp.i_frag,
                    stride,
                    capped: !ordinary,
                });
            }
            self.advance_start();
        }
        None
    }

    fn apply_hits(
        &mut self,
        search: ScheduledSearch,
        hits: &[StarSeedHit],
        params: &StarParams,
        out: &mut SeedResult,
    ) -> io::Result<()> {
        let best = hits
            .iter()
            .enumerate()
            .map(|(dist, hit)| dist + usize::from(hit.max_len))
            .max()
            .unwrap_or(0);
        if (!search.capped && best == 0) || best > search.len {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "STAR wavefront seed hit returned an invalid match length",
            ));
        }
        for (dist, hit) in hits.iter().enumerate() {
            let len = usize::from(hit.max_len);
            if dist + len == best {
                out.store_align(
                    search.i_dir,
                    search.shift_at(dist),
                    seed_multiplicity(hit.sa_start, hit.sa_end),
                    len,
                    hit.sa_start,
                    hit.sa_end,
                    search.i_frag,
                    params,
                );
            }
        }
        if search.capped {
            self.advance_start();
        } else {
            // STAR compares against the piece length even if the piece starts after base zero.
            if self.i_dir == 0
                && self.i_start == 0
                && self.l_mapped == 0
                && search.shift + best == self.splits[self.split_idx].len
            {
                self.flag_dir_map = false;
            }
            self.l_mapped += best;
        }
        Ok(())
    }

    fn advance_start(&mut self) {
        self.l_mapped = 0;
        self.i_start += 1;
        if self.i_start == self.n_start {
            self.i_start = 0;
            self.i_dir += 1;
            if self.i_dir == 2 {
                self.i_dir = 0;
                self.split_idx += 1;
                self.begin_split();
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reverse_start_zero_skip_depends_on_absolute_shift_and_preserves_capped_searches() {
        let params = StarParams {
            seed_search_lmax: 8,
            seed_map_min: 0,
            ..StarParams::default()
        };
        let full_match = [StarSeedHit {
            sa_start: 7,
            sa_end: 7,
            max_len: 12,
            mult_overflow: 0,
        }];
        for (start, reverse_is_capped) in [(0, true), (3, false)] {
            let mut state = ReadSeedState {
                splits: vec![SplitPiece {
                    start,
                    len: 12,
                    i_frag: 0,
                }],
                ..ReadSeedState::default()
            };
            state.reset(50);
            let mut result = SeedResult::default();
            let forward = state.next_search(&params).unwrap();
            assert_eq!((forward.shift, forward.len, forward.i_dir), (start, 12, 0));
            assert!(!forward.capped);
            state
                .apply_hits(forward, &full_match, &params, &mut result)
                .unwrap();

            let capped = state.next_search(&params).unwrap();
            assert_eq!((capped.shift, capped.len, capped.i_dir), (start, 8, 0));
            assert!(capped.capped);
            let short_match = [StarSeedHit {
                max_len: 8,
                ..full_match[0]
            }];
            state
                .apply_hits(capped, &short_match, &params, &mut result)
                .unwrap();

            let reverse = state.next_search(&params).unwrap();
            assert_eq!((reverse.shift, reverse.i_dir), (start + 11, 1));
            assert_eq!(reverse.capped, reverse_is_capped);
            assert_eq!(reverse.len, if reverse_is_capped { 8 } else { 12 });
        }
    }
}
