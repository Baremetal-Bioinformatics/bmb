//! One shared queue across groups and contigs; ordered, single-writer reduction.
//!
//! Mutect2 and `GetPileupSummaries` remain separate per-contig tasks in the shared
//! worker pool rather than sharing a single BAM pass: Mutect2 queries ±100 bp padded
//! intervals across the merged normal+tumour stream with its 12-filter / palindrome /
//! per-group `JavaRandom` reservoir-downsampling state, whereas `GetPileupSummaries`
//! queries unpadded intervals per BAM separately with 11 distinct filters and its own
//! per-group log block. Keeping them as independent contig tasks preserves bit-exact
//! filter/RNG boundaries and hides pileup work in the tail of the longest Mutect2
//! contigs.
//!
//! ## Bounded memory design
//!
//! - **Default fused mode** (`--keep-intermediates` unset): intermediate `work/`
//!   disk round-trips (`.rng`, `.vcf.gz`, `.stats`, `.f1r2.tar.gz`, `.pileups.table`)
//!   are avoided while keeping memory bounded:
//!   1. The first contig of each interval group starts from `JavaRandom::gatk()` at
//!      ordinal 0, so its plan uses [`plan::record_in_memory_first`] (zero `Vec<i32>`
//!      bound buffering).
//!   2. Non-first contig plans are backpressured through a bounded
//!      `std::sync::mpsc::sync_channel` sized to active worker concurrency
//!      (`workers.max(1)`). Workers never run unboundedly ahead of replay to pile up
//!      `Vec<i32>` RNG tapes across groups; when the tape channel is full, workers
//!      execute ready Mutect2 calls or pileup tasks instead.
//!   3. Each group replays tapes incrementally in dictionary order via
//!      [`plan::Replayer`], dropping every `Vec<i32>` tape and releasing its channel
//!      permit the instant its prefix completes, and unlocking that group's dependent
//!      Mutect2 callers immediately.
//!   4. Per-contig VCF, F1R2 collector, and pileup buffers are `.take()`n and dropped
//!      as each group merges them; downstream in `somatic_chain.rs`, orientation and
//!      pileup/contamination reductions consume and drop their buffers before
//!      `merge_vcfs` and `filter` run.
//! - **File-backed fallback** (`--keep-intermediates`): per-contig `.rng`, `.vcf.gz`,
//!   and `.table` files are written under `work/.contigs/` and reduced to `work/`
//!   without accumulating per-contig VCFs, pileup tables, or `Vec<i32>` RNG tapes in
//!   RAM.
use super::*;
use s::mutect2_regions::{Inputs, plan};
use std::{
    collections::{BTreeMap, VecDeque},
    sync::{Condvar, mpsc},
    time::Duration,
};

// Publish failures even when a planner panics, so dependent workers can finish.
fn plan_result<T>(f: impl FnOnce() -> io::Result<T>) -> io::Result<T> {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(f))
        .unwrap_or_else(|_| Err(bad("contig planner panicked")))
}

struct Part {
    group: usize,
    contig: usize,
    prefix: Option<PathBuf>,
}

/// Ordered per-group outputs returned directly in memory to the fused chain.
pub(super) struct GroupOutput {
    pub vcf: s::merge::RawVcf,
    pub callable: u64,
    pub collector: s::mutect2_f1r2::Collector,
    pub tumour_pileups: (String, Vec<s::pileup_summary::PileupSummary>),
    pub normal_pileups: (String, Vec<s::pileup_summary::PileupSummary>),
}

fn combine(paths: &[PathBuf], output: &Path, vcf: bool) -> io::Result<()> {
    if vcf {
        return combine_vcf(paths, output);
    }
    let mut writer = io::BufWriter::new(fs::File::create(output)?);
    for (i, path) in paths.iter().enumerate() {
        for (line_no, line) in BufReader::new(fs::File::open(path)?).lines().enumerate() {
            let line = line?;
            if i == 0 || line_no >= 2 {
                writeln!(writer, "{line}")?;
            }
        }
    }
    writer.flush()
}

fn combine_vcf(paths: &[PathBuf], output: &Path) -> io::Result<()> {
    let mut writer = nomics_io::bgzf::ParallelBgzfWriter::new(fs::File::create(output)?, 1);
    for (i, path) in paths.iter().enumerate() {
        let mut reader = BufReader::new(nomics_io::gzip::GzReader::open(path)?);
        let mut line = Vec::new();
        loop {
            line.clear();
            if reader.read_until(b'\n', &mut line)? == 0 {
                break;
            }
            if i == 0 || !line.starts_with(b"#") {
                writer.write_all(&line)?;
            }
        }
    }
    writer.finish()?;
    Ok(())
}

fn identical(a: &Path, b: &Path) -> io::Result<()> {
    let mut a = BufReader::new(fs::File::open(a)?);
    let mut b = BufReader::new(fs::File::open(b)?);
    loop {
        let x = a.fill_buf()?;
        let y = b.fill_buf()?;
        let n = x.len().min(y.len());
        if x[..n] != y[..n] || (n == 0 && x.len() != y.len()) {
            return Err(bad("contig self-check: serial output differs"));
        }
        if n == 0 {
            return Ok(());
        }
        a.consume(n);
        b.consume(n);
    }
}

struct GroupPlan {
    next_idx: usize,
    end_idx: usize,
    pending: BTreeMap<usize, (plan::Tape, bool)>,
    replayer: Option<plan::Replayer>,
    replay_time: Duration,
    error: Option<String>,
    published: bool,
}

impl GroupPlan {
    fn new(range: std::ops::Range<usize>) -> Self {
        Self {
            next_idx: range.start,
            end_idx: range.end,
            pending: BTreeMap::new(),
            replayer: Some(plan::Replayer::new()),
            replay_time: Duration::ZERO,
            error: None,
            published: false,
        }
    }

    fn drain_pending_slots(&mut self, release: &impl Fn()) {
        for (_, (tape, held_slot)) in std::mem::take(&mut self.pending) {
            drop(tape);
            if held_slot {
                release();
            }
        }
        self.replayer = None;
    }

    /// Record one completed contig plan, incrementally replaying any ready
    /// prefix and immediately dropping every replayed tape (releasing its
    /// bounded channel slot). Returns `Some(Ok(starts))` or `Some(Err(msg))`
    /// once the group's plan outcome is decided.
    fn finish_contig(
        &mut self,
        idx: usize,
        tape: io::Result<plan::Tape>,
        held_slot: bool,
        release: &impl Fn(),
    ) -> Option<(Result<Vec<plan::Start>, String>, Duration)> {
        if self.error.is_some() {
            drop(tape);
            if held_slot {
                release();
            }
            return None;
        }
        let tape = match tape {
            Ok(tape) => tape,
            Err(e) => {
                if held_slot {
                    release();
                }
                let msg = e.to_string();
                self.error = Some(msg.clone());
                self.drain_pending_slots(release);
                if !self.published {
                    self.published = true;
                    return Some((Err(msg), self.replay_time));
                }
                return None;
            }
        };
        struct ReleaseOnDrop<'a, F: Fn()> {
            release: &'a F,
            active: bool,
        }
        impl<F: Fn()> Drop for ReleaseOnDrop<'_, F> {
            fn drop(&mut self) {
                if self.active {
                    (self.release)();
                }
            }
        }
        self.pending.insert(idx, (tape, held_slot));
        while let Some((tape, slot)) = self.pending.remove(&self.next_idx) {
            // Release the slot only after `tape` is consumed/dropped inside
            // `push`, including when `push` unwinds from a panic.
            let slot_guard = ReleaseOnDrop {
                release,
                active: slot,
            };
            let begin = Instant::now();
            let step = self.replayer.as_mut().unwrap().push(tape);
            self.replay_time += begin.elapsed();
            drop(slot_guard);
            if let Err(e) = step {
                let msg = e.to_string();
                self.error = Some(msg.clone());
                self.drain_pending_slots(release);
                if !self.published {
                    self.published = true;
                    return Some((Err(msg), self.replay_time));
                }
                return None;
            }
            self.next_idx += 1;
        }
        if self.next_idx == self.end_idx && !self.published {
            self.published = true;
            let starts = self.replayer.take().unwrap().finish();
            return Some((Ok(starts), self.replay_time));
        }
        None
    }
}

struct FusedScheduler {
    first_calls: VecDeque<usize>,
    ready_calls: VecDeque<usize>,
    pileups: VecDeque<(usize, usize)>,
    remaining_plans: usize,
    plan_epoch: u64,
    aborted: bool,
}

struct FusedCoordinator {
    sched: Mutex<FusedScheduler>,
    wake: Condvar,
    plan_dispatch: Mutex<(usize, mpsc::SyncSender<()>)>,
    tape_rx: Mutex<mpsc::Receiver<()>>,
}

impl FusedCoordinator {
    fn new(
        parts_len: usize,
        groups: &[std::ops::Range<usize>],
        ordered_debug: bool,
        tape_cap: usize,
    ) -> Self {
        let (tape_tx, tape_rx) = mpsc::sync_channel::<()>(tape_cap.max(1));
        let mut first_calls = VecDeque::new();
        if !ordered_debug {
            first_calls.extend(groups.iter().map(|g| g.start));
        }
        let mut pileups = VecDeque::with_capacity(parts_len * 2);
        for kind in [1usize, 2] {
            pileups.extend((0..parts_len).map(|i| (i, kind)));
        }
        Self {
            sched: Mutex::new(FusedScheduler {
                first_calls,
                ready_calls: VecDeque::new(),
                pileups,
                remaining_plans: parts_len,
                plan_epoch: 0,
                aborted: false,
            }),
            wake: Condvar::new(),
            plan_dispatch: Mutex::new((0, tape_tx)),
            tape_rx: Mutex::new(tape_rx),
        }
    }

    fn release_tape_slot(&self) {
        self.tape_rx
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .try_recv()
            .expect("tape slot token must match an earlier reservation");
    }

    fn release_tape_slot_no_panic(&self) {
        let _ = self
            .tape_rx
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .try_recv();
    }

    fn abort(&self) {
        let mut st = self.sched.lock().unwrap_or_else(|e| e.into_inner());
        st.aborted = true;
        st.plan_epoch += 1;
        drop(st);
        self.wake.notify_all();
    }

    fn abort_plan(&self) {
        let mut st = self.sched.lock().unwrap_or_else(|e| e.into_inner());
        st.aborted = true;
        st.remaining_plans = st.remaining_plans.saturating_sub(1);
        st.plan_epoch += 1;
        drop(st);
        self.wake.notify_all();
    }

    fn is_aborted(&self) -> bool {
        self.sched.lock().unwrap_or_else(|e| e.into_inner()).aborted
    }
}

/// RAII guard for a dispatched contig plan task.
///
/// If dropped without calling [`Self::finish`] (e.g., unwinding from a panic
/// during planning, `contig_rng` stderr logging, or group replay), it:
/// 1. drops any in-progress tape strictly before releasing its permit,
/// 2. releases the permit if not yet handed off to `GroupPlan`,
/// 3. marks the coordinator aborted, decrements `remaining_plans`, and wakes
///    all waiting workers so the pool exits cleanly without hanging.
struct PlanGuard<'a, T> {
    coord: &'a FusedCoordinator,
    tape: Option<io::Result<T>>,
    held_slot: bool,
    armed: bool,
}

impl<'a, T> PlanGuard<'a, T> {
    fn new(coord: &'a FusedCoordinator, held_slot: bool) -> Self {
        Self {
            coord,
            tape: None,
            held_slot,
            armed: true,
        }
    }

    fn set_tape(&mut self, tape: io::Result<T>) {
        self.tape = Some(tape);
    }

    fn tape(&self) -> Option<&io::Result<T>> {
        self.tape.as_ref()
    }

    /// Hand ownership of the completed tape and its slot permit to `GroupPlan`
    /// while remaining armed until [`Self::finish`] updates the scheduler.
    fn take_for_commit(&mut self) -> (io::Result<T>, bool) {
        let tape = self
            .tape
            .take()
            .expect("plan tape must be populated before commit");
        let held_slot = std::mem::replace(&mut self.held_slot, false);
        (tape, held_slot)
    }

    /// Record normal plan completion and disarm the drop guard.
    fn finish(mut self, unlocked_calls: impl IntoIterator<Item = usize>) {
        let mut st = self.coord.sched.lock().unwrap_or_else(|e| e.into_inner());
        st.ready_calls.extend(unlocked_calls);
        st.remaining_plans -= 1;
        st.plan_epoch += 1;
        self.armed = false;
        drop(st);
        self.coord.wake.notify_all();
    }
}

impl<T> Drop for PlanGuard<'_, T> {
    fn drop(&mut self) {
        if !self.armed {
            return;
        }
        // Strictly drop any in-progress tape before releasing its permit so no
        // worker can allocate a replacement tape while this buffer is still live.
        drop(self.tape.take());
        if self.held_slot {
            self.held_slot = false;
            self.coord.release_tape_slot_no_panic();
        }
        self.coord.abort_plan();
    }
}

/// RAII guard for each worker thread so any panic (in calls, pileups, or plans)
/// aborts and wakes sibling workers cleanly.
struct WorkerGuard<'a> {
    coord: &'a FusedCoordinator,
    finished: bool,
}

impl<'a> WorkerGuard<'a> {
    fn new(coord: &'a FusedCoordinator) -> Self {
        Self {
            coord,
            finished: false,
        }
    }

    fn disarm(mut self) {
        self.finished = true;
    }
}

impl Drop for WorkerGuard<'_> {
    fn drop(&mut self) {
        if !self.finished {
            self.coord.abort();
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn run_fused_pool<T>(
    coord: &FusedCoordinator,
    part_groups: &[usize],
    groups: &[std::ops::Range<usize>],
    workers: usize,
    run_call: &(impl Fn(usize) -> io::Result<()> + Sync),
    run_pileup: &(impl Fn(usize, usize) -> io::Result<()> + Sync),
    run_plan: &(impl Fn(usize, PlanGuard<'_, T>) + Sync),
    cleanup_pending: impl FnOnce(),
) -> io::Result<Vec<((usize, usize), io::Result<()>)>> {
    let worker_count = workers.min(part_groups.len().saturating_mul(4).max(1));
    let mut results = Vec::new();
    let mut panicked = false;
    let spawn_res = std::thread::scope(|scope| -> io::Result<()> {
        let mut handles = Vec::with_capacity(worker_count);
        for _ in 0..worker_count {
            let handle = match std::thread::Builder::new()
                .stack_size(8 * 1024 * 1024)
                .spawn_scoped(scope, move || {
                    let worker_guard = WorkerGuard::new(coord);
                    let mut local_results = Vec::new();
                    loop {
                        let (next_call, epoch, aborted) = {
                            let mut st = coord.sched.lock().unwrap_or_else(|e| e.into_inner());
                            if st.aborted {
                                (None, st.plan_epoch, true)
                            } else {
                                let call = st
                                    .first_calls
                                    .pop_front()
                                    .or_else(|| st.ready_calls.pop_front());
                                (call, st.plan_epoch, false)
                            }
                        };
                        if aborted {
                            break;
                        }
                        if let Some(i) = next_call {
                            local_results.push(((0usize, i), run_call(i)));
                            continue;
                        }
                        let next_plan = {
                            let mut guard =
                                coord.plan_dispatch.lock().unwrap_or_else(|e| e.into_inner());
                            let (idx, tx) = &mut *guard;
                            if *idx < part_groups.len() {
                                let i = *idx;
                                let needs_slot = i != groups[part_groups[i]].start;
                                if !needs_slot || tx.try_send(()).is_ok() {
                                    *idx += 1;
                                    Some((i, needs_slot))
                                } else {
                                    None
                                }
                            } else {
                                None
                            }
                        };
                        if let Some((i, held_slot)) = next_plan {
                            let plan_guard = PlanGuard::new(coord, held_slot);
                            run_plan(i, plan_guard);
                            continue;
                        }
                        let next_pileup = {
                            let mut st = coord.sched.lock().unwrap_or_else(|e| e.into_inner());
                            if st.aborted {
                                break;
                            }
                            st.pileups.pop_front()
                        };
                        if let Some((i, kind)) = next_pileup {
                            local_results.push(((kind, i), run_pileup(i, kind)));
                            continue;
                        }
                        let st = coord.sched.lock().unwrap_or_else(|e| e.into_inner());
                        if st.aborted {
                            break;
                        }
                        if !st.first_calls.is_empty()
                            || !st.ready_calls.is_empty()
                            || !st.pileups.is_empty()
                            || st.plan_epoch != epoch
                        {
                            continue;
                        }
                        if st.remaining_plans == 0 {
                            break;
                        }
                        let _guard = coord.wake.wait(st).unwrap_or_else(|e| e.into_inner());
                    }
                    worker_guard.disarm();
                    local_results
                }) {
                Ok(h) => h,
                Err(e) => {
                    coord.abort();
                    return Err(e);
                }
            };
            handles.push(handle);
        }
        for handle in handles {
            match handle.join() {
                Ok(rows) => results.extend(rows),
                Err(_) => panicked = true,
            }
        }
        Ok(())
    });
    cleanup_pending();
    spawn_res?;
    if panicked {
        return Err(bad("chain task panicked"));
    }
    Ok(results)
}

#[allow(clippy::too_many_arguments)]
pub(super) fn run(
    chain: &Chain,
    work: Option<&Path>,
    beds: &[PathBuf],
    names: &[String],
    normal: &str,
    inputs: &[PathBuf],
    vcfs: &[PathBuf],
    stats: &[PathBuf],
    archives: &[PathBuf],
    tp: &[PathBuf],
    np: &[PathBuf],
    labels: [&str; 2],
    timing: &Timings,
) -> io::Result<Option<Vec<GroupOutput>>> {
    let self_check = std::env::var_os("NOMICS_CONTIG_SELF_CHECK").is_some();
    // These HC helpers own process-wide diagnostic sinks (including a shared
    // SW record limit). Preserve their group/contig order as well as outputs.
    let ordered_debug = [
        "NOMICS_DUMP_SW",
        "NOMICS_DEBUG_ASSEMBLY",
        "NOMICS_DEBUG_GRAPH_DUMP",
    ]
    .iter()
    .any(|key| std::env::var_os(key).is_some());
    if ordered_debug && self_check {
        return Err(bad(
            "NOMICS_CONTIG_SELF_CHECK cannot be combined with SW/assembly/graph dumps: the verification traversal would duplicate global diagnostics",
        ));
    }
    let workers = if ordered_debug {
        eprintln!("contig diagnostics: using one call worker to preserve global dump order");
        1
    } else {
        chain.threads
    };
    if chain.keep_intermediates {
        run_file_backed(
            chain,
            work.expect("work dir required for --keep-intermediates"),
            beds,
            names,
            normal,
            inputs,
            vcfs,
            stats,
            archives,
            tp,
            np,
            labels,
            timing,
            workers,
            ordered_debug,
            self_check,
        )?;
        Ok(None)
    } else {
        run_fused(
            chain,
            work,
            beds,
            names,
            normal,
            inputs,
            vcfs,
            stats,
            archives,
            tp,
            np,
            labels,
            timing,
            workers,
            ordered_debug,
            self_check,
        )
        .map(Some)
    }
}

/// File-backed diagnostic path (`--keep-intermediates`): writes per-contig
/// `.rng`, `.vcf.gz`, and `.table` files under `work/.contigs/` and reduces
/// them to `work/` without accumulating per-contig VCFs, pileup rows, or
/// in-memory RNG tapes in RAM.
#[allow(clippy::too_many_arguments)]
fn run_file_backed(
    chain: &Chain,
    work: &Path,
    beds: &[PathBuf],
    names: &[String],
    normal: &str,
    inputs: &[PathBuf],
    vcfs: &[PathBuf],
    stats: &[PathBuf],
    archives: &[PathBuf],
    tp: &[PathBuf],
    np: &[PathBuf],
    labels: [&str; 2],
    timing: &Timings,
    workers: usize,
    ordered_debug: bool,
    self_check: bool,
) -> io::Result<()> {
    let scratch = work.join(".contigs");
    fs::create_dir(&scratch)?;
    let header = bam(&chain.tumour)?;
    let mut parts = Vec::new();
    let mut groups = Vec::new();
    for (group, bed_path) in beds.iter().enumerate() {
        let contigs: BTreeSet<_> = bed(bed_path, &header)?.into_iter().map(|r| r.0).collect();
        let start = parts.len();
        for contig in contigs {
            parts.push(Part {
                group,
                contig,
                prefix: Some(scratch.join(format!("{group}-{contig}"))),
            });
        }
        groups.push(start..parts.len());
    }
    let input = |g: usize| Inputs {
        input: inputs,
        normal_sample: normal,
        reference: &chain.reference,
        intervals: beds[g].as_path(),
        panel_of_normals: &chain.panel_of_normals,
        germline_resource: &chain.germline_resource,
        regions: Path::new("/dev/null"),
        stats: Path::new("/dev/null"),
        dump_prefix: None,
    };
    // A true serial traversal avoids the redundant read-plan pass at one worker.
    // Verification requests retain the planned path, including at --threads 1.
    if chain.threads == 1 && !ordered_debug && !self_check {
        for g in 0..groups.len() {
            let begin = Instant::now();
            eprintln!("chain: calling and collecting pileups for {}", names[g]);
            let mut serial = input(g);
            serial.stats = &stats[g];
            let (phases, _, _) = timing.measure(&names[g], "caller", || {
                s::mutect2_calls::vcf::run_part(
                    &serial,
                    &vcfs[g],
                    true,
                    None,
                    None,
                    Some(&archives[g]),
                )
            })?;
            for (phase, time) in s::timing::PHASES.iter().zip(phases) {
                timing.add(&names[g], &format!("caller.{phase}"), time.as_secs_f64());
            }
            for (bam, label, output, step) in [
                (&chain.tumour, labels[0], &tp[g], "pileup_tumour"),
                (&chain.normal, labels[1], &np[g], "pileup_normal"),
            ] {
                eprintln!("chain: pileup {label}.{}", names[g]);
                timing.measure(&names[g], step, || {
                    s::get_pileup_summaries::run(
                        bam,
                        &chain.pileup_resource,
                        &chain.reference,
                        &beds[g],
                        output,
                    )
                    .map(|stats| stats.log())
                })?;
            }
            timing.add(&names[g], "group", begin.elapsed().as_secs_f64());
        }
        fs::remove_dir_all(scratch)?;
        return Ok(());
    }
    let tapes: Vec<_> = groups.iter().map(|_| Mutex::new(Vec::new())).collect();
    let starts: Vec<std::sync::OnceLock<Result<Vec<plan::Start>, String>>> =
        groups.iter().map(|_| std::sync::OnceLock::new()).collect();
    let first: Vec<_> = groups
        .iter()
        .map(|g| plan::Start::first(parts[g.start].contig))
        .collect();
    let collectors: Vec<_> = parts.iter().map(|_| Mutex::new(None)).collect();
    let af: Vec<_> = (0..parts.len() * 2).map(|_| Mutex::new(None)).collect();
    // Per-contig traversal and pileup counters, summed per group after the pool has
    // drained and printed there under the labels the gates read.
    let counts: Vec<_> = parts
        .iter()
        .map(|_| Mutex::new(s::mutect2_regions::Stats::default()))
        .collect();
    let pileup_counts: Vec<_> = (0..parts.len() * 2)
        .map(|_| Mutex::new(s::get_pileup_summaries::Stats::default()))
        .collect();
    let phase_totals = Mutex::new(vec![[Duration::ZERO; 8]; groups.len()]);
    let spans = Mutex::new(vec![[None::<(Instant, Instant)>; 3]; groups.len()]);
    // First callers are runnable immediately; all plans precede dependent calls.
    // A waiting call cannot starve its plan: all plans have already been assigned.
    // Errors are published too, so no worker waits forever on a failed plan.
    let mut queue = Vec::new();
    if !ordered_debug {
        queue.extend(groups.iter().map(|g| (g.start, 0)));
    }
    queue.extend((0..parts.len()).map(|i| (i, 3)));
    queue.extend(
        (0..parts.len())
            .filter(|&i| ordered_debug || groups[parts[i].group].start != i)
            .map(|i| (i, 0)),
    );
    for kind in [1, 2] {
        queue.extend((0..parts.len()).map(|i| (i, kind)));
    }
    tasks(queue.len(), workers, |task| {
        let (i, kind) = queue[task];
        if kind == 3 {
            let p = &parts[i];
            let prefix = p.prefix.as_ref().unwrap();
            let tape = plan_result(|| {
                timing.measure(&names[p.group], &format!("plan.{}", p.contig), || {
                    plan::record(&input(p.group), p.contig, &suffix(prefix, ".rng"))
                })
            });
            if let Ok(tape) = &tape {
                eprintln!(
                    "contig_rng\t{}\t{}\t{}",
                    names[p.group],
                    String::from_utf8_lossy(&header.refs[p.contig].name),
                    tape.calls
                );
            }
            let mut group_tapes = tapes[p.group].lock().unwrap();
            group_tapes.push((i, tape));
            if group_tapes.len() == groups[p.group].len() {
                group_tapes.sort_by_key(|x| x.0);
                let result = std::mem::take(&mut *group_tapes)
                    .into_iter()
                    .map(|(_, tape)| tape)
                    .collect::<io::Result<Vec<_>>>()
                    .and_then(|tapes| {
                        plan_result(|| {
                            timing.measure(&names[p.group], "contig_replay", || {
                                plan::replay(&tapes)
                            })
                        })
                    })
                    .map_err(|e| e.to_string());
                for idx in groups[p.group].clone() {
                    let _ = fs::remove_file(suffix(parts[idx].prefix.as_ref().unwrap(), ".rng"));
                }
                starts[p.group].set(result).unwrap();
            }
            return Ok(());
        }
        let p = &parts[i];
        let prefix = p.prefix.as_ref().unwrap();
        let start = Instant::now();
        let step = ["caller", "pileup_tumour", "pileup_normal"][kind];
        timing.measure(&names[p.group], &format!("{step}.{}", p.contig), || {
            if kind == 0 {
                let (phases, collector, traversal) = s::mutect2_calls::vcf::run_part(
                    &input(p.group),
                    &suffix(prefix, ".vcf.gz"),
                    true,
                    Some(if i == groups[p.group].start && !ordered_debug {
                        &first[p.group]
                    } else {
                        &starts[p.group]
                            .wait()
                            .as_ref()
                            .map_err(|e| bad(e.clone()))?[i - groups[p.group].start]
                    }),
                    None,
                    None,
                )?;
                *collectors[i].lock().unwrap() = collector;
                *counts[i].lock().unwrap() = traversal;
                for (total, elapsed) in phase_totals.lock().unwrap()[p.group].iter_mut().zip(phases)
                {
                    *total += elapsed;
                }
                for (phase, time) in s::timing::PHASES.iter().zip(phases) {
                    timing.add(
                        &names[p.group],
                        &format!("caller.{}.{phase}", p.contig),
                        time.as_secs_f64(),
                    );
                }
            } else {
                let bam = if kind == 1 {
                    &chain.tumour
                } else {
                    &chain.normal
                };
                let (stats, state) = s::get_pileup_summaries::run_part(
                    bam,
                    &chain.pileup_resource,
                    &chain.reference,
                    &beds[p.group],
                    &suffix(prefix, &format!(".{kind}.table")),
                    Some(p.contig),
                )?;
                *pileup_counts[i * 2 + kind - 1].lock().unwrap() = stats;
                *af[i * 2 + kind - 1].lock().unwrap() = Some(state);
            }
            Ok(())
        })?;
        let end = Instant::now();
        let mut spans = spans.lock().unwrap();
        let span = &mut spans[p.group][kind];
        *span = Some(span.map_or((start, end), |(a, b)| (a.min(start), b.max(end))));
        Ok(())
    })?;
    for (g, group) in groups.iter().enumerate() {
        let starts = starts[g]
            .get()
            .unwrap()
            .as_ref()
            .map_err(|e| bad(e.clone()))?;
        if !ordered_debug {
            first[g].verify_first(&starts[0])?;
        }
        let start_merge = Instant::now();
        combine(
            &group
                .clone()
                .map(|i| suffix(parts[i].prefix.as_ref().unwrap(), ".vcf.gz"))
                .collect::<Vec<_>>(),
            &vcfs[g],
            true,
        )?;
        let mut traversal = s::mutect2_regions::Stats::default();
        for i in group.clone() {
            let part = counts[i].lock().unwrap();
            traversal.processed += part.processed;
            traversal.callable += part.callable;
            traversal.regions += part.regions;
            traversal.active += part.active;
            for (total, n) in traversal.filtered.iter_mut().zip(part.filtered) {
                *total += n;
            }
        }
        eprintln!("chain: calling and collecting pileups for {}", names[g]);
        eprint!("{}", traversal.filter_summary());
        traversal.write_callable(&stats[g])?;
        let mut collector = s::mutect2_f1r2::Collector::default();
        for i in group.clone() {
            collector.append(collectors[i].lock().unwrap().take().unwrap())?;
        }
        collector.write_archive(&archives[g])?;
        drop(collector);
        for (kind, output) in [(1, &tp[g]), (2, &np[g])] {
            let states: Vec<_> = group
                .clone()
                .map(|i| af[i * 2 + kind - 1].lock().unwrap().take().unwrap())
                .collect();
            s::get_pileup_summaries::finish_af(&states)?;
            let mut total = s::get_pileup_summaries::Stats::default();
            for i in group.clone() {
                let part = pileup_counts[i * 2 + kind - 1].lock().unwrap();
                total.processed += part.processed;
                total.rows += part.rows;
                for (sum, n) in total.filtered.iter_mut().zip(part.filtered) {
                    *sum += n;
                }
            }
            eprintln!("chain: pileup {}.{}", labels[kind - 1], names[g]);
            total.log();
            combine(
                &group
                    .clone()
                    .map(|i| suffix(parts[i].prefix.as_ref().unwrap(), &format!(".{kind}.table")))
                    .collect::<Vec<_>>(),
                output,
                false,
            )?;
        }
        timing.add(
            &names[g],
            "contig_merge",
            start_merge.elapsed().as_secs_f64(),
        );
        let spans = spans.lock().unwrap()[g];
        for (kind, step) in ["caller", "pileup_tumour", "pileup_normal"]
            .iter()
            .enumerate()
        {
            let (a, b) = spans[kind].unwrap();
            timing.add(&names[g], step, b.duration_since(a).as_secs_f64());
        }
        let a = spans.iter().flatten().map(|x| x.0).min().unwrap();
        let b = spans.iter().flatten().map(|x| x.1).max().unwrap();
        timing.add(&names[g], "group", b.duration_since(a).as_secs_f64());
        for (phase, elapsed) in s::timing::PHASES
            .iter()
            .zip(phase_totals.lock().unwrap()[g])
        {
            timing.add(&names[g], &format!("caller.{phase}"), elapsed.as_secs_f64());
        }
        if self_check {
            run_self_check(
                chain,
                &scratch,
                g,
                group,
                &names[g],
                &beds[g],
                &input(g),
                starts,
                &vcfs[g],
                &stats[g],
                &archives[g],
                &tp[g],
                &np[g],
            )?;
        }
    }
    fs::remove_dir_all(scratch)?;
    Ok(())
}

/// Default fused path: keeps per-contig intermediates in memory with bounded
/// RNG tape backpressure (`sync_channel(workers.max(1))`) and incremental
/// dictionary-order tape replay so each `Vec<i32>` tape is dropped as soon as
/// its prefix completes.
#[allow(clippy::too_many_arguments)]
fn run_fused(
    chain: &Chain,
    work: Option<&Path>,
    beds: &[PathBuf],
    names: &[String],
    normal: &str,
    inputs: &[PathBuf],
    vcfs: &[PathBuf],
    stats: &[PathBuf],
    archives: &[PathBuf],
    tp: &[PathBuf],
    np: &[PathBuf],
    labels: [&str; 2],
    timing: &Timings,
    workers: usize,
    ordered_debug: bool,
    self_check: bool,
) -> io::Result<Vec<GroupOutput>> {
    let header = bam(&chain.tumour)?;
    let mut parts = Vec::new();
    let mut groups = Vec::new();
    for (group, bed_path) in beds.iter().enumerate() {
        let contigs: BTreeSet<_> = bed(bed_path, &header)?.into_iter().map(|r| r.0).collect();
        let start = parts.len();
        for contig in contigs {
            parts.push(Part {
                group,
                contig,
                prefix: None,
            });
        }
        groups.push(start..parts.len());
    }
    let input = |g: usize| Inputs {
        input: inputs,
        normal_sample: normal,
        reference: &chain.reference,
        intervals: beds[g].as_path(),
        panel_of_normals: &chain.panel_of_normals,
        germline_resource: &chain.germline_resource,
        regions: Path::new("/dev/null"),
        stats: Path::new("/dev/null"),
        dump_prefix: None,
    };
    // A true serial traversal avoids the redundant read-plan pass at one worker.
    // Verification requests retain the planned path, including at --threads 1.
    if chain.threads == 1 && !ordered_debug && !self_check {
        let mut outputs = Vec::with_capacity(groups.len());
        for g in 0..groups.len() {
            let begin = Instant::now();
            eprintln!("chain: calling and collecting pileups for {}", names[g]);
            let serial = input(g);
            let (phases, group_vcf, collector, traversal) =
                timing.measure(&names[g], "caller", || {
                    s::mutect2_calls::vcf::run_part_in_memory(&serial, true, None, None)
                })?;
            let collector = collector.unwrap();
            for (phase, time) in s::timing::PHASES.iter().zip(phases) {
                timing.add(&names[g], &format!("caller.{phase}"), time.as_secs_f64());
            }
            let mut pileups: [Option<(String, Vec<s::pileup_summary::PileupSummary>)>; 2] =
                [None, None];
            for (idx, (bam, label, step)) in [
                (&chain.tumour, labels[0], "pileup_tumour"),
                (&chain.normal, labels[1], "pileup_normal"),
            ]
            .into_iter()
            .enumerate()
            {
                eprintln!("chain: pileup {label}.{}", names[g]);
                let part = timing.measure(&names[g], step, || {
                    let part = s::get_pileup_summaries::collect(
                        bam,
                        &chain.pileup_resource,
                        &chain.reference,
                        &beds[g],
                    )?;
                    part.stats.log();
                    Ok(part)
                })?;
                pileups[idx] = Some((part.sample, part.rows));
            }
            let [tumour_pileups, normal_pileups] = pileups.map(Option::unwrap);
            timing.add(&names[g], "group", begin.elapsed().as_secs_f64());
            outputs.push(GroupOutput {
                vcf: group_vcf,
                callable: traversal.callable,
                collector,
                tumour_pileups,
                normal_pileups,
            });
        }
        return Ok(outputs);
    }
    let scratch = self_check
        .then(|| {
            let dir = work
                .expect("work dir required for self-check")
                .join(".contigs");
            fs::create_dir(&dir)?;
            Ok::<_, io::Error>(dir)
        })
        .transpose()?;
    let group_plans: Vec<_> = groups
        .iter()
        .map(|g| Mutex::new(GroupPlan::new(g.clone())))
        .collect();
    let starts: Vec<std::sync::OnceLock<Result<Vec<plan::Start>, String>>> =
        groups.iter().map(|_| std::sync::OnceLock::new()).collect();
    let first: Vec<_> = groups
        .iter()
        .map(|g| plan::Start::first(parts[g.start].contig))
        .collect();
    let part_vcfs: Vec<_> = parts.iter().map(|_| Mutex::new(None)).collect();
    let collectors: Vec<_> = parts.iter().map(|_| Mutex::new(None)).collect();
    let part_pileups: Vec<_> = (0..parts.len() * 2).map(|_| Mutex::new(None)).collect();
    let af: Vec<_> = (0..parts.len() * 2).map(|_| Mutex::new(None)).collect();
    let counts: Vec<_> = parts
        .iter()
        .map(|_| Mutex::new(s::mutect2_regions::Stats::default()))
        .collect();
    let pileup_counts: Vec<_> = (0..parts.len() * 2)
        .map(|_| Mutex::new(s::get_pileup_summaries::Stats::default()))
        .collect();
    let phase_totals = Mutex::new(vec![[Duration::ZERO; 8]; groups.len()]);
    let spans = Mutex::new(vec![[None::<(Instant, Instant)>; 3]; groups.len()]);

    // Bounded channel limiting simultaneously live non-first contig RNG tapes
    // (`Vec<i32>`) in memory to active worker concurrency. First contigs use
    // `plan::record_in_memory_first` (zero buffered bounds) and take no slot.
    let coord = FusedCoordinator::new(parts.len(), &groups, ordered_debug, workers.max(1));
    let part_groups: Vec<usize> = parts.iter().map(|p| p.group).collect();
    let release_tape_slot = || coord.release_tape_slot();

    let run_call = |i: usize| -> io::Result<()> {
        let p = &parts[i];
        let start = Instant::now();
        timing.measure(&names[p.group], &format!("caller.{}", p.contig), || {
            let (phases, vcf, collector, traversal) = s::mutect2_calls::vcf::run_part_in_memory(
                &input(p.group),
                true,
                Some(if i == groups[p.group].start && !ordered_debug {
                    &first[p.group]
                } else {
                    &starts[p.group]
                        .wait()
                        .as_ref()
                        .map_err(|e| bad(e.clone()))?[i - groups[p.group].start]
                }),
                None,
            )?;
            *part_vcfs[i].lock().unwrap() = Some(vcf);
            *collectors[i].lock().unwrap() = collector;
            *counts[i].lock().unwrap() = traversal;
            for (total, elapsed) in phase_totals.lock().unwrap()[p.group].iter_mut().zip(phases) {
                *total += elapsed;
            }
            for (phase, time) in s::timing::PHASES.iter().zip(phases) {
                timing.add(
                    &names[p.group],
                    &format!("caller.{}.{phase}", p.contig),
                    time.as_secs_f64(),
                );
            }
            Ok(())
        })?;
        let end = Instant::now();
        let mut spans = spans.lock().unwrap();
        let span = &mut spans[p.group][0];
        *span = Some(span.map_or((start, end), |(a, b)| (a.min(start), b.max(end))));
        Ok(())
    };

    let run_pileup = |i: usize, kind: usize| -> io::Result<()> {
        let p = &parts[i];
        let start = Instant::now();
        let step = if kind == 1 {
            "pileup_tumour"
        } else {
            "pileup_normal"
        };
        timing.measure(&names[p.group], &format!("{step}.{}", p.contig), || {
            let bam = if kind == 1 {
                &chain.tumour
            } else {
                &chain.normal
            };
            let part = s::get_pileup_summaries::collect_part(
                bam,
                &chain.pileup_resource,
                &chain.reference,
                &beds[p.group],
                Some(p.contig),
            )?;
            *part_pileups[i * 2 + kind - 1].lock().unwrap() = Some((part.sample, part.rows));
            *pileup_counts[i * 2 + kind - 1].lock().unwrap() = part.stats;
            *af[i * 2 + kind - 1].lock().unwrap() = Some(part.af_state);
            Ok(())
        })?;
        let end = Instant::now();
        let mut spans = spans.lock().unwrap();
        let span = &mut spans[p.group][kind];
        *span = Some(span.map_or((start, end), |(a, b)| (a.min(start), b.max(end))));
        Ok(())
    };

    let run_plan = |i: usize, mut plan_guard: PlanGuard<'_, plan::Tape>| {
        if coord.is_aborted() {
            return;
        }
        let p = &parts[i];
        let is_first = i == groups[p.group].start;
        let tape = timing.measure(&names[p.group], &format!("plan.{}", p.contig), || {
            if is_first {
                plan::record_in_memory_first(&input(p.group), p.contig)
            } else {
                plan::record_in_memory(&input(p.group), p.contig)
            }
        });
        plan_guard.set_tape(tape);
        if let Some(Ok(tape)) = plan_guard.tape() {
            eprintln!(
                "contig_rng\t{}\t{}\t{}",
                names[p.group],
                String::from_utf8_lossy(&header.refs[p.contig].name),
                tape.calls
            );
        }
        let decided = {
            let mut gp = group_plans[p.group].lock().unwrap();
            let (tape, held_slot) = plan_guard.take_for_commit();
            gp.finish_contig(i, tape, held_slot, &release_tape_slot)
        };
        let mut unlocked_group = None;
        if let Some((result, replay_time)) = decided {
            if result.is_ok() {
                timing.add(&names[p.group], "contig_replay", replay_time.as_secs_f64());
                unlocked_group = Some(p.group);
                starts[p.group].set(result).unwrap();
            } else {
                let _ = starts[p.group].set(result);
                coord.abort();
            }
        }
        let unlocked_calls = unlocked_group.into_iter().flat_map(|g| {
            let start = groups[g].start;
            groups[g]
                .clone()
                .filter(move |&k| ordered_debug || k != start)
        });
        plan_guard.finish(unlocked_calls);
    };

    // Execute bounded worker pool; join every worker before propagating errors.
    let mut results = run_fused_pool(
        &coord,
        &part_groups,
        &groups,
        workers,
        &run_call,
        &run_pileup,
        &run_plan,
        || {
            let release_no_panic = || coord.release_tape_slot_no_panic();
            for gp in &group_plans {
                gp.lock()
                    .unwrap_or_else(|e| e.into_inner())
                    .drain_pending_slots(&release_no_panic);
            }
        },
    )?;
    results.sort_by_key(|r| r.0);
    for (_, result) in results {
        result?;
    }
    for s in &starts {
        if let Some(Err(e)) = s.get() {
            return Err(bad(e.clone()));
        }
    }
    drop(group_plans);

    let mut outputs = Vec::with_capacity(groups.len());
    for (g, group) in groups.iter().enumerate() {
        let starts = starts[g]
            .get()
            .unwrap()
            .as_ref()
            .map_err(|e| bad(e.clone()))?;
        if !ordered_debug {
            first[g].verify_first(&starts[0])?;
        }
        let start_merge = Instant::now();
        let mut group_vcf = s::merge::RawVcf::default();
        for (idx, i) in group.clone().enumerate() {
            let mut part = part_vcfs[i].lock().unwrap().take().unwrap();
            if idx == 0 {
                group_vcf.header = part.header;
            }
            group_vcf.records.append(&mut part.records);
        }
        let mut traversal = s::mutect2_regions::Stats::default();
        for i in group.clone() {
            let part = counts[i].lock().unwrap();
            traversal.processed += part.processed;
            traversal.callable += part.callable;
            traversal.regions += part.regions;
            traversal.active += part.active;
            for (total, n) in traversal.filtered.iter_mut().zip(part.filtered) {
                *total += n;
            }
        }
        eprintln!("chain: calling and collecting pileups for {}", names[g]);
        eprint!("{}", traversal.filter_summary());
        let mut collector = s::mutect2_f1r2::Collector::default();
        for i in group.clone() {
            collector.append(collectors[i].lock().unwrap().take().unwrap())?;
        }
        let mut group_pileups: [Option<(String, Vec<s::pileup_summary::PileupSummary>)>; 2] =
            [None, None];
        for kind in [1usize, 2] {
            let states: Vec<_> = group
                .clone()
                .map(|i| af[i * 2 + kind - 1].lock().unwrap().take().unwrap())
                .collect();
            s::get_pileup_summaries::finish_af(&states)?;
            let mut total = s::get_pileup_summaries::Stats::default();
            let mut sample = String::new();
            let mut rows = Vec::new();
            for (idx, i) in group.clone().enumerate() {
                let part_stats = pileup_counts[i * 2 + kind - 1].lock().unwrap();
                total.processed += part_stats.processed;
                total.rows += part_stats.rows;
                for (sum, n) in total.filtered.iter_mut().zip(part_stats.filtered) {
                    *sum += n;
                }
                let (part_sample, mut part_rows) = part_pileups[i * 2 + kind - 1]
                    .lock()
                    .unwrap()
                    .take()
                    .unwrap();
                if idx == 0 {
                    sample = part_sample;
                }
                rows.append(&mut part_rows);
            }
            eprintln!("chain: pileup {}.{}", labels[kind - 1], names[g]);
            total.log();
            group_pileups[kind - 1] = Some((sample, rows));
        }
        let [tumour_pileups, normal_pileups] = group_pileups.map(Option::unwrap);
        if self_check {
            group_vcf.write_bgzf(&vcfs[g])?;
            traversal.write_callable(&stats[g])?;
            collector.write_archive(&archives[g])?;
            s::pileup_summary::write(&tp[g], Some(&tumour_pileups.0), &tumour_pileups.1)?;
            s::pileup_summary::write(&np[g], Some(&normal_pileups.0), &normal_pileups.1)?;
        }
        timing.add(
            &names[g],
            "contig_merge",
            start_merge.elapsed().as_secs_f64(),
        );
        let spans = spans.lock().unwrap()[g];
        for (kind, step) in ["caller", "pileup_tumour", "pileup_normal"]
            .iter()
            .enumerate()
        {
            let (a, b) = spans[kind].unwrap();
            timing.add(&names[g], step, b.duration_since(a).as_secs_f64());
        }
        let a = spans.iter().flatten().map(|x| x.0).min().unwrap();
        let b = spans.iter().flatten().map(|x| x.1).max().unwrap();
        timing.add(&names[g], "group", b.duration_since(a).as_secs_f64());
        for (phase, elapsed) in s::timing::PHASES
            .iter()
            .zip(phase_totals.lock().unwrap()[g])
        {
            timing.add(&names[g], &format!("caller.{phase}"), elapsed.as_secs_f64());
        }
        if let Some(scratch) = &scratch {
            run_self_check(
                chain,
                scratch,
                g,
                group,
                &names[g],
                &beds[g],
                &input(g),
                starts,
                &vcfs[g],
                &stats[g],
                &archives[g],
                &tp[g],
                &np[g],
            )?;
        }
        outputs.push(GroupOutput {
            vcf: group_vcf,
            callable: traversal.callable,
            collector,
            tumour_pileups,
            normal_pileups,
        });
    }
    if let Some(scratch) = scratch {
        fs::remove_dir_all(scratch)?;
    }
    Ok(outputs)
}

#[allow(clippy::too_many_arguments)]
fn run_self_check(
    chain: &Chain,
    scratch: &Path,
    g: usize,
    group: &std::ops::Range<usize>,
    group_name: &str,
    bed: &Path,
    base_input: &Inputs<'_>,
    starts: &[plan::Start],
    vcf_out: &Path,
    stats_out: &Path,
    archive_out: &Path,
    tp_out: &Path,
    np_out: &Path,
) -> io::Result<()> {
    // The serial caller prints its own read-filter summary; give it a label so
    // it does not run on under the last pileup block.
    eprintln!("chain: self-check, serial run of {group_name}");
    let vcf = scratch.join(format!("serial-{g}.vcf.gz"));
    let stat = scratch.join(format!("serial-{g}.stats"));
    let archive = scratch.join(format!("serial-{g}.tar.gz"));
    let serial = Inputs {
        stats: &stat,
        ..*base_input
    };
    s::mutect2_calls::vcf::run_part(
        &serial,
        &vcf,
        true,
        None,
        Some(starts),
        Some(&archive),
    )?;
    for (a, b) in [(&vcf, vcf_out), (&stat, stats_out), (&archive, archive_out)] {
        identical(a, b)?;
    }
    for (bam, output) in [(&chain.tumour, tp_out), (&chain.normal, np_out)] {
        let table = scratch.join("serial.table");
        s::get_pileup_summaries::run(bam, &chain.pileup_resource, &chain.reference, bed, &table)?;
        identical(&table, output)?;
    }
    eprintln!(
        "contig_self_check\t{group_name}\tPASS\tcontigs={}\tcalls={}",
        group.len(),
        starts.iter().map(|s| s.calls).sum::<u64>()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::{
        Arc,
        atomic::{AtomicBool, AtomicUsize, Ordering},
    };

    struct TrackedTape {
        live: Arc<AtomicUsize>,
        on_drop: Option<Box<dyn FnOnce() + Send>>,
    }

    impl TrackedTape {
        fn new(live: &Arc<AtomicUsize>, peak: &AtomicUsize) -> Self {
            let now = live.fetch_add(1, Ordering::SeqCst) + 1;
            peak.fetch_max(now, Ordering::SeqCst);
            Self {
                live: Arc::clone(live),
                on_drop: None,
            }
        }

        fn with_on_drop(
            live: &Arc<AtomicUsize>,
            peak: &AtomicUsize,
            on_drop: impl FnOnce() + Send + 'static,
        ) -> Self {
            let mut tape = Self::new(live, peak);
            tape.on_drop = Some(Box::new(on_drop));
            tape
        }
    }

    impl Drop for TrackedTape {
        fn drop(&mut self) {
            self.live.fetch_sub(1, Ordering::SeqCst);
            if let Some(f) = self.on_drop.take() {
                f();
            }
        }
    }

    fn assert_all_permits_released(coord: &FusedCoordinator, cap: usize) {
        let mut guard = coord.plan_dispatch.lock().unwrap_or_else(|e| e.into_inner());
        let tx = &mut guard.1;
        for slot in 0..cap {
            assert!(
                tx.try_send(()).is_ok(),
                "expected all {cap} tape permits released, failed at slot {slot}"
            );
        }
        assert!(
            matches!(tx.try_send(()), Err(mpsc::TrySendError::Full(()))),
            "permit channel capacity should be {cap}"
        );
    }

    #[test]
    fn plan_panics_become_publishable_errors() {
        let result: io::Result<()> = plan_result(|| panic!("broken planner"));
        assert!(result.unwrap_err().to_string().contains("planner panicked"));
    }

    #[test]
    fn bounded_tape_backpressure_caps_live_tapes_and_never_deadlocks() {
        // Simulate 2 groups of 6 contigs each with slow first contigs and verify
        // live non-first tapes never exceed `workers.max(1)` and all permits drain.
        for workers in [1usize, 2, 4] {
            let groups = [0..6usize, 6..12usize];
            let part_groups: Vec<usize> = (0..12).map(|i| if i < 6 { 0 } else { 1 }).collect();
            let cap = workers.max(1);
            let coord = FusedCoordinator::new(part_groups.len(), &groups, false, cap);
            let live_tapes = Arc::new(AtomicUsize::new(0));
            let peak_tapes = AtomicUsize::new(0);
            let replayed = AtomicUsize::new(0);
            let pending: Vec<Mutex<(usize, BTreeMap<usize, (Option<TrackedTape>, bool)>)>> =
                groups
                    .iter()
                    .map(|g| Mutex::new((g.start, BTreeMap::new())))
                    .collect();

            let run_call = |_i: usize| Ok(());
            let run_pileup = |_i: usize, _kind: usize| {
                std::thread::yield_now();
                Ok(())
            };
            let run_plan = |i: usize, mut plan_guard: PlanGuard<'_, Option<TrackedTape>>| {
                let g = part_groups[i];
                let is_first = i == groups[g].start;
                let tape = if is_first {
                    std::thread::sleep(Duration::from_millis(15));
                    None
                } else {
                    Some(TrackedTape::new(&live_tapes, &peak_tapes))
                };
                plan_guard.set_tape(Ok(tape));
                let unlocked = {
                    let mut gp = pending[g].lock().unwrap();
                    let (tape, held_slot) = plan_guard.take_for_commit();
                    gp.1.insert(i, (tape.unwrap(), held_slot));
                    while let Some((tape, slot)) = {
                        let next = gp.0;
                        gp.1.remove(&next)
                    } {
                        drop(tape);
                        replayed.fetch_add(1, Ordering::SeqCst);
                        if slot {
                            coord.release_tape_slot();
                        }
                        gp.0 += 1;
                    }
                    gp.0 == groups[g].end
                };
                let ready = if unlocked {
                    groups[g].clone().filter(|&k| k != groups[g].start).collect()
                } else {
                    Vec::new()
                };
                plan_guard.finish(ready);
            };

            run_fused_pool(
                &coord,
                &part_groups,
                &groups,
                workers,
                &run_call,
                &run_pileup,
                &run_plan,
                || {
                    for gp in &pending {
                        let mut gp = gp.lock().unwrap_or_else(|e| e.into_inner());
                        for (_, (tape, slot)) in std::mem::take(&mut gp.1) {
                            drop(tape);
                            if slot {
                                coord.release_tape_slot_no_panic();
                            }
                        }
                    }
                },
            )
            .unwrap();

            assert_eq!(replayed.load(Ordering::SeqCst), 12);
            assert_eq!(live_tapes.load(Ordering::SeqCst), 0);
            assert!(
                peak_tapes.load(Ordering::SeqCst) <= cap,
                "workers={workers}: peak_tapes={} exceeded cap={cap}",
                peak_tapes.load(Ordering::SeqCst)
            );
            assert_all_permits_released(&coord, cap);
        }
    }

    #[test]
    fn planner_panic_exits_fused_pool_cleanly_and_releases_all_permits() {
        // 1. Deterministic proof that PlanGuard drops the in-progress tape
        //    strictly BEFORE releasing its permit when unwinding on a panic
        //    (e.g., stderr EPIPE in contig_rng logging).
        {
            let groups = [0..3usize];
            let part_groups = vec![0usize; 3];
            let coord = Arc::new(FusedCoordinator::new(3, &groups, false, 1));
            let live_tapes = Arc::new(AtomicUsize::new(0));
            let peak_tapes = AtomicUsize::new(0);
            let permit_held_during_tape_drop = Arc::new(AtomicBool::new(false));

            let run_call = |_i: usize| Ok(());
            let run_pileup = |_i: usize, _kind: usize| Ok(());
            let run_plan = |i: usize, mut plan_guard: PlanGuard<'_, Option<TrackedTape>>| {
                if i == 0 {
                    plan_guard.set_tape(Ok(None));
                    plan_guard.finish(std::iter::empty());
                    return;
                }
                let coord_drop = Arc::clone(&coord);
                let flag_drop = Arc::clone(&permit_held_during_tape_drop);
                let tape = TrackedTape::with_on_drop(&live_tapes, &peak_tapes, move || {
                    let guard = coord_drop
                        .plan_dispatch
                        .lock()
                        .unwrap_or_else(|e| e.into_inner());
                    // With cap == 1 and this single worker holding the permit,
                    // the channel must still be full while the tape is dropping.
                    flag_drop.store(
                        matches!(guard.1.try_send(()), Err(mpsc::TrySendError::Full(()))),
                        Ordering::SeqCst,
                    );
                });
                plan_guard.set_tape(Ok(Some(tape)));
                panic!("simulated EPIPE during contig_rng logging");
            };

            let err = run_fused_pool(
                &coord,
                &part_groups,
                &groups,
                1,
                &run_call,
                &run_pileup,
                &run_plan,
                || {},
            )
            .unwrap_err();
            assert!(err.to_string().contains("chain task panicked"));
            assert!(coord.is_aborted());
            assert!(
                permit_held_during_tape_drop.load(Ordering::SeqCst),
                "in-progress tape must be dropped before its permit is released"
            );
            assert_eq!(live_tapes.load(Ordering::SeqCst), 0);
            assert_all_permits_released(&coord, 1);
        }

        // 2. Multi-worker panics across different plan points:
        //    - panic before producing tape on a non-first contig (held_slot=true)
        //    - panic after producing tape on a non-first contig (held_slot=true)
        //    - panic on a first contig while sibling workers queue pending tapes
        for panic_mode in [0usize, 1, 2] {
            for workers in [1usize, 2, 4] {
                let groups = [0..6usize, 6..12usize];
                let part_groups: Vec<usize> = (0..12).map(|i| if i < 6 { 0 } else { 1 }).collect();
                let cap = workers.max(1);
                let coord = FusedCoordinator::new(part_groups.len(), &groups, false, cap);
                let live_tapes = Arc::new(AtomicUsize::new(0));
                let peak_tapes = AtomicUsize::new(0);
                let pending: Vec<Mutex<(usize, BTreeMap<usize, (Option<TrackedTape>, bool)>)>> =
                    groups
                        .iter()
                        .map(|g| Mutex::new((g.start, BTreeMap::new())))
                        .collect();

                let run_call = |_i: usize| Ok(());
                let run_pileup = |_i: usize, _kind: usize| {
                    std::thread::yield_now();
                    Ok(())
                };
                let run_plan = |i: usize, mut plan_guard: PlanGuard<'_, Option<TrackedTape>>| {
                    if coord.is_aborted() {
                        return;
                    }
                    let g = part_groups[i];
                    let is_first = i == groups[g].start;
                    if panic_mode == 0 && i == 1 {
                        panic!("simulated planner panic before tape creation");
                    }
                    let tape = if is_first {
                        if panic_mode == 2 && i == 0 {
                            std::thread::sleep(Duration::from_millis(15));
                            panic!("simulated first-contig planner panic");
                        }
                        None
                    } else {
                        Some(TrackedTape::new(&live_tapes, &peak_tapes))
                    };
                    plan_guard.set_tape(Ok(tape));
                    if panic_mode == 1 && i == 1 {
                        panic!("simulated planner panic after tape creation");
                    }
                    let unlocked = {
                        let mut gp = pending[g].lock().unwrap();
                        let (tape, held_slot) = plan_guard.take_for_commit();
                        gp.1.insert(i, (tape.unwrap(), held_slot));
                        while let Some((tape, slot)) = {
                            let next = gp.0;
                            gp.1.remove(&next)
                        } {
                            drop(tape);
                            if slot {
                                coord.release_tape_slot();
                            }
                            gp.0 += 1;
                        }
                        gp.0 == groups[g].end
                    };
                    let ready = if unlocked {
                        groups[g].clone().filter(|&k| k != groups[g].start).collect()
                    } else {
                        Vec::new()
                    };
                    plan_guard.finish(ready);
                };

                let err = run_fused_pool(
                    &coord,
                    &part_groups,
                    &groups,
                    workers,
                    &run_call,
                    &run_pileup,
                    &run_plan,
                    || {
                        for gp in &pending {
                            let mut gp = gp.lock().unwrap_or_else(|e| e.into_inner());
                            for (_, (tape, slot)) in std::mem::take(&mut gp.1) {
                                drop(tape);
                                if slot {
                                    coord.release_tape_slot_no_panic();
                                }
                            }
                        }
                    },
                )
                .unwrap_err();

                assert!(
                    err.to_string().contains("chain task panicked"),
                    "panic_mode={panic_mode} workers={workers}: unexpected err {err}"
                );
                assert!(coord.is_aborted());
                assert_eq!(
                    live_tapes.load(Ordering::SeqCst),
                    0,
                    "panic_mode={panic_mode} workers={workers}: leaked live tapes"
                );
                assert_all_permits_released(&coord, cap);
            }
        }
    }

    #[test]
    fn worker_call_panic_aborts_and_wakes_sibling_workers() {
        let groups = [0..6usize, 6..12usize];
        let part_groups: Vec<usize> = (0..12).map(|i| if i < 6 { 0 } else { 1 }).collect();
        let workers = 4usize;
        let cap = workers;
        let coord = FusedCoordinator::new(part_groups.len(), &groups, false, cap);
        let live_tapes = Arc::new(AtomicUsize::new(0));
        let peak_tapes = AtomicUsize::new(0);
        let pending: Vec<Mutex<(usize, BTreeMap<usize, (Option<TrackedTape>, bool)>)>> = groups
            .iter()
            .map(|g| Mutex::new((g.start, BTreeMap::new())))
            .collect();

        let run_call = |i: usize| -> io::Result<()> {
            if i == 0 {
                std::thread::sleep(Duration::from_millis(10));
                panic!("simulated caller panic");
            }
            Ok(())
        };
        let run_pileup = |_i: usize, _kind: usize| Ok(());
        let run_plan = |i: usize, mut plan_guard: PlanGuard<'_, Option<TrackedTape>>| {
            if coord.is_aborted() {
                return;
            }
            let g = part_groups[i];
            let tape = (i != groups[g].start).then(|| TrackedTape::new(&live_tapes, &peak_tapes));
            plan_guard.set_tape(Ok(tape));
            {
                let mut gp = pending[g].lock().unwrap();
                let (tape, held_slot) = plan_guard.take_for_commit();
                gp.1.insert(i, (tape.unwrap(), held_slot));
                while let Some((tape, slot)) = {
                    let next = gp.0;
                    gp.1.remove(&next)
                } {
                    drop(tape);
                    if slot {
                        coord.release_tape_slot();
                    }
                    gp.0 += 1;
                }
            }
            plan_guard.finish(std::iter::empty());
        };

        let err = run_fused_pool(
            &coord,
            &part_groups,
            &groups,
            workers,
            &run_call,
            &run_pileup,
            &run_plan,
            || {
                for gp in &pending {
                    let mut gp = gp.lock().unwrap_or_else(|e| e.into_inner());
                    for (_, (tape, slot)) in std::mem::take(&mut gp.1) {
                        drop(tape);
                        if slot {
                            coord.release_tape_slot_no_panic();
                        }
                    }
                }
            },
        )
        .unwrap_err();

        assert!(err.to_string().contains("chain task panicked"));
        assert!(coord.is_aborted());
        assert_eq!(live_tapes.load(Ordering::SeqCst), 0);
        assert_all_permits_released(&coord, cap);
    }
}
