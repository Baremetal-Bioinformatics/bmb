use std::collections::BTreeMap;
use std::io;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering::Relaxed};
use std::sync::mpsc::{self, Sender};
use std::thread::{self, JoinHandle};
use std::time::{Duration, Instant};

use nomics_hc::caller::CallTiming;

const HIGH_MEMORY_BYTES: u64 = 256 << 30;

pub(crate) fn positive_env_usize(name: &str) -> Option<usize> {
    std::env::var(name).ok()?.parse().ok().filter(|&n| n > 0)
}

fn default_depth(memory: Option<u64>) -> (usize, &'static str) {
    match memory {
        Some(bytes) if bytes >= HIGH_MEMORY_BYTES => (4, "effective memory is at least 256 GiB"),
        Some(_) => (2, "effective memory is below 256 GiB"),
        None => (2, "effective memory could not be determined"),
    }
}

pub(crate) fn depth() -> io::Result<usize> {
    let (depth, reason) = match std::env::var("NOMICS_HC_OVERLAP") {
        Ok(value) if value == "0" => (1, "NOMICS_HC_OVERLAP=0"),
        _ => match std::env::var("NOMICS_HC_OVERLAP_DEPTH") {
            Ok(value) => (
                value
                    .parse::<std::num::NonZeroUsize>()
                    .map_err(|_| {
                        io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "NOMICS_HC_OVERLAP_DEPTH must be a positive integer",
                        )
                    })?
                    .get(),
                "NOMICS_HC_OVERLAP_DEPTH override",
            ),
            Err(std::env::VarError::NotPresent) => {
                default_depth(nomics_mem::effective_memory_bytes())
            }
            Err(e) => return Err(io::Error::new(io::ErrorKind::InvalidInput, e)),
        },
    };
    eprintln!("haplotypecaller overlap depth {depth} ({reason})");
    Ok(depth)
}

enum Event<I, R> {
    Collected(I, Duration),
    Called(usize, Vec<R>),
}

fn worker_result<T>(
    what: &str,
    index: usize,
    work: impl FnOnce() -> io::Result<T>,
) -> io::Result<T> {
    catch_unwind(AssertUnwindSafe(work))
        .map_err(|panic| {
            // A second panic while dropping an opaque payload would leave
            // the scheduler waiting for this worker's event.
            if !panic.is::<&str>() && !panic.is::<String>() {
                std::mem::forget(panic);
            }
            io::Error::other(format!("{what} {index} thread panicked"))
        })?
}

/// Collect in input order with one group of read-ahead. Calls refill slots
/// as they finish, and records are appended in input order.
#[cfg(test)]
pub(crate) fn call_file_groups<I: Send, R: Send>(
    count: usize,
    depth: usize,
    measure: bool,
    records: &mut Vec<R>,
    mut collect: impl FnMut(usize, &AtomicBool) -> io::Result<I> + Send,
    call: impl Fn(usize, I, Duration, &AtomicBool) -> io::Result<Vec<R>> + Sync,
) -> io::Result<()> {
    call_file_groups_with_tail(
        count,
        depth,
        measure,
        records,
        (),
        move |(), index, cancelled| collect(index, cancelled),
        |(), _| Ok(()),
        call,
    )
}

/// Like [`call_file_groups`], running `finish_reader` on the reader thread
/// after the last group has been dispatched to a calling worker (so tail work
/// overlaps with the final group's calling and never delays its dispatch).
#[allow(clippy::too_many_arguments)]
pub(crate) fn call_file_groups_with_tail<S: Send, I: Send, R: Send>(
    count: usize,
    depth: usize,
    measure: bool,
    records: &mut Vec<R>,
    mut state: S,
    mut collect: impl FnMut(&mut S, usize, &AtomicBool) -> io::Result<I> + Send,
    finish_reader: impl FnOnce(&mut S, &AtomicBool) -> io::Result<()> + Send,
    call: impl Fn(usize, I, Duration, &AtomicBool) -> io::Result<Vec<R>> + Sync,
) -> io::Result<()> {
    if depth == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "zero HaplotypeCaller overlap depth",
        ));
    }
    if count == 0 {
        return finish_reader(&mut state, &AtomicBool::new(false));
    }
    let cancelled = AtomicBool::new(false);
    let (events, received) = mpsc::channel();
    let (request, requested) = mpsc::channel::<()>();
    let (start_tail, wait_for_tail) = mpsc::sync_channel::<()>(1);
    thread::scope(|scope| {
        let cancelled = &cancelled;
        let reader_events = events.clone();
        let reader = thread::Builder::new()
            .name("hc-group-reader".into())
            .spawn_scoped(scope, move || -> io::Result<()> {
                let mut reader_failed = false;
                for index in 0..count {
                    if requested.recv().is_err() || cancelled.load(Relaxed) {
                        return Ok(());
                    }
                    let result = worker_result("interval group reader", index, || {
                        let started = measure.then(Instant::now);
                        let input = collect(&mut state, index, cancelled)?;
                        Ok(Event::Collected(
                            input,
                            started.map_or(Duration::ZERO, |t| t.elapsed()),
                        ))
                    });
                    let failed = result.is_err();
                    if reader_events.send(result).is_err() || failed {
                        reader_failed = true;
                        break;
                    }
                }
                if !reader_failed
                    && wait_for_tail.recv().is_ok()
                    && !cancelled.load(Relaxed)
                {
                    let tail = worker_result("interval group reader tail", count, || {
                        finish_reader(&mut state, cancelled)
                    });
                    if let Err(e) = tail {
                        let _ = reader_events.send(Err(io::Error::new(e.kind(), e.to_string())));
                        return Err(e);
                    }
                }
                Ok(())
            })?;

        let mut ready = None;
        let mut finished = BTreeMap::new();
        let mut workers = BTreeMap::new();
        let (mut next_call, mut next_output) = (0, 0);
        let call = &call;
        let result = (|| {
            // If the reader has stopped, its error is already on the event channel.
            let _ = request.send(());
            while next_output < count {
                if workers.len() < depth
                    && let Some((input, collected)) = ready.take()
                {
                    let index = next_call;
                    let events = events.clone();
                    let worker = thread::Builder::new()
                        .name(format!("hc-group-{index}"))
                        .spawn_scoped(scope, move || {
                            let result = worker_result("HaplotypeCaller group", index, || {
                                call(index, input, collected, cancelled)
                                    .map(|records| Event::Called(index, records))
                            });
                            let _ = events.send(result);
                        })?;
                    workers.insert(index, worker);
                    next_call += 1;
                    if next_call < count {
                        let _ = request.send(());
                    } else {
                        let _ = start_tail.send(());
                    }
                }
                match received.recv().expect("scheduler holds an event sender")? {
                    Event::Collected(input, elapsed) => ready = Some((input, elapsed)),
                    Event::Called(index, group_records) => {
                        workers
                            .remove(&index)
                            .expect("active group")
                            .join()
                            .map_err(|_| {
                                io::Error::other(format!(
                                    "HaplotypeCaller group {index} thread panicked"
                                ))
                            })?;
                        finished.insert(index, group_records);
                        while let Some(group_records) = finished.remove(&next_output) {
                            records.extend(group_records);
                            next_output += 1;
                        }
                    }
                }
            }
            Ok(())
        })();

        if result.is_err() {
            cancelled.store(true, Relaxed);
        }
        drop(request);
        drop(start_tail);
        drop(received);
        drop(ready);
        drop(finished);
        let reader_result = match reader.join() {
            Ok(res) => res,
            Err(_) => Err(io::Error::other("interval group reader thread panicked")),
        };
        for (_, worker) in workers {
            // The initiating error takes precedence over cancellation errors.
            let _ = worker.join();
        }
        result.and(reader_result)
    })
}

#[derive(Clone)]
pub(crate) struct Progress {
    started: Instant,
    active: Arc<AtomicUsize>,
}

pub(crate) struct Monitor {
    pub(crate) progress: Progress,
    stop: Option<Sender<()>>,
    sampler: Option<JoinHandle<()>>,
}

impl Monitor {
    pub(crate) fn start() -> Self {
        let progress = Progress {
            started: Instant::now(),
            active: Arc::new(AtomicUsize::new(0)),
        };
        let sampled = progress.clone();
        let (stop, stopped) = mpsc::channel();
        let sampler = thread::Builder::new()
            .name("hc-cpu-sampler".into())
            .spawn(move || {
                let mut last = Instant::now();
                let mut cpu = nomics_mem::process_cpu_seconds();
                while stopped.recv_timeout(Duration::from_secs(1))
                    == Err(mpsc::RecvTimeoutError::Timeout)
                {
                    let now = Instant::now();
                    let current = nomics_mem::process_cpu_seconds();
                    let cores = current
                        .zip(cpu)
                        .map_or(f64::NAN, |(a, b)| (a - b) / (now - last).as_secs_f64());
                    eprintln!(
                        "hc cpu t_s={:.3} cores={cores:.2} groups_in_flight={}",
                        (now - sampled.started).as_secs_f64(),
                        sampled.active.load(Relaxed),
                    );
                    last = now;
                    cpu = current;
                }
            })
            .ok();
        Self {
            progress,
            stop: Some(stop),
            sampler,
        }
    }
}

impl Drop for Monitor {
    fn drop(&mut self) {
        drop(self.stop.take());
        if let Some(sampler) = self.sampler.take() {
            let _ = sampler.join();
        }
    }
}

impl Progress {
    pub(crate) fn group(&self, index: usize) -> GroupTiming<'_> {
        self.active.fetch_add(1, Relaxed);
        GroupTiming {
            progress: self,
            index,
            start: self.started.elapsed(),
        }
    }
}

pub(crate) struct GroupTiming<'a> {
    progress: &'a Progress,
    index: usize,
    start: Duration,
}

impl GroupTiming<'_> {
    pub(crate) fn report(&self, collected: Duration, timing: &CallTiming, regions: usize) {
        eprintln!(
            "hc group index={} start_s={:.6} end_s={:.6} collect_s={:.6} traversal_s={:.6} precompute_s={:.6} drain_wait_s={:.6} finisher_busy_s={:.6} regions={regions}",
            self.index,
            self.start.as_secs_f64(),
            self.progress.started.elapsed().as_secs_f64(),
            collected.as_secs_f64(),
            timing.traversal.as_secs_f64(),
            timing.precompute.as_secs_f64(),
            timing.drain.as_secs_f64(),
            timing.finisher_busy.as_secs_f64(),
        );
    }
}

impl Drop for GroupTiming<'_> {
    fn drop(&mut self) {
        self.progress.active.fetch_sub(1, Relaxed);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Mutex;

    const TIMEOUT: Duration = Duration::from_secs(5);

    #[test]
    fn later_completions_free_slots_behind_a_slow_group() {
        let (last_started, wait_for_last) = mpsc::channel();
        let wait_for_last = Mutex::new(wait_for_last);
        let mut next = 0;
        let mut records = Vec::new();
        call_file_groups(
            4,
            2,
            false,
            &mut records,
            move |index, _| {
                assert_eq!(index, next);
                next += 1;
                Ok(index)
            },
            move |index, input, _, _| {
                assert_eq!(index, input);
                if index == 0 {
                    wait_for_last.lock().unwrap().recv_timeout(TIMEOUT).unwrap();
                }
                if index == 3 {
                    last_started.send(()).unwrap();
                }
                Ok(vec![index])
            },
        )
        .unwrap();
        assert_eq!(records, [0, 1, 2, 3]);
    }

    #[test]
    fn effective_memory_threshold() {
        assert_eq!(default_depth(None).0, 2);
        assert_eq!(default_depth(Some(128 << 30)).0, 2);
        assert_eq!(default_depth(Some(HIGH_MEMORY_BYTES - 1)).0, 2);
        assert_eq!(default_depth(Some(HIGH_MEMORY_BYTES)).0, 4);
    }

    #[test]
    fn small_schedules_and_zero_depth() {
        for (count, depth) in [(0, 2), (1, 2), (3, 1), (2, 4)] {
            let mut records = Vec::new();
            let mut collected = 0;
            call_file_groups(
                count,
                depth,
                false,
                &mut records,
                |index, _| {
                    assert_eq!(index, collected);
                    collected += 1;
                    Ok(index)
                },
                |index, input, _, _| {
                    assert_eq!(index, input);
                    Ok(vec![input])
                },
            )
            .unwrap();
            assert_eq!(collected, count);
            assert_eq!(records, (0..count).collect::<Vec<_>>());
        }
        let error = call_file_groups(
            1,
            0,
            false,
            &mut Vec::<()>::new(),
            |_, _| -> io::Result<()> { unreachable!() },
            |_, _, _, _| unreachable!(),
        )
        .unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidInput);
    }

    fn fail<T>(panic: bool) -> io::Result<T> {
        assert!(!panic, "injected group panic");
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "injected group error",
        ))
    }

    fn await_cancellation(cancelled: &AtomicBool) {
        let started = Instant::now();
        while !cancelled.load(Relaxed) {
            assert!(started.elapsed() < TIMEOUT, "scheduler did not cancel");
            thread::sleep(Duration::from_millis(1));
        }
    }

    #[test]
    fn reader_failure_joins_the_worker() {
        for panic in [false, true] {
            let (done, result) = mpsc::channel();
            let scheduler = thread::spawn(move || {
                let (started, wait_for_start) = mpsc::channel();
                let exited = AtomicBool::new(false);
                let error = call_file_groups(
                    3,
                    2,
                    false,
                    &mut Vec::new(),
                    move |index, _| match index {
                        0 => Ok(0),
                        1 => {
                            wait_for_start.recv_timeout(TIMEOUT).unwrap();
                            fail(panic)
                        }
                        _ => unreachable!("collector requested after failure"),
                    },
                    |index, _, _, cancelled| {
                        assert_eq!(index, 0);
                        started.send(()).unwrap();
                        await_cancellation(cancelled);
                        exited.store(true, Relaxed);
                        Ok(vec![index])
                    },
                )
                .unwrap_err();
                done.send((error, exited.load(Relaxed))).unwrap();
            });
            let (error, exited) = result.recv_timeout(TIMEOUT).unwrap();
            assert!(exited);
            if panic {
                assert_eq!(error.to_string(), "interval group reader 1 thread panicked");
            } else {
                assert_eq!(error.kind(), io::ErrorKind::InvalidData);
                assert_eq!(error.to_string(), "injected group error");
            }
            scheduler.join().unwrap();
        }
    }

    #[test]
    fn worker_failure_joins_the_reader_and_other_worker() {
        for panic in [false, true] {
            let (done, result) = mpsc::channel();
            let scheduler = thread::spawn(move || {
                let (started, wait_for_start) = mpsc::channel();
                let (reading, wait_for_reader) = mpsc::channel();
                let wait_for_start = Mutex::new(wait_for_start);
                let wait_for_reader = Mutex::new(wait_for_reader);
                let reader_exited = AtomicBool::new(false);
                let worker_exited = AtomicBool::new(false);
                let error = call_file_groups(
                    4,
                    3,
                    false,
                    &mut Vec::new(),
                    |index, cancelled| {
                        if index == 2 {
                            reading.send(()).unwrap();
                            await_cancellation(cancelled);
                            reader_exited.store(true, Relaxed);
                        }
                        assert!(index <= 2, "collector requested after failure");
                        Ok(index)
                    },
                    |index, _, _, cancelled| match index {
                        0 => {
                            started.send(()).unwrap();
                            await_cancellation(cancelled);
                            worker_exited.store(true, Relaxed);
                            Ok(vec![index])
                        }
                        1 => {
                            wait_for_start
                                .lock()
                                .unwrap()
                                .recv_timeout(TIMEOUT)
                                .unwrap();
                            wait_for_reader
                                .lock()
                                .unwrap()
                                .recv_timeout(TIMEOUT)
                                .unwrap();
                            fail(panic)
                        }
                        _ => unreachable!("worker started after failure"),
                    },
                )
                .unwrap_err();
                done.send((
                    error,
                    reader_exited.load(Relaxed),
                    worker_exited.load(Relaxed),
                ))
                .unwrap();
            });
            let (error, reader_exited, worker_exited) = result.recv_timeout(TIMEOUT).unwrap();
            assert!(reader_exited && worker_exited);
            if panic {
                assert_eq!(error.to_string(), "HaplotypeCaller group 1 thread panicked");
            } else {
                assert_eq!(error.kind(), io::ErrorKind::InvalidData);
                assert_eq!(error.to_string(), "injected group error");
            }
            scheduler.join().unwrap();
        }
    }

    #[test]
    fn tail_runs_after_last_group_dispatch_and_propagates_errors() {
        use std::sync::atomic::Ordering::{Acquire, Release};

        // At depth 1, group 1 is collected while group 0 still occupies the sole
        // worker slot; tail must NOT begin until group 0 finishes and group 1 is
        // actually dispatched, and then must overlap with group 1's calling.
        let (group1_collected, wait_group1_collected) = mpsc::channel();
        let wait_group1_collected = Mutex::new(wait_group1_collected);
        let (tail_ran, wait_tail_ran) = mpsc::channel();
        let wait_tail_ran = Mutex::new(wait_tail_ran);
        let group0_done = Arc::new(AtomicBool::new(false));
        let tail_started = Arc::new(AtomicBool::new(false));
        let group0_done_tail = Arc::clone(&group0_done);
        let tail_started_tail = Arc::clone(&tail_started);
        let mut records = Vec::new();
        call_file_groups_with_tail(
            2,
            1,
            false,
            &mut records,
            (),
            move |(), index, _| {
                if index == 1 {
                    group1_collected.send(()).unwrap();
                }
                Ok(index)
            },
            move |(), _| {
                assert!(
                    group0_done_tail.load(Acquire),
                    "tail started before final group was dispatched"
                );
                tail_started_tail.store(true, Release);
                tail_ran.send(()).unwrap();
                Ok(())
            },
            |index, input, _, _| {
                if index == 0 {
                    wait_group1_collected
                        .lock()
                        .unwrap()
                        .recv_timeout(TIMEOUT)
                        .unwrap();
                    thread::sleep(Duration::from_millis(30));
                    assert!(
                        !tail_started.load(Acquire),
                        "tail must not start while group 0 is still running at depth 1"
                    );
                    group0_done.store(true, Release);
                } else if index == 1 {
                    wait_tail_ran
                        .lock()
                        .unwrap()
                        .recv_timeout(TIMEOUT)
                        .expect("tail should run concurrently once final group is dispatched");
                }
                Ok(vec![input])
            },
        )
        .unwrap();
        assert!(tail_started.load(Acquire));
        assert_eq!(records, [0, 1]);

        // If the run aborts at depth 1 after the final group is collected but
        // before it is dispatched, the reader wakes without blocking and skips tail.
        let (done, result) = mpsc::channel();
        let scheduler = thread::spawn(move || {
            let (group1_collected, wait_group1_collected) = mpsc::channel();
            let wait_group1_collected = Mutex::new(wait_group1_collected);
            let tail_ran = Arc::new(AtomicBool::new(false));
            let tail_ran_hook = Arc::clone(&tail_ran);
            let err = call_file_groups_with_tail(
                2,
                1,
                false,
                &mut Vec::<usize>::new(),
                (),
                move |(), index, _| {
                    if index == 1 {
                        group1_collected.send(()).unwrap();
                    }
                    Ok(index)
                },
                move |(), _| {
                    tail_ran_hook.store(true, Release);
                    Ok(())
                },
                |index, _, _, _| {
                    assert_eq!(index, 0);
                    wait_group1_collected
                        .lock()
                        .unwrap()
                        .recv_timeout(TIMEOUT)
                        .unwrap();
                    Err(io::Error::other("group 0 failed"))
                },
            )
            .unwrap_err();
            done.send((err, tail_ran.load(Acquire))).unwrap();
        });
        let (err, ran) = result.recv_timeout(TIMEOUT).unwrap();
        assert_eq!(err.to_string(), "group 0 failed");
        assert!(!ran, "tail must not run after abort before final dispatch");
        scheduler.join().unwrap();

        // A tail error surfaces even if every calling worker succeeds.
        let err = call_file_groups_with_tail(
            2,
            2,
            false,
            &mut Vec::new(),
            (),
            |(), index, _| Ok(index),
            |(), _| Err(io::Error::other("tail drain failed")),
            |_, input, _, _| Ok(vec![input]),
        )
        .unwrap_err();
        assert_eq!(err.to_string(), "tail drain failed");
    }
}
