//! Feeds one ordered record stream to independent consumers on their own
//! threads. Every consumer sees every record in stream order, so each result
//! is the same as from a single loop over all of them. One whose result does not
//! depend on the order can instead be split into shares that take turns.

use std::io::{self, Write};
use std::sync::Arc;
use std::sync::mpsc::{Sender, channel, sync_channel};
use std::thread::{self, ScopedJoinHandle};
use std::time::{Duration, Instant};

use bmb_io::bam::{self, RecordView};

/// Batches queued per worker. The slowest consumer sets the pace; a longer
/// queue only holds more of the stream in memory.
const QUEUED_BATCHES: usize = 2;

pub(super) trait Consumer: Send {
    /// One raw record, without its `block_size`.
    fn record(&mut self, raw: &[u8]) -> io::Result<()>;

    /// Consecutive records, each with its `block_size`.
    fn batch(&mut self, mut records: &[u8]) -> io::Result<()> {
        while !records.is_empty() {
            let (raw, rest) = bam::split_record(records)?;
            self.record(raw)?;
            records = rest;
        }
        Ok(())
    }
}

/// A consumer of parsed records.
pub(super) struct Each<F>(pub(super) F);

impl<F: FnMut(&[u8], RecordView<'_>) -> io::Result<()> + Send> Consumer for Each<F> {
    #[inline]
    fn record(&mut self, raw: &[u8]) -> io::Result<()> {
        (self.0)(raw, RecordView::new(raw)?)
    }
}

/// Writes the stream itself: batches are already encoded.
pub(super) struct Encoded<'a, W>(pub(super) &'a mut W);

impl<W: Write + Send> Consumer for Encoded<'_, W> {
    fn record(&mut self, raw: &[u8]) -> io::Result<()> {
        bam::write_raw_record(self.0, raw)
    }

    fn batch(&mut self, records: &[u8]) -> io::Result<()> {
        self.0.write_all(records)
    }
}

/// Named consumers, spread over at most `threads` workers.
pub(super) struct Fanout<'a> {
    threads: usize,
    consumers: Vec<Task<'a>>,
}

struct Task<'a> {
    name: &'static str,
    consumer: Box<dyn Consumer + 'a>,
    share: Share,
    busy: Duration,
}

/// Takes batch `first`, and then one in every `of`.
#[derive(Clone, Copy)]
struct Share {
    first: usize,
    of: usize,
}

impl Share {
    fn takes(self, batch: usize) -> bool {
        batch % self.of == self.first
    }
}

impl Task<'_> {
    fn run(&mut self, f: impl FnOnce(&mut dyn Consumer) -> io::Result<()>) -> io::Result<()> {
        let start = Instant::now();
        let result = f(&mut *self.consumer);
        self.busy += start.elapsed();
        result
    }
}

type Busy = Vec<(&'static str, Duration)>;

impl<'a> Fanout<'a> {
    pub(super) fn new(threads: usize) -> Self {
        Self {
            threads,
            consumers: Vec::new(),
        }
    }

    pub(super) fn add(&mut self, name: &'static str, consumer: impl Consumer + 'a) {
        self.add_shares(name, [consumer]);
    }

    /// Add consumers that each see an equal share of the batches, and together all of them.
    pub(super) fn add_shares<C: Consumer + 'a>(
        &mut self,
        name: &'static str,
        consumers: impl IntoIterator<Item = C, IntoIter: ExactSizeIterator>,
    ) {
        let consumers = consumers.into_iter();
        let of = consumers.len();
        self.consumers.extend(consumers.enumerate().map(|(first, consumer)| Task {
            name,
            consumer: Box::new(consumer),
            share: Share { first, of },
            busy: Duration::ZERO,
        }));
    }

    fn workers(self) -> Vec<Vec<Task<'a>>> {
        let n = self.threads.clamp(1, self.consumers.len().max(1));
        let mut workers: Vec<Vec<_>> = (0..n).map(|_| Vec::new()).collect();
        for (i, task) in self.consumers.into_iter().enumerate() {
            workers[i % n].push(task);
        }
        workers
    }

    /// Run every consumer over the batches `produce` hands to its argument.
    /// That callback takes the batch and leaves a cleared buffer to refill.
    pub(super) fn run_stream(
        self,
        produce: impl FnOnce(&mut dyn FnMut(&mut Vec<u8>) -> io::Result<()>) -> io::Result<()>,
    ) -> io::Result<()> {
        let (spare, spares) = channel();
        thread::scope(|scope| {
            let (queues, workers): (Vec<_>, Vec<_>) = self
                .workers()
                .into_iter()
                .map(|mut tasks| {
                    let (tx, rx) = sync_channel::<(usize, Arc<Vec<u8>>)>(QUEUED_BATCHES);
                    let shares: Vec<_> = tasks.iter().map(|task| task.share).collect();
                    let spare: Sender<Vec<u8>> = spare.clone();
                    let worker = scope.spawn(move || -> io::Result<Busy> {
                        for (i, batch) in rx {
                            for task in tasks.iter_mut().filter(|task| task.share.takes(i)) {
                                task.run(|consumer| consumer.batch(&batch))?;
                            }
                            // The last consumer of a batch returns its buffer.
                            if let Some(buffer) = Arc::into_inner(batch) {
                                let _ = spare.send(buffer);
                            }
                        }
                        Ok(busy(&tasks))
                    });
                    ((tx, shares), worker)
                })
                .unzip();
            let mut batches = 0..;
            let produced = produce(&mut |batch| {
                let mut next = spares.try_recv().unwrap_or_default();
                next.clear();
                let full = Arc::new(std::mem::replace(batch, next));
                let i = batches.next().expect("the range has no end");
                for (queue, shares) in &queues {
                    // A queued batch that is not for this worker would only hold up the rest.
                    if !shares.iter().any(|share| share.takes(i)) {
                        continue;
                    }
                    queue
                        .send((i, Arc::clone(&full)))
                        .map_err(|_| io::Error::other("a BAM record consumer stopped"))?;
                }
                Ok(())
            });
            drop(queues);
            // A failed consumer also stops the producer: report the cause.
            let busy = join(workers)?;
            produced?;
            report(busy);
            Ok(())
        })
    }
}

/// Build batches `0..n` on one thread per worker, and hand them to `emit` in order. What
/// `emit` leaves in a batch is there for its worker to refill.
pub(super) fn in_order<W: Send, B: Default + Send>(
    n: usize,
    workers: &mut [W],
    build: impl Fn(&mut W, usize, &mut B) -> io::Result<()> + Sync,
    mut emit: impl FnMut(&mut B) -> io::Result<()>,
) -> io::Result<()> {
    let count = workers.len();
    thread::scope(|scope| {
        let (queues, threads): (Vec<_>, Vec<_>) = workers
            .iter_mut()
            .enumerate()
            .map(|(first, worker)| {
                let (tx, rx) = sync_channel::<io::Result<B>>(1);
                let (spare, spares) = channel::<B>();
                let build = &build;
                let thread = scope.spawn(move || {
                    for i in (first..n).step_by(count) {
                        let mut batch = spares.try_recv().unwrap_or_default();
                        let built = build(worker, i, &mut batch).map(|()| batch);
                        let failed = built.is_err();
                        // Nothing receives once an earlier batch has failed.
                        if tx.send(built).is_err() || failed {
                            break;
                        }
                    }
                });
                ((rx, spare), thread)
            })
            .unzip();
        let emitted = (0..n).try_for_each(|i| {
            let (built, spare) = &queues[i % count];
            // Only a panic, raised again below, ends a queue early.
            let panicked = |_| io::Error::other("a batch builder panicked");
            let mut batch = built.recv().map_err(panicked)??;
            emit(&mut batch)?;
            let _ = spare.send(batch);
            Ok(())
        });
        drop(queues);
        for thread in threads {
            thread.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic));
        }
        emitted
    })
}

fn busy(tasks: &[Task<'_>]) -> Busy {
    tasks.iter().map(|task| (task.name, task.busy)).collect()
}

fn join(workers: Vec<ScopedJoinHandle<'_, io::Result<Busy>>>) -> io::Result<Busy> {
    // Join all before returning: a panic must not be lost behind an error.
    let results: Vec<_> = workers
        .into_iter()
        .map(|worker| {
            worker
                .join()
                .unwrap_or_else(|panic| std::panic::resume_unwind(panic))
        })
        .collect();
    let mut all = Vec::new();
    for result in results {
        all.extend(result?);
    }
    Ok(all)
}

fn report(busy: Busy) {
    let parts: Vec<_> = busy
        .iter()
        .map(|(name, time)| format!("{name} {:.1}s", time.as_secs_f64()))
        .collect();
    eprintln!("BAM record consumers busy: {}", parts.join(", "));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn encoded(lens: &[usize]) -> Vec<u8> {
        let mut out = Vec::new();
        for (i, &len) in lens.iter().enumerate() {
            // Zeroed fixed fields: no name, no CIGAR. The last byte identifies the record.
            let mut raw = vec![0; 32 + len];
            raw[31] = i as u8;
            bam::write_raw_record(&mut out, &raw).unwrap();
        }
        out
    }

    #[test]
    fn batches_built_on_many_threads_arrive_in_order() {
        for count in [1, 3, 8] {
            for n in [0, 1, 7, 100] {
                let (mut seen, mut workers) = (Vec::new(), vec![0; count]);
                let build = |built: &mut usize, i: usize, batch: &mut Vec<usize>| {
                    *built += 1;
                    batch.clear();
                    batch.extend([i, i * i]);
                    Ok(())
                };
                in_order(n, &mut workers, build, |batch| {
                    seen.append(batch);
                    Ok(())
                })
                .unwrap();
                assert_eq!(seen, (0..n).flat_map(|i| [i, i * i]).collect::<Vec<_>>());
                assert_eq!(workers.iter().sum::<usize>(), n);
            }
        }
    }

    #[test]
    fn the_first_failing_batch_ends_the_stream() {
        let fail = |i: usize| io::Error::other(format!("batch {i}"));
        let mut seen = Vec::new();
        let build = |_: &mut (), i: usize, batch: &mut usize| {
            *batch = i;
            if i >= 20 { Err(fail(i)) } else { Ok(()) }
        };
        let error = in_order(1000, &mut [(); 8], build, |&mut i| {
            seen.push(i);
            Ok(())
        });
        assert_eq!(error.unwrap_err().to_string(), "batch 20");
        assert_eq!(seen, (0..20).collect::<Vec<_>>());

        let build = |_: &mut (), i: usize, batch: &mut usize| {
            *batch = i;
            Ok(())
        };
        let error = in_order(1000, &mut [(); 8], build, |&mut i| {
            if i == 5 { Err(fail(i)) } else { Ok(()) }
        });
        assert_eq!(error.unwrap_err().to_string(), "batch 5");
    }

    #[test]
    fn nothing_is_emitted_after_a_panicked_batch() {
        let mut seen = Vec::new();
        let panicked = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let build = |_: &mut (), i: usize, batch: &mut usize| {
                assert!(i != 4, "batch 4");
                *batch = i;
                Ok(())
            };
            in_order(100, &mut [(); 3], build, |&mut i| {
                seen.push(i);
                Ok(())
            })
        }));
        assert!(panicked.is_err());
        assert_eq!(seen, [0, 1, 2, 3]);
    }

    #[test]
    fn every_consumer_sees_the_whole_stream_in_order() {
        let batches = [encoded(&[0, 5, 9]), encoded(&[1]), encoded(&[]), encoded(&[7, 0])];
        for threads in [1, 2, 8] {
            let (mut a, mut b, mut copy) = (Vec::new(), Vec::new(), Vec::new());
            let mut shares = [const { Vec::new() }; 3];
            let mut fanout = Fanout::new(threads);
            fanout.add("a", Each(|raw: &[u8], _: RecordView<'_>| {
                a.push((raw.len(), raw[31]));
                Ok(())
            }));
            fanout.add("b", Each(|raw: &[u8], _: RecordView<'_>| {
                b.push((raw.len(), raw[31]));
                Ok(())
            }));
            fanout.add("copy", Encoded(&mut copy));
            fanout.add_shares("shares", shares.iter_mut().map(|share| {
                Each(|raw: &[u8], _: RecordView<'_>| {
                    share.push((raw.len(), raw[31]));
                    Ok(())
                })
            }));
            fanout
                .run_stream(|emit| {
                    let mut buffer = Vec::new();
                    for _ in 0..50 {
                        for batch in &batches {
                            assert!(buffer.is_empty());
                            buffer.extend_from_slice(batch);
                            emit(&mut buffer)?;
                        }
                    }
                    Ok(())
                })
                .unwrap();
            let one = [(32, 0), (37, 1), (41, 2), (33, 0), (39, 0), (32, 1)];
            assert_eq!(a, one.repeat(50));
            assert_eq!(b, a);
            assert_eq!(copy, batches.concat().repeat(50));
            let of_batch = [&one[..3], &one[3..4], &[], &one[4..]];
            for (first, share) in shares.iter().enumerate() {
                let want: Vec<_> =
                    (first..200).step_by(3).flat_map(|i| of_batch[i % 4]).copied().collect();
                assert_eq!(*share, want);
            }
        }
    }

    #[test]
    fn a_failed_consumer_stops_the_producer_and_is_reported() {
        let mut fanout = Fanout::new(4);
        fanout.add("ok", Each(|_: &[u8], _: RecordView<'_>| Ok(())));
        fanout.add("bad", Each(|_: &[u8], _: RecordView<'_>| Err(io::Error::other("cause"))));
        let err = fanout
            .run_stream(|emit| {
                loop {
                    emit(&mut encoded(&[0]))?;
                }
            })
            .unwrap_err();
        assert_eq!(err.to_string(), "cause");

        let mut fanout = Fanout::new(4);
        fanout.add("ok", Each(|_: &[u8], _: RecordView<'_>| Ok(())));
        let err = fanout
            .run_stream(|emit| {
                emit(&mut encoded(&[0]))?;
                Err(io::Error::other("producer"))
            })
            .unwrap_err();
        assert_eq!(err.to_string(), "producer");
        assert!(bam::split_record(&encoded(&[3])[..20]).is_err());
    }
}
