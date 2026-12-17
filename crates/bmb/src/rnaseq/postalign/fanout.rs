//! Feeds one ordered record stream to independent consumers on their own
//! threads. Every consumer sees every record in stream order, so each result
//! is the same as from a single loop over all of them.

use std::io::{self, Write};
use std::sync::Arc;
use std::sync::mpsc::{Sender, channel, sync_channel};
use std::thread::{self, ScopedJoinHandle};
use std::time::{Duration, Instant};

use bmb_io::bam::{self, RecordSet, RecordView};

/// Batches queued per worker. The slowest consumer sets the pace; a longer
/// queue only holds more of the stream in memory.
const QUEUED_BATCHES: usize = 2;

pub(super) trait Consumer: Send {
    /// One raw record, without its `block_size`.
    fn record(&mut self, raw: &[u8]) -> io::Result<()>;

    /// Consecutive records, each with its `block_size`.
    fn batch(&mut self, mut records: &[u8]) -> io::Result<()> {
        while !records.is_empty() {
            let (raw, rest) = split_record(records)?;
            self.record(raw)?;
            records = rest;
        }
        Ok(())
    }

    fn set(&mut self, set: &RecordSet) -> io::Result<()> {
        (0..set.len()).try_for_each(|i| self.record(set.record(i)))
    }
}

fn split_record(records: &[u8]) -> io::Result<(&[u8], &[u8])> {
    records
        .split_first_chunk::<4>()
        .and_then(|(len, rest)| rest.split_at_checked(u32::from_le_bytes(*len) as usize))
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "truncated BAM record batch"))
}

/// A consumer of parsed records.
pub(super) struct Each<F>(pub(super) F);

impl<F: FnMut(&[u8], RecordView<'_>) -> io::Result<()> + Send> Consumer for Each<F> {
    #[inline]
    fn record(&mut self, raw: &[u8]) -> io::Result<()> {
        (self.0)(raw, RecordView::new(raw)?)
    }
}

/// Hands `consumer` one stretch of records in every `of`, starting with number
/// `share`. Together, `of` shares see each record once.
pub(super) struct Share<C> {
    consumer: C,
    share: usize,
    of: usize,
    seen: usize,
}

/// Records in one stretch when there are no batches to follow.
const SHARE_RECORDS: usize = 4096;

impl<C> Share<C> {
    pub(super) fn new(consumer: C, share: usize, of: usize) -> Self {
        Self { consumer, share, of, seen: 0 }
    }

    /// Whether the next stretch belongs to this share.
    fn turn(&mut self) -> bool {
        let mine = self.seen % self.of == self.share;
        self.seen += 1;
        mine
    }
}

impl<C: Consumer> Consumer for Share<C> {
    fn record(&mut self, raw: &[u8]) -> io::Result<()> {
        if self.turn() { self.consumer.record(raw) } else { Ok(()) }
    }

    fn batch(&mut self, records: &[u8]) -> io::Result<()> {
        if self.turn() { self.consumer.batch(records) } else { Ok(()) }
    }

    fn set(&mut self, set: &RecordSet) -> io::Result<()> {
        for start in (0..set.len()).step_by(SHARE_RECORDS) {
            if self.turn() {
                let end = set.len().min(start + SHARE_RECORDS);
                (start..end).try_for_each(|i| self.consumer.record(set.record(i)))?;
            }
        }
        Ok(())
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
    busy: Duration,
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
        self.consumers.push(Task {
            name,
            consumer: Box::new(consumer),
            busy: Duration::ZERO,
        });
    }

    fn workers(self) -> Vec<Vec<Task<'a>>> {
        let n = self.threads.clamp(1, self.consumers.len().max(1));
        let mut workers: Vec<Vec<_>> = (0..n).map(|_| Vec::new()).collect();
        for (i, task) in self.consumers.into_iter().enumerate() {
            workers[i % n].push(task);
        }
        workers
    }

    /// Run every consumer over a resident record set.
    pub(super) fn run_set(self, set: &RecordSet) -> io::Result<()> {
        thread::scope(|scope| {
            let workers: Vec<_> = self
                .workers()
                .into_iter()
                .map(|mut tasks| {
                    scope.spawn(move || -> io::Result<Busy> {
                        for task in &mut tasks {
                            task.run(|consumer| consumer.set(set))?;
                        }
                        Ok(busy(&tasks))
                    })
                })
                .collect();
            report(join(workers)?);
            Ok(())
        })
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
                    let (tx, rx) = sync_channel::<Arc<Vec<u8>>>(QUEUED_BATCHES);
                    let spare: Sender<Vec<u8>> = spare.clone();
                    let worker = scope.spawn(move || -> io::Result<Busy> {
                        for batch in rx {
                            for task in &mut tasks {
                                task.run(|consumer| consumer.batch(&batch))?;
                            }
                            // The last consumer of a batch returns its buffer.
                            if let Some(buffer) = Arc::into_inner(batch) {
                                let _ = spare.send(buffer);
                            }
                        }
                        Ok(busy(&tasks))
                    });
                    (tx, worker)
                })
                .unzip();
            let produced = produce(&mut |batch| {
                let mut next = spares.try_recv().unwrap_or_default();
                next.clear();
                let full = Arc::new(std::mem::replace(batch, next));
                for queue in &queues {
                    queue
                        .send(Arc::clone(&full))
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
    fn every_consumer_sees_the_whole_stream_in_order() {
        let batches = [encoded(&[0, 5, 9]), encoded(&[1]), encoded(&[]), encoded(&[7, 0])];
        for threads in [1, 2, 8] {
            let (mut a, mut b, mut copy) = (Vec::new(), Vec::new(), Vec::new());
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
        assert!(split_record(&encoded(&[3])[..20]).is_err());
    }
}
