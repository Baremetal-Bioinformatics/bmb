//! Exact downsampler request tape. No read payload survives the plan pass.
use super::*;
use std::io::BufReader;

enum TapeSink {
    File(BufWriter<File>),
    Memory(Vec<i32>),
    Direct,
}

pub(super) struct Generator {
    pub rng: JavaRandom,
    pub calls: u64,
    tape: Option<TapeSink>,
}
impl Generator {
    pub fn new(rng: JavaRandom) -> Self {
        Self {
            rng,
            calls: 0,
            tape: None,
        }
    }
    pub fn next_int(&mut self, bound: i32) -> io::Result<i32> {
        if bound <= 0 {
            return Err(io::Error::other("invalid random request"));
        }
        match &mut self.tape {
            Some(TapeSink::File(tape)) => tape.write_all(&bound.to_le_bytes())?,
            Some(TapeSink::Memory(bounds)) => bounds.push(bound),
            Some(TapeSink::Direct) | None => {}
        }
        self.calls += 1;
        Ok(self.rng.next_int(bound))
    }
}
enum TapeStorage {
    File(PathBuf),
    Memory(Vec<i32>),
    /// First contig of a group starts from `JavaRandom::gatk()` with ordinal 0,
    /// so the end state is known immediately with zero buffered bounds.
    Direct(JavaRandom),
}
/// Result of the front traversal, before the group-ordered replay.
pub struct Tape {
    pub contig: usize,
    pub calls: u64,
    ordinal: u32,
    storage: TapeStorage,
}
/// Exact whole-generator snapshots, including the Gaussian cache.
#[derive(Clone, Debug)]
pub struct Start {
    pub contig: usize,
    pub calls: u64,
    pub(crate) rng: JavaRandom,
    pub(crate) ordinal: u32,
    pub(crate) end_rng: JavaRandom,
    pub(crate) end_ordinal: u32,
    observed: Option<std::sync::Arc<std::sync::OnceLock<(JavaRandom, u32, u64)>>>,
}
impl Start {
    /// The first contig needs no prefix replay. Capture its end for later verification.
    pub fn first(contig: usize) -> Self {
        Self { contig, calls: 0, rng: JavaRandom::gatk(), ordinal: 0,
            end_rng: JavaRandom::gatk(), end_ordinal: 0,
            observed: Some(std::sync::Arc::new(std::sync::OnceLock::new())) }
    }
    pub(crate) fn finish(&self, rng: &JavaRandom, ordinal: u32, calls: u64) -> io::Result<()> {
        if let Some(observed) = &self.observed {
            observed.set((rng.clone(), ordinal, calls))
                .map_err(|_| io::Error::other("first contig completed twice"))?;
            return Ok(());
        }
        if *rng != self.end_rng || ordinal != self.end_ordinal || calls != self.calls {
            return Err(io::Error::other("contig call did not reproduce planned RNG/ordinal"));
        }
        Ok(())
    }
    pub fn verify_first(&self, planned: &Self) -> io::Result<()> {
        let (rng, ordinal, calls) = self.observed.as_ref().and_then(|s| s.get())
            .ok_or_else(|| io::Error::other("first contig did not complete"))?;
        if self.contig != planned.contig || self.rng != planned.rng || self.ordinal != planned.ordinal {
            return Err(io::Error::other("first contig start differs from plan"));
        }
        planned.finish(rng, *ordinal, *calls)
    }
}
enum RecordMode<'a> {
    File(&'a Path),
    Memory,
    Direct,
}
/// Execute the production loader, post-transform, pool and reservoir path.
/// Reservoir choices cannot alter subsequent requests: the loop walks every
/// MQ>50 input in each pool irrespective of which reservoir slot was chosen.
pub fn record(inputs: &Inputs<'_>, contig: usize, path: &Path) -> io::Result<Tape> {
    record_with_sink(inputs, contig, RecordMode::File(path))
}
/// Same exact request tape, retained in memory without touching disk.
pub fn record_in_memory(inputs: &Inputs<'_>, contig: usize) -> io::Result<Tape> {
    record_with_sink(inputs, contig, RecordMode::Memory)
}
/// First-contig plan in memory: starts from `JavaRandom::gatk()` at ordinal 0,
/// so no `Vec<i32>` bound buffer is allocated.
pub fn record_in_memory_first(inputs: &Inputs<'_>, contig: usize) -> io::Result<Tape> {
    record_with_sink(inputs, contig, RecordMode::Direct)
}
fn record_with_sink(
    inputs: &Inputs<'_>,
    contig: usize,
    mode: RecordMode<'_>,
) -> io::Result<Tape> {
    let header = BamQuery::open(&inputs.input[0], &[])?.header;
    let names: Vec<_> = header
        .refs
        .iter()
        .map(|r| (r.name.clone(), i64::from(r.len)))
        .collect();
    let mut local = Intervals::from_bed(inputs.intervals, &names)?;
    if contig >= names.len() || local.unpadded[contig].is_empty() {
        return Err(io::Error::other("plan requires an occupied contig"));
    }
    for c in 0..names.len() {
        if c != contig {
            local.padded[c].clear();
            local.unpadded[c].clear();
        }
    }
    let reference = reference(inputs.reference, &names, &local)?;
    let mut stream = ReadStream {
        loader: reads::Loader::new(inputs.input, &local, inputs.normal_sample, 0)?,
        intervals: &local,
        reference: &reference,
        normal: inputs.normal_sample,
        head: None,
        pool: Vec::new(),
        stats: Stats::default(),
    };
    let mut rng = Generator::new(JavaRandom::gatk());
    rng.tape = Some(match mode {
        RecordMode::File(path) => TapeSink::File(BufWriter::new(File::create(path)?)),
        RecordMode::Memory => TapeSink::Memory(Vec::new()),
        RecordMode::Direct => TapeSink::Direct,
    });
    let (mut all, mut ids) = (Vec::new(), Vec::new());
    while stream.append(&mut all, &mut ids, &mut rng)? {
        all.clear();
        ids.clear();
    }
    let storage = match rng.tape.take().unwrap() {
        TapeSink::File(mut writer) => {
            writer.flush()?;
            let RecordMode::File(path) = mode else {
                unreachable!()
            };
            TapeStorage::File(path.into())
        }
        TapeSink::Memory(bounds) => TapeStorage::Memory(bounds),
        TapeSink::Direct => TapeStorage::Direct(rng.rng.clone()),
    };
    Ok(Tape {
        contig,
        calls: rng.calls,
        ordinal: stream.loader.ordinal(),
        storage,
    })
}
/// Incremental dictionary-order tape replayer: consumes each contig's `Tape`
/// as soon as its prefix finishes and drops any in-memory bound buffer at once.
pub struct Replayer {
    rng: JavaRandom,
    ordinal: u32,
    starts: Vec<Start>,
}
impl Default for Replayer {
    fn default() -> Self {
        Self::new()
    }
}
impl Replayer {
    pub fn new() -> Self {
        Self {
            rng: JavaRandom::gatk(),
            ordinal: 0,
            starts: Vec::new(),
        }
    }
    /// Replay one contig tape in dictionary order and immediately drop it.
    pub fn push(&mut self, tape: Tape) -> io::Result<()> {
        self.replay_ref(&tape)
    }
    fn replay_ref(&mut self, tape: &Tape) -> io::Result<()> {
        if self
            .starts
            .last()
            .is_some_and(|p: &Start| p.contig >= tape.contig)
        {
            return Err(io::Error::other("plan tapes must be in dictionary order"));
        }
        let start_rng = self.rng.clone();
        match &tape.storage {
            TapeStorage::File(path) => {
                let mut reader = BufReader::new(File::open(path)?);
                if reader.get_ref().metadata()?.len() != tape.calls * 4 {
                    return Err(io::Error::other("truncated random request tape"));
                }
                for _ in 0..tape.calls {
                    let mut bytes = [0; 4];
                    reader.read_exact(&mut bytes)?;
                    let bound = i32::from_le_bytes(bytes);
                    if bound <= 0 {
                        return Err(io::Error::other("invalid random request"));
                    }
                    self.rng.next_int(bound);
                }
            }
            TapeStorage::Memory(bounds) => {
                if bounds.len() as u64 != tape.calls {
                    return Err(io::Error::other("truncated random request tape"));
                }
                for &bound in bounds {
                    if bound <= 0 {
                        return Err(io::Error::other("invalid random request"));
                    }
                    self.rng.next_int(bound);
                }
            }
            TapeStorage::Direct(end_rng) => {
                if !self.starts.is_empty() {
                    return Err(io::Error::other(
                        "direct tape is only valid for the first contig",
                    ));
                }
                self.rng = end_rng.clone();
            }
        }
        let end_ordinal = self.ordinal.wrapping_add(tape.ordinal);
        self.starts.push(Start {
            contig: tape.contig,
            calls: tape.calls,
            rng: start_rng,
            ordinal: self.ordinal,
            end_rng: self.rng.clone(),
            end_ordinal,
            observed: None,
        });
        self.ordinal = end_ordinal;
        Ok(())
    }
    pub fn finish(self) -> Vec<Start> {
        self.starts
    }
}
/// Replay actual nextInt calls, including rejection sampling, in dictionary order.
pub fn replay(tapes: &[Tape]) -> io::Result<Vec<Start>> {
    let mut replayer = Replayer::new();
    for tape in tapes {
        replayer.replay_ref(tape)?;
    }
    Ok(replayer.finish())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn early_completion_is_checked_against_replay() {
        let first = Start::first(1);
        let mut expected = first.clone();
        expected.observed = None;
        expected.calls = 1;
        expected.end_ordinal = 7;
        expected.end_rng.next_int(51);
        assert!(first.verify_first(&expected).is_err());
        first.finish(&expected.end_rng, 7, 1).unwrap();
        first.verify_first(&expected).unwrap();
        expected.end_ordinal = 8;
        assert!(first.verify_first(&expected).is_err());
        assert!(first.finish(&expected.end_rng, 7, 1).is_err());
    }
    #[test]
    fn replay_rejection_sampling_and_wrapping_ordinals() {
        let path = std::env::temp_dir().join(format!("nomics-rng-tape-{}", std::process::id()));
        let bounds = [51i32, 64, 1_073_741_825, 2_000_000_000, 53];
        std::fs::write(
            &path,
            bounds
                .iter()
                .flat_map(|n| n.to_le_bytes())
                .collect::<Vec<_>>(),
        )
        .unwrap();
        let tapes = [
            Tape {
                contig: 1,
                calls: 5,
                ordinal: u32::MAX,
                storage: TapeStorage::File(path.clone()),
            },
            Tape {
                contig: 4,
                calls: 5,
                ordinal: 7,
                storage: TapeStorage::Memory(bounds.to_vec()),
            },
        ];
        let starts = replay(&tapes).unwrap();
        let mut serial = JavaRandom::gatk();
        for s in &starts {
            assert_eq!(serial, s.rng);
            for b in bounds {
                serial.next_int(b);
            }
            assert_eq!(serial, s.end_rng);
        }
        assert_eq!(starts[1].ordinal, u32::MAX);
        assert_eq!(starts[1].end_ordinal, 6);

        // Incremental Replayer with Direct first contig + Memory second contig
        // must reproduce identical RNG and ordinal boundaries while dropping each tape.
        let mut first_end = JavaRandom::gatk();
        for b in bounds {
            first_end.next_int(b);
        }
        let mut replayer = Replayer::new();
        replayer
            .push(Tape {
                contig: 1,
                calls: 5,
                ordinal: u32::MAX,
                storage: TapeStorage::Direct(first_end.clone()),
            })
            .unwrap();
        replayer
            .push(Tape {
                contig: 4,
                calls: 5,
                ordinal: 7,
                storage: TapeStorage::Memory(bounds.to_vec()),
            })
            .unwrap();
        let incremental = replayer.finish();
        assert_eq!(incremental.len(), starts.len());
        for (a, b) in incremental.iter().zip(&starts) {
            assert_eq!(a.contig, b.contig);
            assert_eq!(a.calls, b.calls);
            assert_eq!(a.rng, b.rng);
            assert_eq!(a.ordinal, b.ordinal);
            assert_eq!(a.end_rng, b.end_rng);
            assert_eq!(a.end_ordinal, b.end_ordinal);
        }
        // Direct storage is rejected for any non-first contig.
        let mut bad = Replayer::new();
        bad.push(Tape {
            contig: 1,
            calls: 5,
            ordinal: 1,
            storage: TapeStorage::Direct(first_end.clone()),
        })
        .unwrap();
        assert!(
            bad.push(Tape {
                contig: 2,
                calls: 5,
                ordinal: 1,
                storage: TapeStorage::Direct(first_end),
            })
            .is_err()
        );
        std::fs::remove_file(path).unwrap();
    }
}
