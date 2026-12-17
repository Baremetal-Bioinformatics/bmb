//! Zero-BAM intake: transcriptome alignments handed over in memory (for
//! example by a fused aligner's ordered commit step) become exactly the
//! compact fragment store and pre-RAD tallies the BAM scanner builds.
//!
//! Every pushed fragment goes through the BAM path's own code: the record
//! normalization of `parse_view_into`, then `placements`, `Tally::add`,
//! `encode` (with its RAD geometry) and `Fragments::extend_with_stride`. No
//! BAM encoding, BGZF, QNAME hashing or aux-tag scanning is involved.
use std::io;

use crate::LibraryType;
use crate::fragment::{Alignment, Fragments, Hit, MARK_STRIDE_WORDS, Tally, encode, placements};

/// One transcriptome alignment record: the fields Salmon's alignment mode
/// reads from a BAM record, already decoded.
///
/// The value of each field is what the BAM record would carry, before any
/// normalization; the intake applies the BAM path's normalization itself
/// (unmapped records skipped, `pos` clamped at 0, `|tlen|`, no mate when flag
/// 0x8 is set, missing `AS` = 0).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TranscriptAlignment {
    /// Transcript index (BAM `refID`), `0..num_transcripts`.
    pub tid: u32,
    /// 0-based leftmost transcript position (BAM `pos`).
    pub pos: i32,
    /// SAM flag. Records with 0x4 are ignored, as the BAM path ignores them.
    pub flag: u16,
    /// Mate transcript index (BAM `next refID`), -1 if none.
    pub mate_tid: i32,
    /// 0-based mate position (BAM `next pos`), -1 if none.
    pub mate_pos: i32,
    /// Signed observed template length (BAM `tlen`).
    pub tlen: i32,
    /// Reference bases spanned by the CIGAR (ops M, D, N, =, X), not the read
    /// length. Orphans and single-end reads use it as their RAD length.
    pub ref_span: u32,
    /// The `AS` tag, if present. The BAM path reads integer tags as `i32`:
    /// a `u32` value above `i32::MAX`, or a non-integer `AS`, reads as `None`.
    /// STAR's `Aligned.toTranscriptome.out.bam` has no `AS`, so pass `None`.
    pub score: Option<i32>,
    /// The `HI` tag, if present (same integer rule as `score`). `None` pairs
    /// with any mate during proper-pair matching.
    pub hi: Option<i32>,
}

/// The per-fragment encoder shared by sequential pushes and worker batches.
/// Its buffers are reused, so encoding allocates nothing per fragment.
#[derive(Default)]
struct Encoder {
    records: Vec<Alignment>,
    consumed: Vec<bool>,
    hits: Vec<Hit>,
}

impl Encoder {
    /// Tally and encode one QNAME group, or fail without changing anything.
    fn encode(
        &mut self,
        alignments: &[TranscriptAlignment],
        num_transcripts: usize,
        tally: &mut Tally,
        words: &mut Vec<u64>,
    ) -> io::Result<()> {
        self.records.clear();
        for a in alignments {
            // parse_view_into: unmapped records are skipped before the range check.
            if a.flag & 4 != 0 {
                continue;
            }
            let tid = a.tid as usize;
            if tid >= num_transcripts {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("transcript id {tid} out of range for {num_transcripts} transcripts"),
                ));
            }
            self.records.push(Alignment {
                tid,
                pos: a.pos.max(0),
                mate_tid: if a.flag & 8 == 0 { a.mate_tid } else { -1 },
                mate_pos: a.mate_pos,
                flags: a.flag,
                length: a.tlen.unsigned_abs() as usize,
                // u32::MAX is the scanner's "deferred span" sentinel; every span
                // >= u16::MAX - 1 yields the same saturated RAD length.
                span: a.ref_span.min(u32::MAX - 1),
                raw_start: 0,
                raw_end: 0,
                score: a.score.unwrap_or(0),
                has_score: a.score.is_some(),
                hi: a.hi,
            });
        }
        placements(&self.records, None, &mut self.consumed, &mut self.hits);
        tally.add(&self.hits, &self.records);
        encode(&mut self.hits, words);
        Ok(())
    }
}

/// A worker-local batch of consecutive fragments, for parallel intake.
///
/// Each worker encodes its own contiguous run of fragments into a batch, and
/// one thread commits the batches to a [`FragmentSink`] in input order. A
/// committed batch is cleared and keeps its buffers, ready for the next run.
pub struct FragmentBatch {
    num_transcripts: usize,
    encoder: Encoder,
    words: Vec<u64>,
    /// Batch-local word offsets of fragment boundaries, at least
    /// `MARK_STRIDE_WORDS` apart, where the sink may start a parallel range.
    marks: Vec<usize>,
    tally: Tally,
}

impl FragmentBatch {
    pub fn new(num_transcripts: usize) -> Self {
        Self {
            num_transcripts,
            encoder: Encoder::default(),
            words: Vec::new(),
            marks: Vec::new(),
            tally: Tally::default(),
        }
    }

    /// Add one fragment; see [`FragmentSink::push_fragment`] for the contract.
    pub fn push_fragment(&mut self, alignments: &[TranscriptAlignment]) -> io::Result<()> {
        let start = self.words.len();
        self.encoder.encode(
            alignments,
            self.num_transcripts,
            &mut self.tally,
            &mut self.words,
        )?;
        if self
            .marks
            .last()
            .is_none_or(|&last| start - last >= MARK_STRIDE_WORDS)
        {
            self.marks.push(start);
        }
        Ok(())
    }

    /// Fragments in the batch.
    pub fn len(&self) -> u64 {
        self.tally.num_processed
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn clear(&mut self) {
        self.words.clear();
        self.marks.clear();
        self.tally.clear();
    }
}

/// The ordered fragment store that [`crate::quantify_in_memory`] and
/// [`crate::run_in_memory`] consume: identical to what the BAM scanner builds
/// from the same records.
pub struct FragmentSink {
    num_transcripts: usize,
    encoder: Encoder,
    scratch: Vec<u64>,
    pub(crate) fragments: Fragments,
    pub(crate) tally: Tally,
}

impl FragmentSink {
    pub fn new(num_transcripts: usize) -> Self {
        Self {
            num_transcripts,
            encoder: Encoder::default(),
            scratch: Vec::new(),
            fragments: Fragments::default(),
            tally: Tally::default(),
        }
    }

    pub fn num_transcripts(&self) -> usize {
        self.num_transcripts
    }

    /// Add all alignment records of one consecutive QNAME group in
    /// `Aligned.toTranscriptome.out.bam`, in BAM record order. A group whose
    /// records are all unmapped still counts as processed. Record order
    /// decides mate pairing, orphan order and floating-point summation order.
    ///
    /// A transcript id out of range is an error, and leaves the sink unchanged.
    pub fn push_fragment(&mut self, alignments: &[TranscriptAlignment]) -> io::Result<()> {
        self.scratch.clear();
        self.encoder.encode(
            alignments,
            self.num_transcripts,
            &mut self.tally,
            &mut self.scratch,
        )?;
        self.fragments
            .extend_with_stride(&self.scratch, MARK_STRIDE_WORDS)
    }

    /// Append a worker batch after everything already in the sink, then clear
    /// the batch. Commit batches in input order.
    pub fn commit(&mut self, batch: &mut FragmentBatch) -> io::Result<()> {
        if batch.num_transcripts != self.num_transcripts {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "batch built for {} transcripts committed to a sink of {}",
                    batch.num_transcripts, self.num_transcripts
                ),
            ));
        }
        let ends = batch
            .marks
            .iter()
            .skip(1)
            .copied()
            .chain([batch.words.len()]);
        for (&start, end) in batch.marks.iter().zip(ends) {
            self.fragments
                .extend_with_stride(&batch.words[start..end], MARK_STRIDE_WORDS)?;
        }
        self.tally.merge(&batch.tally);
        batch.clear();
        Ok(())
    }

    /// Fragments pushed or committed so far (Salmon's `num_processed`).
    pub fn num_fragments(&self) -> u64 {
        self.tally.num_processed
    }

    /// Library-format histogram of the unique proper pairs seen so far, in
    /// [`LibraryType::ALL`] order: the evidence `--libType A` resolves from.
    pub fn unique_pair_formats(&self) -> [u64; 12] {
        self.tally.detection
    }

    /// What `--libType A` would resolve to from the fragments so far. Only
    /// unique proper pairs count, as in Salmon's alignment mode: single-end
    /// or orphan-only input stays unresolved (`None`).
    pub fn detected_library_type(&self) -> Option<LibraryType> {
        crate::library::detect(&self.tally.detection)
    }

    /// Salmon's `strand_mapping_bias` for `--libType A`: the sense share of the
    /// unique proper pairs in the detected orientation. `None` without any.
    pub fn strand_mapping_bias(&self) -> Option<f64> {
        let detected = self.detected_library_type()?;
        Some(detected.summary(&self.tally.detection).2)
    }

    pub(crate) fn into_parts(self) -> (Fragments, Tally) {
        (self.fragments, self.tally)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::MergeState;
    use bmb_io::bam::{BinRule, IntType, Record, Value};

    /// Deterministic generator for adversarial groups.
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            self.0 >> 33
        }
        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
        fn pick<T: Copy>(&mut self, items: &[T]) -> T {
            items[self.below(items.len() as u64) as usize]
        }
    }

    const REFS: usize = 5;

    /// A record and its in-memory twin. Tags are emitted with varied integer
    /// widths, some out-of-i32 range, some non-integer, and some duplicated,
    /// so the twin's `Option<i32>` must follow the BAM reader's rules.
    fn random_record(rng: &mut Lcg, name: &[u8]) -> (Record, TranscriptAlignment) {
        let tid = rng.below(REFS as u64) as i32;
        let pos = rng.pick(&[-1, 0, 3, 100, 120, 200, 220, 900]);
        let mate_pos = rng.pick(&[-1, 0, 100, 120, 200, 220]);
        let flag = rng.pick(&[
            0u16,
            16,
            4,
            1 | 64,
            1 | 128,
            1 | 64 | 16,
            1 | 128 | 16,
            1 | 8 | 64,
            1 | 8 | 128 | 16,
            1 | 64 | 32,
            1 | 4 | 64,
            256 | 1 | 128,
        ]) | if rng.below(4) == 0 { 256 } else { 0 };
        let mate_tid = if rng.below(5) == 0 {
            rng.pick(&[-1, ((tid + 1) % REFS as i32)])
        } else {
            tid
        };
        let tlen = rng.pick(&[0, 1, 175, -175, 999, -1000, 1500, i32::MIN + 1]);
        let cigar_len = rng.pick(&[1u32, 50, 75, 70_000]);
        let cigar = if rng.below(3) == 0 {
            vec![(cigar_len << 4), (5 << 4) | 2, (10 << 4) | 4, (3 << 4) | 1]
        } else {
            vec![cigar_len << 4]
        };
        let span = bmb_io::bam::reference_length(&cigar);
        let mut tags = Vec::new();
        let mut score = None;
        let mut hi = None;
        let mut seen = [false; 2];
        for _ in 0..rng.below(4) {
            let which = rng.below(3);
            let key = [b"AS", b"HI", b"NH"][which as usize];
            let (value, read) = match rng.below(6) {
                0 => (Value::Int(IntType::U8, 200), Some(200)),
                1 => (Value::Int(IntType::I8, -3), Some(-3)),
                2 => (Value::Int(IntType::U32, 3_000_000_000), None),
                3 => (Value::Int(IntType::I32, -70_000), Some(-70_000)),
                4 => (Value::String(b"x".to_vec()), None),
                _ => {
                    let v = rng.below(3) as i64;
                    (Value::Int(IntType::U16, v), Some(v as i32))
                }
            };
            if which < 2 && !seen[which as usize] {
                seen[which as usize] = true;
                if which == 0 {
                    score = read;
                } else {
                    hi = read;
                }
            }
            tags.push((*key, value));
        }
        let record = Record {
            ref_id: tid,
            pos,
            mapq: 255,
            flag,
            next_ref_id: mate_tid,
            next_pos: mate_pos,
            tlen,
            read_name: name.to_vec(),
            cigar,
            seq: vec![b'A'; 10],
            qual: vec![30; 10],
            tags,
        };
        let twin = TranscriptAlignment {
            tid: tid as u32,
            pos,
            flag,
            mate_tid,
            mate_pos,
            tlen,
            ref_span: span,
            score,
            hi,
        };
        (record, twin)
    }

    /// A proper pair (optionally with HI) so groups also contain real pairs.
    fn pair(rng: &mut Lcg, name: &[u8], hi: Option<i32>) -> [(Record, TranscriptAlignment); 2] {
        let tid = rng.below(REFS as u64) as i32;
        let (p1, p2) = (rng.pick(&[0, 100, 300]), rng.pick(&[150, 400, 800]));
        let tlen = rng.pick(&[150, 250, 1000, 1200]);
        let fw = rng.below(2) == 0;
        let mfw = rng.below(3) == 0;
        let score = rng.pick(&[None, Some(10), Some(-4)]);
        let make = |first: bool| {
            let flag = 1
                | if first { 64 } else { 128 }
                | if (first && !fw) || (!first && !mfw) {
                    16
                } else {
                    0
                };
            let (pos, mate_pos) = if first { (p1, p2) } else { (p2, p1) };
            let tlen = if first { tlen } else { -tlen };
            let mut tags = Vec::new();
            if let Some(h) = hi {
                tags.push((*b"HI", Value::Int(IntType::U8, h as i64)));
            }
            if let Some(s) = score {
                tags.push((*b"AS", Value::Int(IntType::I8, s as i64)));
            }
            (
                Record {
                    ref_id: tid,
                    pos,
                    mapq: 255,
                    flag,
                    next_ref_id: tid,
                    next_pos: mate_pos,
                    tlen,
                    read_name: name.to_vec(),
                    cigar: vec![75 << 4],
                    seq: vec![b'A'; 75],
                    qual: vec![30; 75],
                    tags,
                },
                TranscriptAlignment {
                    tid: tid as u32,
                    pos,
                    flag,
                    mate_tid: tid,
                    mate_pos,
                    tlen,
                    ref_span: 75,
                    score,
                    hi,
                },
            )
        };
        [make(true), make(false)]
    }

    fn random_groups(seed: u64, count: usize) -> Vec<Vec<(Record, TranscriptAlignment)>> {
        let mut rng = Lcg(seed);
        (0..count)
            .map(|i| {
                let name = format!("q{i}").into_bytes();
                let mut group = Vec::new();
                for _ in 0..rng.below(4) {
                    let hi = rng.pick(&[None, Some(1), Some(2), Some(1)]);
                    group.extend(pair(&mut rng, &name, hi));
                }
                for _ in 0..rng.below(4) {
                    group.push(random_record(&mut rng, &name));
                }
                // Shuffle so mates, orphans and duplicates interleave.
                for j in (1..group.len()).rev() {
                    group.swap(j, rng.below(j as u64 + 1) as usize);
                }
                if group.is_empty() {
                    // An all-unmapped read still counts as processed.
                    let (mut r, mut t) = random_record(&mut rng, &name);
                    r.flag |= 4;
                    t.flag |= 4;
                    group.push((r, t));
                }
                group
            })
            .collect()
    }

    fn snapshot(fragments: &Fragments, tally: &Tally) -> (Vec<Vec<Hit>>, Vec<u64>) {
        let mut hits = Vec::new();
        fragments.visit(|h| hits.push(h.to_vec()));
        let mut split = Vec::new();
        for range in fragments.ranges() {
            fragments.visit_range(range, |h| split.push(h.to_vec()));
        }
        assert_eq!(
            split, hits,
            "ranges must cover the store on fragment boundaries"
        );
        let mut t = vec![tally.num_processed];
        t.extend(&tally.opposite);
        t.extend(&tally.same);
        t.extend(tally.detection);
        (hits, t)
    }

    fn bam_store(groups: &[Vec<(Record, TranscriptAlignment)>]) -> (Vec<Vec<Hit>>, Vec<u64>) {
        let mut state = MergeState::new(REFS, MARK_STRIDE_WORDS);
        let mut raw = Vec::new();
        for (record, _) in groups.iter().flatten() {
            raw.clear();
            record.encode(BinRule::Sam, &mut raw).unwrap();
            state.feed_record(&raw).unwrap();
        }
        let (fragments, tally) = state.finish().unwrap();
        snapshot(&fragments, &tally)
    }

    #[test]
    fn sequential_push_builds_the_bam_scanner_store_and_tallies() {
        for seed in [1, 2, 3, 0xdead_beef] {
            let groups = random_groups(seed, 3000);
            let expected = bam_store(&groups);
            let mut sink = FragmentSink::new(REFS);
            let mut twins = Vec::new();
            for group in &groups {
                twins.clear();
                twins.extend(group.iter().map(|g| g.1));
                sink.push_fragment(&twins).unwrap();
            }
            assert_eq!(sink.num_fragments(), groups.len() as u64);
            let (fragments, tally) = sink.into_parts();
            let actual = snapshot(&fragments, &tally);
            assert_eq!(actual.1, expected.1, "tallies, seed {seed}");
            assert_eq!(actual.0, expected.0, "fragments, seed {seed}");
        }
    }

    #[test]
    fn batched_commits_in_order_equal_sequential_pushes() {
        let groups = random_groups(7, 20_000);
        let expected = bam_store(&groups);
        let twins: Vec<Vec<TranscriptAlignment>> = groups
            .iter()
            .map(|g| g.iter().map(|r| r.1).collect())
            .collect();
        for chunk in [1, 13, 997, 20_000] {
            let batches: Vec<FragmentBatch> = std::thread::scope(|s| {
                let handles: Vec<_> = twins
                    .chunks(chunk)
                    .map(|part| {
                        s.spawn(move || {
                            let mut b = FragmentBatch::new(REFS);
                            for g in part {
                                b.push_fragment(g).unwrap();
                            }
                            b
                        })
                    })
                    .collect();
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });
            let mut sink = FragmentSink::new(REFS);
            for mut b in batches {
                let n = b.len();
                sink.commit(&mut b).unwrap();
                assert!(b.is_empty() && n > 0);
            }
            let (fragments, tally) = sink.into_parts();
            assert_eq!(snapshot(&fragments, &tally), expected, "chunk {chunk}");
        }
        // A reused batch with interleaved sequential pushes is still in order.
        let mut sink = FragmentSink::new(REFS);
        let mut batch = FragmentBatch::new(REFS);
        for (i, g) in twins.iter().enumerate() {
            if i % 3 == 0 {
                sink.commit(&mut batch).unwrap();
                sink.push_fragment(g).unwrap();
            } else {
                batch.push_fragment(g).unwrap();
            }
        }
        sink.commit(&mut batch).unwrap();
        let (fragments, tally) = sink.into_parts();
        assert_eq!(snapshot(&fragments, &tally), expected);
    }

    #[test]
    fn large_batches_keep_parallel_range_marks() {
        let mut batch = FragmentBatch::new(1);
        let a = TranscriptAlignment {
            tid: 0,
            pos: 0,
            flag: 0,
            mate_tid: -1,
            mate_pos: -1,
            tlen: 0,
            ref_span: 75,
            score: None,
            hi: None,
        };
        // 3 words per single-hit fragment: ~4 marks' worth.
        for _ in 0..(4 * MARK_STRIDE_WORDS / 3 + 10) {
            batch.push_fragment(&[a]).unwrap();
        }
        let mut sink = FragmentSink::new(1);
        sink.commit(&mut batch).unwrap();
        assert!(sink.fragments.ranges().len() >= 4);
    }

    #[test]
    fn out_of_range_transcripts_fail_without_changing_the_sink() {
        let mut sink = FragmentSink::new(2);
        let mut a = TranscriptAlignment {
            tid: 2,
            pos: 0,
            flag: 0,
            mate_tid: -1,
            mate_pos: -1,
            tlen: 0,
            ref_span: 75,
            score: None,
            hi: None,
        };
        let ok = TranscriptAlignment { tid: 1, ..a };
        let err = sink.push_fragment(&[ok, a]).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert_eq!(sink.num_fragments(), 0);
        // Unmapped records are skipped before the range check, as in the BAM path.
        a.flag = 4;
        sink.push_fragment(&[a]).unwrap();
        assert_eq!(sink.num_fragments(), 1);
        let mut batch = FragmentBatch::new(3);
        assert_eq!(
            sink.commit(&mut batch).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );
    }
}
