//! The statistics of a FASTQ file that are plain counts, for any run of consecutive reads.
use super::{ADAPTERS, invalid, looks_like_colorspace, trim_cr};
use std::io;

/// Columns of `bases`: G, A, T, C, N and anything else, in either case.
const CLASSES: [u8; 256] = {
    let mut classes = [5; 256];
    let names = *b"GATCN";
    let mut i = 0;
    while i < names.len() {
        classes[names[i] as usize] = i as u8;
        classes[names[i].to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }
    classes
};
pub(super) const ADAPTER_LEN: usize = 12;
/// Adapters are found as the last 12 base classes, three bits each.
const KMER_MASK: u64 = (1 << (3 * ADAPTER_LEN)) - 1;
const ADAPTER_KMERS: [u64; ADAPTERS.len()] = {
    let mut kmers = [0; ADAPTERS.len()];
    let mut a = 0;
    while a < ADAPTERS.len() {
        assert!(ADAPTERS[a].1.len() == ADAPTER_LEN);
        let mut i = 0;
        while i < ADAPTER_LEN {
            kmers[a] = kmers[a] << 3 | CLASSES[ADAPTERS[a].1[i] as usize] as u64;
            i += 1;
        }
        a += 1;
    }
    kmers
};
/// Whether an adapter ends with these four base classes.
const ADAPTER_ENDS: [bool; 1 << 12] = {
    let mut ends = [false; 1 << 12];
    let mut a = 0;
    while a < ADAPTERS.len() {
        ends[(ADAPTER_KMERS[a] & 0xfff) as usize] = true;
        a += 1;
    }
    ends
};

/// Counts for some consecutive reads. Any thread can make them.
#[derive(Default)]
pub struct Counts {
    /// Whether the first read looks like colorspace. These counts are then wrong.
    pub(super) colorspace: bool,
    pub(super) reads: u64,
    pub(super) total_bases: u64,
    pub(super) bases: Vec<[u32; 8]>,
    pub(super) quals: Vec<[u32; 128]>,
    pub(super) lengths: Vec<u32>,
    pub(super) averages: Vec<u32>,
    /// Reads whose first hit of each adapter starts at this position.
    pub(super) adapter_starts: Vec<[u32; ADAPTERS.len()]>,
    /// Length of the longest read, if that is over 12.
    pub(super) longest: usize,
    /// Adapter hits in reads of 12 bases before any longer read.
    pub(super) early_hits: [u32; ADAPTERS.len()],
}

impl Counts {
    /// Count the name, bases and qualities of each read.
    pub fn of<'a>(
        records: impl IntoIterator<Item = (&'a [u8], &'a [u8], &'a [u8])>,
    ) -> io::Result<Self> {
        let mut counts = Self::default();
        for (_, seq, qual) in records {
            let seq = trim_cr(seq);
            if counts.reads == 0 {
                counts.colorspace = looks_like_colorspace(seq);
            }
            counts.add(seq, trim_cr(qual))?;
        }
        Ok(counts)
    }

    pub(super) fn add(&mut self, seq: &[u8], qual: &[u8]) -> io::Result<()> {
        if qual.iter().fold(false, |bad, &q| bad | !(33..=126).contains(&q)) {
            return Err(invalid("invalid quality character"));
        }
        self.reads += 1;
        self.total_bases += seq.len() as u64;
        if self.lengths.len() <= seq.len() {
            self.lengths.resize(seq.len() + 1, 0);
        }
        self.lengths[seq.len()] += 1;
        if seq.len() > self.longest && seq.len() > ADAPTER_LEN {
            self.longest = seq.len();
            self.adapter_starts.resize(seq.len() + 1 - ADAPTER_LEN, Default::default());
        }
        if self.bases.len() < seq.len() {
            self.bases.resize(seq.len(), [0; 8]);
        }
        let mut kmer = KMER_MASK;
        let mut found = 0u8;
        for (i, (&b, counts)) in seq.iter().zip(&mut self.bases).enumerate() {
            let class = CLASSES[b as usize];
            counts[(class & 7) as usize] += 1;
            kmer = kmer << 3 | class as u64;
            if ADAPTER_ENDS[(kmer & 0xfff) as usize] {
                for (a, &adapter) in ADAPTER_KMERS.iter().enumerate() {
                    if kmer & KMER_MASK == adapter && found & 1 << a == 0 {
                        found |= 1 << a;
                        if self.longest > 0 {
                            self.adapter_starts[i + 1 - ADAPTER_LEN][a] += 1;
                        } else {
                            self.early_hits[a] += 1;
                        }
                    }
                }
            }
        }
        if qual.is_empty() {
            return Ok(());
        }
        if self.quals.len() < qual.len() {
            self.quals.resize(qual.len(), [0; 128]);
        }
        for (&q, counts) in qual.iter().zip(&mut self.quals) {
            counts[(q & 127) as usize] += 1;
        }
        self.averages.resize(128, 0);
        let sum: usize = qual.iter().map(|&q| q as usize).sum();
        self.averages[sum / qual.len()] += 1;
        Ok(())
    }
}
