use std::cmp::Reverse;
use std::collections::{BinaryHeap, VecDeque};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::thread::{self, JoinHandle};
use std::time::{Duration, Instant};

use bmb_count::{Annotation, CountOptions, FeatureCountsAccumulator};
use bmb_io::bam::{self, Header, RecordSet, RecordView};
use bmb_io::bamstream::{SliceBamReader, StreamWriter};
use bmb_markdup::{DuplicateFinder, Duplicates, MarkdupCompat, Options};
use bmb_qc::samtools_flagstat::Flagstat;
use bmb_qc::samtools_idxstats::Idxstats;
use bmb_qc::samtools_stats::{Record, Stats};
use bmb_rnaseq_qc::bigwig::{CoverageAccumulator, write_bigwig};
use bmb_rnaseq_qc::dupradar::{DupRadarAnnotation, DupRadarConfig};
use bmb_rnaseq_qc::ref_prep::{extract_quoted_attr, gtf_to_bed12_records};
use bmb_rnaseq_qc::rseqc::{DEFAULT_SATURATION_SEED, RseqcBedModel, RseqcConfig};
use bmb_rnaseq_qc::{RnaseqBamQc, RnaseqBamQcConfig};
use rayon::prelude::*;

mod fanout;
mod indexed_bam;
use fanout::{Batches, Each, Encoded, Fanout, Share};
use indexed_bam::IndexedBam;

pub(super) struct QcReference {
    bed: RseqcBedModel,
    dup: DupRadarAnnotation,
    features: Annotation,
    attribute: &'static str,
    gtf_name: String,
    bed_name: String,
}

impl QcReference {
    pub(super) fn load(filtered: &Path, bed_path: &Path) -> io::Result<Self> {
        let records = gtf_to_bed12_records(BufReader::new(File::open(filtered)?))?;
        let attribute = biotype_attribute(filtered)?;
        let (bed, (dup, features)) = rayon::join(
            || RseqcBedModel::from_bed12(&records),
            || {
                rayon::join(
                    || DupRadarAnnotation::from_gtf_file(filtered, "exon"),
                    || Annotation::read(filtered, attribute, "exon"),
                )
            },
        );
        let (dup, features) = (dup?, features?);
        let gtf_name = super::basename(filtered)?.to_owned();
        let bed_name = super::basename(bed_path)?.to_owned();
        Ok(Self {
            bed,
            dup,
            features,
            attribute,
            gtf_name,
            bed_name,
        })
    }
}

fn biotype_attribute(filtered: &Path) -> io::Result<&'static str> {
    for line in BufReader::new(File::open(filtered)?).lines() {
        let line = line?;
        let columns: Vec<_> = line.splitn(9, '\t').collect();
        if let [_, _, "exon", _, _, _, _, _, attrs] = columns.as_slice() {
            if extract_quoted_attr(attrs, "gene_type").is_none()
                && extract_quoted_attr(attrs, "gene_biotype").is_some()
            {
                return Ok("gene_biotype");
            }
            break;
        }
    }
    Ok("gene_type")
}

pub(super) struct Pipeline<'a> {
    root: &'a Path,
    sample: &'a str,
    reference_name: &'a str,
    threads: usize,
    bam_name: String,
}

impl<'a> Pipeline<'a> {
    pub(super) fn new(
        root: &'a Path,
        sample: &'a str,
        fasta: &'a Path,
        threads: usize,
    ) -> io::Result<Self> {
        fs::create_dir_all(root.join("samtools_stats"))?;
        fs::create_dir_all(root.join("picard_metrics"))?;
        Ok(Self {
            root,
            sample,
            reference_name: super::uncompressed_basename(fasta)?,
            threads,
            bam_name: format!("{sample}.markdup.sorted.bam"),
        })
    }

    pub(super) fn sort(
        &self,
        genomic: RecordSet,
        pool: &rayon::ThreadPool,
    ) -> io::Result<RecordSet> {
        let order = sort_order(&genomic, pool)?;
        let header = sorted_header(genomic.header.clone())?;

        let encoded = pool.install(|| encode_in_order(&header, &genomic, &order))?;
        drop(order);
        drop(genomic);
        RecordSet::from_stream(encoded)
    }

    /// Merge the shards into one sorted file, and find the duplicates on the way.
    pub(super) fn sort_spill(
        &self,
        header: Header,
        shards: Shards,
        pool: &rayon::ThreadPool,
    ) -> io::Result<(PathBuf, Duplicates)> {
        let header = sorted_header(header)?;
        let options = self.mark_options(Vec::new());
        let mut finder =
            pool.install(|| DuplicateFinder::new(&header, &options, MarkdupCompat::Picard350))?;
        let sorted = shards.dir.join(format!("{}.sorted.nspill", self.sample));
        let mut writer = StreamWriter::create(&sorted, self.threads)?;
        header.write(&mut writer)?;
        let mut fanout = Fanout::new(self.threads);
        fanout.add("sorted spill", Encoded(&mut writer));
        fanout.add("duplicate search", Batches::new(|records: &[&[u8]]| {
            pool.install(|| finder.add(records.len(), |i| records[i]))
        }));
        fanout.run_stream(|emit| {
            let mut batch = Vec::new();
            shards.merge(|raw| {
                bam::write_raw_record(&mut batch, raw)?;
                if batch.len() >= MERGE_BATCH_BYTES {
                    emit(&mut batch)?;
                }
                Ok(())
            })?;
            emit(&mut batch)
        })?;
        writer.finish()?;
        Ok((sorted, pool.install(|| finder.select())))
    }

    fn mark_options(&self, inputs: Vec<PathBuf>) -> Options {
        let compat = MarkdupCompat::Picard350;
        let metrics = self.root.join(format!(
            "picard_metrics/{}.markdup.sorted.metrics.txt",
            self.sample
        ));
        Options {
            inputs,
            output: self.root.join(&self.bam_name),
            metrics,
            pg_version: compat.default_pg_version().to_owned(),
            pg_command_line: format!("bmb rnaseq --sample {}", self.sample),
            threads: self.threads,
        }
    }

    /// Mark duplicates in resident records and write every output. `strand` is
    /// asked for only once the duplicates are known.
    pub(super) fn mark_and_write(
        &self,
        sorted: RecordSet,
        reference: Option<&QcReference>,
        strand: impl FnOnce() -> io::Result<u8>,
        pool: &rayon::ThreadPool,
    ) -> io::Result<()> {
        let options = self.mark_options(Vec::new());
        let duplicates = pool.install(|| {
            let mut finder =
                DuplicateFinder::new(&sorted.header, &options, MarkdupCompat::Picard350)?;
            finder.add_set(&sorted)?;
            Ok::<_, io::Error>(finder.select())
        })?;
        let header = duplicates.header().clone();
        self.write_records(&header, reference, strand()?, pool, |fanout| {
            fanout.run_stream(|emit| duplicates.mark_set(&sorted, &options, emit).map(|_| ()))
        })?;
        drop(sorted);
        Ok(())
    }

    pub(super) fn mark_and_write_spill(
        &self,
        (sorted, duplicates): (PathBuf, Duplicates),
        reference: Option<&QcReference>,
        strand: u8,
        pool: &rayon::ThreadPool,
    ) -> io::Result<()> {
        let options = self.mark_options(vec![sorted]);
        let header = duplicates.header().clone();
        self.write_records(&header, reference, strand, pool, |fanout| {
            fanout.run_stream(|emit| duplicates.mark_files(&options, emit).map(|_| ()))?;
            fs::remove_file(&options.inputs[0])
        })
    }

    fn write_records(
        &self,
        header: &Header,
        reference: Option<&QcReference>,
        strand: u8,
        pool: &rayon::ThreadPool,
        feed: impl FnOnce(Fanout<'_>) -> io::Result<()>,
    ) -> io::Result<()> {
        let mut bam = IndexedBam::create(&self.root.join(&self.bam_name), self.threads)?;
        header.write(&mut bam)?;
        let shares = (self.threads / 8).clamp(1, MAX_SHARES);
        let mut stats = SamtoolsStats::new(header);
        let mut stat_counts: Vec<_> = (0..shares).map(|_| StatCounts::default()).collect();
        let mut more_dupradar = Vec::new();
        let mut sequences = Vec::new();
        let mut qc = reference
            .map(|reference| {
                let cfg = RnaseqBamQcConfig {
                    rseqc: RseqcConfig {
                        sample_name: self.sample.to_owned(),
                        bam_basename: self.bam_name.clone(),
                        bed_basename: reference.bed_name.clone(),
                        emit_inner_distance_txt: true,
                        saturation_seed: DEFAULT_SATURATION_SEED,
                    },
                    dupradar: DupRadarConfig {
                        sample_name: self.sample.to_owned(),
                        stranded: strand,
                        paired_end: true,
                    },
                };
                RnaseqBamQc::from_header(cfg, header, &reference.bed, &reference.dup)
            })
            .transpose()?;

        let mut stranded = (qc.is_some() && strand != 0)
            .then(|| strand_coverage(header))
            .transpose()?;
        let mut counts = reference
            .map(|reference| {
                FeatureCountsAccumulator::new(
                    &reference.features,
                    &header.refs,
                    &CountOptions {
                        strand,
                        threads: self.threads,
                        ..CountOptions::default()
                    },
                )
            })
            .transpose()?;
        let mut fanout = Fanout::new(self.threads);
        fanout.add("BAM", Encoded(&mut bam));
        fanout.add(
            "samtools stats",
            Each(|raw: &[u8], rec: RecordView<'_>| stats.add_ordered(raw, rec)),
        );
        for (i, counts) in stat_counts.iter_mut().enumerate() {
            let counts = Each(|raw: &[u8], rec: RecordView<'_>| counts.add(raw, rec));
            fanout.add("samtools stats counts", Share::new(counts, i, shares));
        }
        if let Some(qc) = &mut qc {
            let (coverage, rseqc, dupradar) = qc.consumers();
            sequences = rseqc.split_sequences(shares);
            fanout.add("RSeQC", Each(|_: &[u8], rec: RecordView<'_>| rseqc.push_record(rec)));
            for sequences in &mut sequences {
                fanout.add("RSeQC sequences", Each(|_: &[u8], rec: RecordView<'_>| {
                    sequences.push_record(rec);
                    Ok(())
                }));
            }
            more_dupradar.extend((1..shares).map(|_| dupradar.fresh()));
            for (i, dupradar) in std::iter::once(dupradar).chain(&mut more_dupradar).enumerate() {
                fanout.add("dupRadar", Each(move |_: &[u8], rec: RecordView<'_>| {
                    dupradar.push_share(rec, i, shares);
                    Ok(())
                }));
            }
            fanout.add("coverage", Each(|_: &[u8], rec: RecordView<'_>| {
                coverage.push_record(rec);
                Ok(())
            }));
        }
        if let Some(coverage) = &mut stranded {
            fanout.add("stranded coverage", Each(|_: &[u8], rec: RecordView<'_>| {
                coverage[coverage_strand(rec.flag(), strand)].push_record(rec);
                Ok(())
            }));
        }
        if let Some(counts) = &mut counts {
            fanout.add("featureCounts", Each(|_: &[u8], rec: RecordView<'_>| {
                counts.add_record_view(&rec)
            }));
        }
        feed(fanout)?;
        for counts in &stat_counts {
            stats.stats.merge_counts(&counts.stats);
        }
        drop(stat_counts);

        let stats_dir = self.root.join("samtools_stats");
        let unmarked_name = format!("{}.sorted.bam", self.sample);
        let mut outputs = Outputs::default();
        outputs.add("BAM index", || {
            bam.finish(&self.root.join(format!("{}.bai", self.bam_name)))
        });
        // nf-core also runs samtools on the BAM from before duplicate marking.
        // It holds the same records in the same order, without the flag.
        let unmarked = stats.without_duplicates();
        for (stats, bam) in [(unmarked, unmarked_name.as_str()), (stats, self.bam_name.as_str())] {
            let dir = &stats_dir;
            outputs.add("samtools stats", move || stats.write(dir, bam, self.reference_name));
        }
        if let Some(qc) = qc {
            let bigwig_dir = self.root.join("bigwig");
            fs::create_dir_all(&bigwig_dir)?;
            let (coverage, mut rseqc, mut dupradar) = qc.into_consumers();
            let stranded = stranded.into_iter().flatten().zip([".forward", ".reverse"]);
            for (coverage, suffix) in std::iter::once((coverage, "")).chain(stranded) {
                let path = bigwig_dir.join(format!("{}{suffix}.bigWig", self.sample));
                outputs.add("bigWig", move || {
                    write_bigwig(&coverage.finish(), File::create(path)?).map(|_| ())
                });
            }
            outputs.add("RSeQC", || {
                for share in sequences {
                    rseqc.add_sequences(share);
                }
                rseqc.finish()?.write_nfcore_tree(&self.root.join("rseqc"), self.sample)
            });
            outputs.add("dupRadar", move || {
                for share in more_dupradar {
                    dupradar.merge(share);
                }
                dupradar.finish().write_nfcore_tree(&self.root.join("dupradar"))
            });
        }
        if let Some((counts, reference)) = counts.zip(reference) {
            outputs.add("featureCounts", move || {
                self.write_featurecounts(counts, reference, strand)
            });
        }
        outputs.write(pool)
    }

    fn write_featurecounts(
        &self,
        counts: FeatureCountsAccumulator<'_>,
        reference: &QcReference,
        strand: u8,
    ) -> io::Result<()> {
        let dir = self.root.join("featurecounts");
        fs::create_dir_all(&dir)?;
        let output_name = format!("{}.featureCounts.tsv", self.sample);
        let command = [
            "featureCounts",
            "-B",
            "-C",
            "-g",
            reference.attribute,
            "-t",
            "exon",
            "-p",
            "-T",
            // SUBREAD_FEATURECOUNTS uses nf-core's process_medium (6 CPUs).
            "6",
            "-a",
            &reference.gtf_name,
            "-s",
            &strand.to_string(),
            "-o",
            &output_name,
            &self.bam_name,
        ]
        .map(str::to_owned);
        counts.finish_to_files(
            &dir.join(output_name),
            self.bam_name.clone(),
            &command,
            self.sample,
            &dir.join(self.sample),
        )?;
        Ok(())
    }
}

type Output<'a> = Box<dyn FnOnce() -> io::Result<()> + Send + 'a>;

/// Output files that depend on the finished record stream but not on each other.
#[derive(Default)]
struct Outputs<'a>(Vec<(&'static str, Output<'a>)>);

impl<'a> Outputs<'a> {
    fn add(&mut self, name: &'static str, output: impl FnOnce() -> io::Result<()> + Send + 'a) {
        self.0.push((name, Box::new(output)));
    }

    fn write(self, pool: &rayon::ThreadPool) -> io::Result<()> {
        let times: Vec<(&str, Duration)> = pool.install(|| {
            self.0
                .into_par_iter()
                .with_max_len(1)
                .map(|(name, output)| {
                    let start = Instant::now();
                    output().map(|()| (name, start.elapsed()))
                })
                .collect::<io::Result<_>>()
        })?;
        let times: Vec<_> =
            times.iter().map(|(name, time)| format!("{name} {:.1}s", time.as_secs_f64())).collect();
        eprintln!("QC outputs written in: {}", times.join(", "));
        Ok(())
    }
}

/// Threads each of the slowest consumers can be split over.
const MAX_SHARES: usize = 3;

/// Merged records handed to the sorted spill's consumers at a time. The duplicate search
/// spreads each batch over every thread, which costs more than the search when batches
/// are small.
const MERGE_BATCH_BYTES: usize = 32 << 20;

/// Shards sorted and written behind the aligner. Each holds up to `limit`
/// bytes of records, so this also bounds the memory they add.
const SHARD_WRITERS: usize = 3;

pub(super) struct Shards {
    dir: PathBuf,
    paths: Vec<PathBuf>,
    writers: VecDeque<JoinHandle<io::Result<()>>>,
    pub(super) limit: usize,
}

impl Shards {
    pub(super) fn new(dir: &Path, limit: usize) -> Self {
        Self {
            dir: dir.to_owned(),
            paths: Vec::new(),
            writers: VecDeque::new(),
            limit,
        }
    }

    /// Queue the records in `bytes`, a header and the records after it, as the
    /// next shard, and leave only the header there. An error from an earlier
    /// shard's writer can surface here or in [`Self::wait`].
    pub(super) fn flush(
        &mut self,
        header: &Header,
        bytes: &mut Vec<u8>,
        pool: &Arc<rayon::ThreadPool>,
    ) -> io::Result<()> {
        let data = std::mem::take(bytes);
        header.write(bytes)?;
        if data.len() == bytes.len() {
            return Ok(());
        }
        while self.writers.len() >= SHARD_WRITERS {
            self.wait_oldest()?;
        }
        let path = self.dir.join(format!("genomic.{}.bin", self.paths.len()));
        self.paths.push(path.clone());
        let pool = Arc::clone(pool);
        let writer = thread::Builder::new()
            .name("star-shard".into())
            .spawn(move || write_shard(&path, data, &pool))?;
        self.writers.push_back(writer);
        Ok(())
    }

    fn wait_oldest(&mut self) -> io::Result<()> {
        self.writers.pop_front().map_or(Ok(()), |writer| {
            writer
                .join()
                .unwrap_or_else(|_| Err(io::Error::other("a shard writer panicked")))
        })
    }

    /// Wait until every queued shard is on disk.
    pub(super) fn wait(&mut self) -> io::Result<()> {
        while !self.writers.is_empty() {
            self.wait_oldest()?;
        }
        Ok(())
    }

    fn merge(mut self, mut visit: impl FnMut(&[u8]) -> io::Result<()>) -> io::Result<()> {
        self.wait()?;
        let mut cursors = self
            .paths
            .iter()
            .map(|path| SliceBamReader::new(BufReader::with_capacity(64 << 10, File::open(path)?)))
            .collect::<io::Result<Vec<_>>>()?;
        // Each shard is a contiguous range of original ordinals. With one
        // head per shard, ties need only the shard number.
        let mut heads = vec![Vec::new(); cursors.len()];
        let mut heap = BinaryHeap::new();
        for (shard, cursor) in cursors.iter_mut().enumerate() {
            if let Some(raw) = cursor.next_record()? {
                heads[shard].extend_from_slice(raw);
                heap.push(Reverse((coordinate_key(RecordView::new(raw)?), shard)));
            }
        }
        while let Some(Reverse((_, shard))) = heap.pop() {
            visit(&heads[shard])?;
            if let Some(raw) = cursors[shard].next_record()? {
                heads[shard].clear();
                heads[shard].extend_from_slice(raw);
                heap.push(Reverse((coordinate_key(RecordView::new(raw)?), shard)));
            }
        }
        drop(cursors);
        for path in &self.paths {
            fs::remove_file(path)?;
        }
        Ok(())
    }
}

impl Drop for Shards {
    /// After an error, let the writers finish before the scratch directory goes.
    fn drop(&mut self) {
        for writer in self.writers.drain(..) {
            let _ = writer.join();
        }
    }
}

fn write_shard(path: &Path, data: Vec<u8>, pool: &rayon::ThreadPool) -> io::Result<()> {
    let set = RecordSet::from_stream(data)?;
    let order = sort_order(&set, pool)?;
    let mut writer = BufWriter::with_capacity(1 << 20, File::create(path)?);
    set.header.write(&mut writer)?;
    for (_, i) in order {
        bam::write_raw_record(&mut writer, set.record(i))?;
    }
    writer.flush()
}

/// `header`, then `set`'s records in `order`, as one uncompressed BAM stream.
fn encode_in_order(
    header: &Header,
    set: &RecordSet,
    order: &[(u64, usize)],
) -> io::Result<Vec<u8>> {
    const CHUNK: usize = 1 << 14;
    let mut head = Vec::new();
    header.write(&mut head)?;
    let sizes: Vec<usize> = order
        .par_chunks(CHUNK)
        .map(|chunk| chunk.iter().map(|&(_, i)| 4 + set.record(i).len()).sum())
        .collect();
    let mut encoded = vec![0; head.len() + sizes.iter().sum::<usize>()];
    let (start, mut rest) = encoded.split_at_mut(head.len());
    start.copy_from_slice(&head);
    let mut parts = Vec::with_capacity(sizes.len());
    for size in sizes {
        let (part, after) = rest.split_at_mut(size);
        parts.push(part);
        rest = after;
    }
    parts
        .into_par_iter()
        .zip(order.par_chunks(CHUNK))
        .try_for_each(|(mut part, chunk)| {
            chunk
                .iter()
                .try_for_each(|&(_, i)| bam::write_raw_record(&mut part, set.record(i)))
        })?;
    Ok(encoded)
}

fn sort_order(genomic: &RecordSet, pool: &rayon::ThreadPool) -> io::Result<Vec<(u64, usize)>> {
    let mut order: Vec<_> = pool.install(|| {
        (0..genomic.len())
            .into_par_iter()
            .map(|i| RecordView::new(genomic.record(i)).map(|view| (coordinate_key(view), i)))
            .collect::<io::Result<_>>()
    })?;
    // The original ordinal explicitly breaks ties across parallel partitions.
    pool.install(|| order.par_sort_unstable());
    Ok(order)
}

fn sorted_header(mut header: Header) -> io::Result<Header> {
    let head_end = header
        .text
        .iter()
        .position(|&b| b == b'\n')
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing STAR BAM header"))?;
    header
        .text
        .splice(..head_end, b"@HD\tVN:1.4\tSO:coordinate".iter().copied());
    header
        .text
        .extend_from_slice(b"@PG\tID:samtools\tPN:samtools\tPP:STAR\tVN:1.24\n");
    header
        .text
        .extend_from_slice(b"@PG\tID:samtools.1\tPN:samtools\tPP:samtools\tVN:1.24\n");

    Ok(header)
}

fn coordinate_key(view: RecordView<'_>) -> u64 {
    // samtools 1.24 coordinate sort compares TID, position, then BAM_FREVERSE.
    // Casting TID takes -1 (no coordinate) after every real contig.
    (u64::from(view.ref_id() as u32) << 32)
        | (u64::from(view.pos().wrapping_add(1) as u32) << 1)
        | u64::from(view.flag() & 0x10 != 0)
}

fn strand_coverage(header: &Header) -> io::Result<[CoverageAccumulator; 2]> {
    let chroms = header
        .refs
        .iter()
        .map(|r| {
            let name = std::str::from_utf8(&r.name).map_err(io::Error::other)?;
            Ok((name.to_owned(), r.len))
        })
        .collect::<io::Result<Vec<_>>>()?;
    Ok([
        CoverageAccumulator::new(chroms.clone()),
        CoverageAccumulator::new(chroms),
    ])
}

fn coverage_strand(flag: u16, strand: u8) -> usize {
    // BEDTools genomecov -du flips the second mate only for mapped pairs.
    let is_reverse = flag & 0x10 != 0;
    let flip_second_mate = flag & (0x1 | 0x8 | 0x80) == (0x1 | 0x80);
    usize::from(is_reverse ^ flip_second_mate ^ (strand == 2))
}

pub(super) fn integer_tag(rec: RecordView<'_>, tag: &[u8; 2]) -> Option<i64> {
    let mut aux = rec.aux()?;
    while aux.len() >= 3 {
        let ty = aux[2];
        let body = &aux[3..];
        let len = bam::aux_value_len(ty, body)?;
        let value = body.get(..len)?;
        if &aux[..2] == tag {
            return Some(match ty {
                b'c' => i64::from(value[0] as i8),
                b'C' => i64::from(value[0]),
                b's' => i64::from(i16::from_le_bytes(value.try_into().ok()?)),
                b'S' => i64::from(u16::from_le_bytes(value.try_into().ok()?)),
                b'i' => i64::from(i32::from_le_bytes(value.try_into().ok()?)),
                b'I' => i64::from(u32::from_le_bytes(value.try_into().ok()?)),
                _ => return None,
            });
        }
        aux = &body[len..];
    }
    None
}

/// One share of the samtools stats counts.
#[derive(Default)]
struct StatCounts {
    stats: Stats,
    cigar: Vec<u32>,
}

impl StatCounts {
    fn add(&mut self, raw: &[u8], rec: RecordView<'_>) -> io::Result<()> {
        self.stats.add_counts(&stats_record(raw, rec, &mut self.cigar)?)
    }
}

fn stats_record<'a>(
    raw: &'a [u8],
    rec: RecordView<'a>,
    cigar: &'a mut Vec<u32>,
) -> io::Result<Record<'a>> {
    let quals = rec.quals().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "truncated STAR BAM sequence or qualities",
        )
    })?;
    let packed_end = rec.aux_offset() - rec.len();
    let packed = &raw[packed_end - rec.len().div_ceil(2)..packed_end];
    cigar.clear();
    cigar.extend(rec.cigar());
    // STAR emits short CIGARs and no barcode tags in the RNA-seq preset.
    Ok(Record {
        name: rec.read_name(),
        packed,
        quals,
        cigar,
        tid: rec.ref_id(),
        pos: i64::from(rec.pos()),
        mate_tid: rec.mate_ref_id(),
        mate_pos: i64::from(rec.mate_pos()),
        tlen: i64::from(rec.tlen()),
        flag: rec.flag(),
        mapq: rec.mapq(),
        nm: integer_tag(rec, b"NM"),
        barcode: [None; 4],
        barqual: [None; 4],
    })
}

struct SamtoolsStats {
    stats: Stats,
    flagstat: Flagstat,
    idxstats: Idxstats,
    cigar: Vec<u32>,
}

impl SamtoolsStats {
    fn new(header: &Header) -> Self {
        Self {
            stats: Stats::new(),
            flagstat: Flagstat::new(),
            idxstats: Idxstats::new(header),
            cigar: Vec::new(),
        }
    }

    /// Everything but the counts, which [`StatCounts`] gathers.
    fn add_ordered(&mut self, raw: &[u8], rec: RecordView<'_>) -> io::Result<()> {
        self.flagstat.add_record_view(&rec);
        self.idxstats.add_record_view(&rec)?;
        self.stats.add_ordered(&stats_record(raw, rec, &mut self.cigar)?)
    }

    fn without_duplicates(&self) -> Self {
        Self {
            stats: self.stats.without_duplicates(),
            flagstat: self.flagstat.without_duplicates(),
            idxstats: self.idxstats.clone(),
            cigar: Vec::new(),
        }
    }

    fn write(self, dir: &Path, bam: &str, reference: &str) -> io::Result<()> {
        fs::write(
            dir.join(format!("{bam}.stats")),
            self.stats.render(bam, reference)?,
        )?;
        fs::write(dir.join(format!("{bam}.flagstat")), self.flagstat.render())?;
        fs::write(dir.join(format!("{bam}.idxstats")), self.idxstats.render())
    }
}
