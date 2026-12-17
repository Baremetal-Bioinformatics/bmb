use std::cmp::Reverse;
use std::collections::{BinaryHeap, VecDeque};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::thread::{self, JoinHandle};

use bmb_count::{Annotation, CountOptions, FeatureCountsAccumulator};
use bmb_io::bam::{self, Header, RecordSet, RecordView};
use bmb_io::bamstream::{SliceBamReader, StreamWriter};
use bmb_markdup::{
    MarkdupCompat, Options, files_header_with_compat, mark_files_stream_only_with_compat,
    mark_sets_with_compat,
};
use bmb_qc::samtools_flagstat::Flagstat;
use bmb_qc::samtools_idxstats::Idxstats;
use bmb_qc::samtools_stats::{Record, Stats};
use bmb_rnaseq_qc::bigwig::{CoverageAccumulator, write_bigwig};
use bmb_rnaseq_qc::dupradar::{DupRadarAnnotation, DupRadarConfig};
use bmb_rnaseq_qc::ref_prep::{extract_quoted_attr, gtf_to_bed12_records, parse_bed12};
use bmb_rnaseq_qc::rseqc::{DEFAULT_SATURATION_SEED, RseqcBedModel, RseqcConfig};
use bmb_rnaseq_qc::{RnaseqBamQc, RnaseqBamQcConfig};
use rayon::prelude::*;

mod fanout;
mod indexed_bam;
use fanout::{Each, Encoded, Fanout};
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
    pub(super) fn load(
        filtered: &Path,
        bed_path: &Path,
        bed_records: Option<usize>,
    ) -> io::Result<Self> {
        let records = bed_records
            .map(|_| parse_bed12(BufReader::new(File::open(bed_path)?)))
            .transpose()?;
        let records = match records {
            // The BED parser treats names starting with "track" or "browser"
            // as directives. Preserve actual contigs with such names.
            Some(records) if Some(records.len()) == bed_records => records,
            _ => gtf_to_bed12_records(BufReader::new(File::open(filtered)?))?,
        };
        let bed = RseqcBedModel::from_bed12(&records);
        let dup = DupRadarAnnotation::from_gtf_file(filtered, "exon")?;
        let attribute = biotype_attribute(filtered)?;
        let features = Annotation::read(filtered, attribute, "exon")?;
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

        let mut stats = SamtoolsStats::new(&header);
        let encoded = thread::scope(|scope| {
            let stats = scope.spawn(|| {
                order.iter().try_for_each(|&(_, i)| {
                    let raw = genomic.record(i);
                    stats.add(raw, RecordView::new(raw)?)
                })
            });
            let encoded = pool.install(|| encode_in_order(&header, &genomic, &order));
            stats.join().expect("samtools stats thread panicked")?;
            encoded
        })?;
        drop(order);
        drop(genomic);
        stats.write(
            &self.root.join("samtools_stats"),
            &format!("{}.sorted.bam", self.sample),
            self.reference_name,
        )?;
        RecordSet::from_stream(encoded)
    }

    pub(super) fn sort_spill(&self, header: Header, shards: Shards) -> io::Result<PathBuf> {
        let header = sorted_header(header)?;
        let sorted = shards.dir.join(format!("{}.sorted.nspill", self.sample));
        let mut writer = StreamWriter::create(&sorted, self.threads)?;
        header.write(&mut writer)?;
        let mut stats = SamtoolsStats::new(&header);
        let mut fanout = Fanout::new(self.threads);
        fanout.add("sorted spill", Encoded(&mut writer));
        fanout.add("samtools stats", Each(|raw: &[u8], rec: RecordView<'_>| stats.add(raw, rec)));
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
        stats.write(
            &self.root.join("samtools_stats"),
            &format!("{}.sorted.bam", self.sample),
            self.reference_name,
        )?;
        Ok(sorted)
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

    pub(super) fn mark(&self, sorted: RecordSet) -> io::Result<RecordSet> {
        let options = self.mark_options(Vec::new());
        mark_sets_with_compat(vec![sorted], &options, MarkdupCompat::Picard350).map(|(set, _)| set)
    }

    pub(super) fn mark_and_write_spill(
        &self,
        sorted: PathBuf,
        reference: Option<&QcReference>,
        strand: u8,
    ) -> io::Result<()> {
        let options = self.mark_options(vec![sorted]);
        let compat = MarkdupCompat::Picard350;
        let header = files_header_with_compat(&options, compat)?;
        self.write_records(&header, reference, strand, |fanout| {
            fanout.run_stream(|emit| {
                mark_files_stream_only_with_compat(&options, compat, emit).map(|_| ())
            })?;
            fs::remove_file(&options.inputs[0])
        })
    }

    pub(super) fn write(
        &self,
        marked: RecordSet,
        reference: Option<&QcReference>,
        strand: u8,
    ) -> io::Result<()> {
        let header = marked.header.clone();
        self.write_records(&header, reference, strand, move |fanout| {
            fanout.run_set(&marked)
        })
    }

    fn write_records(
        &self,
        header: &Header,
        reference: Option<&QcReference>,
        strand: u8,
        feed: impl FnOnce(Fanout<'_>) -> io::Result<()>,
    ) -> io::Result<()> {
        let mut bam = IndexedBam::create(&self.root.join(&self.bam_name), self.threads)?;
        header.write(&mut bam)?;
        let mut stats = SamtoolsStats::new(header);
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
        fanout.add("samtools stats", Each(|raw: &[u8], rec: RecordView<'_>| stats.add(raw, rec)));
        if let Some(qc) = &mut qc {
            let (coverage, rseqc, dupradar) = qc.consumers();
            fanout.add("RSeQC", Each(|_: &[u8], rec: RecordView<'_>| rseqc.push_record(rec)));
            fanout.add("dupRadar", Each(|_: &[u8], rec: RecordView<'_>| {
                dupradar.push_record(rec);
                Ok(())
            }));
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
        bam.finish(&self.root.join(format!("{}.bai", self.bam_name)))?;
        stats.write(
            &self.root.join("samtools_stats"),
            &self.bam_name,
            self.reference_name,
        )?;
        if let Some(qc) = qc {
            let qc = qc.finish()?;
            let bigwig_dir = self.root.join("bigwig");
            fs::create_dir_all(&bigwig_dir)?;
            write_bigwig(
                &qc.coverage,
                File::create(bigwig_dir.join(format!("{}.bigWig", self.sample)))?,
            )?;
            if let Some(stranded) = stranded {
                for (accumulator, suffix) in stranded.into_iter().zip(["forward", "reverse"]) {
                    write_bigwig(
                        &accumulator.finish(),
                        File::create(bigwig_dir.join(format!("{}.{suffix}.bigWig", self.sample)))?,
                    )?;
                }
            }
            let rseqc_dir = self.root.join("rseqc");
            qc.rseqc.write_nfcore_tree(&rseqc_dir, self.sample)?;
            qc.dupradar.write_nfcore_tree(&self.root.join("dupradar"))?;
        }
        if let Some((counts, reference)) = counts.zip(reference) {
            self.write_featurecounts(counts, reference, strand)?;
        }
        Ok(())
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

/// Merged records handed to the sorted spill's consumers at a time.
const MERGE_BATCH_BYTES: usize = 4 << 20;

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

    fn add(&mut self, raw: &[u8], rec: RecordView<'_>) -> io::Result<()> {
        self.flagstat.add_record_view(&rec);
        self.idxstats.add_record_view(&rec)?;
        let quals = rec.quals().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "truncated STAR BAM sequence or qualities",
            )
        })?;
        let packed_end = rec.aux_offset() - rec.len();
        let packed = &raw[packed_end - rec.len().div_ceil(2)..packed_end];
        self.cigar.clear();
        self.cigar.extend(rec.cigar());
        // STAR emits short CIGARs and no barcode tags in the RNA-seq preset.
        self.stats.add(&Record {
            name: rec.read_name(),
            packed,
            quals,
            cigar: &self.cigar,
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

    fn write(self, dir: &Path, bam: &str, reference: &str) -> io::Result<()> {
        fs::write(
            dir.join(format!("{bam}.stats")),
            self.stats.render(bam, reference)?,
        )?;
        fs::write(dir.join(format!("{bam}.flagstat")), self.flagstat.render())?;
        fs::write(dir.join(format!("{bam}.idxstats")), self.idxstats.render())
    }
}
