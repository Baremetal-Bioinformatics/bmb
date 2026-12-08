//! GATK 4.6.2.0 `SplitNCigarReads` port for RNA-seq variant preprocessing.
//!
//! Splits reads containing `N` (intron skip) CIGAR operations into supplementary
//! alignment families, soft-clips mismatching intronic overhangs in two passes
//! (updating mate position and `MC` tags on Pass 2), maps `MAPQ 255 -> 60`,
//! strips `NM`/`MD`/`NH`, and repairs `SA:Z` tags.
//!
//! Source specification: `docs/spec/split-n-cigar.md`.

pub mod cigar;
pub mod overhang;
pub mod sa;

use std::cmp::Ordering;
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use nomics_io::bam::{self, BinRule, Header, Record, RecordSet, RecordView};
use nomics_io::bamstream::BamStream;
use nomics_io::bgzf::ParallelBgzfWriter;
use nomics_io::fasta::Fasta;
use nomics_io::htsjdk_index;
use nomics_mem::{HUGE_PAGE, HostBuf};
use rayon::prelude::*;

use crate::cigar::{
    OP_D, OP_EQ, OP_I, OP_M, OP_N, OP_X, artificial_read_for_cigar, cigar_len, cigar_op,
    count_ref_bases_and_clips, format_cigar_bytes, get_string_tag, parse_cigar_str,
    refactor_ndn_to_n, set_string_tag, soft_clip_to_region_including_clipped_bases,
    unclipped_start_1,
};
use crate::overhang::{MateKey, OverhangConfig, OverhangFixingManager, PredictedMate};
use crate::sa::{canonicalize_input_tags, sort_tags_htsjdk};

const FLAG_REVERSE: u16 = 0x10;
const FLAG_SECONDARY: u16 = 0x100;

/// Options mirroring GATK 4.6.2.0 `SplitNCigarReads` defaults.
#[derive(Clone, Debug)]
pub struct Options {
    pub refactor_ndn: bool,
    pub skip_mq_transform: bool,
    pub max_reads_in_memory: usize,
    pub max_mismatches_in_overhang: i32,
    pub max_bases_in_overhang: i32,
    pub do_not_fix_overhangs: bool,
    pub process_secondary_alignments: bool,
    pub create_index: bool,
    pub threads: usize,
    pub pg_command_line: String,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            refactor_ndn: false,
            skip_mq_transform: false,
            max_reads_in_memory: 150_000,
            max_mismatches_in_overhang: 1,
            max_bases_in_overhang: 40,
            do_not_fix_overhangs: false,
            process_secondary_alignments: false,
            create_index: true,
            threads: std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1),
            pg_command_line: String::from("SplitNCigarReads"),
        }
    }
}

/// Summary statistics returned by a `SplitNCigarReads` run.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Summary {
    pub input_records: usize,
    pub output_records: usize,
    pub mate_changed_reads: usize,
}

#[derive(Default)]
struct RawBamBuffer {
    data: Option<HostBuf>,
    len: usize,
}

impl RawBamBuffer {
    fn as_slice(&self) -> &[u8] {
        self.data
            .as_ref()
            .map_or(&[], |data| &data.as_slice()[..self.len])
    }
}

impl Write for RawBamBuffer {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let end = self.len + bytes.len();
        let capacity = self.data.as_ref().map_or(0, HostBuf::len);
        if end > capacity {
            // HostBuf has a fixed mapping. Geometric growth keeps the copies
            // bounded by the final capacity and retains huge-page alignment.
            let mut data = HostBuf::new(end.max(capacity * 2).next_multiple_of(HUGE_PAGE))?;
            data.set_label("splitncigar-raw-bam");
            data.as_mut_slice()[..self.len].copy_from_slice(self.as_slice());
            self.data = Some(data);
        }
        if let Some(data) = &mut self.data {
            data.as_mut_slice()[self.len..end].copy_from_slice(bytes);
        }
        self.len = end;
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// Flat per-contig storage of raw BAM records (avoids one heap allocation per record).
struct ContigArena {
    data: RawBamBuffer,
    offsets: Vec<usize>,
}

impl ContigArena {
    fn new() -> Self {
        Self {
            data: RawBamBuffer::default(),
            offsets: vec![0],
        }
    }

    #[inline]
    fn push(&mut self, raw: &[u8]) -> io::Result<()> {
        self.data.write_all(raw)?;
        self.offsets.push(self.data.len);
        Ok(())
    }

    #[inline]
    fn len(&self) -> usize {
        self.offsets.len() - 1
    }

    #[inline]
    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    fn record(&self, i: usize) -> &[u8] {
        &self.data.as_slice()[self.offsets[i]..self.offsets[i + 1]]
    }
}

/// Run `SplitNCigarReads` from an input BAM file to an output BAM file (and optional `.bai`).
pub fn run_bam(
    input: &Path,
    reference: &Path,
    output: &Path,
    opts: &Options,
) -> io::Result<Summary> {
    let threads = opts.threads.max(1);
    let mut fasta = Fasta::load(reference, threads)?;
    fasta.normalize_gatk_reference()?;

    // Stream input BAM once and bucket raw records by ref_id (contiguous in coordinate-sorted BAMs).
    let mut stream = BamStream::open(input, threads, 2, 16)?;
    let header = stream.header.clone();
    let n_refs = header.refs.len();
    let mut buckets: Vec<ContigArena> = (0..=n_refs).map(|_| ContigArena::new()).collect();
    let mut input_records = 0usize;

    while let Some(batch) = stream.next_batch()? {
        for i in 0..batch.len() {
            let raw = batch.record(i);
            let view = RecordView::new(raw)?;
            let rid = view.ref_id();
            let slot = if rid >= 0 && (rid as usize) < n_refs {
                rid as usize
            } else {
                n_refs
            };
            buckets[slot].push(raw)?;
            input_records += 1;
        }
    }

    let out_header = build_output_header(&header, &opts.pg_command_line);
    let (encoded_contigs, output_records, mate_changed_reads) =
        process_buckets(&header, buckets, &fasta, opts, threads)?;
    drop(fasta);

    // Write output BAM with parallel BGZF compression and optional htsjdk `.bai`.
    let out_file = BufWriter::with_capacity(1 << 22, File::create(output)?);
    let mut writer = ParallelBgzfWriter::for_bam(out_file, threads);
    out_header.write(&mut writer)?;
    for chunk in &encoded_contigs {
        writer.write_all(chunk.as_slice())?;
    }
    writer.finish()?.flush()?;

    if opts.create_index {
        let bai_path = htsjdk_bai_path(output);
        htsjdk_index::write_bai_htsjdk_threads(output, &bai_path, threads)?;
    }

    Ok(Summary {
        input_records,
        output_records,
        mate_changed_reads,
    })
}

/// Run `SplitNCigarReads` purely in memory on a `RecordSet` (for fused `nomics rnavar`).
pub fn split_record_set(
    input: &RecordSet,
    fasta: &mut Fasta,
    opts: &Options,
) -> io::Result<(RecordSet, Summary)> {
    split_record_set_filtered(input, fasta, opts, |_| true)
}

/// Restrict both SplitNCigarReads passes to the same input traversal.
pub fn split_record_set_filtered(
    input: &RecordSet,
    fasta: &mut Fasta,
    opts: &Options,
    include: impl Fn(RecordView<'_>) -> bool,
) -> io::Result<(RecordSet, Summary)> {
    let threads = opts.threads.max(1);
    fasta.normalize_gatk_reference()?;
    let header = &input.header;
    let n_refs = header.refs.len();
    let mut buckets: Vec<ContigArena> = (0..=n_refs).map(|_| ContigArena::new()).collect();
    let mut input_records = 0;
    for i in 0..input.len() {
        let raw = input.record(i);
        let view = RecordView::new(raw)?;
        if !include(view) {
            continue;
        }
        let rid = view.ref_id();
        let slot = if rid >= 0 && (rid as usize) < n_refs {
            rid as usize
        } else {
            n_refs
        };
        buckets[slot].push(raw)?;
        input_records += 1;
    }
    let out_header = build_output_header(header, &opts.pg_command_line);
    let (encoded_contigs, output_records, mate_changed_reads) =
        process_buckets(header, buckets, fasta, opts, threads)?;
    let total_bytes: usize = encoded_contigs.iter().map(|buf| buf.len).sum();
    // RecordSet owns a Vec stream. The aligned contig buffers are copied once
    // into its final allocation after their total size is known.
    let mut stream = Vec::with_capacity(total_bytes + out_header.text.len() + 4096);
    out_header.write(&mut stream)?;
    for chunk in encoded_contigs {
        stream.extend_from_slice(chunk.as_slice());
    }
    let out_set = RecordSet::from_stream(stream)?;
    Ok((
        out_set,
        Summary {
            input_records,
            output_records,
            mate_changed_reads,
        },
    ))
}

fn htsjdk_bai_path(bam: &Path) -> std::path::PathBuf {
    if bam.extension().is_some_and(|e| e == "bam") {
        bam.with_extension("bai")
    } else {
        let mut s = bam.as_os_str().to_owned();
        s.push(".bai");
        std::path::PathBuf::from(s)
    }
}

fn build_output_header(header: &Header, pg_cl: &str) -> Header {
    let text = String::from_utf8_lossy(&header.text);
    let mut text = text.trim_end_matches('\0').to_owned();
    if !text.ends_with('\n') && !text.is_empty() {
        text.push('\n');
    }
    text.push_str(&format!(
        "@PG\tID:GATK SplitNCigarReads\tVN:4.6.2.0\tCL:{pg_cl}\tPN:GATK SplitNCigarReads\n"
    ));
    Header {
        text: bam::htsjdk_ordered_header(&text).into_bytes(),
        refs: header.refs.clone(),
    }
}

fn process_buckets(
    header: &Header,
    buckets: Vec<ContigArena>,
    fasta: &Fasta,
    opts: &Options,
    threads: usize,
) -> io::Result<(Vec<RawBamBuffer>, usize, usize)> {
    let n_refs = header.refs.len();
    let cfg = OverhangConfig {
        max_records_in_memory: opts.max_reads_in_memory,
        max_mismatches_in_overhang: opts.max_mismatches_in_overhang,
        max_bases_in_overhang: opts.max_bases_in_overhang,
        do_not_fix_overhangs: opts.do_not_fix_overhangs,
        process_secondary_reads: opts.process_secondary_alignments,
    };

    // Map BAM ref_id -> FASTA contig index once.
    let fasta_idx: Vec<Option<usize>> = header
        .refs
        .iter()
        .map(|r| {
            std::str::from_utf8(&r.name)
                .ok()
                .and_then(|name| fasta.index_of(name))
        })
        .collect();

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(io::Error::other)?;

    // Pass 1: independent across contigs (OverhangFixingManager resets splices & queue per contig).
    let pass1_maps: Vec<HashMap<MateKey, PredictedMate>> = pool.install(|| {
        (0..=n_refs)
            .into_par_iter()
            .map(|slot| -> io::Result<HashMap<MateKey, PredictedMate>> {
                let arena = &buckets[slot];
                if arena.is_empty() {
                    return Ok(HashMap::new());
                }
                let ref_contig = if slot < n_refs {
                    fasta_idx[slot].map(|fi| (slot as i32, fasta.contig(fi)))
                } else {
                    None
                };
                let mut mgr = OverhangFixingManager::new_pass1(header, ref_contig, &cfg);
                for i in 0..arena.len() {
                    let mut rec = Record::decode(arena.record(i))?;
                    canonicalize_input_tags(&mut rec);
                    apply_transformers(&mut rec, opts);
                    split_n_cigar_read(rec, &mut mgr, true, opts.process_secondary_alignments)?;
                }
                mgr.flush();
                Ok(mgr.mate_changed_writes)
            })
            .collect::<io::Result<Vec<_>>>()
    })?;

    let mut mate_changed: HashMap<MateKey, PredictedMate> = HashMap::new();
    for m in pass1_maps {
        mate_changed.extend(m);
    }
    let mate_changed_count = mate_changed.len();

    // Pass 2: independent across contigs; sort each contig in htsjdk SAMRecordCoordinateComparator order
    // and encode raw BAM records ready for sequential BGZF emission.
    let pass2_out: Vec<(RawBamBuffer, usize)> = pool.install(|| {
        buckets
            .into_par_iter()
            .enumerate()
            .map(|(slot, arena)| -> io::Result<(RawBamBuffer, usize)> {
                if arena.is_empty() {
                    return Ok((RawBamBuffer::default(), 0));
                }
                let ref_contig = if slot < n_refs {
                    fasta_idx[slot].map(|fi| (slot as i32, fasta.contig(fi)))
                } else {
                    None
                };
                let mut mgr = OverhangFixingManager::new_pass2(
                    header,
                    ref_contig,
                    &cfg,
                    &mate_changed,
                    arena.len() + arena.len() / 8,
                );
                for i in 0..arena.len() {
                    let mut rec = Record::decode(arena.record(i))?;
                    canonicalize_input_tags(&mut rec);
                    apply_transformers(&mut rec, opts);
                    split_n_cigar_read(rec, &mut mgr, true, opts.process_secondary_alignments)?;
                }
                drop(arena);
                mgr.flush();

                let mut emitted = mgr.emitted;
                // Sort in exact htsjdk SAMRecordCoordinateComparator order (matches createSAMWriter(OUTPUT, false)).
                emitted.sort_by(sam_record_coordinate_cmp);
                let count = emitted.len();

                let mut encoded_stream = RawBamBuffer::default();
                let mut scratch = Vec::with_capacity(512);
                for mut rec in emitted {
                    sort_tags_htsjdk(&mut rec);
                    scratch.clear();
                    rec.encode(BinRule::Htsjdk, &mut scratch)?;
                    bam::write_raw_record(&mut encoded_stream, &scratch)?;
                }
                Ok((encoded_stream, count))
            })
            .collect::<io::Result<Vec<_>>>()
    })?;

    let mut chunks = Vec::with_capacity(pass2_out.len());
    let mut total_out = 0usize;
    for (chunk, count) in pass2_out {
        total_out += count;
        chunks.push(chunk);
    }
    Ok((chunks, total_out, mate_changed_count))
}

#[inline]
fn apply_transformers(rec: &mut Record, opts: &Options) {
    if opts.refactor_ndn && !rec.cigar.is_empty() {
        rec.cigar = refactor_ndn_to_n(&rec.cigar);
    }
    if !opts.skip_mq_transform && rec.mapq == 255 {
        rec.mapq = 60;
    }
}

/// Exact port of `SplitNCigarReads.splitNCigarRead`.
fn split_n_cigar_read(
    mut read: Record,
    manager: &mut OverhangFixingManager<'_>,
    emit_reads: bool,
    secondary_alignments: bool,
) -> io::Result<Record> {
    // Repair MC tag using a dummy read (emitReads == false), then apply Pass-2 mate prediction.
    if emit_reads
        && let Some(mc_bytes) = get_string_tag(&read, b"MC")
    {
        let mc_cigar = parse_cigar_str(mc_bytes)?;
        let dummy = artificial_read_for_cigar(mc_cigar);
        let split_mate = split_n_cigar_read(dummy, manager, false, secondary_alignments)?;
        set_string_tag(&mut read, *b"MC", format_cigar_bytes(&split_mate.cigar));
    }
    manager.set_predicted_mate_information(&mut read);

    if !secondary_alignments && (read.flag & FLAG_SECONDARY) != 0 {
        if emit_reads {
            manager.add_read_group(vec![read]);
            return Ok(empty_placeholder());
        }
        return Ok(read);
    }

    let num_elems = read.cigar.len();
    let mut split_reads: Vec<Record> = Vec::with_capacity(2);
    let mut section_has_match = false;
    let mut first_cigar_idx = 0usize;

    for i in 0..num_elems {
        let op = cigar_op(read.cigar[i]);
        if matches!(op, OP_M | OP_EQ | OP_X | OP_I | OP_D) {
            section_has_match = true;
        }
        if op == OP_N {
            if section_has_match {
                let seg = if emit_reads {
                    split_read_based_on_cigar(&read, first_cigar_idx, i, Some(manager))?
                } else {
                    split_read_based_on_cigar(&read, first_cigar_idx, i, None)?
                };
                split_reads.push(seg);
            }
            first_cigar_idx = i + 1;
            section_has_match = false;
        }
    }

    if split_reads.is_empty() {
        if emit_reads {
            manager.add_read_group(vec![read]);
            return Ok(empty_placeholder());
        }
        return Ok(read);
    }

    if first_cigar_idx < num_elems && section_has_match {
        split_reads.push(split_read_based_on_cigar(
            &read,
            first_cigar_idx,
            num_elems,
            None,
        )?);
    }

    if emit_reads {
        manager.add_read_group(split_reads);
        Ok(empty_placeholder())
    } else {
        Ok(split_reads.into_iter().next().unwrap())
    }
}

fn empty_placeholder() -> Record {
    Record {
        ref_id: -1,
        pos: -1,
        mapq: 0,
        flag: 0,
        cigar: Vec::new(),
        next_ref_id: -1,
        next_pos: -1,
        tlen: 0,
        read_name: Vec::new(),
        seq: Vec::new(),
        qual: Vec::new(),
        tags: Vec::new(),
    }
}

/// Exact port of `SplitNCigarReads.splitReadBasedOnCigar`.
fn split_read_based_on_cigar(
    read: &Record,
    cigar_start_index: usize,
    cigar_end_index: usize,
    for_split_positions: Option<&mut OverhangFixingManager<'_>>,
) -> io::Result<Record> {
    let mut cigar_first = cigar_start_index;
    let mut cigar_second = cigar_end_index;

    while cigar_first < cigar_second && cigar_op(read.cigar[cigar_first]) == OP_D {
        cigar_first += 1;
    }
    while cigar_second > cigar_first && cigar_op(read.cigar[cigar_second - 1]) == OP_D {
        cigar_second -= 1;
    }
    if cigar_first >= cigar_second {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "Cannot split read {} with empty section between Ns: {}",
                String::from_utf8_lossy(&read.read_name),
                String::from_utf8_lossy(&format_cigar_bytes(&read.cigar))
            ),
        ));
    }

    let start_ref_index =
        unclipped_start_1(read) + count_ref_bases_and_clips(&read.cigar, 0, cigar_first);
    let stop_ref_index =
        start_ref_index + count_ref_bases_and_clips(&read.cigar, cigar_first, cigar_second) - 1;

    if let Some(mgr) = for_split_positions {
        // Notice GATK SplitNCigarReads.java:307 uses `cigarEndIndex` (not `cigarSecondIndex`).
        let split_start =
            start_ref_index + count_ref_bases_and_clips(&read.cigar, cigar_first, cigar_end_index);
        let split_end = split_start + cigar_len(read.cigar[cigar_end_index]) - 1;
        mgr.add_splice_position(read.ref_id, split_start, split_end);
    }

    Ok(soft_clip_to_region_including_clipped_bases(
        read,
        start_ref_index,
        stop_ref_index,
    ))
}

/// Exact port of htsjdk `SAMRecordCoordinateComparator` (used by `createSAMWriter(OUTPUT, false)`).
fn sam_record_coordinate_cmp(a: &Record, b: &Record) -> Ordering {
    let ref_ord = match (a.ref_id, b.ref_id) {
        (-1, -1) => Ordering::Equal,
        (-1, _) => Ordering::Greater,
        (_, -1) => Ordering::Less,
        (x, y) => x.cmp(&y),
    };
    ref_ord
        .then_with(|| (a.pos + 1).cmp(&(b.pos + 1)))
        .then_with(|| (a.flag & FLAG_REVERSE != 0).cmp(&(b.flag & FLAG_REVERSE != 0)))
        .then_with(|| a.read_name.cmp(&b.read_name))
        .then_with(|| a.flag.cmp(&b.flag))
        .then_with(|| a.mapq.cmp(&b.mapq))
        .then_with(|| a.next_ref_id.cmp(&b.next_ref_id))
        .then_with(|| (a.next_pos + 1).cmp(&(b.next_pos + 1)))
        .then_with(|| a.tlen.cmp(&b.tlen))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cigar::start_1;
    use nomics_io::bam::{Reference, Value};

    #[test]
    fn split_header_places_appended_read_group_before_programs_and_comments() {
        let header = Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:500\n\
                @PG\tID:align\n@CO\tinput comment\n@PG\tID:sort\n@RG\tID:rg\tSM:sample\n"
                .to_vec(),
            refs: vec![Reference { name: b"chr1".to_vec(), len: 500 }],
        };
        let output = build_output_header(&header, "nomics split-n-cigar");
        assert_eq!(output.refs, header.refs);
        assert_eq!(
            output.text,
            b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:500\n\
              @RG\tID:rg\tSM:sample\n@PG\tID:align\n@PG\tID:sort\n\
              @PG\tID:GATK SplitNCigarReads\tVN:4.6.2.0\tCL:nomics split-n-cigar\tPN:GATK SplitNCigarReads\n\
              @CO\tinput comment\n"
        );
    }

    #[test]
    fn end_to_end_split_overhang_and_mate_repair_in_memory() {
        let header = Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:500\n".to_vec(),
            refs: vec![Reference {
                name: b"chr1".to_vec(),
                len: 500,
            }],
        };

        // Write a tiny FASTA + .fai in temp dir.
        let dir = std::env::temp_dir().join(format!("nomics-splitn-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa_path = dir.join("ref.fa");
        let seq_str = format!("{}{}{}", "A".repeat(100), "a".repeat(100), "A".repeat(300));
        std::fs::write(&fa_path, format!(">chr1\n{seq_str}\n")).unwrap();
        std::fs::write(dir.join("ref.fa.fai"), "chr1\t500\t6\t500\t501\n").unwrap();
        let mut fasta = Fasta::load(&fa_path, 1).unwrap();
        let _ = std::fs::remove_dir_all(&dir);

        // Read 1: spliced read spanning intron 101..=200 (10M100N10M at pos 91, MAPQ 255).
        let r_spliced = Record {
            ref_id: 0,
            pos: 90, // 1-based 91
            mapq: 255,
            flag: 0x1 | 0x40,
            cigar: parse_cigar_str(b"10M100N10M").unwrap(),
            next_ref_id: 0,
            next_pos: 209,
            tlen: 130,
            read_name: b"pair_spliced".to_vec(),
            seq: vec![b'A'; 20],
            qual: vec![30; 20],
            tags: vec![
                (*b"NH", Value::Int(nomics_io::bam::IntType::U8, 1)),
                (*b"NM", Value::Int(nomics_io::bam::IntType::U8, 0)),
                (*b"RG", Value::String(b"S1".to_vec())),
            ],
        };

        // Pair 2: mate1 (left overhang into intron 101..=200 at 197..=216, 4bp mismatching overhang -> clips to 4S16M at 201),
        // and mate2 at pos 80 pointing at mate1 (mate_pos = 197, MC = 20M -> repaired to mate_pos = 201, MC = 4S16M!).
        let mut seq_oh = vec![b'A'; 20];
        seq_oh[0] = b'C';
        seq_oh[1] = b'C';
        let r_mate2 = Record {
            ref_id: 0,
            pos: 79, // 1-based 80
            mapq: 255,
            flag: 0x1 | 0x80,
            cigar: parse_cigar_str(b"20M").unwrap(),
            next_ref_id: 0,
            next_pos: 196, // 1-based 197
            tlen: 137,
            read_name: b"pair_oh".to_vec(),
            seq: vec![b'A'; 20],
            qual: vec![30; 20],
            tags: vec![(*b"MC", Value::String(b"20M".to_vec()))],
        };
        let r_mate1 = Record {
            ref_id: 0,
            pos: 196, // 1-based 197
            mapq: 255,
            flag: 0x1 | 0x40 | 0x10,
            cigar: parse_cigar_str(b"20M").unwrap(),
            next_ref_id: 0,
            next_pos: 79,
            tlen: -137,
            read_name: b"pair_oh".to_vec(),
            seq: seq_oh,
            qual: vec![30; 20],
            tags: vec![(*b"MC", Value::String(b"20M".to_vec()))],
        };
        let r_exact = Record {
            read_name: b"exact".to_vec(),
            flag: 0,
            seq: vec![b'A'; 20],
            ..r_mate1.clone()
        };

        let mut buf = Vec::new();
        header.write(&mut buf).unwrap();
        let mut raw = Vec::new();
        for r in [&r_mate2, &r_spliced, &r_mate1, &r_exact] {
            raw.clear();
            r.encode(BinRule::Htsjdk, &mut raw).unwrap();
            bam::write_raw_record(&mut buf, &raw).unwrap();
        }
        let in_set = RecordSet::from_stream(buf).unwrap();

        let (out_set, summary) = split_record_set(&in_set, &mut fasta, &Options::default()).unwrap();
        assert_eq!(summary.input_records, 4);
        assert_eq!(summary.output_records, 5);
        assert_eq!(summary.mate_changed_reads, 1);

        let recs: Vec<Record> = (0..out_set.len())
            .map(|i| Record::decode(out_set.record(i)).unwrap())
            .collect();
        // Sorted by coordinate:
        // 0: pair_oh mate2 at 80 (mate_pos updated to 201, MC updated to 4S16M)
        assert_eq!(recs[0].read_name, b"pair_oh");
        assert_eq!(start_1(&recs[0]), 80);
        assert_eq!(recs[0].mapq, 60);
        assert_eq!(recs[0].next_pos + 1, 201);
        assert_eq!(get_string_tag(&recs[0], b"MC").unwrap(), b"4S16M");

        // 1: pair_spliced primary segment at 91 (10M10S, SA pointing to 201)
        assert_eq!(recs[1].read_name, b"pair_spliced");
        assert_eq!(start_1(&recs[1]), 91);
        assert_eq!(format_cigar_bytes(&recs[1].cigar), b"10M10S");
        assert_eq!(recs[1].flag & 0x800, 0);
        assert_eq!(
            get_string_tag(&recs[1], b"SA").unwrap(),
            b"chr1,201,+,10S10M,60,*;"
        );

        // The matching 20M read overhangs the same splice on soft-masked reference.
        assert_eq!(recs[2].read_name, b"exact");
        assert_eq!(start_1(&recs[2]), 197);
        assert_eq!(format_cigar_bytes(&recs[2].cigar), b"20M");

        // At 201, the forward supplementary precedes the clipped reverse mate.
        assert_eq!(recs[3].read_name, b"pair_spliced");
        assert_eq!(start_1(&recs[3]), 201);
        assert_eq!(format_cigar_bytes(&recs[3].cigar), b"10S10M");
        assert_ne!(recs[3].flag & 0x800, 0);
        assert_eq!(recs[4].read_name, b"pair_oh");
        assert_eq!(start_1(&recs[4]), 201);
        assert_eq!(format_cigar_bytes(&recs[4].cigar), b"4S16M");
    }

    #[test]
    fn raw_bam_arena_preserves_records_when_aligned_buffer_grows() {
        let mut arena = ContigArena::new();
        let first = vec![41; HUGE_PAGE - 1];
        arena.push(&first).unwrap();
        arena.push(b"next").unwrap();
        assert_eq!(arena.data.as_slice().as_ptr() as usize % HUGE_PAGE, 0);
        assert_eq!(arena.record(0), first);
        assert_eq!(arena.record(1), b"next");
    }

    #[test]
    fn options_flags_and_edge_cases_match_gatk_rules() {
        let header = Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:500\n".to_vec(),
            refs: vec![Reference {
                name: b"chr1".to_vec(),
                len: 500,
            }],
        };
        let dir = std::env::temp_dir().join(format!("nomics-splitn-opts-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa_path = dir.join("ref.fa");
        std::fs::write(&fa_path, format!(">chr1\n{}\n", "A".repeat(500))).unwrap();
        std::fs::write(dir.join("ref.fa.fai"), "chr1\t500\t6\t500\t501\n").unwrap();
        let mut fasta = Fasta::load(&fa_path, 1).unwrap();
        fasta.normalize_gatk_reference().unwrap();

        // 1. Secondary spliced read (flag 0x100) + deletion adjacent to N + NDN motif + existing SA tag.
        let r_sec = Record {
            ref_id: 0,
            pos: 50,
            mapq: 255,
            flag: FLAG_SECONDARY,
            cigar: parse_cigar_str(b"10M20N10M").unwrap(),
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"sec".to_vec(),
            seq: vec![b'A'; 20],
            qual: vec![30; 20],
            tags: vec![(*b"NM", Value::Int(nomics_io::bam::IntType::U8, 2))],
        };
        let r_ndn = Record {
            ref_id: 0,
            pos: 100,
            mapq: 255,
            flag: 0,
            cigar: parse_cigar_str(b"8M2D5N2D3N12M").unwrap(),
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"ndn".to_vec(),
            seq: vec![b'A'; 20],
            qual: vec![30; 20],
            tags: vec![(*b"SA", Value::String(b"chr1,10,+,20M,60,0;".to_vec()))],
        };

        let mut buf = Vec::new();
        header.write(&mut buf).unwrap();
        let mut raw = Vec::new();
        for r in [&r_sec, &r_ndn] {
            raw.clear();
            r.encode(BinRule::Htsjdk, &mut raw).unwrap();
            bam::write_raw_record(&mut buf, &raw).unwrap();
        }
        let in_set = RecordSet::from_stream(buf).unwrap();

        // Default secondary=false, refactor_ndn=true, skip_mq_transform=true:
        let opts = Options {
            refactor_ndn: true,
            skip_mq_transform: true,
            process_secondary_alignments: false,
            ..Options::default()
        };
        let (out_set, summary) = split_record_set(&in_set, &mut fasta, &opts).unwrap();
        // sec stays unsplit (1), ndn splits into 2 (after 5N2D3N -> 10N and trimming 2D before N).
        assert_eq!(summary.output_records, 3);
        let recs: Vec<Record> = (0..out_set.len())
            .map(|i| Record::decode(out_set.record(i)).unwrap())
            .collect();
        // Secondary alignment keeps its N cigar, keeps MAPQ 255, strips NM.
        assert_eq!(recs[0].read_name, b"sec");
        assert_eq!(format_cigar_bytes(&recs[0].cigar), b"10M20N10M");
        assert_eq!(recs[0].mapq, 255);
        assert!(recs[0].tags.iter().all(|(t, _)| t != b"NM"));
        // Primary segment of ndn trimmed trailing 2D -> 8M12S at 101; second segment at 101+8+2+10 = 121 (8S12M);
        // existing SA entry preserved!
        assert_eq!(recs[1].read_name, b"ndn");
        assert_eq!(format_cigar_bytes(&recs[1].cigar), b"8M12S");
        assert_eq!(start_1(&recs[1]), 101);
        assert_eq!(
            get_string_tag(&recs[1], b"SA").unwrap(),
            b"chr1,10,+,20M,60,0;chr1,121,+,8S12M,255,*;"
        );
        assert_eq!(recs[2].read_name, b"ndn");
        assert_eq!(format_cigar_bytes(&recs[2].cigar), b"8S12M");
        assert_eq!(start_1(&recs[2]), 121);
        // Primary inserted at index 0 ahead of existing SA entry!
        assert_eq!(
            get_string_tag(&recs[2], b"SA").unwrap(),
            b"chr1,101,+,8M12S,255,*;chr1,10,+,20M,60,0;"
        );

        // Also test run_bam roundtrip + companion .bai creation.
        let in_bam = dir.join("in.bam");
        let out_bam = dir.join("out.bam");
        in_set.write(&in_bam, 1).unwrap();
        let bam_summary = run_bam(&in_bam, &fa_path, &out_bam, &opts).unwrap();
        assert_eq!(bam_summary.output_records, 3);
        assert!(dir.join("out.bai").exists());

        let _ = std::fs::remove_dir_all(&dir);
    }
}
