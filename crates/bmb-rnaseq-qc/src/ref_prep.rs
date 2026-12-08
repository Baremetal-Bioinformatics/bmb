//! Deterministic reference preparation transforms matching `nf-core/rnaseq 3.27.0`:
//!
//! 1. [`filter_gtf`] (`CUSTOM_GTFFILTER`): filters raw GTF to FASTA contigs and lines with
//!    non-empty `transcript_id "..."`.
//! 2. [`make_transcripts_fasta`] (`MAKE_TRANSCRIPTS_FASTA` / RSEM 1.3.3): extracts spliced
//!    transcript sequences sorted by `(gene_id, transcript_id)` in ASCII order, unwrapped.
//! 3. [`gtf_to_bed12`] (`EAUTILS_GTF2BED`): converts filtered GTF to BED12 preserving exact
//!    upstream quirks (first-seen exon sort key, last-wins start/stop codon, non-coding
//!    `thickStart = txStart`, `thickEnd = txEnd`).

use std::collections::{HashMap, HashSet};
use std::io::{self, BufRead, BufWriter, Read, Write};

use memchr::{
    memchr, memchr_iter,
    memmem::{self, Finder},
};
use rayon::prelude::*;

const READ_BATCH: usize = 8 << 20;
const WORK_CHUNK: usize = 256 << 10;
const TRANSCRIPT_CHUNK: usize = 128;
const TRANSCRIPT_BATCH: usize = 8192;

/// Read bounded batches so the public functions can accept arbitrary buffered
/// streams, including readers that cannot be shared across threads.
fn for_each_batch(
    mut reader: impl BufRead,
    mut consume: impl FnMut(&[&[u8]]) -> io::Result<()>,
) -> io::Result<()> {
    let mut buf = Vec::new();
    let chunk_size = if rayon::current_num_threads() == 1 {
        READ_BATCH
    } else {
        WORK_CHUNK
    };
    loop {
        buf.clear();
        reader
            .by_ref()
            .take(READ_BATCH as u64)
            .read_to_end(&mut buf)?;
        if buf.is_empty() {
            return Ok(());
        }
        if !buf.ends_with(b"\n") {
            reader.read_until(b'\n', &mut buf)?;
        }
        let mut chunks = Vec::new();
        let mut remaining = buf.as_slice();
        while remaining.len() > chunk_size {
            let Some(newline) = memchr(b'\n', &remaining[chunk_size - 1..]) else {
                break;
            };
            let (chunk, tail) = remaining.split_at(chunk_size + newline);
            chunks.push(chunk);
            remaining = tail;
        }
        if !remaining.is_empty() {
            chunks.push(remaining);
        }
        consume(&chunks)?;
    }
}

fn lines(bytes: &[u8]) -> impl Iterator<Item = &[u8]> {
    memchr_iter(b'\n', bytes)
        .map(|at| at + 1)
        .chain((!bytes.is_empty() && !bytes.ends_with(b"\n")).then_some(bytes.len()))
        .scan(0, |start, end| {
            let line = &bytes[*start..end];
            *start = end;
            Some(line)
        })
}

fn gtf_text(bytes: &[u8]) -> io::Result<&str> {
    std::str::from_utf8(bytes).map_err(|_| invalid("stream did not contain valid UTF-8"))
}

fn fasta_headers(bytes: &[u8]) -> impl Iterator<Item = (usize, &[u8])> {
    memchr_iter(b'>', bytes)
        .filter(|&at| at == 0 || bytes[at - 1] == b'\n')
        .map(|at| {
            let tail = &bytes[at..];
            let len = memchr(b'\n', tail).map_or(tail.len(), |end| end + 1);
            (at, &tail[..len])
        })
}

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// Extract the value of a quoted GTF attribute matching `<key> "([^"]+)"`.
/// Returns `None` if missing or empty.
pub fn extract_quoted_attr<'a>(attrs: &'a str, key: &str) -> Option<&'a str> {
    let bytes = attrs.as_bytes();
    let mut start = 0;
    while let Some(relative) = memmem::find(&bytes[start..], key.as_bytes()) {
        let at = start + relative;
        let suffix = &bytes[at + key.len()..];
        if (at == 0 || bytes[at - 1].is_ascii_whitespace() || bytes[at - 1] == b';')
            && let Some(value) = suffix.strip_prefix(b" \"")
            && !value.is_empty()
        {
            let end = memchr(b'"', value)?;
            let start = at + key.len() + 2;
            return (end != 0).then(|| &attrs[start..start + end]);
        }
        if at == bytes.len() {
            break;
        }
        start = at + 1;
    }
    None
}

/// First nonempty `transcript_id "…"` regex match.
fn transcript_id<'a>(finder: &Finder<'_>, mut line: &'a [u8]) -> Option<&'a [u8]> {
    while let Some(at) = finder.find(line) {
        line = &line[at + finder.needle().len()..];
        let end = memchr(b'"', line)?;
        if end != 0 {
            return Some(&line[..end]);
        }
        line = &line[1..];
    }
    None
}

fn fasta_contig(header: &[u8]) -> Option<&[u8]> {
    header[1..]
        .split(u8::is_ascii_whitespace)
        .find(|field| !field.is_empty())
}

/// Collect contig names from a FASTA stream (`line[1:].split(None, 1)[0]` on `>` lines).
pub fn read_fasta_contig_set<R: BufRead>(reader: R) -> io::Result<HashSet<Vec<u8>>> {
    let mut contigs = HashSet::new();
    for_each_batch(reader, |chunks| {
        let names: Vec<_> = chunks
            .par_iter()
            .flat_map_iter(|chunk| fasta_headers(chunk).filter_map(|(_, h)| fasta_contig(h)))
            .collect();
        contigs.extend(names.into_iter().map(<[u8]>::to_vec));
        Ok(())
    })?;
    Ok(contigs)
}

/// `CUSTOM_GTFFILTER`: filter a raw GTF against a FASTA contig set, checking that the
/// median tab count in the first 102,400 bytes is 8, keeping exact original bytes of lines
/// whose contig is in `fasta` and which match `transcript_id "([^"]+)"`.
pub fn filter_gtf<R1: BufRead, R2: BufRead, W: Write>(
    gtf_reader: R1,
    fasta_reader: R2,
    out: W,
) -> io::Result<usize> {
    let contigs = read_fasta_contig_set(fasta_reader)?;
    let mut writer = BufWriter::new(out);
    let finder = Finder::new(b"transcript_id \"");
    let mut kept = 0;
    for_each_batch(validate_gtf(gtf_reader)?, |chunks| {
        let filtered: Vec<_> = chunks
            .par_iter()
            .map(|chunk| filter_chunk(chunk, &contigs, &finder))
            .collect();
        for (bytes, count) in filtered {
            writer.write_all(&bytes)?;
            kept += count;
        }
        Ok(())
    })?;
    finish_filtered_gtf(writer, kept)
}

fn validate_gtf(mut reader: impl BufRead) -> io::Result<impl BufRead> {
    // Read first 102,400 bytes for tab validation, then stream the rest seamlessly.
    let mut head = Vec::with_capacity(102_400);
    let mut chunk = [0u8; 8192];
    while head.len() < 102_400 {
        let want = (102_400 - head.len()).min(chunk.len());
        let n = reader.read(&mut chunk[..want])?;
        if n == 0 {
            break;
        }
        head.extend_from_slice(&chunk[..n]);
    }
    if head.is_empty() {
        return Err(invalid("empty GTF input"));
    }

    // Validate median tab count == 8 across lines in the first 102,400 bytes.
    let mut tab_counts: Vec<usize> = head
        .split(|&b| b == b'\n')
        .filter(|l| !l.is_empty())
        .map(|l| l.iter().filter(|&&b| b == b'\t').count())
        .collect();
    if !tab_counts.is_empty() {
        tab_counts.sort_unstable();
        let mid = tab_counts.len() / 2;
        let median_x2 = if tab_counts.len() % 2 == 1 {
            tab_counts[mid] * 2
        } else {
            tab_counts[mid - 1] + tab_counts[mid]
        };
        if median_x2 != 16 {
            return Err(invalid(format!(
                "GTF tab validation failed: median tabs = {:.1}, expected 8",
                median_x2 as f64 / 2.0
            )));
        }
    }

    Ok(io::Cursor::new(head).chain(reader))
}

fn finish_filtered_gtf(mut writer: impl Write, kept: usize) -> io::Result<usize> {
    writer.flush()?;
    if kept == 0 {
        return Err(invalid(
            "CUSTOM_GTFFILTER: 0 lines remained after filtering",
        ));
    }
    Ok(kept)
}

fn filter_chunk(chunk: &[u8], contigs: &HashSet<Vec<u8>>, finder: &Finder<'_>) -> (Vec<u8>, usize) {
    let mut bytes = Vec::with_capacity(chunk.len());
    let mut kept = 0;
    for line in lines(chunk) {
        if kept_transcript_id(line, contigs, finder).is_some() {
            bytes.extend_from_slice(line);
            kept += 1;
        }
    }
    (bytes, kept)
}

fn kept_transcript_id<'a>(
    line: &'a [u8],
    contigs: &HashSet<Vec<u8>>,
    finder: &Finder<'_>,
) -> Option<&'a [u8]> {
    let seq_end = memchr(b'\t', line).unwrap_or(line.len());
    if contigs.contains(&line[..seq_end]) {
        transcript_id(finder, line)
    } else {
        None
    }
}

fn normalize_bases(input: &[u8], out: &mut Vec<u8>) {
    out.extend(input.iter().filter_map(|&b| match b {
        b'A' | b'a' => Some(b'A'),
        b'C' | b'c' => Some(b'C'),
        b'G' | b'g' => Some(b'G'),
        b'T' | b't' => Some(b'T'),
        b'\n' | b'\r' | b' ' | b'\t' => None,
        _ => Some(b'N'),
    }));
}

/// Load a genome FASTA into memory, normalizing every base to `{A, C, G, T, N}` (matching
/// RSEM `rsem-extract-reference-transcripts`).
pub fn load_genome_fasta<R: BufRead>(reader: R) -> io::Result<HashMap<String, Vec<u8>>> {
    load_genome(reader, None)
}

fn load_genome(
    reader: impl BufRead,
    mut contigs: Option<&mut HashSet<Vec<u8>>>,
) -> io::Result<HashMap<String, Vec<u8>>> {
    let mut seqs = HashMap::new();
    let mut cur_name = None;
    let mut cur_seq = Vec::new();
    for_each_batch(reader, |chunks| {
        let pieces: Vec<_> = chunks
            .par_iter()
            .map(|chunk| normalize_fasta_chunk(chunk))
            .collect();
        for piece in pieces {
            let (bases, headers) = piece?;
            let mut start = 0;
            for (offset, name, header) in headers {
                if let Some(contigs) = contigs.as_deref_mut()
                    && let Some(contig) = fasta_contig(header)
                {
                    contigs.insert(contig.to_vec());
                }
                cur_seq.extend_from_slice(&bases[start..offset]);
                if let Some(prev) = cur_name.replace(name.to_owned()) {
                    seqs.insert(prev, std::mem::take(&mut cur_seq));
                }
                start = offset;
            }
            cur_seq.extend_from_slice(&bases[start..]);
        }
        Ok(())
    })?;
    if let Some(name) = cur_name {
        seqs.insert(name, cur_seq);
    }
    Ok(seqs)
}

type FastaChunk<'a> = (Vec<u8>, Vec<(usize, &'a str, &'a [u8])>);

fn normalize_fasta_chunk(chunk: &[u8]) -> io::Result<FastaChunk<'_>> {
    let mut bases = Vec::with_capacity(chunk.len());
    let mut headers = Vec::new();
    let mut start = 0;
    for (offset, header) in fasta_headers(chunk) {
        normalize_bases(&chunk[start..offset], &mut bases);
        let header_text = std::str::from_utf8(&header[1..])
            .map_err(|e| invalid(format!("invalid UTF-8 in FASTA header: {e}")))?;
        let name = header_text
            .split_whitespace()
            .next()
            .ok_or_else(|| invalid("empty FASTA header"))?;
        headers.push((bases.len(), name, header));
        start = offset + header.len();
    }
    normalize_bases(&chunk[start..], &mut bases);
    Ok((bases, headers))
}

#[inline]
fn complement_base(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'N',
    }
}

struct GtfFields<'a> {
    chrom: &'a str,
    feature: &'a str,
    start: &'a str,
    end: &'a str,
    strand: u8,
    attrs: &'a str,
}

impl<'a> GtfFields<'a> {
    fn parse(line: &'a str) -> Option<Self> {
        if line.starts_with('#') {
            return None;
        }
        let mut cols = line.split('\t');
        let chrom = cols.next()?;
        let feature = cols.nth(1)?;
        if !matches!(feature, "exon" | "miRNA" | "start_codon" | "stop_codon") {
            return None;
        }
        Some(Self {
            chrom,
            feature,
            start: cols.next()?,
            end: cols.next()?,
            strand: cols.nth(1)?.as_bytes().first().copied().unwrap_or(b'.'),
            attrs: cols.nth(1)?,
        })
    }
}

struct TxExons<S> {
    gene: S,
    chrom: S,
    strand: u8,
    exons: Vec<(u32, u32)>,
}

#[derive(Default)]
struct GtfChunk<'a> {
    fasta: HashMap<&'a str, TxExons<&'a str>>,
    bed: HashMap<&'a str, Gtf2BedTx<&'a str>>,
}

impl<'a> GtfChunk<'a> {
    fn add_fasta(&mut self, fields: &GtfFields<'a>) -> io::Result<()> {
        if fields.feature != "exon" || !matches!(fields.strand, b'+' | b'-') {
            return Ok(());
        }
        let start = fields.start;
        let end = fields.end;
        let start: u32 = start
            .parse()
            .map_err(|_| invalid(format!("bad GTF exon start: {start}")))?;
        let end: u32 = end
            .parse()
            .map_err(|_| invalid(format!("bad GTF exon end: {end}")))?;
        if start == 0 || end < start {
            return Err(invalid(format!("invalid GTF exon range [{start}, {end}]")));
        }
        if let (Some(id), Some(gene)) = (
            extract_quoted_attr(fields.attrs, "transcript_id"),
            extract_quoted_attr(fields.attrs, "gene_id"),
        ) {
            self.fasta
                .entry(id)
                .or_insert_with(|| TxExons {
                    gene,
                    chrom: fields.chrom,
                    strand: fields.strand,
                    exons: Vec::new(),
                })
                .exons
                .push((start, end));
        }
        Ok(())
    }

    fn add_bed(&mut self, fields: &GtfFields<'a>, id: &'a str) {
        if fields.chrom.is_empty() {
            return;
        }
        let tx = self.bed.entry(id).or_default();
        match fields.feature {
            "exon" | "miRNA" => {
                tx.first_chrom_strand
                    .get_or_insert((fields.chrom, fields.strand));
                tx.exons.push((
                    fields.start.parse().unwrap_or(0),
                    fields.end.parse().unwrap_or(0),
                ));
            }
            "start_codon" => tx.start_codon = Some(fields.start.parse().unwrap_or(0)),
            "stop_codon" => tx.stop_codon = Some(fields.end.parse().unwrap_or(0)),
            _ => unreachable!("GTF fields are restricted to transcript features"),
        }
    }
}

#[derive(Default)]
struct GtfTranscripts {
    fasta: HashMap<String, TxExons<String>>,
    bed: HashMap<String, Gtf2BedTx<String>>,
}

impl GtfTranscripts {
    /// Merge chunks in input order so the first exon and last codon still win.
    fn merge(&mut self, chunk: GtfChunk<'_>) {
        for (id, tx) in chunk.fasta {
            if let Some(existing) = self.fasta.get_mut(id) {
                existing.exons.extend(tx.exons);
            } else {
                self.fasta.insert(
                    id.to_owned(),
                    TxExons {
                        gene: tx.gene.to_owned(),
                        chrom: tx.chrom.to_owned(),
                        strand: tx.strand,
                        exons: tx.exons,
                    },
                );
            }
        }
        for (id, tx) in chunk.bed {
            if let Some(existing) = self.bed.get_mut(id) {
                if existing.first_chrom_strand.is_none() {
                    existing.first_chrom_strand = tx
                        .first_chrom_strand
                        .map(|(chrom, strand)| (chrom.to_owned(), strand));
                }
                existing.exons.extend(tx.exons);
                existing.start_codon = tx.start_codon.or(existing.start_codon);
                existing.stop_codon = tx.stop_codon.or(existing.stop_codon);
            } else {
                self.bed.insert(
                    id.to_owned(),
                    Gtf2BedTx {
                        first_chrom_strand: tx
                            .first_chrom_strand
                            .map(|(chrom, strand)| (chrom.to_owned(), strand)),
                        exons: tx.exons,
                        start_codon: tx.start_codon,
                        stop_codon: tx.stop_codon,
                    },
                );
            }
        }
    }
}

enum TranscriptOutput {
    Fasta,
    Bed12,
}

fn collect_transcripts(gtf: impl BufRead, output: TranscriptOutput) -> io::Result<GtfTranscripts> {
    let finder = Finder::new(b"transcript_id \"");
    let mut transcripts = GtfTranscripts::default();
    for_each_batch(gtf, |chunks| {
        let parsed: Vec<_> = chunks
            .par_iter()
            .map(|chunk| {
                let mut parsed = GtfChunk::default();
                for line in gtf_text(chunk)?.split('\n') {
                    let line = line.trim_end_matches('\r');
                    if let Some(fields) = GtfFields::parse(line) {
                        match output {
                            TranscriptOutput::Fasta => parsed.add_fasta(&fields)?,
                            TranscriptOutput::Bed12 => {
                                if let Some(id) = transcript_id(&finder, line.as_bytes()) {
                                    parsed.add_bed(&fields, gtf_text(id)?);
                                }
                            }
                        }
                    }
                }
                Ok::<_, io::Error>(parsed)
            })
            .collect();
        for chunk in parsed {
            transcripts.merge(chunk?);
        }
        Ok(())
    })?;
    Ok(transcripts)
}

/// Number of records written to each reference preparation output.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ReferencePrepCounts {
    pub filtered_gtf: usize,
    pub filtered_bed: usize,
    pub transcripts_fasta: usize,
}

/// Filter the raw GTF and prepare BED12 and transcript FASTA in one GTF scan.
/// Uses the same ordering and output formats as the individual transforms.
pub fn prepare_reference_parallel(
    raw_gtf: impl BufRead,
    genome_fasta: impl BufRead,
    filtered_gtf: impl Write,
    filtered_bed: impl Write,
    transcripts_fasta: impl Write,
) -> io::Result<ReferencePrepCounts> {
    let mut contigs = HashSet::new();
    let genome = load_genome(genome_fasta, Some(&mut contigs))?;
    let finder = Finder::new(b"transcript_id \"");
    let mut writer = BufWriter::new(filtered_gtf);
    let mut kept = 0;
    let mut transcripts = GtfTranscripts::default();

    for_each_batch(validate_gtf(raw_gtf)?, |chunks| {
        let prepared: Vec<_> = chunks
            .par_iter()
            .map(|chunk| prepare_chunk(chunk, &contigs, &finder))
            .collect();
        for chunk in prepared {
            let (bytes, count, parsed) = chunk?;
            writer.write_all(&bytes)?;
            kept += count;
            transcripts.merge(parsed);
        }
        Ok(())
    })?;
    finish_filtered_gtf(writer, kept)?;

    Ok(ReferencePrepCounts {
        filtered_gtf: kept,
        filtered_bed: write_bed12(&build_bed12_records(transcripts.bed), filtered_bed)?,
        transcripts_fasta: write_transcripts_fasta(transcripts.fasta, &genome, transcripts_fasta)?,
    })
}

fn prepare_chunk<'a>(
    chunk: &'a [u8],
    contigs: &HashSet<Vec<u8>>,
    finder: &Finder<'_>,
) -> io::Result<(Vec<u8>, usize, GtfChunk<'a>)> {
    let mut filtered = Vec::with_capacity(chunk.len());
    let mut kept = 0;
    let mut parsed = GtfChunk::default();
    for line in lines(chunk) {
        let Some(id) = kept_transcript_id(line, contigs, finder) else {
            continue;
        };
        let text = gtf_text(line)?.trim_end_matches(['\r', '\n']);
        if let Some(fields) = GtfFields::parse(text) {
            parsed.add_fasta(&fields)?;
            parsed.add_bed(&fields, gtf_text(id)?);
        }
        filtered.extend_from_slice(line);
        kept += 1;
    }
    Ok((filtered, kept, parsed))
}

/// `MAKE_TRANSCRIPTS_FASTA` (RSEM 1.3.3 `rsem-extract-reference-transcripts` without `--polyA`):
/// extracts spliced transcript sequences from `<filtered.gtf>` + `<genome.fa>`, sorted
/// ascending by `(gene_id, transcript_id)` in ASCII byte order, unwrapped one sequence per line.
pub fn make_transcripts_fasta<R1: BufRead, R2: BufRead, W: Write>(
    filtered_gtf: R1,
    genome_fasta: R2,
    out: W,
) -> io::Result<usize> {
    let genome = load_genome_fasta(genome_fasta)?;
    make_transcripts_fasta_with_genome(filtered_gtf, &genome, out)
}

/// Same as [`make_transcripts_fasta`] using an already-loaded normalized genome map.
pub fn make_transcripts_fasta_with_genome<R: BufRead, W: Write>(
    filtered_gtf: R,
    genome: &HashMap<String, Vec<u8>>,
    out: W,
) -> io::Result<usize> {
    let transcripts = collect_transcripts(filtered_gtf, TranscriptOutput::Fasta)?;
    write_transcripts_fasta(transcripts.fasta, genome, out)
}

fn write_transcripts_fasta(
    transcripts: HashMap<String, TxExons<String>>,
    genome: &HashMap<String, Vec<u8>>,
    out: impl Write,
) -> io::Result<usize> {
    let mut transcripts: Vec<_> = transcripts.into_iter().collect();
    transcripts.par_sort_unstable_by(|(a_id, a), (b_id, b)| {
        a.gene.cmp(&b.gene).then_with(|| a_id.cmp(b_id))
    });
    let mut writer = BufWriter::new(out);
    for batch in transcripts.chunks_mut(TRANSCRIPT_BATCH) {
        let rendered: Vec<_> = batch
            .par_chunks_mut(TRANSCRIPT_CHUNK)
            .map(|chunk| {
                let mut bytes = Vec::new();
                for (id, tx) in chunk {
                    append_transcript_fasta(id, tx, genome, &mut bytes)?;
                }
                Ok::<_, io::Error>(bytes)
            })
            .collect();
        for bytes in rendered {
            writer.write_all(&bytes?)?;
        }
    }
    writer.flush()?;
    Ok(transcripts.len())
}

fn append_transcript_fasta(
    id: &str,
    tx: &mut TxExons<String>,
    genome: &HashMap<String, Vec<u8>>,
    out: &mut Vec<u8>,
) -> io::Result<()> {
    let chrom = genome.get(&tx.chrom).ok_or_else(|| {
        invalid(format!(
            "contig '{}' not found in genome FASTA for transcript '{id}'",
            tx.chrom,
        ))
    })?;
    tx.exons.sort_by_key(|&(start, _)| start);
    out.push(b'>');
    out.extend_from_slice(id.as_bytes());
    out.push(b'\n');
    let seq_start = out.len();
    for &(st, en) in &tx.exons {
        let lo = (st - 1) as usize;
        let hi = en as usize;
        if hi > chrom.len() {
            return Err(invalid(format!(
                "exon [{st}, {en}] out of bounds for contig '{}' (len {})",
                tx.chrom,
                chrom.len()
            )));
        }
        out.extend_from_slice(&chrom[lo..hi]);
    }
    if tx.strand == b'-' {
        let seq = &mut out[seq_start..];
        seq.reverse();
        for b in seq {
            *b = complement_base(*b);
        }
    }
    out.push(b'\n');
    Ok(())
}

/// Parsed BED12 transcript record (matching `EAUTILS_GTF2BED` output).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Bed12Record {
    pub chrom: String,
    pub tx_start: u32,
    pub tx_end: u32,
    pub name: String,
    pub strand: u8,
    pub cds_start: u32,
    pub cds_end: u32,
    pub block_sizes: Vec<u32>,
    pub block_starts: Vec<u32>,
}

impl Bed12Record {
    /// Iterator over 0-based half-open exon intervals `[start, end)`.
    pub fn exons(&self) -> impl Iterator<Item = (u32, u32)> + '_ {
        self.block_starts
            .iter()
            .zip(self.block_sizes.iter())
            .map(|(&rel, &sz)| {
                let st = self.tx_start + rel;
                (st, st + sz)
            })
    }

    /// Format as an exact 12-column `EAUTILS_GTF2BED` line (with trailing commas on cols 11 & 12).
    pub fn write_line<W: Write>(&self, w: &mut W) -> io::Result<()> {
        write!(
            w,
            "{}\t{}\t{}\t{}\t0\t{}\t{}\t{}\t0\t{}\t",
            self.chrom,
            self.tx_start,
            self.tx_end,
            self.name,
            self.strand as char,
            self.cds_start,
            self.cds_end,
            self.block_sizes.len()
        )?;
        for &sz in &self.block_sizes {
            write!(w, "{sz},")?;
        }
        w.write_all(b"\t")?;
        for &st in &self.block_starts {
            write!(w, "{st},")?;
        }
        w.write_all(b"\n")
    }
}

#[derive(Default)]
struct Gtf2BedTx<S> {
    first_chrom_strand: Option<(S, u8)>,
    exons: Vec<(u32, u32)>,
    start_codon: Option<u32>,
    stop_codon: Option<u32>,
}

/// Build BED12 records in memory from `<filtered.gtf>` using the exact `EAUTILS_GTF2BED`
/// algorithm (including first-exon sort key, last-wins `start_codon`/`stop_codon`, and
/// non-coding `thickStart = txStart`, `thickEnd = txEnd`).
pub fn gtf_to_bed12_records<R: BufRead>(filtered_gtf: R) -> io::Result<Vec<Bed12Record>> {
    let transcripts = collect_transcripts(filtered_gtf, TranscriptOutput::Bed12)?;
    Ok(build_bed12_records(transcripts.bed))
}

fn build_bed12_records(transcripts: HashMap<String, Gtf2BedTx<String>>) -> Vec<Bed12Record> {
    let mut txs: Vec<_> = transcripts
        .into_iter()
        .filter_map(|(id, mut tx)| {
            let (chrom, strand) = tx.first_chrom_strand.take()?;
            Some((chrom, tx.exons[0].0, id, strand, tx))
        })
        .collect();
    // Perl sort: chromosome, first observed exon start, then transcript ID.
    txs.par_sort_unstable_by(|a, b| (&a.0, a.1, &a.2).cmp(&(&b.0, b.1, &b.2)));

    txs.into_par_iter()
        .map(|(chrom, _, id, strand, mut tx)| {
            tx.exons.sort_by_key(|&(st, _)| st);
            let mut beg = tx.exons[0].0;
            let end = tx.exons.last().expect("non-empty exons").1;
            let mut cds = tx.start_codon.unwrap_or(0);
            let mut cde = tx.stop_codon.unwrap_or(0);
            if strand == b'-' {
                std::mem::swap(&mut cds, &mut cde);
                if cds != 0 {
                    cds = cds.saturating_sub(2);
                }
                if cde != 0 {
                    cde += 2;
                }
            }
            if cds == 0 {
                cds = beg;
            }
            if cde == 0 {
                cde = end;
            }
            beg = beg.saturating_sub(1);
            cds = cds.saturating_sub(1);

            let mut block_sizes = Vec::with_capacity(tx.exons.len());
            let mut block_starts = Vec::with_capacity(tx.exons.len());
            for &(es, ee) in &tx.exons {
                block_sizes.push(ee - es + 1);
                block_starts.push(es - beg - 1);
            }

            Bed12Record {
                chrom,
                tx_start: beg,
                tx_end: end,
                name: id,
                strand,
                cds_start: cds,
                cds_end: cde,
                block_sizes,
                block_starts,
            }
        })
        .collect()
}

/// `EAUTILS_GTF2BED`: write BED12 file from `<filtered.gtf>`.
pub fn gtf_to_bed12<R: BufRead, W: Write>(filtered_gtf: R, out: W) -> io::Result<usize> {
    let records = gtf_to_bed12_records(filtered_gtf)?;
    write_bed12(&records, out)
}

fn write_bed12(records: &[Bed12Record], out: impl Write) -> io::Result<usize> {
    let mut writer = BufWriter::new(out);
    for batch in records.chunks(TRANSCRIPT_BATCH) {
        let rendered: Vec<_> = batch
            .par_chunks(TRANSCRIPT_CHUNK)
            .map(|chunk| {
                let mut bytes = Vec::new();
                for rec in chunk {
                    rec.write_line(&mut bytes)?;
                }
                Ok::<_, io::Error>(bytes)
            })
            .collect();
        for bytes in rendered {
            writer.write_all(&bytes?)?;
        }
    }
    writer.flush()?;
    Ok(records.len())
}

/// Parse an existing BED12 stream (such as `<filtered.bed>`) into [`Bed12Record`]s.
pub fn parse_bed12<R: BufRead>(mut reader: R) -> io::Result<Vec<Bed12Record>> {
    let mut records = Vec::new();
    let mut line = String::with_capacity(512);
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let s = line.trim_end_matches(['\r', '\n']);
        if s.is_empty() || s.starts_with('#') || s.starts_with("track") || s.starts_with("browser")
        {
            continue;
        }
        let mut cols = s.split('\t');
        let chrom = cols
            .next()
            .ok_or_else(|| invalid("BED12 missing chrom"))?
            .to_owned();
        let tx_start: u32 = cols
            .next()
            .ok_or_else(|| invalid("BED12 missing txStart"))?
            .parse()
            .map_err(|_| invalid("BED12 invalid txStart"))?;
        let tx_end: u32 = cols
            .next()
            .ok_or_else(|| invalid("BED12 missing txEnd"))?
            .parse()
            .map_err(|_| invalid("BED12 invalid txEnd"))?;
        let name = cols
            .next()
            .ok_or_else(|| invalid("BED12 missing name"))?
            .to_owned();
        let _score = cols.next();
        let strand = cols
            .next()
            .and_then(|st| st.as_bytes().first().copied())
            .unwrap_or(b'.');
        let cds_start: u32 = cols
            .next()
            .ok_or_else(|| invalid("BED12 missing cdsStart"))?
            .parse()
            .map_err(|_| invalid("BED12 invalid cdsStart"))?;
        let cds_end: u32 = cols
            .next()
            .ok_or_else(|| invalid("BED12 missing cdsEnd"))?
            .parse()
            .map_err(|_| invalid("BED12 invalid cdsEnd"))?;
        let _rgb = cols.next();
        let _block_count = cols.next();
        let sizes_s = cols
            .next()
            .ok_or_else(|| invalid("BED12 missing blockSizes"))?;
        let starts_s = cols
            .next()
            .ok_or_else(|| invalid("BED12 missing blockStarts"))?;

        let block_sizes: Vec<u32> = sizes_s
            .trim_end_matches(',')
            .split(',')
            .filter(|t| !t.is_empty())
            .map(|t| t.parse::<u32>().map_err(|_| invalid("BED12 bad blockSize")))
            .collect::<io::Result<_>>()?;
        let block_starts: Vec<u32> = starts_s
            .trim_end_matches(',')
            .split(',')
            .filter(|t| !t.is_empty())
            .map(|t| {
                t.parse::<u32>()
                    .map_err(|_| invalid("BED12 bad blockStart"))
            })
            .collect::<io::Result<_>>()?;

        records.push(Bed12Record {
            chrom,
            tx_start,
            tx_end,
            name,
            strand,
            cds_start,
            cds_end,
            block_sizes,
            block_starts,
        });
    }
    Ok(records)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn filter_gtf_keeps_fasta_contigs_and_transcript_id() {
        let fasta = b">chr1 desc\nACGTACGT\n";
        let gtf = concat!(
            "#comment\n",
            "chr1\tHAVANA\tgene\t1\t8\t.\t+\t.\tgene_id \"G1\";\n",
            "chr1\tHAVANA\texon\t1\t4\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
            "chr2\tHAVANA\texon\t1\t4\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\";\n",
            "chr1\tHAVANA\texon\t5\t8\t.\t+\t.\tgene_id \"G1\"; transcript_id \"\";\n",
        );
        let mut out = Vec::new();
        let kept = filter_gtf(Cursor::new(gtf), Cursor::new(&fasta[..]), &mut out).unwrap();
        assert_eq!(kept, 1);
        assert_eq!(
            String::from_utf8(out).unwrap(),
            "chr1\tHAVANA\texon\t1\t4\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n"
        );
    }

    #[test]
    fn make_transcripts_fasta_sorts_and_revcomps() {
        let fasta = b">chr1\naaCCggTTnn\n";
        let gtf = concat!(
            "chr1\tS\texon\t1\t4\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\";\n",
            "chr1\tS\texon\t5\t8\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
            "chr1\tS\texon\t1\t2\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        );
        let mut out = Vec::new();
        let n =
            make_transcripts_fasta(Cursor::new(gtf), Cursor::new(&fasta[..]), &mut out).unwrap();
        assert_eq!(n, 2);
        // G1/T1: exons sorted by start = [1,2] ("AA") + [5,8] ("GGTT") = "AAGGTT", revcomp = "AACCTT"
        // G2/T2: exon [1,4] = "AACC"
        assert_eq!(String::from_utf8(out).unwrap(), ">T1\nAACCTT\n>T2\nAACC\n");
    }

    #[test]
    fn gtf2bed_handles_minus_strand_and_noncoding() {
        let gtf = concat!(
            "chr1\tS\texon\t100\t120\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T_minus\";\n",
            "chr1\tS\texon\t50\t70\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T_minus\";\n",
            "chr1\tS\tstart_codon\t110\t112\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T_minus\";\n",
            "chr1\tS\tstop_codon\t55\t57\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T_minus\";\n",
            "chr1\tS\texon\t80\t90\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T_nc\";\n",
        );
        let mut out = Vec::new();
        let n = gtf_to_bed12(Cursor::new(gtf), &mut out).unwrap();
        assert_eq!(n, 2);
        let s = String::from_utf8(out).unwrap();
        let lines: Vec<&str> = s.lines().collect();
        // T_nc has first_start=80, T_minus has first_start=100 (first-seen exon quirk!), so T_nc comes first.
        assert_eq!(lines[0], "chr1\t79\t90\tT_nc\t0\t+\t79\t90\t0\t1\t11,\t0,");
        // For T_minus: beg=50, end=120; raw cds=110, cde=57 -> swap: cds=57-2=55, cde=110+2=112 -> 0-based cds=54, cde=112
        assert_eq!(
            lines[1],
            "chr1\t49\t120\tT_minus\t0\t-\t54\t112\t0\t2\t21,21,\t0,50,"
        );
    }

    #[test]
    fn parallel_and_fused_outputs_match_serial_across_batches() {
        let fasta = b">chr1 description\r\naaccGGttNN\r\n>chr2\nCCCCC";
        let first = concat!(
            "chr1\tS\tstart_codon\t7\t9\t.\t-\t.\ttranscript_id \"T1\";\r\n",
            "chr1\tS\texon\t5\t6\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
            "chr1\tS\texon\t4\t4\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\";\n",
            "chrRemoved\tS\texon\t1\t4\t.\t+\t.\tgene_id \"skip\"; transcript_id \"skip\";\n",
        );
        let middle = format!(
            "chr1\tS\ttranscript\t1\t10\t.\t-\t.\ttranscript_id \"T1\"; note \"{}\";\n",
            "é".repeat(2048)
        );
        let same_start =
            "chr2\tS\texon\t2\t2\t.\t+\t.\tgene_id \"IGNORED\"; transcript_id \"T1\";\r\n";
        let last = concat!(
            "chr1\tS\texon\t2\t3\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
            "chr1\tS\tstart_codon\t5\t7\t.\t-\t.\ttranscript_id \"T1\";\n",
            "chr1\tS\tstop_codon\t1\t3\t.\t-\t.\ttranscript_id \"T1\";\n",
            "chr2\tS\tmiRNA\t1\t3\t.\t+\t.\ttranscript_id \"\"; transcript_id \"T3\";",
        );
        let raw = format!(
            "{first}{}{same_start}{}{last}",
            middle.repeat(READ_BATCH / middle.len() / 2),
            middle.repeat(READ_BATCH / middle.len() / 2 + 2)
        );
        let run = |threads, fused| {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            pool.install(|| {
                let mut filtered = Vec::new();
                let mut bed = Vec::new();
                let mut transcripts = Vec::new();
                let counts = if fused {
                    prepare_reference_parallel(
                        raw.as_bytes(),
                        &fasta[..],
                        &mut filtered,
                        &mut bed,
                        &mut transcripts,
                    )
                    .unwrap()
                } else {
                    ReferencePrepCounts {
                        filtered_gtf: filter_gtf(raw.as_bytes(), &fasta[..], &mut filtered)
                            .unwrap(),
                        filtered_bed: gtf_to_bed12(filtered.as_slice(), &mut bed).unwrap(),
                        transcripts_fasta: make_transcripts_fasta(
                            filtered.as_slice(),
                            &fasta[..],
                            &mut transcripts,
                        )
                        .unwrap(),
                    }
                };
                (counts, filtered, bed, transcripts)
            })
        };
        let serial = run(1, false);
        assert_eq!(serial.0.filtered_bed, 3);
        assert_eq!(serial.0.transcripts_fasta, 2);
        let removed = first.lines().last().unwrap();
        let expected_filtered = raw.replace(&format!("{removed}\n"), "");
        assert!(serial.1 == expected_filtered.as_bytes());
        assert_eq!(serial.3, b">T1\nCCGTT\n>T2\nC\n");
        assert_eq!(
            serial.2,
            concat!(
                "chr1\t3\t4\tT2\t0\t+\t3\t4\t0\t1\t1,\t0,\n",
                "chr1\t1\t6\tT1\t0\t-\t0\t7\t0\t3\t1,2,2,\t0,0,3,\n",
                "chr2\t0\t3\tT3\t0\t+\t0\t3\t0\t1\t3,\t0,\n",
            )
            .as_bytes()
        );
        assert!(run(4, false) == serial);
        assert!(run(4, true) == serial);
    }
}
