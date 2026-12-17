//! Streaming FASTQ / FASTA reader (plain or `.gz` via `bmb_io::gzip::GzReader`)
//! matching STAR 2.7.11b read ID trimming and Illumina QC filter parsing
//! (`ReadAlignChunk_processChunks.cpp` L111–157, `readLoad.cpp` L4–100).

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

use bmb_io::gzip::GzReader;

use crate::params::StarParams;
use crate::seed::EncodedRead;

/// Buffered reader over either a gzipped or uncompressed FASTQ/FASTA file.
struct FastxStream {
    reader: BufReader<Box<dyn Read + Send>>,
    line_buf: Vec<u8>,
}

struct RawFastxRecord {
    header: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    is_fastq: bool,
}

impl FastxStream {
    fn open(path: &Path) -> io::Result<Self> {
        let mut f = File::open(path)?;
        let mut magic = [0u8; 2];
        let n = f.read(&mut magic)?;
        drop(f);

        let inner: Box<dyn Read + Send> = if n == 2 && magic == [0x1f, 0x8b] {
            Box::new(GzReader::open(path)?)
        } else {
            Box::new(File::open(path)?)
        };

        Ok(Self {
            reader: BufReader::with_capacity(1 << 20, inner),
            line_buf: Vec::with_capacity(1024),
        })
    }

    fn read_line_trimmed(&mut self) -> io::Result<Option<&[u8]>> {
        self.line_buf.clear();
        let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
        if n == 0 {
            return Ok(None);
        }
        while matches!(self.line_buf.last(), Some(b'\n' | b'\r')) {
            self.line_buf.pop();
        }
        Ok(Some(&self.line_buf))
    }

    /// Read one FASTQ/FASTA record, or `Ok(None)` at EOF.
    fn next_record(&mut self, keep_header: bool) -> io::Result<Option<RawFastxRecord>> {
        let header = match self.read_line_trimmed()? {
            Some(l) if !l.is_empty() => l,
            Some(_) => return Ok(None),
            None => return Ok(None),
        };
        let is_fastq = match header.first().copied() {
            Some(b'@') => true,
            Some(b'>') => false,
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "unexpected FASTX header: {:?}",
                        String::from_utf8_lossy(header)
                    ),
                ));
            }
        };
        let header = if keep_header {
            header.to_vec()
        } else {
            Vec::new()
        };
        let seq = self
            .read_line_trimmed()?
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::UnexpectedEof, "truncated FASTX sequence")
            })?
            .to_vec();
        let qual = if is_fastq {
            let _plus = self.read_line_trimmed()?.ok_or_else(|| {
                io::Error::new(io::ErrorKind::UnexpectedEof, "truncated FASTQ + line")
            })?;
            let q = self
                .read_line_trimmed()?
                .ok_or_else(|| {
                    io::Error::new(io::ErrorKind::UnexpectedEof, "truncated FASTQ quality")
                })?
                .to_vec();
            if q.len() != seq.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "FASTQ quality len {} != sequence len {}",
                        q.len(),
                        seq.len()
                    ),
                ));
            }
            q
        } else {
            vec![b'A'; seq.len()]
        };
        Ok(Some(RawFastxRecord {
            header,
            seq,
            qual,
            is_fastq,
        }))
    }
}

/// Paired or single-end FASTX reader yielding batches of [`EncodedRead`].
pub struct FastxPairReader {
    mate0: FastxStream,
    mate1: Option<FastxStream>,
}

impl FastxPairReader {
    pub fn open(read_files: &[impl AsRef<Path>]) -> io::Result<Self> {
        match read_files.len() {
            1 => Ok(Self {
                mate0: FastxStream::open(read_files[0].as_ref())?,
                mate1: None,
            }),
            2 => Ok(Self {
                mate0: FastxStream::open(read_files[0].as_ref())?,
                mate1: Some(FastxStream::open(read_files[1].as_ref())?),
            }),
            n => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("expected 1 or 2 read files, got {n}"),
            )),
        }
    }

    /// Read up to `max_reads` records (pairs or single-end reads) into `out`.
    /// Returns the number of reads appended (`0` at EOF).
    pub fn read_batch(
        &mut self,
        max_reads: usize,
        params: &StarParams,
        out: &mut Vec<EncodedRead>,
    ) -> io::Result<usize> {
        out.clear();
        for _ in 0..max_reads {
            let r0 = self.mate0.next_record(true)?;
            let r1 = match &mut self.mate1 {
                Some(m1) => m1.next_record(false)?,
                None => None,
            };

            match (r0, r1, self.mate1.is_some()) {
                (None, None, _) => break,
                (
                    Some(RawFastxRecord {
                        header: hdr0,
                        seq: seq0,
                        qual: mut qual0,
                        is_fastq,
                    }),
                    Some(RawFastxRecord {
                        seq: seq1,
                        qual: mut qual1,
                        ..
                    }),
                    true,
                ) => {
                    apply_qs_conversion(&mut qual0, params.out_qs_conversion_add);
                    apply_qs_conversion(&mut qual1, params.out_qs_conversion_add);
                    let (name, read_filter) =
                        parse_read_header(&hdr0, &params.read_name_separator_char);
                    out.push(EncodedRead::encode(
                        name.to_vec(),
                        read_filter,
                        is_fastq,
                        seq0,
                        qual0,
                        Some((seq1, qual1)),
                        params,
                    ));
                }
                (
                    Some(RawFastxRecord {
                        header: hdr0,
                        seq: seq0,
                        qual: mut qual0,
                        is_fastq,
                    }),
                    None,
                    false,
                ) => {
                    apply_qs_conversion(&mut qual0, params.out_qs_conversion_add);
                    let (name, read_filter) =
                        parse_read_header(&hdr0, &params.read_name_separator_char);
                    out.push(EncodedRead::encode(
                        name.to_vec(),
                        read_filter,
                        is_fastq,
                        seq0,
                        qual0,
                        None,
                        params,
                    ));
                }
                _ => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "paired FASTQ files have different numbers of records",
                    ));
                }
            }
        }
        Ok(out.len())
    }
}

/// Abstract read-batch source supporting both disk FASTQ/FASTA streams and in-memory trimmed
/// read pairs (e.g. direct fusion from `bmb-prep::trimgalore`), with rewind for two-pass.
pub trait ReadBatchSource {
    /// Opt in to background prefetch when the source can move to a scoped reader thread.
    fn as_sendable(&mut self) -> Option<&mut (dyn ReadBatchSource + Send)> {
        None
    }

    /// Reset to the first read pair (called between Pass 1 and Pass 2 in `--twopassMode Basic`).
    fn rewind(&mut self) -> io::Result<()>;

    /// Replace `out` with up to `max_reads` encoded reads, which may reuse the buffers of the
    /// reads it holds. Returns `0` at EOF.
    fn next_batch(
        &mut self,
        max_reads: usize,
        params: &StarParams,
        out: &mut Vec<EncodedRead>,
    ) -> io::Result<usize>;
}

/// Disk-backed FASTQ/FASTA source (plain or `.gz`), reopening files on [`ReadBatchSource::rewind`].
pub struct DiskFastxSource {
    paths: Vec<PathBuf>,
    reader: Option<FastxPairReader>,
}

impl DiskFastxSource {
    pub fn new(paths: Vec<PathBuf>) -> io::Result<Self> {
        let reader = FastxPairReader::open(&paths)?;
        Ok(Self {
            paths,
            reader: Some(reader),
        })
    }
}

impl ReadBatchSource for DiskFastxSource {
    fn as_sendable(&mut self) -> Option<&mut (dyn ReadBatchSource + Send)> {
        Some(self)
    }

    fn rewind(&mut self) -> io::Result<()> {
        self.reader = Some(FastxPairReader::open(&self.paths)?);
        Ok(())
    }

    fn next_batch(
        &mut self,
        max_reads: usize,
        params: &StarParams,
        out: &mut Vec<EncodedRead>,
    ) -> io::Result<usize> {
        let reader = match self.reader.as_mut() {
            Some(r) => r,
            None => {
                self.reader = Some(FastxPairReader::open(&self.paths)?);
                self.reader.as_mut().unwrap()
            }
        };
        reader.read_batch(max_reads, params, out)
    }
}

/// One raw single-end or paired-end read record supplied directly in memory
/// (e.g. from `bmb-prep::trimgalore` without writing trimmed `.fq.gz` to disk).
#[derive(Debug, Clone)]
pub struct RawReadPair {
    /// Mate-1 header line (with or without leading `@`/`>`); trimmed with STAR's exact rules.
    pub header: Vec<u8>,
    pub seq1: Vec<u8>,
    pub qual1: Vec<u8>,
    pub mate2: Option<(Vec<u8>, Vec<u8>)>,
    pub is_fastq: bool,
}

impl RawReadPair {
    /// Encode a raw read using the same STAR rules for memory and disk sources.
    pub fn encode(mut self, params: &StarParams) -> EncodedRead {
        apply_qs_conversion(&mut self.qual1, params.out_qs_conversion_add);
        if let Some((_, qual2)) = &mut self.mate2 {
            apply_qs_conversion(qual2, params.out_qs_conversion_add);
        }
        let (name, read_filter) = parse_read_header(&self.header, &params.read_name_separator_char);
        EncodedRead::encode(
            name.to_vec(),
            read_filter,
            self.is_fastq,
            self.seq1,
            self.qual1,
            self.mate2,
            params,
        )
    }
}

/// In-memory source of [`RawReadPair`] records that encodes on demand and rewinds in O(1)
/// for two-pass STAR alignment without touching disk.
pub struct InMemoryReadPairSource {
    pairs: Vec<RawReadPair>,
    cursor: usize,
}

impl InMemoryReadPairSource {
    pub fn new(pairs: Vec<RawReadPair>) -> Self {
        Self { pairs, cursor: 0 }
    }

    pub fn len(&self) -> usize {
        self.pairs.len()
    }

    pub fn is_empty(&self) -> bool {
        self.pairs.is_empty()
    }
}

impl ReadBatchSource for InMemoryReadPairSource {
    fn as_sendable(&mut self) -> Option<&mut (dyn ReadBatchSource + Send)> {
        Some(self)
    }

    fn rewind(&mut self) -> io::Result<()> {
        self.cursor = 0;
        Ok(())
    }

    fn next_batch(
        &mut self,
        max_reads: usize,
        params: &StarParams,
        out: &mut Vec<EncodedRead>,
    ) -> io::Result<usize> {
        out.clear();
        let end = (self.cursor + max_reads).min(self.pairs.len());
        for rec in &self.pairs[self.cursor..end] {
            out.push(rec.clone().encode(params));
        }
        let n = end - self.cursor;
        self.cursor = end;
        Ok(n)
    }
}

/// In-memory source of pre-encoded [`EncodedRead`] records (zero re-encoding between Pass 1 and Pass 2).
#[derive(Clone)]
pub struct InMemoryEncodedSource {
    reads: Vec<EncodedRead>,
    cursor: usize,
}

impl InMemoryEncodedSource {
    pub fn new(reads: Vec<EncodedRead>) -> Self {
        Self { reads, cursor: 0 }
    }
}

impl ReadBatchSource for InMemoryEncodedSource {
    fn as_sendable(&mut self) -> Option<&mut (dyn ReadBatchSource + Send)> {
        Some(self)
    }

    fn rewind(&mut self) -> io::Result<()> {
        self.cursor = 0;
        Ok(())
    }

    fn next_batch(
        &mut self,
        max_reads: usize,
        _params: &StarParams,
        out: &mut Vec<EncodedRead>,
    ) -> io::Result<usize> {
        out.clear();
        let end = (self.cursor + max_reads).min(self.reads.len());
        out.extend_from_slice(&self.reads[self.cursor..end]);
        let n = end - self.cursor;
        self.cursor = end;
        Ok(n)
    }
}

impl EncodedRead {
    /// Replace this read with a FASTQ pair, reusing its buffers. Each mate is its sequence and
    /// qualities.
    pub fn set_fastq_pair(
        &mut self,
        header: &[u8],
        mate0: (&[u8], &[u8]),
        mate1: (&[u8], &[u8]),
        params: &StarParams,
    ) {
        let (name, read_filter) = parse_read_header(header, &params.read_name_separator_char);
        self.set(name, read_filter, true, mate0, Some(mate1), params);
        for qual in &mut self.qual_raw {
            apply_qs_conversion(qual, params.out_qs_conversion_add);
        }
    }
}

fn apply_qs_conversion(qual: &mut [u8], add: i32) {
    if add == 0 {
        return;
    }
    for q in qual.iter_mut() {
        let v = (*q as i32 + add).clamp(33, 126);
        *q = v as u8;
    }
}

/// Parse STAR read name (without leading `@`/`>`) and Illumina QC flag (`'Y'` or `'N'`)
/// (`ReadAlignChunk_processChunks.cpp` L114–127, `readLoad.cpp` L95–98).
fn parse_read_header<'a>(header: &'a [u8], sep_chars: &[u8]) -> (&'a [u8], u8) {
    // Token 1: up to first ASCII whitespace.
    let mut pos = 0usize;
    while pos < header.len() && header[pos].is_ascii_whitespace() {
        pos += 1;
    }
    let t1_start = pos;
    while pos < header.len() && !header[pos].is_ascii_whitespace() {
        pos += 1;
    }
    let mut tok1 = &header[t1_start..pos];
    while tok1.last().is_some_and(|&b| b < 33) {
        tok1 = &tok1[..tok1.len() - 1];
    }

    // Token 2: Illumina QC filter check `field2[1]==':' && field2[2]=='Y' && field2[3]==':'`.
    while pos < header.len() && header[pos].is_ascii_whitespace() {
        pos += 1;
    }
    let t2_start = pos;
    while pos < header.len() && !header[pos].is_ascii_whitespace() {
        pos += 1;
    }
    let tok2 = &header[t2_start..pos];
    let read_filter = if tok2.len() >= 4 && tok2[1] == b':' && tok2[2] == b'Y' && tok2[3] == b':' {
        b'Y'
    } else {
        b'N'
    };

    // Strip leading '@' or '>'.
    let mut name = if matches!(tok1.first(), Some(b'@' | b'>')) {
        &tok1[1..]
    } else {
        tok1
    };

    // Trim at first occurrence of any separator char in `readNameSeparatorChar`.
    for &sep in sep_chars {
        if let Some(idx) = name.iter().position(|&b| b == sep) {
            name = &name[..idx];
        }
    }

    (name, read_filter)
}

/// Rewindable 10x v3 lane pairs, in input order. R2 alone is aligned.
pub struct SoloFastqSource {
    lanes: Vec<(PathBuf, PathBuf)>,
    next_lane: usize,
    readers: Option<(FastxStream, FastxStream)>,
}

impl SoloFastqSource {
    pub fn new(cdna_fastqs: Vec<PathBuf>, cb_umi_fastqs: Vec<PathBuf>) -> io::Result<Self> {
        if cdna_fastqs.is_empty() || cdna_fastqs.len() != cb_umi_fastqs.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "expected a barcode FASTQ for each cDNA lane",
            ));
        }
        Ok(Self {
            lanes: cdna_fastqs.into_iter().zip(cb_umi_fastqs).collect(),
            next_lane: 0,
            readers: None,
        })
    }
}

impl ReadBatchSource for SoloFastqSource {
    fn as_sendable(&mut self) -> Option<&mut (dyn ReadBatchSource + Send)> {
        Some(self)
    }
    fn rewind(&mut self) -> io::Result<()> {
        self.readers = None;
        self.next_lane = 0;
        Ok(())
    }
    fn next_batch(
        &mut self,
        max_reads: usize,
        params: &StarParams,
        out: &mut Vec<EncodedRead>,
    ) -> io::Result<usize> {
        out.clear();
        while out.len() < max_reads {
            if self.readers.is_none() {
                let Some((cdna, barcode)) = self.lanes.get(self.next_lane) else {
                    break;
                };
                self.readers = Some((FastxStream::open(cdna)?, FastxStream::open(barcode)?));
                self.next_lane += 1;
            }
            let (cdna, barcode) = self.readers.as_mut().unwrap();
            match (cdna.next_record(true)?, barcode.next_record(true)?) {
                (None, None) => self.readers = None,
                (Some(cdna), Some(barcode)) => {
                    let (name, filter) =
                        parse_read_header(&cdna.header, &params.read_name_separator_char);
                    if !cdna.is_fastq
                        || !barcode.is_fastq
                        || barcode.seq.len() != 28
                        || name
                            != parse_read_header(&barcode.header, &params.read_name_separator_char)
                                .0
                    {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "expected matching FASTQ names and a 28-base barcode read",
                        ));
                    }
                    let mut read =
                        EncodedRead::encode(name.to_vec(), filter, true, cdna.seq, cdna.qual, None, params);
                    read.solo_barcode = Some((barcode.seq, barcode.qual));
                    out.push(read);
                }
                _ => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "unequal cDNA and barcode lane lengths",
                    ));
                }
            }
        }
        Ok(out.len())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_read_header_strips_slash_and_qc() {
        let (n, f) = parse_read_header(b"@ERR188140.1/1 1:N:0:ATCACG", b"/");
        assert_eq!(n, b"ERR188140.1");
        assert_eq!(f, b'N');

        let (n2, f2) = parse_read_header(b"@READ_42 1:Y:0:ATCACG", b"/");
        assert_eq!(n2, b"READ_42");
        assert_eq!(f2, b'Y');
    }
}
