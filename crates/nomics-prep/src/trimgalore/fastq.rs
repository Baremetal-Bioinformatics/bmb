//! Compact FASTQ slab representation, streaming gzip/plain reader, RFC 1952
//! gzip member compression, and Trim Galore output naming helpers.

use std::fs::File;
use std::io::{self, Read};
use std::path::{Path, PathBuf};

use nomics_io::crc32::crc32;
use nomics_io::deflate::FastDeflater;
use nomics_io::gzip::GzReader;

/// Byte offsets of a single FASTQ record inside a [`RecordSlab`]'s contiguous buffer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RecordSpan {
    pub id_start: usize,
    pub id_end: usize,
    pub seq_start: usize,
    pub seq_end: usize,
    pub qual_start: usize,
    pub qual_end: usize,
}

/// A contiguous byte arena holding a batch of FASTQ records (`id`, `seq`, `qual`).
///
/// Storing a batch of 4,096 records in one flat `Vec<u8>` eliminates ~12,288
/// per-record heap allocations per batch per mate (~120M allocs on 20M pairs).
#[derive(Debug, Default, Clone)]
pub struct RecordSlab {
    pub data: Vec<u8>,
    pub spans: Vec<RecordSpan>,
}

impl RecordSlab {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_capacity(records: usize, bytes: usize) -> Self {
        Self {
            data: Vec::with_capacity(bytes),
            spans: Vec::with_capacity(records),
        }
    }

    pub fn clear(&mut self) {
        self.data.clear();
        self.spans.clear();
    }

    pub fn len(&self) -> usize {
        self.spans.len()
    }

    pub fn is_empty(&self) -> bool {
        self.spans.is_empty()
    }

    #[inline]
    pub fn push(&mut self, id: &[u8], seq: &[u8], qual: &[u8]) {
        let id_start = self.data.len();
        self.data.extend_from_slice(id);
        let id_end = self.data.len();
        let seq_start = id_end;
        self.data.extend_from_slice(seq);
        let seq_end = self.data.len();
        let qual_start = seq_end;
        self.data.extend_from_slice(qual);
        let qual_end = self.data.len();
        self.spans.push(RecordSpan {
            id_start,
            id_end,
            seq_start,
            seq_end,
            qual_start,
            qual_end,
        });
    }

    #[inline]
    pub fn get(&self, index: usize) -> (&[u8], &[u8], &[u8]) {
        let s = self.spans[index];
        (
            &self.data[s.id_start..s.id_end],
            &self.data[s.seq_start..s.seq_end],
            &self.data[s.qual_start..s.qual_end],
        )
    }

    pub fn iter(&self) -> impl Iterator<Item = (&[u8], &[u8], &[u8])> {
        self.spans.iter().map(|s| {
            (
                &self.data[s.id_start..s.id_end],
                &self.data[s.seq_start..s.seq_end],
                &self.data[s.qual_start..s.qual_end],
            )
        })
    }

    /// Format all records in this slab into standard 4-line Unix-LF FASTQ bytes.
    /// Line 3 is always bare `+\n`, matching Trim Galore 2.3.0.
    pub fn format_fastq(&self, out: &mut Vec<u8>) {
        out.reserve(self.data.len() + self.spans.len() * 5);
        for (id, seq, qual) in self.iter() {
            append_fastq_record(out, id, seq, qual);
        }
    }
}

/// Append a single FASTQ record in Trim Galore 2.3.0 canonical layout (`id\nseq\n+\nqual\n`).
#[inline]
pub fn append_fastq_record(out: &mut Vec<u8>, id: &[u8], seq: &[u8], qual: &[u8]) {
    out.extend_from_slice(id);
    out.push(b'\n');
    out.extend_from_slice(seq);
    out.push(b'\n');
    out.extend_from_slice(b"+\n");
    out.extend_from_slice(qual);
    out.push(b'\n');
}

/// Reusable mutable FASTQ record workspace held per worker thread.
#[derive(Debug, Default, Clone)]
pub struct MutableRecord {
    pub id: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

impl MutableRecord {
    pub fn new() -> Self {
        Self {
            id: Vec::with_capacity(128),
            seq: Vec::with_capacity(256),
            qual: Vec::with_capacity(256),
        }
    }

    #[inline]
    pub fn set_from(&mut self, id: &[u8], seq: &[u8], qual: &[u8]) {
        self.id.clear();
        self.id.extend_from_slice(id);
        self.seq.clear();
        self.seq.extend_from_slice(seq);
        self.qual.clear();
        self.qual.extend_from_slice(qual);
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.seq.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }

    /// Truncate sequence and quality to `new_len` bases from the 5' end.
    #[inline]
    pub fn truncate(&mut self, new_len: usize) {
        if new_len < self.seq.len() {
            self.seq.truncate(new_len);
            self.qual.truncate(new_len);
        }
    }

    /// Remove `n` bases from the 5' (left) end if `n > 0 && len > n` (strict `>`).
    /// When `capture_clipped` is true, appends clipped bytes to `clipped_out`.
    /// Returns true if clipping was applied.
    #[inline]
    pub fn clip_5prime(&mut self, n: usize, clipped_out: Option<&mut Vec<u8>>) -> bool {
        if n > 0 && self.seq.len() > n {
            if let Some(out) = clipped_out {
                out.clear();
                out.extend_from_slice(&self.seq[..n]);
            }
            self.seq.copy_within(n.., 0);
            self.seq.truncate(self.seq.len() - n);
            self.qual.copy_within(n.., 0);
            self.qual.truncate(self.qual.len() - n);
            true
        } else {
            false
        }
    }

    /// Remove `n` bases from the 3' (right) end if `n > 0 && len > n` (strict `>`).
    /// When `capture_clipped` is true, writes clipped bytes into `clipped_out`.
    /// Returns true if clipping was applied.
    #[inline]
    pub fn clip_3prime(&mut self, n: usize, clipped_out: Option<&mut Vec<u8>>) -> bool {
        if n > 0 && self.seq.len() > n {
            let trim_to = self.seq.len() - n;
            if let Some(out) = clipped_out {
                out.clear();
                out.extend_from_slice(&self.seq[trim_to..]);
            }
            self.seq.truncate(trim_to);
            self.qual.truncate(trim_to);
            true
        } else {
            false
        }
    }

    /// Count `N` and `n` bases in the sequence.
    #[inline]
    pub fn n_count(&self) -> usize {
        self.seq.iter().filter(|&&b| b == b'N' || b == b'n').count()
    }

    /// Trim leading and trailing `N`/`n` bases from both ends (`--trim-n`).
    pub fn trim_ns(&mut self) {
        let len = self.seq.len();
        let start = self
            .seq
            .iter()
            .position(|&b| b != b'N' && b != b'n')
            .unwrap_or(len);
        let end = self
            .seq
            .iter()
            .rposition(|&b| b != b'N' && b != b'n')
            .map(|p| p + 1)
            .unwrap_or(0);
        if start > 0 || end < len {
            let end = end.max(start);
            let new_len = end - start;
            if start > 0 {
                self.seq.copy_within(start..end, 0);
                self.qual.copy_within(start..end, 0);
            }
            self.seq.truncate(new_len);
            self.qual.truncate(new_len);
        }
    }

    /// Append a suffix (e.g. `:clip5:<seq>`) to the read ID for `--rename`.
    /// Strips trailing ASCII whitespace from `id` and inserts before the first `\t` if present.
    pub fn append_to_id(&mut self, tag: &[u8], clipped: &[u8]) {
        while self
            .id
            .last()
            .is_some_and(|b| b.is_ascii_whitespace())
        {
            self.id.pop();
        }
        if let Some(tab_pos) = self.id.iter().position(|&b| b == b'\t') {
            let ins_len = tag.len() + clipped.len();
            let old_len = self.id.len();
            self.id.resize(old_len + ins_len, 0);
            self.id.copy_within(tab_pos..old_len, tab_pos + ins_len);
            self.id[tab_pos..tab_pos + tag.len()].copy_from_slice(tag);
            self.id[tab_pos + tag.len()..tab_pos + ins_len].copy_from_slice(clipped);
        } else {
            self.id.extend_from_slice(tag);
            self.id.extend_from_slice(clipped);
        }
    }
}

/// Fast buffered streaming FASTQ reader supporting gzip and plain files.
///
/// Scans lines directly out of a 1 MiB byte buffer with zero per-record heap
/// allocations, copying trimmed fields directly into a caller-provided buffer
/// or [`RecordSlab`].
pub struct FastqReader<R: Read> {
    inner: R,
    buf: Vec<u8>,
    pos: usize,
    filled: usize,
    eof: bool,
    scratch: [Vec<u8>; 4],
}

enum InputStream {
    Gzip(GzReader),
    Plain(File),
}

impl Read for InputStream {
    #[inline]
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self {
            InputStream::Gzip(r) => r.read(buf),
            InputStream::Plain(f) => f.read(buf),
        }
    }
}

/// Open a FASTQ file (auto-detecting gzip via magic bytes `0x1f 0x8b`).
pub(crate) fn open_fastq_reader(path: &Path) -> io::Result<FastqReader<Box<dyn Read + Send>>> {
    let mut file = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = file.read(&mut magic)?;
    drop(file);

    let stream: Box<dyn Read + Send> = if n == 2 && magic == [0x1f, 0x8b] {
        Box::new(InputStream::Gzip(GzReader::open(path)?))
    } else {
        Box::new(InputStream::Plain(File::open(path)?))
    };
    Ok(FastqReader::new(stream))
}

impl<R: Read> FastqReader<R> {
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            buf: vec![0u8; 1 << 20],
            pos: 0,
            filled: 0,
            eof: false,
            scratch: Default::default(),
        }
    }

    #[inline]
    fn refill(&mut self) -> io::Result<usize> {
        if self.pos < self.filled {
            let rem = self.filled - self.pos;
            self.buf.copy_within(self.pos..self.filled, 0);
            self.pos = 0;
            self.filled = rem;
        } else {
            self.pos = 0;
            self.filled = 0;
        }
        let n = self.inner.read(&mut self.buf[self.filled..])?;
        if n == 0 {
            self.eof = true;
        } else {
            self.filled += n;
        }
        Ok(n)
    }

    /// Read one line (excluding trailing `\r\n` or `\n`) into `dst`.
    /// Returns `Ok(false)` at clean EOF before any bytes were read.
    #[inline]
    fn read_line_into(&mut self, dst: &mut Vec<u8>) -> io::Result<bool> {
        dst.clear();
        loop {
            let avail = &self.buf[self.pos..self.filled];
            if let Some(nl) = avail.iter().position(|&b| b == b'\n') {
                let mut end = nl;
                if end > 0 && avail[end - 1] == b'\r' {
                    end -= 1;
                } else if end == 0 && dst.last() == Some(&b'\r') {
                    dst.pop();
                }
                dst.extend_from_slice(&avail[..end]);
                self.pos += nl + 1;
                return Ok(true);
            }
            if !avail.is_empty() {
                dst.extend_from_slice(avail);
                self.pos = self.filled;
            }
            if self.eof || self.refill()? == 0 {
                if dst.is_empty() {
                    return Ok(false);
                }
                if dst.last() == Some(&b'\r') {
                    dst.pop();
                }
                return Ok(true);
            }
        }
    }

    /// Read the next FASTQ record directly into `slab`.
    /// Returns `Ok(true)` if a record was pushed, `Ok(false)` at clean EOF.
    pub fn read_next_into_slab(&mut self, slab: &mut RecordSlab) -> io::Result<bool> {
        // Fast path: if all 4 lines are already inside `self.buf[self.pos..self.filled]`,
        // avoid touching `self.scratch` entirely.
        if let Some((id_r, seq_r, plus_r, qual_r, next_pos)) =
            try_parse_4_lines(&self.buf[self.pos..self.filled])
        {
            let base = self.pos;
            let id = strip_cr(&self.buf[base + id_r.0..base + id_r.1]);
            let seq = strip_cr(&self.buf[base + seq_r.0..base + seq_r.1]);
            let plus = strip_cr(&self.buf[base + plus_r.0..base + plus_r.1]);
            let qual = strip_cr(&self.buf[base + qual_r.0..base + qual_r.1]);
            validate_record(id, seq, plus, qual)?;
            slab.push(id, seq, qual);
            self.pos = base + next_pos;
            return Ok(true);
        }

        // Slow path (buffer boundary or EOF without trailing newline).
        let mut s0 = std::mem::take(&mut self.scratch[0]);
        let mut s1 = std::mem::take(&mut self.scratch[1]);
        let mut s2 = std::mem::take(&mut self.scratch[2]);
        let mut s3 = std::mem::take(&mut self.scratch[3]);
        let res = (|| -> io::Result<bool> {
            if !self.read_line_into(&mut s0)? {
                return Ok(false);
            }
            if !self.read_line_into(&mut s1)?
                || !self.read_line_into(&mut s2)?
                || !self.read_line_into(&mut s3)?
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "truncated FASTQ record",
                ));
            }
            validate_record(&s0, &s1, &s2, &s3)?;
            slab.push(&s0, &s1, &s3);
            Ok(true)
        })();
        self.scratch[0] = s0;
        self.scratch[1] = s1;
        self.scratch[2] = s2;
        self.scratch[3] = s3;
        res
    }

    /// Read the next FASTQ record and invoke `f(seq)` with its sequence bytes.
    /// Used by auto-detection so it allocates zero per-read memory.
    pub fn next_seq<F: FnMut(&[u8])>(&mut self, mut f: F) -> io::Result<bool> {
        if let Some((id_r, seq_r, plus_r, qual_r, next_pos)) =
            try_parse_4_lines(&self.buf[self.pos..self.filled])
        {
            let base = self.pos;
            let id = strip_cr(&self.buf[base + id_r.0..base + id_r.1]);
            let seq = strip_cr(&self.buf[base + seq_r.0..base + seq_r.1]);
            let plus = strip_cr(&self.buf[base + plus_r.0..base + plus_r.1]);
            let qual = strip_cr(&self.buf[base + qual_r.0..base + qual_r.1]);
            validate_record(id, seq, plus, qual)?;
            f(seq);
            self.pos = base + next_pos;
            return Ok(true);
        }

        let mut s0 = std::mem::take(&mut self.scratch[0]);
        let mut s1 = std::mem::take(&mut self.scratch[1]);
        let mut s2 = std::mem::take(&mut self.scratch[2]);
        let mut s3 = std::mem::take(&mut self.scratch[3]);
        let res = (|| -> io::Result<bool> {
            if !self.read_line_into(&mut s0)? {
                return Ok(false);
            }
            if !self.read_line_into(&mut s1)?
                || !self.read_line_into(&mut s2)?
                || !self.read_line_into(&mut s3)?
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "truncated FASTQ record",
                ));
            }
            validate_record(&s0, &s1, &s2, &s3)?;
            f(&s1);
            Ok(true)
        })();
        self.scratch[0] = s0;
        self.scratch[1] = s1;
        self.scratch[2] = s2;
        self.scratch[3] = s3;
        res
    }
}

#[inline]
fn strip_cr(s: &[u8]) -> &[u8] {
    s.strip_suffix(b"\r").unwrap_or(s)
}

#[inline]
#[allow(clippy::type_complexity)]
fn try_parse_4_lines(
    buf: &[u8],
) -> Option<((usize, usize), (usize, usize), (usize, usize), (usize, usize), usize)> {
    let n1 = buf.iter().position(|&b| b == b'\n')?;
    let s1 = n1 + 1;
    let n2 = s1 + buf[s1..].iter().position(|&b| b == b'\n')?;
    let s2 = n2 + 1;
    let n3 = s2 + buf[s2..].iter().position(|&b| b == b'\n')?;
    let s3 = n3 + 1;
    let n4 = s3 + buf[s3..].iter().position(|&b| b == b'\n')?;
    Some(((0, n1), (s1, n2), (s2, n3), (s3, n4), n4 + 1))
}

#[inline]
fn validate_record(id: &[u8], seq: &[u8], plus: &[u8], qual: &[u8]) -> io::Result<()> {
    if id.first() != Some(&b'@') || plus.first() != Some(&b'+') {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("malformed FASTQ record {:?}", String::from_utf8_lossy(id)),
        ));
    }
    if seq.len() != qual.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "FASTQ record {:?}: sequence length ({}) != quality length ({})",
                String::from_utf8_lossy(id),
                seq.len(),
                qual.len()
            ),
        ));
    }
    Ok(())
}

/// Compress `input` into a single valid RFC 1952 gzip member appended to `out`.
pub fn compress_gzip_member(deflater: &mut FastDeflater, input: &[u8], out: &mut Vec<u8>) {
    // 10-byte RFC 1952 header: ID1, ID2, CM=8 (DEFLATE), FLG=0, MTIME=0, XFL=4 (fast), OS=255.
    out.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0x04, 0xff]);
    deflater.compress(input, out);
    let c = crc32(input);
    let isize = input.len() as u32;
    out.extend_from_slice(&c.to_le_bytes());
    out.extend_from_slice(&isize.to_le_bytes());
}

/// A valid empty RFC 1952 gzip member (for empty output files).
pub const EMPTY_GZIP_MEMBER: [u8; 20] = [
    0x1f, 0x8b, 0x08, 0x00, 0x00, 0x00, 0x00, 0x00, 0x04, 0xff, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00,
];

// ── Output naming helpers (matching Trim Galore 2.3.0 `src/io.rs`) ──────────

/// Returns `true` iff `path` ends with `.gz`.
pub fn is_gzipped(path: &Path) -> bool {
    path.extension().is_some_and(|ext| ext == "gz")
}

/// Strip FASTQ extensions in Trim Galore's exact order of specificity:
/// `.fastq.gz`, `.fq.gz`, `.fastq`, `.fq`, else strip `.gz` then `file_stem()`.
pub fn strip_fastq_extensions(path: &Path) -> String {
    let name = path
        .file_name()
        .unwrap_or_default()
        .to_string_lossy()
        .to_string();

    for ext in &[".fastq.gz", ".fq.gz", ".fastq", ".fq"] {
        if let Some(stem) = name.strip_suffix(ext) {
            return stem.to_string();
        }
    }

    let name = name.strip_suffix(".gz").unwrap_or(&name);
    Path::new(name)
        .file_stem()
        .unwrap_or_default()
        .to_string_lossy()
        .to_string()
}

/// Generate validated paired-end output filenames: `(val_1, val_2)`.
pub fn paired_end_output_names(
    input_r1: &Path,
    input_r2: &Path,
    output_dir: Option<&Path>,
    basename: Option<&str>,
    gzip: bool,
) -> (PathBuf, PathBuf) {
    let ext = if gzip { ".fq.gz" } else { ".fq" };
    let (stem1, stem2) = match basename {
        Some(b) => (b.to_string(), b.to_string()),
        None => (
            strip_fastq_extensions(input_r1),
            strip_fastq_extensions(input_r2),
        ),
    };
    let dir = output_dir
        .map(Path::to_path_buf)
        .unwrap_or_else(|| input_r1.parent().unwrap_or(Path::new(".")).to_path_buf());
    (
        dir.join(format!("{stem1}_val_1{ext}")),
        dir.join(format!("{stem2}_val_2{ext}")),
    )
}

/// Generate unpaired rescue output filenames: `(unpaired_1, unpaired_2)`.
pub fn unpaired_output_names(
    input_r1: &Path,
    input_r2: &Path,
    output_dir: Option<&Path>,
    basename: Option<&str>,
    gzip: bool,
) -> (PathBuf, PathBuf) {
    let ext = if gzip { ".fq.gz" } else { ".fq" };
    let (stem1, stem2) = match basename {
        Some(b) => (b.to_string(), b.to_string()),
        None => (
            strip_fastq_extensions(input_r1),
            strip_fastq_extensions(input_r2),
        ),
    };
    let dir = output_dir
        .map(Path::to_path_buf)
        .unwrap_or_else(|| input_r1.parent().unwrap_or(Path::new(".")).to_path_buf());
    (
        dir.join(format!("{stem1}_unpaired_1{ext}")),
        dir.join(format!("{stem2}_unpaired_2{ext}")),
    )
}

/// Generate text trimming report filename: `<input_basename>_trimming_report.txt`.
pub fn report_name(input: &Path, output_dir: Option<&Path>) -> PathBuf {
    let input_name = input
        .file_name()
        .unwrap_or_default()
        .to_string_lossy()
        .to_string();
    let filename = format!("{input_name}_trimming_report.txt");
    match output_dir {
        Some(dir) => dir.join(filename),
        None => input.parent().unwrap_or(Path::new(".")).join(filename),
    }
}

/// Generate JSON trimming report filename: `<input_basename>_trimming_report.json`.
pub fn json_report_name(input: &Path, output_dir: Option<&Path>) -> PathBuf {
    let input_name = input
        .file_name()
        .unwrap_or_default()
        .to_string_lossy()
        .to_string();
    let filename = format!("{input_name}_trimming_report.json");
    match output_dir {
        Some(dir) => dir.join(filename),
        None => input.parent().unwrap_or(Path::new(".")).join(filename),
    }
}
