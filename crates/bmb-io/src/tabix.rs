//! Tabix (`.tbi`) index and point queries over a BGZF-compressed, sorted,
//! tab-delimited file (htslib's TBI layout: binning index plus 16 kb linear
//! index). Used for dbSNP lookups, which only ever ask "which records start
//! at this position".

use std::fs::File;
use std::io::{self, BufReader, Read};
use std::os::unix::fs::FileExt;
use std::path::Path;

use crate::bgzf::{BgzfError, decode_block, read_raw_block};

fn bgzf_err(e: BgzfError) -> io::Error {
    match e {
        BgzfError::Io(err) => err,
        BgzfError::Truncated { .. } => {
            io::Error::new(io::ErrorKind::UnexpectedEof, format!("{e:?}"))
        }
        other => io::Error::new(io::ErrorKind::InvalidData, format!("{other:?}")),
    }
}

fn invalid(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.to_string())
}

/// Decompress a whole BGZF file into memory.
fn read_bgzf(path: &Path) -> io::Result<Vec<u8>> {
    let mut r = BufReader::new(File::open(path)?);
    let (mut raw, mut out, mut coffset) = (Vec::new(), Vec::new(), 0u64);
    while read_raw_block(&mut r, &mut raw, coffset).map_err(bgzf_err)? {
        decode_block(&raw, coffset, &mut out).map_err(bgzf_err)?;
        coffset += raw.len() as u64;
    }
    Ok(out)
}

struct RefIndex {
    /// (bin, chunks as virtual-offset pairs)
    bins: Vec<(u32, Vec<(u64, u64)>)>,
    linear: Vec<u64>,
}

pub struct Tabix {
    names: Vec<Vec<u8>>,
    refs: Vec<RefIndex>,
    /// 0-based column of the sequence name and start position.
    col_seq: usize,
    col_beg: usize,
    meta: u8,
    /// Read with `read_at`, so queries take `&self` and run concurrently.
    file: File,
}

/// `Read` over a shared file at a private offset.
struct At<'a> {
    file: &'a File,
    pos: u64,
}

impl Read for At<'_> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.file.read_at(buf, self.pos)?;
        self.pos += n as u64;
        Ok(n)
    }
}

struct Cursor<'a> {
    b: &'a [u8],
    at: usize,
}

impl Cursor<'_> {
    fn take(&mut self, n: usize) -> io::Result<&[u8]> {
        let s = self
            .b
            .get(self.at..self.at + n)
            .ok_or_else(|| invalid("truncated tabix index"))?;
        self.at += n;
        Ok(s)
    }
    fn i32(&mut self) -> io::Result<i32> {
        Ok(i32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn u32(&mut self) -> io::Result<u32> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn u64(&mut self) -> io::Result<u64> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
}

/// Bins that may hold records overlapping the 0-based half-open `[beg, end)`.
fn reg2bins(beg: u64, end: u64) -> Vec<u32> {
    let end = end - 1;
    let mut bins = vec![0];
    for (shift, offset) in [(26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)] {
        bins.extend((offset + (beg >> shift))..=(offset + (end >> shift)));
    }
    bins.into_iter().map(|b| b as u32).collect()
}

impl Tabix {
    /// VCF records overlapping 1-based closed `[beg, end]`, in file order.
    /// REF length and INFO/END determine the span. Unlike start-only queries,
    /// this includes earlier indels/SVs that can mask a SNP in FeatureContext.
    pub fn vcf_lines_overlapping(
        &self,
        contig: &[u8],
        beg: u64,
        end: u64,
    ) -> io::Result<Vec<Vec<u8>>> {
        if beg == 0 || end < beg || end > 1 << 29 {
            return Err(invalid("invalid tabix VCF interval"));
        }
        let Some(tid) = self.names.iter().position(|n| n == contig) else {
            return Ok(Vec::new());
        };
        let wanted = reg2bins(beg - 1, end);
        let mut chunks: Vec<_> = self.refs[tid]
            .bins
            .iter()
            .filter(|(b, _)| wanted.contains(b))
            .flat_map(|(_, cs)| cs.iter().copied())
            .collect();
        chunks.sort_unstable();
        let mut merged: Vec<(u64, u64)> = Vec::new();
        for (b, e) in chunks {
            if let Some(last) = merged.last_mut().filter(|last| b <= last.1) {
                last.1 = last.1.max(e);
            } else {
                merged.push((b, e));
            }
        }
        let mut out = Vec::new();
        for (b, e) in merged {
            for line in self.read_range_exclusive(b, e)?.split(|&b| b == b'\n') {
                if line.is_empty() || line[0] == self.meta {
                    continue;
                }
                let record = crate::vcf::parse_line(line)?;
                if record.chrom != contig {
                    continue;
                }
                if record.pos > end {
                    break;
                }
                let mut stop = record.pos + record.ref_allele.len() as u64 - 1;
                for field in record.info.split(|&b| b == b';') {
                    if let Some(value) = field.strip_prefix(b"END=") {
                        stop = std::str::from_utf8(value)
                            .ok()
                            .and_then(|s| s.parse().ok())
                            .ok_or_else(|| invalid("invalid VCF END"))?;
                    }
                }
                if stop >= beg {
                    out.push(line.to_vec());
                }
            }
        }
        Ok(out)
    }

    /// Sequence names present in the tabix index, in index order.
    pub fn contig_names(&self) -> &[Vec<u8>] {
        &self.names
    }

    /// Stream every non-comment data line belonging to `contig` in file order by
    /// merging all non-metadata tabix chunks for `contig` and decoding BGZF blocks
    /// incrementally. Returns `Ok(true)` if `contig` exists in the index, `Ok(false)`
    /// otherwise.
    pub fn for_each_contig_line<F>(&self, contig: &[u8], mut f: F) -> io::Result<bool>
    where
        F: FnMut(&[u8]) -> io::Result<()>,
    {
        const TABIX_META_BIN: u32 = 37450;
        let Some(tid) = self.names.iter().position(|n| n == contig) else {
            return Ok(false);
        };
        let mut chunks: Vec<(u64, u64)> = Vec::new();
        for (bin, cs) in &self.refs[tid].bins {
            if *bin >= TABIX_META_BIN {
                continue;
            }
            for &(b, e) in cs {
                if b > e {
                    return Err(invalid("invalid TBI chunk: start virtual offset exceeds end"));
                }
                if b < e {
                    chunks.push((b, e));
                }
            }
        }
        if chunks.is_empty() {
            return Ok(true);
        }
        chunks.sort_unstable();
        let mut merged: Vec<(u64, u64)> = Vec::new();
        for (b, e) in chunks {
            if let Some(last) = merged.last_mut().filter(|last| b <= last.1) {
                last.1 = last.1.max(e);
            } else {
                merged.push((b, e));
            }
        }
        let mut raw = Vec::new();
        let mut block = Vec::new();
        let mut carry = Vec::new();
        for (beg, end) in merged {
            carry.clear();
            let beg_coff = beg >> 16;
            let beg_uoff = (beg & 0xffff) as usize;
            let end_coff = end >> 16;
            let end_uoff = (end & 0xffff) as usize;
            let mut coff = beg_coff;
            let mut file = BufReader::new(At {
                file: &self.file,
                pos: coff,
            });
            loop {
                if coff == end_coff && end_uoff == 0 {
                    break;
                }
                if coff > end_coff {
                    return Err(invalid("TBI chunk end does not align with BGZF block boundary"));
                }
                if !read_raw_block(&mut file, &mut raw, coff).map_err(bgzf_err)? {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated BGZF stream before end of TBI chunk",
                    ));
                }
                block.clear();
                decode_block(&raw, coff, &mut block).map_err(bgzf_err)?;
                let start = if coff == beg_coff { beg_uoff } else { 0 };
                let stop = if coff == end_coff {
                    if end_uoff > block.len() {
                        return Err(io::Error::new(
                            io::ErrorKind::UnexpectedEof,
                            "truncated BGZF block before end of TBI chunk",
                        ));
                    }
                    end_uoff
                } else {
                    block.len()
                };
                if start > stop || start > block.len() {
                    return Err(invalid("invalid TBI chunk virtual offset"));
                }
                let mut rest = &block[start..stop];
                if !carry.is_empty() {
                    if let Some(nl) = rest.iter().position(|&b| b == b'\n') {
                        carry.extend_from_slice(&rest[..nl]);
                        self.emit_contig_line(&carry, contig, &mut f)?;
                        carry.clear();
                        rest = &rest[nl + 1..];
                    } else {
                        carry.extend_from_slice(rest);
                        if coff == end_coff {
                            break;
                        }
                        coff += raw.len() as u64;
                        continue;
                    }
                }
                if let Some(last_nl) = rest.iter().rposition(|&b| b == b'\n') {
                    for line in rest[..last_nl].split(|&b| b == b'\n') {
                        self.emit_contig_line(line, contig, &mut f)?;
                    }
                    carry.extend_from_slice(&rest[last_nl + 1..]);
                } else {
                    carry.extend_from_slice(rest);
                }
                if coff == end_coff {
                    break;
                }
                coff += raw.len() as u64;
            }
            if !carry.is_empty() {
                self.emit_contig_line(&carry, contig, &mut f)?;
                carry.clear();
            }
        }
        Ok(true)
    }

    fn emit_contig_line<F>(&self, line: &[u8], contig: &[u8], f: &mut F) -> io::Result<()>
    where
        F: FnMut(&[u8]) -> io::Result<()>,
    {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if line.is_empty() || line[0] == self.meta {
            return Ok(());
        }
        let seq = line.split(|&b| b == b'\t').nth(self.col_seq);
        if seq == Some(contig) {
            f(line)?;
        }
        Ok(())
    }

    /// Open `data` with its index at `data` + `.tbi`.
    pub fn open(data: &Path) -> io::Result<Self> {
        let mut tbi = data.as_os_str().to_owned();
        tbi.push(".tbi");
        let idx = read_bgzf(Path::new(&tbi))?;
        let mut c = Cursor { b: &idx, at: 0 };
        if c.take(4)? != b"TBI\x01" {
            return Err(invalid("not a tabix index"));
        }
        let n_ref = c.i32()? as usize;
        let _format = c.i32()?;
        let col_seq = c.i32()? as usize - 1;
        let col_beg = c.i32()? as usize - 1;
        let _col_end = c.i32()?;
        let meta = c.i32()? as u8;
        let _skip = c.i32()?;
        let l_nm = c.i32()? as usize;
        let names = c
            .take(l_nm)?
            .split(|&b| b == 0)
            .filter(|n| !n.is_empty())
            .map(<[u8]>::to_vec)
            .collect::<Vec<_>>();
        let mut refs = Vec::with_capacity(n_ref);
        for _ in 0..n_ref {
            let n_bin = c.i32()? as usize;
            let mut bins = Vec::with_capacity(n_bin);
            for _ in 0..n_bin {
                let bin = c.u32()?;
                let n_chunk = c.i32()? as usize;
                let chunks = (0..n_chunk)
                    .map(|_| Ok((c.u64()?, c.u64()?)))
                    .collect::<io::Result<Vec<_>>>()?;
                bins.push((bin, chunks));
            }
            bins.sort_unstable_by_key(|(b, _)| *b);
            if bins.windows(2).any(|w| w[0].0 == w[1].0) {
                return Err(invalid("duplicate TBI bin id"));
            }
            let n_intv = c.i32()? as usize;
            let linear = (0..n_intv).map(|_| c.u64()).collect::<io::Result<_>>()?;
            refs.push(RefIndex { bins, linear });
        }
        if names.len() != n_ref {
            return Err(invalid("tabix name count mismatch"));
        }
        Ok(Self {
            names,
            refs,
            col_seq,
            col_beg,
            meta,
            file: File::open(data)?,
        })
    }

    /// Stream every non-comment data line belonging to `contig` whose 1-based
    /// start position matches any entry in `sorted_positions` (non-decreasing,
    /// each in `1..=(1 << 29)`), in file order without duplicates.
    ///
    /// Groups queries by 16 kb tabix linear-index window, merges overlapping
    /// bin chunks, caches the most recently decoded BGZF block across windows,
    /// and returns `UnexpectedEof` on truncated BGZF streams or `InvalidData`
    /// on corrupt chunk bounds / malformed lines. Returns `Ok(true)` if
    /// `contig` exists in the index, `Ok(false)` otherwise.
    pub fn for_each_line_at_sorted_positions<F>(
        &self,
        contig: &[u8],
        sorted_positions: &[u64],
        mut f: F,
    ) -> io::Result<bool>
    where
        F: FnMut(&[u8]) -> io::Result<()>,
    {
        const TABIX_META_BIN: u32 = 37450;
        let mut prev = 0u64;
        for &pos in sorted_positions {
            if pos == 0 || pos > (1 << 29) {
                return Err(invalid("invalid tabix position"));
            }
            if pos < prev {
                return Err(invalid("tabix query positions must be sorted ascending"));
            }
            prev = pos;
        }
        let Some(tid) = self.names.iter().position(|n| n == contig) else {
            return Ok(false);
        };
        if sorted_positions.is_empty() {
            return Ok(true);
        }

        let r = &self.refs[tid];
        let max_col = self.col_seq.max(self.col_beg);
        let mut raw = Vec::new();
        let mut probe_block = Vec::new();
        let mut carry = Vec::new();
        let mut cache_coff: Option<u64> = None;
        let mut cache_next_coff: u64 = 0;
        let mut cache_block: Vec<u8> = Vec::new();
        let mut group: Vec<u64> = Vec::new();
        let mut chunks: Vec<(u64, u64)> = Vec::new();
        let mut merged: Vec<(u64, u64)> = Vec::new();

        let mut idx = 0usize;
        while idx < sorted_positions.len() {
            let win = (sorted_positions[idx] - 1) >> 14;
            group.clear();
            while idx < sorted_positions.len() && ((sorted_positions[idx] - 1) >> 14) == win {
                let p = sorted_positions[idx];
                if group.last().copied() != Some(p) {
                    group.push(p);
                }
                idx += 1;
            }

            let min_off = r
                .linear
                .get(win as usize)
                .or(r.linear.last())
                .copied()
                .unwrap_or(0);
            let wanted = reg2bins(group[0] - 1, group[0]);
            chunks.clear();
            for bin in wanted {
                if bin >= TABIX_META_BIN {
                    continue;
                }
                if let Ok(bi) = r.bins.binary_search_by_key(&bin, |(b, _)| *b) {
                    for &(b, e) in &r.bins[bi].1 {
                        if b > e {
                            return Err(invalid(
                                "invalid TBI chunk: start virtual offset exceeds end",
                            ));
                        }
                        if b == e || e <= min_off {
                            continue;
                        }
                        chunks.push((b.max(min_off), e));
                    }
                }
            }
            if chunks.is_empty() {
                continue;
            }
            chunks.sort_unstable();
            merged.clear();
            for &(b, e) in &chunks {
                if let Some(last) = merged.last_mut().filter(|last| b <= last.1) {
                    last.1 = last.1.max(e);
                } else {
                    merged.push((b, e));
                }
            }

            let mut qi = 0usize;
            let mut done = false;
            let mut handle_line = |line: &[u8], qi: &mut usize, done: &mut bool| -> io::Result<()> {
                let line = line.strip_suffix(b"\r").unwrap_or(line);
                if line.is_empty() || line[0] == self.meta {
                    return Ok(());
                }
                let mut seq: Option<&[u8]> = None;
                let mut beg_col: Option<&[u8]> = None;
                for (ci, field) in line.split(|&b| b == b'\t').enumerate() {
                    if ci == self.col_seq {
                        seq = Some(field);
                    }
                    if ci == self.col_beg {
                        beg_col = Some(field);
                    }
                    if ci >= max_col {
                        break;
                    }
                }
                let (Some(seq), Some(beg_col)) = (seq, beg_col) else {
                    return Err(invalid("short tabix data line"));
                };
                if seq != contig {
                    return Ok(());
                }
                let start: u64 = std::str::from_utf8(beg_col)
                    .ok()
                    .and_then(|s| s.parse().ok())
                    .ok_or_else(|| invalid("bad start column"))?;
                while *qi < group.len() && group[*qi] < start {
                    *qi += 1;
                }
                if *qi >= group.len() {
                    *done = true;
                    return Ok(());
                }
                if group[*qi] == start {
                    f(line)?;
                }
                Ok(())
            };

            for &(beg, end) in &merged {
                if done {
                    break;
                }
                carry.clear();
                let beg_coff = beg >> 16;
                let beg_uoff = (beg & 0xffff) as usize;
                let end_coff = end >> 16;
                let end_uoff = (end & 0xffff) as usize;
                let mut coff = beg_coff;
                loop {
                    if coff == end_coff && end_uoff == 0 {
                        break;
                    }
                    if coff > end_coff {
                        return Err(invalid(
                            "TBI chunk end does not align with BGZF block boundary",
                        ));
                    }
                    if cache_coff != Some(coff) {
                        let mut reader = BufReader::with_capacity(
                            16 * 1024,
                            At {
                                file: &self.file,
                                pos: coff,
                            },
                        );
                        if !read_raw_block(&mut reader, &mut raw, coff).map_err(bgzf_err)? {
                            return Err(io::Error::new(
                                io::ErrorKind::UnexpectedEof,
                                "truncated BGZF stream before end of TBI chunk",
                            ));
                        }
                        cache_block.clear();
                        decode_block(&raw, coff, &mut cache_block).map_err(bgzf_err)?;
                        cache_coff = Some(coff);
                        cache_next_coff = coff + raw.len() as u64;
                    }
                    let start = if coff == beg_coff { beg_uoff } else { 0 };
                    let stop = if coff == end_coff {
                        if end_uoff > cache_block.len() {
                            return Err(io::Error::new(
                                io::ErrorKind::UnexpectedEof,
                                "truncated BGZF block before end of TBI chunk",
                            ));
                        }
                        end_uoff
                    } else {
                        cache_block.len()
                    };
                    if start > stop || start > cache_block.len() {
                        return Err(invalid("invalid TBI chunk virtual offset"));
                    }
                    if coff == beg_coff && start > 0 && cache_block[start - 1] != b'\n' {
                        return Err(invalid(
                            "TBI chunk start does not align with line boundary",
                        ));
                    }
                    let mut rest = &cache_block[start..stop];
                    if !carry.is_empty() {
                        if let Some(nl) = rest.iter().position(|&b| b == b'\n') {
                            carry.extend_from_slice(&rest[..nl]);
                            handle_line(&carry, &mut qi, &mut done)?;
                            carry.clear();
                            if done {
                                break;
                            }
                            rest = &rest[nl + 1..];
                        } else {
                            carry.extend_from_slice(rest);
                            if coff == end_coff {
                                break;
                            }
                            coff = cache_next_coff;
                            continue;
                        }
                    }
                    if let Some(last_nl) = rest.iter().rposition(|&b| b == b'\n') {
                        for line in rest[..last_nl].split(|&b| b == b'\n') {
                            handle_line(line, &mut qi, &mut done)?;
                            if done {
                                break;
                            }
                        }
                        if done {
                            break;
                        }
                        carry.extend_from_slice(&rest[last_nl + 1..]);
                    } else {
                        carry.extend_from_slice(rest);
                    }
                    if coff == end_coff {
                        break;
                    }
                    coff = cache_next_coff;
                }
                if !done && !carry.is_empty() {
                    // Distinguish a genuine unterminated final record at EOF from a corrupt
                    // chunk end that truncates a record before the end of the stream.
                    let truncated_mid_file = if end_uoff > 0 && end_uoff < cache_block.len() {
                        true
                    } else {
                        let next_coff = if end_uoff == 0 {
                            end_coff
                        } else {
                            cache_next_coff
                        };
                        self.has_more_bgzf_data(next_coff, &mut raw, &mut probe_block)?
                    };
                    if truncated_mid_file {
                        return Err(invalid(
                            "TBI chunk end does not align with line boundary",
                        ));
                    }
                    handle_line(&carry, &mut qi, &mut done)?;
                    carry.clear();
                }
            }
        }
        Ok(true)
    }

    /// Return `true` if any non-empty BGZF payload exists at or after `coff`.
    fn has_more_bgzf_data(
        &self,
        mut coff: u64,
        raw: &mut Vec<u8>,
        tmp_block: &mut Vec<u8>,
    ) -> io::Result<bool> {
        let mut reader = BufReader::with_capacity(
            4 * 1024,
            At {
                file: &self.file,
                pos: coff,
            },
        );
        while read_raw_block(&mut reader, raw, coff).map_err(bgzf_err)? {
            tmp_block.clear();
            decode_block(raw, coff, tmp_block).map_err(bgzf_err)?;
            if !tmp_block.is_empty() {
                return Ok(true);
            }
            coff += raw.len() as u64;
        }
        Ok(false)
    }

    /// Lines (without newline) whose sequence is `contig` and whose start
    /// column equals the 1-based `pos`, in file order.
    pub fn lines_starting_at(&self, contig: &[u8], pos: u64) -> io::Result<Vec<Vec<u8>>> {
        self.lines_starting_in(contig, pos, pos)
    }

    /// Lines whose start column lies in the 1-based closed `[beg, end]`, in
    /// file order.
    pub fn lines_starting_in(&self, contig: &[u8], beg: u64, end: u64) -> io::Result<Vec<Vec<u8>>> {
        let Some(tid) = self.names.iter().position(|n| n == contig) else {
            return Ok(Vec::new());
        };
        let r = &self.refs[tid];
        let beg0 = beg - 1;
        let min_off = r
            .linear
            .get((beg0 >> 14) as usize)
            .or(r.linear.last())
            .copied()
            .unwrap_or(0);
        let wanted = reg2bins(beg0, end);
        let mut chunks: Vec<(u64, u64)> = r
            .bins
            .iter()
            .filter(|(b, _)| wanted.contains(b))
            .flat_map(|(_, cs)| cs.iter().copied())
            .filter(|&(_, e)| e > min_off)
            .collect();
        chunks.sort_unstable();
        let mut out = Vec::new();
        let mut seen_past = false;
        for (cbeg, cend) in chunks {
            if seen_past {
                break;
            }
            let cbeg = cbeg.max(min_off);
            let text = self.read_range(cbeg, cend)?;
            for line in text.split(|&b| b == b'\n') {
                if line.is_empty() || line[0] == self.meta {
                    continue;
                }
                let mut f = line.split(|&b| b == b'\t');
                let cols: Vec<&[u8]> = f
                    .by_ref()
                    .take(self.col_seq.max(self.col_beg) + 1)
                    .collect();
                let (Some(seq), Some(start)) = (cols.get(self.col_seq), cols.get(self.col_beg))
                else {
                    continue;
                };
                if *seq != contig {
                    continue;
                }
                let start: u64 = std::str::from_utf8(start)
                    .ok()
                    .and_then(|s| s.parse().ok())
                    .ok_or_else(|| invalid("bad start column"))?;
                if start > end {
                    seen_past = true;
                    break;
                }
                if start >= beg {
                    out.push(line.to_vec());
                }
            }
        }
        Ok(out)
    }

    // TBI chunks end on record boundaries. Keep the end exclusive, including
    // when both offsets are in the same block; do not read the next record.
    fn read_range_exclusive(&self, beg: u64, end: u64) -> io::Result<Vec<u8>> {
        let mut coff = beg >> 16;
        let mut file = BufReader::new(At {
            file: &self.file,
            pos: coff,
        });
        let (mut raw, mut block, mut out) = (Vec::new(), Vec::new(), Vec::new());
        loop {
            if coff > end >> 16 || (coff == end >> 16 && end & 0xffff == 0) {
                break;
            }
            if !read_raw_block(&mut file, &mut raw, coff).map_err(bgzf_err)? {
                break;
            }
            block.clear();
            decode_block(&raw, coff, &mut block).map_err(bgzf_err)?;
            let start = if coff == beg >> 16 {
                (beg & 0xffff) as usize
            } else {
                0
            };
            let stop = if coff == end >> 16 {
                (end & 0xffff) as usize
            } else {
                block.len()
            };
            out.extend_from_slice(
                block
                    .get(start..stop)
                    .ok_or_else(|| invalid("invalid TBI chunk"))?,
            );
            coff += raw.len() as u64;
        }
        Ok(out)
    }

    /// Decompressed bytes from virtual offset `vbeg` up to `vend`, cut to
    /// whole lines (a line straddling `vend` is completed).
    fn read_range(&self, vbeg: u64, vend: u64) -> io::Result<Vec<u8>> {
        let (mut coff, uoff) = (vbeg >> 16, (vbeg & 0xffff) as usize);
        let (cend, uend) = (vend >> 16, (vend & 0xffff) as usize);
        let mut file = BufReader::new(At {
            file: &self.file,
            pos: coff,
        });
        let (mut raw, mut out) = (Vec::new(), Vec::new());
        let mut first = true;
        // Once the chunk's last block is decoded: cut at the first newline at or after this index.
        let mut cut_from: Option<usize> = None;
        while read_raw_block(&mut file, &mut raw, coff).map_err(bgzf_err)? {
            let at = out.len();
            decode_block(&raw, coff, &mut out).map_err(bgzf_err)?;
            if first {
                out.drain(at..at + uoff.min(out.len() - at));
                first = false;
            }
            if coff == cend {
                cut_from = Some((at + uend).min(out.len()));
            }
            coff += raw.len() as u64;
            if let Some(from) = cut_from
                && let Some(nl) = out[from..].iter().position(|&b| b == b'\n')
            {
                out.truncate(from + nl);
                break;
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
mod overlap_tests {
    use super::*;
    use std::io::Write;
    #[test]
    fn vcf_overlap_keeps_earlier_spans_and_duplicate_records_once_each() {
        let p = std::env::temp_dir().join(format!(
            "bmb-tabix-overlap-{}.vcf.gz",
            std::process::id()
        ));
        let mut w = crate::bgzf::BgzfWriter::new(
            File::create(&p).unwrap(),
            crate::bgzf::Stored,
            crate::bgzf::Profile::HTSJDK,
        );
        writeln!(w, "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000>\n##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO").unwrap();
        for line in [
            "chr1\t1\tlong\tA\t<DEL>\t.\t.\tEND=40000",
            "chr1\t16380\tdel\tAAA\tA\t.\t.\t.",
            "chr1\t16381\tsnp\tA\tC\t.\t.\t.",
            "chr1\t16381\tsnp\tA\tC\t.\t.\t.",
            "chr1\t40001\tnext\tA\tG\t.\t.\t.",
        ] {
            writeln!(w, "{line}").unwrap();
        }
        w.finish().unwrap();
        let mut tbi = p.as_os_str().to_owned();
        tbi.push(".tbi");
        crate::htsjdk_index::write_tbi_htsjdk_vcf(&p, Path::new(&tbi)).unwrap();
        let q = Tabix::open(&p).unwrap();
        let lines = q.vcf_lines_overlapping(b"chr1", 16381, 16381).unwrap();
        assert_eq!(lines.len(), 4); // END span, REF span, both identical SNP records
        let ids: Vec<_> = lines
            .iter()
            .map(|l| crate::vcf::parse_line(l).unwrap().id)
            .collect();
        assert_eq!(ids, [b"long".as_slice(), b"del", b"snp", b"snp"]);
        assert_eq!(
            q.vcf_lines_overlapping(b"chr1", 40000, 40000)
                .unwrap()
                .len(),
            1
        );
        assert_eq!(
            q.vcf_lines_overlapping(b"chr1", 40001, 40001)
                .unwrap()
                .len(),
            1
        );
        assert!(q.vcf_lines_overlapping(b"chr2", 1, 100).unwrap().is_empty());
        assert!(q.vcf_lines_overlapping(b"chr1", 0, 1).is_err());
        let mut streamed = Vec::new();
        assert!(q.for_each_contig_line(b"chr1", |line| {
            streamed.push(line.to_vec());
            Ok(())
        }).unwrap());
        assert_eq!(streamed.len(), 5);
        assert_eq!(q.contig_names(), &[b"chr1".to_vec()]);
        assert!(!q.for_each_contig_line(b"chr2", |_| Ok(())).unwrap());
        std::fs::remove_file(p).unwrap();
        std::fs::remove_file(tbi).unwrap();
    }

    #[test]
    fn for_each_contig_line_handles_cross_block_overlaps_eof_invalid_and_unterminated() {
        let dir = std::env::temp_dir().join(format!("bmb-tabix-contig-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        // 1. Multi-block BGZF VCF with a line spanning BGZF blocks (long INFO),
        //    overlapping bins, two contigs, and an unterminated final line (no '\n').
        let p = dir.join("multi.vcf.gz");
        let mut w = crate::bgzf::BgzfWriter::new(
            File::create(&p).unwrap(),
            crate::bgzf::Stored,
            crate::bgzf::Profile::HTSJDK,
        );
        writeln!(
            w,
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
        )
        .unwrap();
        let long_pad = "X".repeat(70_000);
        writeln!(w, "chr1\t10\trec1\tA\tG\t.\t.\tAF=0.1;PAD={long_pad}").unwrap();
        writeln!(w, "chr1\t100\trec2\tACGT\tA\t.\t.\tAF=0.2;END=20000").unwrap();
        writeln!(w, "chr1\t15000\trec3\tC\tT\t.\t.\tAF=0.3").unwrap();
        writeln!(w, "chr1\t30000\trec4\tG\tA\t.\t.\tAF=0.4").unwrap();
        write!(w, "chr2\t50\trec5\tT\tC\t.\t.\tAF=0.5").unwrap(); // unterminated final line
        w.finish().unwrap();

        let tbi = dir.join("multi.vcf.gz.tbi");
        crate::htsjdk_index::write_tbi_htsjdk_vcf(&p, &tbi).unwrap();
        let mut q = Tabix::open(&p).unwrap();

        let mut chr1_ids = Vec::new();
        assert!(q
            .for_each_contig_line(b"chr1", |line| {
                chr1_ids.push(crate::vcf::parse_line(line)?.id.to_vec());
                Ok(())
            })
            .unwrap());
        assert_eq!(
            chr1_ids,
            vec![
                b"rec1".to_vec(),
                b"rec2".to_vec(),
                b"rec3".to_vec(),
                b"rec4".to_vec()
            ]
        );

        let mut chr2_ids = Vec::new();
        assert!(q
            .for_each_contig_line(b"chr2", |line| {
                chr2_ids.push(crate::vcf::parse_line(line)?.id.to_vec());
                Ok(())
            })
            .unwrap());
        assert_eq!(chr2_ids, vec![b"rec5".to_vec()]);

        // 2. Overlapping chunks in multiple bins must merge without duplicating lines.
        let orig_bins = q.refs[0].bins.clone();
        let (first_b, first_e) = orig_bins[0].1[0];
        q.refs[0].bins.push((0, vec![(first_b, first_e)]));
        let mut merged_ids = Vec::new();
        q.for_each_contig_line(b"chr1", |line| {
            merged_ids.push(crate::vcf::parse_line(line)?.id.to_vec());
            Ok(())
        })
        .unwrap();
        assert_eq!(merged_ids, chr1_ids);
        q.refs[0].bins = orig_bins.clone();

        // 3. Invalid virtual range (start > end) MUST return InvalidData.
        q.refs[0].bins = vec![(4681, vec![(first_e, first_b)])];
        let bad_range = q.for_each_contig_line(b"chr1", |_| Ok(())).unwrap_err();
        assert_eq!(bad_range.kind(), io::ErrorKind::InvalidData);
        q.refs[0].bins = orig_bins;

        // 4a. Truncated BGZF file on a block boundary before chunk end MUST return UnexpectedEof.
        let trunc_p = dir.join("trunc.vcf.gz");
        let full_bytes = std::fs::read(&p).unwrap();
        // Keep only the first BGZF block (truncate before the second block).
        let first_bsize = u16::from_le_bytes([full_bytes[16], full_bytes[17]]) as usize + 1;
        std::fs::write(&trunc_p, &full_bytes[..first_bsize]).unwrap();
        let trunc_tbi = dir.join("trunc.vcf.gz.tbi");
        std::fs::copy(&tbi, &trunc_tbi).unwrap();
        let q_trunc = Tabix::open(&trunc_p).unwrap();
        let eof_err = q_trunc
            .for_each_contig_line(b"chr1", |_| Ok(()))
            .unwrap_err();
        assert_eq!(eof_err.kind(), io::ErrorKind::UnexpectedEof);

        // 4b. Truncated BGZF file mid-block (inside header and inside payload) MUST return UnexpectedEof.
        let second_bsize =
            u16::from_le_bytes([full_bytes[first_bsize + 16], full_bytes[first_bsize + 17]])
                as usize
                + 1;
        for (name, cut) in [
            ("trunc_mid_hdr.vcf.gz", first_bsize + 5),
            ("trunc_mid_body.vcf.gz", first_bsize + (second_bsize / 2)),
        ] {
            let mid_p = dir.join(name);
            std::fs::write(&mid_p, &full_bytes[..cut]).unwrap();
            let mid_tbi = dir.join(format!("{name}.tbi"));
            std::fs::copy(&tbi, &mid_tbi).unwrap();
            let q_mid = Tabix::open(&mid_p).unwrap();
            let mid_err = q_mid
                .for_each_contig_line(b"chr1", |_| Ok(()))
                .unwrap_err();
            assert_eq!(
                mid_err.kind(),
                io::ErrorKind::UnexpectedEof,
                "expected UnexpectedEof for {name}"
            );
        }

        // 5. Chunk ending past uncompressed length of the final block MUST return UnexpectedEof.
        let mut q_short = Tabix::open(&p).unwrap();
        q_short.refs[0].bins = vec![(4681, vec![(first_b, (first_b & !0xffff) | 0xffff)])];
        let short_err = q_short
            .for_each_contig_line(b"chr1", |_| Ok(()))
            .unwrap_err();
        assert_eq!(short_err.kind(), io::ErrorKind::UnexpectedEof);

        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn for_each_line_at_sorted_positions_handles_dups_cross_block_overlaps_and_eof() {
        let dir = std::env::temp_dir().join(format!("bmb-tabix-sorted-pos-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let p = dir.join("pon.vcf.gz");
        let mut w = crate::bgzf::BgzfWriter::new(
            File::create(&p).unwrap(),
            crate::bgzf::Stored,
            crate::bgzf::Profile::HTSJDK,
        );
        writeln!(
            w,
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
        )
        .unwrap();
        let long_pad = "Z".repeat(70_000);
        writeln!(w, "chr1\t10\trec1\tA\tG\t.\t.\tPAD={long_pad}").unwrap();
        writeln!(w, "chr1\t100\trec2a\tA\tC\t.\t.\t.").unwrap();
        writeln!(w, "chr1\t100\trec2b\tA\tT\t.\t.\t.").unwrap();
        writeln!(w, "chr1\t100\trec2c\tAC\tA\t.\t.\t.").unwrap();
        writeln!(w, "chr1\t15000\trec3\tC\tT\t.\t.\t.").unwrap();
        writeln!(w, "chr1\t16385\trec4\tG\tA\t.\t.\t.").unwrap();
        writeln!(w, "chr1\t40000\trec5\tT\tG\t.\t.\t.").unwrap();
        write!(w, "chr2\t50\trec6\tT\tC\t.\t.\t.").unwrap(); // unterminated final line
        w.finish().unwrap();

        let tbi = dir.join("pon.vcf.gz.tbi");
        crate::htsjdk_index::write_tbi_htsjdk_vcf(&p, &tbi).unwrap();
        let mut q = Tabix::open(&p).unwrap();

        // Duplicate query positions, multiple records at pos=100, cross-window & cross-block,
        // and non-existent positions mixed in.
        let mut ids = Vec::new();
        assert!(q
            .for_each_line_at_sorted_positions(
                b"chr1",
                &[5, 10, 100, 100, 999, 15000, 16385, 40000, 50000],
                |line| {
                    ids.push(crate::vcf::parse_line(line)?.id.to_vec());
                    Ok(())
                },
            )
            .unwrap());
        assert_eq!(
            ids,
            vec![
                b"rec1".to_vec(),
                b"rec2a".to_vec(),
                b"rec2b".to_vec(),
                b"rec2c".to_vec(),
                b"rec3".to_vec(),
                b"rec4".to_vec(),
                b"rec5".to_vec(),
            ]
        );

        // Unterminated final line on chr2.
        let mut ids2 = Vec::new();
        assert!(q
            .for_each_line_at_sorted_positions(b"chr2", &[50], |line| {
                ids2.push(crate::vcf::parse_line(line)?.id.to_vec());
                Ok(())
            })
            .unwrap());
        assert_eq!(ids2, vec![b"rec6".to_vec()]);

        // Missing contig returns Ok(false); empty query returns Ok(true).
        assert!(!q
            .for_each_line_at_sorted_positions(b"chr3", &[10], |_| Ok(()))
            .unwrap());
        assert!(q
            .for_each_line_at_sorted_positions(b"chr1", &[], |_| Ok(()))
            .unwrap());

        // Invalid inputs: pos=0, pos > 2^29, unsorted positions; pos == 2^29 is valid.
        assert!(q
            .for_each_line_at_sorted_positions(b"chr1", &[1 << 29], |_| Ok(()))
            .unwrap());
        assert_eq!(
            q.for_each_line_at_sorted_positions(b"chr1", &[(1 << 29) + 1], |_| Ok(()))
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(
            q.for_each_line_at_sorted_positions(b"chr1", &[0], |_| Ok(()))
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(
            q.for_each_line_at_sorted_positions(b"chr1", &[100, 50], |_| Ok(()))
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidData
        );

        // Overlapping bins must not emit duplicates.
        let orig_bins = q.refs[0].bins.clone();
        let (first_b, first_e) = orig_bins[0].1[0];
        q.refs[0].bins.push((0, vec![(first_b, first_e)]));
        q.refs[0].bins.sort_unstable_by_key(|(b, _)| *b);
        let mut dedup_ids = Vec::new();
        q.for_each_line_at_sorted_positions(b"chr1", &[10, 100], |line| {
            dedup_ids.push(crate::vcf::parse_line(line)?.id.to_vec());
            Ok(())
        })
        .unwrap();
        assert_eq!(
            dedup_ids,
            vec![
                b"rec1".to_vec(),
                b"rec2a".to_vec(),
                b"rec2b".to_vec(),
                b"rec2c".to_vec(),
            ]
        );
        q.refs[0].bins = orig_bins.clone();

        // Invalid chunk range (start > end) MUST fail with InvalidData.
        q.refs[0].bins = vec![(4681, vec![(first_e, first_b)])];
        assert_eq!(
            q.for_each_line_at_sorted_positions(b"chr1", &[10], |_| Ok(()))
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidData
        );

        // Corrupt mid-line chunk start (1 byte into `chr1\t10...`) MUST fail with InvalidData.
        q.refs[0].bins = vec![(4681, vec![(first_b + 1, first_e)])];
        assert_eq!(
            q.for_each_line_at_sorted_positions(b"chr1", &[10], |_| Ok(()))
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidData
        );

        // Corrupt mid-line chunk end inside the same block MUST fail with InvalidData.
        q.refs[0].bins = vec![(4681, vec![(first_b, first_b + 8)])];
        assert_eq!(
            q.for_each_line_at_sorted_positions(b"chr1", &[10], |_| Ok(()))
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidData
        );

        // Corrupt chunk end at a block boundary that cuts a cross-block line MUST fail with InvalidData.
        let full_bytes = std::fs::read(&p).unwrap();
        let first_bsize = u16::from_le_bytes([full_bytes[16], full_bytes[17]]) as usize + 1;
        q.refs[0].bins = vec![(4681, vec![(first_b, (first_bsize as u64) << 16)])];
        assert_eq!(
            q.for_each_line_at_sorted_positions(b"chr1", &[10], |_| Ok(()))
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidData
        );
        q.refs[0].bins = orig_bins;

        // Duplicate TBI bin IDs MUST be rejected by Tabix::open with InvalidData.
        let dup_p = dir.join("dup_bin.vcf.gz");
        std::fs::copy(&p, &dup_p).unwrap();
        let dup_tbi = dir.join("dup_bin.vcf.gz.tbi");
        {
            let mut raw_tbi = Vec::new();
            raw_tbi.extend_from_slice(b"TBI\x01");
            raw_tbi.extend_from_slice(&1i32.to_le_bytes()); // n_ref
            raw_tbi.extend_from_slice(&2i32.to_le_bytes()); // format VCF
            raw_tbi.extend_from_slice(&1i32.to_le_bytes()); // col_seq
            raw_tbi.extend_from_slice(&2i32.to_le_bytes()); // col_beg
            raw_tbi.extend_from_slice(&0i32.to_le_bytes()); // col_end
            raw_tbi.extend_from_slice(&(b'#' as i32).to_le_bytes()); // meta
            raw_tbi.extend_from_slice(&0i32.to_le_bytes()); // skip
            raw_tbi.extend_from_slice(&5i32.to_le_bytes()); // l_nm ("chr1\0")
            raw_tbi.extend_from_slice(b"chr1\0");
            raw_tbi.extend_from_slice(&2i32.to_le_bytes()); // n_bin = 2 (duplicate bin 4681)
            for _ in 0..2 {
                raw_tbi.extend_from_slice(&4681u32.to_le_bytes());
                raw_tbi.extend_from_slice(&1i32.to_le_bytes());
                raw_tbi.extend_from_slice(&first_b.to_le_bytes());
                raw_tbi.extend_from_slice(&first_e.to_le_bytes());
            }
            raw_tbi.extend_from_slice(&0i32.to_le_bytes()); // n_intv
            let mut tw = crate::bgzf::BgzfWriter::new(
                File::create(&dup_tbi).unwrap(),
                crate::bgzf::Stored,
                crate::bgzf::Profile::HTSJDK,
            );
            tw.write_all(&raw_tbi).unwrap();
            tw.finish().unwrap();
        }
        assert_eq!(
            Tabix::open(&dup_p).err().expect("duplicate bin must fail").kind(),
            io::ErrorKind::InvalidData
        );

        // Truncated BGZF file MUST return UnexpectedEof.
        let trunc_p = dir.join("trunc.vcf.gz");
        std::fs::write(&trunc_p, &full_bytes[..first_bsize]).unwrap();
        std::fs::copy(&tbi, dir.join("trunc.vcf.gz.tbi")).unwrap();
        let q_trunc = Tabix::open(&trunc_p).unwrap();
        assert_eq!(
            q_trunc
                .for_each_line_at_sorted_positions(b"chr1", &[100], |_| Ok(()))
                .unwrap_err()
                .kind(),
            io::ErrorKind::UnexpectedEof
        );

        std::fs::remove_dir_all(&dir).unwrap();
    }
}
