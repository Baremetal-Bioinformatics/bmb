//! Track 1 metadata checks. Seek to FASTA boundaries without scanning all bases.
use bmb_io::fasta::FaiEntry;
use std::collections::HashSet;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::Path;

fn bad(path: &Path, message: impl std::fmt::Display) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("{}: {message}", path.display()))
}

fn text(path: &Path) -> io::Result<String> {
    fs::read_to_string(path).map_err(|e| bad(path, e))
}

pub fn check(fasta: &Path, fai: &Path, ann: Option<&Path>) -> io::Result<Vec<FaiEntry>> {
    let index = bmb_io::fasta::read_fai(fai).map_err(|e| bad(fai, e))?;
    if index.is_empty() || text(fai)?.lines().any(|l| l.split('\t').count() != 5) {
        return Err(bad(fai, "expected five fields per FASTA index row"));
    }
    let mut names = HashSet::new();
    let mut file = BufReader::new(File::open(fasta)?);
    let size = file.get_ref().metadata()?.len();
    let mut next = 0;
    for e in &index {
        let mismatch = || bad(fai, format!("invalid name, length or offset for {} in {}", e.name, fasta.display()));
        if !names.insert(&e.name) || e.len == 0 || e.len > i32::MAX as u64
            || e.line_bases > e.len || !(1..=2).contains(&(e.line_width - e.line_bases))
        {
            return Err(mismatch());
        }
        file.seek(SeekFrom::Start(next))?;
        let mut header = String::new();
        let bytes = file.by_ref().take(1 << 20).read_line(&mut header).map_err(|_| mismatch())?;
        if !header.ends_with('\n') || next.checked_add(bytes as u64) != Some(e.offset)
            || header.strip_prefix('>').and_then(|s| s.split_ascii_whitespace().next()) != Some(&e.name)
        {
            return Err(mismatch());
        }
        let span = ((e.len - 1) / e.line_bases).checked_mul(e.line_width)
            .and_then(|n| n.checked_add((e.len - 1) % e.line_bases + 1)).ok_or_else(mismatch)?;
        next = e.offset.checked_add(span).filter(|&n| n <= size).ok_or_else(mismatch)?;
        if next < size {
            file.seek(SeekFrom::Start(next))?;
            let mut end = [0; 2];
            let n = (e.line_width - e.line_bases) as usize;
            file.read_exact(&mut end[..n]).map_err(|_| mismatch())?;
            if !matches!(&end[..n], b"\n" | b"\r\n") {
                return Err(mismatch());
            }
            next += n as u64;
        } else if e.len % e.line_bases == 0 {
            // The FASTA loader requires the terminator on a complete last line.
            return Err(mismatch());
        }
    }
    if next != size {
        return Err(bad(fai, format!("incomplete index for {}", fasta.display())));
    }
    dictionary(&fasta.with_extension("dict"), &index)?;
    if let Some(path) = ann {
        annotations(path, &index)?;
    }
    Ok(index)
}

fn dictionary(path: &Path, index: &[FaiEntry]) -> io::Result<()> {
    let mut expected = index.iter();
    for (i, line) in text(path)?.lines().enumerate() {
        let mut fields = line.split('\t');
        let invalid = || bad(path, format!("malformed dictionary record at line {}", i + 1));
        match fields.next() {
            Some("@SQ") => {}
            Some("@HD" | "@PG" | "@RG" | "@CO") => continue,
            _ => return Err(invalid()),
        }
        let mut name = None;
        let mut length = None;
        for field in fields {
            let (tag, value) = field.split_once(':').ok_or_else(invalid)?;
            match tag {
                "SN" if name.is_none() => name = Some(value),
                "LN" if length.is_none() => length = Some(value.parse::<u64>().map_err(|_| invalid())?),
                "SN" | "LN" => return Err(invalid()),
                _ => {}
            }
        }
        let e = expected.next().ok_or_else(|| bad(path, "extra @SQ compared with .fai"))?;
        if name != Some(&e.name) || length != Some(e.len) {
            return Err(bad(path, format!("line {} disagrees with .fai: expected SN:{} LN:{}", i + 1, e.name, e.len)));
        }
    }
    if let Some(e) = expected.next() {
        return Err(bad(path, format!("missing @SQ for {}", e.name)));
    }
    Ok(())
}

fn annotations(path: &Path, index: &[FaiEntry]) -> io::Result<()> {
    let data = text(path)?;
    let mut rows = data.lines();
    let total = index.iter().map(|e| e.len).sum::<u64>();
    let mut header = rows.next().unwrap_or_default().split_ascii_whitespace();
    if header.next().and_then(|s| s.parse().ok()) != Some(total)
        || header.next().and_then(|s| s.parse().ok()) != Some(index.len())
        || header.next().and_then(|s| s.parse::<u32>().ok()).is_none() || header.next().is_some()
    {
        return Err(bad(path, format!("expected {total} bases and {} contigs per .fai", index.len())));
    }
    let mut offset = 0u64;
    for e in index {
        let mut id = rows.next().unwrap_or_default().split_ascii_whitespace();
        let mut span = rows.next().unwrap_or_default().split_ascii_whitespace();
        if id.next().and_then(|s| s.parse::<u32>().ok()).is_none() || id.next() != Some(&e.name)
            || span.next().and_then(|s| s.parse().ok()) != Some(offset)
            || span.next().and_then(|s| s.parse().ok()) != Some(e.len)
            || span.next().and_then(|s| s.parse::<u32>().ok()).is_none_or(|n| n as u64 > e.len)
            || span.next().is_some()
        {
            return Err(bad(path, format!("expected {} at offset {offset}, length {} per .fai", e.name, e.len)));
        }
        offset += e.len;
    }
    if rows.next().is_some() {
        return Err(bad(path, "extra BWA annotation rows"));
    }
    Ok(())
}
