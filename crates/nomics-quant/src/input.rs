//! Bounded, allocation-reusing text scans for large transcriptomes/annotations.
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

use crate::fxhash::FxHashSet;

pub(crate) fn reader(path: &Path) -> io::Result<Box<dyn BufRead + Send>> {
    let mut file = std::fs::File::open(path)?;
    let mut magic = [0; 2];
    let n = file.read(&mut magic)?;
    if n == 2 && magic == [31, 139] {
        Ok(Box::new(BufReader::with_capacity(
            1 << 20,
            nomics_io::gzip::GzReader::open(path)?,
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(
            1 << 20,
            std::fs::File::open(path)?,
        )))
    }
}

pub(crate) fn validate_fasta(path: &Path, header: &nomics_io::bam::Header) -> io::Result<()> {
    let names: Vec<&[u8]> = header.refs.iter().map(|r| r.name.as_slice()).collect();
    validate_fasta_names(path, &names, "BAM reference")
}

/// Every name must head a FASTA record; the first missing one, in `names`
/// order, is reported as "`{label} {name} absent from FASTA`".
pub(crate) fn validate_fasta_names(path: &Path, names: &[&[u8]], label: &str) -> io::Result<()> {
    let mut missing: FxHashSet<&[u8]> =
        FxHashSet::with_capacity_and_hasher(names.len(), Default::default());
    for &name in names {
        missing.insert(name);
    }
    let mut r = reader(path)?;
    let mut line = Vec::new();
    let mut at_line_start = true;
    loop {
        let buffer = r.fill_buf()?;
        if buffer.is_empty() {
            break;
        }
        if at_line_start && buffer[0] == b'>' {
            line.clear();
            r.read_until(b'\n', &mut line)?;
            let name = line[1..]
                .split(|b| b.is_ascii_whitespace())
                .next()
                .unwrap_or_default();
            missing.remove(name);
            at_line_start = line.last() == Some(&b'\n');
            continue;
        }
        let mut search_from = 0usize;
        let mut found = None;
        while let Some(rel) = buffer[search_from..].iter().position(|&b| b == b'>') {
            let pos = search_from + rel;
            if pos > 0 && buffer[pos - 1] == b'\n' {
                found = Some(pos);
                break;
            }
            search_from = pos + 1;
        }
        if let Some(pos) = found {
            r.consume(pos);
            at_line_start = true;
        } else {
            at_line_start = buffer[buffer.len() - 1] == b'\n';
            let n = buffer.len();
            r.consume(n);
        }
    }
    // Diagnose in @SQ order, never HashSet iteration order.
    for &name in names {
        if missing.contains(name) {
            return Err(crate::invalid(format!(
                "{label} {} absent from FASTA",
                String::from_utf8_lossy(name)
            )));
        }
    }
    Ok(())
}
