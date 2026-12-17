//! nf-core/rnaseq 3.27.0's unified SE_GENE and SE_TRANSCRIPT objects.
//! The assays are data frames, and are read from the published TSVs so the
//! conversion sees the same decimal spelling and column types as read.delim.
mod xdr;

use std::borrow::Cow;
use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::Path;

use bmb_io::deflate::GzipWriter;
use bmb_mem::MappedFile;
use xdr::Xdr;

type Cell<'a> = Option<Cow<'a, str>>;

const PREFIX: &str = "salmon.merged.";
const SAMPLE_COLUMNS: &[&str] = &["sample", "fastq_1", "fastq_2", "strandedness"];

fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

fn cell(s: &str) -> Cell<'_> {
    (s != "NA").then_some(Cow::Borrowed(s))
}

/// The stock R image runs in the C locale. Non-ASCII and unsupported quoting
/// forms are rejected before writing, since their encoding/tokenization is
/// not covered by the format oracle.
fn record(line: &str, sep: char, fields: &mut Vec<usize>) -> io::Result<()> {
    fields.clear();
    let mut quoted = false;
    let mut at_start = true;
    let mut chars = line.char_indices().peekable();
    while let Some((i, c)) = chars.next() {
        match c {
            '"' if quoted && chars.peek().is_some_and(|&(_, c)| c == '"') => {
                chars.next();
            }
            '"' if quoted => {
                quoted = false;
                if chars.peek().is_some_and(|&(_, c)| c != sep) {
                    return Err(invalid("characters after a quoted table field"));
                }
            }
            '"' if at_start => quoted = true,
            '"' => return Err(invalid("quote inside an unquoted table field")),
            c if c == sep && !quoted => {
                fields.push(i);
                at_start = true;
                continue;
            }
            _ => {}
        }
        at_start = false;
    }
    if quoted {
        return Err(invalid("unterminated or multiline quoted table field"));
    }
    fields.push(line.len());
    Ok(())
}

struct Table<'a> {
    names: Vec<Cow<'a, str>>,
    columns: Vec<Vec<Cell<'a>>>,
}

impl<'a> Table<'a> {
    fn read(text: &'a str, sep: char) -> io::Result<Self> {
        if !text.is_ascii() || text.contains('\0') {
            return Err(invalid("RDS tables require ASCII text without NUL bytes"));
        }
        let mut lines = text.lines().filter(|line| !line.trim().is_empty());
        let header = lines.next().ok_or_else(|| invalid("empty RDS input table"))?;
        let mut bounds = Vec::new();
        let mut parse = |line: &'a str, emit: &mut dyn FnMut(usize, Cow<'a, str>)| -> io::Result<usize> {
            if !line.contains('"') {
                let mut count = 0;
                for field in line.split(sep) {
                    emit(count, Cow::Borrowed(field));
                    count += 1;
                }
                return Ok(count);
            }
            record(line, sep, &mut bounds)?;
            let mut start = 0;
            for (i, &end) in bounds.iter().enumerate() {
                let mut field = &line[start..end];
                start = end + 1;
                if let Some(unquoted) = field.strip_prefix('"').and_then(|s| s.strip_suffix('"')) {
                    field = unquoted;
                }
                let field = if field.contains('"') {
                    Cow::Owned(field.replace("\"\"", "\""))
                } else {
                    Cow::Borrowed(field)
                };
                emit(i, field);
            }
            Ok(bounds.len())
        };
        let mut names = Vec::new();
        parse(header, &mut |_, field| names.push(field))?;
        let mut columns = (0..names.len()).map(|_| Vec::new()).collect::<Vec<_>>();
        if names.iter().any(|n| n.is_empty()) || names.iter().collect::<HashSet<_>>().len() != names.len() {
            return Err(invalid("RDS table has an empty or duplicate column name"));
        }
        for line in lines {
            let n = parse(line, &mut |i, value| {
                if let Some(column) = columns.get_mut(i) {
                    column.push((value != "NA").then_some(value));
                }
            })?;
            if n > names.len() {
                return Err(invalid("RDS table has a row wider than its header"));
            }
            for column in &mut columns[n..] {
                column.push(cell(""));
            }
        }
        Ok(Self { names, columns })
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    Logical,
    Integer,
    Real,
    Text,
}

const R_NA_INT: i32 = i32::MIN;
const R_NA_REAL: u64 = 0x7ff00000000007a2;
const R_NAN: u64 = 0x7ff8000000000000;

fn integer(s: &str) -> Option<i32> {
    s.parse::<i32>().ok().filter(|&x| x != R_NA_INT)
}

fn real(s: &str) -> Option<f64> {
    // R_strtod recognizes the special values separately from decimal numbers.
    match s {
        "NaN" => Some(f64::from_bits(R_NAN)),
        "Inf" | "+Inf" | "Infinity" | "+Infinity" => Some(f64::INFINITY),
        "-Inf" | "-Infinity" => Some(f64::NEG_INFINITY),
        _ if s.bytes().all(|c| c.is_ascii_digit() || matches!(c, b'.' | b'e' | b'E' | b'+' | b'-')) => {
            s.parse().ok()
        }
        _ => None,
    }
}

fn kind(column: &[Cell<'_>]) -> Kind {
    let values = || column.iter().filter_map(|c| {
        c.as_deref().map(str::trim).filter(|s| !s.is_empty())
    });
    if values().all(|s| matches!(s, "TRUE" | "FALSE" | "T" | "F")) {
        Kind::Logical
    } else if values().all(|s| integer(s).is_some()) {
        Kind::Integer
    } else if values().all(|s| real(s).is_some()) {
        Kind::Real
    } else {
        Kind::Text
    }
}

fn canonical<'a>(value: &'a Cell<'_>, kind: Kind) -> io::Result<Cell<'a>> {
    let Some(s) = value.as_deref() else { return Ok(None) };
    let trimmed = s.trim();
    // Complex and hexadecimal numbers also pass R's type.convert. Fail
    // explicitly on those spellings until their canonical strings are ported.
    if kind == Kind::Text {
        let candidate = trimmed.trim_start_matches(['+', '-']);
        if candidate.starts_with("0x") || candidate.starts_with("0X")
            || (candidate.ends_with('i') && candidate.as_bytes().first().is_some_and(u8::is_ascii_digit))
        {
            return Err(invalid("RDS does not support hexadecimal or complex metadata"));
        }
        return Ok(cell(s));
    }
    if trimmed.is_empty() {
        return Ok(None);
    }
    Ok(match kind {
        Kind::Logical => cell(if matches!(trimmed, "T" | "TRUE") { "TRUE" } else { "FALSE" }),
        Kind::Integer => Some(Cow::Owned(integer(trimmed).unwrap().to_string())),
        Kind::Real => {
            let number = real(trimmed).unwrap();
            if number.is_nan() {
                None
            } else {
                let mut text = String::new();
                crate::r_fmt::write_r_double(&mut text, number);
                Some(Cow::Owned(text))
            }
        }
        Kind::Text => unreachable!(),
    })
}

/// aggregate(. ~ id, FUN = function(x) paste(unique(x), collapse=",")).
/// Formula evaluation omits incomplete rows. Group sorting is immaterial
/// after metadata[ids, ] restores assay order. Values retain input order.
struct Metadata<'a> {
    table: &'a Table<'a>,
    active: Vec<usize>,
    kinds: Vec<Kind>,
    rows: Vec<Option<usize>>,
    duplicates: HashMap<usize, Vec<usize>>,
}

impl Metadata<'_> {
    fn value(&self, column: usize, row: usize) -> io::Result<Cell<'_>> {
        let Some(first) = self.rows[row] else { return Ok(None) };
        let kind = self.kinds[column];
        let values = &self.table.columns[column];
        let value = canonical(&values[first], kind)?.expect("complete metadata row");
        let Some(more) = self.duplicates.get(&first) else { return Ok(Some(value)) };
        let mut out = None;
        let mut seen = HashSet::from([value.clone()]);
        for &row in more {
            let next = canonical(&values[row], kind)?.expect("complete metadata row");
            if !seen.contains(next.as_ref()) {
                let text = out.get_or_insert_with(|| value.to_string());
                text.push(',');
                text.push_str(&next);
                seen.insert(next);
            }
        }
        Ok(Some(out.map_or(value, Cow::Owned)))
    }
}

fn metadata<'a>(table: &'a Table<'a>, ids: &[&str]) -> io::Result<Metadata<'a>> {
    let kinds: Vec<_> = table.columns.iter().map(|col| kind(col)).collect();
    let mut active = Vec::new();
    let mut id_col = None;
    for (i, (col, &kind)) in table.columns.iter().zip(&kinds).enumerate() {
        let mut values = HashSet::new();
        let mut present = false;
        for entry in col {
            if let Some(value) = canonical(entry, kind)? {
                present = true;
                if id_col.is_none() {
                    values.insert(value);
                }
            }
        }
        if present {
            active.push(i);
        }
        if id_col.is_none() && ids.iter().all(|&id| values.contains(id)) {
            id_col = Some(i);
        }
    }
    let id_col = id_col.ok_or_else(|| invalid("no metadata column contains all assay IDs after R type conversion"))?;
    if active.len() < 2 {
        return Err(invalid("fewer than two metadata columns after dropping all-NA columns"));
    }
    let mut first = HashMap::new();
    let mut duplicates = HashMap::<_, Vec<usize>>::new();
    for (row, id) in table.columns[id_col].iter().enumerate() {
        let mut complete = true;
        for &i in &active {
            if canonical(&table.columns[i][row], kinds[i])?.is_none() {
                complete = false;
                break;
            }
        }
        if !complete {
            continue;
        }
        let id = canonical(id, kinds[id_col])?.expect("complete metadata row");
        match first.entry(id) {
            std::collections::hash_map::Entry::Vacant(entry) => { entry.insert(row); }
            std::collections::hash_map::Entry::Occupied(entry) => { duplicates.entry(*entry.get()).or_default().push(row); }
        }
    }
    if first.is_empty() {
        return Err(invalid("metadata has no complete rows after dropping all-NA columns"));
    }
    // [ .data.frame may partially match a row name. Refuse that corner case
    // instead of assigning a different feature or sample's metadata.
    let rows: Vec<_> = ids.iter().map(|&id| first.get(id).copied()).collect();
    if rows.contains(&None) {
        let mut keys = first.keys().map(|key| key.as_ref()).collect::<Vec<_>>();
        keys.sort_unstable();
        for (&id, row) in ids.iter().zip(&rows) {
            if row.is_none() {
                let i = keys.partition_point(|key| *key < id);
                if keys.get(i).is_some_and(|key| key.starts_with(id)) {
                    return Err(invalid("RDS does not support partial metadata row-name matches"));
                }
            }
        }
    }
    Ok(Metadata { table, active, kinds, rows, duplicates })
}

fn write_metadata<W: Write>(
    x: &mut Xdr<W>,
    meta: &Metadata<'_>,
    ids: &[&str],
    sample: bool,
) -> io::Result<()> {
    x.s4()?;
    x.slot("rownames")?;
    if sample {
        x.text(ids)?;
    } else {
        // rowData<- removes rownames. S4 stores NULL slots with this symbol.
        x.symbol("\x01NULL\x01")?;
    }
    x.slot("nrows")?;
    x.vector(13, 1)?;
    x.word(i32::try_from(ids.len()).map_err(io::Error::other)?)?;
    x.slot("listData")?;
    x.vector(0x213, meta.active.len())?;
    for &column in &meta.active {
        x.vector(16, meta.rows.len())?;
        for row in 0..meta.rows.len() {
            x.string(meta.value(column, row)?.as_deref())?;
        }
    }
    x.slot("names")?;
    x.strings(16, meta.active.iter().map(|&i| Some(meta.table.names[i].as_ref())))?;
    x.null()?;
    write_list_slots(x, "DFrame")
}

fn write_list_slots<W: Write>(x: &mut Xdr<W>, class: &str) -> io::Result<()> {
    x.slot("elementType")?;
    x.text(&["ANY"])?;
    x.slot("elementMetadata")?;
    x.symbol("\x01NULL\x01")?;
    x.slot("metadata")?;
    x.vector(19, 0)?;
    x.class(class, "S4Vectors")?;
    x.null()
}

struct Assay<'a> {
    rows: Vec<Cow<'a, str>>,
    columns: Vec<(usize, Kind)>,
    names: Vec<&'a str>,
}

impl<'a> Assay<'a> {
    fn new(table: &'a Table<'_>, check_unique: bool) -> io::Result<Self> {
        let ids = &table.columns[0];
        let row_kind = kind(ids);
        // The pinned objects use explicit character row names. R can retain
        // compact integer row names or defer conversion to strings for numeric
        // feature IDs. Those representations need a separate oracle.
        if row_kind != Kind::Text {
            return Err(invalid("RDS does not support non-character assay feature IDs"));
        }
        let rows = ids.iter().map(|value| {
            canonical(value, row_kind)?.ok_or_else(|| invalid("missing assay row name"))
        }).collect::<io::Result<Vec<_>>>()?;
        if rows.is_empty() || (check_unique && rows.iter().collect::<HashSet<_>>().len() != rows.len()) {
            return Err(invalid("assay has empty or duplicate row names"));
        }
        let columns = table.columns.iter().enumerate().skip(1).filter_map(|(i, col)| {
            let kind = kind(col);
            matches!(kind, Kind::Integer | Kind::Real).then_some((i, kind))
        }).collect::<Vec<_>>();
        if columns.is_empty() {
            return Err(invalid("assay has no numeric columns"));
        }
        let names = columns.iter().map(|&(i, _)| table.names[i].as_ref()).collect();
        Ok(Self { rows, columns, names })
    }

    fn write<W: Write>(&self, x: &mut Xdr<W>, table: &Table<'_>) -> io::Result<()> {
        x.vector(0x313, self.columns.len())?;
        for &(index, kind) in &self.columns {
            let column = &table.columns[index];
            x.vector(if kind == Kind::Integer { 13 } else { 14 }, column.len())?;
            for value in column {
                let value = value.as_deref().unwrap_or("").trim();
                if kind == Kind::Integer {
                    x.word(integer(value).unwrap_or(R_NA_INT))?;
                } else {
                    x.out.write_all(&real(value).map_or(R_NA_REAL, f64::to_bits).to_be_bytes())?;
                }
            }
        }
        x.slot("names")?;
        x.text(&self.names)?;
        x.slot("class")?;
        x.text(&["data.frame"])?;
        x.slot("row.names")?;
        x.strings(16, self.rows.iter().map(|s| Some(s.as_ref())))?;
        x.null()
    }
}

fn mapped_text(map: &MappedFile) -> io::Result<&str> {
    std::str::from_utf8(map).map_err(io::Error::other)
}

fn write_xdr<W: Write>(
    out: W,
    dir: &Path,
    samples: &Table<'_>,
    granularity: &str,
    assays: &[&str],
    map_suffix: &str,
) -> io::Result<W> {
    let assay_path = |assay| dir.join(format!("{PREFIX}{granularity}_{assay}.tsv"));
    let first_map = MappedFile::open(assay_path(assays[0]))?;
    let first_table = Table::read(mapped_text(&first_map)?, '\t')?;
    let first = Assay::new(&first_table, true)?;
    let ids: Vec<_> = first.rows.iter().map(|s| s.as_ref()).collect();
    let mut x = Xdr::new(out)?;
    x.s4()?;
    x.slot("colData")?;
    {
        let coldata = metadata(samples, &first.names)?;
        if coldata.rows.contains(&None) {
            return Err(invalid("a sample has no complete metadata row"));
        }
        write_metadata(&mut x, &coldata, &first.names, true)?;
    }
    x.slot("elementMetadata")?;
    {
        let map = MappedFile::open(dir.join(format!("{PREFIX}{map_suffix}.tsv")))?;
        let table = Table::read(mapped_text(&map)?, '\t')?;
        write_metadata(&mut x, &metadata(&table, &ids)?, &ids, false)?;
    }
    x.slot("assays")?;
    x.s4()?;
    x.slot("data")?;
    x.s4()?;
    x.slot("listData")?;
    x.vector(0x213, assays.len())?;
    first.write(&mut x, &first_table)?;
    for assay in &assays[1..] {
        let map = MappedFile::open(assay_path(assay))?;
        let table = Table::read(mapped_text(&map)?, '\t')?;
        let assay = Assay::new(&table, false)?;
        if assay.rows != first.rows || assay.names != first.names {
            return Err(invalid("assay row or column names differ across tables"));
        }
        assay.write(&mut x, &table)?;
    }
    x.slot("names")?;
    x.text(assays)?;
    x.null()?;
    write_list_slots(&mut x, "SimpleList")?;
    x.class("SimpleAssays", "SummarizedExperiment")?;
    x.null()?;
    x.slot("NAMES")?;
    x.text(&ids)?;
    x.slot("metadata")?;
    x.vector(19, 0)?;
    x.class("SummarizedExperiment", "SummarizedExperiment")?;
    x.null()?;
    Ok(x.out)
}

/// Raw CSV metadata or an equivalent one-row sheet assembled from CLI flags.
pub enum SampleSheet<'a> {
    Csv(&'a str),
    Single([&'a str; 4]),
}

impl SampleSheet<'_> {
    fn table(&self) -> io::Result<Table<'_>> {
        match self {
            Self::Csv(text) => Table::read(text, ','),
            Self::Single(values) => {
                if values.iter().any(|s| !s.is_ascii() || s.contains('\0')) {
                    return Err(invalid("RDS sample metadata requires ASCII text without NUL bytes"));
                }
                Ok(Table {
                    names: SAMPLE_COLUMNS.iter().map(|s| Cow::Borrowed(*s)).collect(),
                    columns: values.iter().map(|s| vec![cell(s)]).collect(),
                })
            }
        }
    }
}

/// Write each RDS from the merged tables. Gene and transcript work overlap,
/// and a failed serialization leaves no file at that destination. Returns the
/// reasons for files left out because their tables are outside the verified format.
pub fn write_all(dir: &Path, sheet: SampleSheet<'_>) -> io::Result<Vec<io::Error>> {
    let samples = sheet.table();
    let write = |kind: &str, assays: &[&str], map| {
        let name = format!("{PREFIX}{kind}.SummarizedExperiment.rds");
        let path = dir.join(&name);
        let temp = dir.join(format!(".{name}.{}.tmp", std::process::id()));
        let file = File::options().create_new(true).write(true).open(&temp)?;
        let result = (|| {
            let samples = samples.as_ref().map_err(|e| invalid(&e.to_string()))?;
            let writer = GzipWriter::new(BufWriter::with_capacity(128 * 1024, file))?;
            let mut xdr = write_xdr(BufWriter::with_capacity(64 * 1024, writer), dir, samples, kind, assays, map)?;
            xdr.flush()?;
            xdr.into_inner().map_err(|e| e.into_error())?.finish()?;
            fs::rename(&temp, &path)
        })();
        if result.is_err() {
            let _ = fs::remove_file(temp);
            let _ = fs::remove_file(path);
        }
        result.map_err(|error: io::Error| io::Error::new(error.kind(), format!("{name}: {error}")))
    };
    let results = std::thread::scope(|scope| {
        let gene = scope.spawn(|| write(
            "gene", &["counts", "counts_length_scaled", "counts_scaled", "lengths", "tpm"], "tx2gene",
        ));
        let transcript = write("transcript", &["counts", "lengths", "tpm"], "tx2gene_augmented");
        [gene.join().expect("gene RDS writer panicked"), transcript]
    });
    let mut skipped = Vec::new();
    for result in results {
        match result {
            Err(e) if e.kind() == io::ErrorKind::InvalidData => skipped.push(e),
            other => other?,
        }
    }
    Ok(skipped)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unsupported_tables_are_skipped_and_io_failures_are_not() {
        let dir = std::env::temp_dir().join(format!("bmb-se-skip-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let path = |kind: &str| dir.join(format!("{PREFIX}{kind}.SummarizedExperiment.rds"));
        fs::write(path("gene"), "from an earlier run").unwrap();
        let skipped = write_all(&dir, SampleSheet::Single(["s", "/r\u{e9}ads/1.fq", "2.fq", "auto"])).unwrap();
        assert_eq!(skipped.len(), 2);
        assert_eq!(fs::read_dir(&dir).unwrap().count(), 0);
        // The merged tables are missing.
        assert!(write_all(&dir, SampleSheet::Single(["s", "1.fq", "2.fq", "auto"])).is_err());
        assert_eq!(fs::read_dir(&dir).unwrap().count(), 0);
        fs::remove_dir(&dir).unwrap();
    }

    /// The .rds files come from nf-core's own R scripts and container, run on these tables:
    /// lanes of one sample, an all-NA column, integer and real assays, and quoted names.
    #[test]
    fn two_samples_match_the_r_scripts() {
        let golden = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/two-samples");
        let dir = std::env::temp_dir().join(format!("bmb-se-two-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        for entry in fs::read_dir(&golden).unwrap() {
            let path = entry.unwrap().path();
            if path.extension().is_some_and(|e| e == "tsv") {
                fs::copy(&path, dir.join(path.file_name().unwrap())).unwrap();
            }
        }
        let sheet = fs::read_to_string(golden.join("samples.csv")).unwrap();
        assert!(write_all(&dir, SampleSheet::Csv(&sheet)).unwrap().is_empty());
        for kind in ["gene", "transcript"] {
            let read = |dir: &Path| {
                let mut data = Vec::new();
                let path = dir.join(format!("{PREFIX}{kind}.SummarizedExperiment.rds"));
                let mut file = bmb_io::gzip::GzReader::open(&path).unwrap();
                io::Read::read_to_end(&mut file, &mut data).unwrap();
                data
            };
            assert!(read(&golden) == read(&dir), "{kind}");
        }
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn metadata_aggregates_lanes_and_reorders_numeric_sample_ids() {
        let t = Table::read(concat!(
            "sample,fastq_1,fastq_2,strandedness,group,unused\n",
            "2,\"z,1.fq\",z2.fq,auto,09,NA\n",
            "10,c1.fq,c2.fq,reverse,08,NA\n",
            "2,a1.fq,a2.fq,auto,09,NA\n",
        ), ',').unwrap();
        let m = metadata(&t, &["10", "2"]).unwrap();
        assert_eq!(m.active, [0, 1, 2, 3, 4]);
        assert_eq!(m.value(1, 0).unwrap(), cell("c1.fq"));
        assert_eq!(m.value(1, 1).unwrap(), cell("z,1.fq,a1.fq"));
        assert_eq!(m.value(3, 1).unwrap(), cell("auto"));
        assert_eq!(m.value(4, 1).unwrap(), cell("9"));
        assert!(metadata(&t, &["010", "2"]).is_err());
    }

    #[test]
    fn row_metadata_omits_na_before_pasting_and_sets_unmatched_to_na() {
        let t = Table::read(concat!(
            "transcript_id\tgene_id\tgene_name\n",
            "t1\tg1\tNA\n",
            "t2\tg1\tABC-1 / A&B\n",
            "t3\tg2\tNA\n",
        ), '\t').unwrap();
        let m = metadata(&t, &["g2", "g1"]).unwrap();
        assert_eq!(m.value(0, 0).unwrap(), None);
        assert_eq!(m.value(0, 1).unwrap(), cell("t2"));
        assert_eq!(m.value(2, 0).unwrap(), None);
        assert_eq!(m.value(2, 1).unwrap(), cell("ABC-1 / A&B"));
    }

    #[test]
    fn assay_keeps_integer_and_double_columns_with_typed_missing_values() {
        let t = Table::read("tx\tgene_id\t10\t2\nt1\tg1\t1\t0.5\nt2\tg2\tNA\tNA\n", '\t').unwrap();
        let assay = Assay::new(&t, true).unwrap();
        assert_eq!(assay.names, ["10", "2"]);
        let mut x = Xdr::new(Vec::new()).unwrap();
        assay.write(&mut x, &t).unwrap();
        // VECSXP data frame header, an integer column (1, NA),
        // and a double column (0.5, NA), all in big endian.
        assert_eq!(&x.out[32..72], &[
            0, 0, 3, 19, 0, 0, 0, 2,
            0, 0, 0, 13, 0, 0, 0, 2, 0, 0, 0, 1, 128, 0, 0, 0,
            0, 0, 0, 14, 0, 0, 0, 2, 63, 224, 0, 0, 0, 0, 0, 0,
        ]);
        assert_eq!(&x.out[72..80], &R_NA_REAL.to_be_bytes());
    }

    #[test]
    fn xdr_encodes_symbols_strings_and_na() {
        let mut x = Xdr::new(Vec::new()).unwrap();
        x.slot("a").unwrap();
        x.text(&[""]).unwrap();
        x.slot("a").unwrap();
        x.strings(16, [None].into_iter()).unwrap();
        x.null().unwrap();
        assert_eq!(x.out, concat!(
            "X\n\0\0\0\x03\0\x04\x03\x03\0\x03\x05\0\0\0\0\x0eANSI_X3.4-1968",
            "\0\0\x04\x02\0\0\0\x01\0\x04\0\x09\0\0\0\x01a",
            "\0\0\0\x10\0\0\0\x01\0\x04\0\x09\0\0\0\0",
        ).as_bytes().iter().copied().chain([
            0, 0, 4, 2, 0, 0, 1, 255, 0, 0, 0, 16, 0, 0, 0, 1,
            0, 0, 0, 9, 255, 255, 255, 255, 0, 0, 0, 254,
        ]).collect::<Vec<_>>());
    }
}
