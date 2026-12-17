//! Exact STAR 2.7.11b GTF parser and annotation table generator.
//!
//! Matches `GTF.cpp` and `GTF_transcriptGeneSJ.cpp` byte-for-byte, generating:
//! - `exonGeTrInfo.tab`
//! - `geneInfo.tab`
//! - `transcriptInfo.tab`
//! - `exonInfo.tab`
//! - `sjdbList.fromGTF.out.tab`

use std::collections::{BTreeSet, HashMap};
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::Path;

use rayon::prelude::*;

use crate::index::StarIndex;
use crate::params::StarParams;

/// One row of `sjdbList.fromGTF.out.tab`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GtfJunction {
    pub chr: String,
    pub start_1based: u64,
    pub end_1based: u64,
    pub strand: char,
    pub genes_1based: BTreeSet<u64>,
}

/// One row of `geneInfo.tab`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GeneRecord {
    pub id: String,
    pub name: String,
    pub biotype: String,
}

/// One row of `transcriptInfo.tab`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TranscriptRecord {
    pub id: String,
    pub start: u64,
    pub end: u64,
    pub end_max: u64,
    pub strand: u8,
    pub exon_count: u64,
    pub exon_offset: u64,
    pub gene_idx: u64,
}

/// One row of `exonInfo.tab`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExonRecord {
    pub rel_start: u64,
    pub rel_end: u64,
    pub cum_len: u64,
}

/// One row of `exonGeTrInfo.tab`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExonGeTrRecord {
    pub start: u64,
    pub end: u64,
    pub strand: u8,
    pub gene_idx: u64,
    pub orig_tr_idx: u64,
}

/// All annotation tables derived from a GTF file.
#[derive(Debug, Clone)]
pub struct GtfTables {
    pub genes: Vec<GeneRecord>,
    pub transcripts: Vec<TranscriptRecord>,
    pub exons: Vec<ExonRecord>,
    pub exon_ge_tr: Vec<ExonGeTrRecord>,
    pub junctions: Vec<GtfJunction>,
}

impl GtfTables {
    pub fn solo_features(&self) -> Vec<(String, String, String)> {
        self.genes
            .iter()
            .map(|g| {
                (
                    g.id.clone(),
                    if g.name.is_empty() {
                        g.id.clone()
                    } else {
                        g.name.clone()
                    },
                    "Gene Expression".into(),
                )
            })
            .collect()
    }
}

/// A transcript first seen in one chunk of the GTF.
struct ChunkTranscript {
    id: String,
    /// For exons without a transcript: the exon's position in the chunk. STAR ends the made-up
    /// name with the exon's number in the whole file.
    unnamed_exon: Option<usize>,
    strand: u8,
}

/// Exons of one chunk, with transcripts and genes numbered in the order the chunk names them.
#[derive(Default)]
struct ExonChunk {
    transcripts: Vec<ChunkTranscript>,
    genes: Vec<GeneRecord>,
    // [exT, exS, exE, exG] matching `enum {exT, exS, exE, exG, exL}` in GTF.h.
    exons: Vec<[u64; 4]>,
}

/// Parse whole GTF lines with the rules of `GTF.cpp`.
fn parse_exons(text: &str, index: &StarIndex, params: &StarParams) -> ExonChunk {
    let tr_tag = params.sjdb_gtf_tag_exon_parent_transcript.as_str();
    let ge_tag = params.sjdb_gtf_tag_exon_parent_gene.as_str();
    let mut chunk = ExonChunk::default();
    let mut transcript_id_num: HashMap<String, u64> = HashMap::new();
    let mut gene_id_num: HashMap<String, u64> = HashMap::new();
    let mut buf_attr = String::new();

    for line in text.split('\n') {
        // Parse the first 8 whitespace-separated tokens, retaining the exact remainder of the line
        // (`GTF.cpp` L71–93).
        let bytes = line.as_bytes();
        let mut pos = 0usize;
        let Some(chr_tok) = next_ws_token(bytes, &mut pos) else {
            continue;
        };
        if chr_tok.starts_with('#') {
            continue;
        }
        let Some(_source_tok) = next_ws_token(bytes, &mut pos) else {
            continue;
        };
        let Some(feature_tok) = next_ws_token(bytes, &mut pos) else {
            continue;
        };
        if feature_tok != params.sjdb_gtf_feature_exon {
            continue;
        }

        let chr1_owned: String;
        let chr1: &str = match params.sjdb_gtf_chr_prefix.as_deref() {
            Some(pref) if pref != "-" => {
                chr1_owned = format!("{pref}{chr_tok}");
                &chr1_owned
            }
            _ => chr_tok,
        };
        let Some(&chr_idx) = index.chr_name_index.get(chr1) else {
            continue;
        };

        let Some(ex1_tok) = next_ws_token(bytes, &mut pos) else {
            continue;
        };
        let Some(ex2_tok) = next_ws_token(bytes, &mut pos) else {
            continue;
        };
        let Some(_score_tok) = next_ws_token(bytes, &mut pos) else {
            continue;
        };
        let Some(str_tok) = next_ws_token(bytes, &mut pos) else {
            continue;
        };
        let Some(_frame_tok) = next_ws_token(bytes, &mut pos) else {
            continue;
        };

        let ex1: u64 = ex1_tok.parse().unwrap_or(0);
        let ex2: u64 = ex2_tok.parse().unwrap_or(0);
        if ex2 > index.chr_length[chr_idx] {
            continue;
        }
        let str1 = str_tok.as_bytes().first().copied().unwrap_or(b'.');

        // Remainder of line after token 8 (`GTF.cpp` L93–97).
        buf_attr.clear();
        for &b in &bytes[pos..] {
            let c = match b {
                b';' | b'=' | b'\t' | b'"' => ' ',
                _ => b as char,
            };
            buf_attr.push(c);
        }

        let last_attr = |tags: &[String]| {
            tags.iter()
                .rev()
                .find_map(|tag| find_gtf_attr(&buf_attr, tag))
        };
        let add_transcript = |transcripts: &mut Vec<ChunkTranscript>, id, unnamed_exon| {
            transcripts.push(ChunkTranscript {
                id,
                unnamed_exon,
                strand: match str1 {
                    b'+' => 1,
                    b'-' => 2,
                    _ => 0,
                },
            });
            transcripts.len() as u64 - 1
        };
        let tr_idx = match find_gtf_attr(&buf_attr, tr_tag) {
            Some(id) => match transcript_id_num.get(id) {
                Some(&existing) => existing,
                None => {
                    let idx = add_transcript(&mut chunk.transcripts, id.to_owned(), None);
                    transcript_id_num.insert(id.to_owned(), idx);
                    idx
                }
            },
            None => add_transcript(
                &mut chunk.transcripts,
                format!("tr_{chr1}_{ex1}_{ex2}_"),
                Some(chunk.exons.len()),
            ),
        };

        let ge_id = find_gtf_attr(&buf_attr, ge_tag).unwrap_or("MissingGeneID");
        let ge_idx = match gene_id_num.get(ge_id) {
            Some(&existing) => existing,
            None => {
                let idx = chunk.genes.len() as u64;
                gene_id_num.insert(ge_id.to_owned(), idx);
                chunk.genes.push(GeneRecord {
                    id: ge_id.to_owned(),
                    name: last_attr(&params.sjdb_gtf_tag_exon_parent_gene_name)
                        .unwrap_or(ge_id)
                        .to_owned(),
                    biotype: last_attr(&params.sjdb_gtf_tag_exon_parent_gene_type)
                        .unwrap_or("MissingGeneType")
                        .to_owned(),
                });
                idx
            }
        };

        let chr_off = index.chr_start[chr_idx];
        chunk
            .exons
            .push([tr_idx, ex1 + chr_off - 1, ex2 + chr_off - 1, ge_idx]);
    }
    chunk
}

/// Split `bytes` after line ends, into pieces of about `size`.
fn line_chunks(mut bytes: &[u8], size: usize) -> Vec<&[u8]> {
    let mut chunks = Vec::new();
    while bytes.len() > size {
        let Some(end) = bytes[size - 1..].iter().position(|&b| b == b'\n') else {
            break;
        };
        let (chunk, rest) = bytes.split_at(size + end);
        chunks.push(chunk);
        bytes = rest;
    }
    chunks.push(bytes);
    chunks
}

/// Parse `gtf_path` against `index` using STAR's exact rules (`GTF.cpp` + `GTF_transcriptGeneSJ.cpp`).
pub fn parse_gtf(gtf_path: &Path, index: &StarIndex, params: &StarParams) -> io::Result<GtfTables> {
    parse_gtf_in_chunks(gtf_path, index, params, 1 << 20)
}

fn parse_gtf_in_chunks(
    gtf_path: &Path,
    index: &StarIndex,
    params: &StarParams,
    chunk_size: usize,
) -> io::Result<GtfTables> {
    let gtf = fs::read(gtf_path)?;
    let chunks: Vec<ExonChunk> = line_chunks(&gtf, chunk_size)
        .into_par_iter()
        .map(|chunk| {
            let text = std::str::from_utf8(chunk)
                .map_err(|err| io::Error::new(io::ErrorKind::InvalidData, err))?;
            Ok(parse_exons(text, index, params))
        })
        .collect::<io::Result<_>>()?;
    drop(gtf);

    // Number transcripts and genes in the order the whole file names them.
    let mut transcript_id_num: HashMap<String, u64> = HashMap::new();
    let mut gene_id_num: HashMap<String, u64> = HashMap::new();
    let mut transcript_id: Vec<String> = Vec::new();
    let mut transcript_strand: Vec<u8> = Vec::new();
    let mut genes: Vec<GeneRecord> = Vec::new();
    let mut exon_loci: Vec<[u64; 4]> = Vec::with_capacity(chunks.iter().map(|c| c.exons.len()).sum());
    for chunk in chunks {
        let transcript_nums: Vec<u64> = chunk
            .transcripts
            .into_iter()
            .map(|transcript| {
                let id = match transcript.unnamed_exon {
                    Some(exon) => format!("{}{}", transcript.id, exon_loci.len() + exon),
                    None => transcript.id,
                };
                *transcript_id_num.entry(id).or_insert_with_key(|id| {
                    transcript_id.push(id.clone());
                    transcript_strand.push(transcript.strand);
                    transcript_id.len() as u64 - 1
                })
            })
            .collect();
        let gene_nums: Vec<u64> = chunk
            .genes
            .into_iter()
            .map(|gene| {
                *gene_id_num.entry(gene.id.clone()).or_insert_with(|| {
                    genes.push(gene);
                    genes.len() as u64 - 1
                })
            })
            .collect();
        exon_loci.extend(chunk.exons.iter().map(|&[tr, start, end, gene]| {
            [transcript_nums[tr as usize], start, end, gene_nums[gene as usize]]
        }));
    }

    if exon_loci.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("no valid exon lines found in GTF {}", gtf_path.display()),
        ));
    }

    let exon_n = exon_loci.len();

    // Sort exon_loci by (exT, exS) (`GTF_transcriptGeneSJ.cpp` L31: funCompareUint2).
    exon_loci.par_sort_by_key(|e| (e[0], e[1]));

    // 1. exonGeTrInfo.tab: sorted by (exS, exE, strand, geneIdx, origTrIdx) (`L35–53`).
    let mut exon_ge_tr: Vec<ExonGeTrRecord> = exon_loci
        .iter()
        .map(|e| ExonGeTrRecord {
            start: e[1],
            end: e[2],
            strand: transcript_strand[e[0] as usize],
            gene_idx: e[3],
            orig_tr_idx: e[0],
        })
        .collect();
    exon_ge_tr.par_sort_by_key(|r| (r.start, r.end, r.strand, r.gene_idx, r.orig_tr_idx));

    // 2. transcriptInfo.tab + exonInfo.tab (`L64–113`).
    // Each entry: [trS, trE, trID, exS, exE, geID]
    let mut extr_loci: Vec<[u64; 6]> = vec![[0; 6]; exon_n];
    let mut trex1 = 0usize;
    for iex in 0..=exon_n {
        if iex == exon_n || exon_loci[iex][0] != exon_loci[trex1][0] {
            let tr_end = exon_loci[iex - 1][2];
            for row in &mut extr_loci[trex1..iex] {
                row[1] = tr_end;
            }
            if iex == exon_n {
                break;
            }
            trex1 = iex;
        }
        extr_loci[iex][0] = exon_loci[trex1][1];
        extr_loci[iex][2] = exon_loci[iex][0];
        extr_loci[iex][3] = exon_loci[iex][1];
        extr_loci[iex][4] = exon_loci[iex][2];
        extr_loci[iex][5] = exon_loci[iex][3];
    }
    // `funCompareArrays<uint64, 5>`: sort by first 5 elements (trS, trE, trID, exS, exE).
    extr_loci.par_sort_by_key(|r| (r[0], r[1], r[2], r[3], r[4]));

    let mut transcripts = Vec::with_capacity(transcript_id.len());
    let mut exons = Vec::with_capacity(exon_n);
    let mut trid = extr_loci[0][2];
    let mut trex = 0usize;
    let mut trstart = extr_loci[0][0];
    let mut trend = extr_loci[0][1];
    let mut exlen = 0u64;

    for iex in 0..=exon_n {
        if iex == exon_n || extr_loci[iex][2] != trid {
            transcripts.push(TranscriptRecord {
                id: transcript_id[trid as usize].clone(),
                start: extr_loci[iex - 1][0],
                end: extr_loci[iex - 1][1],
                end_max: trend,
                strand: transcript_strand[trid as usize],
                exon_count: (iex - trex) as u64,
                exon_offset: trex as u64,
                gene_idx: extr_loci[iex - 1][5],
            });
            if iex == exon_n {
                break;
            }
            trid = extr_loci[iex][2];
            trstart = extr_loci[iex][0];
            trex = iex;
            trend = trend.max(extr_loci[iex - 1][1]);
            exlen = 0;
        }
        exons.push(ExonRecord {
            rel_start: extr_loci[iex][3] - trstart,
            rel_end: extr_loci[iex][4] - trstart,
            cum_len: exlen,
        });
        exlen += extr_loci[iex][4] - extr_loci[iex][3] + 1;
    }

    // 3. Splice junctions (`L115–171`).
    // [sjStart, sjEnd, strand, gene_1based]
    let mut sj_loci: Vec<[u64; 4]> = Vec::new();
    let mut tr_id_n = exon_loci[0][0];
    for iex in 1..exon_n {
        if tr_id_n == exon_loci[iex][0] {
            if exon_loci[iex][1] > exon_loci[iex - 1][2] + 1 {
                sj_loci.push([
                    exon_loci[iex - 1][2] + 1,
                    exon_loci[iex][1] - 1,
                    transcript_strand[tr_id_n as usize] as u64,
                    exon_loci[iex][3] + 1,
                ]);
            }
        } else {
            tr_id_n = exon_loci[iex][0];
        }
    }
    // `GTF_transcriptGeneSJ.cpp` L140: qsort with `funCompareUint2` -> sort by (sjStart, sjEnd).
    sj_loci.par_sort_by_key(|s| (s[0], s[1]));

    const STRAND_CHARS: [char; 3] = ['.', '+', '-'];
    let mut junctions: Vec<GtfJunction> = Vec::new();
    for ii in 0..sj_loci.len() {
        let cur = sj_loci[ii];
        let is_new = ii == 0
            || cur[0] != sj_loci[ii - 1][0]
            || cur[1] != sj_loci[ii - 1][1]
            || cur[2] != sj_loci[ii - 1][2];
        if is_new {
            let chr_idx = index.chr_bin[(cur[0] >> index.g_chr_bin_nbits) as usize] as usize;
            let mut genes_set = BTreeSet::new();
            genes_set.insert(cur[3]);
            junctions.push(GtfJunction {
                chr: index.chr_name[chr_idx].clone(),
                start_1based: cur[0] + 1 - index.chr_start[chr_idx],
                end_1based: cur[1] + 1 - index.chr_start[chr_idx],
                strand: STRAND_CHARS[cur[2] as usize],
                genes_1based: genes_set,
            });
        } else if let Some(last) = junctions.last_mut() {
            last.genes_1based.insert(cur[3]);
        }
    }

    Ok(GtfTables {
        genes,
        transcripts,
        exons,
        exon_ge_tr,
        junctions,
    })
}

/// Write all 5 STAR `_STARgenome/` GTF tables to `out_dir`.
pub fn write_gtf_tables(tables: &GtfTables, out_dir: &Path) -> io::Result<()> {
    fs::create_dir_all(out_dir)?;

    {
        let mut w = BufWriter::new(File::create(out_dir.join("exonGeTrInfo.tab"))?);
        writeln!(w, "{}", tables.exon_ge_tr.len())?;
        for r in &tables.exon_ge_tr {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}",
                r.start, r.end, r.strand, r.gene_idx, r.orig_tr_idx
            )?;
        }
    }
    {
        let mut w = BufWriter::new(File::create(out_dir.join("geneInfo.tab"))?);
        writeln!(w, "{}", tables.genes.len())?;
        for g in &tables.genes {
            writeln!(w, "{}\t{}\t{}", g.id, g.name, g.biotype)?;
        }
    }
    {
        let mut w = BufWriter::new(File::create(out_dir.join("transcriptInfo.tab"))?);
        writeln!(w, "{}", tables.transcripts.len())?;
        for t in &tables.transcripts {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                t.id, t.start, t.end, t.end_max, t.strand, t.exon_count, t.exon_offset, t.gene_idx
            )?;
        }
    }
    {
        let mut w = BufWriter::new(File::create(out_dir.join("exonInfo.tab"))?);
        writeln!(w, "{}", tables.exons.len())?;
        for e in &tables.exons {
            writeln!(w, "{}\t{}\t{}", e.rel_start, e.rel_end, e.cum_len)?;
        }
    }
    {
        let mut w = BufWriter::new(File::create(out_dir.join("sjdbList.fromGTF.out.tab"))?);
        for j in &tables.junctions {
            write!(
                w,
                "{}\t{}\t{}\t{}\t",
                j.chr, j.start_1based, j.end_1based, j.strand
            )?;
            let mut it = j.genes_1based.iter();
            if let Some(first) = it.next() {
                write!(w, "{first}")?;
                for g in it {
                    write!(w, ",{g}")?;
                }
            }
            writeln!(w)?;
        }
    }
    Ok(())
}

/// Extract next ASCII-whitespace-delimited token from `bytes`, advancing `pos` to the byte
/// immediately after the token (matching `istringstream >> token`).
fn next_ws_token<'a>(bytes: &'a [u8], pos: &mut usize) -> Option<&'a str> {
    while *pos < bytes.len() && bytes[*pos].is_ascii_whitespace() {
        *pos += 1;
    }
    if *pos >= bytes.len() {
        return None;
    }
    let start = *pos;
    while *pos < bytes.len() && !bytes[*pos].is_ascii_whitespace() {
        *pos += 1;
    }
    std::str::from_utf8(&bytes[start..*pos]).ok()
}

/// Exact replica of `GTF.cpp` L106–111 attribute lookup on the space-normalized attribute column.
fn find_gtf_attr<'a>(attr_str: &'a str, key: &str) -> Option<&'a str> {
    // Search for `" <key> "` inside `attr_str`.
    let bytes = attr_str.as_bytes();
    let kbytes = key.as_bytes();
    let klen = kbytes.len();
    if bytes.len() < klen + 2 {
        return None;
    }
    let mut i = 0usize;
    let found = loop {
        if i + klen + 2 > bytes.len() {
            return None;
        }
        if bytes[i] == b' ' && &bytes[i + 1..i + 1 + klen] == kbytes && bytes[i + 1 + klen] == b' '
        {
            break i;
        }
        i += 1;
    };
    let mut val_start = found + klen + 1;
    while val_start < bytes.len() && bytes[val_start] == b' ' {
        val_start += 1;
    }
    if val_start >= bytes.len() {
        return None;
    }
    let mut val_end = val_start;
    while val_end < bytes.len() && bytes[val_end] != b' ' {
        val_end += 1;
    }
    Some(&attr_str[val_start..val_end])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn find_gtf_attr_matches_cpp() {
        let s = " gene_id  ENSG000001.1   transcript_id  ENST000001.1   gene_type  protein_coding   gene_name  ABC1  ";
        assert_eq!(find_gtf_attr(s, "gene_id"), Some("ENSG000001.1"));
        assert_eq!(find_gtf_attr(s, "transcript_id"), Some("ENST000001.1"));
        assert_eq!(find_gtf_attr(s, "gene_type"), Some("protein_coding"));
        assert_eq!(find_gtf_attr(s, "gene_name"), Some("ABC1"));
        assert_eq!(find_gtf_attr(s, "gene_biotype"), None);
    }

    #[test]
    fn chunk_size_does_not_change_the_tables() {
        let genome_dir =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../bmb/tests/fixtures/rnaseq-spill/index");
        let mut params = StarParams::rnaseq_preset();
        let index = StarIndex::load(&genome_dir, &mut params).unwrap();
        let path = std::env::temp_dir().join(format!("bmb-gtf-chunks-{}.gtf", std::process::id()));
        // Transcripts and genes that span chunks, exons without either, and skipped lines. The
        // fifth exon gives a name that STAR also makes up for the fourth.
        fs::write(
            &path,
            "#!comment\n\
             chr1\tT\tgene\t1\t900\t.\t+\t.\tgene_id \"G1\";\n\
             chr1\tT\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_type \"a\";\n\
             chr1\tT\texon\t301\t400\t.\t-\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_name \"two\";\n\
             chr1\tT\texon\t401\t500\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_type \"b\";\n\
             chr1\tT\texon\t501\t550\t.\t+\t.\tgene_id \"G3\";\n\
             chr1\tT\texon\t601\t650\t.\t-\t.\ttranscript_id \"tr_chr1_501_550_3\";\n\
             chrUn\tT\texon\t1\t50\t.\t+\t.\tgene_id \"G9\"; transcript_id \"T9\";\n\
             chr1\tT\texon\t701\t750\t.\t.\t.\tnote \"caf\u{e9}\";",
        )
        .unwrap();
        let tables =
            |size| format!("{:?}", parse_gtf_in_chunks(&path, &index, &params, size).unwrap());
        let whole = parse_gtf(&path, &index, &params).unwrap();
        let ids: Vec<_> = whole.transcripts.iter().map(|t| (t.id.as_str(), t.strand)).collect();
        assert_eq!(
            ids,
            [("T1", 1), ("T2", 2), ("tr_chr1_501_550_3", 1), ("tr_chr1_701_750_5", 0)]
        );
        let genes: Vec<_> = whole
            .genes
            .iter()
            .map(|g| [g.id.as_str(), &g.name, &g.biotype])
            .collect();
        assert_eq!(
            genes,
            [
                ["G1", "G1", "a"],
                ["G2", "two", "MissingGeneType"],
                ["G3", "G3", "MissingGeneType"],
                ["MissingGeneID", "MissingGeneID", "MissingGeneType"],
            ]
        );
        for size in [1, 100, 200, 400] {
            assert_eq!(tables(size), format!("{whole:?}"), "chunks of {size} bytes");
        }
        fs::remove_file(path).unwrap();
    }
}
