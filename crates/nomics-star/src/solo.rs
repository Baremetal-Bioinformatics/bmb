//! STARsolo 10x v3 Gene counting on the final pass of the STAR mapper.
use crate::fastq::SoloFastqSource;
use crate::gtf::GtfTables;
use crate::index::StarIndex;
use crate::params::StarParams;
use crate::runner::{AlignRunSummary, MappingOptions, run_alignment_with_options};
use crate::seed::EncodedRead;
use crate::sink::{AlignOutputSink, AlignmentOutput, MappedRead};
use crate::stitch::Transcript;
use crate::transcriptome::Transcriptome;
use nomics_solo::{Report, SoloReadEvent, SoloStream, SoloStreamConfig};
use std::{io, path::PathBuf};

impl Transcriptome {
    /// Append forward-strand Gene feature IDs for an alignment (lowercase gx).
    /// STAR 2.7.11b Transcriptome_classifyAlign.cpp tests transcript concordance.
    /// Indels keep the current exon and splice junctions must join adjacent exons exactly.
    pub fn solo_gene_ids(&self, a: &Transcript, genes: &mut Vec<u32>) {
        let blocks = &a.exons[..a.n_exons];
        let Some(last) = blocks.last() else { return };
        let end = last.g_start + last.len as u64 - 1;
        let after = self.tr_s.partition_point(|&s| s <= blocks[0].g_start);
        for t in (0..after).rev() {
            // trEmax may describe earlier transcripts. STAR tests it after
            // visiting the current transcript, before moving to the previous one.
            if t + 1 < after && self.tr_e_max[t + 1] < end {
                break;
            }
            if self.tr_e[t] < end || a.strand != u8::from(self.tr_str[t] != 1) {
                continue;
            }
            let start = self.tr_s[t];
            let offset = 2 * self.tr_ex_i[t] as usize;
            let exons = &self.ex_se[offset..offset + 2 * self.tr_ex_n[t] as usize];
            let mut exon = 0;
            let mut prev_end = 0;
            let concordant = blocks.iter().enumerate().all(|(i, b)| {
                let Some(rel) = b.g_start.checked_sub(start) else {
                    return false;
                };
                let s = rel as u32;
                if i == 0 || a.canon_sj[i - 1] == -3 {
                    // binarySearch_leLeft: take the leftmost equal boundary.
                    let j = exons.partition_point(|&x| x < s);
                    if exons.get(j) == Some(&s) {
                        exon = j / 2;
                    } else if j == 0 || j == exons.len() {
                        return false;
                    } else {
                        exon = (j - 1) / 2;
                    }
                } else if a.canon_sj[i - 1] >= 0 {
                    if prev_end != exons[2 * exon + 1] || exons.get(2 * exon + 2) != Some(&s) {
                        return false;
                    }
                    exon += 1;
                }
                prev_end = s + b.len as u32 - 1;
                prev_end <= exons[2 * exon + 1]
            });
            if concordant {
                genes.push(self.tr_gene[t]);
            }
        }
        genes.sort_unstable();
        genes.dedup();
    }
}

struct GeneSink {
    whitelist: PathBuf,
    output: PathBuf,
    expected_cells: u32,
    threads: usize,
    annotation: Option<Transcriptome>,
    stream: Option<SoloStream>,
}

impl AlignOutputSink for GeneSink {
    fn alignment_output(&self) -> AlignmentOutput {
        AlignmentOutput::Genomic
    }
    fn on_annotation(&mut self, tables: Option<&GtfTables>) -> io::Result<()> {
        let tables = tables.ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "STARsolo requires sjdb_gtf_file",
            )
        })?;
        self.annotation = Some(Transcriptome::from_gtf_tables(tables));
        self.stream = Some(SoloStream::new(SoloStreamConfig {
            whitelist: self.whitelist.clone(),
            features: tables.solo_features(),
            output: self.output.clone(),
            expected_cells: self.expected_cells,
            threads: self.threads,
        })?);
        Ok(())
    }

    fn on_batch(
        &mut self,
        reads: &[EncodedRead],
        mapped: &[MappedRead],
        _: &StarIndex,
        _: Option<&Transcriptome>,
        _: &StarParams,
    ) -> io::Result<()> {
        let stream = self.stream.as_mut().unwrap();
        let annotation = self.annotation.as_ref().unwrap();
        let mut genes = Vec::new();
        for m in mapped {
            let r = &reads[m.read_idx];
            let (seq, qual) = r.solo_barcode.as_ref().unwrap();
            genes.clear();
            for a in &m.genomic {
                annotation.solo_gene_ids(a, &mut genes);
            }
            stream.push(SoloReadEvent {
                cb_seq: &seq[..16],
                cb_qual: &qual[..16],
                umi_seq: &seq[16..],
                umi_qual: &qual[16..],
                rna_qual: &r.qual_raw[0],
                nh: m.genomic.len() as u32,
                gene_ids: &genes,
            })?;
        }
        Ok(())
    }
}

/// Run with `StarParams::scrnaseq_preset()`, sjdb_gtf_file, and an optional GPU wavefront backend.
pub fn run_solo(
    index: &mut StarIndex,
    params: &mut StarParams,
    source: &mut SoloFastqSource,
    whitelist: PathBuf,
    output: PathBuf,
    expected_cells: u32,
    options: MappingOptions<'_>,
) -> io::Result<(AlignRunSummary, Report)> {
    let mut sink = GeneSink {
        whitelist,
        output,
        expected_cells,
        threads: params.run_thread_n,
        annotation: None,
        stream: None,
    };
    let summary = run_alignment_with_options(index, params, source, &mut sink, false, options)?;
    Ok((summary, sink.stream.unwrap().finish()?))
}
