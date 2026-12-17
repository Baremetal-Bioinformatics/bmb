//! Alignments to transcripts, in a compact form.
//!
//! A read often fits many transcripts, and a [`Transcript`] is over a kilobyte.

use crate::bam::sam_flag;
use crate::params::{SamAttr, StarParams};
use crate::seed::EncodedRead;
use crate::stitch::{Exon, Transcript};

/// The alignments of one read to transcripts (`alignT[0..nAlignT]`), in STAR's order.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Projections {
    hits: Vec<Hit>,
    blocks: Vec<Block>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct Hit {
    transcript: u32,
    first_block: u32,
    strand: u8,
    primary: bool,
}

/// An ungapped piece of an alignment, in transcript coordinates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Block {
    pub r_start: u32,
    pub g_start: u32,
    pub len: u32,
    pub i_frag: u8,
    /// `canonSJ` between this block and the next one.
    pub gap: i8,
}

impl Block {
    pub fn end(&self) -> u32 {
        self.g_start + self.len
    }
}

/// What the BAM record of one mate would say about its alignment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MateAlignment {
    pub transcript: u32,
    pub pos: i32,
    pub flag: u16,
    /// -1 without an aligned mate, like `mate_pos`.
    pub mate_transcript: i32,
    pub mate_pos: i32,
    pub tlen: i32,
    /// Transcript bases from the first aligned base to the last.
    pub ref_span: u32,
    /// The `HI` tag, if the records have one.
    pub hit_index: Option<u32>,
}

impl Projections {
    pub fn len(&self) -> usize {
        self.hits.len()
    }

    pub fn is_empty(&self) -> bool {
        self.hits.is_empty()
    }

    pub(crate) fn clear(&mut self) {
        self.hits.clear();
        self.blocks.clear();
    }

    /// Select the primary alignment.
    pub(crate) fn set_primary(&mut self, i: usize) {
        self.hits[i].primary = true;
    }

    /// Add the alignment whose blocks `fill` appends, unless it returns `false`.
    pub(crate) fn push_with(
        &mut self,
        transcript: u32,
        strand: u8,
        fill: impl FnOnce(&mut Vec<Block>) -> bool,
    ) {
        let first = self.blocks.len();
        if fill(&mut self.blocks) {
            let first_block = first as u32;
            self.hits.push(Hit { transcript, first_block, strand, primary: false });
        } else {
            self.blocks.truncate(first);
        }
    }

    fn iter(&self) -> impl Iterator<Item = (&Hit, &[Block])> {
        let ends = self.hits.iter().skip(1).map(|hit| hit.first_block as usize);
        self.hits
            .iter()
            .zip(ends.chain([self.blocks.len()]))
            .map(|(hit, end)| (hit, &self.blocks[hit.first_block as usize..end]))
    }

    /// The same alignments as STAR holds them.
    pub fn to_transcripts(&self) -> Vec<Transcript> {
        self.iter()
            .map(|(hit, blocks)| {
                let mut transcript = Transcript {
                    n_exons: blocks.len(),
                    chr: hit.transcript,
                    strand: hit.strand,
                    primary_flag: hit.primary,
                    ..Transcript::default()
                };
                for (i, block) in blocks.iter().enumerate() {
                    transcript.exons[i] = Exon {
                        r_start: block.r_start as usize,
                        g_start: block.g_start as u64,
                        len: block.len as usize,
                        i_frag: block.i_frag,
                        sj_a: 0,
                    };
                    transcript.canon_sj[i] = block.gap;
                }
                transcript
            })
            .collect()
    }

    /// Visit each mate of each alignment as the transcriptome BAM would describe it,
    /// in the same order.
    pub fn visit_mates(
        &self,
        read: &EncodedRead,
        params: &StarParams,
        mut visit: impl FnMut(MateAlignment),
    ) {
        let has_index = params.out_sam_attr_order_quant.contains(&SamAttr::Hi);
        for (i, (hit, blocks)) in self.iter().enumerate() {
            let last = blocks.len() - 1;
            let mates = match blocks[..last].iter().position(|block| block.gap == -3) {
                Some(end) => [&blocks[..=end], &blocks[end + 1..]],
                None => [blocks, &[]],
            };
            let paired = !mates[1].is_empty();
            let tlens = match params.out_sam_tlen {
                _ if !paired => [0, 0],
                1 => {
                    let tlen = blocks[last].end().wrapping_sub(blocks[0].g_start) as i32;
                    [tlen, -tlen]
                }
                2 => {
                    let [left, right] = mates;
                    let end = blocks[last].end().max(left[left.len() - 1].end());
                    let starts = [left[0].g_start, right[0].g_start];
                    let tlen = (end - starts[0].min(starts[1])) as i32;
                    if starts[0] <= starts[1] { [tlen, -tlen] } else { [-tlen, tlen] }
                }
                _ => [0, 0],
            };
            for (m, blocks) in mates.into_iter().take(1 + paired as usize).enumerate() {
                visit(MateAlignment {
                    transcript: hit.transcript,
                    pos: blocks[0].g_start as i32,
                    flag: sam_flag(
                        read,
                        params,
                        hit.strand,
                        hit.primary,
                        blocks[0].i_frag,
                        paired,
                    ),
                    mate_transcript: if paired { hit.transcript as i32 } else { -1 },
                    mate_pos: if paired { mates[1 - m][0].g_start as i32 } else { -1 },
                    tlen: tlens[m],
                    ref_span: blocks[blocks.len() - 1].end() - blocks[0].g_start,
                    hit_index: has_index.then(|| i as u32 + params.out_sam_attr_ih_start),
                });
            }
        }
    }
}

impl<'a> FromIterator<&'a Transcript> for Projections {
    fn from_iter<T: IntoIterator<Item = &'a Transcript>>(transcripts: T) -> Self {
        let mut projections = Self::default();
        for transcript in transcripts {
            projections.push_with(transcript.chr, transcript.strand, |blocks| {
                let gaps = transcript.canon_sj;
                let exons = transcript.exons[..transcript.n_exons].iter().zip(gaps);
                blocks.extend(exons.map(|(exon, gap)| Block {
                    r_start: exon.r_start as u32,
                    g_start: exon.g_start as u32,
                    len: exon.len as u32,
                    i_frag: exon.i_frag,
                    gap,
                }));
                true
            });
            if transcript.primary_flag {
                projections.set_primary(projections.len() - 1);
            }
        }
        projections
    }
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use bmb_io::bam::{RecordView, read_raw_record};

    use super::*;
    use crate::bam::encode_mapped_read_transcriptome_bam;
    use crate::index::StarIndex;

    #[test]
    fn mates_match_the_bam_records() {
        let mut params = StarParams::rnaseq_preset();
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../bmb/tests/fixtures/rnaseq-spill/index");
        let index = StarIndex::load(&path, &mut params).unwrap();
        let mut state = 7u64;
        let mut below = |n: u64| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) % n
        };
        for round in 0..3000 {
            params.out_sam_tlen = [1, 2, 1, 0][below(4) as usize];
            params.out_sam_attr_order_quant =
                [vec![SamAttr::Nh, SamAttr::Hi], vec![SamAttr::Nh]][below(8).min(1) as usize ^ 1]
                    .clone();
            let single = below(5) == 0;
            let mate2 = (!single).then(|| (vec![b'C'; 60], vec![b'I'; 60]));
            let filter = if below(6) == 0 { b'Y' } else { b'N' };
            let name = b"read".to_vec();
            let read = EncodedRead::encode(
                name, filter, true, vec![b'A'; 60], vec![b'I'; 60], mate2, &params,
            );
            let transcripts: Vec<_> = (0..1 + below(4))
                .map(|_| {
                    let strand = below(2) as u8;
                    let mates = if single { 1 } else { 1 + below(2) as usize };
                    let mut tr = Transcript {
                        chr: below(3) as u32,
                        strand,
                        primary_flag: below(3) == 0,
                        ..Transcript::default()
                    };
                    let only = below(2) as usize;
                    for m in 0..mates {
                        let side = if single {
                            0
                        } else if mates == 2 {
                            m
                        } else {
                            only
                        };
                        let mut r = side * 61 + below(5) as usize;
                        let mut g = 100 + below(300);
                        let pieces = 1 + below(3) as usize;
                        for p in 0..pieces {
                            let len = 8 + below(8) as usize;
                            tr.exons[tr.n_exons] = Exon {
                                r_start: r,
                                g_start: g,
                                len,
                                i_frag: (side as u8) ^ (strand * !single as u8),
                                sj_a: 0,
                            };
                            let insertion = below(2) == 0;
                            (r, g) = (r + len, g + len as u64);
                            if insertion { r += 2 } else { g += 3 }
                            if p + 1 < pieces || m + 1 < mates {
                                tr.canon_sj[tr.n_exons] = match p + 1 < pieces {
                                    true if insertion => -2,
                                    true => -1,
                                    false => -3,
                                };
                            }
                            tr.n_exons += 1;
                        }
                    }
                    tr
                })
                .collect();
            let projections: Projections = transcripts.iter().collect();
            assert_eq!(projections.to_transcripts(), transcripts);

            let mut bam = Vec::new();
            encode_mapped_read_transcriptome_bam(&read, &transcripts, &index, &params, &mut bam);
            let (mut input, mut raw, mut expected) = (bam.as_slice(), Vec::new(), Vec::new());
            while read_raw_record(&mut input, &mut raw).unwrap() {
                let record = RecordView::new(&raw).unwrap();
                // NH and HI take a byte each.
                let aux = record.aux().unwrap();
                let hit_index = (aux.get(4..6) == Some(b"HI")).then(|| aux[7] as u32);
                expected.push(MateAlignment {
                    transcript: record.ref_id() as u32,
                    pos: record.pos(),
                    flag: record.flag(),
                    mate_transcript: record.mate_ref_id(),
                    mate_pos: record.mate_pos(),
                    tlen: record.tlen(),
                    ref_span: record.reference_length(),
                    hit_index,
                });
            }
            let mut mates = Vec::new();
            projections.visit_mates(&read, &params, |mate| mates.push(mate));
            assert_eq!(mates, expected, "round {round}");
        }
    }
}
