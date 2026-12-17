//! STAR 2.7.11b BAM header & record encoder (`samHeaders.cpp`, `ReadAlign_alignBAM.cpp`,
//! `BAMfunctions.h`, `BAMfunctions.cpp`, `SequenceFuns.cpp`).
//!
//! Uses `bmb_io::bam` header structures and compact BAM integer tag typing identical
//! to STAR's `bamAttrArrayWriteInt`.

use std::fmt::Write as _;

use bmb_io::bam::{Header, Reference, reg2bin};

use crate::filter::mapq_from_ntr;
use crate::index::StarIndex;
use crate::params::{SamAttr, StarParams};
use crate::seed::EncodedRead;
use crate::stitch::Transcript;

const GENOME_NUM_TO_NT: [u8; 6] = *b"ACGTNN";
const SJ_SAM_ANNOTATED_MOTIF_SHIFT: i8 = 20;

/// Build genomic BAM header (`samHeaders.cpp` L22–107).
pub fn build_genomic_header(index: &StarIndex, params: &StarParams) -> Header {
    let mut text = String::new();
    text.push_str("@HD\tVN:1.4\n");
    for i in 0..index.n_chr_real {
        let _ = writeln!(
            text,
            "@SQ\tSN:{}\tLN:{}",
            index.chr_name[i], index.chr_length[i]
        );
    }
    text.push_str("@PG\tID:STAR\tPN:STAR\tVN:2.7.11b\tCL:bmb-star\n");
    if let Some(rg_line) = &params.out_sam_attr_rg_line {
        let _ = writeln!(text, "@RG\t{rg_line}");
    }
    if let Some(co) = &params.command_line_co {
        let _ = writeln!(text, "@CO\tuser command line: {co}");
    }

    let refs: Vec<Reference> = (0..index.n_chr_real)
        .map(|i| Reference {
            name: index.chr_name[i].as_bytes().to_vec(),
            len: index.chr_length[i] as u32,
        })
        .collect();

    Header {
        text: text.into_bytes(),
        refs,
    }
}

/// Build transcriptome BAM header (`samHeaders.cpp` L8–20).
///
/// Exact STAR 2.7.11b format: `@SQ` lines for every transcript followed by `@RG` lines
/// (if `--outSAMattrRGline` is set). No `@HD`, no `@PG`, no `@CO`!
pub fn build_transcriptome_header(
    tr_ids: &[String],
    tr_lens: &[u32],
    params: &StarParams,
) -> Header {
    debug_assert_eq!(tr_ids.len(), tr_lens.len());
    let mut text = String::with_capacity(tr_ids.len() * 32);
    for (id, &len) in tr_ids.iter().zip(tr_lens.iter()) {
        let _ = writeln!(text, "@SQ\tSN:{id}\tLN:{len}");
    }
    if let Some(rg_line) = &params.out_sam_attr_rg_line {
        let _ = writeln!(text, "@RG\t{rg_line}");
    }

    let refs: Vec<Reference> = tr_ids
        .iter()
        .zip(tr_lens.iter())
        .map(|(id, &len)| Reference {
            name: id.as_bytes().to_vec(),
            len,
        })
        .collect();

    Header {
        text: text.into_bytes(),
        refs,
    }
}

/// Encode all mapped transcriptome BAM records for a single read
/// (`ReadAlign_quantTranscriptome.cpp` L71–76), appending `block_size`-prefixed raw BAM records
/// to `out` with `tr_chr_start = 0` and `params.out_sam_attr_order_quant` (`[NH, HI, (RG)]`).
pub fn encode_mapped_read_transcriptome_bam(
    read: &EncodedRead,
    tr_alignments: &[Transcript],
    index: &StarIndex,
    params: &StarParams,
    out: &mut Vec<u8>,
) {
    let n_align_t = tr_alignments.len();
    for (i_tr, tr) in tr_alignments.iter().enumerate() {
        encode_transcript_bam(
            read,
            tr,
            n_align_t,
            i_tr,
            0,
            index,
            &params.out_sam_attr_order_quant,
            params,
            out,
        );
    }
}

/// Encode all mapped genomic BAM records for a single read (`ReadAlign_outputAlignments.cpp` L168–204,
/// `ReadAlign_alignBAM.cpp` L47–614), appending `block_size`-prefixed raw BAM records to `out`.
pub fn encode_mapped_read_bam(
    read: &EncodedRead,
    alignments: &[Transcript],
    index: &StarIndex,
    params: &StarParams,
    out: &mut Vec<u8>,
) {
    let n_tr_out = alignments.len();
    let n_tr_write = n_tr_out.min(params.out_sam_mult_nmax);
    for (i_tr, tr) in alignments.iter().take(n_tr_write).enumerate() {
        let chr_start = index.chr_start[tr.chr as usize];
        encode_transcript_bam(
            read,
            tr,
            n_tr_out,
            i_tr,
            chr_start,
            index,
            &params.out_sam_attr_order,
            params,
            out,
        );
    }
}

/// FLAG of one mate of an alignment. `both` says whether the alignment has both mates.
pub(crate) fn sam_flag(
    read: &EncodedRead,
    params: &StarParams,
    strand: u8,
    primary: bool,
    mate: u8,
    both: bool,
) -> u16 {
    let paired = read.read_n_mates == 2;
    let mut flag = match (paired, both) {
        (true, true) => 0x0001 | 0x0002,
        (true, false) => 0x0001 | 0x0008,
        (false, _) => 0,
    };
    if read.read_filter == b'Y' {
        flag |= 0x200;
    }
    if !primary {
        flag |= 0x100;
    }
    let strand = strand as u16;
    let reverse = if mate == 0 { strand } else { 1 - strand };
    flag |= reverse * 0x10;
    if both {
        flag |= (1 - reverse) * 0x20;
    }
    if paired {
        flag |= if mate == 0 { 0x0040 } else { 0x0080 };
    }
    (flag & params.out_sam_flag_and) | params.out_sam_flag_or
}

/// Encode one `Transcript` (1 or 2 mate records) into `out` with 4-byte `block_size` prefixes.
/// Exact port of `ReadAlign::alignBAM` for mapped alignments (`alignType == -1`).
#[allow(clippy::too_many_arguments)]
pub fn encode_transcript_bam(
    read: &EncodedRead,
    tr: &Transcript,
    n_tr_out: usize,
    i_tr_out: usize,
    tr_chr_start: u64,
    index: &StarIndex,
    attr_order: &[SamAttr],
    params: &StarParams,
    out: &mut Vec<u8>,
) {
    let flag_paired = read.read_n_mates == 2;

    let mut i_ex_mate = tr.n_exons - 1;
    let mut n_mates = 1usize;
    for (i, &csj) in tr.canon_sj.iter().enumerate().take(tr.n_exons - 1) {
        if csj == -3 {
            i_ex_mate = i;
            n_mates = 2;
            break;
        }
    }

    let (t_len_v2, left_most_mate) = if n_mates > 1 && params.out_sam_tlen == 2 {
        let last = tr.n_exons - 1;
        let end_max = (tr.exons[last].g_start + tr.exons[last].len as u64)
            .max(tr.exons[i_ex_mate].g_start + tr.exons[i_ex_mate].len as u64);
        let beg_min = tr.exons[0].g_start.min(tr.exons[i_ex_mate + 1].g_start);
        let lm = if tr.exons[0].g_start <= tr.exons[i_ex_mate + 1].g_start {
            0usize
        } else {
            1usize
        };
        ((end_max - beg_min) as i32, lm)
    } else {
        (0i32, 0usize)
    };

    let left_mate = if flag_paired {
        tr.strand as usize
    } else {
        0usize
    };
    let mapq = mapq_from_ntr(n_tr_out, params.out_sam_mapq_unique);
    let qname = &read.name;
    let l_read_name = qname.len() + 1;

    let mut cigar: Vec<u32> = Vec::with_capacity(32);
    let mut aux: Vec<u8> = Vec::with_capacity(128);
    let mut sj_motif: Vec<i8> = Vec::new();
    let mut sj_intron: Vec<i32> = Vec::new();
    let mut seq_tmp: Vec<u8> = Vec::new();
    let mut qual_tmp: Vec<u8> = Vec::new();

    for imate in 0..n_mates {
        cigar.clear();
        aux.clear();
        sj_motif.clear();
        sj_intron.clear();

        let i_ex1 = if imate == 0 { 0 } else { i_ex_mate + 1 };
        let i_ex2 = if imate == 0 {
            i_ex_mate
        } else {
            tr.n_exons - 1
        };
        let mate = tr.exons[i_ex1].i_frag as usize;
        let sam_flag = sam_flag(
            read,
            params,
            tr.strand,
            tr.primary_flag,
            tr.exons[i_ex1].i_frag,
            n_mates == 2,
        );

        // CIGAR (`ReadAlign_alignBAM.cpp` L235–274, no 5'/3' clipping -> trimL = 0).
        let left_mate_len = read.read_length[left_mate];
        let trim_l1 = tr.exons[i_ex1].r_start
            - if tr.exons[i_ex1].r_start < left_mate_len {
                0
            } else {
                left_mate_len + 1
            };
        if trim_l1 > 0 {
            cigar.push(((trim_l1 as u32) << 4) | 4); // S = 4
        }

        for ii in i_ex1..=i_ex2 {
            if ii > i_ex1 {
                let gap_g =
                    tr.exons[ii].g_start - (tr.exons[ii - 1].g_start + tr.exons[ii - 1].len as u64);
                let gap_r = tr.exons[ii].r_start - tr.exons[ii - 1].r_start - tr.exons[ii - 1].len;
                if gap_r > 0 {
                    cigar.push(((gap_r as u32) << 4) | 1); // I = 1
                }
                if tr.canon_sj[ii - 1] >= 0 || tr.sj_annot[ii - 1] == 1 {
                    cigar.push(((gap_g as u32) << 4) | 3); // N = 3
                    sj_motif.push(
                        tr.canon_sj[ii - 1]
                            + if tr.sj_annot[ii - 1] == 0 {
                                0
                            } else {
                                SJ_SAM_ANNOTATED_MOTIF_SHIFT
                            },
                    );
                    sj_intron.push(
                        (tr.exons[ii - 1].g_start + tr.exons[ii - 1].len as u64 + 1 - tr_chr_start)
                            as i32,
                    );
                    sj_intron.push((tr.exons[ii].g_start - tr_chr_start) as i32);
                } else if gap_g > 0 {
                    cigar.push(((gap_g as u32) << 4) | 2); // D = 2
                }
            }
            if tr.exons[ii].len > 0 {
                cigar.push((tr.exons[ii].len as u32) << 4); // M = 0
            }
        }

        if sj_motif.is_empty() {
            sj_motif.push(-1);
            sj_intron.push(-1);
        }

        let mate_orig_len = read.read_length[mate];
        let trim_r1 = if tr.exons[i_ex1].r_start < left_mate_len {
            left_mate_len
        } else {
            left_mate_len + 1 + mate_orig_len
        } - tr.exons[i_ex2].r_start
            - tr.exons[i_ex2].len;
        if trim_r1 > 0 {
            cigar.push(((trim_r1 as u32) << 4) | 4); // S = 4
        }

        // Auxiliary tags (`ReadAlign_alignBAM.cpp` L286–334).
        let mut nm_md: Option<(u32, String)> = None;
        for &attr in attr_order {
            match attr {
                SamAttr::Nh => write_bam_int_tag(&mut aux, *b"NH", n_tr_out as i64),
                SamAttr::Hi => write_bam_int_tag(
                    &mut aux,
                    *b"HI",
                    (i_tr_out as u32 + params.out_sam_attr_ih_start) as i64,
                ),
                SamAttr::As => write_bam_int_tag(&mut aux, *b"AS", tr.max_score as i64),
                SamAttr::NmLower => write_bam_int_tag(&mut aux, *b"nM", tr.n_mm as i64),
                SamAttr::Nm => {
                    let (nm, _) =
                        nm_md.get_or_insert_with(|| sam_attr_nm_md(read, tr, i_ex1, i_ex2, index));
                    write_bam_int_tag(&mut aux, *b"NM", *nm as i64);
                }
                SamAttr::Md => {
                    let (_, md) =
                        nm_md.get_or_insert_with(|| sam_attr_nm_md(read, tr, i_ex1, i_ex2, index));
                    write_bam_str_tag(&mut aux, *b"MD", md.as_bytes());
                }
                SamAttr::Rg => {
                    if let Some(rg_id) = &params.out_sam_attr_rg_id {
                        write_bam_str_tag(&mut aux, *b"RG", rg_id.as_bytes());
                    }
                }
                SamAttr::Xs => {
                    if tr.sj_motif_strand == 1 {
                        write_bam_char_tag(&mut aux, *b"XS", b'+');
                    } else if tr.sj_motif_strand == 2 {
                        write_bam_char_tag(&mut aux, *b"XS", b'-');
                    }
                }
                SamAttr::Jm => {
                    aux.extend_from_slice(b"jMBc");
                    aux.extend_from_slice(&(sj_motif.len() as i32).to_le_bytes());
                    for &v in &sj_motif {
                        aux.push(v as u8);
                    }
                }
                SamAttr::Ji => {
                    aux.extend_from_slice(b"jIBi");
                    aux.extend_from_slice(&(sj_intron.len() as i32).to_le_bytes());
                    for &v in &sj_intron {
                        aux.extend_from_slice(&v.to_le_bytes());
                    }
                }
            }
        }

        // Sequence & quality orientation (`ReadAlign_alignBAM.cpp` L488–514).
        let (seq_slice, qual_slice): (&[u8], &[u8]) = if mate == tr.strand as usize {
            (&read.seq_raw[mate], &read.qual_raw[mate])
        } else {
            seq_tmp.clear();
            seq_tmp.resize(mate_orig_len, 0);
            rev_complement_nucleotides(&read.seq_raw[mate], &mut seq_tmp);
            qual_tmp.clear();
            qual_tmp.extend(read.qual_raw[mate].iter().rev().copied());
            (&seq_tmp, &qual_tmp)
        };

        let seq_packed_len = mate_orig_len.div_ceil(2);
        let block_size =
            32 + l_read_name + cigar.len() * 4 + seq_packed_len + mate_orig_len + aux.len();

        out.extend_from_slice(&(block_size as u32).to_le_bytes());

        // Core 32 bytes (`L521–579`).
        let ref_id = tr.chr as i32;
        let pos = (tr.exons[i_ex1].g_start - tr_chr_start) as i32;
        let end_pos = (tr.exons[i_ex2].g_start + tr.exons[i_ex2].len as u64 - tr_chr_start) as i64;
        let bin = reg2bin(pos as i64, end_pos) as u32;
        let bin_mq_nl = (bin << 16) | ((mapq as u32) << 8) | (l_read_name as u32);
        let flag_nc = ((sam_flag as u32) << 16) | (cigar.len() as u32);
        let l_seq = mate_orig_len as u32;
        let next_ref_id = if n_mates > 1 { ref_id } else { -1i32 };
        let next_pos = if n_mates > 1 {
            let other_ex = if imate == 0 { i_ex_mate + 1 } else { 0 };
            (tr.exons[other_ex].g_start - tr_chr_start) as i32
        } else {
            -1i32
        };
        let tlen: i32 = if n_mates > 1 {
            if params.out_sam_tlen == 1 {
                let last = tr.n_exons - 1;
                let end = tr.exons[last].g_start + tr.exons[last].len as u64;
                // Negative if the second mate ends before the first one starts.
                let t = end.wrapping_sub(tr.exons[0].g_start) as i32;
                if imate == 0 { t } else { -t }
            } else if imate == left_most_mate {
                t_len_v2
            } else {
                -t_len_v2
            }
        } else {
            0
        };

        out.extend_from_slice(&ref_id.to_le_bytes());
        out.extend_from_slice(&pos.to_le_bytes());
        out.extend_from_slice(&bin_mq_nl.to_le_bytes());
        out.extend_from_slice(&flag_nc.to_le_bytes());
        out.extend_from_slice(&l_seq.to_le_bytes());
        out.extend_from_slice(&next_ref_id.to_le_bytes());
        out.extend_from_slice(&next_pos.to_le_bytes());
        out.extend_from_slice(&tlen.to_le_bytes());

        // QNAME + NUL.
        out.extend_from_slice(qname);
        out.push(0);

        // CIGAR.
        for &c in &cigar {
            out.extend_from_slice(&c.to_le_bytes());
        }

        // Packed 4-bit SEQ.
        pack_bam_seq(seq_slice, out);

        // QUAL (Phred - 33, or 0xFF if FASTA).
        if read.is_fastq {
            for &q in qual_slice {
                out.push(q.wrapping_sub(33));
            }
        } else {
            out.extend(std::iter::repeat_n(0xFFu8, mate_orig_len));
        }

        // Aux tags.
        out.extend_from_slice(&aux);
    }
}

/// Exact port of `ReadAlign::samAttrNM_MD` (`ReadAlign_alignBAM.cpp` L9–45).
pub fn sam_attr_nm_md(
    read: &EncodedRead,
    tr: &Transcript,
    i_ex1: usize,
    i_ex2: usize,
    index: &StarIndex,
) -> (u32, String) {
    let r_seq = if tr.ro_str == 0 {
        &read.read1[0]
    } else {
        &read.read1[2]
    };
    let g = index.genome();
    let mut md = String::new();
    let mut match_n = 0u32;
    let mut n_mm = 0u32;
    let mut n_i = 0u32;
    let mut n_d = 0u32;

    for iex in i_ex1..=i_ex2 {
        let ex = tr.exons[iex];
        for ii in 0..ex.len {
            let r1 = r_seq[ex.r_start + ii];
            let g1 = g[ex.g_start as usize + ii];
            if r1 != g1 || r1 == 4 || g1 == 4 {
                n_mm += 1;
                let _ = write!(md, "{match_n}");
                md.push(GENOME_NUM_TO_NT[g1 as usize] as char);
                match_n = 0;
            } else {
                match_n += 1;
            }
        }
        if iex < i_ex2 {
            let next = tr.exons[iex + 1];
            if tr.canon_sj[iex] < 0 {
                n_d += (next.g_start - (ex.g_start + ex.len as u64)) as u32;
            }
            n_i += (next.r_start - ex.r_start - ex.len) as u32;
            if tr.canon_sj[iex] == -1 {
                let _ = write!(md, "{match_n}^");
                for gg in (ex.g_start + ex.len as u64)..next.g_start {
                    md.push(GENOME_NUM_TO_NT[g[gg as usize] as usize] as char);
                }
                match_n = 0;
            }
        }
    }
    let _ = write!(md, "{match_n}");
    (n_mm + n_i + n_d, md)
}

/// Compact BAM integer tag writer (`BAMfunctions.h` L44–77).
#[inline]
pub fn write_bam_int_tag(out: &mut Vec<u8>, tag: [u8; 2], x: i64) {
    out.extend_from_slice(&tag);
    if x < 0 {
        if x >= -127 {
            out.push(b'c');
            out.push((x as i8) as u8);
        } else if x >= -32767 {
            out.push(b's');
            out.extend_from_slice(&(x as i16).to_le_bytes());
        } else {
            out.push(b'i');
            out.extend_from_slice(&(x as i32).to_le_bytes());
        }
    } else if x <= 255 {
        out.push(b'C');
        out.push(x as u8);
    } else if x <= 65535 {
        out.push(b'S');
        out.extend_from_slice(&(x as u16).to_le_bytes());
    } else {
        out.push(b'I');
        out.extend_from_slice(&(x as u32).to_le_bytes());
    }
}

#[inline]
pub fn write_bam_char_tag(out: &mut Vec<u8>, tag: [u8; 2], c: u8) {
    out.extend_from_slice(&tag);
    out.push(b'A');
    out.push(c);
}

#[inline]
pub fn write_bam_str_tag(out: &mut Vec<u8>, tag: [u8; 2], s: &[u8]) {
    out.extend_from_slice(&tag);
    out.push(b'Z');
    out.extend_from_slice(s);
    out.push(0);
}

/// Reverse-complement ASCII sequence preserving IUPAC codes (`SequenceFuns.cpp` L16–54).
pub fn rev_complement_nucleotides(src: &[u8], dst: &mut [u8]) {
    let n = src.len();
    for jj in 0..n {
        dst[jj] = match src[n - 1 - jj] {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'N' => b'N',
            b'R' => b'Y',
            b'Y' => b'R',
            b'K' => b'M',
            b'M' => b'K',
            b'S' => b'S',
            b'W' => b'W',
            b'B' => b'V',
            b'D' => b'H',
            b'V' => b'B',
            b'H' => b'D',
            b'a' => b't',
            b'c' => b'g',
            b'g' => b'c',
            b't' => b'a',
            b'n' => b'n',
            b'r' => b'y',
            b'y' => b'r',
            b'k' => b'm',
            b'm' => b'k',
            b's' => b's',
            b'w' => b'w',
            b'b' => b'v',
            b'd' => b'h',
            b'v' => b'b',
            b'h' => b'd',
            other => other,
        };
    }
}

#[inline]
fn nucl_to_bam(c: u8) -> u8 {
    match c {
        b'=' => 0,
        b'A' | b'a' => 1,
        b'C' | b'c' => 2,
        b'M' | b'm' => 3,
        b'G' | b'g' => 4,
        b'R' | b'r' => 5,
        b'S' | b's' => 6,
        b'V' | b'v' => 7,
        b'T' | b't' => 8,
        b'W' | b'w' => 9,
        b'Y' | b'y' => 10,
        b'H' | b'h' => 11,
        b'K' | b'k' => 12,
        b'D' | b'd' => 13,
        b'B' | b'b' => 14,
        _ => 15,
    }
}

fn pack_bam_seq(seq: &[u8], out: &mut Vec<u8>) {
    let pairs = seq.len() / 2;
    for i in 0..pairs {
        out.push((nucl_to_bam(seq[2 * i]) << 4) | nucl_to_bam(seq[2 * i + 1]));
    }
    if seq.len() % 2 == 1 {
        out.push(nucl_to_bam(seq[seq.len() - 1]) << 4);
    }
}
