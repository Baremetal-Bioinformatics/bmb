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
use crate::stitch::{BasePairs, Transcript};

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

    for imate in 0..n_mates {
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

        // The block size and the fixed fields go here once all is known.
        let start = out.len();
        out.extend_from_slice(&[0; 36]);

        // QNAME + NUL.
        out.extend_from_slice(qname);
        out.push(0);

        // CIGAR (`ReadAlign_alignBAM.cpp` L235–274, no 5'/3' clipping -> trimL = 0).
        let cigar_start = out.len();
        let mut cigar = |len: usize, op: u32| {
            out.extend_from_slice(&(((len as u32) << 4) | op).to_le_bytes());
        };
        let is_junction = |ii: usize| tr.canon_sj[ii] >= 0 || tr.sj_annot[ii] == 1;
        let left_mate_len = read.read_length[left_mate];
        let trim_l1 = tr.exons[i_ex1].r_start
            - if tr.exons[i_ex1].r_start < left_mate_len {
                0
            } else {
                left_mate_len + 1
            };
        if trim_l1 > 0 {
            cigar(trim_l1, 4); // S
        }

        for ii in i_ex1..=i_ex2 {
            if ii > i_ex1 {
                let gap_g =
                    tr.exons[ii].g_start - (tr.exons[ii - 1].g_start + tr.exons[ii - 1].len as u64);
                let gap_r = tr.exons[ii].r_start - tr.exons[ii - 1].r_start - tr.exons[ii - 1].len;
                if gap_r > 0 {
                    cigar(gap_r, 1); // I
                }
                if is_junction(ii - 1) {
                    cigar(gap_g as usize, 3); // N
                } else if gap_g > 0 {
                    cigar(gap_g as usize, 2); // D
                }
            }
            if tr.exons[ii].len > 0 {
                cigar(tr.exons[ii].len, 0); // M
            }
        }

        let mate_orig_len = read.read_length[mate];
        let trim_r1 = if tr.exons[i_ex1].r_start < left_mate_len {
            left_mate_len
        } else {
            left_mate_len + 1 + mate_orig_len
        } - tr.exons[i_ex2].r_start
            - tr.exons[i_ex2].len;
        if trim_r1 > 0 {
            cigar(trim_r1, 4); // S
        }
        let n_cigar = (out.len() - cigar_start) / 4;

        // SEQ in 4 bits a base, then QUAL (Phred - 33, or 0xFF if FASTA), both oriented
        // like the genome (`ReadAlign_alignBAM.cpp` L488–514).
        let (seq, qual) = (&read.seq_raw[mate][..mate_orig_len], &read.qual_raw[mate][..]);
        let forward = mate == tr.strand as usize;
        if forward {
            pack_bam_seq(seq.iter().map(|&c| BAM_BASE[c as usize]), out);
        } else {
            pack_bam_seq(seq.iter().rev().map(|&c| BAM_COMPLEMENT[c as usize]), out);
        }
        if !read.is_fastq {
            out.resize(out.len() + mate_orig_len, 0xff);
        } else if forward {
            out.extend(qual.iter().map(|q| q.wrapping_sub(33)));
        } else {
            out.extend(qual.iter().rev().map(|q| q.wrapping_sub(33)));
        }

        // Auxiliary tags (`ReadAlign_alignBAM.cpp` L286–334).
        let mut nm_md: Option<(u32, String)> = None;
        for &attr in attr_order {
            match attr {
                SamAttr::Nh => write_bam_int_tag(out, *b"NH", n_tr_out as i64),
                SamAttr::Hi => write_bam_int_tag(
                    out,
                    *b"HI",
                    (i_tr_out as u32 + params.out_sam_attr_ih_start) as i64,
                ),
                SamAttr::As => write_bam_int_tag(out, *b"AS", tr.max_score as i64),
                SamAttr::NmLower => write_bam_int_tag(out, *b"nM", tr.n_mm as i64),
                SamAttr::Nm => {
                    let (nm, _) =
                        nm_md.get_or_insert_with(|| sam_attr_nm_md(read, tr, i_ex1, i_ex2, index));
                    write_bam_int_tag(out, *b"NM", *nm as i64);
                }
                SamAttr::Md => {
                    let (_, md) =
                        nm_md.get_or_insert_with(|| sam_attr_nm_md(read, tr, i_ex1, i_ex2, index));
                    write_bam_str_tag(out, *b"MD", md.as_bytes());
                }
                SamAttr::Rg => {
                    if let Some(rg_id) = &params.out_sam_attr_rg_id {
                        write_bam_str_tag(out, *b"RG", rg_id.as_bytes());
                    }
                }
                SamAttr::Xs => {
                    if tr.sj_motif_strand == 1 {
                        write_bam_char_tag(out, *b"XS", b'+');
                    } else if tr.sj_motif_strand == 2 {
                        write_bam_char_tag(out, *b"XS", b'-');
                    }
                }
                SamAttr::Jm => {
                    let motif = |ii: usize| {
                        let shift = SJ_SAM_ANNOTATED_MOTIF_SHIFT * i8::from(tr.sj_annot[ii] != 0);
                        (tr.canon_sj[ii] + shift) as u8
                    };
                    let count = (i_ex1..i_ex2).filter(|&ii| is_junction(ii)).count();
                    out.extend_from_slice(b"jMBc");
                    out.extend_from_slice(&(count.max(1) as i32).to_le_bytes());
                    out.extend((i_ex1..i_ex2).filter(|&ii| is_junction(ii)).map(motif));
                    if count == 0 {
                        out.push(-1i8 as u8);
                    }
                }
                SamAttr::Ji => {
                    let count = (i_ex1..i_ex2).filter(|&ii| is_junction(ii)).count();
                    out.extend_from_slice(b"jIBi");
                    out.extend_from_slice(&((2 * count).max(1) as i32).to_le_bytes());
                    for ii in (i_ex1..i_ex2).filter(|&ii| is_junction(ii)) {
                        let first = tr.exons[ii].g_start + tr.exons[ii].len as u64 + 1;
                        for end in [first, tr.exons[ii + 1].g_start] {
                            out.extend_from_slice(&((end - tr_chr_start) as i32).to_le_bytes());
                        }
                    }
                    if count == 0 {
                        out.extend_from_slice(&(-1i32).to_le_bytes());
                    }
                }
            }
        }

        // Core 32 bytes (`L521–579`).
        let block_size = out.len() - start - 4;
        let ref_id = tr.chr as i32;
        let pos = (tr.exons[i_ex1].g_start - tr_chr_start) as i32;
        let end_pos = (tr.exons[i_ex2].g_start + tr.exons[i_ex2].len as u64 - tr_chr_start) as i64;
        let bin = reg2bin(pos as i64, end_pos) as u32;
        let bin_mq_nl = (bin << 16) | ((mapq as u32) << 8) | (l_read_name as u32);
        let flag_nc = ((sam_flag as u32) << 16) | (n_cigar as u32);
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

        let fields = [
            block_size as u32,
            ref_id as u32,
            pos as u32,
            bin_mq_nl,
            flag_nc,
            l_seq,
            next_ref_id as u32,
            next_pos as u32,
            tlen as u32,
        ];
        for (to, field) in out[start..start + 36].as_chunks_mut::<4>().0.iter_mut().zip(fields) {
            *to = field.to_le_bytes();
        }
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
        let bases = BasePairs {
            read: &r_seq[ex.r_start..ex.r_start + ex.len],
            genome: &g[ex.g_start as usize..ex.g_start as usize + ex.len],
            forward: true,
        };
        let mut ii = 0;
        while ii < ex.len {
            let run = bases.matches_from(ii);
            match_n += run as u32;
            ii += run;
            if ii == ex.len {
                break;
            }
            let (r1, g1) = bases.at(ii);
            ii += 1;
            if r1 != g1 || r1 == 4 {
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

/// [`nucl_to_bam`] of every byte.
const BAM_BASE: [u8; 256] = {
    let mut table = [0; 256];
    let mut c = 0;
    while c < 256 {
        table[c] = nucl_to_bam(c as u8);
        c += 1;
    }
    table
};

/// [`nucl_to_bam`] of the complement of every byte, with IUPAC codes
/// (`SequenceFuns.cpp` L16–54).
const BAM_COMPLEMENT: [u8; 256] = {
    let mut table = BAM_BASE;
    let pairs = *b"ATCGRYKMBVDH";
    let mut i = 0;
    while i < pairs.len() {
        let (a, b) = (pairs[i], pairs[i + 1]);
        table[a as usize] = nucl_to_bam(b);
        table[b as usize] = nucl_to_bam(a);
        table[a.to_ascii_lowercase() as usize] = nucl_to_bam(b.to_ascii_lowercase());
        table[b.to_ascii_lowercase() as usize] = nucl_to_bam(a.to_ascii_lowercase());
        i += 2;
    }
    table
};

#[inline]
const fn nucl_to_bam(c: u8) -> u8 {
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

fn pack_bam_seq(mut bases: impl ExactSizeIterator<Item = u8>, out: &mut Vec<u8>) {
    let pairs = (0..bases.len().div_ceil(2)).map(|_| {
        let first = bases.next().unwrap_or_default();
        (first << 4) | bases.next().unwrap_or_default()
    });
    out.extend(pairs);
}
