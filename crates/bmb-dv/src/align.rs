//! Pass 1: Triple-buffered streaming GPU minimizer aligner + Rayon stack-banded
//! `±18` Gotoh SW CIGAR traceback + 1-byte-per-base per-contig sequential spill.
//!
//! Zero `unsafe` code; all large GPU-shared buffers come from `bmb_mem::HostBuf`.

use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Condvar, Mutex};
use std::time::Instant;

use bmb_gpu::GpuHostBuf;
use bmb_gpu::dv::{DvAlignScratch, DvPairOutBuf, dv_is_available, minalign_batch};
use bmb_io::gzip::GzReader;
use bmb_mem::HostBuf;
use rayon::prelude::*;

use crate::index::{MinimizerIndex, base_to_2bit};

pub const CHUNK_PAIRS: usize = 1_048_576;
pub const MAX_READ_LEN: usize = 160;
pub const PACKED_HDR_BYTES: usize = 40;

#[derive(Debug, Clone, Copy, Default)]
pub struct CigOp {
    pub len: u32,
    pub op: u8, // 0=M, 1=I, 2=D, 3=S, 4=N
}

#[derive(Debug, Clone)]
pub struct ContigManifest {
    pub cid: usize,
    pub name: String,
    pub len: u32,
    pub n_reads: u64,
}

#[derive(Debug, Clone)]
pub struct Pass1Stats {
    pub total_pairs: u64,
    pub total_mapped: u64,
    pub total_proper: u64,
    pub total_kept: u64,
    pub wall_s: f64,
    pub read_busy_s: f64,
    pub gpu_busy_s: f64,
    pub cpu_busy_s: f64,
    pub manifest: Vec<ContigManifest>,
}

/// Open a FASTQ file transparently supporting gzip (`\x1f\x8b`, via `bmb-io`) or plain text.
fn open_fastq(path: &Path) -> io::Result<Box<dyn BufRead + Send>> {
    let mut probe = [0u8; 2];
    {
        let mut f = File::open(path)?;
        let n = f.read(&mut probe)?;
        if n < 2 {
            return Ok(Box::new(BufReader::new(File::open(path)?)));
        }
    }
    if probe == [0x1f, 0x8b] {
        let gz = GzReader::open_with_depth(path, 64)?;
        Ok(Box::new(BufReader::with_capacity(4 << 20, gz)))
    } else {
        Ok(Box::new(BufReader::with_capacity(4 << 20, File::open(path)?)))
    }
}

#[inline]
fn hash_fastq_qname(hdr: &[u8]) -> io::Result<u64> {
    if hdr.first() != Some(&b'@') {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "malformed FASTQ record: header line does not start with '@'",
        ));
    }
    let body = &hdr[1..];
    let end = body
        .iter()
        .position(|&b| b == b' ' || b == b'\t')
        .unwrap_or(body.len());
    let mut name = &body[..end];
    if name.len() >= 2 && name[name.len() - 2] == b'/' && matches!(name[name.len() - 1], b'1' | b'2')
    {
        name = &name[..name.len() - 2];
    }
    if name.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "malformed FASTQ record: empty read name",
        ));
    }
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for &b in name {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    Ok(h)
}

#[inline]
fn trim_cr(s: &[u8]) -> &[u8] {
    if s.last() == Some(&b'\r') {
        &s[..s.len() - 1]
    } else {
        s
    }
}

/// Peek the first sequence length from a FASTQ file to configure `read_len`.
pub fn detect_read_len(path: &Path) -> io::Result<usize> {
    let mut r = open_fastq(path)?;
    let mut line = Vec::with_capacity(256);
    if r.read_until(b'\n', &mut line)? == 0 {
        return Err(io::Error::new(io::ErrorKind::UnexpectedEof, "empty FASTQ"));
    }
    while matches!(line.last(), Some(b'\n' | b'\r')) {
        line.pop();
    }
    let _ = hash_fastq_qname(&line)?;
    line.clear();
    if r.read_until(b'\n', &mut line)? == 0 {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "truncated FASTQ record",
        ));
    }
    while matches!(line.last(), Some(b'\n' | b'\r')) {
        line.pop();
    }
    let len = line.len();
    if !(21..=MAX_READ_LEN).contains(&len) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("unsupported read length {len} (expected 21..={MAX_READ_LEN})"),
        ));
    }
    Ok(len)
}

const BASE_2BIT_LUT: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    // Sentinel for embedded newlines caught by the O(1) fixed-rlen fast path.
    t[b'\n' as usize] = 0xFF;
    t
};

/// Read up to `max_n` validated FASTQ records from ONE lane into `out_2b`, `out_bq`,
/// and `out_ids` (FNV-1a hash of normalized QNAME). Rejects framing errors, `seq != qual`
/// length mismatches, and variable read lengths instead of truncating or padding.
fn read_fastq_lane_chunk(
    r: &mut (dyn BufRead + Send),
    out_2b: &mut [u8],
    out_bq: &mut [u8],
    out_ids: &mut [u64],
    rlen: usize,
    max_n: usize,
) -> io::Result<usize> {
    let mut line = Vec::with_capacity(512);
    let mut n = 0usize;
    while n < max_n {
        // Fast zero-copy path directly over the 4 MiB BufReader slice
        let mut consumed = 0usize;
        let mut hit_eof = false;
        let mut fast_err: Option<io::Error> = None;
        {
            let buf = r.fill_buf()?;
            if buf.is_empty() {
                hit_eof = true;
            } else {
                let blen = buf.len();
                let mut pos = 0usize;
                while n < max_n && pos < blen {
                    // Find 4 newlines for one complete FASTQ record inside `buf[pos..blen]`.
                    let Some(nl1_rel) = buf[pos..blen].iter().position(|&b| b == b'\n') else {
                        break;
                    };
                    let h_end = pos + nl1_rel;
                    let s_start = h_end + 1;
                    // O(1) fixed-rlen fast check for standard LF-terminated FASTQ lines,
                    // falling back to linear scan on CRLF or length errors.
                    let s_end = if s_start + rlen < blen && buf[s_start + rlen] == b'\n' {
                        s_start + rlen
                    } else {
                        let Some(nl2_rel) = buf[s_start..blen].iter().position(|&b| b == b'\n')
                        else {
                            break;
                        };
                        s_start + nl2_rel
                    };
                    let p_start = s_end + 1;
                    let p_end = if p_start + 1 < blen
                        && buf[p_start] == b'+'
                        && buf[p_start + 1] == b'\n'
                    {
                        p_start + 1
                    } else {
                        let Some(nl3_rel) = buf[p_start..blen].iter().position(|&b| b == b'\n')
                        else {
                            break;
                        };
                        p_start + nl3_rel
                    };
                    let q_start = p_end + 1;
                    let q_end = if q_start + rlen < blen && buf[q_start + rlen] == b'\n' {
                        q_start + rlen
                    } else {
                        let Some(nl4_rel) = buf[q_start..blen].iter().position(|&b| b == b'\n')
                        else {
                            break;
                        };
                        q_start + nl4_rel
                    };

                    let hdr = trim_cr(&buf[pos..h_end]);
                    let seq = trim_cr(&buf[s_start..s_end]);
                    let plus = trim_cr(&buf[p_start..p_end]);
                    let qual = trim_cr(&buf[q_start..q_end]);

                    let id_h = match hash_fastq_qname(hdr) {
                        Ok(h) => h,
                        Err(e) => {
                            fast_err = Some(e);
                            break;
                        }
                    };
                    if plus.first() != Some(&b'+') {
                        fast_err = Some(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "malformed FASTQ record: separator line does not start with '+'",
                        ));
                        break;
                    }
                    if seq.len() != qual.len() {
                        fast_err = Some(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "malformed FASTQ record: sequence length {} != quality length {}",
                                seq.len(),
                                qual.len()
                            ),
                        ));
                        break;
                    }
                    if seq.len() != rlen {
                        fast_err = Some(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "variable/unsupported FASTQ read length {} (expected fixed {rlen})",
                                seq.len()
                            ),
                        ));
                        break;
                    }

                    out_ids[n] = id_h;
                    let sd = &mut out_2b[n * rlen..(n + 1) * rlen];
                    let mut seq_bad = 0u8;
                    for (d, &b) in sd.iter_mut().zip(seq.iter()) {
                        let v = BASE_2BIT_LUT[b as usize];
                        seq_bad |= v;
                        *d = v;
                    }
                    if (seq_bad & 0x80) != 0 {
                        fast_err = Some(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "FASTQ framing error (embedded newline in sequence line)",
                        ));
                        break;
                    }
                    let qd = &mut out_bq[n * rlen..(n + 1) * rlen];
                    let mut qual_has_nl = false;
                    for (d, &q) in qd.iter_mut().zip(qual.iter()) {
                        qual_has_nl |= q == b'\n';
                        *d = q.saturating_sub(33);
                    }
                    if qual_has_nl {
                        fast_err = Some(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "FASTQ framing error (embedded newline in quality line)",
                        ));
                        break;
                    }

                    n += 1;
                    pos = q_end + 1;
                }
                consumed = pos;
            }
        }
        if let Some(e) = fast_err {
            return Err(e);
        }
        if hit_eof {
            break;
        }
        if consumed > 0 {
            r.consume(consumed);
            continue;
        }

        // Boundary fallback: 1 record straddling the BufReader buffer edge (or final record without trailing \n)
        line.clear();
        if r.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        let id_h = hash_fastq_qname(&line)?;

        line.clear();
        if r.read_until(b'\n', &mut line)? == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ record (missing sequence line)",
            ));
        }
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        let seq_len = line.len();
        if seq_len != rlen {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("variable/unsupported FASTQ read length {seq_len} (expected fixed {rlen})"),
            ));
        }
        let sd = &mut out_2b[n * rlen..(n + 1) * rlen];
        for i in 0..rlen {
            sd[i] = base_to_2bit(line[i]);
        }

        line.clear();
        if r.read_until(b'\n', &mut line)? == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ record (missing '+' line)",
            ));
        }
        if line.first() != Some(&b'+') {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "malformed FASTQ record: separator line does not start with '+'",
            ));
        }

        line.clear();
        if r.read_until(b'\n', &mut line)? == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ record (missing quality line)",
            ));
        }
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        if line.len() != seq_len {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "malformed FASTQ record: sequence length {seq_len} != quality length {}",
                    line.len()
                ),
            ));
        }
        let qd = &mut out_bq[n * rlen..(n + 1) * rlen];
        for i in 0..rlen {
            qd[i] = line[i].saturating_sub(33);
        }
        out_ids[n] = id_h;
        n += 1;
    }
    Ok(n)
}

/// Canonical BAM/VCF indel left-alignment for a stack-allocated CIGAR array.
/// Shifts every internal insertion (`op == 1`) and deletion (`op == 2`) leftward
/// while adjacent bases match `ref_contig`, never shrinking a preceding `M` below 1 bp.
fn left_align_cigar_fixed(
    pos: usize,
    q: &[u8],
    ref_c: &[u8],
    cig: &mut [CigOp; 64],
    ncig: &mut usize,
) {
    if *ncig <= 1 {
        return;
    }
    for _ in 0..2 {
        let mut rp = pos;
        let mut qp = 0usize;
        let mut k = 0usize;
        let mut any_shifted = false;
        while k < *ncig {
            match cig[k].op {
                0 => {
                    rp += cig[k].len as usize;
                    qp += cig[k].len as usize;
                }
                1 => {
                    let ilen = cig[k].len as usize;
                    let can_emit_right = (k + 1 < *ncig && cig[k + 1].op == 0) || *ncig < 64;
                    if k > 0 && cig[k - 1].op == 0 && can_emit_right {
                        let mut shifted = 0u32;
                        while cig[k - 1].len > 1
                            && rp > 0
                            && qp > 0
                            && qp + ilen <= q.len()
                            && rp <= ref_c.len()
                            && q[qp + ilen - 1] == ref_c[rp - 1]
                            && q[qp - 1] == ref_c[rp - 1]
                        {
                            rp -= 1;
                            qp -= 1;
                            shifted += 1;
                            cig[k - 1].len -= 1;
                        }
                        if shifted > 0 {
                            any_shifted = true;
                            if k + 1 < *ncig && cig[k + 1].op == 0 {
                                cig[k + 1].len += shifted;
                            } else {
                                for m in (k + 1..*ncig).rev() {
                                    cig[m + 1] = cig[m];
                                }
                                cig[k + 1] = CigOp {
                                    len: shifted,
                                    op: 0,
                                };
                                *ncig += 1;
                            }
                        }
                    }
                    qp += ilen;
                }
                2 => {
                    let dlen = cig[k].len as usize;
                    let can_emit_right = (k + 1 < *ncig && cig[k + 1].op == 0) || *ncig < 64;
                    if k > 0 && cig[k - 1].op == 0 && can_emit_right {
                        let mut shifted = 0u32;
                        while cig[k - 1].len > 1
                            && rp > 0
                            && qp > 0
                            && rp + dlen <= ref_c.len()
                            && ref_c[rp + dlen - 1] == ref_c[rp - 1]
                            && q[qp - 1] == ref_c[rp - 1]
                        {
                            rp -= 1;
                            qp -= 1;
                            shifted += 1;
                            cig[k - 1].len -= 1;
                        }
                        if shifted > 0 {
                            any_shifted = true;
                            if k + 1 < *ncig && cig[k + 1].op == 0 {
                                cig[k + 1].len += shifted;
                            } else {
                                for m in (k + 1..*ncig).rev() {
                                    cig[m + 1] = cig[m];
                                }
                                cig[k + 1] = CigOp {
                                    len: shifted,
                                    op: 0,
                                };
                                *ncig += 1;
                            }
                        }
                    }
                    rp += dlen;
                }
                3 => qp += cig[k].len as usize,
                4 => rp += cig[k].len as usize,
                _ => {}
            }
            k += 1;
        }
        if !any_shifted {
            break;
        }
    }
}

/// Stack-allocated 3-state banded affine-gap local SW (`band = ±18`, ZERO heap allocs!).
/// Matches BWA-MEM default scoring (`+1 / -4 / -6 open / -1 ext / -5 clip`).
pub fn align_read_cigar_cpu(
    q: &[u8],
    ref_contig: &[u8],
    est_pos: i32,
    out_cig: &mut [CigOp; 64],
) -> (u32, u32, usize) {
    const B: i32 = 18;
    const BW: usize = (2 * B + 1) as usize;
    const NEG: i16 = -15_000;

    let l = q.len();
    let clen = ref_contig.len() as i32;
    let mut m_prev = [0i16; BW];
    let mut m_cur = [0i16; BW];
    let mut i_prev = [NEG; BW];
    let mut i_cur = [NEG; BW];
    let mut d_prev = [NEG; BW];
    let mut d_cur = [NEG; BW];
    let mut bt_m = [0u8; MAX_READ_LEN * BW];
    let mut bt_i = [0u8; MAX_READ_LEN * BW];
    let mut bt_d = [0u8; MAX_READ_LEN * BW];

    let mut best_sc: i32 = i32::from(NEG);
    let mut best_i: usize = l - 1;
    let mut best_d: usize = B as usize;

    for (i, &qb) in q.iter().enumerate() {
        let rbase = est_pos + (i as i32) - B;
        let start_floor: i16 = if i == 0 { 0 } else { -5 };
        let row_off = i * BW;

        for d in 0..BW {
            let rj = rbase + (d as i32);
            let sc: i16 = if rj >= 0 && rj < clen {
                let rb = ref_contig[rj as usize];
                if qb < 4 && rb < 4 {
                    if qb == rb { 1 } else { -4 }
                } else {
                    -1
                }
            } else {
                -4
            };

            let mut bm = m_prev[d];
            let mut bms = 0u8;
            if i_prev[d] > bm {
                bm = i_prev[d];
                bms = 1;
            }
            if d_prev[d] > bm {
                bm = d_prev[d];
                bms = 2;
            }
            if start_floor > bm {
                bm = start_floor;
                bms = 3;
            }
            m_cur[d] = bm + sc;
            bt_m[row_off + d] = bms;

            let (ins_v, bi) = if d + 1 < BW {
                let oi = m_prev[d + 1] - 7;
                let ei = i_prev[d + 1] - 1;
                if ei >= oi { (ei, 1u8) } else { (oi, 0u8) }
            } else {
                (NEG, 0u8)
            };
            i_cur[d] = ins_v;
            bt_i[row_off + d] = bi;

            let (del_v, bd) = if d > 0 {
                let od = m_cur[d - 1] - 7;
                let ed = d_cur[d - 1] - 1;
                if ed >= od { (ed, 2u8) } else { (od, 0u8) }
            } else {
                (NEG, 0u8)
            };
            d_cur[d] = del_v;
            bt_d[row_off + d] = bd;

            let end_pen: i32 = if i == l - 1 { 0 } else { -5 };
            let cand = i32::from(m_cur[d]) + end_pen;
            if cand > best_sc {
                best_sc = cand;
                best_i = i;
                best_d = d;
            }
        }
        m_prev = m_cur;
        i_prev = i_cur;
        d_prev = d_cur;
    }

    if best_sc < 10 {
        return (0, 0, 0);
    }

    let mut rev = [CigOp::default(); MAX_READ_LEN + 64];
    let mut nrev = 0usize;
    if best_i < l - 1 {
        rev[nrev] = CigOp {
            len: (l - 1 - best_i) as u32,
            op: 3,
        };
        nrev += 1;
    }
    let mut i = best_i as i32;
    let mut d = best_d as i32;
    let mut st = 0u8;
    let end_ref = est_pos + (best_i as i32) + (best_d as i32 - B) + 1;
    let mut start_ref = end_ref;

    while i >= 0 && d >= 0 && (d as usize) < BW && nrev < MAX_READ_LEN + 60 {
        let idx = (i as usize) * BW + (d as usize);
        if st == 0 {
            let b = bt_m[idx];
            start_ref = est_pos + i + (d - B);
            rev[nrev] = CigOp { len: 1, op: 0 };
            nrev += 1;
            i -= 1;
            if b == 3 {
                break;
            }
            st = b;
        } else if st == 1 {
            let b = bt_i[idx];
            rev[nrev] = CigOp { len: 1, op: 1 };
            nrev += 1;
            i -= 1;
            d += 1;
            st = b;
        } else {
            let b = bt_d[idx];
            rev[nrev] = CigOp { len: 1, op: 2 };
            nrev += 1;
            d -= 1;
            st = b;
        }
    }
    if i >= 0 {
        rev[nrev] = CigOp {
            len: (i + 1) as u32,
            op: 3,
        };
        nrev += 1;
    }

    let mut ncig = 0usize;
    for k in (0..nrev).rev() {
        let op = rev[k];
        if op.len == 0 {
            continue;
        }
        if ncig > 0 && out_cig[ncig - 1].op == op.op {
            out_cig[ncig - 1].len += op.len;
        } else if ncig < 64 {
            out_cig[ncig] = op;
            ncig += 1;
        } else {
            // CIGAR exceeded fixed 64-op stack capacity; reject rather than emitting a truncated CIGAR.
            return (0, 0, 0);
        }
    }
    // If alignment starts before reference position 0, convert reference-consuming
    // operations before 0 into leading soft clips so CIGAR coordinates stay exact.
    let mut adj_start = start_ref;
    if adj_start < 0 {
        let mut to_trim = (-adj_start) as u32;
        let mut lead_s = 0u32;
        let mut tmp = [CigOp::default(); 64];
        let mut ntmp = 0usize;
        for op in out_cig[..ncig].iter().copied() {
            if to_trim == 0 {
                if ntmp > 0 && tmp[ntmp - 1].op == op.op {
                    tmp[ntmp - 1].len += op.len;
                } else if ntmp < 64 {
                    tmp[ntmp] = op;
                    ntmp += 1;
                } else {
                    return (0, 0, 0);
                }
                continue;
            }
            match op.op {
                3 => lead_s += op.len,
                1 => lead_s += op.len,
                0 => {
                    let take = op.len.min(to_trim);
                    lead_s += take;
                    to_trim -= take;
                    let rem = op.len - take;
                    if rem > 0 {
                        if lead_s > 0 {
                            tmp[ntmp] = CigOp {
                                len: lead_s,
                                op: 3,
                            };
                            ntmp += 1;
                            lead_s = 0;
                        }
                        if ntmp < 64 {
                            tmp[ntmp] = CigOp { len: rem, op: 0 };
                            ntmp += 1;
                        } else {
                            return (0, 0, 0);
                        }
                    }
                }
                2 => {
                    let take = op.len.min(to_trim);
                    to_trim -= take;
                    let rem = op.len - take;
                    if rem > 0 {
                        if lead_s > 0 {
                            tmp[ntmp] = CigOp {
                                len: lead_s,
                                op: 3,
                            };
                            ntmp += 1;
                            lead_s = 0;
                        }
                        if ntmp < 64 {
                            tmp[ntmp] = CigOp { len: rem, op: 2 };
                            ntmp += 1;
                        } else {
                            return (0, 0, 0);
                        }
                    }
                }
                _ => {}
            }
        }
        if lead_s > 0 || ntmp == 0 {
            return (0, 0, 0);
        }
        out_cig[..ntmp].copy_from_slice(&tmp[..ntmp]);
        ncig = ntmp;
        adj_start = 0;
    }
    let out_pos = adj_start as u32;
    let out_end = end_ref.min(clen).max(out_pos as i32 + 1) as u32;
    left_align_cigar_fixed(out_pos as usize, q, ref_contig, out_cig, &mut ncig);
    (out_pos, out_end, ncig)
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn pack_disk_read(
    dst: &mut Vec<u8>,
    pos: u32,
    end_pos: u32,
    dup_k1: u64,
    dup_k2: u64,
    pair_q15: u32,
    pair_id: u32,
    abs_tlen: u16,
    mq: u8,
    is_rev: u8,
    mate_idx: u8,
    seq: &[u8],
    qual: &[u8],
    cigs: &[CigOp],
) {
    let seq_len = seq.len() as u8;
    let n_cig = cigs.len() as u8;
    dst.reserve(PACKED_HDR_BYTES + seq.len() + cigs.len() * 4);
    dst.extend_from_slice(&pos.to_le_bytes());
    dst.extend_from_slice(&end_pos.to_le_bytes());
    dst.extend_from_slice(&dup_k1.to_le_bytes());
    dst.extend_from_slice(&dup_k2.to_le_bytes());
    dst.extend_from_slice(&pair_q15.to_le_bytes());
    dst.extend_from_slice(&pair_id.to_le_bytes());
    dst.extend_from_slice(&abs_tlen.to_le_bytes());
    dst.push(mq);
    dst.push(is_rev);
    dst.push(n_cig);
    dst.push(mate_idx);
    dst.push(seq_len);
    dst.push(0); // pad
    for (&b, &q) in seq.iter().zip(qual.iter()) {
        if b >= 4 {
            dst.push(0x3F);
        } else {
            dst.push((b << 6) | q.min(62));
        }
    }
    for c in cigs {
        let word = (c.len << 4) | u32::from(c.op);
        dst.extend_from_slice(&word.to_le_bytes());
    }
}

struct RingSlot {
    r1_2b: GpuHostBuf,
    r2_2b: GpuHostBuf,
    r1_bq: HostBuf,
    r2_bq: HostBuf,
    pair_out: DvPairOutBuf,
    cur_n: usize,
    pair_base_id: u32,
    eof: bool,
}

impl RingSlot {
    fn new(rlen: usize) -> io::Result<Self> {
        let bytes = CHUNK_PAIRS * rlen;
        let mk = |label: &str, lock_gpu: bool| -> io::Result<HostBuf> {
            let mut b = HostBuf::new(bytes)?;
            b.touch_huge(label);
            if lock_gpu {
                let _ = b.lock();
            }
            Ok(b)
        };
        Ok(Self {
            r1_2b: GpuHostBuf::register(mk("dv-r1-2b", true)?),
            r2_2b: GpuHostBuf::register(mk("dv-r2-2b", true)?),
            r1_bq: mk("dv-r1-bq", false)?,
            r2_bq: mk("dv-r2-bq", false)?,
            pair_out: DvPairOutBuf::new(CHUNK_PAIRS)
                .map_err(|e| io::Error::other(e.to_string()))?,
            cur_n: 0,
            pair_base_id: 0,
            eof: false,
        })
    }
}

/// Run Pass 1: streaming FASTQ pair(s) -> GPU minimizer alignment -> packed per-contig spill.
pub fn run_pass1_align(
    index: &Arc<MinimizerIndex>,
    fastq1: &[PathBuf],
    fastq2: &[PathBuf],
    spill_dir: &Path,
) -> io::Result<Pass1Stats> {
    if !dv_is_available() {
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "GPU minimizer aligner requires a CUDA (`--features cuda`, non-HIP) or Metal (`--features metal`) build",
        ));
    }
    if fastq1.is_empty() || fastq1.len() != fastq2.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "fastq1 and fastq2 must be non-empty and equal length",
        ));
    }
    fs::create_dir_all(spill_dir)?;
    let rlen = detect_read_len(&fastq1[0])?;
    let n_primary = index.n_primary();
    // Validate the GPU view up front before spawning worker threads.
    let _ = index.gpu_view(rlen as u32)?;
    eprintln!(
        "[bmb-dv] Pass 1 streaming GPU aligner: {} lane(s), read_len={rlen}, primary_contigs={n_primary}, spill={}",
        fastq1.len(),
        spill_dir.display()
    );

    const NSLOTS: usize = 3;
    struct RingSync {
        // state per slot: 0=FREE, 1=GPU_READY, 2=CPU_READY
        states: [u8; NSLOTS],
        aborted: bool,
    }
    struct AbortOnDrop<'a> {
        sync: &'a (Mutex<RingSync>, Condvar),
        armed: bool,
    }
    impl<'a> AbortOnDrop<'a> {
        fn new(sync: &'a (Mutex<RingSync>, Condvar)) -> Self {
            Self { sync, armed: true }
        }
        fn disarm(&mut self) {
            self.armed = false;
        }
    }
    impl Drop for AbortOnDrop<'_> {
        fn drop(&mut self) {
            if self.armed {
                let (mtx, cv) = self.sync;
                if let Ok(mut guard) = mtx.lock() {
                    guard.aborted = true;
                    cv.notify_all();
                }
            }
        }
    }

    let slots: Vec<Mutex<RingSlot>> = (0..NSLOTS)
        .map(|_| RingSlot::new(rlen).map(Mutex::new))
        .collect::<io::Result<_>>()?;
    let slots = Arc::new(slots);
    let sync = Arc::new((
        Mutex::new(RingSync {
            states: [0u8; NSLOTS],
            aborted: false,
        }),
        Condvar::new(),
    ));

    let mut cfiles: Vec<BufWriter<File>> = (0..n_primary)
        .map(|c| {
            let p = spill_dir.join(format!("t{c}.bin"));
            File::create(p).map(|f| BufWriter::with_capacity(4 << 20, f))
        })
        .collect::<io::Result<_>>()?;
    let mut cread_counts = vec![0u64; n_primary];

    let t_pipe0 = Instant::now();
    let fq1_owned = fastq1.to_vec();
    let fq2_owned = fastq2.to_vec();
    let slots_r = Arc::clone(&slots);
    let sync_r = Arc::clone(&sync);

    // Stage A: Concurrent 2-thread clean-room bmb-io gzip FASTQ reader (lockstep per lane)
    let reader_handle = std::thread::spawn(move || -> io::Result<f64> {
        let mut abort_guard = AbortOnDrop::new(&sync_r);
        let mut r1s: Vec<Box<dyn BufRead + Send>> = fq1_owned
            .iter()
            .map(|p| open_fastq(p))
            .collect::<io::Result<_>>()?;
        let mut r2s: Vec<Box<dyn BufRead + Send>> = fq2_owned
            .iter()
            .map(|p| open_fastq(p))
            .collect::<io::Result<_>>()?;
        let mut id_buf1 = vec![0u64; CHUNK_PAIRS];
        let mut id_buf2 = vec![0u64; CHUNK_PAIRS];
        let mut lane = 0usize;
        let mut s = 0usize;
        let mut base_id = 0u32;
        let mut read_busy_s = 0.0f64;

        loop {
            {
                let (mtx, cv) = &*sync_r;
                let mut st = mtx.lock().unwrap();
                while st.states[s] != 0 && !st.aborted {
                    st = cv.wait(st).unwrap();
                }
                if st.aborted {
                    abort_guard.disarm();
                    return Ok(read_busy_s);
                }
            }
            let tr0 = Instant::now();
            let mut slot = slots_r[s].lock().unwrap();
            let RingSlot {
                r1_2b,
                r2_2b,
                r1_bq,
                r2_bq,
                ..
            } = &mut *slot;
            let mut filled = 0usize;
            while filled < CHUNK_PAIRS && lane < r1s.len() {
                let want = CHUNK_PAIRS - filled;
                let r1_s = &mut r1_2b.as_mut_slice()[filled * rlen..(filled + want) * rlen];
                let r1_q = &mut r1_bq.as_mut_slice()[filled * rlen..(filled + want) * rlen];
                let r2_s = &mut r2_2b.as_mut_slice()[filled * rlen..(filled + want) * rlen];
                let r2_q = &mut r2_bq.as_mut_slice()[filled * rlen..(filled + want) * rlen];
                let ids1 = &mut id_buf1[..want];
                let ids2 = &mut id_buf2[..want];
                let r1_ref = &mut *r1s[lane];
                let r2_ref = &mut *r2s[lane];
                let (res1, res2) = std::thread::scope(|sc| {
                    let h1 = sc.spawn(|| {
                        read_fastq_lane_chunk(r1_ref, r1_s, r1_q, ids1, rlen, want)
                    });
                    let r2 = read_fastq_lane_chunk(r2_ref, r2_s, r2_q, ids2, rlen, want);
                    let r1 = h1
                        .join()
                        .unwrap_or_else(|_| Err(io::Error::other("R1 FASTQ reader panicked")));
                    (r1, r2)
                });
                let n1 = res1?;
                let n2 = res2?;
                if n1 != n2 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "FASTQ R1/R2 record count mismatch in lane {} ({} vs {})",
                            lane + 1,
                            n1,
                            n2
                        ),
                    ));
                }
                if ids1[..n1] != ids2[..n2] {
                    let bad = ids1[..n1]
                        .iter()
                        .zip(ids2[..n2].iter())
                        .position(|(a, b)| a != b)
                        .unwrap_or(0);
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "FASTQ R1/R2 mate ID mismatch in lane {} at record offset {}",
                            lane + 1,
                            filled + bad
                        ),
                    ));
                }
                if n1 == 0 {
                    lane += 1;
                } else {
                    filled += n1;
                }
            }
            read_busy_s += tr0.elapsed().as_secs_f64();

            slot.cur_n = filled;
            slot.pair_base_id = base_id;
            slot.eof = filled == 0;
            base_id = base_id.wrapping_add(filled as u32);
            drop(slot);

            {
                let (mtx, cv) = &*sync_r;
                let mut st = mtx.lock().unwrap();
                st.states[s] = 1;
                cv.notify_all();
            }
            if filled == 0 {
                break;
            }
            s = (s + 1) % NSLOTS;
        }
        abort_guard.disarm();
        Ok(read_busy_s)
    });

    // Stage B: Dedicated GPU Alignment Thread
    let idx_g = Arc::clone(index);
    let slots_g = Arc::clone(&slots);
    let sync_g = Arc::clone(&sync);
    let gpu_handle = std::thread::spawn(move || -> io::Result<f64> {
        let mut abort_guard = AbortOnDrop::new(&sync_g);
        let mut scratch = DvAlignScratch::new(CHUNK_PAIRS)
            .map_err(|e| io::Error::other(format!("GPU scratch alloc: {e}")))?;
        let idx_view = idx_g.gpu_view(rlen as u32)?;
        let mut s = 0usize;
        let mut gpu_busy_s = 0.0f64;

        loop {
            {
                let (mtx, cv) = &*sync_g;
                let mut st = mtx.lock().unwrap();
                while st.states[s] != 1 && !st.aborted {
                    st = cv.wait(st).unwrap();
                }
                if st.aborted {
                    abort_guard.disarm();
                    return Ok(gpu_busy_s);
                }
            }
            let done;
            {
                let mut slot = slots_g[s].lock().unwrap();
                done = slot.eof;
                if !done {
                    let cur = slot.cur_n;
                    let tg0 = Instant::now();
                    let RingSlot {
                        r1_2b,
                        r2_2b,
                        pair_out,
                        ..
                    } = &mut *slot;
                    minalign_batch(
                        &idx_view,
                        r1_2b.as_slice(),
                        r2_2b.as_slice(),
                        cur,
                        &mut scratch,
                        pair_out.as_mut_slice(),
                    )
                    .map_err(|e| io::Error::other(format!("GPU minalign failed: {e}")))?;
                    gpu_busy_s += tg0.elapsed().as_secs_f64();
                }
            }
            {
                let (mtx, cv) = &*sync_g;
                let mut st = mtx.lock().unwrap();
                st.states[s] = 2;
                cv.notify_all();
            }
            if done {
                break;
            }
            s = (s + 1) % NSLOTS;
        }
        abort_guard.disarm();
        Ok(gpu_busy_s)
    });

    // Stage C: Rayon CPU Banded SW Traceback + Pack + Per-Contig Sequential Spill
    let mut s = 0usize;
    let mut chunk_idx = 0usize;
    let mut total_pairs = 0u64;
    let mut total_mapped = 0u64;
    let mut total_proper = 0u64;
    let mut cpu_busy_s = 0.0f64;
    let mut cpu_err: Option<io::Error> = None;

    loop {
        {
            let (mtx, cv) = &*sync;
            let mut st = mtx.lock().unwrap();
            while st.states[s] != 2 && !st.aborted {
                st = cv.wait(st).unwrap();
            }
            if st.aborted {
                break;
            }
        }
        let tc0 = Instant::now();
        {
            let slot = slots[s].lock().unwrap();
            if slot.eof {
                drop(slot);
                let (mtx, cv) = &*sync;
                let mut st = mtx.lock().unwrap();
                st.states[s] = 0;
                cv.notify_all();
                break;
            }
            let cur = slot.cur_n;
            let base_id = slot.pair_base_id;
            let r1_2b = slot.r1_2b.as_slice();
            let r2_2b = slot.r2_2b.as_slice();
            let r1_bq = slot.r1_bq.as_slice();
            let r2_bq = slot.r2_bq.as_slice();
            let pout = &slot.pair_out.as_slice()[..cur];

            const SUB_CHUNK: usize = 4096;
            let n_sub = cur.div_ceil(SUB_CHUNK);

            type SubChunkOut = (u64, u64, Vec<Vec<u8>>, Vec<u64>);
            let sub_results: Vec<SubChunkOut> =
                (0..n_sub)
                    .into_par_iter()
                    .map(|si| {
                        let p_lo = si * SUB_CHUNK;
                        let p_hi = (p_lo + SUB_CHUNK).min(cur);
                        let mut bufs: Vec<Vec<u8>> = (0..n_primary).map(|_| Vec::new()).collect();
                        let mut cnts = vec![0u64; n_primary];
                        let mut c_mapped = 0u64;
                        let mut c_proper = 0u64;

                        let mut os = [[0u8; MAX_READ_LEN]; 2];
                        let mut oq = [[0u8; MAX_READ_LEN]; 2];
                        let mut cigs = [[CigOp::default(); 64]; 2];

                        for (pid_rel, po) in pout[p_lo..p_hi].iter().enumerate() {
                            let pid = p_lo + pid_rel;
                            if po.tid1 != u32::MAX {
                                c_mapped += 1;
                            }
                            if po.tid2 != u32::MAX {
                                c_mapped += 1;
                            }
                            if po.proper != 0 {
                                c_proper += 1;
                            }
                            // Match DeepVariant 1.10.0 `make_examples_options.py` min_mapping_quality = 5.
                            let pslot1 = if po.tid1 != u32::MAX && po.mq1 >= 5 {
                                index.primary_slot(po.tid1 as usize)
                            } else {
                                None
                            };
                            let pslot2 = if po.tid2 != u32::MAX && po.mq2 >= 5 {
                                index.primary_slot(po.tid2 as usize)
                            } else {
                                None
                            };
                            if pslot1.is_none() && pslot2.is_none() {
                                continue;
                            }

                            let mut p0 = [0u32; 2];
                            let mut p1 = [0u32; 2];
                            let mut unc5 = [0i32; 2];
                            let mut ncig = [0usize; 2];

                            for m in 0..2 {
                                let ctid = if m == 0 { po.tid1 } else { po.tid2 };
                                if ctid == u32::MAX {
                                    continue;
                                }
                                let est = if m == 0 { po.pos1 } else { po.pos2 };
                                let is_rev = if m == 0 { po.strand1 } else { po.strand2 };
                                let is_ug = if m == 0 { po.ungapped1 } else { po.ungapped2 };
                                let raw_s = if m == 0 {
                                    &r1_2b[pid * rlen..(pid + 1) * rlen]
                                } else {
                                    &r2_2b[pid * rlen..(pid + 1) * rlen]
                                };
                                let raw_q = if m == 0 {
                                    &r1_bq[pid * rlen..(pid + 1) * rlen]
                                } else {
                                    &r2_bq[pid * rlen..(pid + 1) * rlen]
                                };
                                if is_rev == 0 {
                                    os[m][..rlen].copy_from_slice(raw_s);
                                    oq[m][..rlen].copy_from_slice(raw_q);
                                } else {
                                    for i in 0..rlen {
                                        let b = raw_s[rlen - 1 - i];
                                        os[m][i] = if b < 4 { 3 - b } else { 4 };
                                        oq[m][i] = raw_q[rlen - 1 - i];
                                    }
                                }
                                if is_ug != 0 || index.primary_slot(ctid as usize).is_none() {
                                    p0[m] = est.max(0) as u32;
                                    p1[m] = p0[m] + rlen as u32;
                                    unc5[m] = if is_rev != 0 {
                                        (p0[m] + rlen as u32 - 1) as i32
                                    } else {
                                        p0[m] as i32
                                    };
                                    cigs[m][0] = CigOp {
                                        len: rlen as u32,
                                        op: 0,
                                    };
                                    ncig[m] = 1;
                                } else {
                                    let ref_c = index.contig_2bit(ctid as usize);
                                    let (a0, a1, nc) = align_read_cigar_cpu(
                                        &os[m][..rlen],
                                        ref_c,
                                        est,
                                        &mut cigs[m],
                                    );
                                    p0[m] = a0;
                                    p1[m] = a1;
                                    ncig[m] = nc;
                                    let ls = if nc > 0 && cigs[m][0].op == 3 {
                                        cigs[m][0].len as i32
                                    } else {
                                        0
                                    };
                                    let ts = if nc > 0 && cigs[m][nc - 1].op == 3 {
                                        cigs[m][nc - 1].len as i32
                                    } else {
                                        0
                                    };
                                    unc5[m] = if is_rev != 0 {
                                        p1[m] as i32 + ts - 1
                                    } else {
                                        p0[m] as i32 - ls
                                    };
                                }
                            }

                            let (dk1, dk2) = if po.tid1 != u32::MAX && po.tid2 != u32::MAX {
                                let m1 = (u64::from(po.tid1) << 33)
                                    | (u64::from(unc5[0].wrapping_add(1024) as u32) << 1)
                                    | u64::from(po.strand1);
                                let m2 = (u64::from(po.tid2) << 33)
                                    | (u64::from(unc5[1].wrapping_add(1024) as u32) << 1)
                                    | u64::from(po.strand2);
                                if m1 <= m2 { (m1, m2) } else { (m2, m1) }
                            } else {
                                (u64::MAX, u64::from(base_id.wrapping_add(pid as u32)))
                            };

                            let q1p = &r1_bq[pid * rlen..(pid + 1) * rlen];
                            let q2p = &r2_bq[pid * rlen..(pid + 1) * rlen];
                            let mut q15 = 0u32;
                            for i in 0..rlen {
                                if q1p[i] >= 15 {
                                    q15 += u32::from(q1p[i]);
                                }
                                if q2p[i] >= 15 {
                                    q15 += u32::from(q2p[i]);
                                }
                            }

                            for (m, pslot) in [pslot1, pslot2].into_iter().enumerate() {
                                let Some(ctid) = pslot else {
                                    continue;
                                };
                                if ncig[m] == 0 {
                                    continue;
                                }
                                let mq = if m == 0 { po.mq1 } else { po.mq2 };
                                let is_rev = if m == 0 { po.strand1 } else { po.strand2 };
                                let abs_tlen = po.tlen.unsigned_abs().min(65535) as u16;
                                pack_disk_read(
                                    &mut bufs[ctid],
                                    p0[m],
                                    p1[m],
                                    dk1,
                                    dk2,
                                    q15,
                                    base_id.wrapping_add(pid as u32),
                                    abs_tlen,
                                    mq,
                                    is_rev,
                                    m as u8,
                                    &os[m][..rlen],
                                    &oq[m][..rlen],
                                    &cigs[m][..ncig[m]],
                                );
                                cnts[ctid] += 1;
                            }
                        }
                        (c_mapped, c_proper, bufs, cnts)
                    })
                    .collect();

            let mut write_res: io::Result<()> = Ok(());
            for (cm, cp, bufs, cnts) in sub_results {
                total_mapped += cm;
                total_proper += cp;
                if write_res.is_ok() {
                    for c in 0..n_primary {
                        if !bufs[c].is_empty() {
                            let hdr_recs = cnts[c] as u32;
                            let hdr_bytes = bufs[c].len() as u32;
                            if let Err(e) = cfiles[c]
                                .write_all(&hdr_recs.to_le_bytes())
                                .and_then(|()| cfiles[c].write_all(&hdr_bytes.to_le_bytes()))
                                .and_then(|()| cfiles[c].write_all(&bufs[c]))
                            {
                                write_res = Err(e);
                                break;
                            }
                            cread_counts[c] += cnts[c];
                        }
                    }
                }
            }
            if let Err(e) = write_res {
                cpu_err = Some(e);
                let (mtx, cv) = &*sync;
                let mut st = mtx.lock().unwrap();
                st.aborted = true;
                cv.notify_all();
                break;
            }
            total_pairs += cur as u64;
        }
        cpu_busy_s += tc0.elapsed().as_secs_f64();
        chunk_idx += 1;

        {
            let (mtx, cv) = &*sync;
            let mut st = mtx.lock().unwrap();
            st.states[s] = 0;
            cv.notify_all();
        }

        if chunk_idx.is_multiple_of(25) {
            let el = t_pipe0.elapsed().as_secs_f64();
            eprintln!(
                "[bmb-dv] [Chunk {:3}] {:.1}M pairs ({:.1}M reads) in {:.1} s -> {:.2} M reads/s (cpu_busy={:.1}s)",
                chunk_idx,
                total_pairs as f64 / 1e6,
                2.0 * total_pairs as f64 / 1e6,
                el,
                (2.0 * total_pairs as f64 / 1e6) / el.max(0.001),
                cpu_busy_s
            );
        }
        s = (s + 1) % NSLOTS;
    }

    // Always join both workers on every exit path, then surface the first error.
    let read_res = reader_handle
        .join()
        .unwrap_or_else(|_| Err(io::Error::other("Pass 1 FASTQ reader thread panicked")));
    let gpu_res = gpu_handle
        .join()
        .unwrap_or_else(|_| Err(io::Error::other("Pass 1 GPU alignment thread panicked")));
    if let Some(e) = cpu_err {
        return Err(e);
    }
    let read_busy_s = read_res?;
    let gpu_busy_s = gpu_res?;
    for w in &mut cfiles {
        w.flush()?;
    }

    let mut manifest = Vec::with_capacity(n_primary);
    let mut total_kept = 0u64;
    let mpath = spill_dir.join("manifest.txt");
    let mut mf = BufWriter::new(File::create(&mpath)?);
    for (c, &nr) in cread_counts.iter().enumerate() {
        let name = index.primary_name(c);
        let len = index.primary_len(c) as u32;
        writeln!(mf, "{c} {name} {len} {nr}")?;
        manifest.push(ContigManifest {
            cid: c,
            name: name.to_string(),
            len,
            n_reads: nr,
        });
        total_kept += nr;
    }
    mf.flush()?;

    let wall_s = t_pipe0.elapsed().as_secs_f64();
    eprintln!(
        "[bmb-dv] PASS 1 COMPLETE: {total_pairs} pairs ({} reads) in {wall_s:.2} s ({:.2} M reads/s) | mapped={:.2}% proper={:.2}% | kept MQ>=5={total_kept} | busy: rd={read_busy_s:.1}s gpu={gpu_busy_s:.1}s cpu={cpu_busy_s:.1}s",
        total_pairs * 2,
        (2.0 * total_pairs as f64 / 1e6) / wall_s.max(0.001),
        100.0 * total_mapped as f64 / (2.0 * total_pairs.max(1) as f64),
        100.0 * total_proper as f64 / total_pairs.max(1) as f64,
    );

    Ok(Pass1Stats {
        total_pairs,
        total_mapped,
        total_proper,
        total_kept,
        wall_s,
        read_busy_s,
        gpu_busy_s,
        cpu_busy_s,
        manifest,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn banded_sw_exact_match_and_deletion() {
        let ref_c: Vec<u8> = (0..120u64)
            .map(|i| (crate::index::mix64(i + 17) & 3) as u8)
            .collect();
        // Exact match
        let q_exact = &ref_c[20..80];
        let mut cig = [CigOp::default(); 64];
        let (p0, p1, nc) = align_read_cigar_cpu(q_exact, &ref_c, 20, &mut cig);
        assert_eq!((p0, p1, nc), (20, 80, 1));
        assert_eq!((cig[0].len, cig[0].op), (60, 0));

        // 3 bp deletion at offset 30 inside read
        let mut q_del = Vec::new();
        q_del.extend_from_slice(&ref_c[20..50]);
        q_del.extend_from_slice(&ref_c[53..83]);
        let (dp0, dp1, dnc) = align_read_cigar_cpu(&q_del, &ref_c, 20, &mut cig);
        assert_eq!(dp0, 20);
        assert_eq!(dp1, 83);
        assert_eq!(dnc, 3);
        assert_eq!((cig[0].op, cig[1].op, cig[2].op), (0, 2, 0));
        assert_eq!(cig[1].len, 3);
    }

    #[test]
    fn banded_sw_left_aligns_tandem_repeat_deletion() {
        // Non-repetitive flanks around a 5x (TC) dinucleotide repeat at ref[40..50]
        // 2-bit encoding: A=0, C=1, G=2, T=3
        let mut ref_c: Vec<u8> = (0..120u64)
            .map(|i| (crate::index::mix64(i + 99) & 3) as u8)
            .collect();
        ref_c[39] = 0; // A before repeat
        for k in 0..5 {
            ref_c[40 + 2 * k] = 3; // T
            ref_c[40 + 2 * k + 1] = 1; // C
        }
        ref_c[50] = 2; // G after repeat
        // Delete one TC unit (ref[40..42], equivalent to deleting any TC in 40..50)
        let mut q = Vec::new();
        q.extend_from_slice(&ref_c[20..40]);
        q.extend_from_slice(&ref_c[42..82]);
        let mut cig = [CigOp::default(); 64];
        let (p0, p1, nc) = align_read_cigar_cpu(&q, &ref_c, 20, &mut cig);
        assert_eq!(p0, 20);
        assert_eq!(p1, 82);
        assert_eq!(nc, 3);
        assert_eq!((cig[0].op, cig[1].op, cig[2].op), (0, 2, 0));
        // Must be left-aligned to the start of the (TC)5 repeat (offset 40 - 20 = 20)!
        assert_eq!(cig[0].len, 20);
        assert_eq!(cig[1].len, 2);
        assert_eq!(cig[2].len, 40);
    }

    #[test]
    fn fastq_reader_rejects_malformed_and_variable_length_records() {
        let mut sbuf = vec![0u8; 4 * 25];
        let mut qbuf = vec![0u8; 4 * 25];
        let mut ids = vec![0u64; 4];

        // Valid pair of 25 bp reads with /1 suffix
        let good = b"@read1/1 extra\nACGTACGTACGTACGTACGTACGTA\n+\nIIIIIIIIIIIIIIIIIIIIIIIII\n";
        let mut cur = io::Cursor::new(&good[..]);
        let n = read_fastq_lane_chunk(&mut cur, &mut sbuf, &mut qbuf, &mut ids, 25, 4).unwrap();
        assert_eq!(n, 1);
        let good_r2 = b"@read1/2 comment\nACGTACGTACGTACGTACGTACGTA\n+\nIIIIIIIIIIIIIIIIIIIIIIIII\n";
        let mut cur2 = io::Cursor::new(&good_r2[..]);
        let mut ids2 = vec![0u64; 4];
        let n2 = read_fastq_lane_chunk(&mut cur2, &mut sbuf, &mut qbuf, &mut ids2, 25, 4).unwrap();
        assert_eq!(n2, 1);
        assert_eq!(ids[0], ids2[0]);

        // Variable read length must fail
        let bad_len = b"@read1\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n";
        let mut cur = io::Cursor::new(&bad_len[..]);
        assert!(read_fastq_lane_chunk(&mut cur, &mut sbuf, &mut qbuf, &mut ids, 25, 4).is_err());

        // seq/qual mismatch must fail
        let bad_q = b"@read1\nACGTACGTACGTACGTACGTACGTA\n+\nIIIIIIIIIIIIIIIIIIII\n";
        let mut cur = io::Cursor::new(&bad_q[..]);
        assert!(read_fastq_lane_chunk(&mut cur, &mut sbuf, &mut qbuf, &mut ids, 25, 4).is_err());

        // Missing '+' must fail
        let bad_plus = b"@read1\nACGTACGTACGTACGTACGTACGTA\n-\nIIIIIIIIIIIIIIIIIIIIIIIII\n";
        let mut cur = io::Cursor::new(&bad_plus[..]);
        assert!(read_fastq_lane_chunk(&mut cur, &mut sbuf, &mut qbuf, &mut ids, 25, 4).is_err());

        // Short sequence line whose byte at `s_start + rlen` happens to be '\n' must fail
        let bad_embed_seq = b"@r1\nACGTACGTAC\n+\nIIIIIIIIII\n+\nIIIIIIIIIIIIIIIIIIIIIIIII\n";
        let mut cur = io::Cursor::new(&bad_embed_seq[..]);
        assert!(read_fastq_lane_chunk(&mut cur, &mut sbuf, &mut qbuf, &mut ids, 25, 4).is_err());

        // Short quality line whose byte at `q_start + rlen` happens to be '\n' must fail
        let bad_embed_qual =
            b"@r1\nACGTACGTACGTACGTACGTACGTA\n+\nIIIIIIIIII\n@r2\nACGTACGTAC\n+\nIIIIIIIIII\n";
        let mut cur = io::Cursor::new(&bad_embed_qual[..]);
        assert!(read_fastq_lane_chunk(&mut cur, &mut sbuf, &mut qbuf, &mut ids, 25, 4).is_err());
    }
}
