//! Pass 1: Triple-buffered streaming GPU minimizer aligner + Rayon stack-banded
//! `±18` Gotoh SW CIGAR traceback + 1-byte-per-base per-contig sequential spill.
//!
//! Zero `unsafe` code; all large GPU-shared buffers come from `bmb_mem::HostBuf`.

use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Condvar, Mutex};
use std::time::Instant;

use bmb_align::pair::{PeStat, pestat_for_orientation};
use bmb_gpu::GpuHostBuf;
use bmb_gpu::dv::{
    DvAlignScratch, DvAlignSession, DvInsertModel, DvPairOut, DvPairOutBuf, dv_is_available,
};
use bmb_io::gzip::GzReader;
use bmb_mem::HostBuf;
use rayon::prelude::*;

use crate::index::{MinimizerIndex, base_to_2bit};

pub const CHUNK_PAIRS: usize = 1_048_576;
pub const MAX_READ_LEN: usize = 160;
pub const PACKED_HDR_BYTES: usize = 40;

fn fr_observation(p: &DvPairOut, rlen: usize) -> Option<u64> {
    if p.tid1 == u32::MAX
        || p.tid1 != p.tid2
        || p.strand1 == p.strand2
        || p.mq1.min(p.mq2) < 40
        || p.sc1.min(p.sc2) < 100
    {
        return None;
    }
    // Unpaired records carry no TLEN. Use the kernels' signed FR span for both cases.
    let (fwd, rev) = if p.strand1 == 0 {
        (p.pos1, p.pos2)
    } else {
        (p.pos2, p.pos1)
    };
    let span = i64::from(rev) - i64::from(fwd) + rlen as i64;
    (1..=10_000).contains(&span).then_some(span as u64)
}

fn insert_model(distances: &mut [u64]) -> (PeStat, DvInsertModel) {
    let mut stats = pestat_for_orientation(distances, "FR", &mut Vec::new());
    if stats.failed {
        let flat = DvInsertModel::default();
        stats.low = flat.low;
        stats.high = flat.high;
        return (stats, flat);
    }
    let penalties = std::array::from_fn(|d| {
        // Zero variance has a point-mass limit: only the observed insert is possible.
        // Bins beyond the table all use d=4095, including the zero-variance mean.
        if stats.std == 0.0 {
            return if d == (stats.avg as usize).min(4095) {
                0
            } else {
                i16::MAX
            };
        }
        let z = ((d as f64 - stats.avg) / stats.std).abs();
        let tail = bmb_align::libm::erfc(z * std::f64::consts::FRAC_1_SQRT_2);
        let l = 0.721 * bmb_align::glibc_math::log(tail + tail);
        // For integer S, floor(S + L + .499) = S - ceil(-L - .499).
        (-l - 0.499).ceil().max(0.0) as i16
    });
    (
        stats,
        DvInsertModel {
            low: stats.low,
            high: stats.high,
            penalties,
        },
    )
}

fn learn_insert_model(pairs: &[DvPairOut], rlen: usize) -> DvInsertModel {
    let mut distances: Vec<_> = pairs
        .iter()
        .filter_map(|p| fr_observation(p, rlen))
        .collect();
    let (stats, model) = insert_model(&mut distances);
    eprintln!(
        "[bmb-dv] learned pestat (FR): n={}, avg={:.2}, std={:.2}, low={}, high={}, failed={}",
        distances.len(),
        stats.avg,
        stats.std,
        stats.low,
        stats.high,
        stats.failed
    );
    model
}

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

/// Reusable per-worker scratch for `align_read_cigar_cpu` (packed 1-byte/cell backtrack).
struct CigarScratch {
    bt_narrow: Vec<u8>,
    bt_wide: Vec<u8>,
}

impl CigarScratch {
    fn new() -> Self {
        Self {
            bt_narrow: vec![0u8; MAX_READ_LEN * bmb_simd::dv_sw::CIGAR_BW_NARROW],
            bt_wide: vec![0u8; MAX_READ_LEN * bmb_simd::dv_sw::CIGAR_BW_WIDE],
        }
    }
}

/// Banded 3-state affine-gap local SW with auto-vectorized M/I + prefix-max D
/// (runtime-dispatched AVX2 on x86-64 via `bmb-simd::dv_sw`).
/// Matches BWA-MEM default scoring (`+1 / -4 / -6 open / -1 ext / -5 clip`).
/// Runs a fast `±18` band first and automatically widens to `±64` when the narrow
/// alignment is clipped or low-scoring (recovering 17–64 bp indels accurately).
pub fn align_read_cigar_cpu(
    q: &[u8],
    ref_contig: &[u8],
    est_pos: i32,
    out_cig: &mut [CigOp; 64],
) -> (u32, u32, usize) {
    let mut sc = CigarScratch::new();
    align_read_cigar_cpu_with(q, ref_contig, est_pos, out_cig, &mut sc)
}

fn align_read_cigar_cpu_with(
    q: &[u8],
    ref_contig: &[u8],
    est_pos: i32,
    out_cig: &mut [CigOp; 64],
    sc: &mut CigarScratch,
) -> (u32, u32, usize) {
    let (p1, e1, nc1, sc1, big_clip) = align_read_cigar_cpu_banded::<
        { bmb_simd::dv_sw::CIGAR_BAND_NARROW },
        { bmb_simd::dv_sw::CIGAR_BW_NARROW },
    >(
        q,
        ref_contig,
        est_pos,
        out_cig,
        &mut sc.bt_narrow,
    );
    let rlen = q.len() as i32;
    if nc1 > 0 && sc1 >= rlen - 18 && !big_clip {
        return (p1, e1, nc1);
    }
    let mut wide_cig = [CigOp::default(); 64];
    let (p2, e2, nc2, sc2, _) = align_read_cigar_cpu_banded::<
        { bmb_simd::dv_sw::CIGAR_BAND_WIDE },
        { bmb_simd::dv_sw::CIGAR_BW_WIDE },
    >(
        q,
        ref_contig,
        est_pos,
        &mut wide_cig,
        &mut sc.bt_wide,
    );
    if nc2 > 0 && (nc1 == 0 || sc2 > sc1) {
        out_cig[..nc2].copy_from_slice(&wide_cig[..nc2]);
        (p2, e2, nc2)
    } else {
        (p1, e1, nc1)
    }
}

fn align_read_cigar_cpu_banded<const B: i32, const BW: usize>(
    q: &[u8],
    ref_contig: &[u8],
    est_pos: i32,
    out_cig: &mut [CigOp; 64],
    bt: &mut [u8],
) -> (u32, u32, usize, i32, bool) {
    const NEG: i16 = bmb_simd::dv_sw::CIGAR_NEG;
    const {
        assert!(BW == 2 * B as usize + 1);
        assert!(MAX_READ_LEN <= bmb_simd::dv_sw::CIGAR_MAX_READ_LEN);
    }

    let l = q.len();
    if l == 0 || l > MAX_READ_LEN {
        return (0, 0, 0, i32::from(NEG), false);
    }

    let (best_sc, best_i, best_d) = match B {
        bmb_simd::dv_sw::CIGAR_BAND_NARROW => {
            bmb_simd::dv_sw::cigar_dp_banded_18(q, ref_contig, est_pos, bt)
        }
        bmb_simd::dv_sw::CIGAR_BAND_WIDE => {
            bmb_simd::dv_sw::cigar_dp_banded_64(q, ref_contig, est_pos, bt)
        }
        _ => unreachable!("unsupported CIGAR band half-width {B}"),
    };

    if best_sc < 10 {
        return (0, 0, 0, best_sc, false);
    }

    let clen = ref_contig.len() as i32;
    let mut rev = [CigOp::default(); MAX_READ_LEN + 160];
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

    while i >= 0 && d >= 0 && (d as usize) < BW && nrev < MAX_READ_LEN + 156 {
        let idx = (i as usize) * BW + (d as usize);
        let cell = bt[idx];
        if st == 0 {
            let b = cell & 3;
            start_ref = est_pos + i + (d - B);
            rev[nrev] = CigOp { len: 1, op: 0 };
            nrev += 1;
            i -= 1;
            if b == 3 {
                break;
            }
            st = b;
        } else if st == 1 {
            let b = (cell >> 2) & 1;
            rev[nrev] = CigOp { len: 1, op: 1 };
            nrev += 1;
            i -= 1;
            d += 1;
            st = b;
        } else {
            let b = if (cell & 8) != 0 { 2 } else { 0 };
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
            return (0, 0, 0, best_sc, false);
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
                if lead_s > 0 {
                    if op.op == 3 {
                        lead_s += op.len;
                        continue;
                    }
                    if ntmp < 64 {
                        tmp[ntmp] = CigOp {
                            len: lead_s,
                            op: 3,
                        };
                        ntmp += 1;
                        lead_s = 0;
                    } else {
                        return (0, 0, 0, best_sc, false);
                    }
                }
                if ntmp > 0 && tmp[ntmp - 1].op == op.op {
                    tmp[ntmp - 1].len += op.len;
                } else if ntmp < 64 {
                    tmp[ntmp] = op;
                    ntmp += 1;
                } else {
                    return (0, 0, 0, best_sc, false);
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
                            return (0, 0, 0, best_sc, false);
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
                            return (0, 0, 0, best_sc, false);
                        }
                    }
                }
                _ => {}
            }
        }
        if lead_s > 0 || ntmp == 0 {
            return (0, 0, 0, best_sc, false);
        }
        out_cig[..ntmp].copy_from_slice(&tmp[..ntmp]);
        ncig = ntmp;
        adj_start = 0;
    }
    let out_pos = adj_start as u32;
    let out_end = end_ref.min(clen).max(out_pos as i32 + 1) as u32;
    left_align_cigar_fixed(out_pos as usize, q, ref_contig, out_cig, &mut ncig);
    let big_clip = (ncig > 0 && out_cig[0].op == 3 && out_cig[0].len >= 6)
        || (ncig > 0 && out_cig[ncig - 1].op == 3 && out_cig[ncig - 1].len >= 6);
    (out_pos, out_end, ncig, best_sc, big_clip)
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
    // The exact-size iterator lets Vec fill a contiguous span, avoiding a
    // capacity check per base. An ambiguous base always carries the N sentinel.
    dst.extend(seq.iter().zip(qual).map(|(&b, &q)| {
        if b >= 4 { 0x3F } else { (b << 6) | q.min(62) }
    }));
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

#[derive(Default, Clone, Copy)]
struct StageCProfTotals {
    sw_ns: u64,
    pack_ns: u64,
    sw_reads: u64,
    ug_reads: u64,
}

impl StageCProfTotals {}

/// Compile-time specialized Stage C profiling hook so disabled profiling
/// compiles away all per-read branches, timers, and subchunk result fields.
trait StageCProf: Send + Sized {
    const ENABLED: bool;
    type Timer;
    fn new() -> Self;
    fn start() -> Self::Timer;
    fn record_ug(&mut self);
    fn record_sw(&mut self, t0: Self::Timer);
    fn finish_sub(&mut self, t0: Self::Timer);
    fn accumulate_ref(&self, totals: &mut StageCProfTotals);
}

struct StageCProfDisabled;

impl StageCProf for StageCProfDisabled {
    const ENABLED: bool = false;
    type Timer = ();
    #[inline(always)]
    fn new() -> Self {
        Self
    }
    #[inline(always)]
    fn start() -> Self::Timer {}
    #[inline(always)]
    fn record_ug(&mut self) {}
    #[inline(always)]
    fn record_sw(&mut self, _t0: Self::Timer) {}
    #[inline(always)]
    fn finish_sub(&mut self, _t0: Self::Timer) {}
    #[inline(always)]
    fn accumulate_ref(&self, _totals: &mut StageCProfTotals) {}
}

struct StageCProfEnabled {
    sw_ns: u64,
    pack_ns: u64,
    sw_reads: u64,
    ug_reads: u64,
}

impl StageCProf for StageCProfEnabled {
    const ENABLED: bool = true;
    type Timer = Instant;
    #[inline(always)]
    fn new() -> Self {
        Self {
            sw_ns: 0,
            pack_ns: 0,
            sw_reads: 0,
            ug_reads: 0,
        }
    }
    #[inline(always)]
    fn start() -> Self::Timer {
        Instant::now()
    }
    #[inline(always)]
    fn record_ug(&mut self) {
        self.ug_reads += 1;
    }
    #[inline(always)]
    fn record_sw(&mut self, t0: Self::Timer) {
        self.sw_ns += t0.elapsed().as_nanos() as u64;
        self.sw_reads += 1;
    }
    #[inline(always)]
    fn finish_sub(&mut self, t0: Self::Timer) {
        self.pack_ns = (t0.elapsed().as_nanos() as u64).saturating_sub(self.sw_ns);
    }
    #[inline(always)]
    fn accumulate_ref(&self, totals: &mut StageCProfTotals) {
        totals.sw_ns += self.sw_ns;
        totals.pack_ns += self.pack_ns;
        totals.sw_reads += self.sw_reads;
        totals.ug_reads += self.ug_reads;
    }
}

type SubChunkOut<P> = (u64, u64, Vec<Vec<u8>>, Vec<u64>, P);

#[allow(clippy::too_many_arguments)]
fn run_stage_c_subchunks<P: StageCProf>(
    cur: usize,
    base_id: u32,
    rlen: usize,
    n_primary: usize,
    index: &MinimizerIndex,
    r1_2b: &[u8],
    r2_2b: &[u8],
    r1_bq: &[u8],
    r2_bq: &[u8],
    pout: &[DvPairOut],
) -> Vec<SubChunkOut<P>> {
    const {
        assert!(std::mem::size_of::<StageCProfDisabled>() == 0);
    }
    const SUB_CHUNK: usize = 4096;
    let n_sub = cur.div_ceil(SUB_CHUNK);

    (0..n_sub)
        .into_par_iter()
        .map_init(CigarScratch::new, |cigar_sc, si| {
            let t_sub = P::start();
            let mut prof = P::new();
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
                        prof.record_ug();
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
                        let t_sw = P::start();
                        let (a0, a1, nc) = align_read_cigar_cpu_with(
                            &os[m][..rlen],
                            ref_c,
                            est,
                            &mut cigs[m],
                            cigar_sc,
                        );
                        prof.record_sw(t_sw);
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
            prof.finish_sub(t_sub);
            (c_mapped, c_proper, bufs, cnts, prof)
        })
        .collect()
}

#[allow(clippy::too_many_arguments)]
fn drain_stage_c_chunk<P: StageCProf>(
    cur: usize,
    base_id: u32,
    rlen: usize,
    n_primary: usize,
    index: &MinimizerIndex,
    r1_2b: &[u8],
    r2_2b: &[u8],
    r1_bq: &[u8],
    r2_bq: &[u8],
    pout: &[DvPairOut],
    cfiles: &mut [BufWriter<File>],
    cread_counts: &mut [u64],
    total_mapped: &mut u64,
    total_proper: &mut u64,
    stage_c_par_s: &mut f64,
    spill_write_s: &mut f64,
    total_spill_bytes: &mut u64,
    prof_totals: &mut StageCProfTotals,
) -> io::Result<()> {
    let t_par = if P::ENABLED { Some(Instant::now()) } else { None };
    let sub_results = run_stage_c_subchunks::<P>(
        cur, base_id, rlen, n_primary, index, r1_2b, r2_2b, r1_bq, r2_bq, pout,
    );
    if let Some(t0) = t_par {
        *stage_c_par_s += t0.elapsed().as_secs_f64();
    }
    let mut write_res: io::Result<()> = Ok(());
    if P::ENABLED {
        for (_, _, _, _, prof) in &sub_results {
            prof.accumulate_ref(prof_totals);
        }
    }
    let t_spill = if P::ENABLED { Some(Instant::now()) } else { None };
    for (cm, cp, bufs, cnts, _) in sub_results {
        *total_mapped += cm;
        *total_proper += cp;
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
                    if P::ENABLED {
                        *total_spill_bytes += 8 + bufs[c].len() as u64;
                    }
                    cread_counts[c] += cnts[c];
                }
            }
        }
    }
    if let Some(t0) = t_spill {
        *spill_write_s += t0.elapsed().as_secs_f64();
    }
    write_res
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
        // Reserve the CUDA stream before touching and locking the alignment
        // scratch on unified-memory systems. Keep both on this worker.
        let idx_view = idx_g.gpu_view(rlen as u32)?;
        let mut session = DvAlignSession::new(&idx_view, CHUNK_PAIRS)
            .map_err(|e| io::Error::other(format!("GPU align session init: {e}")))?;
        let mut scratch = DvAlignScratch::new(CHUNK_PAIRS)
            .map_err(|e| io::Error::other(format!("GPU scratch alloc: {e}")))?;
        let mut s = 0usize;
        let mut bootstrap = true;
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
                    let (r1, r2, out) =
                        (r1_2b.as_slice(), r2_2b.as_slice(), pair_out.as_mut_slice());
                    if bootstrap {
                        bootstrap = false;
                        session.align_bootstrap(r1, r2, cur, &mut scratch, out, |pairs| {
                            learn_insert_model(pairs, rlen)
                        })
                    } else {
                        session.align_batch(r1, r2, cur, &mut scratch, out)
                    }
                    .map_err(|e| io::Error::other(format!("GPU minalign failed: {e}")))?;
                    bmb_gpu::record_pipeline_gpu_use();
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

    // Stage C: Rayon CPU Banded SW Traceback + Pack + Per-Contig Sequential Spill.
    // Presence-based activation (`BMB_DV_PROFILE` set to any value), matching Pass 2 `prep.rs`.
    let profile = std::env::var_os("BMB_DV_PROFILE").is_some();
    let mut s = 0usize;
    let mut chunk_idx = 0usize;
    let mut total_pairs = 0u64;
    let mut total_mapped = 0u64;
    let mut total_proper = 0u64;
    let mut cpu_busy_s = 0.0f64;
    let mut stage_c_par_s = 0.0f64;
    let mut spill_write_s = 0.0f64;
    let mut prof_totals = StageCProfTotals::default();
    let mut total_spill_bytes = 0u64;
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

            let write_res = if profile {
                drain_stage_c_chunk::<StageCProfEnabled>(
                    cur,
                    base_id,
                    rlen,
                    n_primary,
                    index,
                    r1_2b,
                    r2_2b,
                    r1_bq,
                    r2_bq,
                    pout,
                    &mut cfiles,
                    &mut cread_counts,
                    &mut total_mapped,
                    &mut total_proper,
                    &mut stage_c_par_s,
                    &mut spill_write_s,
                    &mut total_spill_bytes,
                    &mut prof_totals,
                )
            } else {
                drain_stage_c_chunk::<StageCProfDisabled>(
                    cur,
                    base_id,
                    rlen,
                    n_primary,
                    index,
                    r1_2b,
                    r2_2b,
                    r1_bq,
                    r2_bq,
                    pout,
                    &mut cfiles,
                    &mut cread_counts,
                    &mut total_mapped,
                    &mut total_proper,
                    &mut stage_c_par_s,
                    &mut spill_write_s,
                    &mut total_spill_bytes,
                    &mut prof_totals,
                )
            };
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
    let t_flush = profile.then(Instant::now);
    for w in &mut cfiles {
        w.flush()?;
    }
    if let Some(t0) = t_flush {
        spill_write_s += t0.elapsed().as_secs_f64();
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
    if profile {
        eprintln!(
            "[bmb-dv] Pass 1 profile: wall={wall_s:.4}s rd={read_busy_s:.4}s gpu={gpu_busy_s:.4}s cpu={cpu_busy_s:.4}s | stage_c_par={stage_c_par_s:.4}s spill_write={spill_write_s:.4}s ({:.1} MiB) | worker_elapsed_sum: sw={:.4}s ({} reads) pack_other={:.4}s (ug={} reads)",
            total_spill_bytes as f64 / (1024.0 * 1024.0),
            prof_totals.sw_ns as f64 / 1e9,
            prof_totals.sw_reads,
            prof_totals.pack_ns as f64 / 1e9,
            prof_totals.ug_reads,
        );
    }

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
    use bmb_gpu::dv::{minalign_batch, minalign_bootstrap};

    #[test]
    fn prefix_matches_serial_across_lane_boundaries() {
        for len in 0..=129 {
            for peak in 0..len {
                let mut values: Vec<i16> = (0..len)
                    .map(|i| if i == peak { 301 } else { (i * 13 % 71) as i16 - 60 })
                    .collect();
                let mut expected = values.clone();
                for i in 1..len {
                    expected[i] = expected[i].max(expected[i - 1]);
                }
                bmb_simd::dv_sw::prefix_max(&mut values);
                assert_eq!(values, expected);
            }
        }
    }

    #[test]
    fn pestat_trims_outliers_and_matches_bwa() {
        use bmb_align::{extend::Region, pair::pestat};
        let mut spans: Vec<_> = (200..400).step_by(10).collect();
        spans.insert(0, 9999);
        let l_pac = 20_000;
        let regs: Vec<_> = spans
            .iter()
            .flat_map(|&d| {
                [100, 2 * l_pac - 1 - (100 + d as i64)].map(|rb| {
                    vec![Region {
                        rb,
                        score: 150,
                        ..Region::default()
                    }]
                })
            })
            .collect();
        let (expected, _) = pestat(l_pac, &regs);
        let (stats, _) = insert_model(&mut spans);
        assert_eq!(stats, expected[1]);
        assert_eq!((stats.low, stats.high, stats.avg), (1, 690, 295.0));
        assert_eq!(stats.std, 3325.0_f64.sqrt());
        for n in 0..10 {
            let (stats, model) = insert_model(&mut spans[..n]);
            assert!(stats.failed);
            assert_eq!((model.low, model.high), (0, 1500));
            assert!(model.penalties.iter().all(|&p| p == 0));
        }
        for d in [300, 5000] {
            let (stats, model) = insert_model(&mut [d; 10]);
            assert!(!stats.failed);
            assert_eq!((model.low, model.high), (d as i32, d as i32));
            assert_eq!(model.penalties[(d as usize).min(4095)], 0);
        }
    }

    #[test]
    fn insert_penalties_reproduce_bwa_integer_pair_scores() {
        let (stats, model) =
            insert_model(&mut [220, 270, 300, 350, 360, 375, 380, 405, 420, 470, 505]);
        for d in model.low..=model.high {
            let z = (f64::from(d) - stats.avg).abs() / stats.std;
            let tail = bmb_align::libm::erfc(z * std::f64::consts::FRAC_1_SQRT_2);
            let l = bmb_align::glibc_math::log(2.0 * tail) * 0.721;
            for s in 60..=302 {
                let expected = ((l.mul_add(1.0, f64::from(s)) + 0.499) as i32).max(0);
                assert_eq!(
                    (s - i32::from(model.penalties[d as usize])).max(0),
                    expected,
                    "d={d}, S={s}"
                );
            }
        }
    }

    #[test]
    fn bootstrap_observations_include_long_unpaired_fr_in_either_read_order() {
        let p = DvPairOut {
            pos1: 100,
            pos2: 1950,
            strand2: 1,
            mq1: 40,
            mq2: 40,
            sc1: 100,
            sc2: 100,
            ..Default::default()
        };
        assert_eq!(fr_observation(&p, 150), Some(2000));
        assert_eq!(
            fr_observation(
                &DvPairOut {
                    pos1: p.pos2,
                    pos2: p.pos1,
                    strand1: 1,
                    strand2: 0,
                    ..p
                },
                150
            ),
            Some(2000)
        );
        for invalid in [
            DvPairOut { strand2: 0, ..p },
            DvPairOut { tid1: 1, ..p },
            DvPairOut { pos1: 2200, ..p },
            DvPairOut { pos2: 10_000, ..p },
            DvPairOut { sc1: 99, ..p },
            DvPairOut { mq2: 39, ..p },
        ] {
            assert_eq!(fr_observation(&invalid, 150), None);
        }
    }

    #[test]
    #[ignore = "requires a CUDA or Metal GPU"]
    fn gpu_bootstrap_repairs_long_fragments_and_reuses_model() {
        const RLEN: usize = 150;
        let starts: Vec<_> = (0..28).map(|i| 100 + i * 2500).collect();
        let spans: Vec<_> = (0..28).map(|i| 1800 + 5 * (i % 16)).collect();
        let mut reference: Vec<_> = (0..70_000)
            .map(|i| (crate::index::mix64(i) & 3) as u8)
            .collect();
        // Twelve identical forward loci, each with a different unique reverse mate.
        let first_copy = starts[16];
        for &pos in &starts[17..] {
            reference.copy_within(first_copy..first_copy + RLEN, pos);
        }
        let mut fasta = b">chr1\n".to_vec();
        fasta.extend(reference.iter().map(|&b| crate::index::bit2_to_ascii(b)));
        let path = std::env::temp_dir().join(format!("bmb-wave2-{}.fa", std::process::id()));
        fs::write(&path, fasta).unwrap();
        let index = MinimizerIndex::build_from_fasta_with_bits(&path, None, 15, None).unwrap();
        fs::remove_file(path).unwrap();
        let view = index.gpu_view(RLEN as u32).unwrap();
        let n = starts.len();
        let mut r1 = HostBuf::new(n * RLEN).unwrap();
        let mut r2 = HostBuf::new(n * RLEN).unwrap();
        for (i, (&f, &d)) in starts.iter().zip(&spans).enumerate() {
            let dest = i * RLEN..(i + 1) * RLEN;
            r1.as_mut_slice()[dest.clone()].copy_from_slice(&reference[f..f + RLEN]);
            for (out, &b) in r2.as_mut_slice()[dest]
                .iter_mut()
                .zip(reference[f + d - RLEN..f + d].iter().rev())
            {
                *out = 3 - b;
            }
        }
        // Remove all exact 21-mers from one mate in each direction. These pairs
        // can only be recovered by rescue after learning the long insert distribution.
        for off in (10..RLEN).step_by(19) {
            r1.as_mut_slice()[off] ^= 1;
            r2.as_mut_slice()[RLEN + off] ^= 1;
        }
        let mut scratch = DvAlignScratch::new(n).unwrap();
        let mut output = DvPairOutBuf::new(n).unwrap();
        minalign_bootstrap(
            &view,
            r1.as_slice(),
            r2.as_slice(),
            n,
            &mut scratch,
            output.as_mut_slice(),
            |pairs| {
                assert!(pairs.iter().all(|p| p.proper == 0));
                let m = learn_insert_model(pairs, RLEN);
                assert!(m.low > 1500 && m.low <= spans[0] as i32 && m.high >= spans[n - 1] as i32);
                m
            },
        )
        .unwrap();
        let repaired = output.as_slice().to_vec();
        eprintln!(
            "paired record digest: {}",
            crate::index::digest_hex(&crate::index::sha256_bytes(
                format!("{repaired:?}").as_bytes()
            ))
        );
        for ((p, &pos), &span) in repaired.iter().zip(&starts).zip(&spans) {
            assert_eq!(
                (p.proper, p.pos1, p.pos2, p.tlen),
                (1, pos as i32, (pos + span - RLEN) as i32, span as i32)
            );
        }
        minalign_batch(
            &view,
            r1.as_slice(),
            r2.as_slice(),
            n,
            &mut scratch,
            output.as_mut_slice(),
        )
        .unwrap();
        assert_eq!(output.as_slice(), repaired);

        // A point-mass model gives the upstream rescue a 64-base seed window.
        let d = spans[0] as i32;
        minalign_bootstrap(
            &view,
            r1.as_slice(),
            r2.as_slice(),
            n,
            &mut scratch,
            output.as_mut_slice(),
            |_| DvInsertModel {
                low: d,
                high: d,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(output.as_slice()[0].tlen, d);
        for (pair, &span) in output.as_slice().iter().zip(&spans) {
            assert_eq!(pair.proper == 1, span == d as usize);
        }
    }

    fn paired_record_digest(records: &[DvPairOut]) -> String {
        let mut bytes = Vec::new();
        for p in records {
            bytes.extend(p.tid1.to_le_bytes());
            bytes.extend(p.tid2.to_le_bytes());
            bytes.extend(p.pos1.to_le_bytes());
            bytes.extend(p.pos2.to_le_bytes());
            bytes.extend(p.sc1.to_le_bytes());
            bytes.extend(p.sc2.to_le_bytes());
            bytes.extend(p.tlen.to_le_bytes());
            bytes.extend([
                p.mq1,
                p.mq2,
                p.strand1,
                p.strand2,
                p.ungapped1,
                p.ungapped2,
                p.proper,
                p.pad,
            ]);
        }
        crate::index::digest_hex(&crate::index::sha256_bytes(&bytes))
    }

    #[test]
    #[ignore = "requires a CUDA or Metal GPU"]
    fn gpu_wave31_pair_mapq() {
        use crate::index::{bit2_to_ascii, extract_contig_minimizers, k21_occ, mix64};
        const LEN: usize = 151;
        let template = |seed: u64| {
            (0..800)
                .map(|i| (mix64(seed + i) & 3) as u8)
                .collect::<Vec<_>>()
        };
        let mates = |seq: &[u8]| {
            (
                seq[100..100 + LEN].to_vec(),
                seq[450..450 + LEN]
                    .iter()
                    .rev()
                    .map(|b| 3 - b)
                    .collect::<Vec<_>>(),
            )
        };
        let mut contigs = Vec::new();
        let mut pairs = Vec::new();
        for copies in [2, 1] {
            let seq = template(copies * 1000);
            let (r1, mut r2) = mates(&seq);
            // No exact 21-mer survives on mate 2.
            for off in (10..LEN).step_by(19) {
                r2[off] ^= 1;
            }
            pairs.push((r1, r2));
            contigs.extend(std::iter::repeat_n(seq, copies as usize));
        }
        let primary = template(3000);
        let (forward, _) = mates(&primary);
        let mut paralog = template(4000);
        paralog[100..100 + LEN].copy_from_slice(&forward);
        for off in [21, 52, 101] {
            paralog[100 + off] ^= 1;
        }
        pairs.push((forward.clone(), mates(&paralog).1));
        // Without a usable mate, MAPQ reflects the discovered SE runner-up.
        pairs.push((forward.clone(), vec![4; LEN]));
        contigs.extend([primary, paralog]);

        let repeated = template(5000);
        pairs.push(mates(&repeated));
        let mut anchored = template(6000);
        anchored[100..100 + LEN].copy_from_slice(&repeated[100..100 + LEN]);
        pairs.push(mates(&anchored));
        contigs.push(anchored);
        contigs.extend(std::iter::repeat_n(repeated, 39));
        // Give the reverse read its fortieth copy outside pairing range.
        let mut decoy = template(7000);
        decoy[450..450 + LEN].copy_from_slice(&contigs.last().unwrap()[450..450 + LEN]);
        contigs.push(decoy);

        let mut fasta = Vec::new();
        for (i, seq) in contigs.iter().enumerate() {
            writeln!(fasta, ">chr{}", i + 1).unwrap();
            fasta.extend(seq.iter().copied().map(bit2_to_ascii));
            fasta.push(b'\n');
        }
        let path = std::env::temp_dir().join(format!("bmb-wave31-{}.fa", std::process::id()));
        fs::write(&path, fasta).unwrap();
        let index = MinimizerIndex::build_from_fasta_with_bits(&path, None, 14, None).unwrap();
        fs::remove_file(path).unwrap();
        let seeds = extract_contig_minimizers(&forward, 0);
        let unique = seeds
            .iter()
            .filter(|&&(key, _)| k21_occ(index.ht.as_slice(), key) == 1)
            .count();
        assert_eq!((unique, seeds.len()), (13, 22));

        let view = index.gpu_view(LEN as u32).unwrap();
        let mut scratch = DvAlignScratch::new(pairs.len()).unwrap();
        let mut output = DvPairOutBuf::new(pairs.len()).unwrap();
        let mut r1 = HostBuf::new(pairs.len() * LEN).unwrap();
        let mut r2 = HostBuf::new(pairs.len() * LEN).unwrap();
        for (i, (a, b)) in pairs.iter().enumerate() {
            r1.as_mut_slice()[i * LEN..(i + 1) * LEN].copy_from_slice(a);
            r2.as_mut_slice()[i * LEN..(i + 1) * LEN].copy_from_slice(b);
        }
        minalign_batch(
            &view,
            r1.as_slice(),
            r2.as_slice(),
            pairs.len(),
            &mut scratch,
            output.as_mut_slice(),
        )
        .unwrap();
        let records = output.as_slice();
        let digest = paired_record_digest(records);
        eprintln!("Wave 3.1 paired record SHA-256 {digest}");
        let [tied, unique, secondary, single, _double, anchored] = records else {
            unreachable!()
        };
        assert_eq!((tied.proper, tied.mq1, tied.mq2), (1, 0, 0));
        assert_eq!((unique.proper, unique.mq1, unique.mq2), (1, 60, 40));
        assert_eq!(
            (secondary.proper, secondary.tid1, secondary.pos1),
            (1, 4, 100)
        );
        // Pair score exceeds the unpaired alternative by two points (17 - 15).
        assert_eq!((secondary.sc1, secondary.mq1), (136, 12));
        assert_eq!((single.proper, single.tid1, single.sc1), (0, 3, LEN as i16));
        assert!(single.mq1 < 60);
        assert!(anchored.proper == 1 && anchored.mq1 >= 35);
    }

    #[test]
    #[ignore = "requires a CUDA or Metal GPU"]
    fn gpu_k51_recovers_copy_42() {
        use crate::index::{MAX_OCC, bit2_to_ascii, extract_contig_minimizers, k21_occ, mix64};
        const RLEN: usize = 151;
        const UNIT: usize = 180;
        const COPIES: usize = 600;
        const TARGET: usize = 41; // copy 42, one-based
        let plain: Vec<u8> = (0..UNIT as u64).map(|i| (mix64(i) & 3) as u8).collect();
        let mut left = plain.clone();
        left[65] ^= 1;
        let mut right = plain.clone();
        right[95] ^= 1;
        let mut target = left.clone();
        target[95] ^= 1;

        // Each SNP has 599 single-SNP decoys plus the target copy. A seed must span
        // both SNPs to be unique, so a short seed cannot resolve this pair.
        let mut fasta = b">chr1\n".to_vec();
        for i in 0..COPIES {
            let seq = if i == TARGET { &target } else { &plain };
            fasta.extend(seq.iter().copied().map(bit2_to_ascii));
            fasta.push(b'N');
        }
        fasta.extend_from_slice(b"\n>decoys\n");
        for seq in [&left, &right] {
            for _ in 1..COPIES {
                fasta.extend(seq.iter().copied().map(bit2_to_ascii));
                fasta.push(b'N');
            }
        }
        let path = std::env::temp_dir().join(format!("bmb-wave3-{}.fa", std::process::id()));
        fs::write(&path, fasta).unwrap();
        let index = MinimizerIndex::build_from_fasta_with_bits(&path, None, 12, None).unwrap();
        fs::remove_file(path).unwrap();
        let fwd = &target[3..3 + RLEN];
        let rev: Vec<_> = target[19..19 + RLEN].iter().rev().map(|b| 3 - b).collect();
        for mate in [fwd, &rev] {
            let counts: Vec<_> = extract_contig_minimizers(mate, 0)
                .iter()
                .map(|&(key, _)| k21_occ(index.ht.as_slice(), key))
                .collect();
            assert!(counts.contains(&(COPIES as u32)));
            assert!(counts.iter().all(|&occ| occ > MAX_OCC));
        }
        let mut r1 = HostBuf::new(2 * RLEN).unwrap();
        let mut r2 = HostBuf::new(2 * RLEN).unwrap();
        r1.as_mut_slice().copy_from_slice(&[fwd, &rev].concat());
        r2.as_mut_slice().copy_from_slice(&[&rev[..], fwd].concat());
        let view = index.gpu_view(RLEN as u32).unwrap();
        let mut scratch = DvAlignScratch::new(2).unwrap();
        let mut output = DvPairOutBuf::new(2).unwrap();
        let mut first = None;
        for _ in 0..2 {
            minalign_batch(
                &view,
                r1.as_slice(),
                r2.as_slice(),
                2,
                &mut scratch,
                output.as_mut_slice(),
            )
            .unwrap();
            if let Some(records) = first.as_ref() {
                assert_eq!(output.as_slice(), records);
            } else {
                first = Some(output.as_slice().to_vec());
            }
            let origin = (TARGET * (UNIT + 1)) as i32;
            for (p, (start1, start2, strand1, strand2)) in
                output.as_slice().iter().zip([(3, 19, 0, 1), (19, 3, 1, 0)])
            {
                assert_eq!(
                    (
                        p.tid1, p.tid2, p.pos1, p.pos2, p.strand1, p.strand2, p.proper
                    ),
                    (0, 0, origin + start1, origin + start2, strand1, strand2, 1)
                );
                assert!(p.mq1 >= 40 && p.mq2 >= 40, "{p:?}");
            }
        }
        let digest = paired_record_digest(output.as_slice());
        eprintln!("Wave 3 paired record SHA-256 {digest}");
        assert_eq!(
            digest,
            "ad1022d2ab5f076d745bfc77ae5d12efc6bfb0ee57b9ed8ca0ed5cc2139e178e"
        );

        let short_only = bmb_gpu::dv::DvIndexView::new(
            index.ref_flat.as_slice(),
            &index.contig_offs.as_u64s()[..index.n_contigs],
            &index.contig_lens.as_u32s()[..index.n_contigs],
            index.ht.as_slice(),
            &index.postings.as_u64s()[..index.total_postings],
            index.ht_bits,
            MAX_OCC,
            RLEN as u32,
        )
        .unwrap();
        minalign_batch(
            &short_only,
            r1.as_slice(),
            r2.as_slice(),
            2,
            &mut scratch,
            output.as_mut_slice(),
        )
        .unwrap();
        assert!(
            output
                .as_slice()
                .iter()
                .all(|p| (p.tid1, p.tid2) == (u32::MAX, u32::MAX))
        );
    }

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
