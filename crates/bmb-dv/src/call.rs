//! Pass 2: Overlapped per-contig CPU prep || GPU DeepVariant 1.10.0 calling
//! (Small Model MLP + double-buffered 7-channel pileup rendering || Blackwell
//! FP8-E4M3 Inception-v3 CUDA Graph + multiallelic `product` fusion + native
//! BGZF `.vcf.gz` writer).

use std::fs::{File, TryLockError};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc::sync_channel;
use std::time::Instant;

use bmb_gpu::dv::{DV_IMG_BYTES, DV_IMG_C, DV_IMG_H, DV_IMG_W, DvEngine};
use bmb_io::bgzf::ParallelBgzfWriter;
use bmb_io::htsjdk_index::write_tbi_htsjdk_vcf;
use rayon::prelude::*;

use crate::align::ContigManifest;
use crate::bed::TargetBed;
use crate::gvcf::{
    EmittedVariant, write_gvcf_contig, write_gvcf_header, write_gvcf_nonref_pl_tail,
};
use crate::prep::{
    AltAllele, CompactRead, Example, PreparedContig, READ_LOOKBACK, Site, indel_allele_anchor,
    prepare_contig, unpack_base_ascii, unpack_bq,
};

/// Multiallelic probability fusion rule (`postprocess_variants.py` `--multiallelic_mode`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiallelicMode {
    /// DeepVariant 1.10.0 WGS default (`product` across all surviving CVOs).
    Product,
    /// DeepVariant 1.10.0 WES default (`min` across CVOs matching each genotype's allele pair).
    Min,
}

#[derive(Debug, Clone)]
pub struct Pass2Stats {
    pub total_examples: usize,
    pub total_hard: usize,
    pub total_emitted: usize,
    pub wall_s: f64,
    /// Legacy field name. Host wall time in the consumer, including rendering,
    /// inference waits, postprocessing and VCF writes. Excludes queue waits.
    pub gpu_busy_s: f64,
}

#[inline]
pub(crate) fn base_color(c: u8) -> u8 {
    match c {
        b'A' => 250,
        b'G' => 180,
        b'T' => 100,
        b'C' => 30,
        _ => 0,
    }
}

/// Whether the read carries allele `al` at `site_pos`, as DeepVariant's `AlleleCounter` keys
/// it: SNPs by base, INS/DEL by the read's own anchor base plus the inserted bases or deleted
/// length (low-quality insertions support nothing).
#[inline]
pub(crate) fn read_supports_allele(
    rd: &CompactRead,
    pslice: &[u8],
    cig: &[u32],
    refseq: &[u8],
    site_pos: u32,
    al: &AltAllele,
) -> bool {
    let mut rp = rd.pos;
    let mut qp = 0usize;
    for (ci, &cw) in cig.iter().enumerate() {
        let clen = (cw >> 4) as usize;
        let op = cw & 0xF;
        match op {
            0 => {
                // Match DeepVariant AlleleCounter: a valid INS/DEL/S allele from the next op,
                // anchored at `rp + clen - 1`, supersedes the match base at that position.
                let last_superseded = clen > 0
                    && cig.get(ci + 1).is_some_and(|&ncw| {
                        matches!(ncw & 0xF, 1..=3)
                            && indel_allele_anchor(pslice, qp + clen, rp + clen as u32, ncw, refseq)
                                .is_some()
                    });
                let m_end = if last_superseded { clen - 1 } else { clen };
                if al.kind == 0 && site_pos >= rp && site_pos < rp + m_end as u32 {
                    let b = unpack_base_ascii(pslice[qp + (site_pos - rp) as usize]);
                    if b == al.snp_base {
                        return true;
                    }
                }
                rp += clen as u32;
                qp += clen;
            }
            1 => {
                if al.kind == 1
                    && rp == site_pos + 1
                    && clen == al.indel_len as usize
                    && indel_allele_anchor(pslice, qp, rp, cw, refseq) == Some(al.anchor)
                {
                    let ins = &pslice[qp..qp + clen];
                    let bsum: usize = ins.iter().map(|&v| usize::from(unpack_bq(v))).sum();
                    if bsum >= 10 * clen
                        && ins
                            .iter()
                            .zip(&al.ins_seq)
                            .all(|(&v, &b)| unpack_base_ascii(v) == b)
                    {
                        return true;
                    }
                }
                qp += clen;
            }
            2 => {
                if al.kind == 2
                    && rp == site_pos + 1
                    && clen == (-al.indel_len) as usize
                    && indel_allele_anchor(pslice, qp, rp, cw, refseq) == Some(al.anchor)
                {
                    return true;
                }
                rp += clen as u32;
            }
            3 => qp += clen,
            4 => rp += clen as u32,
            _ => {}
        }
    }
    false
}

/// Deterministic splitmix64 PRNG for DeepVariant read downsampling (`> 95` reads).
#[inline]
pub(crate) fn next_u64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// DeepVariant `EncodeRead` drops a read whose base at the candidate (the anchor base for an
/// indel) has `BQ < 10`.
pub(crate) fn low_bq_at_site(rd: &CompactRead, pslice: &[u8], cig: &[u32], site_pos: u32) -> bool {
    let mut rp = rd.pos;
    let mut qp = 0usize;
    for &cw in cig {
        let clen_op = (cw >> 4) as usize;
        match cw & 0xF {
            0 => {
                if site_pos >= rp
                    && site_pos < rp + clen_op as u32
                    && unpack_bq(pslice[qp + (site_pos - rp) as usize]) < 10
                {
                    return true;
                }
                rp += clen_op as u32;
                qp += clen_op;
            }
            1 => {
                if rp > 0 && rp - 1 == site_pos && unpack_bq(pslice[qp]) < 10 {
                    return true;
                }
                qp += clen_op;
            }
            2 => {
                if rp > 0 && rp - 1 == site_pos && qp > 0 && unpack_bq(pslice[qp - 1]) < 10 {
                    return true;
                }
                rp += clen_op as u32;
            }
            3 => qp += clen_op,
            4 => rp += clen_op as u32,
            _ => {}
        }
    }
    false
}

/// Upstream `PileupImageCreator::BuildPileupForOneSample`: when more than `max` reads overlap,
/// shuffle them all (deterministic seed), then take reads in that order, skipping those
/// `keep` rejects, until `max` rows are filled; rows are sorted by position (stable on index).
fn downsample_pileup_reads(
    mut cands: Vec<usize>,
    max: usize,
    mut keep: impl FnMut(usize) -> bool,
    pos_of: impl Fn(usize) -> u32,
) -> Vec<usize> {
    if cands.len() > max {
        let mut rng = 2_101_079_370u64;
        for i in (1..cands.len()).rev() {
            let j = (next_u64(&mut rng) as usize) % (i + 1);
            cands.swap(i, j);
        }
    }
    let mut out = Vec::with_capacity(max.min(cands.len()));
    for idx in cands {
        if out.len() >= max {
            break;
        }
        if keep(idx) {
            out.push(idx);
        }
    }
    out.sort_unstable_by_key(|&idx| (pos_of(idx), idx));
    out
}

/// Render one 100 x 221 x 7 DeepVariant 1.10.0 pileup tensor (`read_overlap_buffer_bp = 5`).
#[allow(clippy::too_many_arguments)]
pub fn render_pileup_image(
    site: &Site,
    ex: &Example,
    refseq: &[u8],
    reads: &[CompactRead],
    packed_pool: &[u8],
    cig_pool: &[u32],
    read_lo: usize,
    read_hi: usize,
    img: &mut [u8],
) {
    const H: usize = DV_IMG_H;
    const W: usize = DV_IMG_W;
    const C: usize = DV_IMG_C;
    const HALF: i64 = 110;
    const REF_H: usize = 5;
    const MAX_READS: usize = H - REF_H;
    const OVERLAP_BUF: i64 = 5;

    let img_start = i64::from(site.pos) - HALF;
    let clen = refseq.len() as i64;
    let ov_start = i64::from(site.pos) - OVERLAP_BUF;
    let ov_end = i64::from(site.end_pos) + OVERLAP_BUF;

    // 5-row reference header
    for col in 0..W {
        let gp = img_start + col as i64;
        if gp < 0 || gp >= clen {
            continue;
        }
        let px = [base_color(refseq[gp as usize]), 254, 254, 70, 152, 50, 254];
        for r in 0..REF_H {
            let dst = (r * W + col) * C;
            img[dst..dst + C].copy_from_slice(&px);
        }
    }

    let mut cand_reads: Vec<usize> = Vec::with_capacity(128);
    for (rel, rd) in reads[read_lo..read_hi].iter().enumerate() {
        if i64::from(rd.pos) >= ov_end {
            break;
        }
        if i64::from(rd.end_pos) <= ov_start || rd.mq < 5 {
            continue;
        }
        cand_reads.push(read_lo + rel);
    }

    let read_slices = |ri: usize| {
        let rd = &reads[ri];
        let pslice = &packed_pool[rd.seq_off as usize..rd.seq_off as usize + rd.seq_len as usize];
        let cig = &cig_pool[rd.cig_off as usize..rd.cig_off as usize + rd.n_cig as usize];
        (rd, pslice, cig)
    };
    let rows = downsample_pileup_reads(
        cand_reads,
        MAX_READS,
        |ri| {
            let (rd, pslice, cig) = read_slices(ri);
            !low_bq_at_site(rd, pslice, cig, site.pos)
        },
        |ri| reads[ri].pos,
    );

    // `downsample_pileup_reads` returns at most `MAX_READS = H - REF_H` rows.
    for (row, ri) in (REF_H..H).zip(rows) {
        let (rd, pslice, cig) = read_slices(ri);

        let mut supports =
            read_supports_allele(rd, pslice, cig, refseq, site.pos, &site.alts[ex.a1]);
        if !supports && ex.a2 >= 0 {
            supports = read_supports_allele(
                rd,
                pslice,
                cig,
                refseq,
                site.pos,
                &site.alts[ex.a2 as usize],
            );
        }

        let mq_px = (254.0f32 * (f32::from(rd.mq.min(60)) / 60.0f32)) as u8;
        let st_px = if rd.is_rev != 0 { 240u8 } else { 70u8 };
        let sup_px = if supports { 254u8 } else { 152u8 };
        let isz_px = (254.0f32 * (f32::from(rd.abs_tlen.min(1000)) / 1000.0f32)) as u8;
        let row_off = row * W * C;

        let mut rp = rd.pos;
        let mut qp = 0usize;
        for &cw in cig {
            let clen_op = (cw >> 4) as usize;
            let op = cw & 0xF;
            match op {
                0 => {
                    for i in 0..clen_op {
                        let gp = i64::from(rp) + i as i64;
                        let col = gp - img_start;
                        if col >= 0 && (col as usize) < W && gp >= 0 && gp < clen {
                            let v = pslice[qp + i];
                            let rb = unpack_base_ascii(v);
                            let bq = unpack_bq(v).min(40);
                            let bq_px = (254.0f32 * (f32::from(bq) / 40.0f32)) as u8;
                            let p = row_off + (col as usize) * C;
                            img[p] = base_color(rb);
                            img[p + 1] = bq_px;
                            img[p + 2] = mq_px;
                            img[p + 3] = st_px;
                            img[p + 4] = sup_px;
                            img[p + 5] = if rb == refseq[gp as usize] { 50 } else { 254 };
                            img[p + 6] = isz_px;
                        }
                    }
                    rp += clen_op as u32;
                    qp += clen_op;
                }
                1 => {
                    let gp = i64::from(rp) - 1;
                    let col = gp - img_start;
                    if col >= 0 && (col as usize) < W && gp >= 0 && gp < clen {
                        let bq = unpack_bq(pslice[qp]).min(40);
                        let bq_px = (254.0f32 * (f32::from(bq) / 40.0f32)) as u8;
                        let p = row_off + (col as usize) * C;
                        img[p] = 0;
                        img[p + 1] = bq_px;
                        img[p + 2] = mq_px;
                        img[p + 3] = st_px;
                        img[p + 4] = sup_px;
                        img[p + 5] = 254;
                        img[p + 6] = isz_px;
                    }
                    qp += clen_op;
                }
                2 => {
                    let gp = i64::from(rp) - 1;
                    let col = gp - img_start;
                    if col >= 0 && (col as usize) < W && gp >= 0 && gp < clen {
                        let bq_val = if qp > 0 { unpack_bq(pslice[qp - 1]) } else { 20 };
                        let bq_px = (254.0f32 * (f32::from(bq_val.min(40)) / 40.0f32)) as u8;
                        let p = row_off + (col as usize) * C;
                        img[p] = 0;
                        img[p + 1] = bq_px;
                        img[p + 2] = mq_px;
                        img[p + 3] = st_px;
                        img[p + 4] = sup_px;
                        img[p + 5] = 254;
                        img[p + 6] = isz_px;
                    }
                    rp += clen_op as u32;
                }
                3 => qp += clen_op,
                4 => rp += clen_op as u32,
                _ => {}
            }
        }
    }
}

pub(crate) fn simplify_alleles(ref_s: &mut Vec<u8>, alts: &mut [Vec<u8>]) {
    while ref_s.len() > 1 {
        let last = *ref_s.last().unwrap();
        if alts.iter().any(|a| a.len() <= 1 || *a.last().unwrap() != last) {
            break;
        }
        ref_s.pop();
        for a in alts.iter_mut() {
            a.pop();
        }
    }
}

/// Fuse surviving multiallelic CVO probability distributions into diploid genotype
/// probabilities in standard VCF 4.2 ordering `(g1, g2)` with `0 <= g1 <= g2 <= kept.len()`.
pub(crate) fn fuse_multiallelic_probs(
    surv: &[&Example],
    kept: &[usize],
    mode: MultiallelicMode,
) -> (Vec<(usize, usize)>, Vec<f64>) {
    let m = kept.len();
    let mut gts = Vec::with_capacity((m + 1) * (m + 2) / 2);
    let mut gprobs = Vec::with_capacity((m + 1) * (m + 2) / 2);
    let mut psum = 0.0f64;
    for g2 in 0..=m {
        for g1 in 0..=g2 {
            let orig1 = if g1 == 0 { -1 } else { kept[g1 - 1] as i32 };
            let orig2 = if g2 == 0 { -1 } else { kept[g2 - 1] as i32 };
            let fused = match mode {
                MultiallelicMode::Product => {
                    let mut prod = 1.0f64;
                    for ex in surv {
                        let mut ov = 0usize;
                        if orig1 >= 0 && (orig1 == ex.a1 as i32 || orig1 == ex.a2) {
                            ov += 1;
                        }
                        if orig2 >= 0 && (orig2 == ex.a1 as i32 || orig2 == ex.a2) {
                            ov += 1;
                        }
                        prod *= ex.p[ov];
                    }
                    prod
                }
                MultiallelicMode::Min => {
                    let target_ov = usize::from(orig1 >= 0) + usize::from(orig2 >= 0);
                    let mut min_p: Option<f64> = None;
                    for ex in surv {
                        let mut ov = 0usize;
                        if orig1 >= 0 && (orig1 == ex.a1 as i32 || orig1 == ex.a2) {
                            ov += 1;
                        }
                        if orig2 >= 0 && (orig2 == ex.a1 as i32 || orig2 == ex.a2) {
                            ov += 1;
                        }
                        if ov == target_ov {
                            let p = ex.p[ov];
                            min_p = Some(match min_p {
                                Some(cur) => cur.min(p),
                                None => p,
                            });
                        }
                    }
                    min_p.unwrap_or(0.0)
                }
            };
            gts.push((g1, g2));
            gprobs.push(fused);
            psum += fused;
        }
    }
    if psum <= 0.0 {
        // Upstream DeepVariant normalizes an all-zero vector uniformly.
        let unif = 1.0 / (gprobs.len().max(1) as f64);
        gprobs.fill(unif);
        psum = 1.0;
    }
    for gp in &mut gprobs {
        *gp /= psum;
    }
    (gts, gprobs)
}

/// Format Phred-scaled genotype likelihoods (VCF 4.2 `PL`, min-normalized to 0).
pub(crate) fn write_pl(out: &mut String, gprobs: &[f64]) {
    use std::fmt::Write as _;
    let mut raw = [0i32; 45];
    let n = gprobs.len().min(raw.len());
    let mut min_v = i32::MAX;
    for (i, &p) in gprobs.iter().take(n).enumerate() {
        let v = (-10.0 * p.clamp(1e-9, 1.0).log10()).round() as i32;
        raw[i] = v;
        if v < min_v {
            min_v = v;
        }
    }
    if min_v == i32::MAX {
        min_v = 0;
    }
    for (i, &v) in raw.iter().take(n).enumerate() {
        if i > 0 {
            out.push(',');
        }
        let _ = write!(out, "{}", (v - min_v).max(0));
    }
}

/// Format Variant Allele Fraction (`VAF`) matching DeepVariant precision (up to 4 decimals).
pub(crate) fn write_vaf(out: &mut String, alt_cnt: u16, dp: u16) {
    use std::fmt::Write as _;
    if dp == 0 || alt_cnt == 0 {
        out.push('0');
        return;
    }
    let v = (f64::from(alt_cnt) / f64::from(dp)).min(1.0);
    let mut tmp = String::with_capacity(8);
    let _ = write!(tmp, "{v:.4}");
    let trimmed = tmp.trim_end_matches('0').trim_end_matches('.');
    out.push_str(if trimmed.is_empty() { "0" } else { trimmed });
}

pub(crate) enum VcfOut {
    Plain(BufWriter<File>),
    Bgzf(ParallelBgzfWriter<File>),
}

impl VcfOut {
    pub(crate) fn create_staged(stage_path: &Path, is_bgzf: bool) -> io::Result<Self> {
        if let Some(parent) = stage_path.parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent)?;
        }
        let file = File::create(stage_path)?;
        if is_bgzf {
            Ok(Self::Bgzf(ParallelBgzfWriter::new(file, 4)))
        } else {
            Ok(Self::Plain(BufWriter::with_capacity(4 << 20, file)))
        }
    }

    pub(crate) fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.write_all(buf),
            Self::Bgzf(w) => w.write_all(buf),
        }
    }

    pub(crate) fn finish(self) -> io::Result<()> {
        match self {
            Self::Plain(mut w) => w.flush(),
            Self::Bgzf(w) => w.finish().map(|_| ()),
        }
    }
}

/// Exclusive OS advisory lock guarding an output VCF path for the duration of a run.
///
/// Backed by `File::try_lock` (`flock`/`LockFileEx`), so the OS kernel releases it
/// automatically on normal exit, SIGTERM/`timeout`, Ctrl-C, or SIGKILL — preventing
/// stale lock blocking while avoiding lock-inode unlink races (the 0-byte `.lock`
/// file stays on disk).
pub struct OutputLock {
    _file: File,
}

pub fn acquire_output_lock(out_vcf: &Path) -> io::Result<OutputLock> {
    if let Some(parent) = out_vcf.parent()
        && !parent.as_os_str().is_empty()
    {
        std::fs::create_dir_all(parent)?;
    }
    let lock_path = PathBuf::from(format!("{}.lock", out_vcf.display()));
    let file = std::fs::OpenOptions::new()
        .write(true)
        .create(true)
        .truncate(false)
        .open(&lock_path)?;
    match file.try_lock() {
        Ok(()) => Ok(OutputLock { _file: file }),
        Err(TryLockError::WouldBlock) => Err(io::Error::new(
            io::ErrorKind::WouldBlock,
            format!(
                "concurrent writer detected for {} (advisory lock held on {})",
                out_vcf.display(),
                lock_path.display()
            ),
        )),
        Err(TryLockError::Error(e)) => Err(e),
    }
}

fn reject_directory_dest(path: &Path) -> io::Result<()> {
    if std::fs::symlink_metadata(path).is_ok_and(|m| m.is_dir()) {
        return Err(io::Error::new(
            io::ErrorKind::IsADirectory,
            format!("refusing to overwrite directory destination {}", path.display()),
        ));
    }
    Ok(())
}

/// Publish a batch of `(staged_src, final_dst)` files as a single transactional group:
/// rejects any directory destination up front, backs up existing destinations before
/// replacing them, and rolls back every moved file if any rename fails so mixed
/// generations (e.g., new VCF paired with old or missing gVCF) are never left behind.
pub(crate) fn publish_staged_files(pairs: &[(&Path, &Path)]) -> io::Result<()> {
    for &(_, dst) in pairs {
        reject_directory_dest(dst)?;
    }
    let pid = std::process::id();
    let mut moved: Vec<(&Path, Option<PathBuf>)> = Vec::with_capacity(pairs.len());
    for (idx, &(src, dst)) in pairs.iter().enumerate() {
        let backup = PathBuf::from(format!("{}.bak.{pid}.{idx}", dst.display()));
        let had_backup = match std::fs::rename(dst, &backup) {
            Ok(()) => true,
            Err(e) if e.kind() == io::ErrorKind::NotFound => false,
            Err(e) => {
                rollback_published(&moved);
                return Err(e);
            }
        };
        if let Err(e) = std::fs::rename(src, dst) {
            if had_backup {
                let _ = std::fs::rename(&backup, dst);
            }
            rollback_published(&moved);
            return Err(e);
        }
        moved.push((dst, had_backup.then_some(backup)));
    }
    for (_, backup) in moved {
        if let Some(bak) = backup {
            let _ = std::fs::remove_file(bak);
        }
    }
    Ok(())
}

fn rollback_published(moved: &[(&Path, Option<PathBuf>)]) {
    for (dst, backup) in moved.iter().rev() {
        if let Some(bak) = backup {
            let _ = std::fs::rename(bak, dst);
        } else {
            let _ = std::fs::remove_file(dst);
        }
    }
}

/// Publish staged VCF (and optional TBI) while preserving any prior `(out_vcf, out_tbi)`
/// pair if the second rename fails, and never moving or overwriting a directory destination.
pub(crate) fn publish_vcf_pair(
    stage_vcf: &Path,
    out_vcf: &Path,
    stage_tbi: Option<(&Path, &Path)>,
) -> io::Result<()> {
    match stage_tbi {
        Some((st_tbi, out_tbi)) => publish_staged_files(&[(stage_vcf, out_vcf), (st_tbi, out_tbi)]),
        None => publish_staged_files(&[(stage_vcf, out_vcf)]),
    }
}

/// Return `true` if a simplified variant spanning `[pos, pos + ref_len)` should be emitted
/// under optional `target_intervals`. Rechecking after `simplify_alleles` prevents
/// multiallelic candidates anchored just before a target from leaking off-target SNPs
/// once their spanning deletion allele is pruned.
#[inline]
pub(crate) fn simplified_span_overlaps_targets(
    pos: u32,
    ref_len: usize,
    target_intervals: Option<&[(u32, u32)]>,
) -> bool {
    match target_intervals {
        Some(t_ivs) => {
            crate::bed::overlaps_intervals(pos, pos.saturating_add(ref_len as u32), t_ivs)
        }
        None => true,
    }
}

/// Evaluate the final biallelic representation, including sites reduced to
/// one ALT during multiallelic postprocessing. The VCF anchor is zero-based
/// here. Count only reference bases, stopping as soon as eight are found.
fn pcr_indel_filter(
    reference: &[u8],
    anchor: usize,
    ref_allele: &[u8],
    alts: &[Vec<u8>],
    qual: f64,
    het: bool,
    filter: &'static str,
) -> &'static str {
    if filter != "PASS" || !het || qual >= 10.0 || alts.len() != 1 {
        return filter;
    }
    let base = match (ref_allele, alts[0].as_slice()) {
        ([a], [b, x]) | ([a, x], [b]) if a == b && matches!(*x, b'A' | b'C' | b'G' | b'T') => *x,
        _ => return filter,
    };
    let Some(right) = reference.get(anchor + 1..) else {
        return filter;
    };
    let left = reference[..=anchor].iter().rev().take_while(|&&b| b == base);
    let right = right.iter().take_while(|&&b| b == base);
    if left.chain(right).take(8).count() == 8 {
        "PcrHomopolymer"
    } else {
        filter
    }
}

// CPU preparation runs concurrently with rendering and is the bottleneck
// on small hosts. Both Rayon pools require at least one worker.
pub(crate) fn pass2_workers(threads: usize) -> (usize, usize) {
    let render = match threads {
        0..=8 => 1,
        9..=23 => (threads / 4).min(4),
        _ => 8,
    };
    (threads.saturating_sub(render).max(1), render)
}

/// Run Pass 2: overlapped per-contig CPU prep || GPU DeepVariant 1.10.0 calling -> VCF/VCF.GZ
/// (and optional gVCF `.g.vcf.gz` + `.tbi`).
#[allow(clippy::too_many_arguments)]
pub fn run_pass2_call(
    engine: &mut DvEngine,
    manifest: &[ContigManifest],
    primary_refs: &[Vec<u8>],
    spill_dir: &Path,
    keep_spill: bool,
    out_vcf: &Path,
    out_gvcf: Option<&Path>,
    _out_lock: &OutputLock,
    sample_name: &str,
    threads: usize,
    pcr_filter: bool,
    targets: Option<&TargetBed>,
    multiallelic_mode: MultiallelicMode,
) -> io::Result<Pass2Stats> {
    let t_call0 = Instant::now();
    let batch = engine.batch_size();
    let (prep_threads, render_threads) = pass2_workers(threads);

    let prep_pool = rayon::ThreadPoolBuilder::new()
        .num_threads(prep_threads)
        .build()
        .map_err(|e| io::Error::other(e.to_string()))?;
    let render_pool = rayon::ThreadPoolBuilder::new()
        .num_threads(render_threads)
        .build()
        .map_err(|e| io::Error::other(e.to_string()))?;

    let is_bgzf = out_vcf
        .to_str()
        .is_some_and(|s| s.ends_with(".gz") || s.ends_with(".bgz"));
    if let Some(parent) = out_vcf.parent()
        && !parent.as_os_str().is_empty()
    {
        std::fs::create_dir_all(parent)?;
    }
    let pid = std::process::id();
    let stage_vcf = PathBuf::from(format!("{}.tmp.{pid}", out_vcf.display()));
    let stage_tbi = PathBuf::from(format!("{}.tbi.tmp.{pid}", out_vcf.display()));
    let gvcf_stage = match out_gvcf {
        Some(gvcf_path) => {
            if let Some(parent) = gvcf_path.parent()
                && !parent.as_os_str().is_empty()
            {
                std::fs::create_dir_all(parent)?;
            }
            let g_bgzf = gvcf_path
                .to_str()
                .is_some_and(|s| s.ends_with(".gz") || s.ends_with(".bgz"));
            let sg = PathBuf::from(format!("{}.tmp.{pid}", gvcf_path.display()));
            let st = PathBuf::from(format!("{}.tbi.tmp.{pid}", gvcf_path.display()));
            Some((gvcf_path, g_bgzf, sg, st))
        }
        None => None,
    };
    struct StageGuard {
        paths: Vec<PathBuf>,
    }
    impl Drop for StageGuard {
        fn drop(&mut self) {
            for p in &self.paths {
                let _ = std::fs::remove_file(p);
            }
        }
    }
    let mut guarded = vec![stage_vcf.clone(), stage_tbi.clone()];
    if let Some((_, _, sg, st)) = &gvcf_stage {
        guarded.push(sg.clone());
        guarded.push(st.clone());
    }
    let _guard = StageGuard { paths: guarded };

    let backend_label = engine.backend_label();
    let is_wes = !engine.has_small_model();
    let mut vcf = VcfOut::create_staged(&stage_vcf, is_bgzf)?;
    {
        let mut hdr = String::with_capacity(4096);
        hdr.push_str("##fileformat=VCFv4.2\n");
        if is_wes {
            hdr.push_str(&format!(
                "##source=bmb-dv (native GPU minimizer + DeepVariant 1.10.0 WES weights; {} inference)\n",
                backend_label
            ));
        } else {
            hdr.push_str(&format!(
                "##source=bmb-dv (native GPU minimizer + DeepVariant 1.10.0 weights; {} inference)\n",
                backend_label
            ));
        }
        hdr.push_str("##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
        hdr.push_str("##FILTER=<ID=RefCall,Description=\"Genotyping model thinks this site is reference.\">\n");
        hdr.push_str("##FILTER=<ID=LowQual,Description=\"Confidence in this variant being real is below calling threshold.\">\n");
        hdr.push_str("##FILTER=<ID=NoCall,Description=\"Site has depth=0 resulting in no call.\">\n");
        if pcr_filter {
            hdr.push_str("##FILTER=<ID=PcrHomopolymer,Description=\"PCR WGS: biallelic heterozygous 1 bp indel in a reference homopolymer of at least 8 bases with unrounded QUAL below 10\">\n");
        }
        for m in manifest {
            hdr.push_str(&format!("##contig=<ID={},length={}>\n", m.name, m.len));
        }
        hdr.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
        hdr.push_str("##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Conditional genotype quality\">\n");
        hdr.push_str("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n");
        hdr.push_str("##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Read depth for each allele\">\n");
        hdr.push_str("##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"Variant allele fractions.\">\n");
        hdr.push_str("##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods rounded to the closest integer\">\n");
        hdr.push_str(&format!(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}\n"
        ));
        vcf.write_all(hdr.as_bytes())?;
    }
    let mut gvcf_out = match &gvcf_stage {
        Some((_, g_bgzf, sg, _)) => {
            let mut g = VcfOut::create_staged(sg, *g_bgzf)?;
            let mut ghdr = String::with_capacity(4096);
            write_gvcf_header(
                &mut ghdr,
                backend_label,
                manifest,
                sample_name,
                pcr_filter,
                is_wes,
            );
            g.write_all(ghdr.as_bytes())?;
            Some(g)
        }
        None => None,
    };
    let emit_gvcf = gvcf_out.is_some();
    let extract_sm_feats = engine.has_small_model();

    struct ContigPlanItem {
        manifest_idx: usize,
        target_intervals: Option<Vec<(u32, u32)>>,
    }
    let contig_plan: Vec<ContigPlanItem> = manifest
        .iter()
        .enumerate()
        .filter_map(|(mi, m)| match targets {
            Some(bed) => {
                let ivs = bed.intervals_for(&m.name, m.len);
                if ivs.is_empty() {
                    if !keep_spill && m.n_reads > 0 {
                        let _ = std::fs::remove_file(spill_dir.join(format!("t{}.bin", m.cid)));
                    }
                    None
                } else {
                    Some(ContigPlanItem {
                        manifest_idx: mi,
                        target_intervals: Some(ivs),
                    })
                }
            }
            None => Some(ContigPlanItem {
                manifest_idx: mi,
                target_intervals: None,
            }),
        })
        .collect();
    if targets.is_some() && contig_plan.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "target BED has no callable intervals intersecting any reference contig (check contig naming, e.g. 'chr1' vs '1')",
        ));
    }

    let mut tot_examples = 0usize;
    let mut tot_hard = 0usize;
    let mut tot_emitted = 0usize;
    let mut tot_gpu_s = 0.0f64;
    // Host intervals only. Rendering overlaps device execution, so sync measures
    // exposed wait, not total kernel duration. Never synchronize to profile.
    let profile = std::env::var_os("BMB_DV_PROFILE").is_some();
    let mut submit = std::time::Duration::ZERO;
    let mut render = std::time::Duration::ZERO;
    let mut sync = std::time::Duration::ZERO;
    let mut setup = std::time::Duration::ZERO;
    let mut post = std::time::Duration::ZERO;

    let mut img_slots = [vec![0u8; batch * DV_IMG_BYTES], vec![0u8; batch * DV_IMG_BYTES]];
    let mut prob_slots = [vec![0.0f32; batch * 3], vec![0.0f32; batch * 3]];

    std::thread::scope(|scope| -> io::Result<()> {
        // Bounded 1-contig queue so prep runs 1 contig ahead without blowing peak RAM.
        let (tx, rx) = sync_channel::<io::Result<(PreparedContig, Option<Vec<(u32, u32)>>)>>(1);
        let prep_handle = scope.spawn(move || {
            for (pi, plan_item) in contig_plan.iter().enumerate() {
                let m = &manifest[plan_item.manifest_idx];
                if let Some(next_item) = contig_plan.get(pi + 1)
                    && manifest[next_item.manifest_idx].n_reads > 0
                {
                    bmb_mem::advise_willneed(
                        &spill_dir.join(format!("t{}.bin", manifest[next_item.manifest_idx].cid)),
                    );
                }
                let res = prep_pool
                    .install(|| {
                        prepare_contig(
                            m,
                            &primary_refs[m.cid],
                            spill_dir,
                            keep_spill,
                            plan_item.target_intervals.as_deref(),
                            emit_gvcf,
                            extract_sm_feats,
                        )
                    })
                    .map(|pc| (pc, plan_item.target_intervals.clone()));
                let is_err = res.is_err();
                if tx.send(res).is_err() || is_err {
                    break;
                }
            }
        });

        for item in rx {
            let (mut pc, contig_targets) = item?;
            let contig_targets_ref = contig_targets.as_deref();
            let refseq = &primary_refs[pc.cid];
            if pc.examples.is_empty() {
                if let Some(gvcf_w) = gvcf_out.as_mut() {
                    write_gvcf_contig(&pc.name, refseq, &pc.gvcf_counts, &[], &mut |chunk| {
                        gvcf_w.write_all(chunk.as_bytes())
                    })?;
                }
                continue;
            }
            let tg0 = Instant::now();
            let n_ex = pc.examples.len();

            // 1. Small Model MLP on GPU (skipped for WES / models without a Small Model)
            let hard_idx: Vec<usize> = if engine.has_small_model() {
                let mut sm_probs = vec![0.0f32; n_ex * 3];
                engine
                    .small_model_batch(&pc.feats, n_ex, &mut sm_probs)
                    .map_err(|e| io::Error::other(format!("GPU small model: {e}")))?;
                pc.feats.clear();
                pc.feats.shrink_to_fit();

                let mut hard = Vec::with_capacity(n_ex / 3);
                for i in 0..n_ex {
                    let p0 = f64::from(sm_probs[3 * i]);
                    let p1 = f64::from(sm_probs[3 * i + 1]);
                    let p2 = f64::from(sm_probs[3 * i + 2]);
                    pc.examples[i].p = [p0, p1, p2];
                    let pmax = p0.max(p1).max(p2).min(1.0 - 1.25e-10);
                    let gq = -10.0 * (1.0 - pmax).log10();
                    let st_i = &pc.sites[pc.examples[i].site_idx];
                    let is_multi = st_i.alts.len() > 1;
                    let vaf0 = if st_i.dp > 0 {
                        f64::from(st_i.alts[0].stat.cnt) / f64::from(st_i.dp)
                    } else {
                        0.0
                    };
                    let is_shadow_vaf = !is_multi
                        && ((st_i.alts[0].kind == 0 && vaf0 < 0.12)
                            || (st_i.alts[0].kind != 0 && vaf0 < 0.06));
                    let thresh = if pc.examples[i].is_snp_only { 20.0 } else { 28.0 };
                    let resolved = !is_multi && !is_shadow_vaf && gq >= thresh;
                    pc.examples[i].resolved_sm = resolved;
                    if !resolved {
                        hard.push(i);
                    }
                }
                hard
            } else {
                pc.feats.clear();
                pc.feats.shrink_to_fit();
                (0..n_ex).collect()
            };

            // 2. Precompute binary-search read ranges for all hard examples
            let rd_ranges: Vec<(usize, usize)> = render_pool.install(|| {
                hard_idx
                    .par_iter()
                    .map(|&ei| {
                        let st = &pc.sites[pc.examples[ei].site_idx];
                        let lo_pos = st.pos.saturating_sub(READ_LOOKBACK);
                        let hi_pos = st.end_pos + 6;
                        let r_lo = pc.reads.partition_point(|r| r.pos < lo_pos);
                        let r_hi = r_lo + pc.reads[r_lo..].partition_point(|r| r.pos < hi_pos);
                        (r_lo, r_hi)
                    })
                    .collect()
            });

            // 3. Double-buffered async pileup render || Inception-v3 GPU inference
            let n_batches = hard_idx.len().div_ceil(batch);
            let render_into = |base: usize, cur_b: usize, dst: &mut [u8]| {
                // Each render thread zeroes its own images; slots past `cur_b` (last batch only)
                // are zeroed here so the submitted slot matches a fully cleared one.
                let (live, tail) = dst.split_at_mut(cur_b * DV_IMG_BYTES);
                tail.fill(0);
                render_pool.install(|| {
                    live.par_chunks_mut(DV_IMG_BYTES)
                        .enumerate()
                        .for_each(|(bi, img_slice)| {
                            img_slice.fill(0);
                            let hi = base + bi;
                            let ex = &pc.examples[hard_idx[hi]];
                            let st = &pc.sites[ex.site_idx];
                            let (r_lo, r_hi) = rd_ranges[hi];
                            render_pileup_image(
                                st,
                                ex,
                                refseq,
                                &pc.reads,
                                &pc.packed_pool,
                                &pc.cig_pool,
                                r_lo,
                                r_hi,
                                img_slice,
                            );
                        });
                });
            };

            let mut hard_probs = vec![[0.0f64; 3]; hard_idx.len()];
            if profile {
                setup += tg0.elapsed();
            }
            // Queue the next batch before waiting for the previous one. Both backends
            // copy inputs into slot-owned storage at submit and signal per-slot completion.
            // The last iteration drains the tail, including a partial final batch.
            for bi in 0..=n_batches {
                if bi < n_batches {
                    let slot = bi & 1;
                    let base = bi * batch;
                    let count = batch.min(hard_idx.len() - base);
                    let before = profile.then(Instant::now);
                    render_into(base, count, &mut img_slots[slot]);
                    if let Some(start) = before {
                        render += start.elapsed();
                    }
                    let before = profile.then(Instant::now);
                    engine
                        .inception_submit(slot, &img_slots[slot])
                        .map_err(|e| io::Error::other(format!("GPU inception submit: {e}")))?;
                    if let Some(start) = before {
                        submit += start.elapsed();
                    }
                }
                if bi == 0 {
                    continue;
                }
                let cur = (bi - 1) & 1;
                let base = (bi - 1) * batch;
                let cur_b = batch.min(hard_idx.len() - base);
                let before = profile.then(Instant::now);
                engine
                    .inception_sync(cur, &mut prob_slots[cur])
                    .map_err(|e| io::Error::other(format!("GPU inception sync: {e}")))?;
                if let Some(start) = before {
                    sync += start.elapsed();
                }
                for i in 0..cur_b {
                    hard_probs[base + i] = [
                        f64::from(prob_slots[cur][3 * i]),
                        f64::from(prob_slots[cur][3 * i + 1]),
                        f64::from(prob_slots[cur][3 * i + 2]),
                    ];
                }
            }
            let post_start = profile.then(Instant::now);
            for (&ei, &probs) in hard_idx.iter().zip(hard_probs.iter()) {
                pc.examples[ei].p = probs;
            }

            // 4. DeepVariant 1.10.0 postprocessing (`product` for WGS / `min` for WES,
            //    full GT:GQ:DP:AD:VAF:PL + PASS/LowQual/RefCall/NoCall parity)
            let mut out_buf = String::with_capacity(4 << 20);
            let mut emitted_variants: Vec<EmittedVariant> = if emit_gvcf {
                Vec::with_capacity(pc.sites.len())
            } else {
                Vec::new()
            };
            let mut emitted_c = 0usize;
            for st in &pc.sites {
                let k_alts = st.alts.len();
                if k_alts == 1 {
                    let ex = &pc.examples[st.ex_start];
                    let mut best = usize::from(ex.p[1] > ex.p[0]);
                    if ex.p[2] > ex.p[best] {
                        best = 2;
                    }
                    let qual = -10.0 * ex.p[0].max(1.25e-10).log10();
                    let pmax = ex.p[best].min(1.0 - 1.25e-10);
                    let mut gq = (-10.0 * (1.0 - pmax).log10()).round() as i32;
                    let alt_cnt = st.alts[0].stat.cnt;
                    let is_shadow = st.dp > 0
                        && ((st.alts[0].kind == 0
                            && (f64::from(alt_cnt) / f64::from(st.dp)) < 0.12)
                            || (st.alts[0].kind != 0
                                && (f64::from(alt_cnt) / f64::from(st.dp)) < 0.06));
                    let min_pass_qual = if is_shadow { 5.0 } else { 1.0 };
                    let (gt, filter) = if st.dp == 0 || (st.ref_cnt == 0 && alt_cnt == 0) {
                        gq = 0;
                        ("./.", "NoCall")
                    } else if best == 0 {
                        if gq < 20 && !ex.resolved_sm {
                            ("./.", "NoCall")
                        } else {
                            ("0/0", "RefCall")
                        }
                    } else if qual < min_pass_qual {
                        (if best == 1 { "0/1" } else { "1/1" }, "LowQual")
                    } else {
                        (if best == 1 { "0/1" } else { "1/1" }, "PASS")
                    };
                    let mut ref_s = st.ref_seq.clone();
                    let mut alts = vec![st.alts[0].vcf_alt.clone()];
                    simplify_alleles(&mut ref_s, &mut alts);
                    if !simplified_span_overlaps_targets(st.pos, ref_s.len(), contig_targets_ref) {
                        continue;
                    }
                    let filter = if pcr_filter {
                        pcr_indel_filter(refseq, st.pos as usize, &ref_s, &alts, qual, best == 1, filter)
                    } else {
                        filter
                    };
                    let ref_str = std::str::from_utf8(&ref_s).unwrap();
                    let alt0_str = std::str::from_utf8(&alts[0]).unwrap();
                    use std::fmt::Write as _;
                    let _ = write!(
                        out_buf,
                        "{}\t{}\t.\t{ref_str}\t{alt0_str}\t{qual:.1}\t{filter}\t.\tGT:GQ:DP:AD:VAF:PL\t{gt}:{gq}:{}:{},",
                        pc.name,
                        st.pos + 1,
                        st.dp,
                        st.ref_cnt
                    );
                    let _ = write!(out_buf, "{alt_cnt}:");
                    write_vaf(&mut out_buf, alt_cnt, st.dp);
                    out_buf.push(':');
                    write_pl(&mut out_buf, &ex.p);
                    out_buf.push('\n');
                    if emit_gvcf {
                        let mut gline = String::with_capacity(128);
                        let _ = write!(
                            gline,
                            "{}\t{}\t.\t{ref_str}\t{alt0_str},<*>\t{qual:.1}\t{filter}\t.\tGT:GQ:DP:AD:VAF:PL\t{gt}:{gq}:{}:{},{alt_cnt},0:",
                            pc.name,
                            st.pos + 1,
                            st.dp,
                            st.ref_cnt
                        );
                        write_vaf(&mut gline, alt_cnt, st.dp);
                        gline.push_str(",0:");
                        write_pl(&mut gline, &ex.p);
                        write_gvcf_nonref_pl_tail(&mut gline, 1);
                        gline.push('\n');
                        emitted_variants.push(EmittedVariant {
                            start: st.pos,
                            end: st.pos + ref_s.len() as u32,
                            gvcf_line: gline,
                        });
                    }
                    if filter == "PASS" {
                        emitted_c += 1;
                    }
                } else {
                    // Match upstream DeepVariant 1.10.0 `postprocess_variants.py`:
                    // keep ALTs passing QUAL >= 1.0; if all fail, retain ONLY the
                    // single highest-QUAL ALT and derive GT/GQ/PL from that pruned distribution.
                    let mut kept = Vec::new();
                    let mut best_alt_i = 0usize;
                    let mut best_alt_q = -1.0f64;
                    for i in 0..k_alts {
                        let q = -10.0 * pc.examples[st.ex_start + i].p[0].max(1.25e-10).log10();
                        if q > best_alt_q {
                            best_alt_q = q;
                            best_alt_i = i;
                        }
                        if q >= 1.0 {
                            kept.push(i);
                        }
                    }
                    let all_filtered = kept.is_empty();
                    if all_filtered {
                        kept.push(best_alt_i);
                    }
                    let surv: Vec<&Example> = (st.ex_start..st.ex_start + st.ex_count)
                        .map(|e| &pc.examples[e])
                        .filter(|ex| {
                            kept.contains(&ex.a1) && (ex.a2 < 0 || kept.contains(&(ex.a2 as usize)))
                        })
                        .collect();
                    let (gts, gprobs) = fuse_multiallelic_probs(&surv, &kept, multiallelic_mode);
                    let mut best = 0usize;
                    let mut best_p = -1.0f64;
                    for (i, &gp) in gprobs.iter().enumerate() {
                        if gp > best_p {
                            best_p = gp;
                            best = i;
                        }
                    }
                    let qual = -10.0 * gprobs[0].max(1.25e-10).log10();
                    let pmax = gprobs[best].min(1.0 - 1.25e-10);
                    let mut gq = (-10.0 * (1.0 - pmax).log10()).round() as i32;
                    let ad_sum: u32 = u32::from(st.ref_cnt)
                        + kept.iter().map(|&idx| u32::from(st.alts[idx].stat.cnt)).sum::<u32>();
                    let (is_nocall, filter) = if st.dp == 0 || ad_sum == 0 {
                        gq = 0;
                        (true, "NoCall")
                    } else if gts[best] == (0, 0) {
                        if gq < 20 {
                            (true, "NoCall")
                        } else {
                            (false, "RefCall")
                        }
                    } else if qual < 1.0 {
                        (false, "LowQual")
                    } else {
                        (false, "PASS")
                    };
                    let mut ref_s = st.ref_seq.clone();
                    let mut alts: Vec<Vec<u8>> =
                        kept.iter().map(|&idx| st.alts[idx].vcf_alt.clone()).collect();
                    simplify_alleles(&mut ref_s, &mut alts);
                    if !simplified_span_overlaps_targets(st.pos, ref_s.len(), contig_targets_ref) {
                        continue;
                    }
                    let filter = if pcr_filter {
                        pcr_indel_filter(
                            refseq, st.pos as usize, &ref_s, &alts, qual, gts[best] == (0, 1), filter,
                        )
                    } else {
                        filter
                    };
                    let ref_str = std::str::from_utf8(&ref_s).unwrap();
                    let alt_str: Vec<&str> = alts
                        .iter()
                        .map(|a| std::str::from_utf8(a).unwrap())
                        .collect();
                    let alt_joined = alt_str.join(",");
                    use std::fmt::Write as _;
                    let _ = write!(
                        out_buf,
                        "{}\t{}\t.\t{ref_str}\t{alt_joined}\t{qual:.1}\t{filter}\t.\tGT:GQ:DP:AD:VAF:PL\t",
                        pc.name,
                        st.pos + 1,
                    );
                    if is_nocall {
                        out_buf.push_str("./.");
                    } else if filter == "RefCall" {
                        out_buf.push_str("0/0");
                    } else {
                        let _ = write!(out_buf, "{}/{}", gts[best].0, gts[best].1);
                    }
                    let _ = write!(out_buf, ":{gq}:{}:{}", st.dp, st.ref_cnt);
                    for &idx in &kept {
                        let _ = write!(out_buf, ",{}", st.alts[idx].stat.cnt);
                    }
                    out_buf.push(':');
                    for (ki, &idx) in kept.iter().enumerate() {
                        if ki > 0 {
                            out_buf.push(',');
                        }
                        write_vaf(&mut out_buf, st.alts[idx].stat.cnt, st.dp);
                    }
                    out_buf.push(':');
                    write_pl(&mut out_buf, &gprobs);
                    out_buf.push('\n');
                    if emit_gvcf {
                        let mut gline = String::with_capacity(160);
                        let _ = write!(
                            gline,
                            "{}\t{}\t.\t{ref_str}\t{alt_joined},<*>\t{qual:.1}\t{filter}\t.\tGT:GQ:DP:AD:VAF:PL\t",
                            pc.name,
                            st.pos + 1,
                        );
                        if is_nocall {
                            gline.push_str("./.");
                        } else if filter == "RefCall" {
                            gline.push_str("0/0");
                        } else {
                            let _ = write!(gline, "{}/{}", gts[best].0, gts[best].1);
                        }
                        let _ = write!(gline, ":{gq}:{}:{}", st.dp, st.ref_cnt);
                        for &idx in &kept {
                            let _ = write!(gline, ",{}", st.alts[idx].stat.cnt);
                        }
                        gline.push_str(",0:");
                        for &idx in &kept {
                            write_vaf(&mut gline, st.alts[idx].stat.cnt, st.dp);
                            gline.push(',');
                        }
                        gline.push_str("0:");
                        write_pl(&mut gline, &gprobs);
                        write_gvcf_nonref_pl_tail(&mut gline, kept.len());
                        gline.push('\n');
                        emitted_variants.push(EmittedVariant {
                            start: st.pos,
                            end: st.pos + ref_s.len() as u32,
                            gvcf_line: gline,
                        });
                    }
                    if filter == "PASS" {
                        emitted_c += 1;
                    }
                }
                if out_buf.len() >= 4 << 20 {
                    vcf.write_all(out_buf.as_bytes())?;
                    out_buf.clear();
                }
            }
            if !out_buf.is_empty() {
                vcf.write_all(out_buf.as_bytes())?;
            }
            if let Some(gvcf_w) = gvcf_out.as_mut() {
                write_gvcf_contig(
                    &pc.name,
                    refseq,
                    &pc.gvcf_counts,
                    &emitted_variants,
                    &mut |chunk| gvcf_w.write_all(chunk.as_bytes()),
                )?;
            }

            if let Some(start) = post_start {
                post += start.elapsed();
            }
            let gs = tg0.elapsed().as_secs_f64();
            tot_examples += n_ex;
            tot_hard += hard_idx.len();
            tot_emitted += emitted_c;
            tot_gpu_s += gs;
            eprintln!(
                "[bmb-dv] [{:>5}] reads={:8} | ex={:7} hard={:6} ({:.1}% SM) | emitted={:6} | cpu_prep={:.1}s consumer_wall={:.1}s ({:.0} img/s)",
                pc.name,
                pc.reads.len(),
                n_ex,
                hard_idx.len(),
                100.0 * (n_ex - hard_idx.len()) as f64 / n_ex.max(1) as f64,
                emitted_c,
                pc.prep_s,
                gs,
                hard_idx.len() as f64 / gs.max(0.001)
            );
        }
        prep_handle
            .join()
            .map_err(|_| io::Error::other("prep thread panicked"))?;
        Ok(())
    })?;

    // Finish and index ALL staged outputs (VCF + optional gVCF) before publishing
    // any final destination so a gVCF/TBI error cannot leave mixed generations.
    vcf.finish()?;
    let vcf_tbi_path = is_bgzf.then(|| PathBuf::from(format!("{}.tbi", out_vcf.display())));
    if is_bgzf {
        write_tbi_htsjdk_vcf(&stage_vcf, &stage_tbi)?;
    }

    let gvcf_final: Option<(&Path, bool, PathBuf, PathBuf, Option<PathBuf>)> =
        if let (Some(gvcf_w), Some((gvcf_path, g_bgzf, sg, st))) = (gvcf_out, gvcf_stage) {
            gvcf_w.finish()?;
            let g_tbi = g_bgzf.then(|| PathBuf::from(format!("{}.tbi", gvcf_path.display())));
            if g_bgzf {
                write_tbi_htsjdk_vcf(&sg, &st)?;
            }
            Some((gvcf_path, g_bgzf, sg, st, g_tbi))
        } else {
            None
        };

    let mut to_publish: Vec<(&Path, &Path)> = Vec::with_capacity(4);
    to_publish.push((&stage_vcf, out_vcf));
    if let Some(ref tbi_dst) = vcf_tbi_path {
        to_publish.push((&stage_tbi, tbi_dst));
    }
    if let Some((gvcf_path, _, ref sg, ref st, ref g_tbi)) = gvcf_final {
        to_publish.push((sg, gvcf_path));
        if let Some(g_tbi_dst) = g_tbi {
            to_publish.push((st, g_tbi_dst));
        }
    }
    publish_staged_files(&to_publish)?;
    let wall_s = t_call0.elapsed().as_secs_f64();
    eprintln!(
        "[bmb-dv] PASS 2 COMPLETE: {tot_emitted} variants emitted ({tot_examples} examples, {tot_hard} {} Inception-v3) in {wall_s:.2} s (consumer wall={tot_gpu_s:.2} s, {:.0} img/s) -> {}",
        backend_label,
        tot_hard as f64 / tot_gpu_s.max(0.01),
        out_vcf.display()
    );

    if profile {
        eprintln!(
            "[bmb-dv] Pass 2 host seconds: setup_sm={:.4} submit={:.4} render={:.4} sync={:.4} post_vcf={:.4}",
            setup.as_secs_f64(),
            submit.as_secs_f64(),
            render.as_secs_f64(),
            sync.as_secs_f64(),
            post.as_secs_f64()
        );
    }
    Ok(Pass2Stats {
        total_examples: tot_examples,
        total_hard: tot_hard,
        total_emitted: tot_emitted,
        wall_s,
        gpu_busy_s: tot_gpu_s,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pass2_keeps_preparation_workers_on_small_hosts() {
        assert_eq!(pass2_workers(1), (1, 1));
        assert_eq!(pass2_workers(4), (3, 1));
        assert_eq!(pass2_workers(7), (6, 1));
        assert_eq!(pass2_workers(8), (7, 1));
        assert_eq!(pass2_workers(9), (7, 2));
        assert_eq!(pass2_workers(16), (12, 4));
        assert_eq!(pass2_workers(20), (16, 4));
        assert_eq!(pass2_workers(24), (16, 8));
        for threads in 2..=64 {
            let (prep, render) = pass2_workers(threads);
            assert!(prep > 0 && render > 0);
            assert_eq!(prep + render, threads);
        }
    }

    #[test]
    fn pcr_filter_requires_a_low_quality_het_in_a_long_reference_run() {
        let seq = b"CAAAAAAAAG";
        let alt = [b"CA".to_vec()];
        let check = |q, het, filter| pcr_indel_filter(seq, 0, b"C", &alt, q, het, filter);
        assert_eq!(check(9.99, true, "PASS"), "PcrHomopolymer");
        assert_eq!(check(10.0, true, "PASS"), "PASS");
        assert_eq!(check(4.0, false, "PASS"), "PASS");
        assert_eq!(check(4.0, true, "LowQual"), "LowQual");
        assert_eq!(
            pcr_indel_filter(seq, 0, b"CA", &[b"C".to_vec()], 5.0, true, "PASS"),
            "PcrHomopolymer"
        );
        assert_eq!(
            pcr_indel_filter(&seq[..8], 0, b"C", &alt, 5.0, true, "PASS"),
            "PASS"
        );
        assert_eq!(
            pcr_indel_filter(seq, 4, b"A", &[b"AA".to_vec()], 5.0, true, "PASS"),
            "PcrHomopolymer"
        );
        for alts in [
            vec![b"A".to_vec()],
            vec![b"CAA".to_vec()],
            vec![b"CA".to_vec(), b"CG".to_vec()],
        ] {
            assert_eq!(
                pcr_indel_filter(seq, 0, b"C", &alts, 5.0, true, "PASS"),
                "PASS"
            );
        }
    }

    #[test]
    fn simplify_alleles_trims_shared_suffix() {
        let mut r = b"ACGT".to_vec();
        let mut a = vec![b"ATGT".to_vec(), b"AGT".to_vec()];
        simplify_alleles(&mut r, &mut a);
        assert_eq!(r, b"AC");
        assert_eq!(a[0], b"AT");
        assert_eq!(a[1], b"A");
    }

    #[test]
    fn pl_and_vaf_format_matches_vcf42() {
        let mut pl = String::new();
        write_pl(&mut pl, &[0.001, 0.998, 0.001]);
        assert_eq!(pl, "30,0,30");

        let mut vaf = String::new();
        write_vaf(&mut vaf, 15, 30);
        assert_eq!(vaf, "0.5");
        vaf.clear();
        write_vaf(&mut vaf, 0, 30);
        assert_eq!(vaf, "0");
    }

    fn test_allele(
        kind: u8,
        snp_base: u8,
        indel_len: i16,
        anchor: u8,
        ins_seq: &[u8],
    ) -> AltAllele {
        AltAllele {
            kind,
            snp_base,
            indel_len,
            anchor,
            ins_seq: ins_seq.to_vec(),
            vcf_alt: Vec::new(),
            stat: crate::prep::BaseStat::default(),
            stat_all: crate::prep::BaseStat::default(),
        }
    }

    #[test]
    fn read_supports_allele_excludes_superseded_indel_anchor_for_snp() {
        // Read has 5M 2D 5M starting at pos 10; pos 14 (last M base) is superseded by 2D!
        let rd = CompactRead {
            pos: 10,
            end_pos: 22,
            seq_len: 10,
            n_cig: 3,
            ..CompactRead::default()
        };
        let refseq = vec![b'A'; 40];
        let pslice = vec![30u8; 10]; // all 'A' (2-bit 0) with BQ=30
        let cig = vec![5u32 << 4, (2u32 << 4) | 2, 5u32 << 4];
        let snp = test_allele(0, b'A', 0, 0, &[]);
        let del = test_allele(2, 0, -2, b'A', &[]);
        assert!(!read_supports_allele(&rd, &pslice, &cig, &refseq, 14, &snp));
        assert!(read_supports_allele(&rd, &pslice, &cig, &refseq, 14, &del));
        assert!(read_supports_allele(&rd, &pslice, &cig, &refseq, 13, &snp));
    }

    /// M3: INS/DEL support requires the read's own anchor base to match the allele's.
    #[test]
    fn read_supports_allele_requires_matching_anchor_base() {
        // 5M 2I 5M at pos 10: anchor at ref 14, read anchor base 'G', inserted "TT".
        let rd = CompactRead {
            pos: 10,
            end_pos: 20,
            seq_len: 12,
            n_cig: 3,
            ..CompactRead::default()
        };
        let refseq = vec![b'A'; 40];
        let pk = |s: &[u8]| -> Vec<u8> {
            s.iter()
                .map(|&b| (crate::index::base_to_2bit(b) << 6) | 30)
                .collect()
        };
        let pslice = pk(b"AAAAGTTAAAAA");
        let cig = vec![5u32 << 4, (2u32 << 4) | 1, 5u32 << 4];
        let ins_g = test_allele(1, 0, 2, b'G', b"TT");
        let ins_a = test_allele(1, 0, 2, b'A', b"TT");
        assert!(read_supports_allele(
            &rd, &pslice, &cig, &refseq, 14, &ins_g
        ));
        assert!(!read_supports_allele(
            &rd, &pslice, &cig, &refseq, 14, &ins_a
        ));
        // The superseded anchor base never supports a SNP.
        let snp_g = test_allele(0, b'G', 0, 0, &[]);
        assert!(!read_supports_allele(
            &rd, &pslice, &cig, &refseq, 14, &snp_g
        ));
        // A low-quality insertion (mean BQ < 10) supports nothing.
        let mut lowq = pslice.clone();
        lowq[5] = (lowq[5] & 0xC0) | 2;
        lowq[6] = (lowq[6] & 0xC0) | 2;
        assert!(!read_supports_allele(&rd, &lowq, &cig, &refseq, 14, &ins_g));
    }

    /// M1: low-BQ reads are skipped before the 95-row cap, so the rows still fill up.
    #[test]
    fn downsample_pileup_reads_fills_rows_after_filtering() {
        let cands: Vec<usize> = (0..300).collect();
        // Every third read is rejected (low BQ at the site).
        let rows = downsample_pileup_reads(cands.clone(), 95, |i| i % 3 != 0, |i| (i / 2) as u32);
        assert_eq!(rows.len(), 95);
        assert!(rows.iter().all(|&i| i % 3 != 0));
        assert!(rows.windows(2).all(|w| (w[0] / 2, w[0]) < (w[1] / 2, w[1])));
        // Deterministic.
        assert_eq!(
            rows,
            downsample_pileup_reads(cands, 95, |i| i % 3 != 0, |i| (i / 2) as u32)
        );
        // At or below the cap nothing is shuffled away: all valid reads are kept.
        let few: Vec<usize> = (0..90).collect();
        let rows = downsample_pileup_reads(few, 95, |i| i % 3 != 0, |i| i as u32);
        assert_eq!(rows.len(), 60);
    }

    #[test]
    fn bgzf_vcf_writes_valid_tbi_index() {
        let dir = std::env::temp_dir().join(format!("bmb_dv_tbi_test_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let vcf_gz = dir.join("test.vcf.gz");
        let tbi = dir.join("test.vcf.gz.tbi");
        {
            let mut out = VcfOut::create_staged(&vcf_gz, true).unwrap();
            out.write_all(
                b"##fileformat=VCFv4.2\n\
                  ##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
                  ##FILTER=<ID=RefCall,Description=\"Genotyping model thinks this site is reference.\">\n\
                  ##contig=<ID=chr20,length=64444167>\n\
                  ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
                  ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Conditional genotype quality\">\n\
                  ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n\
                  ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Read depth for each allele\">\n\
                  ##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"Variant allele fractions.\">\n\
                  ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods\">\n\
                  #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n\
                  chr20\t1000\t.\tA\tG\t42.3\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:42:30:15,15:0.5:42,0,45\n\
                  chr20\t2000\t.\tC\tT\t0.1\tRefCall\t.\tGT:GQ:DP:AD:VAF:PL\t0/0:35:28:25,3:0.1071:0,35,90\n",
            )
            .unwrap();
            out.finish().unwrap();
        }
        write_tbi_htsjdk_vcf(&vcf_gz, &tbi).unwrap();
        let tbi_bytes = std::fs::read(&tbi).unwrap();
        assert!(tbi_bytes.len() > 28);
        assert_eq!(&tbi_bytes[..2], &[0x1f, 0x8b], "TBI must be BGZF compressed");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn output_lock_blocks_concurrent_writer_and_releases_on_drop() {
        let dir = std::env::temp_dir().join(format!("bmb_dv_lock_test_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let out_vcf = dir.join("sample.vcf.gz");
        let lock1 = acquire_output_lock(&out_vcf).expect("first lock succeeds");
        let err = acquire_output_lock(&out_vcf)
            .err()
            .expect("second concurrent lock must fail");
        assert_eq!(err.kind(), io::ErrorKind::WouldBlock);
        drop(lock1);
        let _lock2 = acquire_output_lock(&out_vcf).expect("lock must succeed after drop");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn publish_vcf_pair_rolls_back_vcf_when_tbi_rename_fails() {
        let dir = std::env::temp_dir().join(format!("bmb_dv_pub_test_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        // Case 1: existing VCF present, TBI destination is a non-empty directory so second rename fails.
        let out_vcf = dir.join("existing.vcf.gz");
        let out_tbi = dir.join("existing.vcf.gz.tbi");
        let stage_vcf = dir.join("existing.vcf.gz.tmp");
        let stage_tbi = dir.join("existing.vcf.gz.tbi.tmp");
        std::fs::write(&out_vcf, b"OLD_VCF_BYTES").unwrap();
        std::fs::create_dir_all(&out_tbi).unwrap();
        std::fs::write(out_tbi.join("blocker"), b"dir_not_empty").unwrap();
        std::fs::write(&stage_vcf, b"NEW_VCF_BYTES").unwrap();
        std::fs::write(&stage_tbi, b"NEW_TBI_BYTES").unwrap();

        let err = publish_vcf_pair(&stage_vcf, &out_vcf, Some((&stage_tbi, &out_tbi)));
        assert!(err.is_err(), "rename onto non-empty directory must fail");
        assert_eq!(
            std::fs::read(&out_vcf).unwrap(),
            b"OLD_VCF_BYTES",
            "prior VCF must be restored when TBI rename fails"
        );

        // Case 2: no prior VCF present, TBI rename fails -> newly published VCF must be removed.
        let fresh_vcf = dir.join("fresh.vcf.gz");
        let fresh_tbi = dir.join("fresh.vcf.gz.tbi");
        let fresh_stage_vcf = dir.join("fresh.vcf.gz.tmp");
        let fresh_stage_tbi = dir.join("fresh.vcf.gz.tbi.tmp");
        std::fs::create_dir_all(&fresh_tbi).unwrap();
        std::fs::write(fresh_tbi.join("blocker"), b"dir_not_empty").unwrap();
        std::fs::write(&fresh_stage_vcf, b"NEW_VCF_BYTES").unwrap();
        std::fs::write(&fresh_stage_tbi, b"NEW_TBI_BYTES").unwrap();

        let err2 = publish_vcf_pair(
            &fresh_stage_vcf,
            &fresh_vcf,
            Some((&fresh_stage_tbi, &fresh_tbi)),
        );
        assert!(err2.is_err());
        assert!(
            !fresh_vcf.exists(),
            "new VCF must be rolled back when TBI rename fails with no prior VCF"
        );

        // Case 3: out_vcf is an existing directory -> must fail with IsADirectory without moving it.
        let dir_vcf = dir.join("dir_dest.vcf.gz");
        let dir_tbi = dir.join("dir_dest.vcf.gz.tbi");
        let dir_stage_vcf = dir.join("dir_dest.vcf.gz.tmp");
        let dir_stage_tbi = dir.join("dir_dest.vcf.gz.tbi.tmp");
        std::fs::create_dir_all(&dir_vcf).unwrap();
        std::fs::write(dir_vcf.join("keep.txt"), b"DO_NOT_MOVE").unwrap();
        std::fs::write(&dir_stage_vcf, b"NEW_VCF").unwrap();
        std::fs::write(&dir_stage_tbi, b"NEW_TBI").unwrap();

        let err3 = publish_vcf_pair(&dir_stage_vcf, &dir_vcf, Some((&dir_stage_tbi, &dir_tbi)))
            .expect_err("directory destination must be rejected");
        assert_eq!(err3.kind(), io::ErrorKind::IsADirectory);
        assert!(dir_vcf.is_dir(), "existing directory must stay in place");
        assert_eq!(
            std::fs::read(dir_vcf.join("keep.txt")).unwrap(),
            b"DO_NOT_MOVE"
        );
        assert!(!dir_tbi.exists(), "TBI must not be published when VCF dest is a directory");

        // Case 4: out_tbi is an existing directory with an existing file at out_vcf -> rejected before rename.
        let dir_tbi_vcf = dir.join("tbi_is_dir.vcf.gz");
        let dir_tbi_dst = dir.join("tbi_is_dir.vcf.gz.tbi");
        std::fs::write(&dir_tbi_vcf, b"KEEP_VCF").unwrap();
        std::fs::create_dir_all(&dir_tbi_dst).unwrap();
        let err4 = publish_vcf_pair(
            &dir_stage_vcf,
            &dir_tbi_vcf,
            Some((&dir_stage_tbi, &dir_tbi_dst)),
        )
        .expect_err("directory TBI destination must be rejected");
        assert_eq!(err4.kind(), io::ErrorKind::IsADirectory);
        assert_eq!(std::fs::read(&dir_tbi_vcf).unwrap(), b"KEEP_VCF");

        // Case 5: non-directory TBI rename failure (missing parent dir on out_tbi) exercises rollback path.
        let rb_vcf = dir.join("rollback.vcf.gz");
        let rb_tbi = dir.join("missing_parent").join("rollback.vcf.gz.tbi");
        let rb_stage_vcf = dir.join("rollback.vcf.gz.tmp");
        let rb_stage_tbi = dir.join("rollback.vcf.gz.tbi.tmp");
        std::fs::write(&rb_vcf, b"PRIOR_VCF").unwrap();
        std::fs::write(&rb_stage_vcf, b"NEW_VCF").unwrap();
        std::fs::write(&rb_stage_tbi, b"NEW_TBI").unwrap();
        let err5 = publish_vcf_pair(&rb_stage_vcf, &rb_vcf, Some((&rb_stage_tbi, &rb_tbi)));
        assert!(err5.is_err());
        assert_eq!(std::fs::read(&rb_vcf).unwrap(), b"PRIOR_VCF");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn multiallelic_fusion_matches_upstream_min_and_product() {
        let mk = |a1: usize, a2: i32, p: [f64; 3]| Example {
            site_idx: 0,
            a1,
            a2,
            is_snp_only: true,
            p,
            resolved_sm: false,
        };
        // 2-alt site: alt0 (0), alt1 (1), pair (0, 1)
        let e0 = mk(0, -1, [0.10, 0.70, 0.20]);
        let e1 = mk(1, -1, [0.05, 0.80, 0.15]);
        let e01 = mk(0, 1, [0.02, 0.08, 0.90]);
        let surv = [&e0, &e1, &e01];
        let kept = [0usize, 1];

        // Min mode (upstream `postprocess_variants.py` `convert_call_variants_outputs_to_probs_dict`):
        // (0,0): min(0.10, 0.05, 0.02) = 0.02
        // (0,1): min(0.70, 0.08)       = 0.08
        // (1,1): min(0.20, 0.90)       = 0.20
        // (0,2): min(0.80, 0.08)       = 0.08
        // (1,2): min(0.90)             = 0.90
        // (2,2): min(0.15, 0.90)       = 0.15
        let (gts_min, probs_min) = fuse_multiallelic_probs(&surv, &kept, MultiallelicMode::Min);
        assert_eq!(gts_min, vec![(0, 0), (0, 1), (1, 1), (0, 2), (1, 2), (2, 2)]);
        let raw_min = [0.02, 0.08, 0.20, 0.08, 0.90, 0.15];
        let sum_min: f64 = raw_min.iter().sum();
        for (got, exp) in probs_min.iter().zip(raw_min.iter().map(|x| x / sum_min)) {
            assert!((got - exp).abs() < 1e-12, "got {got}, expected {exp}");
        }

        // Product mode:
        // (0,0): 0.10 * 0.05 * 0.02
        // (0,1): 0.70 * 0.05 * 0.08
        // (1,1): 0.20 * 0.05 * 0.90
        // (0,2): 0.10 * 0.80 * 0.08
        // (1,2): 0.70 * 0.80 * 0.90
        // (2,2): 0.10 * 0.15 * 0.90
        let (gts_prod, probs_prod) =
            fuse_multiallelic_probs(&surv, &kept, MultiallelicMode::Product);
        assert_eq!(gts_prod, gts_min);
        let raw_prod = [
            0.10 * 0.05 * 0.02,
            0.70 * 0.05 * 0.08,
            0.20 * 0.05 * 0.90,
            0.10 * 0.80 * 0.08,
            0.70 * 0.80 * 0.90,
            0.10 * 0.15 * 0.90,
        ];
        let sum_prod: f64 = raw_prod.iter().sum();
        for (got, exp) in probs_prod.iter().zip(raw_prod.iter().map(|x| x / sum_prod)) {
            assert!((got - exp).abs() < 1e-12, "got {got}, expected {exp}");
        }

        // All-zero fallback normalizes uniformly in both modes
        let z0 = mk(0, -1, [0.0, 0.0, 0.0]);
        let z1 = mk(1, -1, [0.0, 0.0, 0.0]);
        let z01 = mk(0, 1, [0.0, 0.0, 0.0]);
        for mode in [MultiallelicMode::Product, MultiallelicMode::Min] {
            let (_, p) = fuse_multiallelic_probs(&[&z0, &z1, &z01], &kept, mode);
            for &x in &p {
                assert!((x - 1.0 / 6.0).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn publish_staged_files_rolls_back_all_four_dual_outputs_on_final_failure() {
        let dir = std::env::temp_dir().join(format!(
            "bmb_dv_dual_publish_rb_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let vcf = dir.join("s.vcf.gz");
        let vcf_tbi = dir.join("s.vcf.gz.tbi");
        let gvcf = dir.join("s.g.vcf.gz");
        let gvcf_tbi = dir.join("s.g.vcf.gz.tbi");
        std::fs::write(&vcf, b"OLD_VCF").unwrap();
        std::fs::write(&vcf_tbi, b"OLD_VCF_TBI").unwrap();
        std::fs::write(&gvcf, b"OLD_GVCF").unwrap();
        // Make final gVCF TBI destination a directory (pre-check rejects) and also test
        // missing final staged file so the first 3 renames succeed and then roll back!
        let s_vcf = dir.join("stage.vcf.gz");
        let s_vcf_tbi = dir.join("stage.vcf.gz.tbi");
        let s_gvcf = dir.join("stage.g.vcf.gz");
        let s_gvcf_tbi = dir.join("stage.g.vcf.gz.tbi");
        std::fs::write(&s_vcf, b"NEW_VCF").unwrap();
        std::fs::write(&s_vcf_tbi, b"NEW_VCF_TBI").unwrap();
        std::fs::write(&s_gvcf, b"NEW_GVCF").unwrap();
        // Intentionally do NOT create s_gvcf_tbi so the 4th rename fails AFTER the first 3 succeed!
        std::fs::write(&gvcf_tbi, b"OLD_GVCF_TBI").unwrap();

        let err = publish_staged_files(&[
            (&s_vcf, &vcf),
            (&s_vcf_tbi, &vcf_tbi),
            (&s_gvcf, &gvcf),
            (&s_gvcf_tbi, &gvcf_tbi),
        ])
        .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::NotFound);
        // Every single prior output MUST be restored cleanly — zero mixed generations!
        assert_eq!(std::fs::read(&vcf).unwrap(), b"OLD_VCF");
        assert_eq!(std::fs::read(&vcf_tbi).unwrap(), b"OLD_VCF_TBI");
        assert_eq!(std::fs::read(&gvcf).unwrap(), b"OLD_GVCF");
        assert_eq!(std::fs::read(&gvcf_tbi).unwrap(), b"OLD_GVCF_TBI");

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn post_pruning_target_recheck_drops_off_target_simplified_snp() {
        // Multiallelic candidate at pos=99 (1 bp before target [100, 200)) initially has
        // REF="ACG" ([99, 102)) due to a deletion allele overlapping target [100, 200).
        // After pruning the deletion, only a SNP REF="A", ALT="T" survives, which
        // simplifies to REF="A" (len 1 -> [99, 100)) completely outside [100, 200).
        let targets = [(100u32, 200u32)];
        let mut ref_s = b"ACG".to_vec();
        let mut alts = vec![b"TCG".to_vec()];
        assert!(simplified_span_overlaps_targets(99, ref_s.len(), Some(&targets)));
        simplify_alleles(&mut ref_s, &mut alts);
        assert_eq!(ref_s, b"A");
        assert_eq!(alts, vec![b"T".to_vec()]);
        assert!(!simplified_span_overlaps_targets(99, ref_s.len(), Some(&targets)));
    }

    #[test]
    fn write_pl_supports_maximum_eight_alt_cardinality() {
        for k in 1..=8usize {
            let n_gt = (k + 1) * (k + 2) / 2;
            let mut gprobs = vec![0.01f64; n_gt];
            gprobs[0] = 0.90;
            let mut out = String::new();
            write_pl(&mut out, &gprobs);
            assert_eq!(out.split(',').count(), n_gt, "k={k} must emit {n_gt} PL values");
        }
    }
}
