//! GPU bindings for DeepVariant native germline mode (`bmb run --caller deepvariant`):
//! - Split two-stage minimizer aligner (`shim/dv_minalign.cu` on CUDA,
//!   `shim/metal/dv_minalign.metal` on Metal)
//! - DeepVariant 1.10.0 Small Model MLP + Inception-v3 (`shim/dv_infer.cu`
//!   FP8-E4M3 CUDA Graph on Blackwell, `shim/metal/dv_metal.mm` FP16 MPSGraph on
//!   Apple Silicon)
//!
//! All large aligner buffers and the minimizer index live in 2 MiB-aligned THP
//! [`bmb_mem::HostBuf`]s read in place by the GPU (registered once via
//! [`GpuHostBuf`]). Fixed-size DeepVariant inference weights and graph buffers
//! stay strictly under ADR-0001's 512 MiB per-engine budget. Without
//! `--features cuda` or `--features metal`, entry points return
//! [`GpuError::Unavailable`] so the workspace builds and tests cleanly on
//! CPU-only hosts.

use std::marker::PhantomData;
use std::path::Path;

use bmb_mem::HostBuf;

use crate::{GpuError, GpuHostBuf};

pub const DV_TOPK: usize = 16;
pub const DV_IMG_H: usize = 100;
pub const DV_IMG_W: usize = 221;
pub const DV_IMG_C: usize = 7;
pub const DV_IMG_BYTES: usize = DV_IMG_H * DV_IMG_W * DV_IMG_C;
pub const DV_SM_FEATS: usize = 70;
pub const DV_MIN_READ_LEN: u32 = 21;
pub const DV_MAX_READ_LEN: u32 = 160;
pub const DV_MAX_CLASSES: usize = 16;

/// Model tensor geometry for [`DvEngine::load_with_spec`].
///
/// Set `sm_in_feats = 0` (alongside `sm_hidden1 = 0`, `sm_hidden2 = 0`, and
/// `sm_weights = None`) for models without a Small Model MLP.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DvModelSpec {
    pub img_h: usize,
    pub img_w: usize,
    pub img_c: usize,
    pub n_classes: usize,
    pub sm_in_feats: usize,
    pub sm_hidden1: usize,
    pub sm_hidden2: usize,
}

impl DvModelSpec {
    /// Official DeepVariant 1.10.0 WGS pileup and Small Model geometry (`100x221x7`, 3 classes, `70->750->750->3`).
    pub const fn wgs_v110() -> Self {
        Self {
            img_h: DV_IMG_H,
            img_w: DV_IMG_W,
            img_c: DV_IMG_C,
            n_classes: 3,
            sm_in_feats: DV_SM_FEATS,
            sm_hidden1: 750,
            sm_hidden2: 750,
        }
    }

    pub const fn img_bytes(&self) -> usize {
        self.img_h * self.img_w * self.img_c
    }

    pub const fn has_small_model(&self) -> bool {
        self.sm_in_feats > 0
    }

    pub fn validate(&self, has_sm_path: bool) -> Result<(), GpuError> {
        if !(16..=1024).contains(&self.img_h)
            || !(16..=1024).contains(&self.img_w)
            || !(1..=64).contains(&self.img_c)
            || !(2..=DV_MAX_CLASSES).contains(&self.n_classes)
        {
            return Err(GpuError::InvalidInput("dv model image or class dimensions out of range"));
        }
        if self.sm_in_feats == 0 {
            if has_sm_path || self.sm_hidden1 != 0 || self.sm_hidden2 != 0 {
                return Err(GpuError::InvalidInput(
                    "dv model with sm_in_feats=0 must omit small model weights and hidden widths",
                ));
            }
        } else if !has_sm_path
            || !(1..=4096).contains(&self.sm_in_feats)
            || !(1..=4096).contains(&self.sm_hidden1)
            || !(1..=4096).contains(&self.sm_hidden2)
        {
            return Err(GpuError::InvalidInput("dv small model dimensions or path invalid"));
        }
        Ok(())
    }
}

/// Returns `true` when this binary was compiled with the native CUDA or Metal DeepVariant backend.
pub const fn dv_is_available() -> bool {
    cfg!(any(
        all(feature = "cuda", not(feature = "hip")),
        feature = "metal"
    ))
}

/// Compile-time human-readable label for the built DeepVariant inference backend.
/// Prefer [`DvEngine::backend_label`] for runtime precision-accurate labels (`FP8-E4M3` vs `FP16`).
pub const fn dv_backend_label() -> &'static str {
    if cfg!(all(feature = "cuda", not(feature = "hip"))) {
        "CUDA Graph (FP8/FP16)"
    } else if cfg!(feature = "metal") {
        "FP16 Metal MPSGraph"
    } else {
        "unavailable"
    }
}

/// Open-addressed minimizer hash table slot (`bmb_dv_slot`, 16 bytes).
#[repr(C)]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct DvSlot {
    pub key_occ: u64,
    pub val: u64,
}

/// Seeded candidate locus (`bmb_dv_locus`, 16 bytes).
#[repr(C)]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct DvLocus {
    pub tid: u32,
    pub pos: i32,
    pub score: u16,
    pub strand: u16,
    pub pad: u32,
}

/// Paired-end alignment output from GPU (`bmb_dv_pair_out`, 32 bytes).
#[repr(C)]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct DvPairOut {
    pub tid1: u32,
    pub tid2: u32,
    pub pos1: i32,
    pub pos2: i32,
    pub sc1: i16,
    pub sc2: i16,
    pub tlen: i32,
    pub mq1: u8,
    pub mq2: u8,
    pub strand1: u8,
    pub strand2: u8,
    pub ungapped1: u8,
    pub ungapped2: u8,
    pub proper: u8,
    pub pad: u8,
}

const _: () = {
    assert!(std::mem::size_of::<DvSlot>() == 16);
    assert!(std::mem::size_of::<DvLocus>() == 16);
    assert!(std::mem::size_of::<DvPairOut>() == 32);
};

/// Validated borrowed view of a minimizer index in huge-page host memory.
///
/// Constructed exclusively via [`DvIndexView::new`], which validates every
/// contig span, hash-table posting span, and decoded `(tid, rpos)` pair so the
/// CUDA kernels cannot dereference out-of-bounds host memory through safe Rust.
#[derive(Clone, Copy)]
#[cfg_attr(
    not(any(all(feature = "cuda", not(feature = "hip")), feature = "metal")),
    allow(dead_code)
)]
pub struct DvIndexView<'a> {
    ref_flat: &'a [u8],
    contig_offs: &'a [u64],
    contig_lens: &'a [u32],
    ht2: &'a [DvSlot],
    ht2_mask: u64,
    postings2: &'a [u64],
    max_occ2: u32,
    ht: &'a [DvSlot],
    postings: &'a [u64],
    ht_bits: u32,
    max_occ: u32,
    read_len: u32,
}

impl<'a> DvIndexView<'a> {
    /// Validate all structural and element-level bounds of an index view.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        ref_flat: &'a [u8],
        contig_offs: &'a [u64],
        contig_lens: &'a [u32],
        ht: &'a [DvSlot],
        postings: &'a [u64],
        ht_bits: u32,
        max_occ: u32,
        read_len: u32,
    ) -> Result<Self, GpuError> {
        if !(1..=30).contains(&ht_bits) || ht.len() != (1usize << ht_bits) {
            return Err(GpuError::InvalidInput("dv index ht_bits/len mismatch"));
        }
        if !(DV_MIN_READ_LEN..=DV_MAX_READ_LEN).contains(&read_len) {
            return Err(GpuError::InvalidInput("dv index read_len out of range"));
        }
        let n_contigs = contig_lens.len();
        if n_contigs == 0 || contig_offs.len() != n_contigs || n_contigs > (1usize << 31) {
            return Err(GpuError::InvalidInput("dv index contig table invalid"));
        }
        let ref_len = ref_flat.len();
        for (&off, &len) in contig_offs.iter().zip(contig_lens.iter()) {
            let off_u = usize::try_from(off)
                .map_err(|_| GpuError::InvalidInput("dv contig offset overflow"))?;
            let end = off_u
                .checked_add(len as usize)
                .ok_or(GpuError::InvalidInput("dv contig span overflow"))?;
            if end > ref_len {
                return Err(GpuError::InvalidInput("dv contig span exceeds ref_flat"));
            }
        }
        validate_slots(ht, postings, max_occ, contig_lens)?;
        Ok(Self {
            ht2: &[],
            postings2: &[],
            ht2_mask: 0,
            max_occ2: 0,
            ref_flat,
            contig_offs,
            contig_lens,
            ht,
            postings,
            ht_bits,
            max_occ,
            read_len,
        })
    }

    /// Attach the validated long-seed table. A Tier-1-only view skips this stage.
    pub fn with_repeat_table(
        mut self,
        ht: &'a [DvSlot],
        postings: &'a [u64],
        bits: u32,
        max_occ: u32,
    ) -> Result<Self, GpuError> {
        if !(1..=28).contains(&bits) || ht.len() != 1usize << bits {
            return Err(GpuError::InvalidInput("dv index ht2_bits/len mismatch"));
        }
        validate_slots(ht, postings, max_occ, self.contig_lens)?;
        self.ht2 = ht;
        self.postings2 = postings;
        self.ht2_mask = ht.len() as u64 - 1;
        self.max_occ2 = max_occ;
        Ok(self)
    }
}

fn validate_slots(
    ht: &[DvSlot],
    postings: &[u64],
    max_occ: u32,
    contig_lens: &[u32],
) -> Result<(), GpuError> {
    let n_contigs = contig_lens.len();
    let post_len = postings.len() as u64;
    for &slot in ht {
        if (slot.key_occ >> 22) == 0 {
            continue;
        }
        let occ = (slot.key_occ & 0x3F_FFFF) as u32;
        if occ == 0 {
            return Err(GpuError::InvalidInput("dv ht slot has zero occ"));
        } else if occ == 1 {
            let tid = (slot.val >> 33) as usize;
            let rpos = ((slot.val >> 1) & 0xFFFF_FFFF) as u32;
            if tid >= n_contigs || rpos >= contig_lens[tid] {
                return Err(GpuError::InvalidInput("dv unique slot hit out of bounds"));
            }
        } else if occ <= max_occ {
            let end = slot
                .val
                .checked_add(u64::from(occ))
                .ok_or(GpuError::InvalidInput("dv posting span overflow"))?;
            if end > post_len {
                return Err(GpuError::InvalidInput("dv posting span out of bounds"));
            }
        }
    }
    for &hit in postings {
        let tid = (hit >> 33) as usize;
        let rpos = ((hit >> 1) & 0xFFFF_FFFF) as u32;
        if tid >= n_contigs || rpos >= contig_lens[tid] {
            return Err(GpuError::InvalidInput("dv posting hit out of bounds"));
        }
    }
    Ok(())
}

/// Frozen fragment-size limits and BWA integer score penalties (last bin saturates).
pub struct DvInsertModel {
    pub low: i32,
    pub high: i32,
    pub penalties: [i16; 4096],
}

impl Default for DvInsertModel {
    fn default() -> Self {
        Self {
            low: 0,
            high: 1500,
            penalties: [0; 4096],
        }
    }
}

/// Reusable THP HostBuf scratch for one GPU minimizer-alignment chunk.
#[cfg_attr(
    not(any(all(feature = "cuda", not(feature = "hip")), feature = "metal")),
    allow(dead_code)
)]
pub struct DvAlignScratch {
    top1: GpuHostBuf,
    top2: GpuHostBuf,
    rep1: GpuHostBuf,
    rep2: GpuHostBuf,
    mocc1: GpuHostBuf,
    mocc2: GpuHostBuf,
    insert_pen: GpuHostBuf,
    insert_bounds: (i32, i32),
    slow_idx: GpuHostBuf,
    slow_cnt: GpuHostBuf,
    k51_idx: GpuHostBuf,
    k51_cnt: GpuHostBuf,
    rescue_scores: GpuHostBuf,
    cap_pairs: usize,
}

impl DvAlignScratch {
    pub fn new(cap_pairs: usize) -> Result<Self, GpuError> {
        if cap_pairs == 0 || u32::try_from(cap_pairs).is_err() {
            return Err(GpuError::InvalidInput("dv scratch cap_pairs out of range"));
        }
        let top_bytes = cap_pairs
            .checked_mul(DV_TOPK)
            .and_then(|n| n.checked_mul(std::mem::size_of::<DvLocus>()))
            .ok_or(GpuError::InvalidInput("dv scratch top size overflow"))?;
        let score_bytes = cap_pairs
            .checked_mul(2 * DV_TOPK * size_of::<u16>())
            .ok_or(GpuError::InvalidInput("dv scratch score size overflow"))?;
        let slow_bytes = cap_pairs
            .checked_mul(std::mem::size_of::<u32>())
            .ok_or(GpuError::InvalidInput("dv scratch slow_idx size overflow"))?;
        let mk = |bytes: usize, label: &str| -> Result<GpuHostBuf, GpuError> {
            let mut b = HostBuf::new(bytes).map_err(|e| GpuError::HostMemory(e.to_string()))?;
            b.touch_huge(label);
            let _ = b.lock();
            Ok(GpuHostBuf::register(b))
        };
        Ok(Self {
            top1: mk(top_bytes, "dv-top1")?,
            top2: mk(top_bytes, "dv-top2")?,
            rep1: mk(cap_pairs, "dv-rep1")?,
            rep2: mk(cap_pairs, "dv-rep2")?,
            mocc1: mk(cap_pairs, "dv-mocc1")?,
            mocc2: mk(cap_pairs, "dv-mocc2")?,
            insert_pen: mk(4096 * size_of::<i16>(), "dv-insert-pen")?,
            insert_bounds: (0, 1500),
            slow_idx: mk(slow_bytes, "dv-slow-idx")?,
            slow_cnt: mk(64, "dv-slow-cnt")?,
            k51_idx: mk(slow_bytes, "dv-k51-idx")?,
            k51_cnt: mk(64, "dv-k51-cnt")?,
            rescue_scores: mk(score_bytes, "dv-rescue-scores")?,
            cap_pairs,
        })
    }

    pub fn capacity(&self) -> usize {
        self.cap_pairs
    }
}

/// Typed THP HostBuf holding `n` [`DvSlot`] hash-table entries (16 B each).
pub struct DvSlotBuf {
    buf: GpuHostBuf,
    len: usize,
}

impl DvSlotBuf {
    pub fn new(len: usize) -> Result<Self, GpuError> {
        let bytes = len
            .checked_mul(std::mem::size_of::<DvSlot>())
            .filter(|&b| b <= isize::MAX as usize)
            .ok_or(GpuError::InvalidInput("dv slot buffer size overflow"))?;
        let buf = HostBuf::new(bytes).map_err(|e| GpuError::HostMemory(e.to_string()))?;
        Ok(Self {
            buf: GpuHostBuf::register(buf),
            len,
        })
    }

    pub fn as_bytes(&self) -> &[u8] {
        self.buf.as_slice()
    }

    pub fn as_bytes_mut(&mut self) -> &mut [u8] {
        self.buf.as_mut_slice()
    }

    pub fn as_slice(&self) -> &[DvSlot] {
        // SAFETY: HostBuf is 2 MiB aligned and DvSlot is 16-byte POD (all zeroes valid).
        unsafe { std::slice::from_raw_parts(self.buf.as_ptr().cast(), self.len) }
    }

    pub fn as_mut_slice(&mut self) -> &mut [DvSlot] {
        // SAFETY: same layout as as_slice with exclusive ownership.
        unsafe { std::slice::from_raw_parts_mut(self.buf.as_mut_ptr().cast(), self.len) }
    }

    pub fn collapse_huge(&self) {
        let _ = self.buf.collapse_huge();
    }

    pub fn lock(&self) -> std::io::Result<()> {
        self.buf.lock()
    }
}

/// Typed THP HostBuf holding `n` [`DvPairOut`] records (32 B each).
pub struct DvPairOutBuf {
    buf: GpuHostBuf,
    len: usize,
}

impl DvPairOutBuf {
    pub fn new(len: usize) -> Result<Self, GpuError> {
        let bytes = len
            .checked_mul(std::mem::size_of::<DvPairOut>())
            .filter(|&b| b <= isize::MAX as usize)
            .ok_or(GpuError::InvalidInput("dv pair-out buffer size overflow"))?;
        let mut buf = HostBuf::new(bytes).map_err(|e| GpuError::HostMemory(e.to_string()))?;
        buf.touch_huge("dv-pair-out");
        let _ = buf.lock();
        Ok(Self {
            buf: GpuHostBuf::register(buf),
            len,
        })
    }

    pub fn lock(&self) -> std::io::Result<()> {
        self.buf.lock()
    }

    pub fn as_slice(&self) -> &[DvPairOut] {
        // SAFETY: HostBuf is 2 MiB aligned and DvPairOut is plain POD (all zeroes valid).
        unsafe { std::slice::from_raw_parts(self.buf.as_ptr().cast(), self.len) }
    }

    pub fn as_mut_slice(&mut self) -> &mut [DvPairOut] {
        // SAFETY: same layout as as_slice with exclusive ownership.
        unsafe { std::slice::from_raw_parts_mut(self.buf.as_mut_ptr().cast(), self.len) }
    }
}

/// Owning Pass-1 GPU minimizer alignment session bound to a borrowed [`DvIndexView`].
///
/// On unified-memory GPUs (DGX Spark GB10, Apple Silicon Metal), the session
/// holds zero-copy pointers to `idx` with no VRAM copy. On discrete PCIe CUDA
/// GPUs (`pageable_memory_access == false`), the session uploads `idx` into
/// VRAM once in [`DvAlignSession::new`], reuses bounded per-chunk VRAM scratch
/// across [`DvAlignSession::align_batch`] calls, and frees all VRAM
/// deterministically on [`Drop`]. Borrowing `&'a DvIndexView<'a>` statically
/// prevents dropping or mutating the index while the session is alive.
pub struct DvAlignSession<'a> {
    #[cfg(all(feature = "cuda", not(feature = "hip")))]
    raw: *mut std::ffi::c_void,
    #[cfg(feature = "metal")]
    idx: &'a DvIndexView<'a>,
    #[cfg_attr(
        not(any(all(feature = "cuda", not(feature = "hip")), feature = "metal")),
        allow(dead_code)
    )]
    cap_pairs: usize,
    #[cfg(all(feature = "cuda", not(feature = "hip")))]
    read_len: u32,
    _marker: PhantomData<&'a DvIndexView<'a>>,
}

impl<'a> DvAlignSession<'a> {
    pub fn new(idx: &'a DvIndexView<'a>, cap_pairs: usize) -> Result<Self, GpuError> {
        if cap_pairs == 0 || u32::try_from(cap_pairs).is_err() {
            return Err(GpuError::InvalidInput("dv session cap_pairs out of range"));
        }
        #[cfg(all(feature = "cuda", not(feature = "hip")))]
        {
            ffi::align_session_create(idx, cap_pairs)
        }
        #[cfg(feature = "metal")]
        {
            Ok(Self {
                idx,
                cap_pairs,
                _marker: PhantomData,
            })
        }
        #[cfg(not(any(all(feature = "cuda", not(feature = "hip")), feature = "metal")))]
        {
            let _ = idx;
            Err(GpuError::Unavailable)
        }
    }

    pub fn align_batch(
        &mut self,
        r1_2b: &[u8],
        r2_2b: &[u8],
        n_pairs: usize,
        scratch: &mut DvAlignScratch,
        out: &mut [DvPairOut],
    ) -> Result<f32, GpuError> {
        if n_pairs > self.cap_pairs {
            return Err(GpuError::InvalidInput(
                "dv session n_pairs exceeds session capacity",
            ));
        }
        #[cfg(all(feature = "cuda", not(feature = "hip")))]
        {
            ffi::align_session_batch(self, r1_2b, r2_2b, n_pairs, scratch, out, true)
        }
        #[cfg(feature = "metal")]
        {
            ffi::minalign_batch(self.idx, r1_2b, r2_2b, n_pairs, scratch, out, true)
        }
        #[cfg(not(any(all(feature = "cuda", not(feature = "hip")), feature = "metal")))]
        {
            let _ = (r1_2b, r2_2b, n_pairs, scratch, out);
            Err(GpuError::Unavailable)
        }
    }

    /// Seed and pair a bootstrap batch, fit the insert-size model, then replay pairing
    /// on the same seeded candidates without re-seeding or re-uploading the index.
    pub fn align_bootstrap(
        &mut self,
        r1_2b: &[u8],
        r2_2b: &[u8],
        n_pairs: usize,
        scratch: &mut DvAlignScratch,
        out: &mut [DvPairOut],
        learn: impl FnOnce(&[DvPairOut]) -> DvInsertModel,
    ) -> Result<f32, GpuError> {
        if n_pairs > self.cap_pairs {
            return Err(GpuError::InvalidInput(
                "dv session n_pairs exceeds session capacity",
            ));
        }
        #[cfg(any(all(feature = "cuda", not(feature = "hip")), feature = "metal"))]
        {
            scratch.insert_bounds = (0, 1500);
            scratch.insert_pen.as_mut_slice().fill(0);
            #[cfg(all(feature = "cuda", not(feature = "hip")))]
            let first =
                ffi::align_session_batch(self, r1_2b, r2_2b, n_pairs, scratch, out, true)?;
            #[cfg(feature = "metal")]
            let first =
                ffi::minalign_batch(self.idx, r1_2b, r2_2b, n_pairs, scratch, out, true)?;
            let model = learn(&out[..n_pairs]);
            if model.low < 0 || model.high < model.low {
                return Err(GpuError::InvalidInput("invalid insert-size bounds"));
            }
            scratch.insert_bounds = (model.low, model.high);
            for (bin, penalty) in scratch
                .insert_pen
                .as_mut_slice()
                .as_chunks_mut::<2>()
                .0
                .iter_mut()
                .zip(model.penalties)
            {
                *bin = penalty.to_ne_bytes();
            }
            #[cfg(all(feature = "cuda", not(feature = "hip")))]
            let second =
                ffi::align_session_batch(self, r1_2b, r2_2b, n_pairs, scratch, out, false)?;
            #[cfg(feature = "metal")]
            let second =
                ffi::minalign_batch(self.idx, r1_2b, r2_2b, n_pairs, scratch, out, false)?;
            Ok(first + second)
        }
        #[cfg(not(any(all(feature = "cuda", not(feature = "hip")), feature = "metal")))]
        {
            let _ = (r1_2b, r2_2b, n_pairs, scratch, out, learn);
            Err(GpuError::Unavailable)
        }
    }
}

#[cfg(all(feature = "cuda", not(feature = "hip")))]
impl Drop for DvAlignSession<'_> {
    fn drop(&mut self) {
        if !self.raw.is_null() {
            unsafe { ffi::bmb_dv_align_session_destroy(self.raw) };
            self.raw = std::ptr::null_mut();
        }
    }
}

/// Run one standalone split two-stage minimizer alignment batch on GPU.
/// Prefer [`DvAlignSession`] when running multiple batches against the same index.
/// Returns GPU elapsed milliseconds.
pub fn minalign_batch(
    idx: &DvIndexView<'_>,
    r1_2b: &[u8],
    r2_2b: &[u8],
    n_pairs: usize,
    scratch: &mut DvAlignScratch,
    out: &mut [DvPairOut],
) -> Result<f32, GpuError> {
    #[cfg(all(feature = "cuda", not(feature = "hip")))]
    {
        if n_pairs == 0 {
            return Ok(0.0);
        }
        let mut session = DvAlignSession::new(idx, scratch.capacity())?;
        session.align_batch(r1_2b, r2_2b, n_pairs, scratch, out)
    }
    #[cfg(feature = "metal")]
    {
        ffi::minalign_batch(idx, r1_2b, r2_2b, n_pairs, scratch, out, true)
    }
    #[cfg(not(any(all(feature = "cuda", not(feature = "hip")), feature = "metal")))]
    {
        let _ = (idx, r1_2b, r2_2b, n_pairs, scratch, out);
        Err(GpuError::Unavailable)
    }
}

/// Seed and pair a bootstrap batch, fit the model, then score the same seeds again.
/// Subsequent calls to `minalign_batch` reuse the model in this scratch allocation.
pub fn minalign_bootstrap(
    idx: &DvIndexView<'_>,
    r1_2b: &[u8],
    r2_2b: &[u8],
    n_pairs: usize,
    scratch: &mut DvAlignScratch,
    out: &mut [DvPairOut],
    learn: impl FnOnce(&[DvPairOut]) -> DvInsertModel,
) -> Result<f32, GpuError> {
    #[cfg(any(all(feature = "cuda", not(feature = "hip")), feature = "metal"))]
    {
        let mut session = DvAlignSession::new(idx, scratch.capacity())?;
        session.align_bootstrap(r1_2b, r2_2b, n_pairs, scratch, out, learn)
    }
    #[cfg(not(any(all(feature = "cuda", not(feature = "hip")), feature = "metal")))]
    {
        let _ = (idx, r1_2b, r2_2b, n_pairs, scratch, out, learn);
        Err(GpuError::Unavailable)
    }
}

/// DeepVariant / DeepSomatic GPU inference engine (optional Small Model MLP + Inception-v3 on CUDA or Metal).
pub struct DvEngine {
    #[cfg(any(all(feature = "cuda", not(feature = "hip")), feature = "metal"))]
    raw: *mut std::ffi::c_void,
    batch_size: usize,
    is_fp8: bool,
    spec: DvModelSpec,
}

// SAFETY: DvEngine owns its GPU queue/stream and buffers exclusively; callers serialize access via &mut self.
unsafe impl Send for DvEngine {}

impl DvEngine {
    pub fn load(
        sm_weights: &Path,
        inc_weights: &Path,
        schedule: &Path,
        batch_size: usize,
    ) -> Result<Self, GpuError> {
        Self::load_with_spec(
            Some(sm_weights),
            inc_weights,
            schedule,
            DvModelSpec::wgs_v110(),
            batch_size,
        )
    }

    /// Load a DeepVariant-family engine with explicit tensor geometry from `spec`.
    /// Pass `sm_weights = None` (with `spec.sm_in_feats == 0`) when the model has no Small Model.
    pub fn load_with_spec(
        sm_weights: Option<&Path>,
        inc_weights: &Path,
        schedule: &Path,
        spec: DvModelSpec,
        batch_size: usize,
    ) -> Result<Self, GpuError> {
        spec.validate(sm_weights.is_some())?;
        #[cfg(any(all(feature = "cuda", not(feature = "hip")), feature = "metal"))]
        {
            ffi::engine_load_with_spec(sm_weights, inc_weights, schedule, spec, batch_size)
        }
        #[cfg(not(any(all(feature = "cuda", not(feature = "hip")), feature = "metal")))]
        {
            let _ = (sm_weights, inc_weights, schedule, spec, batch_size);
            Err(GpuError::Unavailable)
        }
    }

    pub fn batch_size(&self) -> usize {
        self.batch_size
    }

    pub fn spec(&self) -> DvModelSpec {
        self.spec
    }

    pub fn has_small_model(&self) -> bool {
        self.spec.has_small_model()
    }

    /// Returns `true` when this engine runs FP8-E4M3 Inception-v3 inference.
    pub fn is_fp8(&self) -> bool {
        self.is_fp8
    }

    /// Runtime precision-accurate backend label for logs and VCF `##source=` headers.
    pub fn backend_label(&self) -> &'static str {
        if cfg!(all(feature = "cuda", not(feature = "hip"))) {
            if self.is_fp8 {
                "FP8-E4M3 CUDA Graph"
            } else {
                "FP16 CUDA Graph"
            }
        } else if cfg!(feature = "metal") {
            "FP16 Metal MPSGraph"
        } else {
            "unavailable"
        }
    }

    /// Evaluate Small Model MLP on `n` examples (`feats.len() >= n * spec.sm_in_feats`,
    /// `out_probs.len() >= n * spec.n_classes`).
    pub fn small_model_batch(
        &mut self,
        feats: &[f32],
        n: usize,
        out_probs: &mut [f32],
    ) -> Result<(), GpuError> {
        #[cfg(any(all(feature = "cuda", not(feature = "hip")), feature = "metal"))]
        {
            ffi::small_model_batch(self, feats, n, out_probs)
        }
        #[cfg(not(any(all(feature = "cuda", not(feature = "hip")), feature = "metal")))]
        {
            let _ = (feats, n, out_probs);
            Err(GpuError::Unavailable)
        }
    }

    /// Submit one `batch_size` batch of uint8 pileup tensors (`batch_size * spec.img_bytes()` bytes)
    /// into ping-pong slot `slot` (0 or 1).
    pub fn inception_submit(&mut self, slot: usize, u8_imgs: &[u8]) -> Result<(), GpuError> {
        #[cfg(any(all(feature = "cuda", not(feature = "hip")), feature = "metal"))]
        {
            ffi::inception_submit(self, slot, u8_imgs)
        }
        #[cfg(not(any(all(feature = "cuda", not(feature = "hip")), feature = "metal")))]
        {
            let _ = (slot, u8_imgs);
            Err(GpuError::Unavailable)
        }
    }

    /// Synchronize ping-pong slot `slot` (0 or 1) and copy `batch_size * spec.n_classes` softmax probs into `out_probs`.
    pub fn inception_sync(&mut self, slot: usize, out_probs: &mut [f32]) -> Result<(), GpuError> {
        #[cfg(any(all(feature = "cuda", not(feature = "hip")), feature = "metal"))]
        {
            ffi::inception_sync(self, slot, out_probs)
        }
        #[cfg(not(any(all(feature = "cuda", not(feature = "hip")), feature = "metal")))]
        {
            let _ = (slot, out_probs);
            Err(GpuError::Unavailable)
        }
    }
}

#[cfg(any(all(feature = "cuda", not(feature = "hip")), feature = "metal"))]
impl Drop for DvEngine {
    fn drop(&mut self) {
        if !self.raw.is_null() {
            unsafe { ffi::bmb_dv_engine_destroy(self.raw) };
            self.raw = std::ptr::null_mut();
        }
    }
}

#[cfg(any(all(feature = "cuda", not(feature = "hip")), feature = "metal"))]
mod ffi {
    use std::ffi::{CString, c_char, c_int, c_void};
    #[cfg(all(feature = "cuda", not(feature = "hip")))]
    use std::marker::PhantomData;
    use std::path::Path;

    #[cfg(feature = "metal")]
    use crate::backend::seed_stream;
    use crate::{GpuError, diag_gpu_error};

    #[cfg(all(feature = "cuda", not(feature = "hip")))]
    use super::DvAlignSession;
    use super::{
        DvAlignScratch, DvEngine, DvIndexView, DvLocus, DvModelSpec, DvPairOut, DvSlot,
    };

    #[repr(C)]
    struct RawIndex {
        ref_flat: *const u8,
        contig_offs: *const u64,
        contig_lens: *const u32,
        ht2: *const DvSlot,
        postings2: *const u64,
        postings2_len: usize,
        ht2_mask: u64,
        max_occ2: u32,
        ht: *const DvSlot,
        postings: *const u64,
        ref_len: usize,
        postings_len: usize,
        n_contigs: u32,
        ht_bits: u32,
        max_occ: u32,
        read_len: u32,
    }

    #[repr(C)]
    struct RawScratch {
        top1: *mut DvLocus,
        top2: *mut DvLocus,
        rep1: *mut u8,
        rep2: *mut u8,
        mocc1: *mut u8,
        mocc2: *mut u8,
        slow_idx: *mut u32,
        slow_cnt: *mut u32,
        k51_idx: *mut u32,
        k51_cnt: *mut u32,
        rescue_scores: *mut u16,
        cap_pairs: u32,
    }

    #[repr(C)]
    struct RawModelSpec {
        img_h: i32,
        img_w: i32,
        img_c: i32,
        n_classes: i32,
        sm_in_feats: i32,
        sm_hidden1: i32,
        sm_hidden2: i32,
    }

    unsafe extern "C" {
        #[cfg(feature = "metal")]
        fn bmb_dv_minalign_batch(
            stream: *mut c_void,
            idx: *const RawIndex,
            r1_2b: *const u8,
            r2_2b: *const u8,
            n_pairs: u32,
            scratch: *const RawScratch,
            out: *mut DvPairOut,
            pestat_low: i32,
            pestat_high: i32,
            isz_pen: *const i16,
            seed_reads: c_int,
            out_ms: *mut f32,
        ) -> c_int;

        #[cfg(all(feature = "cuda", not(feature = "hip")))]
        fn bmb_dv_align_session_create_with_mode(
            idx: *const RawIndex,
            cap_pairs: u32,
            mode_override: c_int,
            out: *mut *mut c_void,
        ) -> c_int;

        #[cfg(all(feature = "cuda", not(feature = "hip")))]
        fn bmb_dv_align_session_batch(
            session: *mut c_void,
            r1_2b: *const u8,
            r2_2b: *const u8,
            n_pairs: u32,
            scratch: *const RawScratch,
            out: *mut DvPairOut,
            pestat_low: i32,
            pestat_high: i32,
            isz_pen: *const i16,
            seed_reads: c_int,
            out_ms: *mut f32,
        ) -> c_int;

        #[cfg(all(feature = "cuda", not(feature = "hip")))]
        pub(super) fn bmb_dv_align_session_destroy(session: *mut c_void);

        fn bmb_dv_engine_create_ex(
            sm_weights_path: *const c_char,
            inc_weights_path: *const c_char,
            schedule_path: *const c_char,
            spec: *const RawModelSpec,
            batch_size: c_int,
            out: *mut *mut c_void,
        ) -> c_int;

        pub(super) fn bmb_dv_engine_destroy(engine: *mut c_void);
        fn bmb_dv_engine_batch_size(engine: *mut c_void) -> c_int;
        fn bmb_dv_engine_is_fp8(engine: *mut c_void) -> c_int;

        fn bmb_dv_small_model_batch(
            engine: *mut c_void,
            feats: *const f32,
            n: u32,
            out_probs: *mut f32,
        ) -> c_int;

        fn bmb_dv_inception_submit(
            engine: *mut c_void,
            slot: c_int,
            u8_imgs: *const u8,
        ) -> c_int;

        fn bmb_dv_inception_sync(
            engine: *mut c_void,
            slot: c_int,
            out_probs: *mut f32,
        ) -> c_int;
    }

    #[cfg(all(feature = "cuda", not(feature = "hip")))]
    pub(super) fn align_session_create<'a>(
        idx: &'a DvIndexView<'a>,
        cap_pairs: usize,
    ) -> Result<DvAlignSession<'a>, GpuError> {
        align_session_create_with_mode(idx, cap_pairs, -1)
    }

    #[cfg(all(feature = "cuda", not(feature = "hip")))]
    pub(super) fn align_session_create_with_mode<'a>(
        idx: &'a DvIndexView<'a>,
        cap_pairs: usize,
        mode_override: c_int,
    ) -> Result<DvAlignSession<'a>, GpuError> {
        let cap_u32 = u32::try_from(cap_pairs)
            .map_err(|_| GpuError::InvalidInput("dv session cap_pairs overflow"))?;
        if idx.contig_offs.len() != idx.contig_lens.len()
            || idx.ht.len() != (1usize << idx.ht_bits)
        {
            return Err(GpuError::InvalidInput("dv index slice bounds mismatch"));
        }
        let raw_idx = RawIndex {
            ref_flat: idx.ref_flat.as_ptr(),
            contig_offs: idx.contig_offs.as_ptr(),
            contig_lens: idx.contig_lens.as_ptr(),
            ht2: idx.ht2.as_ptr(),
            postings2: idx.postings2.as_ptr(),
            postings2_len: idx.postings2.len(),
            ht2_mask: idx.ht2_mask,
            max_occ2: idx.max_occ2,
            ht: idx.ht.as_ptr(),
            postings: idx.postings.as_ptr(),
            ref_len: idx.ref_flat.len(),
            postings_len: idx.postings.len(),
            n_contigs: idx.contig_lens.len() as u32,
            ht_bits: idx.ht_bits,
            max_occ: idx.max_occ,
            read_len: idx.read_len,
        };
        let mut raw: *mut c_void = std::ptr::null_mut();
        let rc = unsafe {
            bmb_dv_align_session_create_with_mode(&raw_idx, cap_u32, mode_override, &mut raw)
        };
        if rc != 0 {
            let err = GpuError::Cuda(rc);
            diag_gpu_error("dv align session create", &err);
            return Err(err);
        }
        Ok(DvAlignSession {
            raw,
            cap_pairs,
            read_len: idx.read_len,
            _marker: PhantomData,
        })
    }

    #[cfg(all(feature = "cuda", not(feature = "hip")))]
    pub(super) fn align_session_batch(
        sess: &mut DvAlignSession<'_>,
        r1_2b: &[u8],
        r2_2b: &[u8],
        n_pairs: usize,
        scratch: &mut DvAlignScratch,
        out: &mut [DvPairOut],
        seed_reads: bool,
    ) -> Result<f32, GpuError> {
        if n_pairs == 0 {
            return Ok(0.0);
        }
        let rlen = sess.read_len as usize;
        let need_bases = n_pairs
            .checked_mul(rlen)
            .ok_or(GpuError::InvalidInput("dv minalign base count overflow"))?;
        let n_pairs_u32 =
            u32::try_from(n_pairs).map_err(|_| GpuError::InvalidInput("dv n_pairs overflow"))?;
        if n_pairs > scratch.cap_pairs
            || out.len() < n_pairs
            || r1_2b.len() < need_bases
            || r2_2b.len() < need_bases
        {
            return Err(GpuError::InvalidInput("dv minalign slice bounds mismatch"));
        }
        let raw_scr = RawScratch {
            top1: scratch.top1.as_mut_ptr().cast(),
            top2: scratch.top2.as_mut_ptr().cast(),
            rep1: scratch.rep1.as_mut_ptr(),
            rep2: scratch.rep2.as_mut_ptr(),
            mocc1: scratch.mocc1.as_mut_ptr(),
            mocc2: scratch.mocc2.as_mut_ptr(),
            slow_idx: scratch.slow_idx.as_mut_ptr().cast(),
            slow_cnt: scratch.slow_cnt.as_mut_ptr().cast(),
            k51_idx: scratch.k51_idx.as_mut_ptr().cast(),
            k51_cnt: scratch.k51_cnt.as_mut_ptr().cast(),
            rescue_scores: scratch.rescue_scores.as_mut_ptr().cast(),
            cap_pairs: scratch.cap_pairs as u32,
        };
        let mut ms = 0.0f32;
        let rc = unsafe {
            bmb_dv_align_session_batch(
                sess.raw,
                r1_2b.as_ptr(),
                r2_2b.as_ptr(),
                n_pairs_u32,
                &raw_scr,
                out.as_mut_ptr(),
                scratch.insert_bounds.0,
                scratch.insert_bounds.1,
                scratch.insert_pen.as_ptr().cast(),
                i32::from(seed_reads),
                &mut ms,
            )
        };
        if rc != 0 {
            let err = GpuError::Cuda(rc);
            diag_gpu_error("dv minalign", &err);
            return Err(err);
        }
        Ok(ms)
    }

    #[cfg(feature = "metal")]
    pub(super) fn minalign_batch(
        idx: &DvIndexView<'_>,
        r1_2b: &[u8],
        r2_2b: &[u8],
        n_pairs: usize,
        scratch: &mut DvAlignScratch,
        out: &mut [DvPairOut],
        seed_reads: bool,
    ) -> Result<f32, GpuError> {
        if n_pairs == 0 {
            return Ok(0.0);
        }
        let rlen = idx.read_len as usize;
        let need_bases = n_pairs
            .checked_mul(rlen)
            .ok_or(GpuError::InvalidInput("dv minalign base count overflow"))?;
        let n_pairs_u32 =
            u32::try_from(n_pairs).map_err(|_| GpuError::InvalidInput("dv n_pairs overflow"))?;
        if n_pairs > scratch.cap_pairs
            || out.len() < n_pairs
            || r1_2b.len() < need_bases
            || r2_2b.len() < need_bases
            || idx.contig_offs.len() != idx.contig_lens.len()
            || idx.ht.len() != (1usize << idx.ht_bits)
        {
            return Err(GpuError::InvalidInput("dv minalign slice bounds mismatch"));
        }
        let raw_idx = RawIndex {
            ref_flat: idx.ref_flat.as_ptr(),
            contig_offs: idx.contig_offs.as_ptr(),
            contig_lens: idx.contig_lens.as_ptr(),
            ht2: idx.ht2.as_ptr(),
            postings2: idx.postings2.as_ptr(),
            postings2_len: idx.postings2.len(),
            ht2_mask: idx.ht2_mask,
            max_occ2: idx.max_occ2,
            ht: idx.ht.as_ptr(),
            postings: idx.postings.as_ptr(),
            ref_len: idx.ref_flat.len(),
            postings_len: idx.postings.len(),
            n_contigs: idx.contig_lens.len() as u32,
            ht_bits: idx.ht_bits,
            max_occ: idx.max_occ,
            read_len: idx.read_len,
        };
        let raw_scr = RawScratch {
            top1: scratch.top1.as_mut_ptr().cast(),
            top2: scratch.top2.as_mut_ptr().cast(),
            rep1: scratch.rep1.as_mut_ptr(),
            rep2: scratch.rep2.as_mut_ptr(),
            mocc1: scratch.mocc1.as_mut_ptr(),
            mocc2: scratch.mocc2.as_mut_ptr(),
            slow_idx: scratch.slow_idx.as_mut_ptr().cast(),
            slow_cnt: scratch.slow_cnt.as_mut_ptr().cast(),
            k51_idx: scratch.k51_idx.as_mut_ptr().cast(),
            k51_cnt: scratch.k51_cnt.as_mut_ptr().cast(),
            rescue_scores: scratch.rescue_scores.as_mut_ptr().cast(),
            cap_pairs: scratch.cap_pairs as u32,
        };
        let stream = seed_stream()?;
        let mut ms = 0.0f32;
        let rc = unsafe {
            bmb_dv_minalign_batch(
                stream.as_raw(),
                &raw_idx,
                r1_2b.as_ptr(),
                r2_2b.as_ptr(),
                n_pairs_u32,
                &raw_scr,
                out.as_mut_ptr(),
                scratch.insert_bounds.0,
                scratch.insert_bounds.1,
                scratch.insert_pen.as_ptr().cast(),
                i32::from(seed_reads),
                &mut ms,
            )
        };
        if rc != 0 {
            let err = GpuError::Cuda(rc);
            diag_gpu_error("dv minalign", &err);
            return Err(err);
        }
        Ok(ms)
    }

    fn path_cstr(p: &Path) -> Result<CString, GpuError> {
        let s = p
            .to_str()
            .ok_or(GpuError::InvalidInput("non-UTF8 model path"))?;
        CString::new(s).map_err(|_| GpuError::InvalidInput("NUL byte in model path"))
    }

    pub(super) fn engine_load_with_spec(
        sm_weights: Option<&Path>,
        inc_weights: &Path,
        schedule: &Path,
        spec: DvModelSpec,
        batch_size: usize,
    ) -> Result<DvEngine, GpuError> {
        let batch_c =
            c_int::try_from(batch_size).map_err(|_| GpuError::InvalidInput("dv batch_size overflow"))?;
        if batch_c <= 0 || batch_c > 256 || batch_c % 8 != 0 {
            return Err(GpuError::InvalidInput(
                "dv batch_size must be a positive multiple of 8 in 8..=256",
            ));
        }
        let sm = match sm_weights {
            Some(p) => Some(path_cstr(p)?),
            None => None,
        };
        let inc = path_cstr(inc_weights)?;
        let sch = path_cstr(schedule)?;
        let raw_spec = RawModelSpec {
            img_h: spec.img_h as i32,
            img_w: spec.img_w as i32,
            img_c: spec.img_c as i32,
            n_classes: spec.n_classes as i32,
            sm_in_feats: spec.sm_in_feats as i32,
            sm_hidden1: spec.sm_hidden1 as i32,
            sm_hidden2: spec.sm_hidden2 as i32,
        };
        let mut raw: *mut c_void = std::ptr::null_mut();
        let rc = unsafe {
            bmb_dv_engine_create_ex(
                sm.as_ref().map_or(std::ptr::null(), |s| s.as_ptr()),
                inc.as_ptr(),
                sch.as_ptr(),
                &raw_spec,
                batch_c,
                &mut raw,
            )
        };
        if rc != 0 {
            let err = GpuError::Cuda(rc);
            diag_gpu_error("dv engine create", &err);
            return Err(err);
        }
        let actual_batch = unsafe { bmb_dv_engine_batch_size(raw) };
        let is_fp8 = unsafe { bmb_dv_engine_is_fp8(raw) != 0 };
        Ok(DvEngine {
            raw,
            batch_size: usize::try_from(actual_batch).unwrap_or(batch_size),
            is_fp8,
            spec,
        })
    }

    pub(super) fn small_model_batch(
        eng: &mut DvEngine,
        feats: &[f32],
        n: usize,
        out_probs: &mut [f32],
    ) -> Result<(), GpuError> {
        if !eng.spec.has_small_model() {
            return Err(GpuError::InvalidInput("dv engine was loaded without a small model"));
        }
        let n_u32 =
            u32::try_from(n).map_err(|_| GpuError::InvalidInput("dv small model n overflow"))?;
        let need_f = n
            .checked_mul(eng.spec.sm_in_feats)
            .ok_or(GpuError::InvalidInput("dv small model feats overflow"))?;
        let need_p = n
            .checked_mul(eng.spec.n_classes)
            .ok_or(GpuError::InvalidInput("dv small model probs overflow"))?;
        if feats.len() < need_f || out_probs.len() < need_p {
            return Err(GpuError::InvalidInput("dv small model slice too short"));
        }
        let rc = unsafe {
            bmb_dv_small_model_batch(eng.raw, feats.as_ptr(), n_u32, out_probs.as_mut_ptr())
        };
        if rc != 0 {
            let err = GpuError::Cuda(rc);
            diag_gpu_error("dv small model", &err);
            return Err(err);
        }
        Ok(())
    }

    pub(super) fn inception_submit(
        eng: &mut DvEngine,
        slot: usize,
        u8_imgs: &[u8],
    ) -> Result<(), GpuError> {
        let need = eng
            .batch_size
            .checked_mul(eng.spec.img_bytes())
            .ok_or(GpuError::InvalidInput("dv inception image size overflow"))?;
        if slot > 1 || u8_imgs.len() < need {
            return Err(GpuError::InvalidInput("dv inception submit invalid slot or buffer"));
        }
        let rc = unsafe { bmb_dv_inception_submit(eng.raw, slot as c_int, u8_imgs.as_ptr()) };
        if rc != 0 {
            let err = GpuError::Cuda(rc);
            diag_gpu_error("dv inception submit", &err);
            return Err(err);
        }
        Ok(())
    }

    pub(super) fn inception_sync(
        eng: &mut DvEngine,
        slot: usize,
        out_probs: &mut [f32],
    ) -> Result<(), GpuError> {
        let need = eng
            .batch_size
            .checked_mul(eng.spec.n_classes)
            .ok_or(GpuError::InvalidInput("dv inception probs size overflow"))?;
        if slot > 1 || out_probs.len() < need {
            return Err(GpuError::InvalidInput("dv inception sync invalid slot or buffer"));
        }
        let rc = unsafe { bmb_dv_inception_sync(eng.raw, slot as c_int, out_probs.as_mut_ptr()) };
        if rc != 0 {
            let err = GpuError::Cuda(rc);
            diag_gpu_error("dv inception sync", &err);
            return Err(err);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn align_session_rejects_zero_capacity() {
        let ref_flat = vec![0u8; 64];
        let offs = [0u64];
        let lens = [64u32];
        let ht = vec![DvSlot::default(); 4];
        let view = DvIndexView::new(&ref_flat, &offs, &lens, &ht, &[], 2, 10, 32).unwrap();
        let err = match DvAlignSession::new(&view, 0) {
            Ok(_) => panic!("expected zero cap_pairs to fail"),
            Err(e) => e,
        };
        assert!(matches!(err, GpuError::InvalidInput(_)));
    }

    #[test]
    fn model_spec_validation_checks_bounds_and_small_model_consistency() {
        let wgs = DvModelSpec::wgs_v110();
        assert_eq!(wgs.img_bytes(), DV_IMG_BYTES);
        assert!(wgs.has_small_model());
        assert!(wgs.validate(true).is_ok());
        assert!(wgs.validate(false).is_err());

        let deepsomatic = DvModelSpec {
            img_h: 150,
            img_w: 221,
            img_c: 10,
            n_classes: 3,
            sm_in_feats: 0,
            sm_hidden1: 0,
            sm_hidden2: 0,
        };
        assert!(!deepsomatic.has_small_model());
        assert!(deepsomatic.validate(false).is_ok());
        assert!(deepsomatic.validate(true).is_err());

        let bad_hidden = DvModelSpec {
            sm_hidden1: 64,
            ..deepsomatic
        };
        assert!(bad_hidden.validate(false).is_err());

        let bad_classes = DvModelSpec {
            n_classes: 1,
            ..deepsomatic
        };
        assert!(bad_classes.validate(false).is_err());

        let bad_c = DvModelSpec {
            img_c: 0,
            ..deepsomatic
        };
        assert!(bad_c.validate(false).is_err());
    }

    #[cfg(any(all(feature = "cuda", not(feature = "hip")), feature = "metal"))]
    #[test]
    fn dv_engine_generalized_geometry_and_optional_small_model() {
        use std::io::Write;

        if crate::device_info(0).is_err() {
            return;
        }

        // Tiny deterministic PRNG for synthetic weights & inputs.
        fn lcg(state: &mut u64) -> f32 {
            *state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let bits = ((*state >> 40) & 0xFFFF) as f32 / 65536.0;
            (bits - 0.5) * 0.4
        }

        fn softmax(logits: &[f32]) -> Vec<f32> {
            let m = logits.iter().copied().fold(f32::NEG_INFINITY, f32::max);
            let ex: Vec<f32> = logits.iter().map(|&v| (v - m).exp()).collect();
            let sum: f32 = ex.iter().sum();
            ex.into_iter().map(|v| v / sum).collect()
        }

        #[allow(clippy::too_many_arguments)]
        fn cpu_conv2d_relu(
            x: &[f32],
            hi: usize,
            wi: usize,
            ci: usize,
            w: &[f32], // OHWI [co, kh, kw, ci]
            b: &[f32],
            co: usize,
            kh: usize,
            kw: usize,
            sh: usize,
            sw: usize,
            same: bool,
        ) -> (Vec<f32>, usize, usize) {
            let (ho, wo, pad_t, pad_l) = if same {
                let ho = hi.div_ceil(sh);
                let wo = wi.div_ceil(sw);
                let pt = ((ho - 1) * sh + kh).saturating_sub(hi) / 2;
                let pl = ((wo - 1) * sw + kw).saturating_sub(wi) / 2;
                (ho, wo, pt as isize, pl as isize)
            } else {
                ((hi - kh) / sh + 1, (wi - kw) / sw + 1, 0isize, 0isize)
            };
            let mut y = vec![0.0f32; ho * wo * co];
            for oy in 0..ho {
                for ox in 0..wo {
                    for oc in 0..co {
                        let mut acc = b[oc];
                        for ky in 0..kh {
                            let iy = (oy * sh + ky) as isize - pad_t;
                            if iy < 0 || iy >= hi as isize {
                                continue;
                            }
                            for kx in 0..kw {
                                let ix = (ox * sw + kx) as isize - pad_l;
                                if ix < 0 || ix >= wi as isize {
                                    continue;
                                }
                                let x_off = ((iy as usize) * wi + (ix as usize)) * ci;
                                let w_off = ((oc * kh + ky) * kw + kx) * ci;
                                for ic in 0..ci {
                                    acc += x[x_off + ic] * w[w_off + ic];
                                }
                            }
                        }
                        y[(oy * wo + ox) * co + oc] = acc.max(0.0);
                    }
                }
            }
            (y, ho, wo)
        }

        #[allow(clippy::too_many_arguments)]
        fn cpu_maxpool(
            x: &[f32],
            hi: usize,
            wi: usize,
            c: usize,
            kh: usize,
            kw: usize,
            sh: usize,
            sw: usize,
        ) -> (Vec<f32>, usize, usize) {
            let ho = (hi - kh) / sh + 1;
            let wo = (wi - kw) / sw + 1;
            let mut y = vec![0.0f32; ho * wo * c];
            for oy in 0..ho {
                for ox in 0..wo {
                    for ch in 0..c {
                        let mut best = f32::NEG_INFINITY;
                        for ky in 0..kh {
                            for kx in 0..kw {
                                let v = x[((oy * sh + ky) * wi + (ox * sw + kx)) * c + ch];
                                if v > best {
                                    best = v;
                                }
                            }
                        }
                        y[(oy * wo + ox) * c + ch] = best;
                    }
                }
            }
            (y, ho, wo)
        }

        fn write_f32s(f: &mut std::fs::File, vals: &[f32]) {
            for &v in vals {
                f.write_all(&v.to_le_bytes()).unwrap();
            }
        }

        struct SynthCase {
            tag: &'static str,
            spec: DvModelSpec,
            seed: u64,
        }

        let cases = [
            // DeepSomatic-like geometry with custom Small Model dimensions.
            SynthCase {
                tag: "somatic_150x221x10_sm",
                spec: DvModelSpec {
                    img_h: 150,
                    img_w: 221,
                    img_c: 10,
                    n_classes: 3,
                    sm_in_feats: 48,
                    sm_hidden1: 64,
                    sm_hidden2: 64,
                },
                seed: 0x1111_2222_3333_4444,
            },
            // Long-read rows geometry (300x221x8), 4 output classes, no Small Model.
            SynthCase {
                tag: "longread_300x221x8_nosm",
                spec: DvModelSpec {
                    img_h: 300,
                    img_w: 221,
                    img_c: 8,
                    n_classes: 4,
                    sm_in_feats: 0,
                    sm_hidden1: 0,
                    sm_hidden2: 0,
                },
                seed: 0x5555_6666_7777_8888,
            },
        ];

        let dir = std::env::temp_dir().join(format!(
            "bmb_dv_generalize_test_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        for case in &cases {
            let mut st = case.seed;
            let spec = case.spec;
            let c_mid = 16usize;

            // 4-conv + maxpool + GAP + FC schedule matching stem + body invariants.
            let sched_path = dir.join(format!("{}_sched.txt", case.tag));
            std::fs::write(
                &sched_path,
                "CONV 1 0 0 2 2 0\n\
                 CONV 2 1 1 1 1 0\n\
                 CONV 3 2 2 1 1 1\n\
                 MAXPOOL 4 3 3 3 2 2 0\n\
                 CONV 5 4 3 1 1 1\n\
                 GAP 6 5\n\
                 FC 7 6\n",
            )
            .unwrap();

            let conv_specs = [
                (c_mid, 3usize, 3usize, spec.img_c),
                (c_mid, 3, 3, c_mid),
                (c_mid, 3, 3, c_mid),
                (c_mid, 1, 1, c_mid),
            ];
            let mut conv_ws = Vec::new();
            let mut conv_bs = Vec::new();
            for &(co, kh, kw, ci) in &conv_specs {
                let scale = 1.0 / ((kh * kw * ci) as f32).sqrt();
                let w: Vec<f32> = (0..co * kh * kw * ci).map(|_| lcg(&mut st) * scale).collect();
                let b: Vec<f32> = (0..co).map(|_| lcg(&mut st) * 0.1).collect();
                conv_ws.push(w);
                conv_bs.push(b);
            }
            let fc_w: Vec<f32> = (0..spec.n_classes * c_mid).map(|_| lcg(&mut st)).collect();
            let fc_b: Vec<f32> = (0..spec.n_classes).map(|_| lcg(&mut st) * 0.1).collect();

            let inc_path = dir.join(format!("{}_inc.bin", case.tag));
            {
                let mut f = std::fs::File::create(&inc_path).unwrap();
                f.write_all(b"DV11").unwrap();
                f.write_all(&(conv_specs.len() as u32).to_le_bytes()).unwrap();
                for (i, &(co, kh, kw, ci)) in conv_specs.iter().enumerate() {
                    for d in [co as u32, kh as u32, kw as u32, ci as u32] {
                        f.write_all(&d.to_le_bytes()).unwrap();
                    }
                    write_f32s(&mut f, &conv_ws[i]);
                    write_f32s(&mut f, &conv_bs[i]);
                }
                write_f32s(&mut f, &fc_w);
                write_f32s(&mut f, &fc_b);
            }

            let mut sm_weights_opt = None;
            let mut sm_ref = None;
            if spec.has_small_model() {
                let sm_path = dir.join(format!("{}_sm.bin", case.tag));
                let w0: Vec<f32> = (0..spec.sm_in_feats * spec.sm_hidden1)
                    .map(|_| lcg(&mut st) * 0.2)
                    .collect();
                let b0: Vec<f32> = (0..spec.sm_hidden1).map(|_| lcg(&mut st) * 0.05).collect();
                let w1: Vec<f32> = (0..spec.sm_hidden1 * spec.sm_hidden2)
                    .map(|_| lcg(&mut st) * 0.2)
                    .collect();
                let b1: Vec<f32> = (0..spec.sm_hidden2).map(|_| lcg(&mut st) * 0.05).collect();
                let w2: Vec<f32> = (0..spec.sm_hidden2 * spec.n_classes)
                    .map(|_| lcg(&mut st) * 0.2)
                    .collect();
                let b2: Vec<f32> = (0..spec.n_classes).map(|_| lcg(&mut st) * 0.05).collect();
                {
                    let mut f = std::fs::File::create(&sm_path).unwrap();
                    for arr in [&w0, &b0, &w1, &b1, &w2, &b2] {
                        write_f32s(&mut f, arr);
                    }
                }
                sm_weights_opt = Some(sm_path);
                sm_ref = Some((w0, b0, w1, b1, w2, b2));
            }

            let mut eng = DvEngine::load_with_spec(
                sm_weights_opt.as_deref(),
                &inc_path,
                &sched_path,
                spec,
                8,
            )
            .unwrap_or_else(|e| panic!("failed to load generalized engine {}: {e}", case.tag));
            assert_eq!(eng.batch_size(), 8);
            assert_eq!(eng.spec(), spec);
            assert_eq!(eng.has_small_model(), spec.has_small_model());

            if let Some((w0, b0, w1, b1, w2, b2)) = sm_ref {
                let n = 5usize;
                let feats: Vec<f32> = (0..n * spec.sm_in_feats).map(|_| lcg(&mut st)).collect();
                let mut got = vec![0.0f32; n * spec.n_classes];
                eng.small_model_batch(&feats, n, &mut got).unwrap();
                for row in 0..n {
                    let x = &feats[row * spec.sm_in_feats..(row + 1) * spec.sm_in_feats];
                    let mut h0 = vec![0.0f32; spec.sm_hidden1];
                    for j in 0..spec.sm_hidden1 {
                        let mut s = b0[j];
                        for i in 0..spec.sm_in_feats {
                            s += x[i] * w0[i * spec.sm_hidden1 + j];
                        }
                        h0[j] = s.max(0.0);
                    }
                    let mut h1 = vec![0.0f32; spec.sm_hidden2];
                    for j in 0..spec.sm_hidden2 {
                        let mut s = b1[j];
                        for i in 0..spec.sm_hidden1 {
                            s += h0[i] * w1[i * spec.sm_hidden2 + j];
                        }
                        h1[j] = s.max(0.0);
                    }
                    let mut lg = vec![0.0f32; spec.n_classes];
                    for j in 0..spec.n_classes {
                        let mut s = b2[j];
                        for i in 0..spec.sm_hidden2 {
                            s += h1[i] * w2[i * spec.n_classes + j];
                        }
                        lg[j] = s;
                    }
                    let exp = softmax(&lg);
                    for j in 0..spec.n_classes {
                        let diff = (got[row * spec.n_classes + j] - exp[j]).abs();
                        assert!(
                            diff < 1e-4,
                            "{} sm mismatch at ({row},{j}): got={} exp={} diff={diff}",
                            case.tag,
                            got[row * spec.n_classes + j],
                            exp[j]
                        );
                    }
                }
            } else {
                let mut dummy = vec![0.0f32; spec.n_classes];
                assert!(matches!(
                    eng.small_model_batch(&[], 1, &mut dummy),
                    Err(GpuError::InvalidInput(_))
                ));
            }

            // Build 8 synthetic uint8 pileups and verify both ping-pong slots (0 and 1)
            // against exact CPU FP32 reference.
            let img_bytes = spec.img_bytes();
            let mut imgs = vec![0u8; 8 * img_bytes];
            for (idx, px) in imgs.iter_mut().enumerate() {
                *px = ((idx.wrapping_mul(37).wrapping_add(case.seed as usize)) & 0xFF) as u8;
            }
            eng.inception_submit(0, &imgs).unwrap();
            eng.inception_submit(1, &imgs).unwrap();
            let mut probs = vec![0.0f32; 8 * spec.n_classes];
            let mut probs_slot1 = vec![0.0f32; 8 * spec.n_classes];
            eng.inception_sync(0, &mut probs).unwrap();
            eng.inception_sync(1, &mut probs_slot1).unwrap();
            assert_eq!(
                probs, probs_slot1,
                "{} slot 0 and slot 1 outputs differed",
                case.tag
            );

            // Check batch item 0 and batch item 7 against exact CPU reference.
            for b in [0usize, 7usize] {
                let x0: Vec<f32> = imgs[b * img_bytes..(b + 1) * img_bytes]
                    .iter()
                    .map(|&u| (u as f32 - 128.0) / 128.0)
                    .collect();
                let (x1, h1, w1) = cpu_conv2d_relu(
                    &x0, spec.img_h, spec.img_w, spec.img_c,
                    &conv_ws[0], &conv_bs[0], c_mid, 3, 3, 2, 2, false,
                );
                let (x2, h2, w2) = cpu_conv2d_relu(
                    &x1, h1, w1, c_mid, &conv_ws[1], &conv_bs[1], c_mid, 3, 3, 1, 1, false,
                );
                let (x3, h3, w3) = cpu_conv2d_relu(
                    &x2, h2, w2, c_mid, &conv_ws[2], &conv_bs[2], c_mid, 3, 3, 1, 1, true,
                );
                let (x4, h4, w4) = cpu_maxpool(&x3, h3, w3, c_mid, 3, 3, 2, 2);
                let (x5, h5, w5) = cpu_conv2d_relu(
                    &x4, h4, w4, c_mid, &conv_ws[3], &conv_bs[3], c_mid, 1, 1, 1, 1, true,
                );
                let hw = (h5 * w5) as f32;
                let mut gap = vec![0.0f32; c_mid];
                for p in 0..(h5 * w5) {
                    for ch in 0..c_mid {
                        gap[ch] += x5[p * c_mid + ch];
                    }
                }
                for v in &mut gap {
                    *v /= hw;
                }
                let mut lg = vec![0.0f32; spec.n_classes];
                for cls in 0..spec.n_classes {
                    let mut s = fc_b[cls];
                    for ch in 0..c_mid {
                        s += gap[ch] * fc_w[cls * c_mid + ch];
                    }
                    lg[cls] = s;
                }
                let exp = softmax(&lg);
                let got_row = &probs[b * spec.n_classes..(b + 1) * spec.n_classes];
                let row_sum: f32 = got_row.iter().sum();
                assert!((row_sum - 1.0).abs() < 1e-3, "{} probs sum={row_sum}", case.tag);
                let tol = if eng.is_fp8() { 2e-2 } else { 5e-3 };
                for cls in 0..spec.n_classes {
                    let diff = (got_row[cls] - exp[cls]).abs();
                    assert!(
                        diff < tol,
                        "{} inc mismatch at (b={b}, cls={cls}): got={} exp={} diff={diff}",
                        case.tag, got_row[cls], exp[cls]
                    );
                }
            }
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[cfg(any(all(feature = "cuda", not(feature = "hip")), feature = "metal"))]
    #[test]
    fn dv_engine_batch_reduction_from_24_and_sm_hidden_budget() {
        use std::io::Write;
        if crate::device_info(0).is_err() {
            return;
        }
        let dir = std::env::temp_dir().join(format!(
            "bmb_dv_budget_test_{}_{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&dir).unwrap();

        let write_zero_f32s = |f: &mut std::fs::File, n: usize| {
            let chunk = vec![0u8; 64 * 1024];
            let mut rem = n * 4;
            while rem > 0 {
                let k = rem.min(chunk.len());
                f.write_all(&chunk[..k]).unwrap();
                rem -= k;
            }
        };

        // 1. Force batch reduction from requested batch=24 on a 512x512x40 model (conv0 1x1
        //    stride-2, co=16; conv1..3 1x1 stride-1, co=16): exceeds 512 MiB at B=24 and fits
        //    at B=8 on EVERY backend (Metal: 1008 -> 336 MiB; CUDA FP8 zero-copy: 604 -> 276 MiB;
        //    CUDA FP8 discrete: 844 -> 356 MiB; CUDA FP16 discrete: 864 -> 368 MiB).
        //    Reduced batch MUST stay a multiple of 8 (>= 8), never 12 or 6.
        {
            let spec = DvModelSpec {
                img_h: 512,
                img_w: 512,
                img_c: 40,
                n_classes: 3,
                sm_in_feats: 0,
                sm_hidden1: 0,
                sm_hidden2: 0,
            };
            let sched_path = dir.join("big_sched.txt");
            std::fs::write(
                &sched_path,
                "CONV 1 0 0 2 2 0\nCONV 2 1 1 1 1 1\nCONV 3 2 2 1 1 1\nMAXPOOL 4 3 2 2 2 2 0\nCONV 5 4 3 1 1 1\nGAP 6 5\nFC 7 6\n",
            )
            .unwrap();
            let inc_path = dir.join("big_inc.bin");
            {
                let mut f = std::fs::File::create(&inc_path).unwrap();
                f.write_all(b"DV11").unwrap();
                f.write_all(&4u32.to_le_bytes()).unwrap();
                for (co, kh, kw, ci) in [
                    (16u32, 1u32, 1u32, 40u32),
                    (16, 1, 1, 16),
                    (16, 1, 1, 16),
                    (16, 1, 1, 16),
                ] {
                    for d in [co, kh, kw, ci] {
                        f.write_all(&d.to_le_bytes()).unwrap();
                    }
                    write_zero_f32s(&mut f, (co * kh * kw * ci) as usize);
                    write_zero_f32s(&mut f, co as usize);
                }
                write_zero_f32s(&mut f, 3 * 16);
                write_zero_f32s(&mut f, 3);
            }
            let mut eng = DvEngine::load_with_spec(None, &inc_path, &sched_path, spec, 24)
                .expect("load_with_spec(batch=24) should reduce to multiple of 8");
            let b = eng.batch_size();
            assert!(
                (8..24).contains(&b) && b.is_multiple_of(8),
                "expected reduced batch < 24 and multiple of 8, got {b}"
            );
            let imgs = vec![128u8; b * spec.img_bytes()];
            let mut probs = vec![0.0f32; b * spec.n_classes];
            eng.inception_submit(0, &imgs).unwrap();
            eng.inception_sync(0, &mut probs).unwrap();
            eng.inception_submit(1, &imgs).unwrap();
            eng.inception_sync(1, &mut probs).unwrap();
            for row in probs.chunks_exact(spec.n_classes) {
                let s: f32 = row.iter().sum();
                assert!((s - 1.0).abs() < 1e-3, "bad reduced-batch softmax sum={s}");
            }
        }

        // 2. Oversized Small Model (4096 -> 4096 -> 4096 -> 16) exceeds 512 MiB ONLY when
        //    hidden activations (`SM_CAP * (h1 + h2 + cls) * 4`) are properly counted (~513 MiB
        //    vs ~257 MiB without hidden activations). Uses an exact-length sparse weight file
        //    so rejection proves budget accounting rather than short-file EOF.
        {
            let spec = DvModelSpec {
                img_h: 32,
                img_w: 32,
                img_c: 4,
                n_classes: 16,
                sm_in_feats: 4096,
                sm_hidden1: 4096,
                sm_hidden2: 4096,
            };
            let sched_path = dir.join("sm_sched.txt");
            std::fs::write(
                &sched_path,
                "CONV 1 0 0 2 2 0\nCONV 2 1 1 1 1 0\nCONV 3 2 2 1 1 1\nMAXPOOL 4 3 2 2 2 2 0\nCONV 5 4 3 1 1 1\nGAP 6 5\nFC 7 6\n",
            )
            .unwrap();
            let inc_path = dir.join("sm_inc.bin");
            {
                let mut f = std::fs::File::create(&inc_path).unwrap();
                f.write_all(b"DV11").unwrap();
                f.write_all(&4u32.to_le_bytes()).unwrap();
                for (co, kh, kw, ci) in [
                    (16u32, 3u32, 3u32, 4u32),
                    (16, 3, 3, 16),
                    (16, 3, 3, 16),
                    (16, 1, 1, 16),
                ] {
                    for d in [co, kh, kw, ci] {
                        f.write_all(&d.to_le_bytes()).unwrap();
                    }
                    write_zero_f32s(&mut f, (co * kh * kw * ci) as usize);
                    write_zero_f32s(&mut f, co as usize);
                }
                write_zero_f32s(&mut f, 16 * 16);
                write_zero_f32s(&mut f, 16);
            }
            let sm_elems = (spec.sm_in_feats * spec.sm_hidden1
                + spec.sm_hidden1
                + spec.sm_hidden1 * spec.sm_hidden2
                + spec.sm_hidden2
                + spec.sm_hidden2 * spec.n_classes
                + spec.n_classes) as u64;
            let sm_path = dir.join("sm_huge.bin");
            let sm_f = std::fs::File::create(&sm_path).unwrap();
            sm_f.set_len(sm_elems * 4).unwrap();
            drop(sm_f);
            let res = DvEngine::load_with_spec(Some(&sm_path), &inc_path, &sched_path, spec, 8);
            assert!(
                res.is_err(),
                "expected 4096x4096 Small Model hidden budget to exceed 512 MiB and fail"
            );
        }

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[cfg(all(feature = "cuda", not(feature = "hip")))]
    #[test]
    fn align_session_discrete_vram_matches_zero_copy() {
        let info = match crate::device_info(0) {
            Ok(i) => i,
            Err(_) => return,
        };
        // Build a deterministic 256 bp contig and index every non-palindromic 21-mer.
        const K: usize = 21;
        const KMASK: u64 = (1u64 << (2 * K)) - 1;
        const HT_BITS: u32 = 10;
        const HT_MASK: usize = (1usize << HT_BITS) - 1;
        let mix64 = |mut x: u64| -> u64 {
            x ^= x >> 33;
            x = x.wrapping_mul(0xff51afd7ed558ccd);
            x ^= x >> 33;
            x = x.wrapping_mul(0xc4ceb9fe1a85ec53);
            x ^= x >> 33;
            x
        };
        let mut seed = 0x1234_5678_9abc_def0u64;
        let ref_flat: Vec<u8> = (0..256)
            .map(|_| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                ((seed >> 62) & 3) as u8
            })
            .collect();
        let offs = [0u64];
        let lens = [ref_flat.len() as u32];
        let mut ht = vec![DvSlot::default(); 1usize << HT_BITS];
        let mut fwd = 0u64;
        let mut rev = 0u64;
        for (i, &b) in ref_flat.iter().enumerate() {
            fwd = ((fwd << 2) | u64::from(b)) & KMASK;
            rev = (rev >> 2) | (u64::from(3 - b) << (2 * (K - 1)));
            if i + 1 < K || fwd == rev {
                continue;
            }
            let st = u64::from(fwd >= rev);
            let can = if st != 0 { rev } else { fwd };
            let rpos = (i + 1 - K) as u64;
            let key_tag = can + 1;
            let mut slot = (mix64(can) as usize) & HT_MASK;
            while (ht[slot].key_occ >> 22) != 0 && (ht[slot].key_occ >> 22) != key_tag {
                slot = (slot + 1) & HT_MASK;
            }
            if (ht[slot].key_occ >> 22) == 0 {
                ht[slot] = DvSlot {
                    key_occ: (key_tag << 22) | 1,
                    val: (rpos << 1) | st,
                };
            }
        }
        let rlen = 64usize;
        let r1: Vec<u8> = ref_flat[20..20 + rlen].to_vec();
        let r2: Vec<u8> = ref_flat[160..160 + rlen]
            .iter()
            .rev()
            .map(|&b| 3 - b)
            .collect();

        let view = DvIndexView::new(&ref_flat, &offs, &lens, &ht, &[], HT_BITS, 64, rlen as u32)
            .expect("valid synthetic index");
        let mut scratch = DvAlignScratch::new(4).expect("scratch");
        // Exercise default auto-detected mode (zero-copy on unified hosts, VRAM staging on discrete).
        let mut out_auto = [DvPairOut::default(); 1];
        {
            let mut sess = DvAlignSession::new(&view, 4).expect("auto session");
            sess.align_batch(&r1, &r2, 1, &mut scratch, &mut out_auto)
                .expect("auto batch");
        }
        assert_eq!(out_auto[0].tid1, 0);
        assert_eq!(out_auto[0].pos1, 20);
        assert_eq!(out_auto[0].tid2, 0);
        assert_eq!(out_auto[0].pos2, 160);
        assert_eq!(out_auto[0].proper, 1);

        // Exercise explicit discrete VRAM mode (including bootstrap replay) without mutating env.
        let mut out_discrete = [DvPairOut::default(); 1];
        let mut out_discrete_boot = [DvPairOut::default(); 1];
        {
            let mut sess = ffi::align_session_create_with_mode(&view, 4, 1)
                .expect("discrete VRAM session");
            sess.align_batch(&r1, &r2, 1, &mut scratch, &mut out_discrete)
                .expect("discrete batch");
            sess.align_bootstrap(&r1, &r2, 1, &mut scratch, &mut out_discrete_boot, |_| {
                DvInsertModel::default()
            })
            .expect("discrete bootstrap");
        }
        assert_eq!(out_discrete[0], out_auto[0]);
        assert_eq!(out_discrete_boot[0], out_auto[0]);

        if info.pageable_memory_access {
            let mut out_zero = [DvPairOut::default(); 1];
            let mut out_zero_boot = [DvPairOut::default(); 1];
            let mut sess = ffi::align_session_create_with_mode(&view, 4, 0)
                .expect("zero-copy session");
            sess.align_batch(&r1, &r2, 1, &mut scratch, &mut out_zero)
                .expect("zero-copy batch");
            sess.align_bootstrap(&r1, &r2, 1, &mut scratch, &mut out_zero_boot, |_| {
                DvInsertModel::default()
            })
            .expect("zero-copy bootstrap");
            assert_eq!(out_zero[0], out_discrete[0]);
            assert_eq!(out_zero_boot[0], out_discrete_boot[0]);
        }
    }

    #[test]
    #[ignore]
    #[cfg(any(all(feature = "cuda", not(feature = "hip")), feature = "metal"))]
    fn dv_engine_external_golden_parity() {
        use std::path::PathBuf;
        use std::time::Instant;

        let dir = PathBuf::from(
            std::env::var("BMB_DV_PARITY_DIR")
                .expect("set BMB_DV_PARITY_DIR to an exported model directory with golden_* files"),
        );
        let spec_txt =
            std::fs::read_to_string(dir.join("model_spec.json")).expect("read model_spec.json");

        let parse_usize = |key: &str| -> usize {
            let needle = format!("\"{key}\":");
            let pos = spec_txt
                .find(&needle)
                .unwrap_or_else(|| panic!("missing {key} in model_spec.json"));
            let rest = spec_txt[pos + needle.len()..].trim_start();
            let end = rest
                .find(|c: char| !c.is_ascii_digit())
                .unwrap_or(rest.len());
            rest[..end]
                .parse::<usize>()
                .unwrap_or_else(|e| panic!("bad int for {key}: {e}"))
        };
        let parse_opt_str = |key: &str| -> Option<String> {
            let needle = format!("\"{key}\":");
            let pos = spec_txt.find(&needle)?;
            let rest = spec_txt[pos + needle.len()..].trim_start();
            let rest = rest.strip_prefix('"')?;
            let end = rest.find('"')?;
            Some(rest[..end].to_string())
        };

        let spec = DvModelSpec {
            img_h: parse_usize("img_h"),
            img_w: parse_usize("img_w"),
            img_c: parse_usize("img_c"),
            n_classes: parse_usize("n_classes"),
            sm_in_feats: parse_usize("sm_in_feats"),
            sm_hidden1: parse_usize("sm_hidden1"),
            sm_hidden2: parse_usize("sm_hidden2"),
        };
        let inc_path = dir.join(parse_opt_str("inc_file").expect("inc_file"));
        let sched_path = dir.join(parse_opt_str("sched_file").expect("sched_file"));
        let sm_path = parse_opt_str("sm_file").map(|f| dir.join(f));

        let imgs_u8 =
            std::fs::read(dir.join("golden_inception_inputs.u8")).expect("read golden inputs");
        let golden_bytes =
            std::fs::read(dir.join("golden_inception_probs.f32")).expect("read golden probs");
        let n_samples = imgs_u8.len() / spec.img_bytes();
        assert_eq!(imgs_u8.len(), n_samples * spec.img_bytes());
        assert_eq!(golden_bytes.len(), n_samples * spec.n_classes * 4);
        let golden_probs: Vec<f32> = golden_bytes
            .as_chunks::<4>()
            .0
            .iter()
            .map(|b| f32::from_le_bytes(*b))
            .collect();

        let req_batch = n_samples.next_multiple_of(8).clamp(8, 64);
        let mut eng = DvEngine::load_with_spec(
            sm_path.as_deref(),
            &inc_path,
            &sched_path,
            spec,
            req_batch,
        )
        .expect("DvEngine::load_with_spec");

        let act_batch = eng.batch_size();
        let img_bytes = spec.img_bytes();
        let mut got_probs = vec![0.0f32; n_samples * spec.n_classes];
        let mut chunk_in = vec![0u8; act_batch * img_bytes];
        let mut chunk_out = vec![0.0f32; act_batch * spec.n_classes];
        let mut offset = 0usize;
        while offset < n_samples {
            let take = (n_samples - offset).min(act_batch);
            chunk_in[..take * img_bytes]
                .copy_from_slice(&imgs_u8[offset * img_bytes..(offset + take) * img_bytes]);
            if take < act_batch {
                chunk_in[take * img_bytes..].fill(0);
            }
            eng.inception_submit(0, &chunk_in).expect("inception_submit");
            eng.inception_sync(0, &mut chunk_out)
                .expect("inception_sync");
            got_probs[offset * spec.n_classes..(offset + take) * spec.n_classes]
                .copy_from_slice(&chunk_out[..take * spec.n_classes]);
            offset += take;
        }

        assert!(
            got_probs.iter().all(|v| v.is_finite()),
            "Inception output contained non-finite probability"
        );
        let mut max_err = 0.0f32;
        let mut sum_err = 0.0f64;
        let mut argmax_ok = 0usize;
        for i in 0..n_samples {
            let g = &golden_probs[i * spec.n_classes..(i + 1) * spec.n_classes];
            let p = &got_probs[i * spec.n_classes..(i + 1) * spec.n_classes];
            for (&a, &b) in g.iter().zip(p.iter()) {
                let d = (a - b).abs();
                max_err = max_err.max(d);
                sum_err += f64::from(d);
            }
            let ga = g
                .iter()
                .enumerate()
                .max_by(|a, b| a.1.total_cmp(b.1))
                .unwrap()
                .0;
            let pa = p
                .iter()
                .enumerate()
                .max_by(|a, b| a.1.total_cmp(b.1))
                .unwrap()
                .0;
            if ga == pa {
                argmax_ok += 1;
            }
        }
        let mean_err = sum_err / (n_samples * spec.n_classes) as f64;

        let mut sm_max_err = None;
        if spec.has_small_model() && dir.join("golden_sm_inputs.f32").exists() {
            let sm_in_bytes = std::fs::read(dir.join("golden_sm_inputs.f32")).expect("sm inputs");
            let sm_pr_bytes = std::fs::read(dir.join("golden_sm_probs.f32")).expect("sm probs");
            assert_eq!(
                sm_in_bytes.len(),
                n_samples * spec.sm_in_feats * 4,
                "golden_sm_inputs.f32 length mismatch"
            );
            assert_eq!(
                sm_pr_bytes.len(),
                n_samples * spec.n_classes * 4,
                "golden_sm_probs.f32 length mismatch"
            );
            let sm_in: Vec<f32> = sm_in_bytes
                .as_chunks::<4>()
                .0
                .iter()
                .map(|b| f32::from_le_bytes(*b))
                .collect();
            let sm_golden: Vec<f32> = sm_pr_bytes
                .as_chunks::<4>()
                .0
                .iter()
                .map(|b| f32::from_le_bytes(*b))
                .collect();
            let mut sm_got = vec![0.0f32; n_samples * spec.n_classes];
            eng.small_model_batch(&sm_in, n_samples, &mut sm_got)
                .expect("small_model_batch");
            assert!(
                sm_got.iter().all(|v| v.is_finite()),
                "SmallModel output contained non-finite probability"
            );
            let err = sm_golden
                .iter()
                .zip(sm_got.iter())
                .map(|(a, b)| (a - b).abs())
                .fold(0.0f32, f32::max);
            sm_max_err = Some(err);
        }

        // Throughput microbenchmark at requested batch=64 (honoring any budget reduction)
        // with double-buffered ping-pong.
        let is_fp8 = eng.is_fp8();
        drop(eng);
        let req_bench_batch = 64usize;
        let mut bench_eng = DvEngine::load_with_spec(
            sm_path.as_deref(),
            &inc_path,
            &sched_path,
            spec,
            req_bench_batch,
        )
        .expect("DvEngine bench load");
        let bench_batch = bench_eng.batch_size();
        let bench_imgs: Vec<u8> = imgs_u8
            .iter()
            .copied()
            .cycle()
            .take(bench_batch * spec.img_bytes())
            .collect();
        let mut bench_out = vec![0.0f32; bench_batch * spec.n_classes];
        // Warmup
        bench_eng.inception_submit(0, &bench_imgs).unwrap();
        bench_eng.inception_sync(0, &mut bench_out).unwrap();
        let iters = 16usize;
        let t0 = Instant::now();
        bench_eng.inception_submit(0, &bench_imgs).unwrap();
        for k in 1..iters {
            bench_eng.inception_submit(k & 1, &bench_imgs).unwrap();
            bench_eng
                .inception_sync((k - 1) & 1, &mut bench_out)
                .unwrap();
        }
        bench_eng
            .inception_sync((iters - 1) & 1, &mut bench_out)
            .unwrap();
        let dt = t0.elapsed().as_secs_f64();
        let img_per_s = (iters * bench_batch) as f64 / dt;

        eprintln!(
            "[dv-parity] {} ({}x{}x{}, {} cls, sm={}x{}x{}) | mode={} | inc max_abs_err={:.3e} mean_abs_err={:.3e} argmax={}/{} | sm_max_err={:?} | bench(B={}): {:.0} img/s ({:.2} s)",
            dir.file_name().unwrap().to_string_lossy(),
            spec.img_h,
            spec.img_w,
            spec.img_c,
            spec.n_classes,
            spec.sm_in_feats,
            spec.sm_hidden1,
            spec.sm_hidden2,
            bench_eng.backend_label(),
            max_err,
            mean_err,
            argmax_ok,
            n_samples,
            sm_max_err,
            bench_batch,
            img_per_s,
            dt,
        );

        let default_gate = if is_fp8 { 2e-2 } else { 5e-3 };
        let max_err_gate: f32 = std::env::var("BMB_DV_PARITY_MAX_ERR")
            .ok()
            .and_then(|s| s.parse().ok())
            .unwrap_or(default_gate);
        assert!(
            max_err < max_err_gate,
            "Inception max_abs_err {max_err:.3e} exceeded {max_err_gate:.1e} gate"
        );
        assert_eq!(argmax_ok, n_samples, "Inception argmax mismatch");
        if let Some(err) = sm_max_err {
            assert!(
                err < 1e-5,
                "SmallModel max_abs_err {err:.3e} exceeded 1e-5 gate"
            );
        }
    }
}
