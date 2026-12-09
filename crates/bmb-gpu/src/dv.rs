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

use std::path::Path;

use bmb_mem::HostBuf;

use crate::{GpuError, GpuHostBuf};

pub const DV_TOPK: usize = 8;
pub const DV_IMG_H: usize = 100;
pub const DV_IMG_W: usize = 221;
pub const DV_IMG_C: usize = 7;
pub const DV_IMG_BYTES: usize = DV_IMG_H * DV_IMG_W * DV_IMG_C;
pub const DV_SM_FEATS: usize = 70;
pub const DV_MIN_READ_LEN: u32 = 21;
pub const DV_MAX_READ_LEN: u32 = 160;

/// Returns `true` when this binary was compiled with the native CUDA or Metal DeepVariant backend.
pub const fn dv_is_available() -> bool {
    cfg!(any(
        all(feature = "cuda", not(feature = "hip")),
        feature = "metal"
    ))
}

/// Human-readable label for the active DeepVariant inference backend.
pub const fn dv_backend_label() -> &'static str {
    if cfg!(all(feature = "cuda", not(feature = "hip"))) {
        "FP8 CUDA Graph"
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
        Ok(Self {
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
    slow_idx: GpuHostBuf,
    slow_cnt: GpuHostBuf,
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
            slow_idx: mk(slow_bytes, "dv-slow-idx")?,
            slow_cnt: mk(64, "dv-slow-cnt")?,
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

/// Run split two-stage minimizer seeding + banded SW scoring + pairing + mate rescue on GPU.
/// Returns GPU elapsed milliseconds.
pub fn minalign_batch(
    idx: &DvIndexView<'_>,
    r1_2b: &[u8],
    r2_2b: &[u8],
    n_pairs: usize,
    scratch: &mut DvAlignScratch,
    out: &mut [DvPairOut],
) -> Result<f32, GpuError> {
    #[cfg(any(all(feature = "cuda", not(feature = "hip")), feature = "metal"))]
    {
        ffi::minalign_batch(idx, r1_2b, r2_2b, n_pairs, scratch, out)
    }
    #[cfg(not(any(all(feature = "cuda", not(feature = "hip")), feature = "metal")))]
    {
        let _ = (idx, r1_2b, r2_2b, n_pairs, scratch, out);
        Err(GpuError::Unavailable)
    }
}

/// DeepVariant 1.10.0 GPU inference engine (Small Model MLP + Inception-v3 on CUDA or Metal).
pub struct DvEngine {
    #[cfg(any(all(feature = "cuda", not(feature = "hip")), feature = "metal"))]
    raw: *mut std::ffi::c_void,
    batch_size: usize,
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
        #[cfg(any(all(feature = "cuda", not(feature = "hip")), feature = "metal"))]
        {
            ffi::engine_load(sm_weights, inc_weights, schedule, batch_size)
        }
        #[cfg(not(any(all(feature = "cuda", not(feature = "hip")), feature = "metal")))]
        {
            let _ = (sm_weights, inc_weights, schedule, batch_size);
            Err(GpuError::Unavailable)
        }
    }

    pub fn batch_size(&self) -> usize {
        self.batch_size
    }

    /// Evaluate Small Model MLP on `n` examples (`feats.len() == n * 70`, `out_probs.len() == n * 3`).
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

    /// Submit one `batch_size` batch of uint8 pileup tensors (`batch_size * 100 * 221 * 7` bytes)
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

    /// Synchronize ping-pong slot `slot` (0 or 1) and copy `batch_size * 3` softmax probs into `out_probs`.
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
    use std::path::Path;

    use crate::backend::seed_stream;
    use crate::{GpuError, diag_gpu_error};

    use super::{
        DV_IMG_BYTES, DV_SM_FEATS, DvAlignScratch, DvEngine, DvIndexView, DvLocus, DvPairOut,
        DvSlot,
    };

    #[repr(C)]
    struct RawIndex {
        ref_flat: *const u8,
        contig_offs: *const u64,
        contig_lens: *const u32,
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
        cap_pairs: u32,
    }

    unsafe extern "C" {
        fn bmb_dv_minalign_batch(
            stream: *mut c_void,
            idx: *const RawIndex,
            r1_2b: *const u8,
            r2_2b: *const u8,
            n_pairs: u32,
            scratch: *const RawScratch,
            out: *mut DvPairOut,
            out_ms: *mut f32,
        ) -> c_int;

        fn bmb_dv_engine_create(
            sm_weights_path: *const c_char,
            inc_weights_path: *const c_char,
            schedule_path: *const c_char,
            batch_size: c_int,
            out: *mut *mut c_void,
        ) -> c_int;

        pub(super) fn bmb_dv_engine_destroy(engine: *mut c_void);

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

    pub(super) fn minalign_batch(
        idx: &DvIndexView<'_>,
        r1_2b: &[u8],
        r2_2b: &[u8],
        n_pairs: usize,
        scratch: &mut DvAlignScratch,
        out: &mut [DvPairOut],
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

    pub(super) fn engine_load(
        sm_weights: &Path,
        inc_weights: &Path,
        schedule: &Path,
        batch_size: usize,
    ) -> Result<DvEngine, GpuError> {
        let batch_c =
            c_int::try_from(batch_size).map_err(|_| GpuError::InvalidInput("dv batch_size overflow"))?;
        if batch_c <= 0 || batch_c % 8 != 0 {
            return Err(GpuError::InvalidInput("dv batch_size must be a positive multiple of 8"));
        }
        let sm = path_cstr(sm_weights)?;
        let inc = path_cstr(inc_weights)?;
        let sch = path_cstr(schedule)?;
        let mut raw: *mut c_void = std::ptr::null_mut();
        let rc = unsafe {
            bmb_dv_engine_create(
                sm.as_ptr(),
                inc.as_ptr(),
                sch.as_ptr(),
                batch_c,
                &mut raw,
            )
        };
        if rc != 0 {
            let err = GpuError::Cuda(rc);
            diag_gpu_error("dv engine create", &err);
            return Err(err);
        }
        Ok(DvEngine { raw, batch_size })
    }

    pub(super) fn small_model_batch(
        eng: &mut DvEngine,
        feats: &[f32],
        n: usize,
        out_probs: &mut [f32],
    ) -> Result<(), GpuError> {
        let n_u32 =
            u32::try_from(n).map_err(|_| GpuError::InvalidInput("dv small model n overflow"))?;
        let need_f = n
            .checked_mul(DV_SM_FEATS)
            .ok_or(GpuError::InvalidInput("dv small model feats overflow"))?;
        let need_p = n
            .checked_mul(3)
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
            .checked_mul(DV_IMG_BYTES)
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
            .checked_mul(3)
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
