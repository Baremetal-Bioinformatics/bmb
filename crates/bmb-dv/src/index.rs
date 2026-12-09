//! GRCh38 non-ALT canonical minimizer index `(k=21, w=11, MAX_OCC=512)` in
//! 2 MiB-aligned THP [`bmb_mem::HostBuf`] memory, read in place by the GPU.
//!
//! Versioned binary cache layout (`BMBDVIX3`, atomic write via temp + rename):
//! - Header (116 bytes):
//!   - `magic: [u8; 8]` = `b"BMBDVIX3"`
//!   - `version: u32` = `3`
//!   - `k: u32`, `w: u32`, `max_occ: u32`, `ht_bits: u32`, `max_probe_len: u32`
//!   - `ref_digest: [u8; 32]` (SHA-256 of the source FASTA)
//!   - `payload_digest: [u8; 32]` (Merkle SHA-256 over contig dictionary + all index arrays)
//!   - `n_contigs: u32`, `total_ref_bp: u64`, `total_postings: u64`
//! - Contig dictionary: for each contig `0..n_contigs`, `[name_len: u32, name_utf8: [u8; name_len]]`
//! - Arrays: `contig_offs: [u64; n_contigs]`, `contig_lens: [u32; n_contigs]`,
//!   `ref_flat: [u8; total_ref_bp]`, `ht: [DvSlot; 1 << ht_bits]`,
//!   `postings: [u64; total_postings]`.

use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use bmb_gate::Sha256;
use bmb_gpu::GpuHostBuf;
use bmb_gpu::dv::{DvIndexView, DvSlot, DvSlotBuf};
use bmb_mem::HostBuf;
use rayon::prelude::*;

pub const K: usize = 21;
pub const W: usize = 11;
pub const KMASK: u64 = (1u64 << (2 * K)) - 1;
pub const MAX_OCC: u32 = 512;
pub const HT_BITS: u32 = 29;
pub const HT_SIZE: usize = 1usize << HT_BITS;
pub const HT_MASK: u64 = (HT_SIZE as u64) - 1;
/// Must stay `<=` the linear-probe cap in `dv_minalign.cu` (`1024`).
pub const MAX_GPU_PROBE_LEN: u32 = 1024;

pub const CACHE_MAGIC: [u8; 8] = *b"BMBDVIX3";
pub const CACHE_VERSION: u32 = 3;
const CACHE_HDR_BYTES: usize = 8 + 6 * 4 + 32 + 32 + 4 + 8 + 8; // 116 bytes

pub const N_PRIMARY_CONTIGS: usize = 25; // chr1..chr22, chrX, chrY, chrM

/// Canonical primary contig slots with `(UCSC name, Ensembl alias)`.
pub const PRIMARY_CONTIG_SPEC: [(&str, &str); N_PRIMARY_CONTIGS] = [
    ("chr1", "1"),
    ("chr2", "2"),
    ("chr3", "3"),
    ("chr4", "4"),
    ("chr5", "5"),
    ("chr6", "6"),
    ("chr7", "7"),
    ("chr8", "8"),
    ("chr9", "9"),
    ("chr10", "10"),
    ("chr11", "11"),
    ("chr12", "12"),
    ("chr13", "13"),
    ("chr14", "14"),
    ("chr15", "15"),
    ("chr16", "16"),
    ("chr17", "17"),
    ("chr18", "18"),
    ("chr19", "19"),
    ("chr20", "20"),
    ("chr21", "21"),
    ("chr22", "22"),
    ("chrX", "X"),
    ("chrY", "Y"),
    ("chrM", "MT"),
];

#[inline]
pub fn hash64(mut key: u64) -> u64 {
    key = (!key).wrapping_add(key << 21) & KMASK;
    key ^= key >> 24;
    key = (key.wrapping_add(key << 3).wrapping_add(key << 8)) & KMASK;
    key ^= key >> 14;
    key = (key.wrapping_add(key << 2).wrapping_add(key << 4)) & KMASK;
    key ^= key >> 28;
    key = key.wrapping_add(key << 31) & KMASK;
    key
}

#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x ^= x >> 33;
    x = x.wrapping_mul(0xff51_afd7_ed55_8ccd);
    x ^= x >> 33;
    x = x.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    x ^= x >> 33;
    x
}

#[inline]
pub fn base_to_2bit(c: u8) -> u8 {
    match c {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

#[inline]
pub fn bit2_to_ascii(b: u8) -> u8 {
    match b {
        0 => b'A',
        1 => b'C',
        2 => b'G',
        3 => b'T',
        _ => b'N',
    }
}

/// Compute the streaming SHA-256 digest of a reference FASTA file.
pub fn compute_fasta_sha256(fasta_path: &Path) -> io::Result<[u8; 32]> {
    let mut f = File::open(fasta_path)?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 4 << 20];
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            break;
        }
        h.update(&buf[..n]);
    }
    Ok(h.finalize())
}

/// Compute SHA-256 of an in-memory byte slice.
pub fn sha256_bytes(data: &[u8]) -> [u8; 32] {
    let mut h = Sha256::new();
    h.update(data);
    h.finalize()
}

/// Format a full 64-hex-character SHA-256 digest.
pub fn digest_hex(digest: &[u8; 32]) -> String {
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut s = String::with_capacity(64);
    for &b in digest {
        s.push(HEX[(b >> 4) as usize] as char);
        s.push(HEX[(b & 0xf) as usize] as char);
    }
    s
}

/// Format the leading 16 hex characters of a SHA-256 digest for cache filenames.
pub fn digest_prefix_hex(digest: &[u8; 32]) -> String {
    digest_hex(digest)[..16].to_string()
}

/// Default per-user cache path keyed by the FASTA SHA-256 prefix so shared
/// read-only reference mounts are never written to and distinct references never collide.
pub fn default_cache_path(ref_digest: &[u8; 32]) -> io::Result<PathBuf> {
    let base = if let Ok(xdg) = std::env::var("XDG_CACHE_HOME")
        && !xdg.is_empty()
    {
        PathBuf::from(xdg)
    } else if let Ok(home) = std::env::var("HOME")
        && !home.is_empty()
    {
        PathBuf::from(home).join(".cache")
    } else {
        return Err(io::Error::new(
            io::ErrorKind::NotFound,
            "cannot determine cache directory (set HOME, XDG_CACHE_HOME, or --dv-index-cache)",
        ));
    };
    Ok(base.join("bmb/index").join(format!(
        "dv_min{K}_{W}_m{MAX_OCC}_{}.bin",
        digest_prefix_hex(ref_digest)
    )))
}

/// Resolve primary contigs by name (never by positional index) in canonical order
/// `chr1..chr22, chrX, chrY, chrM` (or Ensembl `1..22, X, Y, MT`).
pub fn resolve_primary_contigs(
    contig_names: &[String],
) -> io::Result<(Vec<usize>, Vec<Option<usize>>)> {
    let mut primary_tids = Vec::with_capacity(N_PRIMARY_CONTIGS);
    let mut tid_to_primary = vec![None; contig_names.len()];
    for &(ucsc, ensembl) in &PRIMARY_CONTIG_SPEC {
        if let Some(tid) = contig_names
            .iter()
            .position(|nm| nm == ucsc || nm == ensembl)
        {
            let pid = primary_tids.len();
            primary_tids.push(tid);
            tid_to_primary[tid] = Some(pid);
        }
    }
    if primary_tids.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "reference FASTA contains no recognized primary contigs (chr1..chr22, chrX, chrY, chrM or 1..22, X, Y, MT)",
        ));
    }
    Ok((primary_tids, tid_to_primary))
}

/// Compute the exact maximum linear-probe length directly from the loaded hash table.
fn compute_ht_max_probe(ht: &[DvSlot], ht_bits: u32) -> u32 {
    let ht_mask = (1u64 << ht_bits) - 1;
    let ht_mask_usize = ht_mask as usize;
    const CHUNK: usize = 1 << 18;
    ht.par_chunks(CHUNK)
        .enumerate()
        .map(|(ci, chunk)| {
            let base = ci * CHUNK;
            let mut local_max = 0u32;
            for (off, slot) in chunk.iter().enumerate() {
                let sk = slot.key_occ >> 22;
                if sk == 0 {
                    continue;
                }
                let home = (mix64(sk - 1) & ht_mask) as usize;
                let probe_len = (((base + off).wrapping_sub(home)) & ht_mask_usize) + 1;
                if probe_len as u32 > local_max {
                    local_max = probe_len as u32;
                }
            }
            local_max
        })
        .reduce(|| 0u32, u32::max)
}

/// Compute a deterministic parallel Merkle SHA-256 over the full cache payload
/// (contig dictionary, offsets, lengths, reference bases, hash table, postings).
fn compute_payload_digest(
    contig_names: &[String],
    contig_offs_bytes: &[u8],
    contig_lens_bytes: &[u8],
    ref_flat_bytes: &[u8],
    ht_bytes: &[u8],
    postings_bytes: &[u8],
) -> [u8; 32] {
    const N_SHARDS: usize = 16;
    let hash_sharded = |data: &[u8]| -> [[u8; 32]; N_SHARDS] {
        let chunk_sz = data.len().div_ceil(N_SHARDS).max(1);
        let digests: Vec<[u8; 32]> = (0..N_SHARDS)
            .into_par_iter()
            .map(|i| {
                let lo = (i * chunk_sz).min(data.len());
                let hi = ((i + 1) * chunk_sz).min(data.len());
                let mut h = Sha256::new();
                h.update(&data[lo..hi]);
                h.finalize()
            })
            .collect();
        let mut out = [[0u8; 32]; N_SHARDS];
        for (dst, src) in out.iter_mut().zip(digests) {
            *dst = src;
        }
        out
    };
    let d_ref = hash_sharded(ref_flat_bytes);
    let d_ht = hash_sharded(ht_bytes);
    let d_post = hash_sharded(postings_bytes);

    let mut root = Sha256::new();
    root.update(&(contig_names.len() as u64).to_le_bytes());
    for nm in contig_names {
        root.update(&(nm.len() as u32).to_le_bytes());
        root.update(nm.as_bytes());
    }
    root.update(&(contig_offs_bytes.len() as u64).to_le_bytes());
    root.update(contig_offs_bytes);
    root.update(&(contig_lens_bytes.len() as u64).to_le_bytes());
    root.update(contig_lens_bytes);
    root.update(&(ref_flat_bytes.len() as u64).to_le_bytes());
    for d in &d_ref {
        root.update(d);
    }
    root.update(&(ht_bytes.len() as u64).to_le_bytes());
    for d in &d_ht {
        root.update(d);
    }
    root.update(&(postings_bytes.len() as u64).to_le_bytes());
    for d in &d_post {
        root.update(d);
    }
    root.finalize()
}

/// Owned GRCh38 minimizer index residing in 2 MiB THP [`HostBuf`]s.
pub struct MinimizerIndex {
    pub n_contigs: usize,
    pub total_ref_bp: usize,
    pub total_postings: usize,
    pub ht_bits: u32,
    pub max_probe_len: u32,
    pub ref_digest: [u8; 32],
    pub payload_digest: [u8; 32],
    pub contig_names: Vec<String>,
    /// Index `tid` for each primary contig in canonical order.
    pub primary_tids: Vec<usize>,
    /// Map from any index `tid` -> primary slot `0..primary_tids.len()`.
    pub tid_to_primary: Vec<Option<usize>>,
    pub contig_offs: GpuHostBuf,
    pub contig_lens: GpuHostBuf,
    pub ref_flat: GpuHostBuf,
    pub ht: DvSlotBuf,
    pub postings: GpuHostBuf,
}

impl MinimizerIndex {
    /// Borrow and validate the index for a GPU alignment launch (zero copy).
    pub fn gpu_view(&self, read_len: u32) -> io::Result<DvIndexView<'_>> {
        DvIndexView::new(
            &self.ref_flat.as_slice()[..self.total_ref_bp],
            &self.contig_offs.as_u64s()[..self.n_contigs],
            &self.contig_lens.as_u32s()[..self.n_contigs],
            self.ht.as_slice(),
            &self.postings.as_u64s()[..self.total_postings],
            self.ht_bits,
            MAX_OCC,
            read_len,
        )
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("invalid minimizer index: {e}")))
    }

    pub fn n_primary(&self) -> usize {
        self.primary_tids.len()
    }

    pub fn primary_name(&self, pid: usize) -> &str {
        &self.contig_names[self.primary_tids[pid]]
    }

    pub fn primary_len(&self, pid: usize) -> usize {
        self.contig_len(self.primary_tids[pid])
    }

    pub fn primary_slot(&self, tid: usize) -> Option<usize> {
        self.tid_to_primary.get(tid).copied().flatten()
    }

    pub fn contig_off(&self, tid: usize) -> usize {
        self.contig_offs.as_u64s()[tid] as usize
    }

    pub fn contig_len(&self, tid: usize) -> usize {
        self.contig_lens.as_u32s()[tid] as usize
    }

    pub fn contig_2bit(&self, tid: usize) -> &[u8] {
        let off = self.contig_off(tid);
        let len = self.contig_len(tid);
        &self.ref_flat.as_slice()[off..off + len]
    }

    /// Extract ASCII reference sequences for all resolved primary contigs in canonical order.
    pub fn primary_ref_ascii(&self) -> Vec<Vec<u8>> {
        self.primary_tids
            .par_iter()
            .map(|&tid| {
                let src = self.contig_2bit(tid);
                let mut out = vec![b'N'; src.len()];
                for (d, &b) in out.iter_mut().zip(src.iter()) {
                    *d = bit2_to_ascii(b);
                }
                out
            })
            .collect()
    }

    /// Load and validate a versioned `BMBDVIX3` binary cache directly into 2 MiB THP HostBufs.
    /// Validates exact file size BEFORE allocating large buffers, checks header parameters,
    /// verifies the FASTA SHA-256 and full-payload Merkle SHA-256, and validates GPU bounds.
    pub fn load_cache(path: &Path, expected_digest: Option<&[u8; 32]>) -> io::Result<Self> {
        let t0 = Instant::now();
        let mut f = File::open(path)?;
        let file_len = f.metadata()?.len();
        if file_len < CACHE_HDR_BYTES as u64 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("index cache {} is truncated or invalid", path.display()),
            ));
        }

        let mut hdr = [0u8; CACHE_HDR_BYTES];
        f.read_exact(&mut hdr)?;
        if hdr[0..8] != CACHE_MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "index cache {} has legacy/unknown header (expected BMBDVIX3); delete or omit --dv-index-cache to rebuild",
                    path.display()
                ),
            ));
        }
        let version = u32::from_le_bytes(hdr[8..12].try_into().unwrap());
        let k = u32::from_le_bytes(hdr[12..16].try_into().unwrap());
        let w = u32::from_le_bytes(hdr[16..20].try_into().unwrap());
        let max_occ = u32::from_le_bytes(hdr[20..24].try_into().unwrap());
        let ht_bits = u32::from_le_bytes(hdr[24..28].try_into().unwrap());
        let max_probe_len = u32::from_le_bytes(hdr[28..32].try_into().unwrap());
        let mut ref_digest = [0u8; 32];
        ref_digest.copy_from_slice(&hdr[32..64]);
        let mut payload_digest = [0u8; 32];
        payload_digest.copy_from_slice(&hdr[64..96]);
        let n_contigs = u32::from_le_bytes(hdr[96..100].try_into().unwrap()) as usize;
        let total_ref_bp = usize::try_from(u64::from_le_bytes(hdr[100..108].try_into().unwrap()))
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "total_ref_bp overflow"))?;
        let total_postings = usize::try_from(u64::from_le_bytes(hdr[108..116].try_into().unwrap()))
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "total_postings overflow"))?;

        if version != CACHE_VERSION
            || k != K as u32
            || w != W as u32
            || max_occ != MAX_OCC
            || !(1..=30).contains(&ht_bits)
            || max_probe_len > MAX_GPU_PROBE_LEN
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "index cache {} parameter mismatch (ver={version} k={k} w={w} max_occ={max_occ} ht_bits={ht_bits} max_probe={max_probe_len})",
                    path.display()
                ),
            ));
        }
        if let Some(exp) = expected_digest
            && &ref_digest != exp
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "index cache {} does not match reference FASTA SHA-256 (cache={}, fasta={})",
                    path.display(),
                    digest_prefix_hex(&ref_digest),
                    digest_prefix_hex(exp)
                ),
            ));
        }
        if n_contigs == 0 || n_contigs > 1_000_000 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("index cache {} has invalid contig count {n_contigs}", path.display()),
            ));
        }

        let mut consumed = CACHE_HDR_BYTES as u64;
        let mut contig_names = Vec::with_capacity(n_contigs);
        for _ in 0..n_contigs {
            let mut nlen_b = [0u8; 4];
            f.read_exact(&mut nlen_b)?;
            let nlen = u32::from_le_bytes(nlen_b) as usize;
            if nlen == 0 || nlen > 4096 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "index cache has invalid contig name length",
                ));
            }
            consumed = consumed
                .checked_add(4 + nlen as u64)
                .filter(|&c| c <= file_len)
                .ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "truncated contig dictionary")
                })?;
            let mut nb = vec![0u8; nlen];
            f.read_exact(&mut nb)?;
            let name = String::from_utf8(nb).map_err(|_| {
                io::Error::new(io::ErrorKind::InvalidData, "non-UTF8 contig name in cache")
            })?;
            contig_names.push(name);
        }
        let (primary_tids, tid_to_primary) = resolve_primary_contigs(&contig_names)?;

        // Validate exact expected payload size against `file_len` BEFORE allocating HostBufs.
        let offs_bytes = n_contigs
            .checked_mul(8)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "contig_offs overflow"))?;
        let lens_bytes = n_contigs
            .checked_mul(4)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "contig_lens overflow"))?;
        let ht_len = 1usize << ht_bits;
        let ht_bytes = ht_len
            .checked_mul(std::mem::size_of::<DvSlot>())
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "ht bytes overflow"))?;
        let post_bytes = total_postings
            .checked_mul(8)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "postings overflow"))?;
        let expected_total = consumed
            .checked_add(offs_bytes as u64)
            .and_then(|v| v.checked_add(lens_bytes as u64))
            .and_then(|v| v.checked_add(total_ref_bp as u64))
            .and_then(|v| v.checked_add(ht_bytes as u64))
            .and_then(|v| v.checked_add(post_bytes as u64))
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "cache size overflow"))?;
        if expected_total != file_len {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "index cache {} size mismatch (declared payload expects {expected_total} bytes, actual file is {file_len} bytes)",
                    path.display()
                ),
            ));
        }

        let mut contig_offs = HostBuf::new(n_contigs.max(64) * 8)?;
        let mut contig_lens = HostBuf::new(n_contigs.max(64) * 4)?;
        f.read_exact(&mut contig_offs.as_mut_slice()[..offs_bytes])?;
        f.read_exact(&mut contig_lens.as_mut_slice()[..lens_bytes])?;

        let mut ref_flat = HostBuf::new(total_ref_bp.max(1))?;
        f.read_exact(&mut ref_flat.as_mut_slice()[..total_ref_bp])?;

        let mut ht = DvSlotBuf::new(ht_len).map_err(|e| io::Error::other(e.to_string()))?;
        f.read_exact(ht.as_bytes_mut())?;

        let mut postings = HostBuf::new(post_bytes.max(8))?;
        if post_bytes > 0 {
            f.read_exact(&mut postings.as_mut_slice()[..post_bytes])?;
        }
        let mut extra = [0u8; 1];
        if f.read(&mut extra)? != 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("index cache {} has unexpected trailing bytes", path.display()),
            ));
        }

        // Verify integrity of every byte of the contig dictionary + arrays before trusting them.
        let actual_payload_digest = compute_payload_digest(
            &contig_names,
            &contig_offs.as_slice()[..offs_bytes],
            &contig_lens.as_slice()[..lens_bytes],
            &ref_flat.as_slice()[..total_ref_bp],
            ht.as_bytes(),
            &postings.as_slice()[..post_bytes],
        );
        if actual_payload_digest != payload_digest {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "index cache {} failed payload integrity check (corrupted cache payload)",
                    path.display()
                ),
            ));
        }
        let actual_max_probe = compute_ht_max_probe(ht.as_slice(), ht_bits);
        if actual_max_probe > MAX_GPU_PROBE_LEN || actual_max_probe != max_probe_len {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "index cache {} max_probe mismatch (header={max_probe_len}, actual={actual_max_probe}, limit={MAX_GPU_PROBE_LEN})",
                    path.display()
                ),
            ));
        }

        let _ = ref_flat.collapse_huge();
        ht.collapse_huge();
        let _ = postings.collapse_huge();
        let locked = contig_offs.lock().is_ok()
            && contig_lens.lock().is_ok()
            && ref_flat.lock().is_ok()
            && ht.lock().is_ok()
            && postings.lock().is_ok();

        let idx = Self {
            n_contigs,
            total_ref_bp,
            total_postings,
            ht_bits,
            max_probe_len,
            ref_digest,
            payload_digest,
            contig_names,
            primary_tids,
            tid_to_primary,
            contig_offs: GpuHostBuf::register(contig_offs),
            contig_lens: GpuHostBuf::register(contig_lens),
            ref_flat: GpuHostBuf::register(ref_flat),
            ht,
            postings: GpuHostBuf::register(postings),
        };
        // Validate every contig span, hash-table posting span, and decoded (tid, rpos) on load.
        let _ = idx.gpu_view(151)?;

        eprintln!(
            "[bmb-dv] loaded minimizer index {} ({n_contigs} contigs, {} primary, {:.3} Gbp, {:.1}M postings, max_probe={max_probe_len}, mlock={}) in {:.2} s",
            path.display(),
            idx.primary_tids.len(),
            total_ref_bp as f64 / 1e9,
            total_postings as f64 / 1e6,
            if locked { "ok" } else { "no" },
            t0.elapsed().as_secs_f64()
        );
        Ok(idx)
    }

    /// Build from a reference FASTA (keeping all non-ALT, non-HLA contigs: primary +
    /// `_random` + `chrUn_*` + `chrEBV`) and optionally write the versioned binary cache.
    pub fn build_from_fasta(fasta_path: &Path, cache_out: Option<&Path>) -> io::Result<Self> {
        Self::build_from_fasta_with_bits(fasta_path, cache_out, HT_BITS, None)
    }

    /// Build with an explicit hash-table bit width (used by unit tests with small FASTAs)
    /// and optional precomputed FASTA SHA-256 digest.
    pub fn build_from_fasta_with_bits(
        fasta_path: &Path,
        cache_out: Option<&Path>,
        ht_bits: u32,
        precomputed_digest: Option<[u8; 32]>,
    ) -> io::Result<Self> {
        let t0 = Instant::now();
        let ref_digest = match precomputed_digest {
            Some(d) => d,
            None => compute_fasta_sha256(fasta_path)?,
        };
        let ht_size = 1usize << ht_bits;
        let ht_mask = (ht_size as u64) - 1;

        let f = File::open(fasta_path)?;
        let reader = BufReader::with_capacity(4 << 20, f);
        let mut names: Vec<String> = Vec::new();
        let mut seqs: Vec<Vec<u8>> = Vec::new();
        let mut cur_name = String::new();
        let mut cur_seq: Vec<u8> = Vec::new();
        let mut keep = false;

        let is_keep = |nm: &str| !nm.ends_with("_alt") && !nm.starts_with("HLA-");

        for line in reader.split(b'\n') {
            let mut line = line?;
            if line.last() == Some(&b'\r') {
                line.pop();
            }
            if line.first() == Some(&b'>') {
                if keep && !cur_seq.is_empty() {
                    names.push(std::mem::take(&mut cur_name));
                    seqs.push(std::mem::take(&mut cur_seq));
                } else {
                    cur_seq.clear();
                }
                let header = &line[1..];
                let end = header
                    .iter()
                    .position(|&b| b == b' ' || b == b'\t')
                    .unwrap_or(header.len());
                cur_name = String::from_utf8_lossy(&header[..end]).into_owned();
                keep = is_keep(&cur_name);
            } else if keep {
                cur_seq.extend(line.iter().map(|&b| base_to_2bit(b)));
            }
        }
        if keep && !cur_seq.is_empty() {
            names.push(cur_name);
            seqs.push(cur_seq);
        }

        let (primary_tids, tid_to_primary) = resolve_primary_contigs(&names)?;
        let n_contigs = names.len();
        let mut contig_offs = HostBuf::new(n_contigs.max(64) * 8)?;
        let mut contig_lens = HostBuf::new(n_contigs.max(64) * 4)?;
        let mut total_ref_bp = 0usize;
        for (i, s) in seqs.iter().enumerate() {
            let slen_u32 = u32::try_from(s.len()).map_err(|_| {
                io::Error::new(io::ErrorKind::InvalidData, "contig length exceeds u32::MAX")
            })?;
            contig_offs.as_u64s_mut()[i] = total_ref_bp as u64;
            contig_lens.as_u32s_mut()[i] = slen_u32;
            total_ref_bp = total_ref_bp
                .checked_add(s.len())
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "total_ref_bp overflow"))?;
        }
        let mut ref_flat = HostBuf::new(total_ref_bp.max(1))?;
        for (i, s) in seqs.iter().enumerate() {
            let off = contig_offs.as_u64s()[i] as usize;
            ref_flat.as_mut_slice()[off..off + s.len()].copy_from_slice(s);
        }
        drop(seqs);

        // Extract minimizers per contig in parallel.
        let offs_ref = &contig_offs.as_u64s()[..n_contigs];
        let lens_ref = &contig_lens.as_u32s()[..n_contigs];
        let flat_ref = &ref_flat.as_slice()[..total_ref_bp];

        let per_contig: Vec<Vec<(u64, u64)>> = (0..n_contigs)
            .into_par_iter()
            .map(|tid| {
                let off = offs_ref[tid] as usize;
                let len = lens_ref[tid] as usize;
                extract_contig_minimizers(&flat_ref[off..off + len], tid as u32)
            })
            .collect();

        // 256-bucket parallel radix sort by k-mer.
        let mut bcnt = [0usize; 256];
        for v in &per_contig {
            for &(k, _) in v {
                bcnt[((k >> 34) & 0xFF) as usize] += 1;
            }
        }
        let total_mins: usize = bcnt.iter().sum();
        let mut buckets: Vec<Vec<(u64, u64)>> = bcnt.iter().map(|&c| Vec::with_capacity(c)).collect();
        for v in per_contig {
            for item in v {
                buckets[((item.0 >> 34) & 0xFF) as usize].push(item);
            }
        }
        buckets.par_iter_mut().for_each(|b| {
            b.sort_unstable_by_key(|&(k, _)| k);
        });

        let mut ht = DvSlotBuf::new(ht_size).map_err(|e| io::Error::other(e.to_string()))?;
        let ht_slice = ht.as_mut_slice();
        let mut post_vec: Vec<u64> = Vec::with_capacity(total_mins / 4);
        let (mut n_unique, mut n_multi, mut n_rep) = (0usize, 0usize, 0usize);
        let mut max_probe_len = 0u32;

        for bucket in buckets {
            let mut i = 0usize;
            while i < bucket.len() {
                let kmer = bucket[i].0;
                let mut j = i + 1;
                while j < bucket.len() && bucket[j].0 == kmer {
                    j += 1;
                }
                let occ = (j - i) as u32;
                let mut slot_idx = (mix64(kmer) & ht_mask) as usize;
                let mut probe = 0u32;
                while (ht_slice[slot_idx].key_occ >> 22) != 0 {
                    slot_idx = (slot_idx + 1) & (ht_size - 1);
                    probe += 1;
                    if probe >= MAX_GPU_PROBE_LEN {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "minimizer hash table probe length exceeded GPU cap ({MAX_GPU_PROBE_LEN}); increase ht_bits"
                            ),
                        ));
                    }
                }
                if probe + 1 > max_probe_len {
                    max_probe_len = probe + 1;
                }
                if occ == 1 {
                    ht_slice[slot_idx] = DvSlot {
                        key_occ: ((kmer + 1) << 22) | 1,
                        val: bucket[i].1,
                    };
                    n_unique += 1;
                } else if occ <= MAX_OCC {
                    let poff = post_vec.len() as u64;
                    for &(_, hit) in &bucket[i..j] {
                        post_vec.push(hit);
                    }
                    ht_slice[slot_idx] = DvSlot {
                        key_occ: ((kmer + 1) << 22) | u64::from(occ),
                        val: poff,
                    };
                    n_multi += 1;
                } else {
                    let capped = occ.min(0x3F_FFFF);
                    ht_slice[slot_idx] = DvSlot {
                        key_occ: ((kmer + 1) << 22) | u64::from(capped),
                        val: 0,
                    };
                    n_rep += 1;
                }
                i = j;
            }
        }

        let total_postings = post_vec.len();
        let mut postings = HostBuf::new((total_postings * 8).max(8))?;
        if total_postings > 0 {
            postings.as_u64s_mut()[..total_postings].copy_from_slice(&post_vec);
        }
        drop(post_vec);

        let _ = ref_flat.collapse_huge();
        ht.collapse_huge();
        let _ = postings.collapse_huge();
        let _ = contig_offs.lock();
        let _ = contig_lens.lock();
        let _ = ref_flat.lock();
        let _ = ht.lock();
        let _ = postings.lock();

        eprintln!(
            "[bmb-dv] built minimizer index ({n_contigs} contigs, {} primary, {:.3} Gbp, unique={}M, multi={}M, rep(>512)={}K, postings={:.1}M, max_probe={max_probe_len}) in {:.2} s",
            primary_tids.len(),
            total_ref_bp as f64 / 1e9,
            n_unique / 1_000_000,
            n_multi / 1_000_000,
            n_rep / 1_000,
            total_postings as f64 / 1e6,
            t0.elapsed().as_secs_f64()
        );

        let payload_digest = compute_payload_digest(
            &names,
            &contig_offs.as_slice()[..n_contigs * 8],
            &contig_lens.as_slice()[..n_contigs * 4],
            &ref_flat.as_slice()[..total_ref_bp],
            ht.as_bytes(),
            &postings.as_slice()[..total_postings * 8],
        );

        let idx = Self {
            n_contigs,
            total_ref_bp,
            total_postings,
            ht_bits,
            max_probe_len,
            ref_digest,
            payload_digest,
            contig_names: names,
            primary_tids,
            tid_to_primary,
            contig_offs: GpuHostBuf::register(contig_offs),
            contig_lens: GpuHostBuf::register(contig_lens),
            ref_flat: GpuHostBuf::register(ref_flat),
            ht,
            postings: GpuHostBuf::register(postings),
        };
        if let Some(out_path) = cache_out {
            idx.save_cache(out_path)?;
        }
        Ok(idx)
    }

    /// Atomically write the versioned `BMBDVIX3` cache via a sibling temp file + rename.
    pub fn save_cache(&self, path: &Path) -> io::Result<()> {
        if let Some(parent) = path.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent)?;
        }
        let tmp_name = format!(
            "{}.tmp.{}",
            path.file_name()
                .and_then(|n| n.to_str())
                .unwrap_or("dv_index"),
            std::process::id()
        );
        let tmp_path = path.with_file_name(tmp_name);
        let write_res = (|| -> io::Result<()> {
            let mut w = BufWriter::with_capacity(8 << 20, File::create(&tmp_path)?);
            w.write_all(&CACHE_MAGIC)?;
            w.write_all(&CACHE_VERSION.to_le_bytes())?;
            w.write_all(&(K as u32).to_le_bytes())?;
            w.write_all(&(W as u32).to_le_bytes())?;
            w.write_all(&MAX_OCC.to_le_bytes())?;
            w.write_all(&self.ht_bits.to_le_bytes())?;
            w.write_all(&self.max_probe_len.to_le_bytes())?;
            w.write_all(&self.ref_digest)?;
            w.write_all(&self.payload_digest)?;
            w.write_all(&(self.n_contigs as u32).to_le_bytes())?;
            w.write_all(&(self.total_ref_bp as u64).to_le_bytes())?;
            w.write_all(&(self.total_postings as u64).to_le_bytes())?;
            for name in &self.contig_names {
                let nb = name.as_bytes();
                w.write_all(&(nb.len() as u32).to_le_bytes())?;
                w.write_all(nb)?;
            }
            w.write_all(&self.contig_offs.as_slice()[..self.n_contigs * 8])?;
            w.write_all(&self.contig_lens.as_slice()[..self.n_contigs * 4])?;
            w.write_all(&self.ref_flat.as_slice()[..self.total_ref_bp])?;
            w.write_all(self.ht.as_bytes())?;
            if self.total_postings > 0 {
                w.write_all(&self.postings.as_slice()[..self.total_postings * 8])?;
            }
            w.flush()?;
            Ok(())
        })();
        if let Err(e) = write_res {
            let _ = fs::remove_file(&tmp_path);
            return Err(e);
        }
        fs::rename(&tmp_path, path)?;
        Ok(())
    }
}

pub fn extract_contig_minimizers(seq: &[u8], tid: u32) -> Vec<(u64, u64)> {
    let mut out = Vec::with_capacity(seq.len() / 5 + 16);
    let (mut fwd, mut rev) = (0u64, 0u64);
    let mut valid = 0usize;
    let mut buf_h = [0u64; W];
    let mut buf_k = [0u64; W];
    let mut buf_p = [0u32; W];
    let mut buf_s = [0u8; W];
    let (mut bpos, mut bcnt) = (0usize, 0usize);
    let mut midx: isize = -1;
    let mut mh = u64::MAX;
    let mut last_p = u32::MAX;

    for (i, &b) in seq.iter().enumerate() {
        if b >= 4 {
            valid = 0;
            bcnt = 0;
            midx = -1;
            mh = u64::MAX;
            continue;
        }
        fwd = ((fwd << 2) | u64::from(b)) & KMASK;
        rev = (rev >> 2) | (u64::from(3 - b) << (2 * (K - 1)));
        valid += 1;
        if valid < K || fwd == rev {
            continue;
        }
        let st = u8::from(fwd >= rev);
        let can = if st != 0 { rev } else { fwd };
        let h = hash64(can);
        let rpos = (i + 1 - K) as u32;
        buf_h[bpos] = h;
        buf_k[bpos] = can;
        buf_p[bpos] = rpos;
        buf_s[bpos] = st;
        if bcnt < W {
            bcnt += 1;
        }
        if bcnt == W {
            if midx == bpos as isize || midx < 0 {
                mh = u64::MAX;
                for (j, &hj) in buf_h.iter().enumerate() {
                    if hj < mh {
                        mh = hj;
                        midx = j as isize;
                    }
                }
            } else if h < mh {
                mh = h;
                midx = bpos as isize;
            }
            let mi = midx as usize;
            if buf_p[mi] != last_p {
                last_p = buf_p[mi];
                let hit =
                    (u64::from(tid) << 33) | (u64::from(buf_p[mi]) << 1) | u64::from(buf_s[mi]);
                out.push((buf_k[mi], hit));
            }
        }
        bpos = if bpos + 1 == W { 0 } else { bpos + 1 };
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn minimizer_hash_is_deterministic_and_masked() {
        let h = hash64(0x0123_4567_89AB_u64 & KMASK);
        assert!(h <= KMASK);
        assert_eq!(h, hash64(0x0123_4567_89AB_u64 & KMASK));
    }

    #[test]
    fn minimizer_extract_skips_n_runs() {
        let mut seq = vec![0u8; 80];
        for (i, b) in seq.iter_mut().enumerate() {
            *b = ((i * 7 + 3) % 4) as u8;
        }
        let hits = extract_contig_minimizers(&seq, 3);
        assert!(!hits.is_empty());
        assert!(hits.iter().all(|&(_, hit)| (hit >> 33) == 3));
    }

    #[test]
    fn primary_contigs_resolve_by_name_not_position() {
        let names = vec![
            "chrUn_gl000220".to_string(),
            "chr20".to_string(),
            "chr1".to_string(),
            "MT".to_string(),
            "2".to_string(),
        ];
        let (ptids, t2p) = resolve_primary_contigs(&names).unwrap();
        // Canonical order: chr1 (tid 2), 2 (tid 4), chr20 (tid 1), MT (tid 3).
        assert_eq!(ptids, vec![2, 4, 1, 3]);
        assert_eq!(t2p[0], None);
        assert_eq!(t2p[2], Some(0));
        assert_eq!(t2p[4], Some(1));
        assert_eq!(t2p[1], Some(2));
        assert_eq!(t2p[3], Some(3));
    }

    #[test]
    fn cache_roundtrip_and_digest_validation() {
        let dir = std::env::temp_dir().join(format!("bmb_dv_idx_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("mini.fa");
        let cache = dir.join("mini.bin");
        let bases = b"ACGTACGTACGTTAGCGATCGATCGTAGCTAGCTAGCATCGATCGTAGCTAGCTGATCGATCGATCGATCGTACGTA";
        let fa_text = format!(
            ">chr20\n{}\n>chr1\n{}\n>chr1_KI270762v1_alt\n{}\n",
            std::str::from_utf8(bases).unwrap(),
            std::str::from_utf8(bases).unwrap(),
            std::str::from_utf8(bases).unwrap(),
        );
        fs::write(&fa, fa_text).unwrap();

        let digest = compute_fasta_sha256(&fa).unwrap();
        let idx = MinimizerIndex::build_from_fasta_with_bits(&fa, Some(&cache), 10, Some(digest))
            .unwrap();
        assert_eq!(idx.n_contigs, 2); // _alt excluded
        assert_eq!(idx.primary_name(0), "chr1");
        assert_eq!(idx.primary_name(1), "chr20");

        let loaded = MinimizerIndex::load_cache(&cache, Some(&digest)).unwrap();
        assert_eq!(loaded.n_contigs, 2);
        assert_eq!(loaded.primary_name(0), "chr1");
        assert_eq!(loaded.primary_name(1), "chr20");

        // Digest mismatch must be rejected
        let mut wrong = digest;
        wrong[0] ^= 0xFF;
        assert!(MinimizerIndex::load_cache(&cache, Some(&wrong)).is_err());

        // Tampering header max_probe_len must be rejected even if payload bytes are intact
        let orig = fs::read(&cache).unwrap();
        let mut bad_probe = orig.clone();
        bad_probe[28..32].copy_from_slice(&(idx.max_probe_len + 1).to_le_bytes());
        fs::write(&cache, &bad_probe).unwrap();
        assert!(MinimizerIndex::load_cache(&cache, Some(&digest)).is_err());

        // Same-size payload bit flip must be rejected by payload Merkle SHA-256
        let mut flipped = orig;
        let last = flipped.len() - 1;
        flipped[last] ^= 0x01;
        fs::write(&cache, &flipped).unwrap();
        assert!(MinimizerIndex::load_cache(&cache, Some(&digest)).is_err());

        // Truncated cache must be rejected
        fs::write(&cache, &flipped[..16]).unwrap();
        assert!(MinimizerIndex::load_cache(&cache, Some(&digest)).is_err());

        let _ = fs::remove_dir_all(&dir);
    }
}
