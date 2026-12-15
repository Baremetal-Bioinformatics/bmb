//! GRCh38 non-ALT canonical minimizer index (21/11 and repeat-gated 51/7) in
//! 2 MiB-aligned THP [`bmb_mem::HostBuf`] memory, read in place by the GPU.
//!
//! Versioned binary cache layout (`BMBDVIX4`, atomic write via temp + rename):
//! - Header (132 bytes):
//!   - `magic: [u8; 8]` = `b"BMBDVIX4"`
//!   - `version: u32` = `4`
//!   - `k: u32`, `w: u32`, `max_occ: u32`, `ht_bits: u32`, `max_probe_len: u32`
//!   - `ref_digest: [u8; 32]` (SHA-256 of the source FASTA)
//!   - `payload_digest: [u8; 32]` (Merkle SHA-256 over contig dictionary + all index arrays)
//!   - `n_contigs: u32`, `total_ref_bp: u64`, `total_postings: u64`
//!   - `ht2_bits: u32`, `max_probe_len2: u32`, `total_postings2: u64`
//! - Contig dictionary: for each contig `0..n_contigs`, `[name_len: u32, name_utf8: [u8; name_len]]`
//! - Arrays: `contig_offs: [u64; n_contigs]`, `contig_lens: [u32; n_contigs]`,
//!   `ref_flat: [u8; total_ref_bp]`, `ht: [DvSlot; 1 << ht_bits]`,
//!   `postings: [u64; total_postings]`, then the Tier-2 slots and postings.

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
pub const K2: usize = 51;
pub const W2: usize = 7;
pub const MAX_OCC2: u32 = 512;
pub const HT2_BITS: u32 = 28;
pub const HT_BITS: u32 = 29;
pub const HT_SIZE: usize = 1usize << HT_BITS;
pub const HT_MASK: u64 = (HT_SIZE as u64) - 1;
/// Must stay `<=` the linear-probe cap in `dv_minalign.cu` (`1024`).
pub const MAX_GPU_PROBE_LEN: u32 = 1024;

pub const CACHE_MAGIC: [u8; 8] = *b"BMBDVIX4";
pub const CACHE_VERSION: u32 = 4;
const CACHE_HDR_BYTES: usize = 8 + 6 * 4 + 32 + 32 + 4 + 8 + 8 + 16;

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
        "dv_min{K}_{K2}_m{MAX_OCC}_{}.bin",
        digest_prefix_hex(ref_digest)
    )))
}

fn excluded(name: &str) -> bool {
    name.ends_with("_alt") || name.starts_with("HLA-")
}

// GRCh38 primary sequence lengths in PRIMARY_CONTIG_SPEC order.
const GRCH38_BP: [u32; N_PRIMARY_CONTIGS] = [
    248956422, 242193529, 198295559, 190214555, 181538259, 170805979,
    159345973, 145138636, 138394717, 133797422, 135086622, 133275309,
    114364328, 107043718, 101991189, 90338345, 83257441, 80373285,
    58617616, 64444167, 46709983, 50818468, 156040895, 57227415, 16569,
];

#[derive(Default)]
pub struct ContigGroup {
    pub names: Vec<String>,
    pub bp: u64,
}

#[derive(Default)]
pub struct ContigSummary {
    pub called: ContigGroup,
    pub alt_hla: ContigGroup,
    pub dropped: ContigGroup,
    pub length_mismatches: Vec<String>,
    pub warnings: Vec<String>,
}

/// Classify FAI names and lengths using the index's first-match alias policy.
pub fn classify_fai(fai: &str) -> io::Result<ContigSummary> {
    let mut names = Vec::new();
    let mut lengths = Vec::new();
    for (i, line) in fai.lines().enumerate() {
        let mut fields = line.split('\t');
        let name = fields.next().unwrap_or_default();
        let bp = fields.next().and_then(|s| s.parse::<u32>().ok())
            .filter(|&bp| bp > 0 && !name.is_empty())
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData,
                format!("invalid contig name or length on line {}", i + 1)))?;
        names.push(name.to_owned());
        lengths.push(bp);
    }
    let (_, slots) = resolve_primary_contigs(&names)?;
    let mut summary = ContigSummary::default();
    for ((name, bp), slot) in names.into_iter().zip(lengths).zip(slots) {
        let group = if slot.is_some() {
            // Slots are compacted when chromosomes are absent.
            let index = PRIMARY_CONTIG_SPEC.iter()
                .position(|&(a, b)| name == a || name == b).unwrap();
            if bp != GRCH38_BP[index] {
                summary.length_mismatches.push(name.clone());
            }
            &mut summary.called
        } else if excluded(&name) {
            &mut summary.alt_hla
        } else {
            &mut summary.dropped
        };
        group.bp += u64::from(bp);
        group.names.push(name);
    }
    if !summary.dropped.names.is_empty() || !summary.alt_hla.names.is_empty() {
        summary.warnings.push(format!(
            "Dropped {} non-primary contigs ({} bp) from calling and excluded {} ALT/HLA contigs ({} bp)",
            summary.dropped.names.len(), summary.dropped.bp,
            summary.alt_hla.names.len(), summary.alt_hla.bp,
        ));
    }
    if !summary.length_mismatches.is_empty() {
        summary.warnings.push(format!("Called contig lengths differ from GRCh38: {}",
            summary.length_mismatches.join(", ")));
    }
    Ok(summary)
}

#[cfg(test)]
mod fai_tests {
    use super::*;

    #[test]
    fn grch38_aliases_preserve_primary_order() {
        for ucsc in [true, false] {
            let names: Vec<_> = PRIMARY_CONTIG_SPEC.iter().rev()
                .map(|&(a, b)| if ucsc { a } else { b }.to_owned()).collect();
            let fai: String = names.iter().zip(GRCH38_BP.iter().rev())
                .map(|(name, bp)| format!("{name}\t{bp}\t0\t60\t61\n")).collect();
            let summary = classify_fai(&fai).unwrap();
            assert_eq!(summary.called.names, names);
            assert!(summary.warnings.is_empty());
            assert_eq!(resolve_primary_contigs(&summary.called.names).unwrap().0,
                (0..25).rev().collect::<Vec<_>>());
        }
    }

    #[test]
    fn numeric_assembly_discloses_uncalled_bases() {
        let fai: String = (1..=30).map(|i| format!("{i}\t10\t0\t10\t11\n")).collect();
        let summary = classify_fai(&fai).unwrap();
        assert_eq!(summary.called.bp, 220);
        assert_eq!(summary.dropped.names.len(), 8);
        assert_eq!(summary.dropped.bp, 80);
        assert_eq!(summary.length_mismatches.len(), 22);
        assert_eq!(summary.warnings.len(), 2);
    }

    #[test]
    fn sparse_aliases_and_exclusions() {
        let s = classify_fai("MT\t16569\nchrM\t1\nHLA-A\t2\nx_alt\t3\n").unwrap();
        assert_eq!(s.called.names, ["MT"]);
        assert_eq!(s.dropped.names, ["chrM"]);
        assert_eq!(s.alt_hla.bp, 5);
        assert!(s.length_mismatches.is_empty());
        assert!(classify_fai("scaffold\t1\n").is_err());
        assert!(classify_fai("chr1\tbad\n").is_err());
    }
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
    arrays: [&[u8]; 5],
    ht2_bits: u32,
    max_probe_len2: u32,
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
    // The full home hash cannot be reconstructed from the compact Tier-2 tag.
    // Authenticate its build-time probe bound along with the table dimensions.
    root.update(&ht2_bits.to_le_bytes());
    root.update(&max_probe_len2.to_le_bytes());
    for bytes in arrays {
        root.update(&(bytes.len() as u64).to_le_bytes());
        for digest in hash_sharded(bytes) {
            root.update(&digest);
        }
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
    pub ht2: DvSlotBuf,
    pub postings2: GpuHostBuf,
    pub total_postings2: usize,
    pub ht2_bits: u32,
    pub max_probe_len2: u32,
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
        .and_then(|view| {
            view.with_repeat_table(
                self.ht2.as_slice(),
                &self.postings2.as_u64s()[..self.total_postings2],
                self.ht2_bits,
                MAX_OCC2,
            )
        })
        .map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid minimizer index: {e}"),
            )
        })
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

    /// Load and validate a versioned `BMBDVIX4` binary cache directly into 2 MiB THP HostBufs.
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
                    "index cache {} has legacy/unknown header (expected BMBDVIX4); delete or omit --dv-index-cache to rebuild",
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
        let total_ref_bp =
            usize::try_from(u64::from_le_bytes(hdr[100..108].try_into().unwrap()))
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "total_ref_bp overflow"))?;
        let total_postings = usize::try_from(u64::from_le_bytes(hdr[108..116].try_into().unwrap()))
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "total_postings overflow"))?;

        let ht2_bits = u32::from_le_bytes(hdr[116..120].try_into().unwrap());
        let max_probe_len2 = u32::from_le_bytes(hdr[120..124].try_into().unwrap());
        let total_postings2 = usize::try_from(u64::from_le_bytes(
            hdr[124..132].try_into().unwrap(),
        ))
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "total_postings2 overflow"))?;

        if version != CACHE_VERSION
            || !(1..=HT2_BITS).contains(&ht2_bits)
            || max_probe_len2 > MAX_GPU_PROBE_LEN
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
                format!(
                    "index cache {} has invalid contig count {n_contigs}",
                    path.display()
                ),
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
        let ht2_len = 1usize << ht2_bits;
        let ht2_bytes = ht2_len * size_of::<DvSlot>();
        let post2_bytes = total_postings2
            .checked_mul(8)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "postings2 overflow"))?;
        let expected_total = consumed
            .checked_add(ht2_bytes as u64)
            .and_then(|v| v.checked_add(post2_bytes as u64))
            .and_then(|v| v.checked_add(offs_bytes as u64))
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
        let mut ht2 = DvSlotBuf::new(ht2_len).map_err(|e| io::Error::other(e.to_string()))?;
        f.read_exact(ht2.as_bytes_mut())?;
        let mut postings2 = HostBuf::new(post2_bytes.max(8))?;
        f.read_exact(&mut postings2.as_mut_slice()[..post2_bytes])?;
        let mut extra = [0u8; 1];
        if f.read(&mut extra)? != 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "index cache {} has unexpected trailing bytes",
                    path.display()
                ),
            ));
        }

        // Verify integrity of every byte of the contig dictionary + arrays before trusting them.
        let actual_payload_digest = compute_payload_digest(
            &contig_names,
            &contig_offs.as_slice()[..offs_bytes],
            &contig_lens.as_slice()[..lens_bytes],
            [
                &ref_flat.as_slice()[..total_ref_bp],
                ht.as_bytes(),
                &postings.as_slice()[..post_bytes],
                ht2.as_bytes(),
                &postings2.as_slice()[..post2_bytes],
            ],
            ht2_bits,
            max_probe_len2,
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
        ht2.collapse_huge();
        let _ = postings2.collapse_huge();
        let _ = postings.collapse_huge();
        let locked = contig_offs.lock().is_ok()
            && contig_lens.lock().is_ok()
            && ref_flat.lock().is_ok()
            && ht.lock().is_ok()
            && postings.lock().is_ok()
            && ht2.lock().is_ok()
            && postings2.lock().is_ok();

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
            ht2,
            ht2_bits,
            max_probe_len2,
            total_postings2,
            postings2: GpuHostBuf::register(postings2),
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
        if !(1..=30).contains(&ht_bits) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid Tier-1 ht_bits",
            ));
        }

        let f = File::open(fasta_path)?;
        let reader = BufReader::with_capacity(4 << 20, f);
        let mut names: Vec<String> = Vec::new();
        let mut seqs: Vec<Vec<u8>> = Vec::new();
        let mut cur_name = String::new();
        let mut cur_seq: Vec<u8> = Vec::new();
        let mut keep = false;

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
                keep = !excluded(&cur_name);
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
            total_ref_bp = total_ref_bp.checked_add(s.len()).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "total_ref_bp overflow")
            })?;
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

        let (ht, postings, total_postings, max_probe_len) =
            build_table(per_contig, Some(ht_bits), false)?;
        let per_contig2: Vec<_> = (0..n_contigs)
            .into_par_iter()
            .map(|tid| {
                let off = offs_ref[tid] as usize;
                let seq = &flat_ref[off..off + lens_ref[tid] as usize];
                extract_repeat_minimizers(seq, tid as u32, ht.as_slice())
            })
            .collect();
        let width = (total_ref_bp >= 10_000_000).then_some(HT2_BITS);
        let (ht2, postings2, total_postings2, max_probe_len2) =
            build_table(per_contig2, width, true)?;
        let ht2_bits = ht2.as_slice().len().ilog2();

        let _ = ref_flat.collapse_huge();
        ht.collapse_huge();
        ht2.collapse_huge();
        let _ = postings2.collapse_huge();
        let _ = postings.collapse_huge();
        let _ = contig_offs.lock();
        let _ = contig_lens.lock();
        let _ = ref_flat.lock();
        let _ = ht.lock();
        let _ = postings.lock();
        let _ = ht2.lock();
        let _ = postings2.lock();

        eprintln!(
            "[bmb-dv] built minimizer index ({n_contigs} contigs, {} primary, {:.3} Gbp, postings={total_postings}/{total_postings2}, max_probe={max_probe_len}/{max_probe_len2}) in {:.2} s",
            primary_tids.len(),
            total_ref_bp as f64 / 1e9,
            t0.elapsed().as_secs_f64()
        );

        let payload_digest = compute_payload_digest(
            &names,
            &contig_offs.as_slice()[..n_contigs * 8],
            &contig_lens.as_slice()[..n_contigs * 4],
            [
                &ref_flat.as_slice()[..total_ref_bp],
                ht.as_bytes(),
                &postings.as_slice()[..total_postings * 8],
                ht2.as_bytes(),
                &postings2.as_slice()[..total_postings2 * 8],
            ],
            ht2_bits,
            max_probe_len2,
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
            ht2,
            ht2_bits,
            max_probe_len2,
            total_postings2,
            postings2: GpuHostBuf::register(postings2),
        };
        if let Some(out_path) = cache_out {
            idx.save_cache(out_path)?;
        }
        Ok(idx)
    }

    /// Atomically write the versioned `BMBDVIX4` cache via a sibling temp file + rename.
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
            w.write_all(&self.ht2_bits.to_le_bytes())?;
            w.write_all(&self.max_probe_len2.to_le_bytes())?;
            w.write_all(&(self.total_postings2 as u64).to_le_bytes())?;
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
            w.write_all(self.ht2.as_bytes())?;
            w.write_all(&self.postings2.as_slice()[..self.total_postings2 * 8])?;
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

fn build_table(
    per_contig: Vec<Vec<(u64, u64)>>,
    width: Option<u32>,
    tier2: bool,
) -> io::Result<(DvSlotBuf, HostBuf, usize, u32)> {
    let bucket_shift = if tier2 { 56 } else { 34 };
    let max_occ = if tier2 { MAX_OCC2 } else { MAX_OCC };
    // 256-bucket parallel radix sort by k-mer.
    let mut bcnt = [0usize; 256];
    for v in &per_contig {
        for &(k, _) in v {
            bcnt[((k >> bucket_shift) & 0xFF) as usize] += 1;
        }
    }
    let mut buckets: Vec<Vec<(u64, u64)>> = bcnt.iter().map(|&c| Vec::with_capacity(c)).collect();
    for v in per_contig {
        for item in v {
            buckets[((item.0 >> bucket_shift) & 0xFF) as usize].push(item);
        }
    }
    buckets.par_iter_mut().for_each(|b| {
        if tier2 {
            // Give the rotated GPU scan a fixed posting order across platforms.
            b.sort_unstable();
        } else {
            b.sort_unstable_by_key(|&(k, _)| k);
        }
    });

    let (distinct, total_postings) = buckets
        .par_iter()
        .map(|bucket| {
            let mut keys = 0;
            let mut postings = 0;
            for group in bucket.chunk_by(|a, b| a.0 == b.0) {
                keys += 1;
                if (2..=max_occ as usize).contains(&group.len()) {
                    postings += group.len();
                }
            }
            (keys, postings)
        })
        .reduce(|| (0usize, 0usize), |(k, p), (l, q)| (k + l, p + q));
    let bits = width.unwrap_or_else(|| (2 * distinct).max(2).next_power_of_two().ilog2());
    let ht_size = 1usize << bits;
    let mask = ht_size - 1;
    let mut ht = DvSlotBuf::new(ht_size).map_err(|e| io::Error::other(e.to_string()))?;
    let slots = ht.as_mut_slice();
    let mut postings = HostBuf::new((total_postings * 8).max(8))?;
    let hits = postings.as_u64s_mut();
    let mut offset = 0;
    let mut max_probe_len = 0;

    for bucket in buckets {
        for group in bucket.chunk_by(|a, b| a.0 == b.0) {
            let key = group[0].0;
            let tag = if tier2 { (key >> 22).max(1) } else { key + 1 };
            let mut slot = mix64(key) as usize & mask;
            let mut probe = 1;
            while slots[slot].key_occ != 0 {
                if slots[slot].key_occ >> 22 == tag {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "ambiguous minimizer tag on probe path",
                    ));
                }
                if probe == MAX_GPU_PROBE_LEN {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "minimizer table exceeds GPU probe cap",
                    ));
                }
                slot = (slot + 1) & mask;
                probe += 1;
            }
            max_probe_len = max_probe_len.max(probe);
            let occ = group.len();
            let val = if occ == 1 {
                group[0].1
            } else if occ <= max_occ as usize {
                let start = offset;
                offset += occ;
                for (dst, &(_, hit)) in hits[start..offset].iter_mut().zip(group) {
                    *dst = hit;
                }
                start as u64
            } else {
                0
            };
            slots[slot] = DvSlot {
                key_occ: (tag << 22) | occ.min(0x3f_ffff) as u64,
                val,
            };
        }
    }
    debug_assert_eq!(offset, total_postings);
    Ok((ht, postings, total_postings, max_probe_len))
}

pub fn extract_contig_minimizers(seq: &[u8], tid: u32) -> Vec<(u64, u64)> {
    let mut out = Vec::with_capacity(seq.len() / 5 + 16);
    let mut last = None;
    visit_k21_windows(seq, |_, key, pos, strand| {
        if last != Some(pos) {
            out.push((key, pack_hit(tid, pos, strand)));
            last = Some(pos);
        }
    });
    out
}

fn pack_hit(tid: u32, pos: u32, strand: u8) -> u64 {
    (u64::from(tid) << 33) | (u64::from(pos) << 1) | u64::from(strand)
}

// One call per complete 31-base window, including repeated selections.
fn visit_k21_windows(seq: &[u8], mut visit: impl FnMut(usize, u64, u32, u8)) {
    let (mut fwd, mut rev) = (0u64, 0u64);
    let mut valid = 0usize;
    let mut buf_h = [0u64; W];
    let mut buf_k = [0u64; W];
    let mut buf_p = [0u32; W];
    let mut buf_s = [0u8; W];
    let (mut bpos, mut bcnt) = (0usize, 0usize);
    let mut midx: isize = -1;
    let mut mh = u64::MAX;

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
            visit(i, buf_k[mi], buf_p[mi], buf_s[mi]);
        }
        bpos = if bpos + 1 == W { 0 } else { bpos + 1 };
    }
}

fn hash128_k51(canonical: u128) -> u64 {
    mix64(canonical as u64 ^ mix64((canonical >> 64) as u64))
}

fn visit_k51_minimizers(seq: &[u8], mut visit: impl FnMut(u64, usize, u8)) {
    let (mut fwd, mut rev) = (0u128, 0u128);
    let mut window = [(0u64, 0usize, 0u8); W2];
    let mut valid = 0;
    let mut last = None;
    for (i, &base) in seq.iter().enumerate() {
        if base > 3 {
            valid = 0;
            continue;
        }
        fwd = ((fwd << 2) | u128::from(base)) & ((1u128 << 102) - 1);
        rev = (rev >> 2) | (u128::from(3 - base) << 100);
        valid += 1;
        if valid < K2 {
            continue;
        }
        let pos = i + 1 - K2;
        window[pos % W2] = (hash128_k51(fwd.min(rev)), pos, u8::from(fwd > rev));
        if valid >= K2 + W2 - 1 {
            let &(h, p, st) = window.iter().min_by_key(|&&(h, p, _)| (h, p)).unwrap();
            if Some(p) != last {
                visit(h, p, st);
                last = Some(p);
            }
        }
    }
}

pub(crate) fn k21_occ(ht: &[DvSlot], key: u64) -> u32 {
    let mask = ht.len() - 1;
    let mut i = mix64(key) as usize & mask;
    for _ in 0..MAX_GPU_PROBE_LEN {
        let ko = ht[i].key_occ;
        if ko >> 22 == key + 1 {
            return (ko & 0x3f_ffff) as u32;
        }
        if ko == 0 {
            break;
        }
        i = (i + 1) & mask;
    }
    0
}

fn extract_repeat_minimizers(seq: &[u8], tid: u32, ht: &[DvSlot]) -> Vec<(u64, u64)> {
    // Mark each 31-base window whose selected k21 has occ > 16. A 51-mer
    // qualifies iff at least one of its 21 *contained* windows has a set bit.
    // Shared overlapping windows need just one Tier-1 probe per change of key.
    let mut repeat = vec![0u64; seq.len().div_ceil(64) + 1];
    let mut prev = u64::MAX;
    let mut high = false;
    visit_k21_windows(seq, |end, key, _, _| {
        if key != prev {
            high = k21_occ(ht, key) > 16;
            prev = key;
        }
        if high {
            let p = end + 2 - K - W;
            repeat[p / 64] |= 1 << (p % 64);
        }
    });
    let mut hits = Vec::new();
    visit_k51_minimizers(seq, |h, pos, strand| {
        let word = pos / 64;
        let bits = u128::from(repeat[word]) | (u128::from(repeat[word + 1]) << 64);
        const WINDOW_COUNT: usize = K2 - (K + W - 1) + 1;
        if (bits >> (pos % 64)) & ((1 << WINDOW_COUNT) - 1) != 0 {
            hits.push((h, pack_hit(tid, pos as u32, strand)));
        }
    });
    hits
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
    fn k51_rolling_matches_independent_window_oracle() {
        // Fixed cross-language vector exercises all 38 high bits.
        assert_eq!(
            hash128_k51(0x3f_12345678_fedcba98_76543210),
            0x5a1da416c1aff78f
        );
        let mut seq: Vec<_> = (0..349).map(|i| (mix64(i) & 3) as u8).collect();
        seq[143] = 4;
        seq.extend_from_slice(&[0; 80]); // tied minima
        for bases in [
            seq.clone(),
            seq.iter()
                .rev()
                .map(|&b| if b < 4 { 3 - b } else { 4 })
                .collect(),
        ] {
            let mut want = Vec::new();
            for (start, window) in bases.windows(K2 + W2 - 1).enumerate() {
                if window.contains(&4) {
                    continue;
                }
                let seed = window
                    .windows(K2)
                    .enumerate()
                    .map(|(j, kmer)| {
                        let f = kmer.iter().fold(0u128, |v, &b| v * 4 + u128::from(b));
                        let r = kmer
                            .iter()
                            .rev()
                            .fold(0u128, |v, &b| v * 4 + u128::from(3 - b));
                        (hash128_k51(f.min(r)), start + j, u8::from(f > r))
                    })
                    .min()
                    .unwrap();
                if want.last() != Some(&seed) {
                    want.push(seed);
                }
            }
            let mut got = Vec::new();
            visit_k51_minimizers(&bases, |h, p, s| got.push((h, p, s)));
            assert_eq!(got, want);
        }
    }

    #[test]
    fn tier2_gate_matches_isolated_k51_predicate() {
        let seq: Vec<_> = (0..700).map(|i| (mix64(i) & 3) as u8).collect();
        let keys = extract_contig_minimizers(&seq, 2);
        let mut copies = keys.clone();
        for &(key, pos) in keys.iter().step_by(13) {
            copies.extend([(key, pos); 16]);
        }
        let (ht, _, _, _) = build_table(vec![copies], Some(10), false).unwrap();
        let mut want = Vec::new();
        visit_k51_minimizers(&seq, |h, pos, strand| {
            if extract_contig_minimizers(&seq[pos..pos + K2], 0)
                .iter()
                .any(|&(key, _)| k21_occ(ht.as_slice(), key) > 16)
            {
                want.push((h, pack_hit(2, pos as u32, strand)));
            }
        });
        assert!(!want.is_empty());
        assert_eq!(extract_repeat_minimizers(&seq, 2, ht.as_slice()), want);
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
        let bases =
            b"ACGTACGTACGTTAGCGATCGATCGTAGCTAGCTAGCATCGATCGTAGCTAGCTGATCGATCGATCGATCGTACGTA";
        let fa_text = format!(
            ">chr20\n{}\n>chr1\n{}\n>chr1_KI270762v1_alt\n{}\n",
            std::str::from_utf8(bases).unwrap().repeat(20),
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

        assert!(loaded.total_postings2 > 0);
        assert_eq!(loaded.ht2.as_slice(), idx.ht2.as_slice());
        assert_eq!(loaded.postings2.as_u64s(), idx.postings2.as_u64s());
        assert_eq!(loaded.ht2_bits, idx.ht2_bits);
        assert_eq!(loaded.max_probe_len2, idx.max_probe_len2);
        assert!(fs::metadata(&cache).unwrap().len() < 4 << 20);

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
        for offset in [120, orig.len() - idx.total_postings2 * 8 - 1] {
            let mut damaged = orig.clone();
            damaged[offset] ^= 1;
            fs::write(&cache, damaged).unwrap();
            assert!(MinimizerIndex::load_cache(&cache, Some(&digest)).is_err());
        }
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
