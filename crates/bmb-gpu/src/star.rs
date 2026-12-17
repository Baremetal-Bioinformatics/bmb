//! Batched STAR maximal mappable prefix (MMP) queries for one wave.

use crate::GpuError;

/// Borrowed slices of a STAR index. Large slices should point into their
/// existing `HostBuf` allocations. The GPU reads them in place.
#[derive(Debug, Clone, Copy)]
pub struct StarIndexGpuView<'a> {
    /// Genome bytes including the leading and trailing 200-byte guards.
    pub genome: &'a [u8],
    /// Genome length excluding guards and spare capacity.
    pub n_genome: u64,
    /// Active packed SA bytes, starting at entry zero even for a tail-aligned SA.
    pub sa_data: &'a [u8],
    pub sa_word_bits: u64,
    pub sa_bit_mask: u64,
    pub n_sa: u64,
    /// Active packed SAindex bytes, whose slice length is the ABI byte length.
    pub sai_data: &'a [u8],
    pub sai_word_bits: u64,
    pub sai_bit_mask: u64,
    pub sai_nbases: u64,
    pub sai_start: &'a [u64],
    /// Clears the SAindex N bit, like STAR's `SAiMarkNmask`.
    pub sai_n_mask: u64,
    pub g_strand_bit: u8,
    /// Clears the SA strand bit, like STAR's `GstrandMask`.
    pub g_strand_mask: u64,
    pub seed_multimap_nmax: u64,
}

/// One seed search within the flat `Read1[0]` byte buffer.
#[repr(C)]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct StarSeedQuery {
    /// Byte offset of the read.
    pub read_offset: u64,
    /// First base to compare within the read, in either direction.
    pub piece_start: u16,
    pub piece_len: u16,
    /// Seed schedule stride. MMP starts at the already scheduled `piece_start`.
    pub l_start: u16,
    /// 1 walks forward. 0 walks left and reverse complements.
    pub dir_r: u8,
}

/// STAR's inclusive SA interval and maximal match length.
/// Junction indexes can yield reversed bounds, with unsigned wrapping
/// multiplicity as used by STAR.
#[repr(C)]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct StarSeedHit {
    pub sa_start: u64,
    pub sa_end: u64,
    pub max_len: u16,
    /// 1 when the interval exceeds `seed_multimap_nmax`.
    pub mult_overflow: u8,
}

const _: () = {
    assert!(std::mem::size_of::<StarSeedQuery>() == 16);
    assert!(std::mem::offset_of!(StarSeedQuery, dir_r) == 14);
    assert!(std::mem::size_of::<StarSeedHit>() == 24);
    assert!(std::mem::offset_of!(StarSeedHit, mult_overflow) == 18);
};

/// Run one wave and wait before returning. Outputs follow query order, and the
/// return value is the kernel time in milliseconds. The read buffer contains
/// the original STAR numeric base codes, one byte per base, with A/C/G/T pieces.
/// The caller schedules successive waves using the returned match lengths.
///
/// Returns `GpuError::Unavailable` without a GPU backend or on a CUDA
/// device that cannot access pageable host memory. Discard the batch on error.
pub fn star_seed_search_batch(
    index: &StarIndexGpuView<'_>,
    reads: &[u8],
    queries: &[StarSeedQuery],
    out: &mut [StarSeedHit],
) -> Result<f32, GpuError> {
    #[cfg(any(feature = "cuda", feature = "metal"))]
    {
        gpu::search_batch(index, reads, queries, out)
    }
    #[cfg(not(any(feature = "cuda", feature = "metal")))]
    {
        let _ = (index, reads, queries, out);
        Err(GpuError::Unavailable)
    }
}

#[cfg(any(feature = "cuda", feature = "metal"))]
mod gpu {
    use std::ffi::{c_int, c_void};

    use crate::backend::{Pending, seed_stream};
    use crate::{GpuError, diag_gpu_error};

    use super::{StarIndexGpuView, StarSeedHit, StarSeedQuery};

    const GENOME_GUARD: u64 = 200;
    const INVALID_SA_START: u64 = u64::MAX;

    #[repr(C)]
    struct Index {
        genome: *const u8,
        sa_data: *const u8,
        sai_data: *const u8,
        sai_start: *const u64,
        n_genome: u64,
        n_sa: u64,
        sa_word_bits: u64,
        sa_bit_mask: u64,
        sai_word_bits: u64,
        sai_bit_mask: u64,
        sai_nbases: u64,
        sai_n_mask: u64,
        sai_length_byte: usize,
        g_strand_bit: u64,
        g_strand_mask: u64,
        seed_multimap_nmax: u64,
    }

    unsafe extern "C" {
        fn bmb_star_seed_search_launch(
            stream: *mut c_void,
            index: *const Index,
            reads: *const u8,
            reads_len: usize,
            queries: *const StarSeedQuery,
            n: u32,
            out: *mut StarSeedHit,
            ticket: *mut *mut c_void,
        ) -> c_int;
    }

    fn packed_fits(entries: u64, bits: u64, byte_len: usize) -> bool {
        entries == 0
            || (entries - 1)
                .checked_mul(bits)
                .is_some_and(|last_bit| last_bit / 8 + 8 <= byte_len as u64)
    }

    fn validate(index: &StarIndexGpuView<'_>) -> Result<(), GpuError> {
        if index.n_genome == 0
            || index.n_genome > (index.genome.len() as u64).saturating_sub(2 * GENOME_GUARD)
        {
            return Err(GpuError::InvalidInput(
                "STAR genome or guards are truncated",
            ));
        }
        let strand = u64::from(index.g_strand_bit);
        // PackedArray uses an unaligned 64-bit load with up to seven shift bits.
        if strand + 3 > 57
            || index.sa_word_bits != strand + 1
            || index.sai_word_bits != strand + 3
            || index.sa_bit_mask != (1u64 << index.sa_word_bits) - 1
            || index.sai_bit_mask != (1u64 << index.sai_word_bits) - 1
            || index.g_strand_mask != !(1u64 << strand)
            || index.sai_n_mask != !(1u64 << (strand + 1))
        {
            return Err(GpuError::InvalidInput("invalid STAR packed index layout"));
        }
        if index.n_sa == 0 || !packed_fits(index.n_sa, index.sa_word_bits, index.sa_data.len()) {
            return Err(GpuError::InvalidInput(
                "STAR suffix array is empty or truncated",
            ));
        }
        if index.sai_nbases > 31
            || index.sai_start.len() != index.sai_nbases as usize + 1
            || index.sai_start[0] != 0
        {
            return Err(GpuError::InvalidInput("invalid STAR SAindex prefix levels"));
        }
        let mut entries = 0;
        for level in 1..=index.sai_nbases {
            entries += 1u64 << (2 * level);
            if index.sai_start[level as usize] != entries {
                return Err(GpuError::InvalidInput("invalid STAR SAindex prefix offset"));
            }
        }
        if !packed_fits(entries, index.sai_word_bits, index.sai_data.len()) {
            return Err(GpuError::InvalidInput("STAR SAindex is truncated"));
        }
        Ok(())
    }

    pub(super) fn search_batch(
        index: &StarIndexGpuView<'_>,
        reads: &[u8],
        queries: &[StarSeedQuery],
        out: &mut [StarSeedHit],
    ) -> Result<f32, GpuError> {
        if out.len() != queries.len() {
            return Err(GpuError::InvalidInput(
                "one STAR hit slot is required per query",
            ));
        }
        if queries.is_empty() {
            return Ok(0.0);
        }
        let n = u32::try_from(queries.len())
            .map_err(|_| GpuError::InvalidInput("too many STAR seed queries"))?;
        validate(index)?;
        let raw = Index {
            genome: index.genome.as_ptr(),
            sa_data: index.sa_data.as_ptr(),
            sai_data: index.sai_data.as_ptr(),
            sai_start: index.sai_start.as_ptr(),
            n_genome: index.n_genome,
            n_sa: index.n_sa,
            sa_word_bits: index.sa_word_bits,
            sa_bit_mask: index.sa_bit_mask,
            sai_word_bits: index.sai_word_bits,
            sai_bit_mask: index.sai_bit_mask,
            sai_nbases: index.sai_nbases,
            sai_n_mask: index.sai_n_mask,
            sai_length_byte: index.sai_data.len(),
            g_strand_bit: u64::from(index.g_strand_bit),
            g_strand_mask: index.g_strand_mask,
            seed_multimap_nmax: index.seed_multimap_nmax,
        };

        let stream = seed_stream()?;
        // The index extents were checked above. The kernel bounds-checks the
        // query read ranges and the SA coordinates reached via packed entries.
        // The shim copies raw at launch. All borrowed storage stays live
        // until wait finishes, including when the launch or wait fails.
        let elapsed = Pending::launched(|ticket| unsafe {
            bmb_star_seed_search_launch(
                stream.as_raw(),
                &raw,
                reads.as_ptr(),
                reads.len(),
                queries.as_ptr(),
                n,
                out.as_mut_ptr(),
                ticket,
            )
        })
        .and_then(Pending::wait)
        .inspect_err(|e| diag_gpu_error("STAR seed search", e))?;

        if let Some(hit) = out.iter().find(|hit| hit.sa_start == INVALID_SA_START) {
            // Invalid hits carry the shim's Invalid discriminant in sa_end.
            let reason = match hit.sa_end {
                1 => "STAR seed query has an invalid direction or read range",
                2 => "STAR seed query prefix contains a non-ACGT base",
                3 => "STAR seed query has no indexed prefix",
                4 => "STAR seed query reached a suffix-array rank out of bounds",
                5 => "STAR seed query reached a suffix outside the guarded genome",
                _ => "STAR seed query failed device validation",
            };
            return Err(GpuError::InvalidInput(reason));
        }
        Ok(elapsed.as_secs_f32() * 1e3)
    }
}

#[cfg(all(test, any(all(feature = "cuda", not(feature = "hip")), feature = "metal")))]
mod tests {
    use super::*;

    #[test]
    fn star_seed_preserves_reversed_in_bounds_ranks() {
        // These kernels read host memory in place, so the aligner never calls
        // them on a discrete GPU, where that access is a fault.
        if !crate::device_info(0).unwrap().pageable_memory_access {
            return;
        }
        let mut genome = [5; 406];
        genome[200..206].copy_from_slice(&[0, 1, 5, 0, 5, 5]);
        // Two five-bit SA entries at genome offsets 0 (AC) and 3 (A + spacer).
        let sa_data = (3u64 << 5).to_le_bytes();
        let mut sai_data = [0; 24];
        // Seven bits per SAi word. The two-base AA and AC entries both
        // start at rank 1, as in STAR's all-A junction insertion edge case.
        sai_data[..8].copy_from_slice(&((1u64 << 28) | ((1 | 32) << 35)).to_le_bytes());
        let index = StarIndexGpuView {
            genome: &genome,
            n_genome: 6,
            sa_data: &sa_data,
            sa_word_bits: 5,
            sa_bit_mask: 31,
            n_sa: 2,
            sai_data: &sai_data,
            sai_word_bits: 7,
            sai_bit_mask: 127,
            sai_nbases: 2,
            sai_start: &[0, 4, 20],
            sai_n_mask: !32,
            g_strand_bit: 4,
            g_strand_mask: !16,
            seed_multimap_nmax: 0,
        };
        let queries = [StarSeedQuery {
            piece_len: 3,
            dir_r: 1,
            ..StarSeedQuery::default()
        }];
        let mut hits = [StarSeedHit::default()];
        // On the heap: Metal cannot wrap the read-only pages of a constant.
        let reads = vec![0; 3];
        star_seed_search_batch(&index, &reads, &queries, &mut hits).unwrap();
        assert_eq!(
            hits[0],
            StarSeedHit {
                sa_start: 1,
                sa_end: 0,
                max_len: 2,
                mult_overflow: 0,
            }
        );

        // Queries the kernel must refuse, with the reason the caller reports,
        // and the empty piece STAR maps to the whole suffix array.
        let refused = |query: StarSeedQuery, reads: &[u8], why: &str| {
            let mut hits = [StarSeedHit::default()];
            let err = star_seed_search_batch(&index, reads, &[query], &mut hits).unwrap_err();
            assert!(err.to_string().contains(why), "{err} should mention {why:?}");
        };
        refused(StarSeedQuery { piece_len: 4, ..queries[0] }, &reads, "read range");
        refused(StarSeedQuery { dir_r: 2, ..queries[0] }, &reads, "direction");
        refused(StarSeedQuery { dir_r: 0, ..queries[0] }, &reads, "read range");
        refused(queries[0], &Vec::from([0, 4, 0]), "non-ACGT");
        let empty = StarSeedQuery { piece_len: 0, ..queries[0] };
        star_seed_search_batch(&index, &reads, &[empty], &mut hits).unwrap();
        assert_eq!((hits[0].sa_start, hits[0].sa_end, hits[0].max_len), (0, 1, 0));
        assert_eq!(star_seed_search_batch(&index, &reads, &[], &mut []).unwrap(), 0.0);
    }
}
