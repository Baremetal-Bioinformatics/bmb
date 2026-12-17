//! Exact STAR 2.7.11b `PackedArray` bit-packing backed by `bmb_mem::HostBuf`.
//!
//! Matches `PackedArray.h` L24–32 and `PackedArray.cpp` L8–35 byte-for-byte.
//! Each entry is an unsigned `word_length`-bit integer stored little-endian
//! without byte alignment between entries. `HostBuf` gives 2 MiB huge-page
//! alignment so `SA` and `SAindex` can be read in place by both CPU and GPU.

use std::io;

use bmb_mem::HostBuf;

/// Bit-packed array of unsigned `word_length`-bit integers (`word_length <= 57`).
///
/// Supports STAR's tail-aligned `SApass2` layout via `start_offset`, allowing in-place
/// linear merges from the tail of the `HostBuf` toward the front without allocating a
/// second 25 GB suffix array during two-pass SJDB insertion.
pub struct PackedArray {
    buf: HostBuf,
    start_offset: usize,
    word_length: u64,
    bit_rec_mask: u64,
    length: u64,
    length_byte: usize,
}

impl PackedArray {
    /// Compute STAR's exact byte size for `length` elements of `word_length` bits.
    /// `PackedArray.cpp` L13: `(length - 1) * wordLength / 8 + sizeof(uint)`.
    pub fn byte_len(word_length: u64, length: u64) -> usize {
        if length == 0 {
            return 0;
        }
        (((length - 1) * word_length) / 8 + 8) as usize
    }

    /// Allocate a zero-initialized `PackedArray` backed by `HostBuf`.
    pub fn allocate(word_length: u64, length: u64) -> io::Result<Self> {
        Self::allocate_tail_aligned(word_length, length, length)
    }

    /// Allocate a `PackedArray` with `capacity_entries >= length` capacity, placing the active
    /// `length` entries at the tail of the `HostBuf` so subsequent SJDB insertion merges can
    /// stream from `start_offset` down toward offset `0` in-place (`Genome_genomeLoad.cpp` L253–284).
    pub fn allocate_tail_aligned(
        word_length: u64,
        length: u64,
        capacity_entries: u64,
    ) -> io::Result<Self> {
        assert!(
            (1..=57).contains(&word_length),
            "PackedArray word_length must be in 1..=57, got {word_length}"
        );
        let length_byte = Self::byte_len(word_length, length);
        let (total_bytes, start_offset) = if capacity_entries > length {
            // Extra 128 bytes guarantees strictly disjoint read/write windows across
            // both Pass-1 (startup GTF) and Pass-2 (2-pass SJ.out.tab) in-place merges.
            let cap_bytes = Self::byte_len(word_length, capacity_entries) + 128;
            let start = cap_bytes - length_byte - 8;
            (cap_bytes, start)
        } else {
            (length_byte.max(8), 0)
        };
        let mut buf = HostBuf::new(total_bytes)?;
        // Ensure trailing 8 bytes are zeroed (PackedArray.cpp L33); HostBuf is anonymous mmap (zeroed).
        if length_byte >= 8 {
            buf.as_mut_slice()[start_offset + length_byte - 8..start_offset + length_byte].fill(0);
        }
        let word_comp_length = 64 - word_length;
        let bit_rec_mask = u64::MAX >> word_comp_length;
        Ok(Self {
            buf,
            start_offset,
            word_length,
            bit_rec_mask,
            length,
            length_byte,
        })
    }

    /// Wrap an existing `HostBuf` containing packed bytes of exact length `byte_len(word_length, length)`.
    pub fn from_host_buf(buf: HostBuf, word_length: u64, length: u64) -> Self {
        assert!(
            (1..=57).contains(&word_length),
            "PackedArray word_length must be in 1..=57, got {word_length}"
        );
        let length_byte = Self::byte_len(word_length, length);
        assert!(
            buf.len() >= length_byte,
            "HostBuf len {} < PackedArray length_byte {}",
            buf.len(),
            length_byte
        );
        let word_comp_length = 64 - word_length;
        let bit_rec_mask = u64::MAX >> word_comp_length;
        Self {
            buf,
            start_offset: 0,
            word_length,
            bit_rec_mask,
            length,
            length_byte,
        }
    }

    #[inline]
    pub fn len(&self) -> u64 {
        self.length
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.length == 0
    }

    #[inline]
    pub fn word_length(&self) -> u64 {
        self.word_length
    }

    #[inline]
    pub fn bit_rec_mask(&self) -> u64 {
        self.bit_rec_mask
    }

    #[inline]
    pub fn length_byte(&self) -> usize {
        self.length_byte
    }

    /// Byte offset inside the underlying `HostBuf` where element `0` begins.
    #[inline]
    pub fn start_offset(&self) -> usize {
        self.start_offset
    }

    #[inline]
    pub fn as_bytes(&self) -> &[u8] {
        &self.buf.as_slice()[self.start_offset..self.start_offset + self.length_byte]
    }

    #[inline]
    pub fn as_bytes_mut(&mut self) -> &mut [u8] {
        &mut self.buf.as_mut_slice()[self.start_offset..self.start_offset + self.length_byte]
    }

    #[inline]
    pub fn host_buf(&self) -> &HostBuf {
        &self.buf
    }

    /// Raw mutable access to the full underlying `HostBuf` (for in-place tail-aligned merges).
    #[inline]
    pub fn raw_buf_mut(&mut self) -> &mut [u8] {
        self.buf.as_mut_slice()
    }

    /// Rebind the active view after an in-place merge inside `raw_buf_mut()`.
    pub fn rebind_in_place(&mut self, new_start_offset: usize, new_length: u64) {
        let new_length_byte = Self::byte_len(self.word_length, new_length);
        assert!(
            new_start_offset + new_length_byte <= self.buf.len(),
            "rebind_in_place out of HostBuf bounds: {} + {} > {}",
            new_start_offset,
            new_length_byte,
            self.buf.len()
        );
        self.start_offset = new_start_offset;
        self.length = new_length;
        self.length_byte = new_length_byte;
    }

    /// Read element `ii` from `slice` at byte offset `start_offset`.
    #[inline]
    pub fn get_at(
        slice: &[u8],
        start_offset: usize,
        word_length: u64,
        bit_rec_mask: u64,
        ii: u64,
    ) -> u64 {
        let b = ii * word_length;
        let byte_idx = start_offset + (b / 8) as usize;
        let shift = (b % 8) as u32;
        let word = u64::from_le_bytes(slice[byte_idx..byte_idx + 8].try_into().unwrap());
        (word >> shift) & bit_rec_mask
    }

    /// Write element `jj = x` into `slice` at byte offset `start_offset`.
    #[inline]
    pub fn set_at(
        slice: &mut [u8],
        start_offset: usize,
        word_length: u64,
        bit_rec_mask: u64,
        jj: u64,
        x: u64,
    ) {
        let b = jj * word_length;
        let byte_idx = start_offset + (b / 8) as usize;
        let shift = (b % 8) as u32;
        let dst = &mut slice[byte_idx..byte_idx + 8];
        let mut word = u64::from_le_bytes(dst.try_into().unwrap());
        word = (word & !(bit_rec_mask << shift)) | ((x & bit_rec_mask) << shift);
        dst.copy_from_slice(&word.to_le_bytes());
    }

    /// Read element `ii` (`PackedArray.h` L24–32).
    #[inline]
    pub fn get(&self, ii: u64) -> u64 {
        debug_assert!(
            ii < self.length,
            "PackedArray index {ii} >= {}",
            self.length
        );
        Self::get_at(
            self.buf.as_slice(),
            self.start_offset,
            self.word_length,
            self.bit_rec_mask,
            ii,
        )
    }

    /// Write element `jj = x` (`PackedArray.cpp` L17–25).
    #[inline]
    pub fn set(&mut self, jj: u64, x: u64) {
        debug_assert!(
            jj < self.length,
            "PackedArray index {jj} >= {}",
            self.length
        );
        Self::set_at(
            self.buf.as_mut_slice(),
            self.start_offset,
            self.word_length,
            self.bit_rec_mask,
            jj,
            x,
        );
    }
}

impl PackedArray {
    /// Start packing `len` entries that will replace this array's entries from `start`.
    pub fn packed_run(&self, start: u64, len: u64) -> PackedRun {
        PackedRun {
            start,
            len: 0,
            word_length: self.word_length,
            bit_rec_mask: self.bit_rec_mask,
            bytes: Vec::with_capacity(Self::byte_len(self.word_length, len) + 8),
            word: 0,
            used: (start * self.word_length % 8) as u32,
        }
    }

    /// Replace the entries a finished run covers, keeping neighbours that share its end bytes.
    pub fn copy_packed(&mut self, run: &PackedRun) {
        if run.len == 0 {
            return;
        }
        assert!(run.word_length == self.word_length && run.start + run.len <= self.length);
        let first_bit = run.start * self.word_length;
        let end_bit = first_bit + run.len * self.word_length;
        let first = (first_bit / 8) as usize;
        let dst = &mut self.as_bytes_mut()[first..end_bit.div_ceil(8) as usize];
        let below = (1u8 << (first_bit % 8)) - 1;
        let above = if end_bit.is_multiple_of(8) { 0 } else { u8::MAX << (end_bit % 8) };
        let (head, tail) = (dst[0] & below, dst[dst.len() - 1] & above);
        let n = dst.len();
        dst.copy_from_slice(&run.bytes[..n]);
        dst[0] |= head;
        dst[n - 1] |= tail;
    }
}

/// Consecutive entries packed apart from their array, so that tasks can write side by side.
pub struct PackedRun {
    start: u64,
    len: u64,
    word_length: u64,
    bit_rec_mask: u64,
    bytes: Vec<u8>,
    word: u64,
    used: u32,
}

impl PackedRun {
    /// Append `x`, `times` times.
    #[inline]
    pub fn push(&mut self, x: u64, times: u64) {
        let x = x & self.bit_rec_mask;
        self.len += times;
        for _ in 0..times {
            self.word |= x << self.used;
            let total = self.used + self.word_length as u32;
            if total >= 64 {
                self.bytes.extend_from_slice(&self.word.to_le_bytes());
                // `used` is at least 7 here, because an entry has at most 57 bits.
                self.word = x >> (64 - self.used);
            }
            self.used = total % 64;
        }
    }

    pub fn finish(mut self) -> Self {
        self.bytes.extend_from_slice(&self.word.to_le_bytes());
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip_33_and_35_bit_entries() {
        for word_len in [33u64, 35u64, 38u64] {
            let n = 1000u64;
            let mut pa = PackedArray::allocate(word_len, n).unwrap();
            let mask = (1u64 << word_len) - 1;
            for i in 0..n {
                let val = (i.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0xDEAD_BEEF) & mask;
                pa.set(i, val);
            }
            for i in 0..n {
                let expected = (i.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0xDEAD_BEEF) & mask;
                assert_eq!(pa.get(i), expected, "word_len={word_len} i={i}");
            }
        }
    }

    #[test]
    fn star_full_exact_byte_sizes() {
        // Verified against star_full in docs/spec/star.md §2.5 & §2.6
        assert_eq!(PackedArray::byte_len(33, 6_146_003_510), 25_352_264_482);
        assert_eq!(PackedArray::byte_len(35, 357_913_940), 1_565_873_491);
    }
}
