// Appending a fixed number of zero bytes is linear over GF(2). Build
// its action on the 32 basis vectors once, then combine four byte lookups.
#[cfg(any(test, all(target_arch = "aarch64", target_endian = "little")))]
const STRIPE: usize = 4096;

#[cfg(any(test, all(target_arch = "aarch64", target_endian = "little")))]
fn append_zeros(c: u32) -> u32 {
    static SHIFT: [[u32; 256]; 4] = {
        let mut table = [[0u32; 256]; 4];
        // The image of bit 31 is the image of bit zero after 31
        // fewer shifts. One more shift gives the next lower bit.
        let mut x = 1u32;
        let mut n = 0;
        while n < STRIPE * 8 {
            x = if x & 1 == 0 { x >> 1 } else { (x >> 1) ^ 0xedb8_8320 };
            n += 1;
            let bit = STRIPE * 8 - n;
            if bit < 32 {
                let mut i = 0;
                while i < 256 {
                    if i & (1 << (bit % 8)) != 0 {
                        table[bit / 8][i] ^= x;
                    }
                    i += 1;
                }
            }
        }
        table
    };
    let [a, b, d, e] = c.to_le_bytes();
    SHIFT[0][a as usize] ^ SHIFT[1][b as usize] ^ SHIFT[2][d as usize] ^ SHIFT[3][e as usize]
}

/// gzip CRC-32 (reflected 0xEDB88320) with ARMv8 CRC32 or x86-64 PCLMULQDQ.
///
/// `state` is the running register as in `bmb_io::crc32::Crc32`: the
/// caller starts from `!0` and inverts at the end. Returns `None` when the
/// CPU lacks a supported instruction set; the caller then uses its
/// portable table code, which gives the same value.
pub fn crc32_update(state: u32, data: &[u8]) -> Option<u32> {
    #[cfg(all(target_arch = "aarch64", target_endian = "little"))]
    if std::arch::is_aarch64_feature_detected!("crc") {
        // SAFETY: the CRC extension was detected above; the kernel only
        // calls CRC32 intrinsics on values read through checked slices.
        return Some(unsafe { crc32_arm(state, data) });
    }
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("pclmulqdq")
        && std::arch::is_x86_feature_detected!("sse4.1")
    {
        // SAFETY: both target features were detected above.
        return Some(unsafe { crc32_x86(state, data) });
    }
    let _ = (state, data);
    None
}

#[cfg(all(target_arch = "aarch64", target_endian = "little"))]
#[target_feature(enable = "crc")]
fn crc32_arm(mut c: u32, data: &[u8]) -> u32 {
    use core::arch::aarch64::{__crc32b, __crc32d};
    // Four independent CRC chains hide the instruction latency on long
    // decoded chunks. Only the first inherits the incoming register.
    let (groups, data) = data.as_chunks::<{ 4 * STRIPE }>();
    for group in groups {
        let stripes = group.as_chunks::<STRIPE>().0;
        let (mut cb, mut cd, mut ce) = (0, 0, 0);
        for i in (0..STRIPE).step_by(8) {
            c = __crc32d(c, u64::from_le_bytes(stripes[0][i..i + 8].try_into().unwrap()));
            cb = __crc32d(cb, u64::from_le_bytes(stripes[1][i..i + 8].try_into().unwrap()));
            cd = __crc32d(cd, u64::from_le_bytes(stripes[2][i..i + 8].try_into().unwrap()));
            ce = __crc32d(ce, u64::from_le_bytes(stripes[3][i..i + 8].try_into().unwrap()));
        }
        c = append_zeros(append_zeros(append_zeros(c) ^ cb) ^ cd) ^ ce;
    }
    let (words, rest) = data.as_chunks::<8>();
    for w in words {
        c = __crc32d(c, u64::from_le_bytes(*w));
    }
    for &b in rest {
        c = __crc32b(c, b);
    }
    c
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "pclmulqdq,sse4.1")]
fn crc32_x86(mut c: u32, data: &[u8]) -> u32 {
    use core::arch::x86_64::*;

    #[target_feature(enable = "pclmulqdq,sse4.1")]
    fn fold(a: __m128i, k: __m128i, next: __m128i) -> __m128i {
        let lo = _mm_clmulepi64_si128::<0x00>(a, k);
        let hi = _mm_clmulepi64_si128::<0x11>(a, k);
        _mm_xor_si128(next, _mm_xor_si128(lo, hi))
    }

    fn load(block: &[u8; 16]) -> __m128i {
        // SAFETY: SSE2 is baseline on x86-64 and the array covers the full load.
        unsafe { _mm_loadu_si128(block.as_ptr().cast()) }
    }

    // Use the same byte reduction for short inputs and the final partial block.
    static BYTE: [u32; 256] = {
        let mut t = [0; 256];
        let mut i = 0;
        while i < 256 {
            let mut x = i as u32;
            let mut j = 0;
            while j < 8 {
                x = if x & 1 == 0 { x >> 1 } else { (x >> 1) ^ 0xedb8_8320 };
                j += 1;
            }
            t[i] = x;
            i += 1;
        }
        t
    };

    let (blocks, tail) = data.as_chunks::<16>();
    if let Some((first, rest)) = blocks.split_first() {
        // Reflected IEEE folding factors for advancing by 128 or 512 bits.
        // The low half must travel 64 bits farther than the high half.
        let one = _mm_set_epi64x(0xccaa009e, 0x1751997d0);
        let four = _mm_set_epi64x(0x1c6e41596, 0x154442bd4);
        let mut a = _mm_xor_si128(load(first), _mm_cvtsi32_si128(c as i32));
        let mut remaining = rest;
        if let [b, d, e, more @ ..] = rest {
            let (mut b, mut d, mut e) = (load(b), load(d), load(e));
            let (groups, leftover) = more.as_chunks::<4>();
            for group in groups {
                a = fold(a, four, load(&group[0]));
                b = fold(b, four, load(&group[1]));
                d = fold(d, four, load(&group[2]));
                e = fold(e, four, load(&group[3]));
            }
            a = fold(fold(fold(a, one, b), one, d), one, e);
            remaining = leftover;
        }
        for block in remaining {
            a = fold(a, one, load(block));
        }

        // Fold 128 -> 64 -> 32 bits, then Barrett reduction using the
        // reflected reciprocal and full IEEE polynomial (including x^32).
        a = _mm_xor_si128(_mm_srli_si128::<8>(a), _mm_clmulepi64_si128::<0x10>(a, one));
        let mask = _mm_cvtsi32_si128(-1);
        let k = _mm_cvtsi64_si128(0x163cd6124);
        a = _mm_xor_si128(_mm_srli_si128::<4>(a),
            _mm_clmulepi64_si128::<0>(_mm_and_si128(a, mask), k));
        let p = _mm_set_epi64x(0x1db710641, 0x1f7011641);
        let q = _mm_clmulepi64_si128::<0>(_mm_and_si128(a, mask), p);
        let r = _mm_clmulepi64_si128::<0x10>(_mm_and_si128(q, mask), p);
        c = _mm_extract_epi32::<1>(_mm_xor_si128(a, r)) as u32;
    }
    for &byte in tail {
        c = (c >> 8) ^ BYTE[(c as u8 ^ byte) as usize];
    }
    c
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Bitwise reference.
    fn portable(mut c: u32, data: &[u8]) -> u32 {
        for &b in data {
            c ^= b as u32;
            for _ in 0..8 {
                c = if c & 1 != 0 {
                    0xEDB8_8320 ^ (c >> 1)
                } else {
                    c >> 1
                };
            }
        }
        c
    }

    #[test]
    fn stripe_shift_and_streaming_boundaries() {
        let data: Vec<_> = (0..8 * STRIPE + 17).map(|i| (i ^ (i >> 9)) as u8).collect();
        for c in [1, 0x1234_5678, u32::MAX] {
            assert_eq!(append_zeros(c), portable(c, &[0; STRIPE]));
            for n in [4 * STRIPE - 1, 4 * STRIPE, 4 * STRIPE + 1, data.len()] {
                if let Some(actual) = crc32_update(c, &data[..n]) {
                    assert_eq!(actual, portable(c, &data[..n]));
                }
            }
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn x86_folding_boundaries() {
        if !std::arch::is_x86_feature_detected!("pclmulqdq")
            || !std::arch::is_x86_feature_detected!("sse4.1")
        {
            assert_eq!(crc32_update(1, &[0; 128]), None);
            return;
        }
        let data: Vec<_> = (0..16384u32)
            .map(|i| (i.wrapping_mul(0x9e37_79b9) >> 17) as u8)
            .collect();
        for n in (0..=512).chain([4095, 4096, 8193, 16367]) {
            for offset in 0..16 {
                let bytes = &data[offset..offset + n];
                let init = (n as u32).wrapping_mul(0xdead_beef) ^ (offset as u32 + 1);
                let whole = crc32_update(init, bytes).unwrap();
                assert_eq!(whole, portable(init, bytes), "length {n}, offset {offset}");
                let streamed = bytes.chunks(113).fold(init, |c, part| crc32_update(c, part).unwrap());
                assert_eq!(streamed, whole);
            }
        }
    }

    #[test]
    fn matches_portable() {
        let data: Vec<u8> = (0..5000u32)
            .map(|i| (i.wrapping_mul(2_654_435_761) >> 13) as u8)
            .collect();
        for (start, end) in [(0, 0), (0, 1), (3, 10), (1, 4096), (0, 5000), (7, 4999)] {
            let d = &data[start..end];
            for init in [!0u32, 0, 0x1234_5678] {
                if let Some(c) = crc32_update(init, d) {
                    assert_eq!(c, portable(init, d), "{start}..{end}");
                }
            }
        }
        assert_eq!(
            crc32_update(!0, b"123456789")
                .map(|c| !c)
                .unwrap_or(0xCBF4_3926),
            0xCBF4_3926
        );
    }
}
