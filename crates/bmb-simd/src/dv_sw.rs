//! Banded Smith-Waterman DP kernels for `bmb-dv` (Pass 1 Stage C CIGAR alignment
//! and Pass 2 haplotype local realigner) with runtime-dispatched x86-64 AVX2
//! acceleration.
//!
//! All dispatched kernels are bit-exact with their portable counterparts: every
//! score, tie-break, and traceback byte matches identically.

/// Pass 1 Stage C narrow half-band width (`±18`).
pub const CIGAR_BAND_NARROW: i32 = 18;
/// Pass 1 Stage C narrow total band width (`2 * 18 + 1 = 37`).
pub const CIGAR_BW_NARROW: usize = 37;
/// Pass 1 Stage C narrow band width plus sentinel slot (`38`).
pub const CIGAR_BWP1_NARROW: usize = 38;

/// Pass 1 Stage C wide half-band width (`±64`).
pub const CIGAR_BAND_WIDE: i32 = 64;
/// Pass 1 Stage C wide total band width (`2 * 64 + 1 = 129`).
pub const CIGAR_BW_WIDE: usize = 129;
/// Pass 1 Stage C wide band width plus sentinel slot (`130`).
pub const CIGAR_BWP1_WIDE: usize = 130;

/// Pass 1 Stage C sentinel score for unreachable gap states (`-15_000`).
pub const CIGAR_NEG: i16 = -15_000;
/// Maximum read length supported by `cigar_dp_banded_*` without `i16` overflow
/// or collision with `CIGAR_NEG`.
///
/// Proof: match `+1` gives `M <= q.len() <= 4096` and transformed `D` satisfies
/// `m_cur - 7 + d <= 4096 + 121 = 4217 << i16::MAX`. On the low end, every
/// reachable cell has `M >= -9`, so valid gap chains stay `>= -16 - q.len() >=
/// -4112 >> CIGAR_NEG`, while sentinel chains stay `>= CIGAR_NEG - 4096 - 7 =
/// -19_103 >> i16::MIN`.
pub const CIGAR_MAX_READ_LEN: usize = 4096;

/// Pass 2 realigner match bonus (`+4`).
pub const REALIGN_MATCH: i16 = 4;
/// Pass 2 realigner mismatch penalty (`-6`).
pub const REALIGN_MISMATCH: i16 = -6;
/// Pass 2 realigner gap-open penalty (`-8`).
pub const REALIGN_GOPEN: i16 = -8;
/// Pass 2 realigner gap-extend penalty (`-2`).
pub const REALIGN_GEXT: i16 = -2;
/// Pass 2 realigner narrow half-band width (`±24`).
pub const REALIGN_BAND_NARROW: usize = 24;
/// Pass 2 realigner wide half-band width (`±64`).
pub const REALIGN_BAND_WIDE: usize = 64;
/// Pass 2 realigner maximum total band width (`2 * 64 + 1 = 129`).
pub const REALIGN_MAXW: usize = 2 * REALIGN_BAND_WIDE + 1;
/// Pass 2 realigner sentinel score for off-haplotype / unreachable cells (`-16_384`).
pub const REALIGN_NEG: i16 = -16_384;
/// Maximum read length supported by `realign_sw_dp*` without `i16` overflow or
/// collision with `REALIGN_NEG`.
///
/// Proof: scores run in `i16` and match the `i32` reference exactly. A cell
/// with a hap base has `H >= M >= REALIGN_MISMATCH (-6)`, so every valid `I`
/// or `D` derived from such a cell satisfies
/// `>= -14 - 2 * REALIGN_MAX_READ_LEN = -8206 >> REALIGN_NEG`, and
/// `H <= REALIGN_MATCH * REALIGN_MAX_READ_LEN = 16_384` (with transformed
/// `D` `<= 16_384 - 8 + 2 * (REALIGN_MAXW - 1) = 16_632 << i16::MAX`). Cells
/// derived solely from off-hap / row-0 / band-edge sentinels stay near
/// `REALIGN_NEG` (at lowest `REALIGN_NEG - 2 * REALIGN_MAXW - 10 = -16_652 >>
/// i16::MIN`) and compare only at fixed offsets, preserving all comparisons,
/// maxima, and traceback bits.
pub const REALIGN_MAX_READ_LEN: usize = 4096;

/// Rows up to this many diagonals take a serial prefix maximum on the portable
/// path; wider rows take a Hillis-Steele log-step prefix maximum.
const SW_PREFIX_SERIAL_MAX: usize = 64;

/// Inclusive prefix maximum over eight `i16` lanes at a time. Only the maximum
/// of the previous block crosses a block boundary.
#[inline(always)]
fn prefix_max_portable(values: &mut [i16]) {
    let (blocks, tail) = values.as_chunks_mut::<8>();
    let mut carry = i16::MIN;
    for block in blocks {
        let mut v = *block;
        for shift in [1, 2, 4] {
            let prev = v;
            for i in shift..8 {
                v[i] = prev[i].max(prev[i - shift]);
            }
        }
        for lane in &mut v {
            *lane = (*lane).max(carry);
        }
        carry = v[7];
        *block = v;
    }
    for v in tail {
        carry = carry.max(*v);
        *v = carry;
    }
}

/// 16-lane AVX2 inclusive prefix maximum over `i16` values.
///
/// Biases signed `i16` into order-preserving `u16` (`x ^ 0x8000`) so that
/// `_mm256_slli_si256` shifts in `0u16` (= biased `i16::MIN`), allowing
/// exact signed prefix-max via unsigned `_mm256_max_epu16` without clamping
/// negative values to zero.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
fn prefix_max_avx2(values: &mut [i16]) {
    use core::arch::x86_64::*;

    let (blocks, tail) = values.as_chunks_mut::<16>();
    let bias = _mm256_set1_epi16(i16::MIN);
    let zero = _mm256_setzero_si256();
    // Biased i16::MIN == 0u16 in every lane.
    let mut carry_vec = zero;
    for block in blocks {
        // SAFETY: `block` is `&mut [i16; 16]` (32 bytes); unaligned 256-bit load.
        let raw = unsafe { _mm256_loadu_si256(block.as_ptr().cast::<__m256i>()) };
        let mut v = _mm256_xor_si256(raw, bias);
        v = _mm256_max_epu16(v, _mm256_slli_si256::<2>(v));
        v = _mm256_max_epu16(v, _mm256_slli_si256::<4>(v));
        v = _mm256_max_epu16(v, _mm256_slli_si256::<8>(v));
        // Broadcast lane 7 of the low 128-bit half into the high 128-bit half.
        let lo128 = _mm256_castsi256_si128(v);
        let lo7 = _mm_shuffle_epi32::<0xFF>(_mm_shufflehi_epi16::<0xFF>(lo128));
        let cross = _mm256_inserti128_si256::<1>(zero, lo7);
        v = _mm256_max_epu16(v, cross);
        v = _mm256_max_epu16(v, carry_vec);
        let hi128 = _mm256_extracti128_si256::<1>(v);
        let hi15 = _mm_shuffle_epi32::<0xFF>(_mm_shufflehi_epi16::<0xFF>(hi128));
        carry_vec = _mm256_inserti128_si256::<1>(_mm256_castsi128_si256(hi15), hi15);
        let out = _mm256_xor_si256(v, bias);
        // SAFETY: `block` is `&mut [i16; 16]` (32 bytes); unaligned 256-bit store.
        unsafe { _mm256_storeu_si256(block.as_mut_ptr().cast::<__m256i>(), out) };
    }
    if !tail.is_empty() {
        let carry_biased = _mm_extract_epi16::<0>(_mm256_castsi256_si128(carry_vec)) as u16;
        let mut carry = (carry_biased ^ 0x8000) as i16;
        for v in tail {
            carry = carry.max(*v);
            *v = carry;
        }
    }
}

/// Inclusive prefix maximum over `i16` values with runtime-dispatched x86-64
/// AVX2 acceleration (16 lanes per step).
pub fn prefix_max(values: &mut [i16]) {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 support was detected above.
        unsafe { prefix_max_avx2(values) };
        return;
    }
    prefix_max_portable(values);
}

/// Core Pass 1 Stage C banded 3-state affine-gap local SW DP fill.
///
/// Returns `(best_score, best_i, best_d)` and populates `bt[..q.len() * BW]`.
///
/// # Safety
/// When `USE_AVX2` is `true`, caller must have verified `avx2` support on
/// `x86_64` and call this from a `#[target_feature(enable = "avx2")]` wrapper.
#[inline(always)]
unsafe fn cigar_dp_banded_core<const B: i32, const BW: usize, const BWP1: usize, const USE_AVX2: bool>(
    q: &[u8],
    ref_contig: &[u8],
    est_pos: i32,
    bt: &mut [u8],
) -> (i32, usize, usize) {
    const NEG: i16 = CIGAR_NEG;
    const { assert!(BWP1 == BW + 1) };

    let l = q.len();
    assert!(
        l <= CIGAR_MAX_READ_LEN,
        "read length {l} exceeds CIGAR_MAX_READ_LEN ({CIGAR_MAX_READ_LEN})"
    );
    if l == 0 {
        return (i32::from(NEG), 0, 0);
    }
    assert!(bt.len() >= l * BW, "backtrack buffer too small");
    let clen = ref_contig.len() as i32;

    // Extra sentinel at index `BW` makes `d = BW - 1` evaluate `oi = NEG, ei = NEG - 1`
    // without an inner-loop `d + 1 < BW` branch.
    let mut m_prev = [0i16; BWP1];
    let mut m_cur = [0i16; BWP1];
    let mut i_prev = [NEG; BWP1];
    let mut i_cur = [NEG; BWP1];
    let mut d_prev = [NEG; BW];
    let mut d_cur = [NEG; BW];
    let mut sc_buf = [0i16; BW];
    m_prev[BW] = NEG + 7;
    m_cur[BW] = NEG + 7;

    let mut best_sc: i32 = i32::from(NEG);
    let mut best_i: usize = l - 1;
    let mut best_row = [NEG; BWP1];
    let mut best_unpenalized = NEG;

    let in_bounds = est_pos >= B && (est_pos + l as i32 - 1 + B) < clen;
    let base_ref = (est_pos - B).max(0) as usize;

    for (i, &qb) in q.iter().enumerate() {
        let start_floor: i16 = if i == 0 { 0 } else { -5 };
        let row_off = i * BW;
        let bt_row = &mut bt[row_off..row_off + BW];

        // 1. Vectorized substitution scores into `sc_buf[0..BW]`.
        if in_bounds {
            let rrow = &ref_contig[base_ref + i..base_ref + i + BW];
            if qb < 4 {
                for d in 0..BW {
                    let rb = rrow[d];
                    sc_buf[d] = if rb == qb {
                        1
                    } else if rb < 4 {
                        -4
                    } else {
                        -1
                    };
                }
            } else {
                sc_buf.fill(-1);
            }
        } else {
            let rbase = est_pos + (i as i32) - B;
            for (d, slot) in sc_buf.iter_mut().enumerate() {
                let rj = rbase + (d as i32);
                *slot = if rj >= 0 && rj < clen {
                    let rb = ref_contig[rj as usize];
                    if qb < 4 && rb < 4 {
                        if qb == rb { 1 } else { -4 }
                    } else {
                        -1
                    }
                } else {
                    -4
                };
            }
        }

        // 2. Auto-vectorized M and I transitions + packed backtrack bits (bits 0..2).
        for d in 0..BW {
            let mp = m_prev[d];
            let ip = i_prev[d];
            let dp = d_prev[d];
            let bm1 = mp.max(ip);
            let bm2 = bm1.max(dp);
            let bm = bm2.max(start_floor);
            let bms = if start_floor > bm2 {
                3u8
            } else if dp > bm1 {
                2u8
            } else if ip > mp {
                1u8
            } else {
                0u8
            };
            m_cur[d] = bm + sc_buf[d];

            let oi = m_prev[d + 1] - 7;
            let ei = i_prev[d + 1] - 1;
            i_cur[d] = oi.max(ei);
            bt_row[d] = bms | (u8::from(ei >= oi) << 2);
        }

        // 3. D recurrence via transformed prefix-max (`z[d] = d_cur[d] + d`).
        d_cur[0] = NEG;
        for d in 1..BW {
            d_cur[d] = m_cur[d - 1] - 7 + d as i16;
        }
        #[cfg(target_arch = "x86_64")]
        if USE_AVX2 {
            // SAFETY: `USE_AVX2` is only set by `cigar_dp_banded_avx2` after
            // `is_x86_feature_detected!("avx2")`.
            unsafe { prefix_max_avx2(&mut d_cur[1..]) };
        } else {
            prefix_max_portable(&mut d_cur[1..]);
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            let _ = USE_AVX2;
            prefix_max_portable(&mut d_cur[1..]);
        }
        for (d, value) in d_cur.iter_mut().enumerate().skip(1) {
            *value -= d as i16;
        }
        for d in 1..BW {
            let take_e = (d_cur[d - 1] - 1) >= (m_cur[d - 1] - 7);
            bt_row[d] |= u8::from(take_e) << 3;
        }

        // 4. Vectorized row maximum + exact strict-`>` tie-break.
        let row_max = m_cur[..BW].iter().copied().max().unwrap();
        let end_pen: i32 = if i == l - 1 { 0 } else { -5 };
        let cand = i32::from(row_max) + end_pen;
        if cand > best_sc {
            best_sc = cand;
            best_i = i;
            best_row = m_cur;
            best_unpenalized = row_max;
        }

        m_prev = m_cur;
        i_prev = i_cur;
        d_prev = d_cur;
    }

    let best_d = best_row[..BW]
        .iter()
        .position(|&v| v == best_unpenalized)
        .expect("best row contains its max");
    (best_sc, best_i, best_d)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn cigar_dp_banded_avx2<const B: i32, const BW: usize, const BWP1: usize>(
    q: &[u8],
    ref_contig: &[u8],
    est_pos: i32,
    bt: &mut [u8],
) -> (i32, usize, usize) {
    // SAFETY: Caller verified AVX2 support and this function enables `avx2`.
    unsafe { cigar_dp_banded_core::<B, BW, BWP1, true>(q, ref_contig, est_pos, bt) }
}

/// Portable Pass 1 Stage C narrow (`±18`, `BW = 37`) DP fill.
///
/// Panics if `q.len() > CIGAR_MAX_READ_LEN` or `bt.len() < q.len() * CIGAR_BW_NARROW`.
pub fn cigar_dp_banded_18_portable(
    q: &[u8],
    ref_contig: &[u8],
    est_pos: i32,
    bt: &mut [u8],
) -> (i32, usize, usize) {
    // SAFETY: `USE_AVX2` is `false` (portable path).
    unsafe {
        cigar_dp_banded_core::<CIGAR_BAND_NARROW, CIGAR_BW_NARROW, CIGAR_BWP1_NARROW, false>(
            q,
            ref_contig,
            est_pos,
            bt,
        )
    }
}

/// Pass 1 Stage C narrow (`±18`, `BW = 37`) DP fill with x86-64 AVX2 runtime dispatch.
///
/// Panics if `q.len() > CIGAR_MAX_READ_LEN` or `bt.len() < q.len() * CIGAR_BW_NARROW`.
pub fn cigar_dp_banded_18(
    q: &[u8],
    ref_contig: &[u8],
    est_pos: i32,
    bt: &mut [u8],
) -> (i32, usize, usize) {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 support was detected above.
        return unsafe {
            cigar_dp_banded_avx2::<CIGAR_BAND_NARROW, CIGAR_BW_NARROW, CIGAR_BWP1_NARROW>(
                q,
                ref_contig,
                est_pos,
                bt,
            )
        };
    }
    cigar_dp_banded_18_portable(q, ref_contig, est_pos, bt)
}

/// Portable Pass 1 Stage C wide (`±64`, `BW = 129`) DP fill.
///
/// Panics if `q.len() > CIGAR_MAX_READ_LEN` or `bt.len() < q.len() * CIGAR_BW_WIDE`.
pub fn cigar_dp_banded_64_portable(
    q: &[u8],
    ref_contig: &[u8],
    est_pos: i32,
    bt: &mut [u8],
) -> (i32, usize, usize) {
    // SAFETY: `USE_AVX2` is `false` (portable path).
    unsafe {
        cigar_dp_banded_core::<CIGAR_BAND_WIDE, CIGAR_BW_WIDE, CIGAR_BWP1_WIDE, false>(
            q,
            ref_contig,
            est_pos,
            bt,
        )
    }
}

/// Pass 1 Stage C wide (`±64`, `BW = 129`) DP fill with x86-64 AVX2 runtime dispatch.
///
/// Panics if `q.len() > CIGAR_MAX_READ_LEN` or `bt.len() < q.len() * CIGAR_BW_WIDE`.
pub fn cigar_dp_banded_64(
    q: &[u8],
    ref_contig: &[u8],
    est_pos: i32,
    bt: &mut [u8],
) -> (i32, usize, usize) {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 support was detected above.
        return unsafe {
            cigar_dp_banded_avx2::<CIGAR_BAND_WIDE, CIGAR_BW_WIDE, CIGAR_BWP1_WIDE>(
                q,
                ref_contig,
                est_pos,
                bt,
            )
        };
    }
    cigar_dp_banded_64_portable(q, ref_contig, est_pos, bt)
}

/// Row-local scratch of `realign_sw_dp`, indexed from the row's first diagonal:
/// M, I, max(M, I), the horizontal-gap (D) score, a prefix-maximum buffer, and
/// traceback bits.
struct SwRow {
    mv: [i16; REALIGN_MAXW],
    iv: [i16; REALIGN_MAXW],
    a: [i16; REALIGN_MAXW],
    dv: [i16; REALIGN_MAXW],
    tmp: [i16; REALIGN_MAXW],
    fl: [u8; REALIGN_MAXW],
}

/// One Hillis-Steele step: `dst[t] = max(src[t], src[t - step])`.
#[inline]
fn prefix_max_step(dst: &mut [i16], src: &[i16], step: usize) {
    let n = src.len();
    dst[..step].copy_from_slice(&src[..step]);
    for ((d, &x), &y) in dst[step..]
        .iter_mut()
        .zip(&src[step..])
        .zip(&src[..n - step])
    {
        *d = x.max(y);
    }
}

/// One row of Pass 2 `banded_local_sw` over the `n` diagonals from `d_lo` that
/// have a hap base: updates `h_prev` / `i_prev` in place and writes the row's
/// traceback bytes. Returns the row's maximum M and its first diagonal offset.
///
/// # Safety
/// When `USE_AVX2` is `true`, caller must have verified `avx2` support on
/// `x86_64` and call this from a `#[target_feature(enable = "avx2")]` wrapper.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
unsafe fn sw_row_core<const USE_AVX2: bool>(
    n: usize,
    d_lo: usize,
    rc: u8,
    hs: &[u8],
    h_prev: &mut [i16; REALIGN_MAXW + 1],
    i_prev: &mut [i16; REALIGN_MAXW + 1],
    r: &mut SwRow,
    row: &mut [u8],
) -> (i16, usize) {
    const NEG: i16 = REALIGN_NEG;
    const M: i16 = REALIGN_MATCH;
    const X: i16 = REALIGN_MISMATCH;
    const GO: i16 = REALIGN_GOPEN;
    const GE: i16 = REALIGN_GEXT;
    let hs = &hs[..n];
    let row = &mut row[..n];

    // Phase 1: M and the vertical gap (I) depend only on the previous row.
    {
        let hp0 = &h_prev[d_lo..d_lo + n];
        let hp1 = &h_prev[d_lo + 1..d_lo + n + 1];
        let ip1 = &i_prev[d_lo + 1..d_lo + n + 1];
        let (mv, iv) = (&mut r.mv[..n], &mut r.iv[..n]);
        let (av, fl) = (&mut r.a[..n], &mut r.fl[..n]);
        for t in 0..n {
            let s = if rc == hs[t] { M } else { X };
            let fresh = hp0[t] <= 0;
            let m = if fresh { s } else { hp0[t] + s };
            let o = hp1[t] + GO;
            let e = ip1[t] + GE;
            let iext = e > o;
            let iw = if iext { e } else { o };
            mv[t] = m;
            iv[t] = iw;
            av[t] = m.max(iw);
            fl[t] = (u8::from(fresh) << 2) | (u8::from(iext) << 3);
        }
    }

    // The D chain along the row: D[d] = max(D[d-1] + GEXT, H[d-1] + GOPEN) with
    // H = max(M, I, D) equals max(D[d-1] + GEXT, max(M, I)[d-1] + GOPEN), because
    // D + GOPEN < D + GEXT. Diagonal 0 has no left neighbour (NEG, no extension); a
    // left neighbour off the hap is a NEG cell.
    let (hl0, dl0) = if d_lo == 0 {
        (NEG - GO, NEG)
    } else {
        (NEG, NEG)
    };
    // Unrolled: D[t] = max over u <= t of z[u] - 2t, with z[0] = D[0] and
    // z[u] = max(M, I)[u-1] + GOPEN + 2u: a prefix maximum (vectorizes; the
    // serial recurrence is a 4-cycle chain per cell).
    const _: () = assert!(REALIGN_GEXT == -2);
    r.fl[0] |= u8::from(dl0 + GE > hl0 + GO) << 4;
    r.dv[0] = (dl0 + GE).max(hl0 + GO);
    for t in 1..n {
        r.dv[t] = r.a[t - 1] + GO + 2 * t as i16;
    }

    #[cfg(target_arch = "x86_64")]
    if USE_AVX2 {
        // SAFETY: `USE_AVX2` is only set by `realign_sw_dp_avx2` after
        // `is_x86_feature_detected!("avx2")`.
        unsafe { prefix_max_avx2(&mut r.dv[..n]) };
    } else {
        sw_row_prefix_max_portable(n, r);
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        let _ = USE_AVX2;
        sw_row_prefix_max_portable(n, r);
    }

    for (t, v) in r.dv[..n].iter_mut().enumerate() {
        *v -= 2 * t as i16;
    }
    // D-extension bits: D[d-1] + GEXT beats H[d-1] + GOPEN.
    for t in 1..n {
        let (d, h) = (r.dv[t - 1], r.a[t - 1].max(r.dv[t - 1]));
        r.fl[t] |= u8::from(d + GE > h + GO) << 4;
    }

    // Phase 2: cell scores, sources, and traceback bytes.
    {
        let (mv, iv, av, dv, fl) = (&r.mv[..n], &r.iv[..n], &r.a[..n], &r.dv[..n], &r.fl[..n]);
        let hp = &mut h_prev[d_lo..d_lo + n];
        let ip = &mut i_prev[d_lo..d_lo + n];
        for t in 0..n {
            let (m, iw, d) = (mv[t], iv[t], dv[t]);
            let not_m = u8::from(m < iw || m < d);
            let src = not_m + u8::from(not_m != 0 && iw < d);
            hp[t] = av[t].max(d);
            ip[t] = iw;
            row[t] = src | fl[t];
        }
    }

    // First maximum of M in row-major order.
    let rmax = r.mv[..n].iter().copied().max().unwrap();
    let t = r.mv[..n].iter().position(|&m| m == rmax).unwrap();
    (rmax, t)
}

#[inline(always)]
fn sw_row_prefix_max_portable(n: usize, r: &mut SwRow) {
    if n <= SW_PREFIX_SERIAL_MAX {
        // Short rows: a serial running maximum (one compare-select per cell).
        let mut run = r.dv[0];
        for v in &mut r.dv[1..n] {
            run = run.max(*v);
            *v = run;
        }
    }
    let mut step = if n <= SW_PREFIX_SERIAL_MAX { n } else { 1usize };
    let mut in_dv = true;
    while step < n {
        if in_dv {
            prefix_max_step(&mut r.tmp[..n], &r.dv[..n], step);
        } else {
            prefix_max_step(&mut r.dv[..n], &r.tmp[..n], step);
        }
        in_dv = !in_dv;
        step *= 2;
    }
    if !in_dv {
        r.dv[..n].copy_from_slice(&r.tmp[..n]);
    }
}

/// Core Pass 2 haplotype realigner banded local SW DP fill.
///
/// # Safety
/// When `USE_AVX2` is `true`, caller must have verified `avx2` support on
/// `x86_64` and call this from a `#[target_feature(enable = "avx2")]` wrapper.
#[inline(always)]
unsafe fn realign_sw_dp_core<const USE_AVX2: bool>(
    rseq: &[u8],
    hap: &[u8],
    center: usize,
    band: usize,
    bt: &mut [u8],
) -> (i32, usize, usize) {
    const NEG: i16 = REALIGN_NEG;
    const GO: i16 = REALIGN_GOPEN;
    const NB: usize = 2 * REALIGN_BAND_NARROW + 1;

    let l = rseq.len();
    assert!(
        l <= REALIGN_MAX_READ_LEN,
        "read length {l} exceeds REALIGN_MAX_READ_LEN ({REALIGN_MAX_READ_LEN})"
    );
    let bw = 2 * band.min(REALIGN_BAND_WIDE) + 1;
    let band = bw / 2;
    if l == 0 || hap.is_empty() {
        return (i32::MIN / 4, 0, 0);
    }
    assert!(bt.len() >= l * bw, "backtrack buffer too small");
    let hlen = hap.len() as i64;

    // Previous-row H and I. Slot `bw` is a sentinel that makes the last diagonal's
    // vertical gap come out as (NEG, no extension).
    let mut h_prev = [NEG; REALIGN_MAXW + 1];
    let mut i_prev = [NEG; REALIGN_MAXW + 1];
    h_prev[bw] = NEG - GO;

    let mut r = SwRow {
        mv: [0; REALIGN_MAXW],
        iv: [0; REALIGN_MAXW],
        a: [0; REALIGN_MAXW],
        dv: [0; REALIGN_MAXW],
        tmp: [0; REALIGN_MAXW],
        fl: [0; REALIGN_MAXW],
    };

    let mut best = (i32::MIN / 4, 0usize, 0usize);
    for (i, &rc) in rseq.iter().enumerate() {
        let jbase = center as i64 + i as i64 - band as i64;
        // Diagonals with a hap base: `d_lo <= d < d_hi`. Cells outside hold NEG (bt stays 0).
        let d_lo = (-jbase).clamp(0, bw as i64) as usize;
        let d_hi = (hlen - jbase).clamp(d_lo as i64, bw as i64) as usize;
        let n = d_hi - d_lo;
        if n > 0 {
            let row = &mut bt[i * bw + d_lo..i * bw + d_hi];
            let hs = &hap[(jbase + d_lo as i64) as usize..(jbase + d_hi as i64) as usize];
            // SAFETY: Caller upheld `USE_AVX2` precondition of `realign_sw_dp_core`.
            let (rmax, t) = unsafe {
                if d_lo == 0 && n == NB {
                    sw_row_core::<USE_AVX2>(NB, 0, rc, hs, &mut h_prev, &mut i_prev, &mut r, row)
                } else if d_lo == 0 && n == REALIGN_MAXW {
                    sw_row_core::<USE_AVX2>(
                        REALIGN_MAXW,
                        0,
                        rc,
                        hs,
                        &mut h_prev,
                        &mut i_prev,
                        &mut r,
                        row,
                    )
                } else {
                    sw_row_core::<USE_AVX2>(n, d_lo, rc, hs, &mut h_prev, &mut i_prev, &mut r, row)
                }
            };
            if i32::from(rmax) > best.0 {
                best = (i32::from(rmax), i, d_lo + t);
            }
        }
        h_prev[..d_lo].fill(NEG);
        i_prev[..d_lo].fill(NEG);
        h_prev[d_hi..bw].fill(NEG);
        i_prev[d_hi..bw].fill(NEG);
    }
    best
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn realign_sw_dp_avx2(
    rseq: &[u8],
    hap: &[u8],
    center: usize,
    band: usize,
    bt: &mut [u8],
) -> (i32, usize, usize) {
    // SAFETY: Caller verified AVX2 support and this function enables `avx2`.
    unsafe { realign_sw_dp_core::<true>(rseq, hap, center, band, bt) }
}

/// Portable Pass 2 haplotype realigner banded local SW DP fill.
///
/// Caller must zero-initialize `bt[..rseq.len() * (2 * band.min(REALIGN_BAND_WIDE) + 1)]`.
/// Panics if `rseq.len() > REALIGN_MAX_READ_LEN` or `bt` is too small.
pub fn realign_sw_dp_portable(
    rseq: &[u8],
    hap: &[u8],
    center: usize,
    band: usize,
    bt: &mut [u8],
) -> (i32, usize, usize) {
    // SAFETY: `USE_AVX2` is `false` (portable path).
    unsafe { realign_sw_dp_core::<false>(rseq, hap, center, band, bt) }
}

/// Pass 2 haplotype realigner banded local SW DP fill with x86-64 AVX2 runtime dispatch.
///
/// Caller must zero-initialize `bt[..rseq.len() * (2 * band.min(REALIGN_BAND_WIDE) + 1)]`.
/// Panics if `rseq.len() > REALIGN_MAX_READ_LEN` or `bt` is too small.
pub fn realign_sw_dp(
    rseq: &[u8],
    hap: &[u8],
    center: usize,
    band: usize,
    bt: &mut [u8],
) -> (i32, usize, usize) {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 support was detected above.
        return unsafe { realign_sw_dp_avx2(rseq, hap, center, band, bt) };
    }
    realign_sw_dp_portable(rseq, hap, center, band, bt)
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            let mut x = self.0;
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            self.0 = x;
            x
        }
        fn below(&mut self, n: usize) -> usize {
            (self.next() as usize) % n
        }
    }

    fn rand_2bit(rng: &mut Rng, len: usize, allow_n: bool) -> Vec<u8> {
        let alphabet = if allow_n { 5 } else { 4 };
        (0..len).map(|_| rng.below(alphabet) as u8).collect()
    }

    fn rand_ascii(rng: &mut Rng, len: usize, allow_n: bool) -> Vec<u8> {
        const BASES: &[u8; 5] = b"ACGTN";
        let alphabet = if allow_n { 5 } else { 4 };
        (0..len).map(|_| BASES[rng.below(alphabet)]).collect()
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn prefix_max_avx2_matches_portable_all_lengths_and_extremes() {
        if !std::arch::is_x86_feature_detected!("avx2") {
            eprintln!("skipping prefix_max_avx2 test: CPU lacks AVX2");
            return;
        }
        let mut rng = Rng(0xDEAD_BEEF_CAFE_1234);
        let extremes = [i16::MIN, i16::MIN + 1, -16_384, -15_000, -1, 0, 1, 100, i16::MAX - 1, i16::MAX];
        for n in 0..=160 {
            for trial in 0..4 {
                let mut a: Vec<i16> = (0..n)
                    .map(|k| match trial {
                        0 => (rng.next() & 0xFFFF) as i16,
                        1 => extremes[rng.below(extremes.len())],
                        2 => -(n as i16) - (k as i16) * 3 - 500, // strictly decreasing negative
                        _ => -1000 + (k as i16) * 7,            // strictly increasing
                    })
                    .collect();
                let mut b = a.clone();
                prefix_max_portable(&mut a);
                // SAFETY: AVX2 support checked above.
                unsafe { prefix_max_avx2(&mut b) };
                assert_eq!(a, b, "prefix_max mismatch at n={n}, trial={trial}");
            }
        }
    }

    /// Independent naive scalar `i32` reference oracle for Pass 1 `cigar_dp_banded`
    /// (verifies exact scores, tie-breaking, and every packed traceback bit without
    /// sharing the prefix-max / `i16` implementation).
    fn cigar_dp_oracle_i32(
        b: i32,
        q: &[u8],
        ref_contig: &[u8],
        est_pos: i32,
    ) -> ((i32, usize, usize), Vec<u8>) {
        let bw = (2 * b + 1) as usize;
        let l = q.len();
        if l == 0 {
            return ((i32::from(CIGAR_NEG), 0, 0), Vec::new());
        }
        const NEG: i32 = -1_000_000;
        let clen = ref_contig.len() as i32;
        let mut m_prev = vec![0i32; bw];
        let mut i_prev = vec![NEG; bw];
        let mut d_prev = vec![NEG; bw];
        let mut bt = vec![0u8; l * bw];
        let mut best_sc = i32::from(CIGAR_NEG);
        let mut best_i = l - 1;
        let mut best_d = 0usize;

        for (i, &qb) in q.iter().enumerate() {
            let start_floor = if i == 0 { 0 } else { -5 };
            let mut m_cur = vec![0i32; bw];
            let mut i_cur = vec![NEG; bw];
            let mut d_cur = vec![NEG; bw];

            for d in 0..bw {
                let rj = est_pos + i as i32 + (d as i32 - b);
                let sc = if rj >= 0 && rj < clen {
                    let rb = ref_contig[rj as usize];
                    if qb < 4 && rb < 4 {
                        if qb == rb { 1 } else { -4 }
                    } else {
                        -1
                    }
                } else {
                    -4
                };
                let (mp, ip, dp) = (m_prev[d], i_prev[d], d_prev[d]);
                let bm1 = mp.max(ip);
                let bm2 = bm1.max(dp);
                let bm = bm2.max(start_floor);
                let bms = if start_floor > bm2 {
                    3u8
                } else if dp > bm1 {
                    2u8
                } else if ip > mp {
                    1u8
                } else {
                    0u8
                };
                m_cur[d] = bm + sc;

                let (oi, ei) = if d + 1 < bw {
                    (m_prev[d + 1] - 7, i_prev[d + 1] - 1)
                } else {
                    (NEG, NEG - 1)
                };
                i_cur[d] = oi.max(ei);
                bt[i * bw + d] = bms | (u8::from(ei >= oi) << 2);
            }

            // Serial D recurrence directly from definition: D[d] = max(M[d-1]-7, D[d-1]-1).
            d_cur[0] = NEG;
            for d in 1..bw {
                let od = m_cur[d - 1] - 7;
                let ed = d_cur[d - 1] - 1;
                d_cur[d] = od.max(ed);
                bt[i * bw + d] |= u8::from(ed >= od) << 3;
            }

            let mut row_max = i32::MIN;
            let mut row_d = 0usize;
            for (d, &v) in m_cur.iter().enumerate() {
                if v > row_max {
                    row_max = v;
                    row_d = d;
                }
            }
            let end_pen = if i == l - 1 { 0 } else { -5 };
            let cand = row_max + end_pen;
            if cand > best_sc {
                best_sc = cand;
                best_i = i;
                best_d = row_d;
            }
            m_prev = m_cur;
            i_prev = i_cur;
            d_prev = d_cur;
        }
        ((best_sc, best_i, best_d), bt)
    }

    /// Independent naive scalar `i32` reference oracle for Pass 2 `realign_sw_dp`.
    fn realign_sw_oracle_i32(
        rseq: &[u8],
        hap: &[u8],
        center: usize,
        band: usize,
    ) -> ((i32, usize, usize), Vec<u8>) {
        let bw = 2 * band.min(REALIGN_BAND_WIDE) + 1;
        let band = bw / 2;
        let l = rseq.len();
        if l == 0 || hap.is_empty() {
            return ((i32::MIN / 4, 0, 0), Vec::new());
        }
        const NEG: i32 = -1_000_000;
        let hlen = hap.len() as i64;
        let mut h_prev = vec![NEG; bw];
        let mut i_prev = vec![NEG; bw];
        let mut bt = vec![0u8; l * bw];
        let mut best = (i32::MIN / 4, 0usize, 0usize);

        for (i, &rc) in rseq.iter().enumerate() {
            let mut h_cur = vec![NEG; bw];
            let mut i_cur = vec![NEG; bw];
            let mut d_cur = vec![NEG; bw];
            for d in 0..bw {
                let j = center as i64 + i as i64 + d as i64 - band as i64;
                if j < 0 || j >= hlen {
                    continue;
                }
                let s = if rc == hap[j as usize] {
                    i32::from(REALIGN_MATCH)
                } else {
                    i32::from(REALIGN_MISMATCH)
                };
                let fresh = h_prev[d] <= 0;
                let m = if fresh { s } else { h_prev[d] + s };

                let (iw, iext) = if d + 1 < bw {
                    let o = h_prev[d + 1] + i32::from(REALIGN_GOPEN);
                    let e = i_prev[d + 1] + i32::from(REALIGN_GEXT);
                    if e > o { (e, true) } else { (o, false) }
                } else {
                    (NEG, false)
                };

                let (dw, dext) = if d > 0 {
                    let o = h_cur[d - 1] + i32::from(REALIGN_GOPEN);
                    let e = d_cur[d - 1] + i32::from(REALIGN_GEXT);
                    if e > o { (e, true) } else { (o, false) }
                } else {
                    (NEG, false)
                };

                let (h, src) = if m >= iw && m >= dw {
                    (m, 0u8)
                } else if iw >= dw {
                    (iw, 1u8)
                } else {
                    (dw, 2u8)
                };
                h_cur[d] = h;
                i_cur[d] = iw;
                d_cur[d] = dw;
                bt[i * bw + d] = src
                    | (u8::from(fresh) << 2)
                    | (u8::from(iext) << 3)
                    | (u8::from(dext) << 4);
                if m > best.0 {
                    best = (m, i, d);
                }
            }
            h_prev = h_cur;
            i_prev = i_cur;
        }
        (best, bt)
    }

    #[test]
    fn cigar_and_realign_match_independent_i32_oracle_and_edge_cases() {
        // 1. Empty inputs.
        let mut empty_bt = [];
        assert_eq!(
            cigar_dp_banded_18(&[], &[0, 1, 2], 0, &mut empty_bt),
            (i32::from(CIGAR_NEG), 0, 0)
        );
        assert_eq!(
            cigar_dp_banded_64(&[], &[0, 1, 2], 0, &mut empty_bt),
            (i32::from(CIGAR_NEG), 0, 0)
        );
        assert_eq!(
            realign_sw_dp(&[], b"ACGT", 0, 4, &mut empty_bt),
            (i32::MIN / 4, 0, 0)
        );
        assert_eq!(
            realign_sw_dp(b"ACGT", b"", 0, 4, &mut empty_bt),
            (i32::MIN / 4, 0, 0)
        );

        // 2. Repetitive tied sequences + band 0 + band > REALIGN_BAND_WIDE.
        let rep_ref = vec![0u8; 200];
        let rep_q = vec![0u8; 40];
        let mut bt18 = vec![0u8; rep_q.len() * CIGAR_BW_NARROW];
        let got18 = cigar_dp_banded_18(&rep_q, &rep_ref, 50, &mut bt18);
        let (exp18, exp_bt18) = cigar_dp_oracle_i32(CIGAR_BAND_NARROW, &rep_q, &rep_ref, 50);
        assert_eq!(got18, exp18);
        assert_eq!(bt18, exp_bt18);
        // Earliest diagonal wins on ties (d == 0).
        assert_eq!(got18, (40, 39, 0));

        let rep_hap = b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
        let rep_read = b"AAAAAAAAAAAA";
        for band in [0usize, 3, REALIGN_BAND_NARROW, REALIGN_BAND_WIDE, REALIGN_BAND_WIDE + 32] {
            let bw = 2 * band.min(REALIGN_BAND_WIDE) + 1;
            let mut bt = vec![0u8; rep_read.len() * bw];
            let got = realign_sw_dp(rep_read, rep_hap, 15, band, &mut bt);
            let (exp, exp_bt) = realign_sw_oracle_i32(rep_read, rep_hap, 15, band);
            assert_eq!(got, exp, "realign tied oracle mismatch at band={band}");
            assert_eq!(bt, exp_bt, "realign tied bt mismatch at band={band}");
        }

        // 3. Randomized sequences with indels, N bases, and edge clipping vs independent i32 oracle.
        let mut rng = Rng(0xA5A5_5A5A_1357_2468);
        for case in 0..40 {
            let r = rand_2bit(&mut rng, 260, true);
            let q = rand_2bit(&mut rng, 1 + (case % 90), true);
            let est = match case % 4 {
                0 => -5,
                1 => 0,
                2 => 200,
                _ => 70,
            };
            let mut bt18 = vec![0u8; q.len() * CIGAR_BW_NARROW];
            let got18 = cigar_dp_banded_18(&q, &r, est, &mut bt18);
            let (exp18, exp_bt18) = cigar_dp_oracle_i32(CIGAR_BAND_NARROW, &q, &r, est);
            assert_eq!(got18, exp18, "cigar_18 oracle mismatch case={case}");
            assert_eq!(bt18, exp_bt18, "cigar_18 bt oracle mismatch case={case}");

            let mut bt64 = vec![0u8; q.len() * CIGAR_BW_WIDE];
            let got64 = cigar_dp_banded_64(&q, &r, est, &mut bt64);
            let (exp64, exp_bt64) = cigar_dp_oracle_i32(CIGAR_BAND_WIDE, &q, &r, est);
            assert_eq!(got64, exp64, "cigar_64 oracle mismatch case={case}");
            assert_eq!(bt64, exp_bt64, "cigar_64 bt oracle mismatch case={case}");

            let hap = rand_ascii(&mut rng, 220, true);
            let read = rand_ascii(&mut rng, 1 + (case % 85), true);
            let band = [0, 1, 7, 16, REALIGN_BAND_NARROW, 40, REALIGN_BAND_WIDE][case % 7];
            let center = match case % 4 {
                0 => 0,
                1 => 3,
                2 => 180,
                _ => 60,
            };
            let bw = 2 * band + 1;
            let mut rbt = vec![0u8; read.len() * bw];
            let got_r = realign_sw_dp(&read, &hap, center, band, &mut rbt);
            let (exp_r, exp_rbt) = realign_sw_oracle_i32(&read, &hap, center, band);
            assert_eq!(got_r, exp_r, "realign oracle mismatch case={case} band={band}");
            assert_eq!(rbt, exp_rbt, "realign bt oracle mismatch case={case} band={band}");
        }
    }

    #[test]
    fn max_supported_read_length_succeeds_without_overflow() {
        let q_cigar = vec![0u8; CIGAR_MAX_READ_LEN];
        let r_cigar = vec![0u8; CIGAR_MAX_READ_LEN + 200];
        let mut bt18 = vec![0u8; CIGAR_MAX_READ_LEN * CIGAR_BW_NARROW];
        let (sc18, i18, _) = cigar_dp_banded_18(&q_cigar, &r_cigar, 100, &mut bt18);
        assert_eq!(sc18, CIGAR_MAX_READ_LEN as i32);
        assert_eq!(i18, CIGAR_MAX_READ_LEN - 1);

        let r_realign = vec![b'A'; REALIGN_MAX_READ_LEN];
        let h_realign = vec![b'A'; REALIGN_MAX_READ_LEN + 200];
        let mut bt_r = vec![0u8; REALIGN_MAX_READ_LEN * REALIGN_MAXW];
        let (sc_r, i_r, _) =
            realign_sw_dp(&r_realign, &h_realign, 100, REALIGN_BAND_WIDE, &mut bt_r);
        assert_eq!(sc_r, (REALIGN_MAX_READ_LEN as i32) * i32::from(REALIGN_MATCH));
        assert_eq!(i_r, REALIGN_MAX_READ_LEN - 1);
    }

    #[test]
    #[should_panic(expected = "exceeds CIGAR_MAX_READ_LEN")]
    fn cigar_dp_rejects_length_above_max() {
        let q = vec![0u8; CIGAR_MAX_READ_LEN + 1];
        let r = vec![0u8; 64];
        let mut bt = Vec::new();
        let _ = cigar_dp_banded_18(&q, &r, 0, &mut bt);
    }

    #[test]
    #[should_panic(expected = "exceeds REALIGN_MAX_READ_LEN")]
    fn realign_sw_dp_rejects_length_above_max() {
        let r = vec![b'A'; REALIGN_MAX_READ_LEN + 1];
        let h = vec![b'A'; 64];
        let mut bt = Vec::new();
        let _ = realign_sw_dp(&r, &h, 0, 0, &mut bt);
    }

    // Note: on non-x86_64 targets (e.g. aarch64), dispatched == portable so these
    // tests exercise the portable path; real AVX2 vs portable equivalence runs on x86_64.
    #[test]
    fn cigar_dp_dispatched_matches_portable_randomized_and_adversarial() {
        let mut rng = Rng(0x1234_5678_9ABC_DEF0);
        let mut bt_disp_18 = vec![0u8; 300 * CIGAR_BW_NARROW];
        let mut bt_port_18 = vec![0u8; 300 * CIGAR_BW_NARROW];
        let mut bt_disp_64 = vec![0u8; 300 * CIGAR_BW_WIDE];
        let mut bt_port_64 = vec![0u8; 300 * CIGAR_BW_WIDE];

        for case in 0..200 {
            let ref_len = if case < 20 { 80 } else { 600 };
            let r = rand_2bit(&mut rng, ref_len, case % 5 == 0);
            let read_len = match case % 6 {
                0 => 1,
                1 => 35,
                2 => 100,
                3 => 150,
                4 => 151,
                _ => 250,
            }
            .min(ref_len.saturating_sub(2).max(1));

            let est_pos: i32 = match case % 7 {
                0 => -10,                                     // left contig boundary
                1 => 0,                                       // exact contig start
                2 => (ref_len as i32) - (read_len as i32) + 8, // right contig boundary
                3 => (ref_len as i32) - 5,                    // mostly off right end
                _ => 100.min((ref_len - read_len) as i32).max(0),
            };

            let mut q = if est_pos >= 0 && (est_pos as usize) + read_len <= ref_len {
                r[est_pos as usize..est_pos as usize + read_len].to_vec()
            } else {
                rand_2bit(&mut rng, read_len, true)
            };

            // Inject adversarial edits: SNPs, soft-clipped ends, 30-60 bp indels, and N bases.
            match case % 5 {
                0 => {
                    // 35 bp deletion relative to ref (if room)
                    if est_pos >= 0 && (est_pos as usize) + read_len + 35 <= ref_len && read_len > 60
                    {
                        let p = est_pos as usize;
                        q.clear();
                        q.extend_from_slice(&r[p..p + 40]);
                        q.extend_from_slice(&r[p + 75..p + 75 + (read_len - 40)]);
                    }
                }
                1 => {
                    // 50 bp insertion in the middle
                    if read_len > 80 {
                        let ins = rand_2bit(&mut rng, 50, false);
                        let mut v = Vec::with_capacity(read_len);
                        v.extend_from_slice(&q[..20]);
                        v.extend_from_slice(&ins);
                        v.extend_from_slice(&q[20..read_len - 50]);
                        q = v;
                    }
                }
                2 => {
                    // Leading & trailing soft clips (divergent ends)
                    for b in q.iter_mut().take(15.min(read_len)) {
                        *b = (*b + 1) % 4;
                    }
                    let tail = read_len.saturating_sub(15);
                    for b in q[tail..].iter_mut() {
                        *b = (*b + 2) % 4;
                    }
                }
                3 => {
                    // N bases scattered + all-N case
                    if case % 15 == 3 {
                        q.fill(4);
                    } else {
                        for k in (0..q.len()).step_by(7) {
                            q[k] = 4;
                        }
                    }
                }
                _ => {
                    // Random SNPs
                    for _ in 0..8 {
                        let idx = rng.below(q.len());
                        q[idx] = rng.below(5) as u8;
                    }
                }
            }

            let len18 = q.len() * CIGAR_BW_NARROW;
            bt_disp_18[..len18].fill(0xAA);
            bt_port_18[..len18].fill(0xAA);
            let res_d18 = cigar_dp_banded_18(&q, &r, est_pos, &mut bt_disp_18[..len18]);
            let res_p18 = cigar_dp_banded_18_portable(&q, &r, est_pos, &mut bt_port_18[..len18]);
            assert_eq!(res_d18, res_p18, "cigar B=18 score mismatch on case {case}");
            assert_eq!(
                &bt_disp_18[..len18],
                &bt_port_18[..len18],
                "cigar B=18 bt mismatch on case {case}"
            );

            let len64 = q.len() * CIGAR_BW_WIDE;
            bt_disp_64[..len64].fill(0x55);
            bt_port_64[..len64].fill(0x55);
            let res_d64 = cigar_dp_banded_64(&q, &r, est_pos, &mut bt_disp_64[..len64]);
            let res_p64 = cigar_dp_banded_64_portable(&q, &r, est_pos, &mut bt_port_64[..len64]);
            assert_eq!(res_d64, res_p64, "cigar B=64 score mismatch on case {case}");
            assert_eq!(
                &bt_disp_64[..len64],
                &bt_port_64[..len64],
                "cigar B=64 bt mismatch on case {case}"
            );
        }
    }

    #[test]
    fn realign_sw_dp_dispatched_matches_portable_all_bands_and_boundaries() {
        let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
        let bands = [1, 8, 16, REALIGN_BAND_NARROW, 32, 48, REALIGN_BAND_WIDE];

        for case in 0..160 {
            let hap_len = if case < 20 { 40 } else { 500 };
            let hap = rand_ascii(&mut rng, hap_len, case % 6 == 0);
            let read_len = match case % 5 {
                0 => 1,
                1 => 25,
                2 => 90,
                3 => 150,
                _ => 151,
            }
            .min(hap_len);
            let band = bands[case % bands.len()];
            let bw = 2 * band + 1;
            let center = match case % 6 {
                0 => 0,                                  // left edge clipping (d_lo > 0)
                1 => 5.min(hap_len.saturating_sub(1)),   // near left edge
                2 => hap_len.saturating_sub(read_len),   // near right edge (d_hi < bw)
                3 => hap_len.saturating_sub(10),         // right overhang
                _ => (hap_len / 3).min(hap_len.saturating_sub(read_len)),
            };

            let mut read = if center + read_len <= hap_len {
                hap[center..center + read_len].to_vec()
            } else {
                rand_ascii(&mut rng, read_len, true)
            };

            // Inject 30-55 bp indels, soft clips, and mismatches.
            match case % 4 {
                0 => {
                    if center + read_len + 40 <= hap_len && read_len > 60 {
                        read.clear();
                        read.extend_from_slice(&hap[center..center + 30]);
                        read.extend_from_slice(&hap[center + 70..center + 70 + (read_len - 30)]);
                    }
                }
                1 => {
                    if read_len > 70 {
                        let ins = rand_ascii(&mut rng, 45, false);
                        let mut v = Vec::with_capacity(read_len);
                        v.extend_from_slice(&read[..15]);
                        v.extend_from_slice(&ins);
                        v.extend_from_slice(&read[15..read_len - 45]);
                        read = v;
                    }
                }
                2 => {
                    for b in read.iter_mut().take(12.min(read_len)) {
                        *b = b'N';
                    }
                }
                _ => {
                    for _ in 0..6 {
                        let idx = rng.below(read.len());
                        read[idx] = b"ACGTN"[rng.below(5)];
                    }
                }
            }

            let mut bt_disp = vec![0u8; read.len() * bw];
            let mut bt_port = vec![0u8; read.len() * bw];
            let res_d = realign_sw_dp(&read, &hap, center, band, &mut bt_disp);
            let res_p = realign_sw_dp_portable(&read, &hap, center, band, &mut bt_port);
            assert_eq!(res_d, res_p, "realign_sw_dp score mismatch on case {case} band={band}");
            assert_eq!(
                bt_disp, bt_port,
                "realign_sw_dp bt mismatch on case {case} band={band}"
            );
        }
    }

    #[test]
    #[ignore]
    fn dv_sw_microbench() {
        use std::hint::black_box;
        use std::time::Instant;

        let mut rng = Rng(42);
        let ref_2b = rand_2bit(&mut rng, 2000, false);
        let cigar_cases: Vec<(Vec<u8>, i32)> = (0..1000)
            .map(|k| {
                let pos = 200 + rng.below(1400);
                let mut q = ref_2b[pos..pos + 150].to_vec();
                if k % 4 == 0 {
                    // 12 bp deletion
                    q.clear();
                    q.extend_from_slice(&ref_2b[pos..pos + 70]);
                    q.extend_from_slice(&ref_2b[pos + 82..pos + 162]);
                } else {
                    for _ in 0..4 {
                        let idx = rng.below(150);
                        q[idx] = (q[idx] + 1) % 4;
                    }
                }
                (q, pos as i32)
            })
            .collect();

        let mut bt18 = vec![0u8; 150 * CIGAR_BW_NARROW];
        let mut bt64 = vec![0u8; 150 * CIGAR_BW_WIDE];

        for (name, wide) in [("cigar_B18", false), ("cigar_B64", true)] {
            let iters = if wide { 10 } else { 30 };
            let t0 = Instant::now();
            let mut acc_p = 0i64;
            for _ in 0..iters {
                for (q, pos) in &cigar_cases {
                    let (q, pos) = (black_box(q.as_slice()), black_box(*pos));
                    let (sc, _, _) = if wide {
                        cigar_dp_banded_64_portable(q, black_box(&ref_2b), pos, &mut bt64)
                    } else {
                        cigar_dp_banded_18_portable(q, black_box(&ref_2b), pos, &mut bt18)
                    };
                    acc_p += i64::from(sc);
                }
            }
            black_box(&bt18);
            black_box(&bt64);
            let dt_p = t0.elapsed().as_secs_f64();

            let t1 = Instant::now();
            let mut acc_d = 0i64;
            for _ in 0..iters {
                for (q, pos) in &cigar_cases {
                    let (q, pos) = (black_box(q.as_slice()), black_box(*pos));
                    let (sc, _, _) = if wide {
                        cigar_dp_banded_64(q, black_box(&ref_2b), pos, &mut bt64)
                    } else {
                        cigar_dp_banded_18(q, black_box(&ref_2b), pos, &mut bt18)
                    };
                    acc_d += i64::from(sc);
                }
            }
            black_box(&bt18);
            black_box(&bt64);
            let dt_d = t1.elapsed().as_secs_f64();
            assert_eq!(acc_p, acc_d);
            eprintln!(
                "[dv-sw-bench] {name}: portable={:.3}s dispatched={:.3}s speedup={:.2}x",
                dt_p,
                dt_d,
                dt_p / dt_d.max(1e-9)
            );
        }

        let hap = rand_ascii(&mut rng, 600, false);
        let realign_cases: Vec<(Vec<u8>, usize)> = (0..1000)
            .map(|_| {
                let st = 150 + rng.below(200);
                let mut r = hap[st..st + 150].to_vec();
                for _ in 0..4 {
                    let idx = rng.below(150);
                    r[idx] = b"ACGT"[rng.below(4)];
                }
                (r, st)
            })
            .collect();

        for (name, band, iters) in [
            ("realign_B24", REALIGN_BAND_NARROW, 30),
            ("realign_B64", REALIGN_BAND_WIDE, 10),
        ] {
            let bw = 2 * band + 1;
            let mut bt = vec![0u8; 150 * bw];
            let t0 = Instant::now();
            let mut acc_p = 0i64;
            for _ in 0..iters {
                for (r, c) in &realign_cases {
                    let (sc, _, _) = realign_sw_dp_portable(
                        black_box(r.as_slice()),
                        black_box(&hap),
                        black_box(*c),
                        band,
                        &mut bt,
                    );
                    acc_p += i64::from(sc);
                }
            }
            black_box(&bt);
            let dt_p = t0.elapsed().as_secs_f64();

            let t1 = Instant::now();
            let mut acc_d = 0i64;
            for _ in 0..iters {
                for (r, c) in &realign_cases {
                    let (sc, _, _) = realign_sw_dp(
                        black_box(r.as_slice()),
                        black_box(&hap),
                        black_box(*c),
                        band,
                        &mut bt,
                    );
                    acc_d += i64::from(sc);
                }
            }
            black_box(&bt);
            let dt_d = t1.elapsed().as_secs_f64();
            assert_eq!(acc_p, acc_d);
            eprintln!(
                "[dv-sw-bench] {name}: portable={:.3}s dispatched={:.3}s speedup={:.2}x",
                dt_p,
                dt_d,
                dt_p / dt_d.max(1e-9)
            );
        }
    }
}
