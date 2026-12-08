//! Exact R 4.3/4.4 `write.table` / `as.character` / `formatReal` numeric formatting
//! (`digits = 15`, `scipen = 0`).
//!
//! Reproduces R's `StringFromReal` -> `formatReal(x, n=1)` width comparison (`wF > wE`),
//! special value handling (`NaN -> NA`, `-0.0 -> 0`), and minimum 2-digit signed exponent.

use std::fmt::Write as _;

/// Format an `f64` identically to R's `as.character(x)` / `write.table(..., quote = FALSE)`
/// under default `options(digits = 15, scipen = 0)` (used by `StringFromReal` in R).
pub fn format_r_double(x: f64) -> String {
    let mut out = String::with_capacity(24);
    write_r_double(&mut out, x);
    out
}

/// Append the R-formatted double into an existing `String` buffer.
pub fn write_r_double(out: &mut String, x: f64) {
    if x.is_nan() {
        out.push_str("NA");
        return;
    }
    if x.is_infinite() {
        if x.is_sign_negative() {
            out.push_str("-Inf");
        } else {
            out.push_str("Inf");
        }
        return;
    }
    if x == 0.0 {
        out.push('0');
        return;
    }

    let neg = x < 0.0;
    let ax = x.abs();

    // Exact IEEE-754 round-to-nearest-even to 15 significant digits (1 + 14 decimals).
    let mut sci_buf = String::with_capacity(24);
    let _ = write!(&mut sci_buf, "{ax:.14e}");
    let (mant, exp_str) = sci_buf
        .split_once('e')
        .expect("scientific format always contains 'e'");
    let k: i32 = exp_str.parse().expect("valid exponent");

    let mut digits = [0u8; 15];
    let mut n = 0usize;
    for b in mant.bytes() {
        if b != b'.' {
            digits[n] = b;
            n += 1;
        }
    }
    debug_assert_eq!(n, 15);

    let mut nsig = 15usize;
    while nsig > 1 && digits[nsig - 1] == b'0' {
        nsig -= 1;
    }

    let neg_len: i32 = i32::from(neg);
    let left: i32 = (k + 1).max(1);
    let right: i32 = (nsig as i32 - 1 - k).max(0);
    let w_f: i32 = neg_len + left + if right > 0 { 1 + right } else { 0 };

    let m: i32 = nsig as i32 - 1;
    let w_exp: i32 = if k.abs() >= 100 { 5 } else { 4 };
    let w_e: i32 = neg_len + 1 + if m > 0 { 1 + m } else { 0 } + w_exp;

    if neg {
        out.push('-');
    }

    if w_f > w_e {
        // Scientific notation: d[.ddd]e±dd
        out.push(digits[0] as char);
        if nsig > 1 {
            out.push('.');
            for &d in &digits[1..nsig] {
                out.push(d as char);
            }
        }
        out.push('e');
        if k >= 0 {
            out.push('+');
        } else {
            out.push('-');
        }
        let abs_k = k.unsigned_abs();
        if abs_k < 10 {
            out.push('0');
        }
        let _ = write!(out, "{abs_k}");
    } else if k >= 0 {
        let int_digits = (k + 1) as usize;
        if int_digits >= nsig {
            for &d in &digits[..nsig] {
                out.push(d as char);
            }
            for _ in 0..(int_digits - nsig) {
                out.push('0');
            }
        } else {
            for &d in &digits[..int_digits] {
                out.push(d as char);
            }
            out.push('.');
            for &d in &digits[int_digits..nsig] {
                out.push(d as char);
            }
        }
    } else {
        out.push_str("0.");
        let leading_zeros = (-k - 1) as usize;
        for _ in 0..leading_zeros {
            out.push('0');
        }
        for &d in &digits[..nsig] {
            out.push(d as char);
        }
    }
}

/// Format an `f64` using Python's `"%.4f"` round-half-to-even semantics (matching
/// `infer_experiment.py`). Rust's `{:.4}` already performs IEEE round-half-to-even.
pub fn format_py_f4(x: f64) -> String {
    format!("{x:.4}")
}

/// Format an `f64` using Python's `"%.2f"` round-half-to-even semantics (matching
/// `read_distribution.py`).
pub fn format_py_f2(x: f64) -> String {
    format!("{x:.2}")
}

/// Python `round(x)` (banker's rounding: round half to even) to integer `i64`.
pub fn py_round(x: f64) -> i64 {
    x.round_ties_even() as i64
}

/// 106-bit double-double (`hi + lo`) accumulator matching R's `LDOUBLE` (`float128` on
/// aarch64 Linux) used internally by `mean()`, `var()`/`sd()`, `colSums()`, and `rowMeans()`.
#[derive(Clone, Copy, Debug, Default)]
pub struct DoubleDouble {
    pub hi: f64,
    pub lo: f64,
}

impl DoubleDouble {
    pub const ZERO: Self = Self { hi: 0.0, lo: 0.0 };

    #[inline]
    pub const fn from_f64(x: f64) -> Self {
        Self { hi: x, lo: 0.0 }
    }

    /// Exact Knuth `TwoSum` of two `f64` values.
    #[inline]
    fn two_sum(a: f64, b: f64) -> (f64, f64) {
        let s = a + b;
        let bb = s - a;
        let err = (a - (s - bb)) + (b - bb);
        (s, err)
    }

    /// Quick two-sum assuming `|a| >= |b|`.
    #[inline]
    fn quick_two_sum(a: f64, b: f64) -> (f64, f64) {
        let s = a + b;
        let err = b - (s - a);
        (s, err)
    }

    /// Exact `TwoProd` using hardware FMA (`f64::mul_add`).
    #[inline]
    fn two_prod(a: f64, b: f64) -> (f64, f64) {
        let p = a * b;
        let err = a.mul_add(b, -p);
        (p, err)
    }

    /// Add an `f64` into this double-double accumulator.
    #[inline]
    pub fn add_f64(&mut self, b: f64) {
        let (s, e) = Self::two_sum(self.hi, b);
        let (hi, lo) = Self::quick_two_sum(s, self.lo + e);
        self.hi = hi;
        self.lo = lo;
    }

    /// Divide this `DoubleDouble` by an `f64`.
    #[inline]
    pub fn div_f64(self, b: f64) -> Self {
        let q1 = self.hi / b;
        let (p1, p2) = Self::two_prod(q1, b);
        let r = self - Self { hi: p1, lo: p2 };
        let q2 = r.hi / b;
        let (hi, lo) = Self::quick_two_sum(q1, q2);
        Self { hi, lo }
    }

    /// Square root of a non-negative `DoubleDouble`.
    #[inline]
    pub fn sqrt(self) -> Self {
        if self.hi <= 0.0 {
            return Self::ZERO;
        }
        let x = self.hi.sqrt();
        let (p1, p2) = Self::two_prod(x, x);
        let r = self - Self { hi: p1, lo: p2 };
        let dx = r.hi / (2.0 * x);
        let (hi, lo) = Self::quick_two_sum(x, dx);
        Self { hi, lo }
    }

    #[inline]
    pub fn to_f64(self) -> f64 {
        self.hi + self.lo
    }
}

impl std::ops::Add for DoubleDouble {
    type Output = Self;
    #[inline]
    fn add(self, other: Self) -> Self {
        let (s1, s2) = Self::two_sum(self.hi, other.hi);
        let (t1, t2) = Self::two_sum(self.lo, other.lo);
        let (s1, s2) = Self::quick_two_sum(s1, s2 + t1);
        let (hi, lo) = Self::quick_two_sum(s1, s2 + t2);
        Self { hi, lo }
    }
}

impl std::ops::Sub for DoubleDouble {
    type Output = Self;
    #[inline]
    fn sub(self, other: Self) -> Self {
        self + Self {
            hi: -other.hi,
            lo: -other.lo,
        }
    }
}

impl std::ops::Mul for DoubleDouble {
    type Output = Self;
    #[inline]
    fn mul(self, other: Self) -> Self {
        let (p, e) = Self::two_prod(self.hi, other.hi);
        let e = e + self.hi * other.lo + self.lo * other.hi;
        let (hi, lo) = Self::quick_two_sum(p, e);
        Self { hi, lo }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn special_values() {
        assert_eq!(format_r_double(f64::NAN), "NA");
        assert_eq!(format_r_double(f64::INFINITY), "Inf");
        assert_eq!(format_r_double(f64::NEG_INFINITY), "-Inf");
        assert_eq!(format_r_double(0.0), "0");
        assert_eq!(format_r_double(-0.0), "0");
    }

    #[test]
    fn boundary_cases_verified_against_r_4_3_3() {
        assert_eq!(format_r_double(0.0009), "9e-04");
        assert_eq!(format_r_double(0.00011), "0.00011");
        assert_eq!(format_r_double(-0.0009), "-9e-04");
        assert_eq!(format_r_double(-0.00011), "-0.00011");

        assert_eq!(format_r_double(10000.0), "10000");
        assert_eq!(format_r_double(100000.0), "1e+05");
        assert_eq!(format_r_double(100001.0), "100001");
        assert_eq!(format_r_double(1000000.1), "1000000.1");

        assert_eq!(format_r_double(1e14), "1e+14");
        assert_eq!(format_r_double(99999999999999.0), "99999999999999");

        // Golden values from TIER0 outputs
        assert_eq!(format_r_double(30.4161001206504), "30.4161001206504");
        assert_eq!(format_r_double(17.5), "17.5");
        assert_eq!(format_r_double(53.1366766211872), "53.1366766211872");
        assert_eq!(
            format_r_double(0.000266831784658596),
            "0.000266831784658596"
        );
        assert_eq!(format_r_double(6.90622945296315), "6.90622945296315");
    }

    #[test]
    fn small_and_large_exponents() {
        assert_eq!(format_r_double(1e-100), "1e-100");
        assert_eq!(format_r_double(1.25e-100), "1.25e-100");
        assert_eq!(format_r_double(1e100), "1e+100");
        assert_eq!(format_r_double(1.5e-5), "1.5e-05");
        assert_eq!(format_r_double(1.0 / 3.0), "0.333333333333333");
        assert_eq!(format_r_double(2.0 / 3.0), "0.666666666666667");
    }
}
