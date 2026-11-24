// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! Scalar pieces of R's arithmetic that susieR relies on, reproduced branch for branch.

extern "C" { fn pow(x: f64, y: f64) -> f64; }

pub const M_LN_SQRT_2PI: f64 = 0.918938533204672741780329736406;

/// R: dnorm(x, 0, sigma, log = TRUE), with log(sigma) supplied by the caller (nmath/dnorm.c).
#[inline]
pub fn dnorm_log(x: f64, sigma: f64, ln_sigma: f64) -> f64 {
    if x.is_nan() || sigma.is_nan() { return x + 0.0 + sigma; }
    if sigma < 0.0 { return f64::NAN; }
    if !sigma.is_finite() { return f64::NEG_INFINITY; }
    if !x.is_finite() && x == 0.0 { return f64::NAN; }
    if sigma == 0.0 { return if x == 0.0 { f64::INFINITY } else { f64::NEG_INFINITY }; }
    let x = x / sigma;
    if !x.is_finite() { return f64::NEG_INFINITY; }
    let x = x.abs();
    if x >= 2.0 * f64::MAX.sqrt() { return f64::NEG_INFINITY; }
    -(M_LN_SQRT_2PI + 0.5 * x * x + ln_sigma)
}

/// R: x^(-1)  (arithmetic.c R_pow, which defers to libm pow for finite arguments)
#[inline]
pub fn r_pow_m1(x: f64) -> f64 {
    if x == 1.0 { return 1.0; }
    if x == 0.0 { return f64::INFINITY; }
    if x.is_finite() { return unsafe { pow(x, std::hint::black_box(-1.0)) }; }
    if x.is_nan() { return x; }
    if x > 0.0 { 0.0 } else { -0.0 }
}

/// R: max(x) -- NaN if any element is NaN.
pub fn rmax(x: &[f64]) -> f64 {
    let mut s = f64::NEG_INFINITY;
    let mut nan = false;
    for &v in x { if v.is_nan() { nan = true; } else if v > s { s = v; } }
    if nan { f64::NAN } else { s }
}

/// R: median(x) of a non-empty vector without NaN (stats::median.default).
pub fn rmedian(x: &mut [f64]) -> f64 {
    let n = x.len();
    x.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let half = (n + 1) / 2;
    if n % 2 == 1 { x[half - 1] } else { crate::ld80::mean(&x[half - 1..half + 1]) }
}
