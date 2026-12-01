// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! Hot inner loops. On x86-64 they are compiled three times (AVX-512, AVX2, plain) and chosen at
//! run time, so one binary runs on any x86-64 machine and uses what the CPU offers. On every
//! other architecture there is one version, which the compiler vectorises with what the target
//! always has (NEON on arm64). The arithmetic is the same in every version: Rust never fuses a
//! multiply and an add on its own, and vectorising an elementwise loop does not change a single
//! rounding.
#[cfg(target_arch = "x86_64")]
use std::sync::atomic::{AtomicU8, Ordering};

#[cfg(target_arch = "x86_64")]
static LEVEL: AtomicU8 = AtomicU8::new(0);

/// 3 = AVX-512 (F, BW, DQ, VL), 2 = AVX2 + FMA, 1 = baseline. SUSIE_FAST_SIMD=1|2|3 caps it.
/// Always 1 off x86-64.
#[cfg(not(target_arch = "x86_64"))]
pub fn level() -> u8 { 1 }
#[cfg(target_arch = "x86_64")]
pub fn level() -> u8 {
    let l = LEVEL.load(Ordering::Relaxed);
    if l != 0 { return l; }
    let mut l = 1u8;
    if is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma") && is_x86_feature_detected!("bmi2") && is_x86_feature_detected!("popcnt") { l = 2; }
    if l == 2 && is_x86_feature_detected!("avx512f") && is_x86_feature_detected!("avx512bw") && is_x86_feature_detected!("avx512dq") && is_x86_feature_detected!("avx512vl") { l = 3; }
    if let Ok(cap) = std::env::var("SUSIE_FAST_SIMD") { if let Ok(c) = cap.parse::<u8>() { l = l.min(c.max(1)); } }
    LEVEL.store(l, Ordering::Relaxed);
    l
}

#[cfg(target_arch = "x86_64")]
pub fn has_vpopcnt() -> bool { level() == 3 && is_x86_feature_detected!("avx512vpopcntdq") }
#[cfg(not(target_arch = "x86_64"))]
pub fn has_vpopcnt() -> bool { false }

#[cfg(not(target_arch = "x86_64"))]
macro_rules! dispatch {
    ($(#[$m:meta])* $name:ident, $body:ident, ($($arg:ident : $ty:ty),*) $(-> $ret:ty)?) => {
        $(#[$m])*
        #[inline]
        pub fn $name($($arg: $ty),*) $(-> $ret)? { $body($($arg),*) }
    };
}
#[cfg(target_arch = "x86_64")]
macro_rules! dispatch {
    ($(#[$m:meta])* $name:ident, $body:ident, ($($arg:ident : $ty:ty),*) $(-> $ret:ty)?) => {
        $(#[$m])*
        #[inline]
        pub fn $name($($arg: $ty),*) $(-> $ret)? {
            #[target_feature(enable = "avx512f,avx512bw,avx512dq,avx512vl,avx2,fma,bmi2,popcnt")]
            unsafe fn v512($($arg: $ty),*) $(-> $ret)? { $body($($arg),*) }
            #[target_feature(enable = "avx2,fma,bmi2,popcnt")]
            unsafe fn v2($($arg: $ty),*) $(-> $ret)? { $body($($arg),*) }
            match level() { 3 => unsafe { v512($($arg),*) }, 2 => unsafe { v2($($arg),*) }, _ => $body($($arg),*) }
        }
    };
}

/// fl(b * v) for a SUBNORMAL b, without touching subnormal arithmetic (which traps to microcode
/// and costs ~150 cycles per multiply; alpha * mu underflows into that range for the variants
/// far from a strong signal, and a matrix-vector product multiplies each of them by a whole
/// column). `m` is b's significand as a signed integer-valued double, so b = m * 2^-1074
/// exactly. The real product m * v is rounded once, to an integer (the subnormal grid) or, if it
/// reaches 2^52, to 53 bits (a normal result) -- exactly what the hardware multiply returns.
#[inline(always)]
fn subnormal_mul(m: f64, v: f64) -> f64 {
    const TWO52: f64 = 4503599627370496.0;
    const TWO_M537: f64 = 2.2227587494850775e-162; // 2^-537, applied twice = 2^-1074
    let q = m * v;                     // correctly rounded to 53 bits
    let e = m.mul_add(v, -q);          // exact residual
    let r0 = q.round_ties_even();
    let fl = q.floor();
    let half = (q - q.trunc()).abs() == 0.5;
    // on an exact .5 the residual decides; otherwise q and the real product round the same way
    let r = if half && e != 0.0 { if e > 0.0 { fl + 1.0 } else { fl } } else { r0 };
    let sign = (m.to_bits() ^ v.to_bits()) & (1u64 << 63);
    let small = f64::from_bits((r.abs() as u64) | sign);
    let normal = (q * TWO_M537) * TWO_M537;
    if q.abs() >= TWO52 { normal } else { small }
}

#[inline(always)]
fn subnormal_parts(bj: f64) -> f64 {
    let mag = (bj.to_bits() & ((1u64 << 52) - 1)) as f64;
    if bj < 0.0 { -mag } else { mag }
}

#[inline(always)]
fn axpy_f32_body(o: &mut [f64], line: &[f32], bj: f64, c: f64) {
    if bj.is_subnormal() {
        let m = subnormal_parts(bj);
        for (x, &r) in o.iter_mut().zip(line.iter()) { *x += subnormal_mul(m, c * (r as f64)); }
    } else {
        for (x, &r) in o.iter_mut().zip(line.iter()) { *x += bj * (c * (r as f64)); }
    }
}
#[inline(always)]
fn axpy_f64_body(o: &mut [f64], line: &[f64], bj: f64, c: f64) {
    if bj.is_subnormal() {
        let m = subnormal_parts(bj);
        for (x, &r) in o.iter_mut().zip(line.iter()) { *x += subnormal_mul(m, c * r); }
    } else {
        for (x, &r) in o.iter_mut().zip(line.iter()) { *x += bj * (c * r); }
    }
}
dispatch!(
    /// o[i] += bj * fl(c * line[i])
    axpy_f32, axpy_f32_body, (o: &mut [f64], line: &[f32], bj: f64, c: f64));
dispatch!(axpy_f64, axpy_f64_body, (o: &mut [f64], line: &[f64], bj: f64, c: f64));

#[inline(always)]
fn count_bits3_body(lo: &mut [u8], hi: &mut [u8], both: &mut [u8], src: &[u8], m1: u8, m2: u8) {
    let m3 = m1 | m2;
    for (((l, h), b), &v) in lo.iter_mut().zip(hi.iter_mut()).zip(both.iter_mut()).zip(src.iter()) {
        *l += (v & m1 != 0) as u8; *h += (v & m2 != 0) as u8; *b += (v & m3 == m3) as u8;
    }
}
dispatch!(
    /// per byte of src: count whether bit m1 is set, bit m2 is set, and both are
    count_bits3, count_bits3_body, (lo: &mut [u8], hi: &mut [u8], both: &mut [u8], src: &[u8], m1: u8, m2: u8));

#[inline(always)]
fn lbf_uniform_body(lbf: &mut [f64], betahat: &[f64], dn0: &[f64], sd1: f64, ln1: f64) -> bool {
    const C: f64 = crate::rmath::M_LN_SQRT_2PI;
    let big = 2.0 * f64::MAX.sqrt();
    let mut special = false;
    for ((o, &b), &d0) in lbf.iter_mut().zip(betahat.iter()).zip(dn0.iter()) {
        let x = (b / sd1).abs();
        special |= !(x < big);
        *o = -(C + 0.5 * x * x + ln1) - d0;
    }
    special
}
dispatch!(
    /// lbf[i] = dnorm(betahat[i], 0, sd1, log = TRUE) - dn0[i] for a finite sd1 > 0, by the plain
    /// formula. Returns true if some element needs dnorm's special cases (NaN, infinite or huge
    /// argument); the caller then redoes the vector element by element.
    lbf_uniform, lbf_uniform_body, (lbf: &mut [f64], betahat: &[f64], dn0: &[f64], sd1: f64, ln1: f64) -> bool);

pub type DotFn = unsafe fn(&[u64], &[u64], &[u64], &[u64]) -> i64;

/// sum over samples of x_a * x_b from bit-planes (het, hom): c(het&het) + 2 c(het&hom | hom&het) + 4 c(hom&hom)
#[inline(always)]
fn dot_body(het_a: &[u64], hom_a: &[u64], het_b: &[u64], hom_b: &[u64]) -> i64 {
    let (mut c1, mut c2, mut c4) = (0u64, 0u64, 0u64);
    for k in 0..het_a.len() {
        c1 += (het_a[k] & het_b[k]).count_ones() as u64;
        c2 += ((het_a[k] & hom_b[k]) | (hom_a[k] & het_b[k])).count_ones() as u64;
        c4 += (hom_a[k] & hom_b[k]).count_ones() as u64;
    }
    (c1 + 2 * c2 + 4 * c4) as i64
}
unsafe fn dot_plain(a: &[u64], b: &[u64], c: &[u64], d: &[u64]) -> i64 { dot_body(a, b, c, d) }
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,popcnt,bmi2")]
unsafe fn dot_avx2(a: &[u64], b: &[u64], c: &[u64], d: &[u64]) -> i64 { dot_body(a, b, c, d) }
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f,avx512vpopcntdq")]
unsafe fn dot_avx512(het_a: &[u64], hom_a: &[u64], het_b: &[u64], hom_b: &[u64]) -> i64 {
    use std::arch::x86_64::*;
    let (mut a1, mut a2, mut a4) = (_mm512_setzero_si512(), _mm512_setzero_si512(), _mm512_setzero_si512());
    for k in 0..het_a.len() / 8 {
        let ha = _mm512_loadu_si512(het_a.as_ptr().add(8 * k) as *const _);
        let oa = _mm512_loadu_si512(hom_a.as_ptr().add(8 * k) as *const _);
        let hb = _mm512_loadu_si512(het_b.as_ptr().add(8 * k) as *const _);
        let ob = _mm512_loadu_si512(hom_b.as_ptr().add(8 * k) as *const _);
        a1 = _mm512_add_epi64(a1, _mm512_popcnt_epi64(_mm512_and_si512(ha, hb)));
        a2 = _mm512_add_epi64(a2, _mm512_popcnt_epi64(_mm512_or_si512(_mm512_and_si512(ha, ob), _mm512_and_si512(oa, hb))));
        a4 = _mm512_add_epi64(a4, _mm512_popcnt_epi64(_mm512_and_si512(oa, ob)));
    }
    _mm512_reduce_add_epi64(_mm512_add_epi64(a1, _mm512_add_epi64(_mm512_slli_epi64(a2, 1), _mm512_slli_epi64(a4, 2))))
}

/// The dot kernel for this CPU. Plane lengths are multiples of 8 words.
#[cfg(target_arch = "x86_64")]
pub fn dot_fn() -> DotFn {
    if has_vpopcnt() { dot_avx512 } else if level() >= 2 { dot_avx2 } else { dot_plain }
}
#[cfg(not(target_arch = "x86_64"))]
pub fn dot_fn() -> DotFn { dot_plain }

pub fn describe() -> &'static str {
    match (level(), has_vpopcnt()) { (3, true) => "AVX-512 with VPOPCNTDQ", (3, false) => "AVX-512", (2, _) => "AVX2", _ => if cfg!(target_arch = "x86_64") { "baseline x86-64" } else if cfg!(target_arch = "aarch64") { "arm64 (NEON)" } else { "portable" } }
}
