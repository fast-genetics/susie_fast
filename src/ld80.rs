// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! Extended-precision accumulations. R's sum(), colSums(), cumsum() and prod() accumulate in
//! `long double` (80-bit on x86-64) and round to double once at the end; reproducing that exactly
//! needs the same 64-bit-mantissa arithmetic, which Rust does not expose.
//!
//! Two implementations with the same results: `x87` uses the processor's own extended
//! arithmetic through inline assembly (x86-64 only), `soft` computes the same in integer
//! arithmetic and runs anywhere. x86-64 uses `x87` (SUSIE_FAST_LD80=soft forces the other, for
//! testing); every other architecture uses `soft`, so its sums are those of R on x86-64.
//! Windows uses `soft` too: it starts a process with the x87 unit set to 53 bits of precision,
//! so the assembly would not compute in extended precision there.

#[cfg(all(target_arch = "x86_64", not(windows)))]
fn use_soft() -> bool {
    static SOFT: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *SOFT.get_or_init(|| std::env::var("SUSIE_FAST_LD80").map(|v| v == "soft").unwrap_or(false))
}

macro_rules! pick {
    ($name:ident($($arg:expr),*)) => {{
        #[cfg(all(target_arch = "x86_64", not(windows)))]
        if !use_soft() { return x87::$name($($arg),*); }
        soft::$name($($arg),*)
    }};
}

/// Which implementation runs here.
pub fn describe() -> &'static str {
    #[cfg(all(target_arch = "x86_64", not(windows)))]
    if !use_soft() { return "x87"; }
    "software"
}

/// R: sum(x)
pub fn sum(x: &[f64]) -> f64 { pick!(sum(x)) }
/// R: prod(x)
pub fn prod(x: &[f64]) -> f64 { pick!(prod(x)) }
/// R: cumsum(x) -- the running sum stays in extended precision, each element is rounded on store.
pub fn cumsum(x: &[f64], out: &mut [f64]) { pick!(cumsum(x, out)) }
/// (double)((long double)acc / 10^k) for k >= 0, or * 10^-k for k < 0, with 10^|k| exact
/// (|k| <= 27). This is how data.table::fread turns decimal text into a double.
pub fn scale_pow10(acc: u64, k: i32) -> f64 { pick!(scale_pow10(acc, k)) }
/// R: mean(x) -- long-double sum divided by n, then one refinement pass, as R's do_summary does.
pub fn mean(x: &[f64]) -> f64 { pick!(mean(x)) }

/// R: sum(a * b) -- the products are formed in double (as R materialises a * b), then summed.
pub fn sum_prod(a: &[f64], b: &[f64], buf: &mut Vec<f64>) -> f64 {
    buf.clear();
    buf.extend(a.iter().zip(b.iter()).map(|(x, y)| x * y));
    sum(buf)
}

/// The same arithmetic without the x87 unit: a 64-bit significand, every operation rounded to
/// nearest even, one rounding to double at the end. The exponent is not limited, so results
/// differ from x87 only where an intermediate value leaves the range of the 80-bit format
/// (above 2^16384 or below 2^-16382), which sums and products of doubles do not reach in
/// practice. Non-finite input is handled in plain double arithmetic.
#[cfg_attr(all(target_arch = "x86_64", not(windows)), allow(dead_code))]
pub mod soft {
    /// (-1)^neg * m * 2^e, with m == 0 or m >= 2^63
    #[derive(Clone, Copy)]
    struct X { neg: bool, e: i32, m: u64 }
    const ZERO: X = X { neg: false, e: 0, m: 0 };

    fn from_f64(x: f64) -> X {
        let b = x.to_bits();
        let (neg, ex, f) = (b >> 63 != 0, ((b >> 52) & 0x7ff) as i32, b & ((1u64 << 52) - 1));
        if ex == 0 {
            if f == 0 { return X { neg, e: 0, m: 0 }; }
            let lz = f.leading_zeros();
            X { neg, e: -1074 - lz as i32, m: f << lz }
        } else {
            X { neg, e: ex - 1086, m: (f | (1u64 << 52)) << 11 }
        }
    }
    fn from_u64(v: u64) -> X {
        if v == 0 { return ZERO; }
        let lz = v.leading_zeros();
        X { neg: false, e: -(lz as i32), m: v << lz }
    }
    /// m * 2^e (m != 0) rounded to 64 bits. `sticky`: the exact value has a nonzero part below
    /// the last bit of m (callers only set it when m has more than 64 bits).
    fn round(neg: bool, e: i32, m: u128, sticky: bool) -> X {
        let bits = 128 - m.leading_zeros();
        if bits <= 64 {
            debug_assert!(!sticky);
            let sh = 64 - bits;
            return X { neg, e: e - sh as i32, m: (m as u64) << sh };
        }
        let sh = bits - 64;
        let (hi, rem, half) = ((m >> sh) as u64, m & ((1u128 << sh) - 1), 1u128 << (sh - 1));
        let up = rem > half || (rem == half && (sticky || hi & 1 == 1));
        let e = e + sh as i32;
        if !up { return X { neg, e, m: hi }; }
        match hi.checked_add(1) { Some(v) => X { neg, e, m: v }, None => X { neg, e: e + 1, m: 1u64 << 63 } }
    }
    /// a + b rounded to 64 bits, ties to even. Written with 64-bit words because it is the inner
    /// operation of every sum: `lost` holds what b loses below the last bit of a when the two are
    /// aligned, as a fraction of that bit scaled by 2^64.
    fn add(a: X, b: X) -> X {
        const HALF: u64 = 1u64 << 63;
        if a.m == 0 { return if b.m == 0 { X { neg: a.neg && b.neg, e: 0, m: 0 } } else { b }; }
        if b.m == 0 { return a; }
        let (a, b) = if (a.e, a.m) >= (b.e, b.m) { (a, b) } else { (b, a) };
        let d = (a.e - b.e) as u32;
        if d >= 66 { return a; }                          // b is below a quarter of a's last bit
        let (small, lost) = match d {
            0 => (b.m, 0),
            1..=63 => (b.m >> d, b.m << (64 - d)),
            64 => (0, b.m),
            _ => (0, (b.m >> 1) | (b.m & 1)),
        };
        let up = |neg: bool, e: i32, m: u64| match m.checked_add(1) { Some(v) => X { neg, e, m: v }, None => X { neg, e: e + 1, m: HALF } };
        if a.neg == b.neg {
            let (s, carry) = a.m.overflowing_add(small);
            if !carry {
                return if lost > HALF || (lost == HALF && s & 1 == 1) { up(a.neg, a.e, s) } else { X { neg: a.neg, e: a.e, m: s } };
            }
            let m = HALF | (s >> 1);                      // one bit more: s's last bit is dropped
            return if s & 1 == 1 && (lost != 0 || m & 1 == 1) { up(a.neg, a.e + 1, m) } else { X { neg: a.neg, e: a.e + 1, m } };
        }
        let diff = a.m - small - (lost != 0) as u64;      // the exact difference is diff + frac / 2^64
        let mut frac = lost.wrapping_neg();
        if diff == 0 {
            if frac == 0 { return ZERO; }
            let lz = frac.leading_zeros();
            return X { neg: a.neg, e: a.e - 64 - lz as i32, m: frac << lz };
        }
        let lz = diff.leading_zeros();
        let (mut m, mut e) = (diff, a.e);
        if lz > 0 { m = (diff << lz) | (frac >> (64 - lz)); frac <<= lz; e -= lz as i32; }
        if frac > HALF || (frac == HALF && m & 1 == 1) { up(a.neg, e, m) } else { X { neg: a.neg, e, m } }
    }
    fn sub(a: X, b: X) -> X { add(a, X { neg: !b.neg, ..b }) }
    fn mul(a: X, b: X) -> X {
        if a.m == 0 || b.m == 0 { return X { neg: a.neg != b.neg, e: 0, m: 0 }; }
        round(a.neg != b.neg, a.e + b.e, a.m as u128 * b.m as u128, false)
    }
    /// a / b for b != 0
    fn div(a: X, b: X) -> X {
        if a.m == 0 { return X { neg: a.neg != b.neg, e: 0, m: 0 }; }
        let (n, d) = ((a.m as u128) << 64, b.m as u128);
        let (q, r) = (n / d, n % d);                      // 64 or 65 bits
        let (q2, r2) = ((r << 2) / d, (r << 2) % d);      // two more bits, then the rest is sticky
        round(a.neg != b.neg, a.e - b.e - 66, (q << 2) | q2, r2 != 0)
    }
    fn to_f64(x: X) -> f64 {
        let sign = (x.neg as u64) << 63;
        if x.m == 0 { return f64::from_bits(sign); }
        let mut top = x.e + 63;                           // exponent of the leading bit
        if top < -1022 {                                  // the subnormal grid, 2^-1074
            let sh = (-1074 - x.e) as u32;
            if sh > 64 { return f64::from_bits(sign); }
            let m = x.m as u128;
            let (hi, rem, half) = ((m >> sh) as u64, m & ((1u128 << sh) - 1), 1u128 << (sh - 1));
            return f64::from_bits(sign | (hi + (rem > half || (rem == half && hi & 1 == 1)) as u64));
        }
        let (hi, rem) = (x.m >> 11, x.m & 0x7ff);
        let mut r = hi + (rem > 0x400 || (rem == 0x400 && hi & 1 == 1)) as u64;
        if r == 1u64 << 53 { r >>= 1; top += 1; }
        if top > 1023 { return f64::from_bits(sign | (0x7ffu64 << 52)); }
        f64::from_bits(sign | (((top + 1023) as u64) << 52) | (r & ((1u64 << 52) - 1)))
    }
    fn finite(x: &[f64]) -> bool { x.iter().all(|v| v.is_finite()) }

    pub fn sum(x: &[f64]) -> f64 {
        if !finite(x) { return x.iter().fold(0.0, |a, &v| a + v); }
        to_f64(x.iter().fold(ZERO, |a, &v| add(a, from_f64(v))))
    }
    pub fn prod(x: &[f64]) -> f64 {
        if x.is_empty() { return 1.0; }
        if !finite(x) { return x.iter().fold(1.0, |a, &v| a * v); }
        to_f64(x.iter().fold(from_u64(1), |a, &v| mul(a, from_f64(v))))
    }
    pub fn cumsum(x: &[f64], out: &mut [f64]) {
        assert_eq!(x.len(), out.len());
        if !finite(x) { let mut a = 0.0; for (o, &v) in out.iter_mut().zip(x) { a += v; *o = a; } return; }
        let mut a = ZERO;
        for (o, &v) in out.iter_mut().zip(x) { a = add(a, from_f64(v)); *o = to_f64(a); }
    }
    pub fn scale_pow10(acc: u64, k: i32) -> f64 {
        assert!(k.abs() <= 27 && acc < (1u64 << 63));
        let (ten, mut p) = (from_u64(10), from_u64(1));
        for _ in 0..k.unsigned_abs() { p = mul(p, ten); }
        to_f64(if k > 0 { div(from_u64(acc), p) } else { mul(from_u64(acc), p) })
    }
    pub fn mean(x: &[f64]) -> f64 {
        if x.is_empty() { return f64::NAN; }
        let n = x.len() as f64;
        if !finite(x) { let m = x.iter().fold(0.0, |a, &v| a + v) / n; return m + x.iter().fold(0.0, |a, &v| a + (v - m)) / n; }
        let nx = from_u64(x.len() as u64);
        let m = div(x.iter().fold(ZERO, |a, &v| add(a, from_f64(v))), nx);
        let t = x.iter().fold(ZERO, |a, &v| add(a, sub(from_f64(v), m)));
        to_f64(add(div(t, nx), m))
    }
}

/// The x87 unit itself.
#[cfg(all(target_arch = "x86_64", not(windows)))]
mod x87 {
    use std::arch::asm;

    macro_rules! x87_clobbers {
        ($($body:tt)*) => {
            asm!($($body)*,
                out("st(0)") _, out("st(1)") _, out("st(2)") _, out("st(3)") _,
                out("st(4)") _, out("st(5)") _, out("st(6)") _, out("st(7)") _,
                options(nostack))
        };
    }

    /// R: sum(x)
    pub fn sum(x: &[f64]) -> f64 {
        let mut out: f64 = 0.0;
        if x.is_empty() { return 0.0; }
        unsafe {
            x87_clobbers!(
                "fldz",
                "2:",
                "fadd qword ptr [{p}]",
                "add {p}, 8",
                "dec {n}",
                "jnz 2b",
                "fstp qword ptr [{o}]",
                p = inout(reg) x.as_ptr() => _,
                n = inout(reg) x.len() => _,
                o = in(reg) &mut out as *mut f64
            );
        }
        out
    }

    /// R: prod(x)
    pub fn prod(x: &[f64]) -> f64 {
        let mut out: f64 = 1.0;
        if x.is_empty() { return 1.0; }
        unsafe {
            x87_clobbers!(
                "fld1",
                "2:",
                "fmul qword ptr [{p}]",
                "add {p}, 8",
                "dec {n}",
                "jnz 2b",
                "fstp qword ptr [{o}]",
                p = inout(reg) x.as_ptr() => _,
                n = inout(reg) x.len() => _,
                o = in(reg) &mut out as *mut f64
            );
        }
        out
    }

    /// R: cumsum(x) -- the running sum stays in extended precision, each element is rounded on store.
    pub fn cumsum(x: &[f64], out: &mut [f64]) {
        assert_eq!(x.len(), out.len());
        if x.is_empty() { return; }
        unsafe {
            x87_clobbers!(
                "fldz",
                "2:",
                "fadd qword ptr [{p}]",
                "fst qword ptr [{o}]",
                "add {p}, 8",
                "add {o}, 8",
                "dec {n}",
                "jnz 2b",
                "fstp st(0)",
                p = inout(reg) x.as_ptr() => _,
                o = inout(reg) out.as_mut_ptr() => _,
                n = inout(reg) x.len() => _
            );
        }
    }

    /// (double)((long double)acc / 10^k) for k >= 0, or * 10^-k for k < 0, with 10^|k| exact
    /// (|k| <= 27). This is how data.table::fread turns decimal text into a double.
    pub fn scale_pow10(acc: u64, k: i32) -> f64 {
        assert!(k.abs() <= 27 && acc < (1u64 << 63));
        let mut out: f64 = 0.0;
        let ten: f32 = 10.0;
        let acc_i = acc as i64;
        unsafe {
            x87_clobbers!(
                "fild qword ptr [{a}]",
                "fld1",
                "test {n}, {n}",
                "jz 3f",
                "2:",
                "fmul dword ptr [{t}]",
                "dec {n}",
                "jnz 2b",
                "3:",
                "test {d}, {d}",
                "jz 4f",
                "fdivp st(1), st(0)",
                "jmp 5f",
                "4:",
                "fmulp st(1), st(0)",
                "5:",
                "fstp qword ptr [{o}]",
                a = in(reg) &acc_i as *const i64,
                t = in(reg) &ten as *const f32,
                n = inout(reg) k.unsigned_abs() as u64 => _,
                d = in(reg) (k > 0) as u64,
                o = in(reg) &mut out as *mut f64
            );
        }
        out
    }

    /// R: mean(x) -- long-double sum divided by n, then one refinement pass, as R's do_summary does.
    pub fn mean(x: &[f64]) -> f64 {
        let mut out: f64 = f64::NAN;
        if x.is_empty() { return out; }
        let n = x.len() as i64;
        unsafe {
            x87_clobbers!(
                "fldz",
                "mov {q}, {p}",
                "mov {c}, {n}",
                "2:",
                "fadd qword ptr [{q}]",
                "add {q}, 8",
                "dec {c}",
                "jnz 2b",
                "fild qword ptr [{np}]",
                "fdivp st(1), st(0)",
                "fldz",
                "mov {q}, {p}",
                "mov {c}, {n}",
                "3:",
                "fld qword ptr [{q}]",
                "fsub st(0), st(2)",
                "faddp st(1), st(0)",
                "add {q}, 8",
                "dec {c}",
                "jnz 3b",
                "fild qword ptr [{np}]",
                "fdivp st(1), st(0)",
                "faddp st(1), st(0)",
                "fstp qword ptr [{o}]",
                p = in(reg) x.as_ptr(),
                n = in(reg) x.len(),
                q = out(reg) _,
                c = out(reg) _,
                np = in(reg) &n as *const i64,
                o = in(reg) &mut out as *mut f64
            );
        }
        out
    }
}

#[cfg(all(test, target_arch = "x86_64", not(windows)))]
mod tests {
    use super::{soft, x87};
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; self.0 }
        /// a double of any size: mostly ordinary, sometimes tiny, huge, subnormal, zero or a near-copy
        fn value(&mut self, prev: f64) -> f64 {
            let r = self.next();
            let sign = if r & 1 == 0 { 1.0 } else { -1.0 };
            let frac = (self.next() >> 11) as f64 / (1u64 << 53) as f64 + 0.5;
            match (r >> 1) % 16 {
                0 => 0.0,
                1 => -prev,
                2 => -prev * (1.0 + f64::EPSILON),
                3 => f64::from_bits(self.next() & ((1u64 << 52) - 1)) * sign,                 // subnormal
                4 => sign * frac * 2f64.powi(((self.next() % 2000) as i32) - 1000),
                5 => f64::from_bits(self.next() & !(0x7ffu64 << 52) | ((self.next() % 2046 + 1) << 52)),  // any finite
                6 => sign * (self.next() % 1000) as f64,
                _ => sign * frac * 2f64.powi(((self.next() % 60) as i32) - 30),
            }
        }
    }
    fn same(a: f64, b: f64, what: &str, x: &[f64]) { assert!(a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan()), "{what}: x87 {a:e} software {b:e} for {x:?}"); }

    #[test]
    fn software_equals_x87() {
        let mut g = Rng(0x9e3779b97f4a7c15);
        for round in 0..400_000 {
            let n = 1 + (g.next() % if round % 50 == 0 { 300 } else { 12 }) as usize;
            let mut x = Vec::with_capacity(n);
            let mut prev = 1.0;
            for _ in 0..n { prev = g.value(prev); x.push(prev); }
            same(x87::sum(&x), soft::sum(&x), "sum", &x);
            same(x87::mean(&x), soft::mean(&x), "mean", &x);
            let (mut a, mut b) = (vec![0.0; n], vec![0.0; n]);
            x87::cumsum(&x, &mut a); soft::cumsum(&x, &mut b);
            for (u, v) in a.iter().zip(&b) { same(*u, *v, "cumsum", &x); }
            // products stay inside the range of the 80-bit format
            let y: Vec<f64> = x.iter().take(8).map(|v| if v.abs() > 1e-150 && v.abs() < 1e150 { *v } else { 1.5 }).collect();
            same(x87::prod(&y), soft::prod(&y), "prod", &y);
            let p: Vec<f64> = x.iter().map(|v| (v.abs() % 1.0).min(1.0)).collect();           // probabilities, as susieR multiplies
            same(x87::prod(&p), soft::prod(&p), "prod of probabilities", &p);
        }
    }

    #[test]
    fn software_scale_pow10_equals_x87() {
        let mut g = Rng(0x2545f4914f6cdd1d);
        for _ in 0..2_000_000 {
            let acc = g.next() >> (1 + g.next() % 60);
            let k = (g.next() % 55) as i32 - 27;
            let (a, b) = (x87::scale_pow10(acc, k), soft::scale_pow10(acc, k));
            assert_eq!(a.to_bits(), b.to_bits(), "scale_pow10({acc}, {k}): x87 {a:e} software {b:e}");
        }
    }
}
