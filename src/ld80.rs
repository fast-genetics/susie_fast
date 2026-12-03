// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! Extended-precision accumulations. R's sum(), colSums(), cumsum(), prod() and mean()
//! accumulate in `long double` (80-bit on x86-64) and round to double once at the end;
//! reproducing that exactly needs the same 64-bit-mantissa arithmetic, which Rust does not
//! expose. The arithmetic is fast_core's (`fast_base::ld`, `fast_base::f80`): on x86-64 outside
//! Windows the loops run on the processor's x87 unit, everywhere else the same is computed in
//! integers, with the same bits.
use fast_base::f80::F80;

/// Which implementation runs here.
pub fn describe() -> &'static str {
    if cfg!(all(target_arch = "x86_64", not(windows))) { "x87" } else { "software" }
}

/// R: sum(x)
#[inline]
pub fn sum(x: &[f64]) -> f64 { fast_base::ld::sum(x).to_f64() }
/// R: prod(x)
#[inline]
pub fn prod(x: &[f64]) -> f64 { fast_base::ld::prod(x).to_f64() }
/// R: cumsum(x) -- the running sum stays in extended precision, each element is rounded on store.
#[inline]
pub fn cumsum(x: &[f64], out: &mut [f64]) { fast_base::ld::cumsum(x, out); }
/// R: mean(x) -- long-double sum divided by n, then one refinement pass, as R's do_summary does.
#[inline]
pub fn mean(x: &[f64]) -> f64 { fast_rstats::stats::mean(x) }

/// (double)((long double)acc / 10^k) for k >= 0, or * 10^-k for k < 0, with 10^|k| exact
/// (|k| <= 27). This is how data.table::fread turns decimal text into a double.
pub fn scale_pow10(acc: u64, k: i32) -> f64 {
    assert!(k.abs() <= 27 && acc < (1u64 << 63));
    static POW10: std::sync::OnceLock<[F80; 28]> = std::sync::OnceLock::new();
    let p = POW10.get_or_init(|| {
        let mut t = [F80::from_u64(1); 28];
        for i in 1..28 { t[i] = t[i - 1].mul(F80::from_u64(10)); }
        t
    })[k.unsigned_abs() as usize];
    let a = F80::from_u64(acc);
    (if k > 0 { a.div(p) } else { a.mul(p) }).to_f64()
}

/// R: sum(a * b) -- the products are formed in double (as R materialises a * b), then summed.
pub fn sum_prod(a: &[f64], b: &[f64], buf: &mut Vec<f64>) -> f64 {
    buf.clear();
    buf.extend(a.iter().zip(b.iter()).map(|(x, y)| x * y));
    sum(buf)
}

#[cfg(test)]
mod tests {
    /// Values R gives on x86-64 (the same as `selftest` checks).
    #[test]
    fn as_r() {
        assert_eq!(super::mean(&[0.1, 0.7]).to_bits(), 0.39999999999999997f64.to_bits());
        assert_eq!(super::sum(&[0.1, 0.2, 0.3]).to_bits(), 0.6f64.to_bits());
        assert_eq!(super::scale_pow10(123456789012345678, 17).to_bits(), 1.2345678901234568f64.to_bits());
        assert_eq!(super::scale_pow10(5, -3), 5000.0);
    }
}
