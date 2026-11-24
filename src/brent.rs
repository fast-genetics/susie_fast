// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! Port of R's Brent_fmin (src/library/stats/src/optimize.c), which is what
//! optim(method = "Brent") runs through optimize(). Same operations in the same order.
pub fn brent_fmin<F: FnMut(f64) -> f64>(ax: f64, bx: f64, mut f: F, tol: f64) -> f64 {
    let c = (3.0 - 5.0f64.sqrt()) * 0.5;
    let eps = f64::EPSILON.sqrt();
    let (mut a, mut b) = (ax, bx);
    let mut v = a + c * (b - a);
    let mut w = v;
    let mut x = v;
    let mut d = 0.0f64;
    let mut e = 0.0f64;
    let mut fx = f(x);
    let mut fv = fx;
    let mut fw = fx;
    let tol3 = tol / 3.0;
    loop {
        let xm = (a + b) * 0.5;
        let tol1 = eps * x.abs() + tol3;
        let t2 = tol1 * 2.0;
        if (x - xm).abs() <= t2 - (b - a) * 0.5 { break; }
        let mut p = 0.0f64;
        let mut q = 0.0f64;
        let mut r = 0.0f64;
        if e.abs() > tol1 {
            r = (x - w) * (fx - fv);
            q = (x - v) * (fx - fw);
            p = (x - v) * q - (x - w) * r;
            q = (q - r) * 2.0;
            if q > 0.0 { p = -p; } else { q = -q; }
            r = e;
            e = d;
        }
        let u;
        if p.abs() >= (q * 0.5 * r).abs() || p <= q * (a - x) || p >= q * (b - x) {
            if x < xm { e = b - x; } else { e = a - x; }
            d = c * e;
        } else {
            d = p / q;
            let u0 = x + d;
            if u0 - a < t2 || b - u0 < t2 {
                d = tol1;
                if x >= xm { d = -d; }
            }
        }
        if d.abs() >= tol1 { u = x + d; } else if d > 0.0 { u = x + tol1; } else { u = x - tol1; }
        let fu = f(u);
        if fu <= fx {
            if u < x { b = x; } else { a = x; }
            v = w; w = x; x = u;
            fv = fw; fw = fx; fx = fu;
        } else {
            if u < x { a = u; } else { b = u; }
            if fu <= fw || w == x {
                v = w; fv = fw;
                w = u; fw = fu;
            } else if fu <= fv || v == x || v == w {
                v = u; fv = fu;
            }
        }
    }
    x
}
