// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! The matrix X'X that susie_suff_stat() works with, as an operator.
//!
//! susieR materialises X'X as a p x p matrix of doubles. For the usual susie_rss() inputs that
//! matrix is `c * R` with one constant c (n - 1, or 1 when n is not given), so it is kept as the
//! LD matrix R in the precision it was stored in (float32 or float64) and each entry is formed
//! on the fly as fl(c * r): the same double R would have stored, at a fraction of the memory
//! traffic. Everything else (per-variant scaling, a matrix that is not bitwise symmetric) is
//! materialised in doubles exactly as R does it.
//!
//! Products are accumulated in the order of the reference BLAS that R ships:
//!   mul_cols:  X'X %*% b    (dgemv 'N': y += b[j] * column j, j ascending)
//!   mul_rows:  b %*% X'X    (dgemm / dgemv 'T': y[j] += b[i] * X'X[i, j], i ascending)
//! For a bitwise-symmetric matrix the two are the same numbers.
use rayon::prelude::*;

pub enum LdStore { F32(Vec<f32>), F64(Vec<f64>) }

impl LdStore {
    #[inline] pub fn get(&self, p: usize, i: usize, j: usize) -> f64 {
        match self { LdStore::F32(v) => v[i * p + j] as f64, LdStore::F64(v) => v[i * p + j] }
    }
    pub fn len(&self) -> usize { match self { LdStore::F32(v) => v.len(), LdStore::F64(v) => v.len() } }
}

pub enum Kind<'a> {
    /// X'X[i, j] = fl(c * R[i, j]); R bitwise symmetric.
    Scaled { ld: &'a LdStore, c: f64 },
    /// cols[j * p + i] = X'X[i, j]; rows[i * p + j] = X'X[i, j] (absent when bitwise symmetric).
    Dense { cols: Vec<f64>, rows: Option<Vec<f64>> },
}

/// The all-zero row and column that susie_suff_stat(null_weight > 0) appends are not stored:
/// vectors may be one longer than `p_real`, and the extra element meets only zeros.
pub struct XtX<'a> {
    pub p_real: usize,
    pub kind: Kind<'a>,
}

trait Elem: Copy + Sync { fn axpy(o: &mut [f64], line: &[Self], bj: f64, c: f64); }
impl Elem for f32 { #[inline(always)] fn axpy(o: &mut [f64], line: &[f32], bj: f64, c: f64) { crate::simd::axpy_f32(o, line, bj, c) } }
impl Elem for f64 { #[inline(always)] fn axpy(o: &mut [f64], line: &[f64], bj: f64, c: f64) { crate::simd::axpy_f64(o, line, bj, c) } }

/// outs[k][i] = sum over j (ascending) of bs[k][j] * fl(c * lines[j * p + i]), for i < p.
fn axpy_pass<T: Elem>(lines: &[T], p: usize, c: f64, bs: &[&[f64]], outs: &mut [&mut [f64]]) {
    let nthreads = rayon::current_num_threads();
    let chunk = if p >= 6000 && nthreads > 1 { ((p + nthreads - 1) / nthreads).max(1024) } else { p.max(1) };
    let kernel = |start: usize, parts: &mut [&mut [f64]]| {
        for o in parts.iter_mut() { for v in o.iter_mut() { *v = 0.0; } }
        let len = parts[0].len();
        for j in 0..p {
            let line = &lines[j * p + start..j * p + start + len];
            for (o, b) in parts.iter_mut().zip(bs.iter()) {
                let bj = b[j];
                if bj == 0.0 { continue; } // adds +-0 to a sum that started at +0: no effect
                T::axpy(o, line, bj, c);
            }
        }
    };
    if chunk >= p {
        kernel(0, outs);
    } else {
        let mut pieces: Vec<Vec<&mut [f64]>> = (0..(p + chunk - 1) / chunk).map(|_| Vec::new()).collect();
        for o in outs.iter_mut() {
            for (k, part) in o.chunks_mut(chunk).enumerate() { pieces[k].push(part); }
        }
        pieces.par_iter_mut().enumerate().for_each(|(k, parts)| kernel(k * chunk, parts));
    }
}

impl<'a> XtX<'a> {
    #[inline] pub fn get(&self, i: usize, j: usize) -> f64 {
        let p = self.p_real;
        if i >= p || j >= p { return 0.0; }
        match &self.kind {
            Kind::Scaled { ld, c } => c * ld.get(p, i, j),
            Kind::Dense { cols, .. } => cols[j * p + i],
        }
    }

    fn pass(&self, by_rows: bool, bs: &[&[f64]], outs: &mut [&mut [f64]]) {
        let p = self.p_real;
        let bs_real: Vec<&[f64]> = bs.iter().map(|b| &b[..p]).collect();
        let mut tails: Vec<&mut f64> = Vec::new();
        let mut heads: Vec<&mut [f64]> = Vec::new();
        for o in outs.iter_mut() {
            let (h, t) = o.split_at_mut(p);
            heads.push(h);
            if let Some(x) = t.first_mut() { tails.push(x); }
        }
        for t in tails { *t = 0.0; }
        match &self.kind {
            Kind::Scaled { ld, c } => match ld {
                LdStore::F32(v) => axpy_pass(v, p, *c, &bs_real, &mut heads),
                LdStore::F64(v) => axpy_pass(v, p, *c, &bs_real, &mut heads),
            },
            Kind::Dense { cols, rows } => {
                let lines = if by_rows { rows.as_ref().unwrap_or(cols) } else { cols };
                axpy_pass(lines, p, 1.0, &bs_real, &mut heads)
            }
        }
    }

    /// X'X %*% b, one or two right-hand sides in a single pass over the matrix
    pub fn mul_cols(&self, bs: &[&[f64]], outs: &mut [&mut [f64]]) { self.pass(false, bs, outs) }
    /// b %*% X'X
    pub fn mul_rows(&self, bs: &[&[f64]], outs: &mut [&mut [f64]]) { self.pass(true, bs, outs) }

    pub fn is_bitwise_symmetric(&self) -> bool {
        match &self.kind { Kind::Scaled { .. } => true, Kind::Dense { rows, .. } => rows.is_none() }
    }

    /// Materialise from an element function; `rows` is kept only if the result is not symmetric.
    pub fn dense_from<F: Fn(usize, usize) -> f64 + Sync>(p: usize, f: F) -> XtX<'static> {
        let mut cols = vec![0.0f64; p * p];
        cols.par_chunks_mut(p.max(1)).enumerate().for_each(|(j, col)| { for i in 0..p { col[i] = f(i, j); } });
        let symmetric = (0..p).into_par_iter().all(|j| (0..j).all(|i| cols[j * p + i].to_bits() == cols[i * p + j].to_bits()));
        let rows = if symmetric { None } else {
            let mut rows = vec![0.0f64; p * p];
            rows.par_chunks_mut(p.max(1)).enumerate().for_each(|(i, row)| { for j in 0..p { row[j] = cols[j * p + i]; } });
            Some(rows)
        };
        XtX { p_real: p, kind: Kind::Dense { cols, rows } }
    }
}
