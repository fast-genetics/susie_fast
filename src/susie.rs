// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! susieR's summary-statistics code path, reproduced operation for operation:
//! susie_rss() -> susie_suff_stat() -> update_each_effect_ss() / single_effect_regression_ss() /
//! optimize_prior_variance() / get_objective_ss() / estimate_residual_variance_ss(), then
//! susie_get_cs(), susie_get_pip() and the `refine` loop.
//!
//! Two reference versions are supported, susieR 0.12.35 and 0.14.2. On this code path they
//! differ in one place: how the single-effect posterior weights are formed (`Compat`).
//!
//! Every floating-point operation is done in the order R does it: elementwise arithmetic in
//! double, R's long-double accumulations through x87 (ld80), libm for exp/log/pow, and matrix
//! products in reference-BLAS order (xtx). The speed comes from elsewhere: X'X is not
//! materialised, X'X %*% b is kept per effect instead of being recomputed three times per
//! iteration, effects whose prior variance is zero cost nothing, the product needed for the
//! ELBO shares a pass over the matrix with the next effect, and nothing is copied.
use fast_rstats::stats::brent_fmin;
use crate::ld80;
use crate::rmath::{dnorm_log, r_pow_m1, rmax, rmedian};
use crate::rrng::RRng;
use crate::xtx::{Kind, LdStore, XtX};

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Compat { V0_12_35, V0_14_2 }

/// estimate_prior_variance = FALSE is `None`
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum PriorMethod { Optim, Em, Simple, None }

/// The arguments of susie_suff_stat() that are supported, at susieR's defaults.
#[derive(Clone, Debug)]
pub struct Options {
    pub l: usize,
    pub scaled_prior_variance: f64,
    pub residual_variance: Option<f64>,
    pub estimate_residual_variance: bool,
    pub prior_method: PriorMethod,
    pub check_null_threshold: f64,
    pub prior_tol: f64,
    pub prior_weights: Option<Vec<f64>>,
    pub null_weight: f64,
    pub standardize: bool,
    pub max_iter: usize,
    pub tol: f64,
    pub coverage: f64,
    pub min_abs_corr: f64,
    pub n_purity: usize,
    pub refine: bool,
    pub check_prior: bool,
    pub compat: Compat,
    /// Report each credible set's own coverage. susieR up to 0.14.2 can report the coverage of
    /// another set (see susie_get_cs); false reproduces that.
    pub own_coverage: bool,
}

impl Default for Options {
    /// susie_suff_stat()'s own defaults. susie_rss() overrides estimate_residual_variance
    /// (FALSE) and check_prior (TRUE); see `RssOptions`.
    fn default() -> Options {
        Options { l: 10, scaled_prior_variance: 0.2, residual_variance: None, estimate_residual_variance: true,
                  prior_method: PriorMethod::Optim, check_null_threshold: 0.0, prior_tol: 1e-9, prior_weights: None,
                  null_weight: 0.0, standardize: true, max_iter: 100, tol: 1e-3, coverage: 0.95, min_abs_corr: 0.5,
                  n_purity: 100, refine: false, check_prior: false, compat: Compat::V0_14_2, own_coverage: false }
    }
}

pub struct Init { pub l: usize, pub p: usize, pub alpha: Vec<f64>, pub mu: Vec<f64>, pub mu2: Vec<f64> }

#[derive(Clone, Debug)]
pub struct CredibleSet {
    pub l_index: usize,          // 1-based single-effect index ("L3")
    pub members: Vec<usize>,     // 0-based, ascending
    pub coverage: f64,
    pub coverage_susier: f64,    // what susieR up to 0.14.2 reports; differs from the set's own after a dropped impure set
    pub purity_min: f64, pub purity_mean: f64, pub purity_median: f64,
}

/// A fitted model: the fields of the object susie_suff_stat() returns. Matrices are L x p,
/// row-major; p counts the null column when null_weight > 0.
#[derive(Clone)]
pub struct Fit {
    pub l: usize, pub p: usize,
    pub alpha: Vec<f64>, pub mu: Vec<f64>, pub mu2: Vec<f64>, pub lbf_variable: Vec<f64>,
    pub v: Vec<f64>, pub kl: Vec<f64>, pub lbf: Vec<f64>, pub elbo: Vec<f64>,
    pub sigma2: f64, pub pi: Vec<f64>, pub null_index: usize, pub xtxr: Vec<f64>, pub csd: Vec<f64>,
    pub converged: bool, pub niter: usize,
    pub sets: Vec<CredibleSet>, pub pip: Vec<f64>,
}

/// An R-level stop(); the message is susieR's.
#[derive(Debug, Clone)]
pub struct FitError(pub String);
impl FitError {
    pub fn is_prior_variance(&self) -> bool { self.0.starts_with("The estimated prior variance is unreasonably large") }
}
fn stop<T>(msg: &str) -> Result<T, FitError> { Err(FitError(msg.to_string())) }

// ---------------------------------------------------------------------------------------------
// single effect regression
// ---------------------------------------------------------------------------------------------

struct Ser<'a> {
    betahat: &'a [f64], shat2: &'a [f64], dn0: &'a [f64], pw: &'a [f64], lpw: &'a [f64],
    uniform: bool, any_inf: bool, compat: Compat,
    lbf: Vec<f64>, lpo: Vec<f64>, ww: Vec<f64>, maxv: f64, s: f64,
    /// the V of the evaluation the buffers currently hold
    last_v: Option<u64>,
}

impl<'a> Ser<'a> {
    /// R: loglik(V, betahat, shat2, prior_weights). Leaves lbf and the weighted w in self.
    fn loglik(&mut self, v: f64) -> f64 {
        self.last_v = Some(v.to_bits());
        if self.uniform {
            let sd1 = (v + self.shat2[0]).sqrt();
            let ln1 = fast_libm::log(sd1);
            // the plain formula for the whole vector at once; dnorm's special cases redo it
            if !(sd1.is_finite() && sd1 > 0.0) || crate::simd::lbf_uniform(&mut self.lbf, self.betahat, self.dn0, sd1, ln1) {
                for ((o, &b), &d0) in self.lbf.iter_mut().zip(self.betahat).zip(self.dn0) { *o = dnorm_log(b, sd1, ln1) - d0; }
            }
        } else {
            for (((o, &b), &d0), &s2) in self.lbf.iter_mut().zip(self.betahat).zip(self.dn0).zip(self.shat2) {
                let sd1 = (v + s2).sqrt();
                *o = dnorm_log(b, sd1, fast_libm::log(sd1)) - d0;
            }
        }
        match self.compat {
            Compat::V0_12_35 => {
                if self.any_inf { for (o, &s2) in self.lbf.iter_mut().zip(self.shat2) { if s2.is_infinite() { *o = 0.0; } } }
                self.maxv = rmax(&self.lbf);
                let m = self.maxv;
                for ((w, &l), &pw) in self.ww.iter_mut().zip(self.lbf.iter()).zip(self.pw) { *w = fast_libm::exp(l - m) * pw; }
            }
            Compat::V0_14_2 => {
                for ((o, &l), &lp) in self.lpo.iter_mut().zip(self.lbf.iter()).zip(self.lpw) { *o = l + lp; }
                if self.any_inf {
                    for i in 0..self.lbf.len() { if self.shat2[i].is_infinite() { self.lbf[i] = 0.0; self.lpo[i] = 0.0; } }
                }
                self.maxv = rmax(&self.lpo);
                let m = self.maxv;
                for (w, &l) in self.ww.iter_mut().zip(self.lpo.iter()) { *w = fast_libm::exp(l - m); }
            }
        }
        self.s = ld80::sum(&self.ww);
        fast_libm::log(self.s) + self.maxv
    }
}

// ---------------------------------------------------------------------------------------------
// credible sets and PIPs
// ---------------------------------------------------------------------------------------------

/// R: susie_get_cs(res, Xcorr = <corr>, coverage, min_abs_corr, n_purity) with dedup = TRUE and
/// squared = FALSE. `corr(i, j)` is Xcorr[i, j].
///
/// susieR up to 0.14.2 takes the reported `coverage` as claimed_coverage[ordering], where
/// claimed_coverage still holds the sets that the purity filter has just removed. A set that is
/// kept after an impure one is therefore reported with the coverage of a different set. With
/// `own_coverage` false this is reproduced; with true each set gets its own sum of alpha, which
/// is what the development version 2.0.0 of susieR does.
pub fn susie_get_cs<F: Fn(usize, usize) -> f64>(l: usize, p: usize, alpha: &[f64], v: &[f64], null_index: usize,
        corr: F, coverage: f64, min_abs_corr: f64, n_purity: usize, own_coverage: bool, rng: &mut RRng) -> Vec<CredibleSet> {
    let mut sets: Vec<Vec<usize>> = Vec::with_capacity(l);
    let mut claimed: Vec<f64> = Vec::with_capacity(l);
    let mut sorted = vec![0.0f64; p];
    let mut cum = vec![0.0f64; p];
    let mut buf: Vec<f64> = Vec::new();
    for li in 0..l {
        let x = &alpha[li * p..(li + 1) * p];
        let mut order: Vec<usize> = (0..p).collect();
        order.sort_by(|&a, &b| x[b].partial_cmp(&x[a]).unwrap_or(std::cmp::Ordering::Equal));
        for (s, &o) in sorted.iter_mut().zip(order.iter()) { *s = x[o]; }
        ld80::cumsum(&sorted, &mut cum);
        let n = (cum.iter().filter(|&&c| c < coverage).count() + 1).min(p);
        let mut cs: Vec<usize> = order[..n].to_vec();
        cs.sort_unstable();
        buf.clear(); buf.extend(cs.iter().map(|&j| x[j]));
        claimed.push(ld80::sum(&buf));
        sets.push(cs);
    }
    let mut included: Vec<usize> = Vec::new();
    for li in 0..l {
        let dup = (0..li).any(|k| sets[k] == sets[li]);
        if v[li] > 1e-9 && !sets[li].is_empty() && !dup { included.push(li); }
    }
    if included.is_empty() { return Vec::new(); }
    let mut purity: Vec<(f64, f64, f64)> = Vec::with_capacity(included.len());
    for &li in &included {
        let cs = &sets[li];
        if null_index > 0 && cs.contains(&(null_index - 1)) { purity.push((-9.0, -9.0, -9.0)); continue; }
        if cs.len() == 1 { purity.push((1.0, 1.0, 1.0)); continue; }
        let pos: Vec<usize> = if cs.len() > n_purity {
            rng.sample_int(cs.len(), n_purity).into_iter().map(|k| cs[k]).collect()
        } else { cs.clone() };
        buf.clear();
        let mut min = f64::INFINITY;
        let mut has_nan = false;
        for c in 0..pos.len() { for r in 0..c {
            let val = corr(pos[r], pos[c]).abs();
            if val.is_nan() { has_nan = true; }
            if val < min { min = val; }
            buf.push(val);
        } }
        let mean = ld80::sum(&buf) / buf.len() as f64;
        let median = if has_nan { f64::NAN } else { rmedian(&mut buf) };
        if has_nan { min = f64::NAN; }
        purity.push((min, mean, median));
    }
    let is_pure: Vec<usize> = (0..included.len()).filter(|&k| purity[k].0 >= min_abs_corr).collect();
    let mut ordering: Vec<usize> = (0..is_pure.len()).collect();
    ordering.sort_by(|&a, &b| purity[is_pure[b]].0.partial_cmp(&purity[is_pure[a]].0).unwrap());
    ordering.iter().map(|&o| {
        let k = is_pure[o];
        let cov = if own_coverage { claimed[included[k]] } else { claimed[included[o]] };
        CredibleSet { l_index: included[k] + 1, members: sets[included[k]].clone(), coverage: cov, coverage_susier: claimed[included[o]],
                      purity_min: purity[k].0, purity_mean: purity[k].1, purity_median: purity[k].2 }
    }).collect()
}

/// R: susie_get_pip(res, prune_by_cs = FALSE, prior_tol)
pub fn susie_get_pip(l: usize, p: usize, alpha: &[f64], v: &[f64], null_index: usize, prior_tol: f64) -> Vec<f64> {
    let p_out = if null_index > 0 { p - 1 } else { p };
    let inc: Vec<usize> = (0..l).filter(|&li| v[li] > prior_tol).collect();
    if inc.is_empty() { return vec![0.0; p_out]; }
    let mut buf = vec![0.0f64; inc.len()];
    (0..p_out).map(|j| {
        for (b, &li) in buf.iter_mut().zip(inc.iter()) { *b = 1.0 - alpha[li * p + j]; }
        1.0 - ld80::prod(&buf)
    }).collect()
}

// ---------------------------------------------------------------------------------------------
// susie_suff_stat
// ---------------------------------------------------------------------------------------------

struct PendingObjective { betabar: Vec<f64>, s1: f64, xb2: f64, s3: f64, kl_sum: f64, xtxr_end: Vec<f64> }
struct RowBackup { li: usize, alpha: Vec<f64>, mu: Vec<f64>, mu2: Vec<f64>, lbfv: Vec<f64>, v: f64, kl: f64, lbf: f64 }
#[derive(Clone, Copy, PartialEq)]
enum CState { Zero, Valid, Stale }

struct Core<'a> { fit: Fit, op_std: Option<XtX<'a>>, xty_std: Vec<f64> }

/// susie_suff_stat() without the refine loop. `op` has no null column; it is added here.
fn core<'a>(op: &XtX<'a>, xty_in: &[f64], yty: f64, n: f64, opt: &Options, s_init: Option<&Init>, rng: &mut RRng)
            -> Result<Core<'static>, FitError> {
    if !(n > 1.0) { return stop("n must be greater than 1"); }
    let p0 = op.p_real;
    if xty_in.len() != p0 { return stop("The dimension of XtX does not agree with expected"); }
    if xty_in.iter().any(|x| x.is_infinite()) { return stop("Input Xty contains infinite values"); }
    let mut xty: Vec<f64> = xty_in.iter().map(|&x| if x.is_nan() { 0.0 } else { x }).collect();

    // null weight: one extra all-zero variable at the end
    let nw = opt.null_weight;
    let use_null = nw != 0.0;
    let mut pw_in: Option<Vec<f64>> = opt.prior_weights.clone();
    if use_null {
        if !(nw >= 0.0 && nw < 1.0) { return stop("Null weight must be between 0 and 1"); }
        pw_in = Some(match pw_in {
            None => { let mut w = vec![1.0 / p0 as f64 * (1.0 - nw); p0]; w.push(nw); w }
            Some(w) => { let mut w: Vec<f64> = w.iter().map(|x| x * (1.0 - nw)).collect(); w.push(nw); w }
        });
        xty.push(0.0);
    }
    let p = xty.len();

    // standardize: X'X <- t((1/csd) * X'X) / csd, Xty <- Xty / csd
    let mut csd = vec![1.0f64; p];
    let mut op_std: Option<XtX<'static>> = None;
    if opt.standardize {
        for i in 0..p { let c = (op.get(i, i) / (n - 1.0)).sqrt(); csd[i] = if c == 0.0 { 1.0 } else { c }; }
        // even with csd = 1 this transposes the matrix, which matters if it is not symmetric
        if csd.iter().any(|&c| c != 1.0) || !op.is_bitwise_symmetric() {
            let inv: Vec<f64> = csd.iter().map(|&c| 1.0 / c).collect();
            op_std = Some(XtX::dense_from(p0, |a, b| (inv[b] * op.get(b, a)) / csd[a]));
            for i in 0..p { xty[i] /= csd[i]; }
        }
    }
    // from here on `x` is the matrix susie_suff_stat() iterates on
    let x: &XtX = match &op_std { Some(o) => o, None => op };
    let d: Vec<f64> = (0..p).map(|i| x.get(i, i)).collect();

    // init_setup
    let spv = opt.scaled_prior_variance;
    if !(spv >= 0.0) { return stop("Scaled prior variance should be positive number"); }
    if spv > 1.0 && opt.standardize { return stop("Scaled prior variance should be no greater than 1 when standardize = TRUE"); }
    let var_y = yty / (n - 1.0);
    let residual_variance = opt.residual_variance.unwrap_or(var_y);
    let pi: Vec<f64> = match &pw_in {
        None => vec![1.0 / p as f64; p],
        Some(w) => {
            if w.iter().all(|&x| x == 0.0) { return stop("Prior weight should greater than 0 for at least one variable."); }
            let s = ld80::sum(w);
            w.iter().map(|&x| x / s).collect()
        }
    };
    if pi.len() != p { return stop("Prior weights must have length p"); }
    let l = opt.l.min(p);
    let mut alpha = vec![1.0 / p as f64; l * p];
    let mut mu = vec![0.0f64; l * p];
    let mut mu2 = vec![0.0f64; l * p];
    let mut lbf_variable = vec![f64::NAN; l * p];
    let mut sigma2 = residual_variance;
    let mut v = vec![spv * var_y; l];
    let mut kl = vec![f64::NAN; l];
    let mut lbf_model = vec![f64::NAN; l];
    let mut xtxr = vec![0.0f64; p];
    let mut bmat = vec![0.0f64; l * p];   // B = alpha * mu
    let mut cmat = vec![0.0f64; l * p];   // X'X %*% B[l, ]
    let mut cstate = vec![CState::Zero; l];
    let mut buf: Vec<f64> = Vec::with_capacity(l * p);

    if let Some(si) = s_init {
        if si.alpha.iter().cloned().fold(f64::NEG_INFINITY, f64::max) > 1.0 || si.alpha.iter().cloned().fold(f64::INFINITY, f64::min) < 0.0 {
            return stop("s_init$alpha has invalid values outside range [0,1]; please check your input");
        }
        if si.l != l || si.p != p { return stop("s_init with a different number of effects or variables is not supported"); }
        alpha.copy_from_slice(&si.alpha); mu.copy_from_slice(&si.mu); mu2.copy_from_slice(&si.mu2);
        // init_finalize(s, X = XtX): Xr = compute_Xb(XtX, colSums(mu * alpha))
        let mut bsum = vec![0.0f64; p];
        let mut lb = vec![0.0f64; l];
        for j in 0..p {
            for li in 0..l { lb[li] = mu[li * p + j] * alpha[li * p + j]; }
            bsum[j] = ld80::sum(&lb) / csd[j];
        }
        x.mul_cols(&[&bsum], &mut [&mut xtxr]);
        for i in 0..l * p { bmat[i] = alpha[i] * mu[i]; }
        for li in 0..l { cstate[li] = CState::Stale; }
    }
    if !(sigma2 > 0.0) { return stop("Residual variance sigma2 must be positive (is your var(Y) zero?)"); }
    if !v.iter().all(|&x| x >= 0.0) { return stop("prior variance must be non-negative"); }

    // zm for check_prior: max |z| of the marginal statistics, NaN dropped
    let zm = {
        let mut m = f64::NEG_INFINITY;
        for j in 0..p {
            let bhat = (1.0 / d[j]) * xty[j];
            let shat = (sigma2 / d[j]).sqrt();
            let z = (bhat / shat).abs();
            if !z.is_nan() && z > m { m = z; }
        }
        m
    };

    let uniform = d.iter().all(|&x| x.to_bits() == d[0].to_bits());
    let lpw: Vec<f64> = pi.iter().map(|&w| fast_libm::log(w + f64::EPSILON.sqrt())).collect();
    let reltol = f64::EPSILON.sqrt();
    let symmetric = x.is_bitwise_symmetric();

    let mut xtr = vec![0.0f64; p];
    let mut betahat = vec![0.0f64; p];
    let mut shat2 = vec![0.0f64; p];
    let mut dn0 = vec![0.0f64; p];
    let mut eb = vec![0.0f64; p];
    let mut eb2d = vec![0.0f64; p];
    let mut xb = vec![0.0f64; p];
    let mut lbuf = vec![0.0f64; l];
    let (mut w_lbf, mut w_lpo, mut w_ww) = (vec![0.0f64; p], vec![0.0f64; p], vec![0.0f64; p]);
    let mut b_new = vec![0.0f64; p];
    let mut rmat: Vec<f64> = if symmetric { Vec::new() } else { vec![0.0f64; l * p] };
    let mut loglik0_cache: Option<f64> = None;

    let mut elbo: Vec<f64> = Vec::new();
    let mut prev = f64::NEG_INFINITY;
    let mut converged = false;
    // The objective of iteration t needs one product, X'X %*% betabar. Rather than spend a pass
    // over the matrix on it alone, it rides along with the first product iteration t + 1 needs.
    // That means iteration t + 1 has started when the convergence test of t is evaluated; if t
    // turns out to have converged, the rows touched since are put back and the fit returned is
    // the one susieR returns. Not possible when the residual variance is re-estimated, because
    // iteration t + 1 then needs the objective of t before it can start.
    let speculate = !opt.estimate_residual_variance;
    let mut pending: Option<PendingObjective> = None;
    let mut backups: Vec<RowBackup> = Vec::new();
    let mut xtxr_final: Option<Vec<f64>> = None;
    let mut er2_last = f64::NAN;

    // Ok(true): converged at the pending iteration
    let close_objective = |pd: &PendingObjective, xb: &[f64], sigma2: f64, elbo: &mut Vec<f64>, prev: &mut f64,
                           buf: &mut Vec<f64>, er2_out: &mut f64| -> Result<bool, FitError> {
        let s2 = ld80::sum_prod(&pd.betabar, xb, buf);
        let er2 = yty - 2.0 * pd.s1 + s2 - pd.xb2 + pd.s3;
        *er2_out = er2;
        let eloglik = (-n) / 2.0 * fast_libm::log(2.0 * std::f64::consts::PI * sigma2) - 1.0 / (2.0 * sigma2) * er2;
        let obj = eloglik - pd.kl_sum;
        elbo.push(obj);
        if obj.is_infinite() { return stop("The objective becomes infinite. Please check the input."); }
        if obj.is_nan() { return stop("missing value where TRUE/FALSE needed"); }
        if obj - *prev < opt.tol { return Ok(true); }
        *prev = obj;
        Ok(false)
    };

    let mut iter = 0usize;
    'ibss: loop {
        // the quantities that depend on sigma2 but not on the effect
        for j in 0..p { shat2[j] = sigma2 / d[j]; }
        let any_inf = shat2.iter().any(|x| x.is_infinite());
        for li in 0..l {
            let (r0, r1) = (li * p, (li + 1) * p);
            if pending.is_some() {
                backups.push(RowBackup { li, alpha: alpha[r0..r1].to_vec(), mu: mu[r0..r1].to_vec(), mu2: mu2[r0..r1].to_vec(),
                                         lbfv: lbf_variable[r0..r1].to_vec(), v: v[li], kl: kl[li], lbf: lbf_model[li] });
            }
            // XtXr <- XtXr - X'X %*% (alpha[l, ] * mu[l, ])
            if cstate[li] == CState::Stale {
                if bmat[r0..r1].iter().all(|&b| b == 0.0) { cstate[li] = CState::Zero; for c in cmat[r0..r1].iter_mut() { *c = 0.0; } }
                else { x.mul_cols(&[&bmat[r0..r1]], &mut [&mut cmat[r0..r1]]); cstate[li] = CState::Valid; }
            }
            if cstate[li] == CState::Valid { for (xx, c) in xtxr.iter_mut().zip(&cmat[r0..r1]) { *xx -= *c; } }
            let mut dn0_finite = true;
            for j in 0..p {
                xtr[j] = xty[j] - xtxr[j];
                betahat[j] = (1.0 / d[j]) * xtr[j];
                let sd0 = shat2[j].sqrt();
                dn0[j] = dnorm_log(betahat[j], sd0, fast_libm::log(sd0));
                if !dn0[j].is_finite() && !shat2[j].is_infinite() { dn0_finite = false; }
            }
            let mut ser = Ser { betahat: &betahat, shat2: &shat2, dn0: &dn0, pw: &pi, lpw: &lpw, uniform, any_inf, compat: opt.compat,
                                lbf: std::mem::take(&mut w_lbf), lpo: std::mem::take(&mut w_lpo), ww: std::mem::take(&mut w_ww),
                                maxv: 0.0, s: 0.0, last_v: None };
            // loglik(0) does not depend on the data when every null density is finite
            let loglik0 = |ser: &mut Ser, cache: &mut Option<f64>| -> (f64, bool) {
                if dn0_finite { if let Some(c) = *cache { return (c, false); } }
                let val = ser.loglik(0.0);
                if dn0_finite { *cache = Some(val); }
                (val, true)
            };
            let v_init = v[li];
            let mut v_new = v_init;
            if opt.prior_method != PriorMethod::Em && opt.prior_method != PriorMethod::None {
                if opt.prior_method == PriorMethod::Optim {
                    let mut neg = |lv: f64| -> f64 { -ser.loglik(fast_libm::exp(lv)) };
                    let mut lv = brent_fmin(-30.0, 15.0, |xx| { let f = neg(xx); if f.is_finite() { f } else { f64::MAX } }, reltol);
                    if neg(lv) > neg(fast_libm::log(v_init)) { lv = fast_libm::log(v_init); }
                    v_new = fast_libm::exp(lv);
                }
                let (ll0, _) = loglik0(&mut ser, &mut loglik0_cache);
                if ll0 + opt.check_null_threshold >= ser.loglik(v_new) { v_new = 0.0; }
            }
            // the single-effect posterior at V
            if ser.last_v != Some(v_new.to_bits()) { ser.loglik(v_new); }
            let (maxv, s) = (ser.maxv, ser.s);
            let pv_uniform = r_pow_m1(1.0 / v_new + d[0] / sigma2);
            for j in 0..p {
                let post_var = if uniform { pv_uniform } else { r_pow_m1(1.0 / v_new + d[j] / sigma2) };
                let a = ser.ww[j] / s;
                let m = (1.0 / sigma2) * post_var * xtr[j];
                let m2 = post_var + m * m;
                alpha[r0 + j] = a; mu[r0 + j] = m; mu2[r0 + j] = m2;
                lbf_variable[r0 + j] = ser.lbf[j];
                b_new[j] = a * m;
                eb[j] = b_new[j] * xtr[j];
                eb2d[j] = d[j] * (a * m2);
            }
            lbf_model[li] = maxv + fast_libm::log(s);
            if opt.prior_method == PriorMethod::Em {
                // V <- sum(alpha * post_mean2), then the same null check
                for j in 0..p { ser.ww[j] = alpha[r0 + j] * mu2[r0 + j]; }
                v_new = ld80::sum(&ser.ww);
                ser.last_v = None;
                let (ll0, _) = loglik0(&mut ser, &mut loglik0_cache);
                if ll0 + opt.check_null_threshold >= ser.loglik(v_new) { v_new = 0.0; }
            }
            w_lbf = std::mem::take(&mut ser.lbf); w_lpo = std::mem::take(&mut ser.lpo); w_ww = std::mem::take(&mut ser.ww);
            v[li] = v_new;
            kl[li] = -lbf_model[li] + (-0.5 / sigma2) * (-2.0 * ld80::sum(&eb) + ld80::sum(&eb2d));
            // XtXr <- XtXr + X'X %*% (alpha[l, ] * mu[l, ])
            let unchanged = cstate[li] != CState::Stale && b_new.iter().zip(&bmat[r0..r1]).all(|(a, b)| a.to_bits() == b.to_bits());
            bmat[r0..r1].copy_from_slice(&b_new);
            if !unchanged {
                if b_new.iter().all(|&b| b == 0.0) {
                    cstate[li] = CState::Zero;
                    for c in cmat[r0..r1].iter_mut() { *c = 0.0; }
                } else {
                    cstate[li] = CState::Valid;
                    if let Some(pd) = pending.take() {
                        x.mul_cols(&[&bmat[r0..r1], &pd.betabar], &mut [&mut cmat[r0..r1], &mut xb]);
                        if close_objective(&pd, &xb, sigma2, &mut elbo, &mut prev, &mut buf, &mut er2_last)? {
                            converged = true; xtxr_final = Some(pd.xtxr_end); break 'ibss;
                        }
                        backups.clear();
                    } else {
                        x.mul_cols(&[&bmat[r0..r1]], &mut [&mut cmat[r0..r1]]);
                    }
                }
            }
            if cstate[li] == CState::Valid { for (xx, c) in xtxr.iter_mut().zip(&cmat[r0..r1]) { *xx += *c; } }
        }
        if let Some(pd) = pending.take() {
            // no effect of this iteration needed a pass
            if pd.betabar.iter().all(|&b| b == 0.0) { for xx in xb.iter_mut() { *xx = 0.0; } }
            else { x.mul_cols(&[&pd.betabar], &mut [&mut xb]); }
            if close_objective(&pd, &xb, sigma2, &mut elbo, &mut prev, &mut buf, &mut er2_last)? {
                converged = true; xtxr_final = Some(pd.xtxr_end); break 'ibss;
            }
            backups.clear();
        }
        if opt.check_prior && v.iter().any(|&vv| vv > 100.0 * (zm * zm)) {
            return stop("The estimated prior variance is unreasonably large.\n\t     This is usually caused by mismatch between the summary statistics and the LD matrix.\n             Please check the input.");
        }
        // get_objective_ss, all but the product X'X %*% betabar
        let brx: &[f64] = if symmetric { &cmat } else {
            // (B %*% X'X)[l, ] uses the rows of X'X, which differ from its columns here
            for li in 0..l {
                let (r0, r1) = (li * p, (li + 1) * p);
                if bmat[r0..r1].iter().all(|&b| b == 0.0) { for c in rmat[r0..r1].iter_mut() { *c = 0.0; } }
                else { x.mul_rows(&[&bmat[r0..r1]], &mut [&mut rmat[r0..r1]]); }
            }
            &rmat
        };
        buf.clear();
        for j in 0..p { for li in 0..l { buf.push(brx[li * p + j] * bmat[li * p + j]); } }
        let xb2 = ld80::sum(&buf);
        let mut betabar = vec![0.0f64; p];
        for j in 0..p {
            for li in 0..l { lbuf[li] = bmat[li * p + j]; }
            betabar[j] = ld80::sum(&lbuf);
        }
        buf.clear();
        for li in 0..l { for j in 0..p { buf.push(d[j] * (alpha[li * p + j] * mu2[li * p + j])); } }
        let s3 = ld80::sum(&buf);
        let s1 = ld80::sum_prod(&betabar, &xty, &mut buf);
        let pd = PendingObjective { betabar, s1, xb2, s3, kl_sum: ld80::sum(&kl), xtxr_end: xtxr.clone() };
        iter += 1;
        if !speculate || iter == opt.max_iter {
            if pd.betabar.iter().all(|&b| b == 0.0) { for xx in xb.iter_mut() { *xx = 0.0; } }
            else { x.mul_cols(&[&pd.betabar], &mut [&mut xb]); }
            if close_objective(&pd, &xb, sigma2, &mut elbo, &mut prev, &mut buf, &mut er2_last)? { converged = true; break 'ibss; }
            // susieR updates sigma2 at the end of every iteration that did not converge, the last
            // one included
            if opt.estimate_residual_variance {
                let est = (1.0 / n) * er2_last;
                if est < 0.0 { return stop("Estimating residual variance failed: the estimated value is negative"); }
                sigma2 = est;
            }
            if iter == opt.max_iter { break 'ibss; }
        } else {
            pending = Some(pd);
        }
    }
    // converged at the iteration before the one in progress: undo what that one changed
    for bk in backups {
        let (r0, r1) = (bk.li * p, (bk.li + 1) * p);
        alpha[r0..r1].copy_from_slice(&bk.alpha); mu[r0..r1].copy_from_slice(&bk.mu);
        mu2[r0..r1].copy_from_slice(&bk.mu2); lbf_variable[r0..r1].copy_from_slice(&bk.lbfv);
        v[bk.li] = bk.v; kl[bk.li] = bk.kl; lbf_model[bk.li] = bk.lbf;
    }
    if let Some(xf) = xtxr_final { xtxr = xf; }
    let niter = elbo.len();
    let null_index = if use_null { p } else { 0 };

    // credible sets: Xcorr is X'X itself when its diagonal is all 0 or 1, else cov2cor(X'X)
    let plain = d.iter().all(|&x| x == 0.0 || x == 1.0);
    let is: Vec<f64> = d.iter().map(|&x| (1.0 / x).sqrt()).collect();
    let corr = |i: usize, j: usize| -> f64 { if plain { x.get(i, j) } else { is[i] * x.get(i, j) * is[j] } };
    let sets = susie_get_cs(l, p, &alpha, &v, null_index, corr, opt.coverage, opt.min_abs_corr, opt.n_purity, opt.own_coverage, rng);
    let pip = susie_get_pip(l, p, &alpha, &v, null_index, opt.prior_tol);
    let fit = Fit { l, p, alpha, mu, mu2, lbf_variable, v, kl, lbf: lbf_model, elbo, sigma2, pi, null_index, xtxr, csd,
                    converged, niter, sets, pip };
    Ok(Core { fit, op_std, xty_std: xty })
}

/// R: susie_suff_stat(XtX, Xty, yty, n, ...), including refine = TRUE.
pub fn susie_suff_stat(op: &XtX, xty: &[f64], yty: f64, n: f64, opt: &Options, rng: &mut RRng) -> Result<Fit, FitError> {
    let top = core(op, xty, yty, n, opt, None, rng)?;
    let mut s = top.fit;
    if !opt.refine { return Ok(s); }
    // the refinement runs on the matrix and Xty as they are after standardisation, without the
    // null column, and with susie_suff_stat()'s own defaults for what it does not pass on
    let x: &XtX = match &top.op_std { Some(o) => o, None => op };
    let p_real = op.p_real;
    let xty_r = &top.xty_std[..p_real];
    let pw_s: Vec<f64> = if s.null_index > 0 { s.pi[..p_real].iter().map(|&w| w / (1.0 - opt.null_weight)).collect() } else { s.pi.clone() };
    let mut inner = opt.clone();
    inner.refine = false; inner.check_prior = false; inner.n_purity = 100;
    loop {
        if s.sets.is_empty() { break; }
        let mut m: Vec<Fit> = Vec::new();
        for cs in &s.sets {
            let mut pw_cs = pw_s.clone();
            for &j in &cs.members { if j < pw_cs.len() { pw_cs[j] = 0.0; } else { return stop("Prior weights must have length p"); } }
            if pw_cs.iter().all(|&w| w == 0.0) { break; }
            inner.prior_weights = Some(pw_cs);
            let s2 = core(x, xty_r, yty, n, &inner, None, rng)?.fit;
            let init = Init { l: s2.l, p: s2.p, alpha: s2.alpha, mu: s2.mu, mu2: s2.mu2 };
            inner.prior_weights = Some(pw_s.clone());
            let s3 = core(x, xty_r, yty, n, &inner, Some(&init), rng)?.fit;
            m.push(s3);
        }
        if m.is_empty() { break; }
        let last = |f: &Fit| f.elbo[f.elbo.len() - 1];
        let mut best = 0;
        for k in 1..m.len() { if last(&m[k]) > last(&m[best]) { best = k; } }
        if last(&m[best]) - last(&s) <= 0.0 { break; }
        s = m.swap_remove(best);
    }
    Ok(s)
}

// ---------------------------------------------------------------------------------------------
// susie_rss
// ---------------------------------------------------------------------------------------------

pub struct RssInput<'a> {
    pub z: Option<&'a [f64]>, pub bhat: Option<&'a [f64]>, pub shat: Option<&'a [f64]>,
    pub n: Option<f64>, pub var_y: Option<f64>,
    /// prior_variance of susie_rss(), used only when n is not given
    pub prior_variance: f64,
    /// whether the row and column names of R agree; base::isSymmetric() says FALSE otherwise
    pub dimnames_symmetric: bool,
}

/// base::all.equal.numeric(target, current, tolerance) is TRUE
fn all_equal(target: &[f64], current: &[f64], tol: f64) -> bool {
    let keep: Vec<usize> = (0..target.len()).filter(|&i| !(target[i] == current[i] || (target[i].is_nan() && current[i].is_nan()))).collect();
    if keep.is_empty() { return true; }
    let nn = keep.len() as f64;
    let mut buf: Vec<f64> = keep.iter().map(|&i| target[i].abs() / nn).collect();
    let mut scale = ld80::sum(&buf);
    if !(scale.is_finite() && scale > tol) { scale = 1.0; }
    buf.clear();
    buf.extend(keep.iter().map(|&i| (target[i] - current[i]).abs() / (nn * scale)));
    let xy = ld80::sum(&buf);
    !(xy.is_nan() || xy > tol)
}

/// base::isSymmetric(x) for a square numeric matrix given as an element function
fn is_symmetric<F: Fn(usize, usize) -> f64 + Sync>(p: usize, f: &F, dimnames_symmetric: bool) -> bool {
    use rayon::prelude::*;
    let exact = (0..p).into_par_iter().all(|j| (0..j).all(|i| f(i, j).to_bits() == f(j, i).to_bits()));
    if !dimnames_symmetric { return false; }
    if exact { return true; }
    let tol = 100.0 * f64::EPSILON;
    if p > 1 {
        let mut idx = vec![0usize, 1, p - 2, p - 1];
        idx.dedup(); idx.sort(); idx.dedup();
        for &i in &idx {
            let row: Vec<f64> = (0..p).map(|j| f(i, j)).collect();
            let col: Vec<f64> = (0..p).map(|j| f(j, i)).collect();
            if !all_equal(&row, &col, 8.0 * tol) { return false; }
        }
    }
    // column-major, as as.vector() of a matrix
    let target: Vec<f64> = (0..p * p).map(|k| f(k % p, k / p)).collect();
    let current: Vec<f64> = (0..p * p).map(|k| f(k / p, k % p)).collect();
    all_equal(&target, &current, tol)
}

/// R: susie_rss(z, R, n, bhat, shat, var_y, prior_variance, ...). `ld` is R row-major, p x p.
/// z_ld_weight is not supported (susieR itself advises against it since 0.11.0).
pub fn susie_rss(inp: &RssInput, ld: &LdStore, opt: &Options, rng: &mut RRng) -> Result<Fit, FitError> {
    let p = match (inp.z, inp.bhat) { (Some(z), _) => z.len(), (None, Some(b)) => b.len(), _ => return stop("Please provide either z or (bhat, shat), but not both") };
    if ld.len() != p * p { return stop("The dimension of R does not agree with expected"); }
    if let Some(n) = inp.n { if !(n > 1.0) { return stop("n must be greater than 1"); } }
    let have_bs = inp.bhat.is_some() && inp.shat.is_some();
    if (inp.z.is_some() as u8 + have_bs as u8) != 1 { return stop("Please provide either z or (bhat, shat), but not both"); }
    let mut z: Vec<f64> = match inp.z {
        Some(z) => z.to_vec(),
        None => {
            let (bhat, shat) = (inp.bhat.unwrap(), inp.shat.unwrap());
            if bhat.len() != shat.len() { return stop("The lengths of bhat and shat do not agree"); }
            if bhat.iter().chain(shat.iter()).any(|x| x.is_nan()) { return stop("bhat, shat cannot have missing values"); }
            if shat.iter().any(|&x| x <= 0.0) { return stop("shat cannot have zero or negative elements"); }
            bhat.iter().zip(shat).map(|(b, s)| b / s).collect()
        }
    };
    if p < 1 { return stop("Input vector z should have at least one element"); }
    for v in z.iter_mut() { if v.is_nan() { *v = 0.0; } }
    let mut adj: Vec<f64> = Vec::new();
    if let Some(n) = inp.n {
        adj = z.iter().map(|&zj| (n - 1.0) / (zj * zj + n - 2.0)).collect();
        for (zj, a) in z.iter_mut().zip(&adj) { *zj = a.sqrt() * *zj; }
    }
    let nonfinite = match ld { LdStore::F32(v) => v.iter().any(|x| !x.is_finite()), LdStore::F64(v) => v.iter().any(|x| !x.is_finite()) };
    if nonfinite { return stop("Input XtX matrix contains NAs"); }

    // X'X as susie_rss() hands it to susie_suff_stat(), then the symmetry step of the latter
    let (xty, yty, n_eff, c, dense_scale): (Vec<f64>, f64, f64, f64, Option<Vec<f64>>) = match inp.n {
        None => (z.clone(), 1.0, 2.0, 1.0, None),
        Some(n) => match (inp.shat, inp.var_y) {
            (Some(shat), Some(var_y)) => {
                // effects on the original scale: XtXdiag = var_y * adj / shat^2
                let sq: Vec<f64> = adj.iter().zip(shat).map(|(a, s)| (var_y * a / (s * s)).sqrt()).collect();
                let xty: Vec<f64> = (0..p).map(|j| z[j] * adj[j].sqrt() * var_y / shat[j]).collect();
                (xty, (n - 1.0) * var_y, n, 1.0, Some(sq))
            }
            _ => (z.iter().map(|&zj| (n - 1.0).sqrt() * zj).collect(), (n - 1.0) * 1.0, n, n - 1.0, None),
        },
    };
    let mut o = opt.clone();
    if inp.n.is_none() { o.scaled_prior_variance = inp.prior_variance; o.standardize = false; }

    let op: XtX = if let Some(sq) = &dense_scale {
        // XtX = t(R * sqrt(XtXdiag)) * sqrt(XtXdiag); XtX = (XtX + t(XtX))/2
        let m = |a: usize, b: usize| (ld.get(p, b, a) * sq[b]) * sq[a];
        XtX::dense_from(p, |a, b| (m(a, b) + m(b, a)) / 2.0)
    } else {
        XtX { p_real: p, kind: Kind::Scaled { ld, c } }
    };
    // is_symmetric_matrix(XtX), else XtX <- (XtX + t(XtX))/2
    let elem = |i: usize, j: usize| op.get(i, j);
    let raw_symmetric = match &op.kind {
        Kind::Dense { rows, .. } => rows.is_none(),
        Kind::Scaled { .. } => {
            use rayon::prelude::*;
            (0..p).into_par_iter().all(|j| (0..j).all(|i| ld.get(p, i, j).to_bits() == ld.get(p, j, i).to_bits()))
        }
    };
    let op: XtX = if raw_symmetric && inp.dimnames_symmetric { op }
        else if is_symmetric(p, &elem, inp.dimnames_symmetric) {
            // within base::isSymmetric()'s tolerance: susieR keeps the matrix as it is
            if raw_symmetric { op } else { XtX::dense_from(p, |i, j| elem(i, j)) }
        } else if raw_symmetric { op } // (x + x)/2 == x
        else { let t = |i: usize, j: usize| elem(i, j) + elem(j, i); XtX::dense_from(p, |i, j| t(i, j) / 2.0) };
    susie_suff_stat(&op, &xty, yty, n_eff, &o, rng)
}
