// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! Command-line front end.
use crate::io::{self, fmt_f, Table};
use crate::rrng::RRng;
use crate::susie::{self, Compat, Fit, Options, PriorMethod, RssInput};
use std::collections::HashMap;
use std::fmt::Write as _;
use std::time::Instant;

pub const USAGE: &str = "susie_fast: SuSiE fine-mapping from summary statistics, giving the numbers susieR gives

usage: susie_fast <command> [options]

commands:
  fit        z-scores (or beta and se) + LD matrix -> PIPs, credible sets, full fit
  ld         PLINK genotype file + variant list -> the LD matrix plink2 --r-unphased would write
  finemap    regions + summary statistics + LD panel -> credible sets for all regions, in batch
  window     table.gz chr:start-end -> the lines of a tabix-indexed table in a window
  selftest   quick check on this machine: R arithmetic, and four bundled cases against susieR
  version

Run 'susie_fast <command> --help' for the options of a command.
";

pub const FIT_HELP: &str = "susie_fast fit: susieR::susie_rss() on one region

required
  --sumstats FILE          table with a header line (tab, comma or space separated, .gz allowed),
                           one row per variant, in the order of the LD matrix
  --ld FILE                LD matrix R, p x p: raw float32/float64 (plink2 bin4/bin8), .npy, or text
                           (p lines, or p+1 with a header; rows of p values, or p+1 with a row name;
                           labels are compared with the ids of the table: reordered by name with a
                           Note, other names stop the run; --exact reads by position and stops if the
                           labels show another order; no ids in the table = read by position)
  --out PREFIX             writes PREFIX.summary.json, PREFIX.variants.tsv, PREFIX.cs.tsv

input columns and data
  --z-col NAME             z-scores (default 'z' if present)
  --beta-col, --se-col     effect and standard error (defaults 'beta'/'se' or 'bhat'/'shat');
                           used when there is no z column, as susie_rss(bhat =, shat =)
  --id-col NAME            variant id, copied to the output (default: id, snp, variant or rsid)
  --prior-weight-col NAME  per-variant prior weights (susie argument prior_weights)
  --ld-format FMT          auto (default), f32, f64, npy, text
  --n N                    sample size (strongly recommended, as in susieR)
  --var-y V                variance of y; with beta and se puts effects on the original scale

model options (names and defaults are susie_rss()'s)
  --L 10                              --coverage 0.95
  --min-abs-corr 0.5                  --n-purity 100
  --estimate-residual-variance false  --residual-variance V
  --estimate-prior-variance true      --estimate-prior-method optim|EM|simple
  --scaled-prior-variance 0.2         --prior-variance 50   (used only without --n)
  --null-weight 0                     --standardize true
  --max-iter 100                      --tol 1e-3
  --check-null-threshold 0            --prior-tol 1e-9
  --check-prior true                  --refine false

reproducibility
  --exact                           the exact mode: the numbers of susieR and of the stock R pipeline,
                                    errors of the original included. Turns every correction off
                                    at once: for 'fit' that is --own-coverage and
                                    --number-parsing; for 'finemap' also --allele-match. Use it
                                    to reproduce a published analysis
  --susier-version 0.14.2|0.12.35   which susieR release to reproduce (default 0.14.2)
  --own-coverage true|false         a correction, on by default: each credible set is reported
                                    with its own coverage. susieR up to 0.14.2 can report another
                                    set's coverage when an impure set was dropped
                                    (docs/susieR_coverage_issue.R); false or --exact gives that
  --number-parsing exact|fread      a correction, 'exact' by default: decimal text (--sumstats, a
                                    text --ld) becomes the nearest double. 'fread' or --exact
                                    reads it as R does (read.table and data.table::fread), which
                                    is one unit in the last place off for a few values in 10,000
  --seed 1                          as set.seed(seed) just before the call; only matters for the
                                    purity of credible sets larger than --n-purity

other
  --full                   also write PREFIX.alpha.tsv, .mu.tsv, .mu2.tsv, .lbf_variable.tsv
  --threads N              default: all cores
  --out-bin DIR, --z-bin, --bhat-bin, --shat-bin, --prior-weights-bin, --rng-state-in,
  --rng-state-out, --dimnames-asymmetric
                           raw binary exchange, used by the validation scripts
";

pub struct Args { map: HashMap<String, String> }

impl Args {
    pub fn parse(args: &[String], known: &[&str], flags: &[&str]) -> Result<Args, String> {
        let mut map = HashMap::new();
        let mut i = 0;
        while i < args.len() {
            let a = &args[i];
            if !a.starts_with("--") { return Err(format!("unexpected argument '{a}'")); }
            let key = a[2..].to_string();
            if !known.contains(&key.as_str()) && !flags.contains(&key.as_str()) { return Err(format!("unknown option '--{key}'")); }
            if map.contains_key(&key) { return Err(format!("option '--{key}' is given twice")); }
            // the next argument is this option's value unless it is itself an option ("--5" is a number)
            let has_value = i + 1 < args.len() && !(args[i + 1].starts_with("--") && args[i + 1].chars().nth(2).map_or(false, |c| !c.is_ascii_digit()));
            if flags.contains(&key.as_str()) && !(has_value && is_bool(&args[i + 1])) {
                map.insert(key, "true".into()); i += 1;
            } else {
                if !has_value { return Err(format!("option '--{key}' needs a value")); }
                map.insert(key, args[i + 1].clone()); i += 2;
            }
        }
        Ok(Args { map })
    }
    pub fn get(&self, k: &str) -> Option<&str> { self.map.get(k).map(|s| s.as_str()) }
    /// whether an option was given at all
    pub fn has(&self, k: &str) -> bool { self.map.contains_key(k) }
    /// an on/off switch: on if given alone or with a true value, off if absent or given as false
    pub fn flag(&self, k: &str) -> bool { matches!(self.bool(k), Ok(Some(true))) }
    /// --threads: at least 1; absent = all cores
    pub fn threads(&self) -> Result<(), String> {
        match self.usize("threads")? {
            None => Ok(()),
            Some(0) => Err("--threads must be at least 1 (leave it out to use all cores)".into()),
            Some(t) => { rayon::ThreadPoolBuilder::new().num_threads(t).build_global().ok(); Ok(()) }
        }
    }
    /// --seed, as R's set.seed() takes it: an integer of at most 2147483647 in absolute value
    pub fn seed(&self) -> Result<u32, String> {
        match self.get("seed") {
            None => Ok(1),
            Some(v) => match v.parse::<i64>() {
                Ok(x) if x.abs() <= i32::MAX as i64 => Ok(x as i32 as u32),
                _ => Err(format!("--seed: '{v}' is not an integer between -2147483647 and 2147483647")),
            },
        }
    }
    pub fn f64(&self, k: &str) -> Result<Option<f64>, String> {
        match self.get(k) { None => Ok(None), Some(v) => v.parse::<f64>().map(Some).map_err(|_| format!("--{k}: '{v}' is not a number")) }
    }
    pub fn usize(&self, k: &str) -> Result<Option<usize>, String> {
        match self.get(k) { None => Ok(None), Some(v) => v.parse::<usize>().map(Some).map_err(|_| format!("--{k}: '{v}' is not a non-negative integer")) }
    }
    pub fn bool(&self, k: &str) -> Result<Option<bool>, String> {
        match self.get(k) {
            None => Ok(None),
            Some(v) => match v.to_ascii_lowercase().as_str() {
                "true" | "t" | "1" | "yes" => Ok(Some(true)),
                "false" | "f" | "0" | "no" => Ok(Some(false)),
                _ => Err(format!("--{k}: '{v}' is not true or false")),
            },
        }
    }
}

fn is_bool(s: &str) -> bool { matches!(s.to_ascii_lowercase().as_str(), "true" | "t" | "1" | "yes" | "false" | "f" | "0" | "no") }

pub const MODEL_KEYS: &[&str] = &["L", "coverage", "min-abs-corr", "n-purity", "residual-variance", "estimate-prior-method",
    "scaled-prior-variance", "prior-variance", "null-weight", "max-iter", "tol", "check-null-threshold", "prior-tol",
    "susier-version", "seed"];
pub const MODEL_FLAGS: &[&str] = &["estimate-residual-variance", "estimate-prior-variance", "standardize", "check-prior", "refine", "own-coverage", "exact"];

/// susie_rss()'s defaults, then what the command line changes. Returns (options, prior_variance).
pub fn model_options(a: &Args) -> Result<(Options, f64), String> {
    let mut o = Options::default();
    o.estimate_residual_variance = false;
    o.check_prior = true;
    if let Some(v) = a.usize("L")? { if v < 1 { return Err("--L must be at least 1".into()); } o.l = v; }
    if let Some(v) = a.f64("coverage")? { o.coverage = v; }
    if let Some(v) = a.f64("min-abs-corr")? { o.min_abs_corr = v; }
    if let Some(v) = a.usize("n-purity")? {
        if v < 2 { return Err("--n-purity must be at least 2 (purity is a statistic of pairs of variants)".into()); }
        o.n_purity = v;
    }
    if let Some(v) = a.bool("estimate-residual-variance")? { o.estimate_residual_variance = v; }
    if let Some(v) = a.f64("residual-variance")? { o.residual_variance = Some(v); }
    let method = match a.get("estimate-prior-method").unwrap_or("optim") {
        "optim" => PriorMethod::Optim, "EM" | "em" => PriorMethod::Em, "simple" => PriorMethod::Simple,
        m => return Err(format!("--estimate-prior-method: '{m}' is not optim, EM or simple")),
    };
    o.prior_method = if a.bool("estimate-prior-variance")?.unwrap_or(true) { method } else { PriorMethod::None };
    if let Some(v) = a.f64("scaled-prior-variance")? { o.scaled_prior_variance = v; }
    if let Some(v) = a.f64("null-weight")? { o.null_weight = v; }
    if let Some(v) = a.bool("standardize")? { o.standardize = v; }
    if let Some(v) = a.usize("max-iter")? { if v < 1 { return Err("--max-iter must be at least 1".into()); } o.max_iter = v; }
    if let Some(v) = a.f64("tol")? { o.tol = v; }
    if let Some(v) = a.f64("check-null-threshold")? { o.check_null_threshold = v; }
    if let Some(v) = a.f64("prior-tol")? { o.prior_tol = v; }
    if let Some(v) = a.bool("check-prior")? { o.check_prior = v; }
    if let Some(v) = a.bool("refine")? { o.refine = v; }
    // the improved mode is the default; --exact turns every correction off at once
    o.own_coverage = match (a.bool("own-coverage")?, a.flag("exact")) {
        (Some(true), true) => return Err("--exact reports susieR's coverage column and cannot be combined with --own-coverage".into()),
        (Some(v), _) => v,
        (None, exact) => !exact,
    };
    o.compat = match a.get("susier-version").unwrap_or("0.14.2") {
        "0.14.2" => Compat::V0_14_2,
        "0.12.35" => Compat::V0_12_35,
        v => return Err(format!("--susier-version: '{v}' is not supported (0.14.2 or 0.12.35)")),
    };
    Ok((o, a.f64("prior-variance")?.unwrap_or(50.0)))
}

fn json_f(x: f64) -> String { if x.is_finite() { format!("{x}") } else { "null".into() } }
fn json_vec(v: &[f64]) -> String { format!("[{}]", v.iter().map(|&x| json_f(x)).collect::<Vec<_>>().join(", ")) }
fn json_str(s: &str) -> String { format!("\"{}\"", s.replace('\\', "\\\\").replace('"', "\\\"").replace('\n', "\\n").replace('\t', "\\t")) }

/// The whole fit as raw little-endian doubles, for the validation scripts.
fn write_bin(dir: &str, fit: &Fit, seconds_fit: f64) -> Result<(), String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("cannot create {dir}: {e}"))?;
    let _ = std::fs::remove_file(format!("{dir}/error.txt")); // left by an earlier run into the same directory
    let w = |name: &str, v: &[f64]| io::write_f64s(&format!("{dir}/{name}.f64"), v);
    w("alpha", &fit.alpha)?; w("mu", &fit.mu)?; w("mu2", &fit.mu2)?; w("lbf_variable", &fit.lbf_variable)?;
    w("V", &fit.v)?; w("KL", &fit.kl)?; w("lbf", &fit.lbf)?; w("elbo", &fit.elbo)?; w("pi", &fit.pi)?;
    w("XtXr", &fit.xtxr)?; w("csd", &fit.csd)?; w("pip", &fit.pip)?;
    w("meta", &[fit.l as f64, fit.p as f64, fit.sigma2, fit.converged as u8 as f64, fit.niter as f64, fit.null_index as f64, fit.sets.len() as f64, seconds_fit])?;
    let mut sets: Vec<f64> = Vec::new();
    for s in &fit.sets {
        sets.extend([s.l_index as f64, s.members.len() as f64, s.coverage, s.purity_min, s.purity_mean, s.purity_median]);
        sets.extend(s.members.iter().map(|&m| (m + 1) as f64));
    }
    w("sets", &sets)
}

fn matrix_tsv(path: &str, m: &[f64], l: usize, p: usize) -> Result<(), String> {
    let mut s = String::with_capacity(l * p * 12);
    for li in 0..l {
        for j in 0..p { if j > 0 { s.push('\t'); } s.push_str(&fmt_f(m[li * p + j])); }
        s.push('\n');
    }
    std::fs::write(path, s).map_err(|e| format!("cannot write {path}: {e}"))
}

pub fn fit(argv: &[String]) -> i32 {
    if argv.is_empty() || argv.iter().any(|a| a == "--help" || a == "-h") { print!("{FIT_HELP}"); return if argv.is_empty() { 2 } else { 0 }; }
    match fit_inner(argv) {
        Ok(code) => code,
        Err(e) => { eprintln!("susie_fast fit: {e}"); 2 }
    }
}

fn fit_inner(argv: &[String]) -> Result<i32, String> {
    let mut known: Vec<&str> = vec!["sumstats", "ld", "out", "z-col", "beta-col", "se-col", "id-col", "prior-weight-col", "ld-format",
        "n", "var-y", "threads", "number-parsing", "out-bin", "z-bin", "bhat-bin", "shat-bin", "prior-weights-bin", "rng-state-in", "rng-state-out"];
    known.extend_from_slice(MODEL_KEYS);
    let mut flags: Vec<&str> = vec!["full", "dimnames-asymmetric"];
    flags.extend_from_slice(MODEL_FLAGS);
    let a = Args::parse(argv, &known, &flags)?;
    a.threads()?;
    let (mut opt, prior_variance) = model_options(&a)?;
    // a correction: text is parsed to the nearest double, unless R's reading is asked for
    let as_r = match (a.get("number-parsing"), a.flag("exact")) {
        (None, exact) => exact, (Some("fread"), _) => true, (Some("exact"), false) => false,
        (Some("exact"), true) => return Err("--exact reads numbers as R does, which is --number-parsing fread; leave --number-parsing out".into()),
        (Some(v), _) => return Err(format!("--number-parsing: '{v}' is not exact or fread")) };
    io::PARSE_AS_R.store(as_r, std::sync::atomic::Ordering::Relaxed);
    let started = Instant::now();

    // ---- inputs ------------------------------------------------------------------------------
    let (mut z, mut bhat, mut shat): (Option<Vec<f64>>, Option<Vec<f64>>, Option<Vec<f64>>) = (None, None, None);
    let mut ids: Option<Vec<String>> = None;
    if let Some(path) = a.get("sumstats") {
        let t = Table::read(path)?;
        let find = |user: Option<&str>, defaults: &[&str]| -> Result<Option<usize>, String> {
            match user {
                Some(name) => t.col(name).map(Some).ok_or_else(|| format!("{path} has no column '{name}'")),
                None => Ok(defaults.iter().find_map(|d| t.col(d))),
            }
        };
        let zc = find(a.get("z-col"), &["z"])?;
        let bc = find(a.get("beta-col"), &["beta", "bhat"])?;
        let sc = find(a.get("se-col"), &["se", "shat"])?;
        let explicit_bs = a.has("beta-col") || a.has("se-col");
        match (zc, bc, sc) {
            (Some(c), _, _) if !explicit_bs || a.has("z-col") => z = Some(t.numeric(c, path)?),
            (_, Some(b), Some(s)) => { bhat = Some(t.numeric(b, path)?); shat = Some(t.numeric(s, path)?); }
            _ => return Err(format!("{path}: need a z column, or a beta and a se column (see --z-col, --beta-col, --se-col)")),
        }
        if let Some(c) = find(a.get("id-col"), &["id", "snp", "variant", "rsid", "SNP", "ID"])? { ids = Some(t.rows.iter().map(|r| r[c].clone()).collect()); }
        if let Some(name) = a.get("prior-weight-col") {
            let c = t.col(name).ok_or_else(|| format!("{path} has no column '{name}'"))?;
            opt.prior_weights = Some(t.numeric(c, path)?);
        }
    }
    if let Some(f) = a.get("z-bin") { z = Some(io::read_f64s(f)?); }
    if let Some(f) = a.get("bhat-bin") { bhat = Some(io::read_f64s(f)?); }
    if let Some(f) = a.get("shat-bin") { shat = Some(io::read_f64s(f)?); }
    if let Some(f) = a.get("prior-weights-bin") { opt.prior_weights = Some(io::read_f64s(f)?); }
    let p = match (&z, &bhat) { (Some(z), _) => z.len(), (None, Some(b)) => b.len(), _ => return Err("no summary statistics given (--sumstats)".into()) };
    let ld_path = a.get("ld").ok_or("--ld is required")?;
    let ld_names = io::LdNames { ids: ids.as_deref(), exact: a.flag("exact") };
    let ld = io::read_ld(ld_path, p, a.get("ld-format").unwrap_or("auto"), &ld_names)?;
    if !a.has("out") && !a.has("out-bin") { return Err("--out is required".into()); }
    if let Some(prefix) = a.get("out") { io::prepare_out(prefix)?; }
    let n = a.f64("n")?;
    if n.is_none() && !a.has("out-bin") {
        eprintln!("susie_fast fit: no --n given. As in susieR, providing the sample size, or even a rough estimate, is highly recommended.");
    }
    let mut rng = match a.get("rng-state-in") {
        Some(f) => {
            let raw = std::fs::read(f).map_err(|e| format!("cannot read {f}: {e}"))?;
            RRng::from_r_state(&raw.chunks_exact(4).map(|c| i32::from_le_bytes(c.try_into().unwrap())).collect::<Vec<i32>>())?
        }
        None => RRng::set_seed(a.seed()?),
    };
    let t_read = started.elapsed().as_secs_f64();

    // ---- fit ---------------------------------------------------------------------------------
    let inp = RssInput { z: z.as_deref(), bhat: bhat.as_deref(), shat: shat.as_deref(), n, var_y: a.f64("var-y")?,
                         prior_variance, dimnames_symmetric: !a.flag("dimnames-asymmetric") };
    let t0 = Instant::now();
    let result = susie::susie_rss(&inp, &ld, &opt, &mut rng);
    let t_fit = t0.elapsed().as_secs_f64();
    if let Some(f) = a.get("rng-state-out") {
        let bytes: Vec<u8> = rng.to_r_state().iter().flat_map(|x| x.to_le_bytes()).collect();
        std::fs::write(f, bytes).map_err(|e| format!("cannot write {f}: {e}"))?;
    }
    let fit = match result {
        Ok(f) => f,
        Err(e) => {
            // an R-level stop() of susieR, reported with susieR's message
            if let Some(dir) = a.get("out-bin") {
                std::fs::create_dir_all(dir).map_err(|e| format!("cannot create {dir}: {e}"))?;
                std::fs::write(format!("{dir}/error.txt"), &e.0).map_err(|e| format!("cannot write: {e}"))?;
            }
            if let Some(prefix) = a.get("out") {
                let js = format!("{{\n  \"status\": \"error\",\n  \"error\": {}\n}}\n", json_str(&e.0));
                std::fs::write(format!("{prefix}.summary.json"), js).map_err(|e| format!("cannot write: {e}"))?;
            }
            eprintln!("susie_fast fit: susieR stops here with: {}", e.0);
            return Ok(3);
        }
    };

    // ---- outputs -----------------------------------------------------------------------------
    if let Some(dir) = a.get("out-bin") { write_bin(dir, &fit, t_fit)?; }
    if let Some(prefix) = a.get("out") {
        let (l, pp) = (fit.l, fit.p);
        let p_out = fit.pip.len();
        let zs: Vec<f64> = match (&z, &bhat, &shat) { (Some(z), _, _) => z.clone(), (None, Some(b), Some(s)) => b.iter().zip(s).map(|(b, s)| b / s).collect(), _ => vec![f64::NAN; p_out] };
        let mut cs_of: Vec<Vec<String>> = vec![Vec::new(); pp];
        for s in &fit.sets { for &m in &s.members { cs_of[m].push(format!("L{}", s.l_index)); } }
        let mut v = String::from("index\tid\tz\tpip\tcs\n");
        for j in 0..p_out {
            let id = ids.as_ref().map(|x| x[j].clone()).unwrap_or_else(|| format!("{}", j + 1));
            writeln!(v, "{}\t{}\t{}\t{}\t{}", j + 1, id, fmt_f(zs[j]), fmt_f(fit.pip[j]), if cs_of[j].is_empty() { "NA".to_string() } else { cs_of[j].join(",") }).unwrap();
        }
        std::fs::write(format!("{prefix}.variants.tsv"), v).map_err(|e| format!("cannot write: {e}"))?;
        let mut c = String::from("cs\tsize\tcoverage\tmin_abs_corr\tmean_abs_corr\tmedian_abs_corr\ttop_index\ttop_id\ttop_pip\tmembers\n");
        for s in &fit.sets {
            let real: Vec<usize> = s.members.iter().cloned().filter(|&m| m < p_out).collect();
            let top = real.iter().cloned().fold(None, |best: Option<usize>, m| match best { Some(b) if fit.pip[b] >= fit.pip[m] => Some(b), _ => Some(m) });
            let (ti, tid, tp) = match top {
                Some(t) => ((t + 1).to_string(), ids.as_ref().map(|x| x[t].clone()).unwrap_or_else(|| format!("{}", t + 1)), fmt_f(fit.pip[t])),
                None => ("NA".into(), "NA".into(), "NA".into()),
            };
            writeln!(c, "L{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", s.l_index, s.members.len(), fmt_f(s.coverage), fmt_f(s.purity_min),
                     fmt_f(s.purity_mean), fmt_f(s.purity_median), ti, tid, tp,
                     s.members.iter().map(|m| (m + 1).to_string()).collect::<Vec<_>>().join(",")).unwrap();
        }
        std::fs::write(format!("{prefix}.cs.tsv"), c).map_err(|e| format!("cannot write: {e}"))?;
        if a.flag("full") {
            matrix_tsv(&format!("{prefix}.alpha.tsv"), &fit.alpha, l, pp)?;
            matrix_tsv(&format!("{prefix}.mu.tsv"), &fit.mu, l, pp)?;
            matrix_tsv(&format!("{prefix}.mu2.tsv"), &fit.mu2, l, pp)?;
            matrix_tsv(&format!("{prefix}.lbf_variable.tsv"), &fit.lbf_variable, l, pp)?;
        }
        // a correction that changed this result is said so (the improved mode against susieR)
        let n_corrected = fit.sets.iter().filter(|s| s.coverage.to_bits() != s.coverage_susier.to_bits()).count();
        if n_corrected > 0 { eprintln!("susie_fast: the coverage of {n_corrected} credible set(s) is corrected: susieR reports another set's value there (--exact for susieR's)"); }
        let js = format!("{{\n  \"status\": \"ok\",\n  \"susie_fast_version\": {},\n  \"reproduces_susieR\": {},\n  \"n_variants\": {},\n  \"L\": {},\n  \"converged\": {},\n  \"niter\": {},\n  \"elbo\": {},\n  \"sigma2\": {},\n  \"V\": {},\n  \"lbf\": {},\n  \"n_credible_sets\": {},\n  \"exact_mode\": {},\n  \"coverage_corrected_sets\": {},\n  \"null_index\": {},\n  \"seconds_read\": {:.4},\n  \"seconds_fit\": {:.4},\n  \"threads\": {}\n}}\n",
            json_str(env!("CARGO_PKG_VERSION")), json_str(match opt.compat { Compat::V0_14_2 => "0.14.2", Compat::V0_12_35 => "0.12.35" }),
            p_out, l, fit.converged, fit.niter, json_vec(&fit.elbo), json_f(fit.sigma2), json_vec(&fit.v), json_vec(&fit.lbf),
            fit.sets.len(), a.flag("exact"), n_corrected, fit.null_index, t_read, t_fit, rayon::current_num_threads());
        std::fs::write(format!("{prefix}.summary.json"), js).map_err(|e| format!("cannot write: {e}"))?;
        if !fit.converged {
            eprintln!("susie_fast fit: IBSS algorithm did not converge in {} iterations. Please check consistency between summary statistics and LD matrix.", opt.max_iter);
        }
    }
    Ok(0)
}

pub const LD_HELP: &str = "susie_fast ld: the LD matrix of a set of variants, as plink2 computes it

Equivalent to  plink2 --bfile PREFIX --extract <ids> --maf <maf> --r-unphased square bin4 ref-based
(unphased Pearson correlation, pairwise deletion of missing calls, founders only, autosomes only).

  --bfile PREFIX           PLINK1 binary fileset. With --region, '{chr}' in the prefix is replaced by
                           the chromosome (for one fileset per chromosome)
  --variants FILE          variant ids, one per line (as in the panel's variant file)
  --region CHR:START-END   all panel variants in a window; with --variants, only the listed ones
                           in that window (much faster on a large panel than --variants alone)
  --maf 0.01               drop variants below this minor allele frequency (0 keeps everything;
                           a variant without variance then gets NaN, as in plink2)
  --out PREFIX             writes PREFIX.ld.f32 (p x p float32, row-major), PREFIX.ld.vars (the
                           variant ids in matrix order) and PREFIX.ld.json (counts and timings)
  --threads N
";

pub fn ld(argv: &[String]) -> i32 {
    if argv.is_empty() || argv.iter().any(|a| a == "--help" || a == "-h") { print!("{LD_HELP}"); return if argv.is_empty() { 2 } else { 0 }; }
    match ld_inner(argv) { Ok(c) => c, Err(e) => { eprintln!("susie_fast ld: {e}"); 2 } }
}

fn ld_inner(argv: &[String]) -> Result<i32, String> {
    use crate::panel::{is_autosome, strip_chr, Panel};
    let a = Args::parse(argv, &["bfile", "variants", "region", "maf", "out", "threads"], &[])?;
    a.threads()?;
    let bfile = a.get("bfile").ok_or("--bfile is required")?;
    let out = a.get("out").ok_or("--out is required")?;
    io::prepare_out(out)?;
    let maf = a.f64("maf")?.unwrap_or(0.01);
    let t0 = Instant::now();
    // (chromosome, index within the chromosome), in file order
    let want: Option<Vec<String>> = match a.get("variants") {
        Some(path) => Some(io::read_text(path)?.lines().map(|l| l.split_whitespace().next().unwrap_or("").to_string()).filter(|l| !l.is_empty()).collect()),
        None => None,
    };
    let (panel, mut picks): (Panel, Vec<(String, usize)>) = if let Some(region) = a.get("region") {
        let (chr, range) = region.split_once(':').ok_or("--region must look like 1:1000-2000")?;
        let (s, e) = range.split_once('-').ok_or("--region must look like 1:1000-2000")?;
        let (s, e): (u32, u32) = (s.replace(',', "").parse().map_err(|_| "--region: bad start")?, e.replace(',', "").parse().map_err(|_| "--region: bad end")?);
        if s > e { return Err(format!("--region: start {s} is larger than end {e}")); }
        let chr = strip_chr(chr).to_string();
        let panel = Panel::load(&bfile.replace("{chr}", &chr), Some(&[chr.clone()]))?;
        let w = panel.window(&chr, s, e)?;
        let picks: Vec<(String, usize)> = match &want {
            // with both, --variants is looked up inside the window only
            Some(ids) => {
                let set: std::collections::HashSet<&str> = ids.iter().map(|s| s.as_str()).collect();
                let v = &panel.chrs[&chr];
                w.filter(|&i| set.contains(v[i].id.as_str())).map(|i| (chr.clone(), i)).collect()
            }
            None => w.map(|i| (chr.clone(), i)).collect(),
        };
        (panel, picks)
    } else {
        let want = want.ok_or("give --variants or --region")?;
        if bfile.contains("{chr}") { return Err("a --bfile with {chr} in it needs --region".into()); }
        let panel = Panel::load(bfile, None)?;
        let mut index: HashMap<&str, Vec<(String, usize)>> = HashMap::new();
        for (c, v) in &panel.chrs { for (i, x) in v.iter().enumerate() { index.entry(x.id.as_str()).or_default().push((c.clone(), i)); } }
        let mut picks = Vec::new();
        let mut seen = std::collections::HashSet::new();
        for id in &want {
            if !seen.insert(id.as_str()) { continue; }
            match index.get(id.as_str()) {
                None => {}  // plink2 --extract silently skips ids that are not in the panel
                Some(hits) if hits.len() > 1 => return Err(format!("variant id '{id}' occurs {} times in the panel", hits.len())),
                Some(hits) => picks.push(hits[0].clone()),
            }
        }
        drop(index);
        (panel, picks)
    };
    if picks.is_empty() { return Err("none of the requested variants is in the panel".into()); }
    if let Some((c, _)) = picks.iter().find(|(c, _)| !is_autosome(c)) { return Err(format!("chromosome {c}: only the autosomes 1-22 are supported")); }
    picks.sort_by_key(|(c, i)| panel.chrs[c][*i].idx);
    let rows: Vec<u64> = picks.iter().map(|(c, i)| panel.chrs[c][*i].idx).collect();
    let t_index = t0.elapsed().as_secs_f64();
    let t1 = Instant::now();
    let geno = panel.read_rows(&rows)?;
    let keep: Vec<usize> = (0..rows.len()).filter(|&i| geno.passes_maf_v2(i, maf)).collect();
    if keep.is_empty() { return Err(format!("none of the {} variants passes --maf {maf}", rows.len())); }
    let ld = crate::panel::ld_matrix(&geno, &keep);
    let t_matrix = t1.elapsed().as_secs_f64();
    let bytes: Vec<u8> = ld.iter().flat_map(|x| x.to_le_bytes()).collect();
    std::fs::write(format!("{out}.ld.f32"), bytes).map_err(|e| format!("cannot write: {e}"))?;
    let vars: String = keep.iter().map(|&k| { let (c, i) = &picks[k]; format!("{}\n", panel.chrs[c][*i].id) }).collect();
    std::fs::write(format!("{out}.ld.vars"), vars).map_err(|e| format!("cannot write: {e}"))?;
    let js = format!("{{\n  \"variants\": {},\n  \"variants_before_maf_filter\": {},\n  \"samples\": {},\n  \"seconds_panel_index\": {:.4},\n  \"seconds_matrix\": {:.4},\n  \"threads\": {}\n}}\n",
                     keep.len(), rows.len(), panel.n_samples, t_index, t_matrix, rayon::current_num_threads());
    std::fs::write(format!("{out}.ld.json"), js).map_err(|e| format!("cannot write: {e}"))?;
    eprintln!("susie_fast ld: {} variants ({} requested variants found, {} samples), {:.2} s reading the panel index, {:.2} s for the matrix, {}",
              keep.len(), rows.len(), panel.n_samples, t_index, t_matrix, crate::simd::describe());
    Ok(0)
}

/// susie_fast window <table.gz> <chr:start-end>: the lines `tabix <table.gz> <chr:start-end>` prints
pub fn window(argv: &[String]) -> i32 {
    use std::io::Write;
    const HELP: &str = "susie_fast window <table.gz> <chr:start-end>\n\nPrints the lines of a bgzip-compressed, tabix-indexed table whose position lies in the window,\nas `tabix <table.gz> <chr:start-end>` does. For checking the built-in reader.\n";
    if argv.iter().any(|a| a == "--help" || a == "-h") { print!("{HELP}"); return 0; }
    if argv.len() != 2 { eprint!("{HELP}"); return 2; }
    let run = || -> Result<(), String> {
        let (file, region) = (&argv[0], &argv[1]);
        let (chr, range) = region.rsplit_once(':').ok_or("the region must look like 1:1000-2000")?;
        let (s, e) = range.split_once('-').ok_or("the region must look like 1:1000-2000")?;
        let index = fast_tabix::Tbi::load(file)?;
        let handle = std::fs::File::open(file).map_err(|e| format!("cannot open {file}: {e}"))?;
        let lines = index.query(&handle, chr, s.parse().map_err(|_| "bad start")?, e.parse().map_err(|_| "bad end")?)?;
        let stdout = std::io::stdout();
        let mut w = std::io::BufWriter::new(stdout.lock());
        for l in lines { w.write_all(&l).and_then(|_| w.write_all(b"\n")).map_err(|e| e.to_string())?; }
        Ok(())
    };
    match run() { Ok(()) => 0, Err(e) => { eprintln!("susie_fast window: {e}"); 2 } }
}

extern "C" { fn fma(x: f64, y: f64, z: f64) -> f64; }

/// A fingerprint, on fixed inputs, of the floating-point functions the fit uses. exp, log and
/// pow are the program's own (fast_core's fast_libm, the bits of the reference platform's maths library),
/// so the fingerprint is the same on every platform; a difference means a broken build.
pub fn libm_fingerprint() -> Vec<(&'static str, u64)> {
    let mut state = 0x243f_6a88_85a3_08d3u64;
    let mut next = move || { state ^= state << 13; state ^= state >> 7; state ^= state << 17; (state >> 11) as f64 / (1u64 << 53) as f64 };
    let n = 2_000_000;
    let xs: Vec<f64> = (0..n).map(|_| next()).collect();
    let fold = |f: &dyn Fn(f64) -> f64| -> u64 {
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        for &u in &xs { h = (h ^ f(u).to_bits()).wrapping_mul(0x0000_0100_0000_01b3); }
        h
    };
    vec![
        ("exp", fold(&|u| fast_libm::exp(-745.0 * u))),
        ("exp_small", fold(&|u| fast_libm::exp(-30.0 + 45.0 * u))),
        ("log", fold(&|u| fast_libm::log(fast_libm::exp(-690.0 * u) * (1.0 + u)))),
        ("log_near_1", fold(&|u| fast_libm::log(0.5 + u))),
        ("pow_minus_1", fold(&|u| fast_libm::pow(1e-6 + 1e6 * u * u, -1.0))),
        ("fma", fold(&|u| unsafe { fma(u, 1.0 + u, -u * (1.0 + u)) })),
        ("sqrt", fold(&|u| (1e-12 + 1e12 * u).sqrt())),
    ]
}

/// A subset of the bundled cases of tests/golden, with the PIPs stock susieR 0.14.2 returns for
/// them (tests/golden/selftest_pips.f64, cut from pips_0.14.2.f64): name, z, LD matrix, options.
const SELF_CASES: [(&str, &[u8], &[u8], &[&str]); 4] = [
    ("case01_plain", include_bytes!("../tests/golden/case01_plain/z.f64"), include_bytes!("../tests/golden/case01_plain/ld.f64"), &["--n", "200"]),
    ("case01_plain, residual variance", include_bytes!("../tests/golden/case01_plain/z.f64"), include_bytes!("../tests/golden/case01_plain/ld.f64"), &["--n", "200", "--estimate-residual-variance", "true"]),
    ("case05_na_z", include_bytes!("../tests/golden/case05_na_z/z.f64"), include_bytes!("../tests/golden/case05_na_z/ld.f64"), &["--n", "200"]),
    ("case15_big_set", include_bytes!("../tests/golden/case15_big_set/z.f64"), include_bytes!("../tests/golden/case15_big_set/ld.f64"), &["--n", "300000"]),
];
const SELF_PIPS: &[u8] = include_bytes!("../tests/golden/selftest_pips.f64");
const SELF_LIBM: &str = include_str!("../tests/golden/libm_fingerprint.txt");

/// Fits the bundled cases with --exact and compares the PIPs with susieR's, bit for bit.
fn selftest_cases() -> bool {
    let dir = std::env::temp_dir().join(format!("susie_fast_selftest_{}", std::process::id()));
    let (mut off, mut all_ok) = (0usize, true);
    for (name, z, ld, flags) in SELF_CASES {
        let p = z.len() / 8;
        let want: Vec<f64> = SELF_PIPS[8 * off..8 * (off + p)].chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect();
        off += p;
        let out = dir.join("out");
        let ok = (|| -> Option<bool> {
            std::fs::create_dir_all(&dir).ok()?;
            std::fs::write(dir.join("z.f64"), z).ok()?;
            std::fs::write(dir.join("ld.f64"), ld).ok()?;
            let s = |x: &std::path::Path| x.to_str().map(|v| v.to_string());
            let mut argv: Vec<String> = ["--exact", "--ld-format", "f64", "--seed", "1", "--threads", "1"].iter().map(|v| v.to_string()).collect();
            argv.extend(["--ld".to_string(), s(&dir.join("ld.f64"))?, "--z-bin".to_string(), s(&dir.join("z.f64"))?, "--out-bin".to_string(), s(&out)?]);
            argv.extend(flags.iter().map(|v| v.to_string()));
            if fit(&argv) != 0 { return Some(false); }
            let got: Vec<f64> = std::fs::read(out.join("pip.f64")).ok()?.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect();
            Some(got.len() == p && got.iter().zip(&want).all(|(a, b)| a.to_bits() == b.to_bits()))
        })().unwrap_or(false);
        if !ok { println!("bundled case {name}: MISMATCH"); all_ok = false; }
        let _ = std::fs::remove_dir_all(&out);
    }
    let _ = std::fs::remove_dir_all(&dir);
    all_ok
}

pub fn selftest(argv: &[String]) -> i32 {
    const HELP: &str = "susie_fast selftest\n\nChecks the pieces of R arithmetic this program reimplements (random numbers, long-double sums),\nchecks that exp, log and pow give the bits of the reference platform, and fits four bundled\ncases, which must give the stored PIPs of stock susieR bit for bit. No options. Exit status 0 if all is well.\n";
    if argv.iter().any(|a| a == "--help" || a == "-h") { print!("{HELP}"); return 0; }
    if !argv.is_empty() { eprint!("{HELP}"); return 2; }
    println!("CPU code path: {}", crate::simd::describe());
    println!("long-double sums by: {}", crate::ld80::describe());
    for (name, h) in libm_fingerprint() { println!("libm {name}: {h:016x}"); }
    let mut rng = RRng::set_seed(1);
    let s: Vec<String> = rng.sample_int(1000, 10).iter().map(|x| (x + 1).to_string()).collect();
    let ok_rng = s.join(" ") == "836 679 129 930 509 471 299 270 978 187";
    let x: Vec<f64> = (1..=1000).map(|i| 1.0 / i as f64 / 3.0).collect();
    let ok_sum = crate::ld80::sum(&x).to_bits() == 2.4951569535167817f64.to_bits();
    let ok_mean = crate::ld80::mean(&[0.1, 0.7]).to_bits() == 0.39999999999999997f64.to_bits()
        && crate::rmath::rmedian(&mut [0.3, 0.1, 0.25, 0.7]).to_bits() == 0.27500000000000002f64.to_bits();
    println!("R random numbers: {}", if ok_rng { "ok" } else { "MISMATCH" });
    println!("long-double sums: {}", if ok_sum && ok_mean { "ok" } else { "MISMATCH" });
    let fp: Vec<String> = libm_fingerprint().iter().map(|(name, h)| format!("libm {name}: {h:016x}")).collect();
    let same_libm = fp.iter().map(|l| l.as_str()).eq(SELF_LIBM.lines());
    println!("exp, log, pow, fma and sqrt, the bits of the reference platform: {}", if same_libm { "ok" } else { "MISMATCH" });
    let ok_cases = selftest_cases();
    println!("bundled cases against stock susieR 0.14.2 ({} fits, every PIP bit for bit): {}", SELF_CASES.len(), if ok_cases { "ok" } else { "MISMATCH" });
    if ok_rng && ok_sum && ok_mean && same_libm && ok_cases { 0 } else { 1 }
}
