// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! Batch fine-mapping: for every region, read the summary-statistic window, intersect it with
//! the LD panel, build the LD matrix, align the z-scores, run susie_rss() and write the
//! credible sets. Regions are independent and run in parallel.
use crate::cli::Args;
use crate::io::{fmt_f, Table};
use crate::ld80;
use crate::panel::{is_autosome, strip_chr, Panel, PanelVar};
use crate::rrng::RRng;
use crate::susie::{self, Options, RssInput};
use crate::xtx::LdStore;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use rayon::prelude::*;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::{BufRead, BufReader, Write};
use std::process::Command;
use std::sync::Mutex;
use std::time::Instant;

pub const HELP: &str = "susie_fast finemap: fine-map many regions in one call

required
  --regions FILE           table with a header: region_id, chr, start, end  (1-based, inclusive)
                           optional columns: sumstats (file for this region), phenotype (keep only
                           rows of that phenotype), any others are copied to the output
  --sumstats FILE          bgzip-compressed, tabix-indexed table WITH a header line, used for every
                           region without its own 'sumstats' entry. '{column}' is replaced by the
                           region's value of that column, e.g. --sumstats 'gwas_chr{chr}.tsv.gz'
  --bfile PREFIX           LD reference panel, PLINK1 binary fileset (PREFIX + bed/bim/fam extensions).
                           For one fileset per chromosome put '{chr}' in the prefix, e.g.
                           --bfile 'panel/chr{chr}' (replaced by the bare number, 1 to 22)
  --out PREFIX             writes PREFIX.regions.tsv, PREFIX.cs.tsv, PREFIX.variants.tsv.gz
                           (rows by chromosome 1 to 22, then position of the region; the
                           directory is created if it is missing)

summary-statistic columns (defaults in brackets)
  --chr-col [chr]  --pos-col [pos]  --ref-col [REF]  --alt-col [ALT]
  --beta-col [beta]  --se-col [se]   beta must be the effect of the ALT allele; z = beta / se
  --n-col [N]              per-variant sample size; a region uses the median, truncated
  --n-scale 1              multiply the --n-col values by this (0.5 if the column counts alleles)
  --n N                    one sample size for everything instead of --n-col ('none' = no n)
  --phenotype-col [phenotype_id]   --id-col [snp]

what is fine-mapped
  --maf 0.01               drop panel variants below this minor allele frequency (as plink2 --maf)
  --min-variants 20        regions with fewer usable variants are reported and skipped
  --max-variants 30000     so are regions with more (a region needs about 4 bytes x variants^2)
  --all-variants           write the PIP of every variant, not only credible-set members
  --allele-match exact|first   which panel variant a row of the summary statistics is matched to
                           when several lie at its position with its two alleles (an insertion
                           C>CA and a deletion CA>C, say). 'exact' (default): the one with the
                           row's REF and ALT the same way round (ALT = the panel's first allele),
                           else the first; a panel variant claimed by two different rows is left
                           out and counted in the region's message. 'first': always the first,
                           and a region with a variant claimed twice is not fitted
                           (duplicate_variant)

model options: the same as 'susie_fast fit' (see 'susie_fast fit --help'), plus
  --exact                       the exact mode: the result of the stock R pipeline (tabix, fread,
                                plink2, susie_rss), its errors included. The same as
                                --allele-match first --number-parsing fread --own-coverage false
  --refit-L1-if-not-converged   if IBSS does not converge, refit with L = 1 and report that
  --purity-from-ld              credible sets as susie_get_cs(fit, Xcorr = R) with the LD matrix
                                itself, after set.seed(seed), instead of the sets inside the fit
  --seed 1                      as set.seed(seed) before each region

other
  --tabix PATH             read the windows through this tabix program instead of the built-in
                           reader (same lines; needed only for a .csi index)
  --number-parsing exact|fread   'fread' reads decimals the way data.table::fread does, which is
                           not always the nearest double; only needed to reproduce an R pipeline
                           bit for bit (default: exact)
  --no-ld-sharing          compute every region's LD matrix separately. By default regions that
                           cover nearly the same variants (one gene in many tissues) share one
                           matrix; the numbers are the same either way, sharing is faster
  --ld-sharing-max-variants 16000   largest shared matrix (16000 variants = 1 GB per group in flight)
  --threads N              default: all cores
  --max-memory GB          memory the run may use for regions in flight. Default: 60 % of what is
                           available to the process (the smaller of the machine's free memory and
                           the limit of the job it runs in). Regions are scheduled so that their
                           LD matrices fit; a single region larger than this still runs, alone.
                           The numbers do not depend on it
";

/// A number as data.table::fread (1.15.4) reads it: up to 18 significant digits accumulated in a
/// 64-bit integer, then ONE long-double division (or multiplication) by a power of ten, rounded
/// to double. This is not always the double nearest to the decimal text -- it differs in the last
/// bit for a few values in a hundred thousand. Checked against fread on 136,884 strings.
pub fn parse_fread(s: &str) -> f64 {
    let b = s.as_bytes();
    let mut i = 0;
    let neg = if i < b.len() && (b[i] == b'-' || b[i] == b'+') { i += 1; b[i - 1] == b'-' } else { false };
    let start = i;
    let (mut acc, mut e, mut sf) = (0u64, 0i32, 18i32);
    while i < b.len() && b[i] == b'0' { i += 1; }
    while i < b.len() && b[i].is_ascii_digit() && sf > 0 { acc = 10 * acc + (b[i] - b'0') as u64; sf -= 1; i += 1; }
    if sf == 0 { while i < b.len() && b[i].is_ascii_digit() { i += 1; e += 1; } }
    let mut any = i > start;
    if i < b.len() && b[i] == b'.' {
        i += 1;
        if acc == 0 { while i < b.len() && b[i] == b'0' { i += 1; e -= 1; any = true; } }
        while i < b.len() && b[i].is_ascii_digit() && sf > 0 { acc = 10 * acc + (b[i] - b'0') as u64; sf -= 1; i += 1; e -= 1; any = true; }
        while i < b.len() && b[i].is_ascii_digit() { i += 1; }
    }
    if !any {
        return match s[start..].to_ascii_lowercase().as_str() {
            "inf" | "infinity" => if neg { f64::NEG_INFINITY } else { f64::INFINITY },
            _ => f64::NAN,
        };
    }
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        match s[i + 1..].parse::<i32>() { Ok(x) => { e += x; i = b.len(); } Err(_) => return f64::NAN }
    }
    if i != b.len() { return f64::NAN; }
    if e.abs() > 27 { return s.parse::<f64>().unwrap_or(f64::NAN); }
    let r = ld80::scale_pow10(acc, -e);
    if neg { -r } else { r }
}

fn parse_exact(s: &str) -> f64 {
    match s { "NA" | "NaN" | "nan" | "" | "." => f64::NAN, _ => s.parse::<f64>().unwrap_or(f64::NAN) }
}

// `chr` is looked up so that a table without that column is refused; the rows of a window are
// on the region's chromosome by construction
struct Cols { #[allow(dead_code)] chr: usize, pos: usize, r#ref: usize, alt: usize, beta: usize, se: usize, n: Option<usize>, pheno: Option<usize>, id: Option<usize>, width: usize }

struct Cfg {
    tabix: Option<String>, names: HashMap<&'static str, String>, n_fixed: Option<f64>, no_n: bool, n_scale: f64,
    maf: f64, min_variants: usize, max_variants: usize, all_variants: bool, opt: Options, prior_variance: f64,
    refit_l1: bool, purity_from_ld: bool, seed: u32, fread: bool, max_union: usize, mem_budget: u64,
    match_first: bool, phenotype_col_given: bool,
    headers: Mutex<HashMap<String, std::sync::Arc<Cols>>>,
    tables: Mutex<HashMap<String, std::sync::Arc<crate::tabix::Tbi>>>,
}

impl Cfg {
    /// The index of a summary-statistics file, loaded once, and a handle of the file. The handle
    /// is opened per call: a run may name thousands of files, more than a process may hold open.
    fn table(&self, file: &str) -> Result<(std::sync::Arc<crate::tabix::Tbi>, std::fs::File), String> {
        let handle = std::fs::File::open(file).map_err(|e| format!("cannot open {file}: {e}"))?;
        if let Some(t) = self.tables.lock().unwrap().get(file) { return Ok((t.clone(), handle)); }
        let t = std::sync::Arc::new(crate::tabix::Tbi::load(file)?);
        self.tables.lock().unwrap().insert(file.to_string(), t.clone());
        Ok((t, handle))
    }
    fn cols(&self, file: &str) -> Result<std::sync::Arc<Cols>, String> {
        if let Some(c) = self.headers.lock().unwrap().get(file) { return Ok(c.clone()); }
        let f = std::fs::File::open(file).map_err(|e| format!("cannot open {file}: {e}"))?;
        let mut line = String::new();
        BufReader::new(MultiGzDecoder::new(f)).read_line(&mut line).map_err(|e| format!("cannot read {file}: {e}"))?;
        let header: Vec<&str> = line.trim_end().trim_start_matches('#').split('\t').collect();
        let find = |key: &str| header.iter().position(|h| *h == self.names[key]);
        let need = |key: &str| find(key).ok_or_else(|| format!("{file}: no column '{}' in the header (set --{key}-col)", self.names[key]));
        let c = Cols { chr: need("chr")?, pos: need("pos")?, r#ref: need("ref")?, alt: need("alt")?, beta: need("beta")?, se: need("se")?,
                       n: find("n"), pheno: find("phenotype"), id: find("id"), width: header.len() };
        if c.pheno.is_none() && self.phenotype_col_given {
            return Err(format!("{file}: no column '{}' in the header (--phenotype-col)", self.names["phenotype"]));
        }
        if c.n.is_none() && self.n_fixed.is_none() && !self.no_n {
            return Err(format!("{file}: no column '{}' for the sample size; give --n-col, --n <N> or --n none", self.names["n"]));
        }
        let c = std::sync::Arc::new(c);
        self.headers.lock().unwrap().insert(file.to_string(), c.clone());
        Ok(c)
    }
}

struct SsRow { id: String, pos: u32, r#ref: String, alt: String, beta_s: String, se_s: String, beta: f64, se: f64, n: f64 }

fn allele_key(pos: u32, a: &str, b: &str) -> String {
    let (a, b) = (a.to_uppercase(), b.to_uppercase());
    if a <= b { format!("{pos}_{a}_{b}") } else { format!("{pos}_{b}_{a}") }
}

/// R: as.integer(median(x, na.rm = TRUE))
fn median_trunc(x: &[f64]) -> f64 {
    let mut v: Vec<f64> = x.iter().cloned().filter(|a| !a.is_nan()).collect();
    if v.is_empty() { return f64::NAN; }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    let m = if n % 2 == 1 { v[n / 2] } else { ld80::mean(&v[n / 2 - 1..n / 2 + 1]) };
    m.trunc()
}

#[derive(Default)]
struct RegionOut { line: String, cs: String, vars: String }

struct Region<'a> { fields: &'a [String], id: &'a str, chr: &'a str, start: u32, end: u32, sumstats: String, phenotype: Option<&'a str> }

/// A region that ends before a fit, with the reason in `status`.
fn early(r: &Region, n_ss: Option<usize>, n_panel: Option<usize>, status: &str, msg: &str, t: &[f64; 3]) -> RegionOut {
    let o = |x: Option<usize>| x.map(|v| v.to_string()).unwrap_or("NA".to_string());
    // n_sumstats n_panel n_used n_flipped n max_abs_z status converged niter fitted_L n_cs seconds x3 message
    RegionOut { line: format!("{}\t{}\t{}\tNA\tNA\tNA\tNA\t{status}\tNA\tNA\tNA\tNA\t{:.4}\t{:.4}\t{:.4}\t{}\n", r.fields.join("\t"), o(n_ss), o(n_panel),
                              t[0], t[1], t[2], msg.replace(['\n', '\t'], " ")), ..Default::default() }
}

/// Memory this process may use. macOS: the memory of the machine.
#[cfg(target_os = "macos")]
fn memory_limit() -> Option<u64> {
    extern "C" { fn sysctlbyname(name: *const std::ffi::c_char, oldp: *mut std::ffi::c_void, oldlenp: *mut usize, newp: *mut std::ffi::c_void, newlen: usize) -> std::ffi::c_int; }
    let (mut v, mut len) = (0u64, std::mem::size_of::<u64>());
    let rc = unsafe { sysctlbyname(c"hw.memsize".as_ptr(), &mut v as *mut u64 as *mut std::ffi::c_void, &mut len, std::ptr::null_mut(), 0) };
    if rc == 0 && v > 0 { Some(v) } else { None }
}

/// Memory this process may use. Windows: the physical memory that is free now.
#[cfg(windows)]
fn memory_limit() -> Option<u64> {
    #[repr(C)]
    struct MemoryStatusEx { length: u32, memory_load: u32, total_phys: u64, avail_phys: u64, total_page_file: u64, avail_page_file: u64, total_virtual: u64, avail_virtual: u64, avail_extended_virtual: u64 }
    #[link(name = "kernel32")]
    extern "system" { fn GlobalMemoryStatusEx(buffer: *mut MemoryStatusEx) -> i32; }
    let mut m = MemoryStatusEx { length: std::mem::size_of::<MemoryStatusEx>() as u32, memory_load: 0, total_phys: 0, avail_phys: 0, total_page_file: 0, avail_page_file: 0, total_virtual: 0, avail_virtual: 0, avail_extended_virtual: 0 };
    if unsafe { GlobalMemoryStatusEx(&mut m) } != 0 && m.avail_phys > 0 { Some(m.avail_phys) } else { None }
}

/// Memory this process may use: the smaller of the machine's available memory and the limit of
/// the control group it runs in (the allocation of a batch job). None if neither can be read.
#[cfg(not(any(target_os = "macos", windows)))]
fn memory_limit() -> Option<u64> {
    let read = |p: &str| std::fs::read_to_string(p).ok();
    let mut found: Vec<u64> = Vec::new();
    if let Some(m) = read("/proc/meminfo") {
        let field = |name: &str| m.lines().find(|l| l.starts_with(name)).and_then(|l| l.split_whitespace().nth(1)).and_then(|v| v.parse::<u64>().ok()).map(|kb| kb * 1024);
        found.extend(field("MemAvailable:").or(field("MemTotal:")));
    }
    if let Some(cg) = read("/proc/self/cgroup") {
        for line in cg.lines() {
            let f: Vec<&str> = line.splitn(3, ':').collect();
            if f.len() != 3 { continue; }
            let (root, file) = if f[1].is_empty() { ("/sys/fs/cgroup", "memory.max") }                                   // cgroup v2
                else if f[1].split(',').any(|c| c == "memory") { ("/sys/fs/cgroup/memory", "memory.limit_in_bytes") }   // cgroup v1
                else { continue };
            // the limit may sit on any level above the process's own group
            let mut path = f[2].trim_end_matches('/').to_string();
            loop {
                found.extend(read(&format!("{root}{path}/{file}")).and_then(|s| s.trim().parse::<u64>().ok()));
                match path.rfind('/') { Some(i) => path.truncate(i), None => break }
            }
        }
    }
    found.into_iter().filter(|&v| v > 0 && v < (1u64 << 60)).min()
}

/// Upper bound of the memory one region holds while it is worked on: the LD matrix (4 bytes x
/// variants squared), the genotypes it is computed from (the packed calls, a transposed copy
/// and three bit-planes: about 10 bits per variant and sample), and the rows of the summary
/// statistics.
/// `w` is the number of panel variants in the region's window, which bounds the variants used.
fn region_bytes(w: usize, max_variants: usize, n_samples: usize) -> u64 {
    let p = w.min(max_variants) as u64;
    4 * p * p + p * n_samples as u64 * 5 / 4 + ROW_BYTES * w as u64
}

/// Memory per panel variant of a window for the rows of the summary statistics: a row is about
/// 350 bytes (five short strings and three numbers), and a table often lists two to three times
/// the variants the panel has.
const ROW_BYTES: u64 = 1000;

/// Consecutive pieces of `items` whose sizes add up to at most `budget` (a piece holds at least
/// one item, so an item larger than the budget is a piece of its own).
fn pieces_within<T>(items: &[T], size: impl Fn(&T) -> u64, budget: u64) -> Vec<&[T]> {
    let mut out = Vec::new();
    let mut s = 0;
    while s < items.len() {
        let (mut e, mut sum) = (s, 0u64);
        while e < items.len() && (e == s || sum.saturating_add(size(&items[e])) <= budget) { sum = sum.saturating_add(size(&items[e])); e += 1; }
        out.push(&items[s..e]);
        s = e;
    }
    out
}

/// The reference panel: one fileset, or one per chromosome when the prefix holds "{chr}".
struct Panels { one: Option<Panel>, by_chr: HashMap<String, Panel> }

impl Panels {
    /// `chrs`: the chromosomes of the regions, without "chr".
    fn load(bfile: &str, chrs: &[String]) -> Result<Panels, String> {
        if !bfile.contains("{chr}") { return Ok(Panels { one: Some(Panel::load(bfile, Some(chrs))?), by_chr: HashMap::new() }); }
        let wanted: Vec<&String> = chrs.iter().filter(|c| is_autosome(c)).collect();
        let loaded: Vec<Result<Panel, String>> = wanted.par_iter().map(|c| Panel::load(&bfile.replace("{chr}", c), Some(std::slice::from_ref(*c)))).collect();
        let mut by_chr = HashMap::new();
        for (c, p) in wanted.into_iter().zip(loaded) { by_chr.insert(c.clone(), p?); }
        Ok(Panels { one: None, by_chr })
    }

    /// The fileset that holds chromosome `chr` (1 to 22, without "chr").
    fn get(&self, chr: &str) -> &Panel {
        match &self.one { Some(p) => p, None => &self.by_chr[chr] }
    }
}

/// Summary statistics of a region and their match to the panel.
struct Prep { ss: Vec<SsRow>, shared: Vec<(usize, usize)>, n_panel: usize, n_ambiguous: usize, t_ss: f64 }
enum Step<T> { Go(T), Done(RegionOut) }

/// Steps 1 and 2: the summary-statistic window, and its intersection with the panel.
fn prepare(r: &Region, panel: &Panel, cfg: &Cfg) -> Result<Step<Prep>, String> {
    let started = Instant::now();
    let mut t = [0.0f64; 3];
    if !is_autosome(r.chr) { return Ok(Step::Done(early(r, None, None, "not_autosomal", "only chromosomes 1-22 are supported", &t))); }
    let cols = cfg.cols(&r.sumstats)?;
    if r.phenotype.is_some() && cols.pheno.is_none() {
        return Err(format!("{}: the region names a phenotype, but the table has no column '{}' to select it by (set --phenotype-col)", r.sumstats, cfg.names["phenotype"]));
    }
    let parse = |s: &str| if cfg.fread { parse_fread(s) } else { parse_exact(s) };
    let mut ss: Vec<SsRow> = Vec::new();
    // one line of the window: kept if it is a usable row of this region's phenotype
    let mut take = |line: &[u8]| -> Result<(), String> {
        if line.is_empty() { return Ok(()); }
        let f: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
        if f.len() != cols.width { return Err(format!("{}: a line has {} fields, the header has {}", r.sumstats, f.len(), cols.width)); }
        if let (Some(want), Some(c)) = (r.phenotype, cols.pheno) { if f[c] != want.as_bytes() { return Ok(()); } }
        let s = |c: usize| String::from_utf8_lossy(f[c]).trim_end().to_string();
        let (beta_s, se_s) = (s(cols.beta), s(cols.se));
        let (beta, se) = (parse(&beta_s), parse(&se_s));
        if beta.is_nan() || !(se > 0.0) { return Ok(()); }
        let pos: u32 = s(cols.pos).parse().map_err(|_| format!("{}: position '{}' is not an integer", r.sumstats, s(cols.pos)))?;
        ss.push(SsRow { id: cols.id.map(&s).unwrap_or_else(|| format!("{}:{}:{}:{}", r.chr, pos, s(cols.r#ref), s(cols.alt))), pos,
                        r#ref: s(cols.r#ref), alt: s(cols.alt), beta_s, se_s, beta, se, n: cols.n.map(|c| parse(&s(c)) * cfg.n_scale).unwrap_or(f64::NAN) });
        Ok(())
    };
    // the window: with the built-in reader, or through the tabix program if --tabix was given
    match &cfg.tabix {
        None => {
            let (index, file) = cfg.table(&r.sumstats)?;
            index.query_each(&file, r.chr, r.start as u64, r.end as u64, &mut take).map_err(|e| if e.starts_with(&r.sumstats) { e } else { format!("{}: {e}", r.sumstats) })?;
        }
        Some(tabix) => {
            let out = Command::new(tabix).arg(&r.sumstats).arg(format!("{}:{}-{}", r.chr, r.start, r.end)).output()
                .map_err(|e| format!("cannot run {tabix}: {e}"))?;
            if !out.status.success() { return Err(format!("tabix failed on {} for region {}: {}", r.sumstats, r.id, String::from_utf8_lossy(&out.stderr).trim())); }
            for line in out.stdout.split(|&b| b == b'\n') { take(line)?; }
        }
    }
    t[0] = started.elapsed().as_secs_f64();
    if ss.len() < cfg.min_variants { return Ok(Step::Done(early(r, Some(ss.len()), None, "too_few_sumstats", "", &t))); }

    // The panel variants of the window by (position, the two alleles in either order), in file
    // order. Several can share a key: an insertion C>CA and a deletion CA>C at one position.
    let chr = strip_chr(r.chr);
    let empty: Vec<PanelVar> = Vec::new();
    let pv = panel.chrs.get(chr).unwrap_or(&empty);
    let window = panel.window(chr, r.start, r.end)?;
    let mut by_key: HashMap<String, Vec<usize>> = HashMap::with_capacity(window.len());
    for i in window { by_key.entry(allele_key(pv[i].pos, &pv[i].a1, &pv[i].a2)).or_default().push(i); }
    let n_panel = by_key.len();
    // Every row claims one panel variant: (panel index, row, same way round).
    // Rows that agree in position, alleles, beta and se are one observation and the first is used
    // (the eQTL Catalogue repeats a row for every rsID of a variant).
    let mut seen: std::collections::HashSet<(u32, &str, &str, u64, u64)> = std::collections::HashSet::with_capacity(ss.len());
    let mut claims: Vec<(usize, usize, bool)> = Vec::new();
    for (k, row) in ss.iter().enumerate() {
        if !seen.insert((row.pos, row.r#ref.as_str(), row.alt.as_str(), row.beta.to_bits(), row.se.to_bits())) { continue; }
        let Some(candidates) = by_key.get(&allele_key(row.pos, &row.alt, &row.r#ref)) else { continue };
        let same_way = |i: usize| pv[i].a1.eq_ignore_ascii_case(&row.alt) && pv[i].a2.eq_ignore_ascii_case(&row.r#ref);
        if cfg.match_first { claims.push((candidates[0], k, true)); continue; }
        match candidates.iter().find(|&&i| same_way(i)) { Some(&i) => claims.push((i, k, true)), None => claims.push((candidates[0], k, false)) }
    }
    // One row per panel variant. With --allele-match first, a variant claimed by two rows makes
    // the region unusable. Otherwise a row with the alleles the same way round is preferred to
    // rows with them the other way round, and a variant still claimed twice is left out.
    claims.sort_by_key(|c| (c.0, !c.2, c.1));
    let mut shared: Vec<(usize, usize)> = Vec::new(); // (panel index, study row), by panel index
    let mut n_ambiguous = 0usize;
    let mut i = 0;
    while i < claims.len() {
        let mut j = i;
        while j < claims.len() && claims[j].0 == claims[i].0 { j += 1; }
        let same_way = claims[i..j].iter().filter(|c| c.2).count();
        let contenders = if same_way > 0 { same_way } else { j - i };
        if contenders == 1 { shared.push((claims[i].0, claims[i].1)); }
        else if cfg.match_first {
            return Ok(Step::Done(early(r, Some(ss.len()), Some(n_panel), "duplicate_variant", "a variant occurs twice in the summary statistics with different values", &t)));
        } else { n_ambiguous += 1; }
        i = j;
    }
    if shared.len() < cfg.min_variants { return Ok(Step::Done(early(r, Some(ss.len()), Some(n_panel), "too_few_shared", "", &t))); }
    if shared.len() > cfg.max_variants {
        return Ok(Step::Done(early(r, Some(ss.len()), Some(n_panel), "too_many_variants", &format!("{} variants; raise --max-variants to fit it (memory is about 4 bytes x variants squared)", shared.len()), &t)));
    }
    Ok(Step::Go(Prep { ss, shared, n_panel, n_ambiguous, t_ss: t[0] }))
}

/// Step 3 for one region alone: its own LD matrix, in panel order, after the MAF filter.
/// Returns the positions in `prep.shared` that are kept and the matrix.
fn own_ld(r: &Region, prep: &Prep, panel: &Panel, cfg: &Cfg) -> Result<Step<(Vec<usize>, Vec<f32>, f64)>, String> {
    let t1 = Instant::now();
    let pv = &panel.chrs[strip_chr(r.chr)];
    let rows: Vec<u64> = prep.shared.iter().map(|x| pv[x.0].idx).collect();
    let geno = panel.read_rows(&rows)?;
    let keep: Vec<usize> = (0..prep.shared.len()).filter(|&i| geno.maf(i) >= cfg.maf * (1.0 - crate::panel::MAF_EPS)).collect();
    if keep.len() < cfg.min_variants {
        return Ok(Step::Done(early(r, Some(prep.ss.len()), Some(prep.n_panel), "too_few_after_maf", "", &[prep.t_ss, t1.elapsed().as_secs_f64(), 0.0])));
    }
    let ld = geno.ld_matrix(&keep);
    Ok(Step::Go((keep, ld, t1.elapsed().as_secs_f64())))
}

/// Steps 4 to 6: align z, fit, write the sets. `keep` indexes prep.shared; `ld` is their matrix.
fn finish(r: &Region, prep: &Prep, keep: &[usize], ld: Vec<f32>, t_ld: f64, panel: &Panel, cfg: &Cfg) -> RegionOut {
    let mut t = [prep.t_ss, t_ld, 0.0];
    let (ss, shared, n_panel) = (&prep.ss, &prep.shared, prep.n_panel);
    let pv = &panel.chrs[strip_chr(r.chr)];
    let p = keep.len();
    let ld = LdStore::F32(ld);
    let na = "NA".to_string();
    let head = r.fields.join("\t");

    // 4. align z to the matrix: the matrix counts the panel's first allele, beta is for ALT
    let t2 = Instant::now();
    let aligned: Vec<(&PanelVar, &SsRow)> = keep.iter().map(|&k| (&pv[shared[k].0], &ss[shared[k].1])).collect();
    let flip: Vec<bool> = aligned.iter().map(|(v, s)| s.alt.to_uppercase() == v.a2.to_uppercase()).collect();
    let z: Vec<f64> = aligned.iter().zip(&flip).map(|((_, s), &f)| (s.beta / s.se) * if f { -1.0 } else { 1.0 }).collect();
    let n: Option<f64> = if cfg.no_n { None } else if let Some(n) = cfg.n_fixed { Some(n) } else { Some(median_trunc(&aligned.iter().map(|(_, s)| s.n).collect::<Vec<f64>>())) };
    if let Some(nn) = n { if nn.is_nan() { return early(r, Some(ss.len()), Some(n_panel), "no_sample_size", "the sample-size column is missing for every variant", &t); } }

    // 5. SuSiE
    let inp = RssInput { z: Some(&z), bhat: None, shat: None, n, var_y: None, prior_variance: cfg.prior_variance, dimnames_symmetric: true };
    let fail = |e: &susie::FitError, t: &[f64; 3]| early(r, Some(ss.len()), Some(n_panel), if e.is_prior_variance() { "susie_prior_variance" } else { "susie_error" }, &e.0, t);
    let mut rng = RRng::set_seed(cfg.seed);
    let mut fit = match susie::susie_rss(&inp, &ld, &cfg.opt, &mut rng) { Ok(f) => f, Err(e) => { t[2] = t2.elapsed().as_secs_f64(); return fail(&e, &t); } };
    let (converged_full, niter_full) = (fit.converged, fit.niter);
    let mut l_used = cfg.opt.l;
    if !converged_full && cfg.refit_l1 {
        l_used = 1;
        let mut o1 = cfg.opt.clone(); o1.l = 1;
        fit = match susie::susie_rss(&inp, &ld, &o1, &mut rng) { Ok(f) => f, Err(e) => { t[2] = t2.elapsed().as_secs_f64(); return fail(&e, &t); } };
    }
    if cfg.purity_from_ld {
        let mut rng = RRng::set_seed(cfg.seed);
        let corr = |i: usize, j: usize| if i < p && j < p { ld.get(p, i, j) } else { f64::NAN };
        fit.sets = susie::susie_get_cs(fit.l, fit.p, &fit.alpha, &fit.v, fit.null_index, corr, cfg.opt.coverage, cfg.opt.min_abs_corr, cfg.opt.n_purity, cfg.opt.own_coverage, &mut rng);
    }
    t[2] = t2.elapsed().as_secs_f64();
    let n_flipped = flip.iter().filter(|&&f| f).count();
    let max_abs_z = z.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let mut note = if prep.n_ambiguous == 0 { String::new() } else { format!("{} panel variants left out: each matches several rows of the summary statistics with different values", prep.n_ambiguous) };
    // a correction that changed this region's result is said so
    let n_corrected = fit.sets.iter().filter(|s| s.coverage.to_bits() != s.coverage_susier.to_bits()).count();
    if n_corrected > 0 {
        if !note.is_empty() { note.push_str("; "); }
        note.push_str(&format!("coverage of {n_corrected} credible set(s) corrected: susieR reports another set's value"));
    }
    let line = format!("{head}\t{}\t{}\t{}\t{}\t{}\t{}\tok\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{note}\n", ss.len(), n_panel, p, n_flipped,
        n.map(fmt_f).unwrap_or(na.clone()), fmt_f(max_abs_z), if converged_full { "TRUE" } else { "FALSE" }, niter_full, l_used, fit.sets.len(), t[0], t[1], t[2]);

    // 6. credible sets and variants
    let (mut cs, mut vars) = (String::new(), String::new());
    let mut cs_of: Vec<Vec<String>> = vec![Vec::new(); p];
    for set in &fit.sets {
        let name = format!("L{}", set.l_index);
        let real: Vec<usize> = set.members.iter().cloned().filter(|&m| m < p).collect();
        for &m in &real { cs_of[m].push(name.clone()); }
        let Some(&first) = real.first() else { continue };
        let mut top = first;
        for &m in &real { if fit.pip[m] > fit.pip[top] { top = m; } }
        let (v, s) = aligned[top];
        writeln!(cs, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", r.id, name, set.members.len(), fmt_f(set.coverage), fmt_f(set.purity_min),
                 fmt_f(set.purity_mean), fmt_f(set.purity_median), s.id, v.id, s.pos, fmt_f(fit.pip[top]), fmt_f(s.beta / s.se)).unwrap();
    }
    let mut row = |m: usize, cs_name: &str| {
        let (v, s) = aligned[m];
        writeln!(vars, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", r.id, cs_name, s.id, v.id, r.chr, s.pos, s.r#ref, s.alt, s.beta_s, s.se_s,
                 fmt_f(s.beta / s.se), if flip[m] { "TRUE" } else { "FALSE" }, fmt_f(fit.pip[m])).unwrap();
    };
    if cfg.all_variants {
        for m in 0..p { let name = if cs_of[m].is_empty() { "NA".to_string() } else { cs_of[m].join(",") }; row(m, &name); }
    } else {
        for set in &fit.sets { let name = format!("L{}", set.l_index); for &m in set.members.iter().filter(|&&m| m < p) { row(m, &name); } }
    }
    RegionOut { line, cs, vars }
}

fn run_alone(r: &Region, prep: &Prep, panel: &Panel, cfg: &Cfg) -> Result<RegionOut, String> {
    match own_ld(r, prep, panel, cfg)? {
        Step::Done(o) => Ok(o),
        Step::Go((keep, ld, t_ld)) => Ok(finish(r, prep, &keep, ld, t_ld, panel, cfg)),
    }
}

/// A group of regions on overlapping stretches of the panel. The correlation of two variants
/// does not depend on the region, so when the regions share most of their variants (the same
/// gene in many tissues, say) the LD matrix of the union is computed once and each region takes
/// its rows and columns out of it: the same numbers, a fraction of the work.
fn run_cluster(members: &[usize], regions: &[Region], panel: &Panel, cfg: &Cfg) -> Vec<(usize, Result<RegionOut, String>)> {
    let preps: Vec<(usize, Result<Step<Prep>, String>)> = members.par_iter().map(|&i| (i, prepare(&regions[i], panel, cfg))).collect();
    let mut out: Vec<(usize, Result<RegionOut, String>)> = Vec::new();
    let mut go: Vec<(usize, Prep)> = Vec::new();
    for (i, p) in preps {
        match p { Ok(Step::Go(prep)) => go.push((i, prep)), Ok(Step::Done(o)) => out.push((i, Ok(o))), Err(e) => out.push((i, Err(e))) }
    }
    // The regions of a group run side by side, as many at a time as fit the memory budget.
    let matrix = |x: &(usize, Prep)| 4 * (x.1.shared.len() as u64).pow(2);
    let alone = |go: &[(usize, Prep)]| -> Vec<(usize, Result<RegionOut, String>)> {
        pieces_within(go, matrix, cfg.mem_budget).into_iter()
            .flat_map(|piece| piece.par_iter().map(|(i, prep)| (*i, run_alone(&regions[*i], prep, panel, cfg))).collect::<Vec<_>>()).collect()
    };
    if go.len() < 2 || cfg.max_union == 0 { out.extend(alone(&go)); return out; }
    // is one matrix of the union cheaper than a matrix per region?
    let mut union: Vec<usize> = go.iter().flat_map(|(_, p)| p.shared.iter().map(|x| x.0)).collect();
    union.sort_unstable(); union.dedup();
    let sum_sq: f64 = go.iter().map(|(_, p)| (p.shared.len() as f64).powi(2)).sum();
    if union.len() > cfg.max_union || sum_sq < 1.3 * (union.len() as f64).powi(2) { out.extend(alone(&go)); return out; }
    let t1 = Instant::now();
    let chr = strip_chr(regions[go[0].0].chr);
    let pv = &panel.chrs[chr];
    let rows: Vec<u64> = union.iter().map(|&i| pv[i].idx).collect();
    let geno = match panel.read_rows(&rows) { Ok(g) => g, Err(e) => { for (i, _) in &go { out.push((*i, Err(e.clone()))); } return out; } };
    let keep_u: Vec<usize> = (0..union.len()).filter(|&i| geno.maf(i) >= cfg.maf * (1.0 - crate::panel::MAF_EPS)).collect();
    let k = keep_u.len();
    let ld_u = geno.ld_matrix(&keep_u);
    drop(geno);
    // panel index -> row of the union matrix
    let row_of: HashMap<usize, usize> = keep_u.iter().enumerate().map(|(row, &u)| (union[u], row)).collect();
    let t_union = t1.elapsed().as_secs_f64() / go.len() as f64;
    let left = cfg.mem_budget.saturating_sub(4 * (k as u64).pow(2));
    let done: Vec<(usize, Result<RegionOut, String>)> = pieces_within(&go, matrix, left).into_iter().flat_map(|piece| piece.par_iter().map(|(i, prep)| {
        let r = &regions[*i];
        let t2 = Instant::now();
        let keep: Vec<usize> = (0..prep.shared.len()).filter(|&s| row_of.contains_key(&prep.shared[s].0)).collect();
        if keep.len() < cfg.min_variants {
            return (*i, Ok(early(r, Some(prep.ss.len()), Some(prep.n_panel), "too_few_after_maf", "", &[prep.t_ss, t_union, 0.0])));
        }
        let rows_u: Vec<usize> = keep.iter().map(|&s| row_of[&prep.shared[s].0]).collect();
        let p = keep.len();
        let mut ld = vec![0f32; p * p];
        for (a, &ra) in rows_u.iter().enumerate() {
            let src = &ld_u[ra * k..(ra + 1) * k];
            for (dst, &rb) in ld[a * p..(a + 1) * p].iter_mut().zip(rows_u.iter()) { *dst = src[rb]; }
        }
        (*i, Ok(finish(r, prep, &keep, ld, t_union + t2.elapsed().as_secs_f64(), panel, cfg)))
    }).collect::<Vec<_>>()).collect();
    out.extend(done);
    out
}

pub fn finemap(argv: &[String]) -> i32 {
    if argv.is_empty() || argv.iter().any(|a| a == "--help" || a == "-h") { print!("{HELP}"); return if argv.is_empty() { 2 } else { 0 }; }
    match finemap_inner(argv) { Ok(c) => c, Err(e) => { eprintln!("susie_fast finemap: {e}"); 2 } }
}

fn finemap_inner(argv: &[String]) -> Result<i32, String> {
    let mut known: Vec<&str> = vec!["regions", "sumstats", "bfile", "out", "chr-col", "pos-col", "ref-col", "alt-col", "beta-col", "se-col", "n-col", "n",
        "phenotype-col", "id-col", "n-scale", "maf", "min-variants", "max-variants", "tabix", "number-parsing", "threads", "ld-sharing-max-variants", "max-memory", "allele-match"];
    known.extend_from_slice(crate::cli::MODEL_KEYS);
    let mut flags: Vec<&str> = vec!["all-variants", "refit-L1-if-not-converged", "purity-from-ld", "no-ld-sharing"];
    flags.extend_from_slice(crate::cli::MODEL_FLAGS);
    let a = Args::parse(argv, &known, &flags)?;
    a.threads()?;
    let started = Instant::now();
    let (opt, prior_variance) = crate::cli::model_options(&a)?;
    let name = |key: &str, default: &str| a.get(&format!("{key}-col")).unwrap_or(default).to_string();
    let names: HashMap<&'static str, String> = [("chr", name("chr", "chr")), ("pos", name("pos", "pos")), ("ref", name("ref", "REF")), ("alt", name("alt", "ALT")),
        ("beta", name("beta", "beta")), ("se", name("se", "se")), ("n", name("n", "N")), ("phenotype", name("phenotype", "phenotype_id")), ("id", name("id", "snp"))].into_iter().collect();
    let (n_fixed, no_n) = match a.get("n") { None => (None, false), Some("none") => (None, true),
        Some(v) => (Some(v.parse::<f64>().map_err(|_| format!("--n: '{v}' is not a number or 'none'"))?), false) };
    let cfg = Cfg { tabix: a.get("tabix").map(|s| s.to_string()), names, n_fixed, no_n, n_scale: a.f64("n-scale")?.unwrap_or(1.0),
        maf: a.f64("maf")?.unwrap_or(0.01), min_variants: a.usize("min-variants")?.unwrap_or(20), max_variants: a.usize("max-variants")?.unwrap_or(30000), all_variants: a.flag("all-variants"),
        opt, prior_variance, refit_l1: a.flag("refit-L1-if-not-converged"), purity_from_ld: a.flag("purity-from-ld"),
        seed: a.seed()?,
        match_first: match (a.get("allele-match"), a.flag("exact")) {
            (None, exact) => exact, (Some("first"), _) => true, (Some("exact"), false) => false,
            (Some("exact"), true) => return Err("--exact reproduces the stock pipeline, which is --allele-match first; leave --allele-match out".to_string()),
            (Some(v), _) => return Err(format!("--allele-match: '{v}' is not exact or first")) },
        phenotype_col_given: a.has("phenotype-col"),
        fread: match (a.get("number-parsing"), a.flag("exact")) {
            (None, exact) => exact, (Some("fread"), _) => true, (Some("exact"), false) => false,
            (Some("exact"), true) => return Err("--exact reproduces the stock pipeline, which is --number-parsing fread; leave --number-parsing out".to_string()),
            (Some(v), _) => return Err(format!("--number-parsing: '{v}' is not exact or fread")) },
        max_union: if a.flag("no-ld-sharing") { 0 } else { a.usize("ld-sharing-max-variants")?.unwrap_or(16000) },
        mem_budget: match a.f64("max-memory")? {
            Some(gb) if gb > 0.0 && gb.is_finite() => (gb * 1e9) as u64,
            Some(_) => return Err("--max-memory must be a positive number of GB".to_string()),
            None => memory_limit().map(|m| m / 10 * 6).unwrap_or(u64::MAX),
        },
        headers: Mutex::new(HashMap::new()), tables: Mutex::new(HashMap::new()) };
    let regions_path = a.get("regions").ok_or("--regions is required")?;
    let bfile = a.get("bfile").ok_or("--bfile is required")?;
    let out = a.get("out").ok_or("--out is required")?;
    let table = Table::read(regions_path)?;
    let col = |names: &[&str]| names.iter().find_map(|n| table.col(n));
    let c_id = col(&["region_id", "locus_id"]).ok_or(format!("{regions_path}: no column region_id"))?;
    let c_chr = col(&["chr"]).ok_or(format!("{regions_path}: no column chr"))?;
    let c_start = col(&["start"]).ok_or(format!("{regions_path}: no column start"))?;
    let c_end = col(&["end"]).ok_or(format!("{regions_path}: no column end"))?;
    let (c_ss, c_ph) = (col(&["sumstats"]), col(&["phenotype", "phenotype_id"]));
    let template = a.get("sumstats");
    let mut regions: Vec<Region> = Vec::with_capacity(table.rows.len());
    for (k, f) in table.rows.iter().enumerate() {
        let num = |c: usize, what: &str| f[c].parse::<u32>().map_err(|_| format!("{regions_path}: line {}: {what} '{}' is not a positive integer", k + 2, f[c]));
        let mut sumstats = match c_ss { Some(c) if !f[c].is_empty() && f[c] != "NA" => f[c].clone(),
            _ => template.ok_or(format!("{regions_path}: line {}: no sumstats file (add a 'sumstats' column or give --sumstats)", k + 2))?.to_string() };
        for (h, v) in table.header.iter().zip(f.iter()) { sumstats = sumstats.replace(&format!("{{{h}}}"), v); }
        let phenotype = c_ph.map(|c| f[c].as_str()).filter(|s| !s.is_empty() && *s != "NA");
        let (start, end) = (num(c_start, "start")?, num(c_end, "end")?);
        if start > end { return Err(format!("{regions_path}: line {}: start {start} is larger than end {end}", k + 2)); }
        regions.push(Region { fields: f, id: &f[c_id], chr: &f[c_chr], start, end, sumstats, phenotype });
    }
    if regions.is_empty() { return Err(format!("{regions_path}: no regions")); }
    {
        // the output tables refer to a region by its id alone
        let mut ids: std::collections::HashSet<&str> = std::collections::HashSet::with_capacity(regions.len());
        if let Some(r) = regions.iter().find(|r| !ids.insert(r.id)) { return Err(format!("{regions_path}: region_id '{}' occurs more than once", r.id)); }
    }
    crate::io::prepare_out(out)?;
    let mut chrs: Vec<String> = regions.iter().map(|r| strip_chr(r.chr).to_string()).collect();
    chrs.sort(); chrs.dedup();
    let panels = Panels::load(bfile, &chrs)?;
    let t_panel = started.elapsed().as_secs_f64();
    // group regions that lie on overlapping stretches of the panel (see run_cluster)
    let ranges: Vec<Option<(String, usize, usize)>> = regions.iter().map(|r| {
        let chr = strip_chr(r.chr).to_string();
        if !is_autosome(r.chr) { return None; }
        panels.get(&chr).window(&chr, r.start, r.end).ok().map(|w| (chr, w.start, w.end))
    }).collect();
    // chromosome 1 to 22 (anything else first), then position in the panel, then the order of the regions file
    let chr_number = |i: usize| strip_chr(regions[i].chr).parse::<u32>().ok().filter(|c| (1..=22).contains(c)).unwrap_or(0);
    let mut order: Vec<usize> = (0..regions.len()).collect();
    order.sort_by_key(|&i| (chr_number(i), ranges[i].as_ref().map(|r| (r.1, r.2))));
    // what each region may hold in memory, and what its rows alone take
    let est: Vec<u64> = ranges.iter().map(|r| r.as_ref().map(|(c, lo, hi)| region_bytes(hi - lo, cfg.max_variants, panels.get(c).n_samples)).unwrap_or(0)).collect();
    let rows_of = |i: usize| ranges[i].as_ref().map(|(_, lo, hi)| ROW_BYTES * (hi - lo) as u64).unwrap_or(0);
    let mut clusters: Vec<Vec<usize>> = Vec::new();
    let mut first: Option<(String, usize, usize)> = None;
    let mut rows_held = 0u64;   // the rows of every region of a group are in memory together
    for &i in &order {
        let joins = match (&first, &ranges[i]) {
            (Some((c0, lo0, hi0)), Some((c, lo, hi))) if c0 == c && clusters.last().map(|v| v.len()).unwrap_or(0) < 1024
                && rows_held + rows_of(i) <= cfg.mem_budget / 8 => {
                let inter = hi.min(hi0).saturating_sub(*lo.max(lo0)) as f64;
                let uni = (hi.max(hi0) - lo.min(lo0)) as f64;
                uni > 0.0 && inter / uni >= 0.6
            }
            _ => false,
        };
        if joins { clusters.last_mut().unwrap().push(i); rows_held += rows_of(i); } else { clusters.push(vec![i]); first = ranges[i].clone(); rows_held = rows_of(i); }
    }
    // A group may hold all its regions' matrices at once, and one matrix of their union if it
    // shares one; a group above the budget works through its regions in pieces (run_cluster).
    let cost: Vec<u64> = clusters.iter().map(|c| {
        let sum = c.iter().fold(0u64, |s, &i| s.saturating_add(est[i]));
        let span = c.iter().filter_map(|&i| ranges[i].as_ref()).fold((usize::MAX, 0usize), |(lo, hi), r| (lo.min(r.1), hi.max(r.2)));
        let union = if c.len() > 1 && cfg.max_union > 0 && span.1 > span.0 { 4 * ((span.1 - span.0).min(cfg.max_union) as u64).pow(2) } else { 0 };
        sum.saturating_add(union).min(cfg.mem_budget)
    }).collect();
    let mut first_err: Option<String> = None;
    let io = |e: std::io::Error| format!("cannot write the output files {out}.*: {e}");
    let mut f_reg = std::fs::File::create(format!("{out}.regions.tsv")).map_err(io)?;
    let mut f_cs = std::fs::File::create(format!("{out}.cs.tsv")).map_err(io)?;
    let mut f_var = GzEncoder::new(std::fs::File::create(format!("{out}.variants.tsv.gz")).map_err(io)?, flate2::Compression::default());
    // input columns are copied through; one that has the name of an output column is renamed
    const ADDED: &[&str] = &["n_sumstats", "n_panel", "n_used", "n_flipped", "n", "max_abs_z", "status", "converged", "niter", "fitted_L", "n_cs",
                             "seconds_sumstats", "seconds_ld", "seconds_susie", "message"];
    let passed: Vec<String> = table.header.iter().map(|h| if ADDED.contains(&h.as_str()) { format!("{h}.input") } else { h.clone() }).collect();
    writeln!(f_reg, "{}\t{}", passed.join("\t"), ADDED.join("\t")).map_err(io)?;
    writeln!(f_cs, "region_id\tcs\tsize\tcoverage\tmin_abs_corr\tmean_abs_corr\tmedian_abs_corr\ttop_id\ttop_panel_id\ttop_pos\ttop_pip\ttop_z").map_err(io)?;
    writeln!(f_var, "region_id\tcs\tid\tpanel_id\tchr\tpos\tref\talt\tbeta\tse\tz\tflipped\tpip").map_err(io)?;
    let mut n_ok = 0usize;
    // Groups are worked through a batch at a time and written as each batch finishes, so memory
    // does not grow with the number of regions. A batch holds as many groups as fit the memory
    // budget. Rows therefore come out in genomic order (chromosome, then position of the
    // region), whatever the order of the regions file.
    let batch_regions = (64 * rayon::current_num_threads()).max(256);
    let mut next = 0;
    while next < clusters.len() {
        let mut stop = next;
        let (mut count, mut bytes) = (0, 0u64);
        while stop < clusters.len() && count < batch_regions && (stop == next || bytes.saturating_add(cost[stop]) <= cfg.mem_budget) {
            count += clusters[stop].len(); bytes = bytes.saturating_add(cost[stop]); stop += 1;
        }
        let done: Vec<Vec<(usize, Result<RegionOut, String>)>> = clusters[next..stop].par_iter().map(|c| {
            let first = &regions[c[0]];
            if !is_autosome(first.chr) {
                return c.iter().map(|&i| (i, Ok(early(&regions[i], None, None, "not_autosomal", "only chromosomes 1-22 are supported", &[0.0; 3])))).collect();
            }
            // The regions of a group lie on one chromosome. A failure inside the program on one
            // group must not take the other regions of the run with it.
            let run = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| run_cluster(c, &regions, panels.get(strip_chr(first.chr)), &cfg)));
            let mut v = match run {
                Ok(v) => v,
                Err(_) => c.iter().map(|&i| (i, Err("internal error while working on this region (see the message above); please report it".to_string()))).collect(),
            };
            v.sort_by_key(|x| c.iter().position(|&i| i == x.0));
            v
        }).collect();
        for (i, res) in done.into_iter().flatten() {
            match res {
                Ok(o) => {
                    if o.line.contains("\tok\t") { n_ok += 1; }
                    f_reg.write_all(o.line.as_bytes()).map_err(io)?; f_cs.write_all(o.cs.as_bytes()).map_err(io)?; f_var.write_all(o.vars.as_bytes()).map_err(io)?;
                }
                Err(e) => {
                    let status = if e.starts_with("internal error") { "internal_error" } else { "input_error" };
                    writeln!(f_reg, "{}\tNA\tNA\tNA\tNA\tNA\tNA\t{status}\tNA\tNA\tNA\tNA\tNA\tNA\tNA\t{}", regions[i].fields.join("\t"), e.replace(['\n', '\t'], " ")).map_err(io)?;
                    if first_err.is_none() { first_err = Some(e); }
                }
            }
        }
        next = stop;
    }
    f_var.finish().map_err(io)?;
    eprintln!("susie_fast finemap: {} regions, {} fitted, {:.1} s ({:.1} s reading the panel index), {} threads, {}, memory budget {}", regions.len(), n_ok,
              started.elapsed().as_secs_f64(), t_panel, rayon::current_num_threads(), crate::simd::describe(),
              if cfg.mem_budget == u64::MAX { "none".to_string() } else { format!("{:.1} GB", cfg.mem_budget as f64 / 1e9) });
    if let Some(e) = first_err { eprintln!("susie_fast finemap: some regions could not be read, first problem: {e}"); return Ok(1); }
    Ok(0)
}
