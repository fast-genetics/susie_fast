// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! Reading inputs and writing outputs.
use crate::xtx::LdStore;
use flate2::read::MultiGzDecoder;
use std::io::Read;

pub fn read_bytes(path: &str) -> Result<Vec<u8>, String> {
    let raw = std::fs::read(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    if path.ends_with(".gz") || path.ends_with(".bgz") {
        let mut out = Vec::new();
        MultiGzDecoder::new(&raw[..]).read_to_end(&mut out).map_err(|e| format!("cannot decompress {path}: {e}"))?;
        Ok(out)
    } else { Ok(raw) }
}

pub fn read_text(path: &str) -> Result<String, String> {
    String::from_utf8(read_bytes(path)?).map_err(|_| format!("{path} is not valid UTF-8 text"))
}

pub fn read_f64s(path: &str) -> Result<Vec<f64>, String> {
    let raw = std::fs::read(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    if raw.len() % 8 != 0 { return Err(format!("{path}: size is not a multiple of 8 bytes")); }
    Ok(raw.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect())
}

pub fn write_f64s(path: &str, v: &[f64]) -> Result<(), String> {
    let bytes: Vec<u8> = v.iter().flat_map(|x| x.to_le_bytes()).collect();
    std::fs::write(path, bytes).map_err(|e| format!("cannot write {path}: {e}"))
}

/// A number written so that reading it back gives the same double (and R-style NA / Inf).
pub fn fmt_f(x: f64) -> String {
    if x.is_nan() { "NA".into() } else if x.is_infinite() { if x > 0.0 { "Inf".into() } else { "-Inf".into() } } else { format!("{x}") }
}

/// How decimal text is turned into a double by the readers of this module: false (the default)
/// gives the nearest double, true gives what R gives (`--number-parsing fread`, set by `fit`).
/// R's own parser (read.table, as.numeric) and data.table::fread do the same arithmetic and are
/// not always correctly rounded; see finemap::parse_fread.
pub static PARSE_AS_R: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

fn parse_token(t: &str) -> Option<f64> {
    match t {
        "NA" | "NaN" | "nan" | "" => Some(f64::NAN),
        "Inf" | "inf" => Some(f64::INFINITY),
        "-Inf" | "-inf" => Some(f64::NEG_INFINITY),
        _ if PARSE_AS_R.load(std::sync::atomic::Ordering::Relaxed) => { let v = crate::finemap::parse_fread(t); if v.is_nan() { None } else { Some(v) } }
        _ => t.parse::<f64>().ok(),
    }
}

/// The LD matrix, p x p, row-major. Formats: raw little-endian float32 or float64 (what
/// `plink2 --r-unphased square bin4` / `bin8` write), NumPy .npy (float32 or float64), or a text
/// matrix (whitespace-, tab- or comma-separated, optionally gzipped, optional header row and
/// row-name column). `format` is "auto", "f32", "f64", "npy" or "text".
pub fn read_ld(path: &str, p: usize, format: &str) -> Result<LdStore, String> {
    let size = std::fs::metadata(path).map_err(|e| format!("cannot read {path}: {e}"))?.len() as usize;
    let fmt = match format {
        "auto" => {
            if path.ends_with(".npy") { "npy" }
            else if path.ends_with(".gz") || path.ends_with(".txt") || path.ends_with(".tsv") || path.ends_with(".csv") { "text" }
            else if path.ends_with(".f32") || path.ends_with(".bin4") { "f32" }
            else if path.ends_with(".f64") || path.ends_with(".bin8") { "f64" }
            else if looks_like_text(path)? { "text" }
            else if size == 4 * p * p { "f32" } else if size == 8 * p * p { "f64" }
            else {
                return Err(format!("{path}: {size} bytes fit neither a {p} x {p} float32 matrix ({} bytes) nor a float64 one ({} bytes), and the file is not text. \
                                    The matrix must have one row and column per variant of the table, in the same order", 4 * p * p, 8 * p * p));
            }
        }
        "bin4" => "f32", "bin8" => "f64",
        f => f,
    };
    let store = match fmt {
        "f32" => {
            if size != 4 * p * p { return Err(format!("{path}: expected {} bytes for a {p} x {p} float32 matrix, found {size}", 4 * p * p)); }
            let raw = std::fs::read(path).map_err(|e| format!("cannot read {path}: {e}"))?;
            LdStore::F32(raw.chunks_exact(4).map(|c| f32::from_le_bytes(c.try_into().unwrap())).collect())
        }
        "f64" => {
            if size != 8 * p * p { return Err(format!("{path}: expected {} bytes for a {p} x {p} float64 matrix, found {size}", 8 * p * p)); }
            LdStore::F64(read_f64s(path)?)
        }
        "npy" => read_npy(path, p)?,
        "text" => {
            let text = read_text(path)?;
            let mut vals: Vec<f64> = Vec::with_capacity(p * p);
            let mut first = true;
            for line in text.lines() {
                let toks: Vec<&str> = line.split(|c: char| c == '\t' || c == ',' || c == ' ').filter(|t| !t.is_empty()).collect();
                if toks.is_empty() { continue; }
                let nums: Vec<Option<f64>> = toks.iter().map(|t| parse_token(t.trim_matches('"'))).collect();
                if first {
                    first = false;
                    if nums.iter().any(|x| x.is_none()) { continue; } // header row
                }
                let row: &[Option<f64>] = if nums.len() == p + 1 { &nums[1..] } else { &nums };
                if row.len() != p { return Err(format!("{path}: a row has {} values, expected {p}", row.len())); }
                for x in row { vals.push(x.ok_or_else(|| format!("{path}: non-numeric entry"))?); }
            }
            if vals.len() != p * p { return Err(format!("{path}: found {} values, expected {p} x {p}", vals.len())); }
            LdStore::F64(vals)
        }
        f => return Err(format!("unknown LD format '{f}'")),
    };
    Ok(demote(store))
}

/// Whether the first 4 kB of a file are what a text matrix is made of. A binary matrix of
/// floats holds bytes outside this set almost at once (the diagonal's 1.0 has zero bytes).
fn looks_like_text(path: &str) -> Result<bool, String> {
    let mut head = vec![0u8; 4096];
    let n = std::fs::File::open(path).and_then(|mut f| f.read(&mut head)).map_err(|e| format!("cannot read {path}: {e}"))?;
    Ok(n > 0 && head[..n].iter().all(|&b| b == b'\t' || b == b'\n' || b == b'\r' || (32..127).contains(&b)))
}

/// Doubles that are all exactly representable in float32 are stored as float32: same numbers,
/// half the memory traffic.
pub fn demote(s: LdStore) -> LdStore {
    match s {
        LdStore::F64(v) => {
            if v.iter().all(|&x| (x as f32) as f64 == x) { LdStore::F32(v.iter().map(|&x| x as f32).collect()) }
            else { LdStore::F64(v) }
        }
        s => s,
    }
}

fn read_npy(path: &str, p: usize) -> Result<LdStore, String> {
    let raw = std::fs::read(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    if raw.len() < 12 || &raw[..6] != b"\x93NUMPY" { return Err(format!("{path} is not a .npy file")); }
    let (hlen, start) = if raw[6] == 1 { (u16::from_le_bytes([raw[8], raw[9]]) as usize, 10) }
                        else { (u32::from_le_bytes([raw[8], raw[9], raw[10], raw[11]]) as usize, 12) };
    if raw.len() < start + hlen { return Err(format!("{path}: the .npy header is cut off")); }
    let header = String::from_utf8_lossy(&raw[start..start + hlen]).to_string();
    let data = &raw[start + hlen..];
    let fortran = header.contains("'fortran_order': True");
    let f4 = header.contains("'<f4'") || header.contains("'|f4'");
    let f8 = header.contains("'<f8'") || header.contains("'|f8'");
    if !f4 && !f8 { return Err(format!("{path}: only little-endian float32 or float64 arrays are supported ({header})")); }
    let width = if f4 { 4 } else { 8 };
    if data.len() != width * p * p { return Err(format!("{path}: array is not {p} x {p}")); }
    let get = |k: usize| -> f64 {
        if f4 { f32::from_le_bytes(data[4 * k..4 * k + 4].try_into().unwrap()) as f64 }
        else { f64::from_le_bytes(data[8 * k..8 * k + 8].try_into().unwrap()) }
    };
    // row-major out; a Fortran-ordered array is stored column-major
    let idx = |i: usize, j: usize| if fortran { j * p + i } else { i * p + j };
    if f4 { Ok(LdStore::F32((0..p * p).map(|k| get(idx(k / p, k % p)) as f32).collect())) }
    else { Ok(LdStore::F64((0..p * p).map(|k| get(idx(k / p, k % p))).collect())) }
}

/// A delimited table with a header line (tab, comma or whitespace).
pub struct Table { pub header: Vec<String>, pub rows: Vec<Vec<String>> }

impl Table {
    pub fn read(path: &str) -> Result<Table, String> {
        let text = read_text(path)?;
        let mut lines = text.lines().filter(|l| !l.trim().is_empty());
        let first = lines.next().ok_or_else(|| format!("{path} is empty"))?;
        let blank_separated = !first.contains('\t') && !first.contains(',');
        let delim: fn(char) -> bool = if first.contains('\t') { |c| c == '\t' } else if first.contains(',') { |c| c == ',' } else { |c| c == ' ' };
        let split = |l: &str| -> Vec<String> { l.split(delim).filter(|t| !t.is_empty() || !blank_separated).map(|t| t.trim().trim_matches('"').to_string()).collect() };
        let header = split(first);
        let rows: Vec<Vec<String>> = lines.map(split).collect();
        for (k, r) in rows.iter().enumerate() {
            if r.len() != header.len() { return Err(format!("{path}: line {} has {} fields, the header has {}", k + 2, r.len(), header.len())); }
        }
        Ok(Table { header, rows })
    }
    pub fn col(&self, name: &str) -> Option<usize> { self.header.iter().position(|h| h == name) }
    pub fn numeric(&self, c: usize, path: &str) -> Result<Vec<f64>, String> {
        self.rows.iter().enumerate().map(|(k, r)| parse_token(&r[c]).ok_or_else(|| format!("{path}: line {}: '{}' is not a number", k + 2, r[c]))).collect()
    }
}

/// Make sure the files of an output prefix can be written: its directory is created if it is
/// missing. Returns an error that names the place.
pub fn prepare_out(prefix: &str) -> Result<(), String> {
    if let Some(dir) = std::path::Path::new(prefix).parent() {
        if !dir.as_os_str().is_empty() { std::fs::create_dir_all(dir).map_err(|e| format!("cannot create the output directory {}: {e}", dir.display()))?; }
    }
    Ok(())
}
