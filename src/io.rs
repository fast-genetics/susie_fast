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
        "-nan" | "-NaN" => Some(f64::NAN),
        _ if PARSE_AS_R.load(std::sync::atomic::Ordering::Relaxed) => { let v = crate::finemap::parse_fread(t); if v.is_nan() { None } else { Some(v) } }
        _ => t.parse::<f64>().ok(),
    }
}

/// The LD matrix, p x p, row-major. Formats: raw little-endian float32 or float64 (what
/// `plink2 --r-unphased square bin4` / `bin8` write), NumPy .npy (float32 or float64), or a text
/// matrix (whitespace-, tab- or comma-separated, optionally gzipped, optional header line and
/// row-name column, see `read_text_matrix`). `format` is "auto", "f32", "f64", "npy" or "text".
pub fn read_ld(path: &str, p: usize, format: &str, names: &LdNames) -> Result<LdStore, String> {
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
        "text" => read_text_matrix(path, p, names)?,
        f => return Err(format!("unknown LD format '{f}'")),
    };
    Ok(demote(store))
}

/// What a text LD matrix is compared with: the variant ids of the z table (None when the table
/// has none, then labels in the matrix cannot be compared and the order is the table's) and
/// whether the exact mode reads by position.
pub struct LdNames<'a> { pub ids: Option<&'a [String]>, pub exact: bool }

fn split_fields(line: &str, delim: char) -> Vec<String> {
    let mut f: Vec<String> = if delim == ' ' { line.split_whitespace().map(|t| t.to_string()).collect() }
                              else { line.trim_end_matches('\r').split(delim).map(|t| t.to_string()).collect() };
    for t in f.iter_mut() { *t = t.trim().trim_matches('"').to_string(); }
    if delim != ' ' { while f.len() > 1 && f.last().map_or(false, |t| t.is_empty()) { f.pop(); } }   // a trailing separator (plink 1.9)
    f
}

/// Labels that only number the rows or columns (R's V1..Vp, 1..p, pandas' 0..p-1, positions
/// when the ids are names): not names of variants, so there is nothing to compare.
fn generic_labels(l: &[String]) -> bool {
    let p = l.len();
    (0..2).any(|base| l.iter().enumerate().all(|(i, t)| *t == (i + base).to_string()))
        || l.iter().enumerate().all(|(i, t)| *t == format!("V{}", i + 1) || *t == format!("X{}", i + 1)) && p > 0
}

/// The permutation to apply, or an error, when the labels of one axis are compared with the ids.
/// Ok(None): read by position (identical order, or nothing to compare).
fn label_order(path: &str, axis: &str, labels: &[String], names: &LdNames) -> Result<Option<Vec<usize>>, String> {
    let ids = match names.ids { Some(i) => i, None => return Ok(None) };
    if labels == ids { return Ok(None); }
    let mut sorted_l: Vec<&String> = labels.iter().collect(); sorted_l.sort();
    let mut sorted_i: Vec<&String> = ids.iter().collect(); sorted_i.sort();
    if sorted_l != sorted_i {
        if generic_labels(labels) || labels.iter().all(|t| t.parse::<f64>().is_ok()) && !ids.iter().all(|t| t.parse::<f64>().is_ok()) { return Ok(None); }
        let k = labels.iter().position(|t| !ids.contains(t)).unwrap_or(0);
        return Err(format!("{path}: the {axis} labels are not the ids of the table (for example '{}'); the matrix must hold the variants of the table, \
                            in any order if it is labelled with their ids. Remove the labels to read it by position", labels[k]));
    }
    if (1..ids.len()).any(|i| ids[..i].contains(&ids[i])) { return Err(format!("{path}: the ids of the table are not unique, so the {axis} labels cannot be matched by name")); }
    if names.exact {
        return Err(format!("{path}: the {axis} labels name the variants in another order than the table. --exact reads a matrix by position, as susieR does; \
                            reorder the matrix to the order of the table, or leave --exact out to have it reordered by name"));
    }
    Ok(Some(ids.iter().map(|id| labels.iter().position(|t| t == id).unwrap()).collect()))
}

/// A text matrix. Separator: tab, else comma, else blanks, decided by the first line; a comma in
/// a tab- or blank-separated file is a mistake (decimal comma) and is refused, not split.
/// Layout from the counts: p + 1 non-empty lines mean a header line, p mean none; rows of p + 1
/// fields mean a row-name column, rows of p fields none; the header has p fields, or p + 1 with
/// a corner cell when there are row names. Labels are compared with the ids of the table (see
/// `label_order`); numbers are never mistaken for a header.
fn read_text_matrix(path: &str, p: usize, names: &LdNames) -> Result<LdStore, String> {
    let text = read_text(path)?;
    let lines: Vec<&str> = text.lines().filter(|l| !l.trim().is_empty()).collect();
    let first = lines.first().ok_or_else(|| format!("{path} is empty"))?;
    let delim = if first.contains('\t') { '\t' } else if first.contains(',') { ',' } else { ' ' };
    let header = match lines.len() {
        n if n == p + 1 => true,
        n if n == p => false,
        n => return Err(format!("{path}: {n} non-empty lines; a {p} x {p} matrix has {p} lines, or {} with a header line", p + 1)),
    };
    let fields: Vec<Vec<String>> = lines.iter().map(|l| split_fields(l, delim)).collect();
    let body = &fields[usize::from(header)..];
    let width = body[0].len();
    if width != p && width != p + 1 { return Err(format!("{path}: line {} has {width} fields; expected {p} values, or {} with a row name first", usize::from(header) + 1, p + 1)); }
    let row_names = width == p + 1;
    for (k, r) in body.iter().enumerate() {
        if r.len() != width { return Err(format!("{path}: line {} has {} fields, the first row has {width}: all rows need {p} values, optionally with a row name", k + 1 + usize::from(header), r.len())); }
    }
    let col_labels: Option<Vec<String>> = if header {
        let h = &fields[0];
        if h.len() == p { Some(h.clone()) }
        else if h.len() == p + 1 && row_names { Some(h[1..].to_vec()) }
        else { return Err(format!("{path}: the header line has {} fields; expected {p}{}", h.len(), if row_names { format!(" or {} with a corner cell", p + 1) } else { String::new() })); }
    } else { None };
    let row_labels: Option<Vec<String>> = if row_names { Some(body.iter().map(|r| r[0].clone()).collect()) } else { None };
    let mut vals: Vec<f64> = Vec::with_capacity(p * p);
    for (k, r) in body.iter().enumerate() {
        for t in &r[usize::from(row_names)..] {
            match parse_token(t) {
                Some(x) => vals.push(x),
                None => {
                    let hint = if t.contains(',') { " (a comma inside a tab- or blank-separated file; a decimal comma is not read)" } else { "" };
                    return Err(format!("{path}: line {}: '{t}' is not a number{hint}", k + 1 + usize::from(header)));
                }
            }
        }
    }
    let by_row = match &row_labels { Some(l) => label_order(path, "row", l, names)?, None => None };
    let by_col = match &col_labels { Some(l) => label_order(path, "column", l, names)?, None => None };
    if by_row.is_some() || by_col.is_some() {
        // a correlation matrix has the same variants on both axes: labels on one axis order the other too
        let r = by_row.clone().or_else(|| if col_labels.is_some() && row_labels.is_none() { by_col.clone() } else { None }).unwrap_or_else(|| (0..p).collect());
        let c = by_col.clone().or_else(|| if row_labels.is_some() && col_labels.is_none() { by_row.clone() } else { None }).unwrap_or_else(|| (0..p).collect());
        let mut out = Vec::with_capacity(p * p);
        for i in 0..p { for j in 0..p { out.push(vals[r[i] * p + c[j]]); } }
        vals = out;
        eprintln!("Note: the labels of the LD matrix {path} name the variants in another order than the table; the matrix was reordered by name ({} of {p} {}).",
                  (0..p).filter(|&i| r[i] != i || c[i] != i).count(), "positions moved");
    }
    Ok(LdStore::F64(vals))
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
