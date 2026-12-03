// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! The LD reference panel (PLINK1 binary fileset) and the LD matrix.
//!
//! Replaces `plink2 --extract <ids> --maf 0.01 --r-unphased square bin4 ref-based`: the variants
//! of one locus are read straight out of the genotype file, filtered on minor allele frequency,
//! and their pairwise unphased correlations are computed as plink2 computes them. The filter
//! and the matrix are fast_core's (`fast_plink2`, with its own answer key made by plink2); this
//! module reads the fileset: the sample file for the founders, the variant file for the
//! positions, and the rows of the genotype file that a region needs.
//!
//! Like plink2, only founders (samples with both parental ids "0") are used.
use std::collections::HashMap;
use std::fs::File;
use fast_tabix::ReadAt;
pub use fast_plink2::Genotypes;

pub struct PanelVar { pub idx: u64, pub pos: u32, pub id: String, pub a1: String, pub a2: String }

pub struct Panel {
    /// samples used: the founders
    pub n_samples: usize,
    n_file_samples: usize,
    /// indices of the founders among the file's samples, when some samples are not founders
    founders: Option<Vec<usize>>,
    geno: File,
    pub chrs: HashMap<String, Vec<PanelVar>>,   // per chromosome, file order
    pub sorted: HashMap<String, bool>,
}

pub fn strip_chr(s: &str) -> &str { s.strip_prefix("chr").unwrap_or(s) }

/// plink2 computes LD on chromosome X (and Y, MT) with its own haploid rules, which are not
/// reproduced here; only the autosomes 1-22 are accepted.
pub fn is_autosome(chr: &str) -> bool { matches!(strip_chr(chr).parse::<u32>(), Ok(c) if (1..=22).contains(&c)) }

impl Panel {
    /// Open a PLINK1 binary fileset and index the variants of the wanted chromosomes
    /// (all chromosomes if `want_chrs` is None). Chromosome names are stored without "chr".
    pub fn load(prefix: &str, want_chrs: Option<&[String]>) -> Result<Panel, String> {
        let ext = |e: &str| format!("{prefix}.{e}");
        let fam = std::fs::read(ext("fam")).map_err(|e| format!("cannot read the sample file of {prefix}: {e}"))?;
        let mut founder_idx: Vec<usize> = Vec::new();
        let mut n_file_samples = 0usize;
        for line in fam.split(|&b| b == b'\n') {
            let f: Vec<&[u8]> = line.split(|&b| b == b'\t' || b == b' ' || b == b'\r').filter(|x| !x.is_empty()).collect();
            if f.is_empty() { continue; }
            if f.len() < 4 { return Err(format!("{prefix}: a sample line has fewer than 4 fields")); }
            if f[2] == b"0" && f[3] == b"0" { founder_idx.push(n_file_samples); }
            n_file_samples += 1;
        }
        if founder_idx.is_empty() { return Err(format!("{prefix}: no founders (samples with both parental ids 0)")); }
        let bim = std::fs::read(ext("bim")).map_err(|e| format!("cannot read the variant file of {prefix}: {e}"))?;
        let mut chrs: HashMap<String, Vec<PanelVar>> = HashMap::new();
        if let Some(w) = want_chrs { for c in w { chrs.insert(strip_chr(c).to_string(), Vec::new()); } }
        let mut idx: u64 = 0;
        // most lines belong to chromosomes that are not wanted: look at the first field only
        let wanted: Option<Vec<Vec<u8>>> = want_chrs.map(|w| w.iter().map(|c| strip_chr(c).as_bytes().to_vec()).collect());
        let mut start = 0usize;
        while start < bim.len() {
            let end = memchr::memchr(b'\n', &bim[start..]).map(|k| start + k).unwrap_or(bim.len());
            let line = &bim[start..end];
            start = end + 1;
            if let Some(w) = &wanted {
                let fe = line.iter().position(|&b| b == b'\t' || b == b' ').unwrap_or(line.len());
                if fe > 0 {
                    let c = &line[..fe];
                    let c = c.strip_prefix(b"chr").unwrap_or(c);
                    if !w.iter().any(|x| x.as_slice() == c) { idx += 1; continue; }
                }
            }
            let mut f = line.split(|&b| b == b'\t' || b == b' ' || b == b'\r').filter(|x| !x.is_empty());
            let Some(chr_raw) = f.next() else { continue };
            let chr = strip_chr(std::str::from_utf8(chr_raw).map_err(|_| "variant file is not text")?);
            let slot = if want_chrs.is_some() { chrs.get_mut(chr) } else { Some(chrs.entry(chr.to_string()).or_default()) };
            if let Some(v) = slot {
                let mut field = || -> Result<&str, String> {
                    std::str::from_utf8(f.next().ok_or_else(|| format!("{prefix}: variant line {} has fewer than 6 fields", idx + 1))?).map_err(|_| "variant file is not text".to_string())
                };
                let id = field()?.to_string();
                field()?;
                let pos: u32 = field()?.parse().map_err(|_| format!("{prefix}: variant line {}: position is not an integer", idx + 1))?;
                let a1 = field()?.to_string();
                let a2 = field()?.to_string();
                v.push(PanelVar { idx, pos, id, a1, a2 });
            }
            idx += 1;
        }
        let geno = File::open(ext("bed")).map_err(|e| format!("cannot open the genotype file of {prefix}: {e}"))?;
        let mut magic = [0u8; 3];
        geno.read_exact_at(&mut magic, 0).map_err(|e| format!("{prefix}: {e}"))?;
        if magic != [0x6c, 0x1b, 0x01] { return Err(format!("{prefix}: not a variant-major PLINK1 genotype file")); }
        let bpv = (n_file_samples + 3) / 4;
        let size = geno.metadata().map_err(|e| format!("{prefix}: {e}"))?.len();
        if size != 3 + idx * bpv as u64 {
            return Err(format!("{prefix}: genotype file has {size} bytes, expected {} for {idx} variants and {n_file_samples} samples", 3 + idx * bpv as u64));
        }
        let sorted = chrs.iter().map(|(c, v)| (c.clone(), v.windows(2).all(|w| w[0].pos <= w[1].pos))).collect();
        let founders = if founder_idx.len() == n_file_samples { None } else { Some(founder_idx.clone()) };
        Ok(Panel { n_samples: founder_idx.len(), n_file_samples, founders, geno, chrs, sorted })
    }

    /// Indices (into the chromosome's vector) of the variants with start <= pos <= end, file order.
    pub fn window(&self, chr: &str, start: u32, end: u32) -> Result<std::ops::Range<usize>, String> {
        let Some(v) = self.chrs.get(chr) else { return Ok(0..0) };
        if !self.sorted[chr] { return Err(format!("the panel's chromosome {chr} is not sorted by position")); }
        let lo = v.partition_point(|x| x.pos < start);
        let hi = v.partition_point(|x| x.pos <= end);
        Ok(lo..hi)
    }

    /// Read the genotypes of the given variants (row indices of the file, ascending), founders only.
    pub fn read_rows(&self, rows: &[u64]) -> Result<Genotypes, String> {
        let bpv = (self.n_file_samples + 3) / 4;
        let mut out = vec![0u8; rows.len() * bpv];
        let io = |e: std::io::Error| format!("reading genotypes: {e}");
        if !rows.is_empty() {
            let (lo, hi) = (rows[0], rows[rows.len() - 1]);
            let span = (hi - lo + 1) as usize;
            if span <= rows.len() * 4 {
                let mut buf = vec![0u8; span * bpv];
                self.geno.read_exact_at(&mut buf, 3 + lo * bpv as u64).map_err(io)?;
                for (k, &r) in rows.iter().enumerate() {
                    let o = (r - lo) as usize * bpv;
                    out[k * bpv..(k + 1) * bpv].copy_from_slice(&buf[o..o + bpv]);
                }
            } else {
                for (k, &r) in rows.iter().enumerate() {
                    self.geno.read_exact_at(&mut out[k * bpv..(k + 1) * bpv], 3 + r * bpv as u64).map_err(io)?;
                }
            }
        }
        Ok(match &self.founders {
            Some(f) => Genotypes::founders(&out, rows.len(), self.n_file_samples, f),
            None => Genotypes::new(out, rows.len(), self.n_samples),
        })
    }
}

/// The LD matrix of the variants `keep`, with the vector instructions `simd::level()` allows
/// (SUSIE_FAST_SIMD caps it; every level gives the same bytes).
pub fn ld_matrix(geno: &Genotypes, keep: &[usize]) -> Vec<f32> {
    geno.ld_matrix_at(keep, fast_plink2::simd::Level::from_number(crate::simd::level()))
}
