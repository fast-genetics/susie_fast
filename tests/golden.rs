// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! Regression test against stock susieR without needing R: tests/golden holds small synthetic
//! regions and, for every option configuration and both supported susieR versions, the digest
//! of the fit that stock susieR returned (validation/make_golden.R). The same digest is computed
//! here from what susie_fast writes; every one of them has to agree.
use md5::{Digest, Md5};
use std::path::Path;
use std::process::Command;

fn read_f64(path: &Path) -> Vec<f64> {
    std::fs::read(path).unwrap().chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect()
}

/// validation/compare_lib.R: fit_digest()
fn digest(out: &Path) -> String {
    let squash = |s: &str| s.split_whitespace().collect::<Vec<_>>().join(" ");
    if let Ok(e) = std::fs::read_to_string(out.join("error.txt")) { return format!("error:{}", squash(&e)); }
    let f = |name: &str| read_f64(&out.join(format!("{name}.f64")));
    let meta = f("meta"); // l, p, sigma2, converged, niter, null_index, n_sets
    let mut x: Vec<f64> = Vec::new();
    for name in ["alpha", "mu", "mu2", "lbf_variable", "V", "KL", "lbf", "elbo"] { x.extend(f(name)); }
    x.push(meta[2]);
    for name in ["pi", "XtXr", "csd", "pip"] { x.extend(f(name)); }
    x.extend([meta[4], meta[3], meta[5]]);
    // sets file: per set index, size, coverage, three purity values, members; the digest has
    // index, coverage, purity, members
    let s = f("sets");
    let mut flat: Vec<f64> = Vec::new();
    let mut i = 0;
    while i < s.len() {
        let k = s[i + 1] as usize;
        flat.push(s[i]); flat.extend(&s[i + 2..i + 6 + k]);
        i += 6 + k;
    }
    x.push(flat.len() as f64);
    x.extend(flat);
    let mut h = Md5::new();
    for v in x {
        let v = if v.is_nan() { f64::NAN } else { v + 0.0 };
        h.update(if v.is_nan() { 0x7ff8_0000_0000_0000u64.to_le_bytes() } else { v.to_le_bytes() });
    }
    h.finalize().iter().map(|b| format!("{b:02x}")).collect()
}

#[test]
fn fits_match_stock_susier() {
    let golden = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/golden");
    let manifest = std::fs::read_to_string(golden.join("manifest.tsv")).unwrap();
    let tmp = std::env::temp_dir().join(format!("susie_fast_golden_{}", std::process::id()));
    // R takes exp, log and pow from the system maths library; susie_fast carries those of the
    // reference platform (fast_core's fast_libm), so every number is the recorded one on every platform.
    // The fingerprint of selftest says so first: if it differs, the build is broken.
    let here = String::from_utf8(Command::new(env!("CARGO_BIN_EXE_susie_fast")).arg("selftest").output().unwrap().stdout).unwrap();
    let here: Vec<&str> = here.lines().filter(|l| l.starts_with("libm")).collect();
    let reference = std::fs::read_to_string(golden.join("libm_fingerprint.txt")).unwrap();
    assert_eq!(here, reference.lines().collect::<Vec<_>>(), "exp, log, pow, fma or sqrt do not give the reference's bits on this machine");
    let (mut n, mut bad) = (0, Vec::new());
    for line in manifest.lines().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        let (case, version, config, flags, want) = (f[0], f[1], f[2], f[3], f[4]);
        let dir = golden.join(case);
        let out = tmp.join(format!("{case}_{version}_{config}"));
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_susie_fast"));
        cmd.args(["fit", "--exact", "--ld"]).arg(dir.join("ld.f64")).args(["--ld-format", "f64", "--seed", "1", "--threads", "1", "--susier-version", version, "--out-bin"]).arg(&out);
        for a in flags.split(' ').filter(|a| !a.is_empty()) { cmd.arg(a.replace("{dir}", dir.to_str().unwrap())); }
        let _ = cmd.output().unwrap();
        n += 1;
        let ok = digest(&out) == want;      // every number of the fit
        if !ok { bad.push(format!("{case} susieR {version} {config}")); }
        let _ = std::fs::remove_dir_all(&out);
    }
    let _ = std::fs::remove_dir_all(&tmp);
    assert!(n > 1000, "golden manifest is unexpectedly short: {n}");
    assert!(bad.is_empty(), "{} of {n} fits differ from stock susieR, first: {:?}", bad.len(), &bad[..bad.len().min(5)]);
}
