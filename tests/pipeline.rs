// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! The parts around the SuSiE fit, on a small synthetic panel (tests/data, made by plink2 --dummy
//! with missing calls and non-founders):
//!   * the LD matrix must equal, byte for byte, the one plink2 wrote for the same panel;
//!   * the built-in reader of tabix-indexed tables must return the lines of a window;
//!   * the batch command must reproduce its recorded output.
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;

fn data() -> PathBuf { Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data") }
fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("susie_fast_{name}_{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}
fn bin() -> Command { Command::new(env!("CARGO_BIN_EXE_susie_fast")) }

#[test]
fn ld_equals_plink2() {
    let out = tmp("ld");
    for simd in ["1", "2", "3"] {
        let st = bin().env("SUSIE_FAST_SIMD", simd).args(["ld", "--bfile"]).arg(data().join("dummy"))
            .args(["--region", "1:0-100000000", "--maf", "0.01", "--threads", "2", "--out"]).arg(out.join("d")).output().unwrap();
        assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
        assert_eq!(std::fs::read(out.join("d.ld.f32")).unwrap(), std::fs::read(data().join("dummy.plink2_ld.f32")).unwrap(), "LD matrix differs from plink2 (code path {simd})");
        assert_eq!(std::fs::read(out.join("d.ld.vars")).unwrap(), std::fs::read(data().join("dummy.plink2_ld.vars")).unwrap(), "variant list differs from plink2");
    }
    let _ = std::fs::remove_dir_all(out);
}

/// A variant whose frequency lies exactly on --maf: plink2 counts the second allele, and its rounding
/// then drops a variant with one copy of the first allele among 1,000 people at --maf 0.0005, and keeps
/// one with one copy of the second. Up to 2.2.2 the two were the other way round. Checked with plink2
/// 2.0.0-b.1.4 on the same fileset.
#[test]
fn maf_filter_rounds_as_plink2_at_the_threshold() {
    let out = tmp("maf");
    let panel = out.join("p");
    let mut bed = vec![0x6c, 0x1b, 0x01];
    // everybody homozygous for the second allele (3) or for the first (0), person 1 heterozygous (2)
    for hom in [3u8, 0] {
        let all = hom | hom << 2 | hom << 4 | hom << 6;
        bed.push(all & !3 | 2);
        bed.extend(std::iter::repeat(all).take(249));
    }
    std::fs::write(panel.with_extension("bed"), bed).unwrap();
    std::fs::write(panel.with_extension("bim"), "1\tone_a1\t0\t100\tA\tG\n1\tone_a2\t0\t200\tA\tG\n").unwrap();
    std::fs::write(panel.with_extension("fam"), (1..=1000).map(|i| format!("p{i} p{i} 0 0 0 -9\n")).collect::<String>()).unwrap();
    for (maf, want) in [("0.0005", "one_a2\n"), ("0.0004", "one_a1\none_a2\n")] {
        let st = bin().args(["ld", "--bfile"]).arg(&panel).args(["--region", "1:0-1000", "--maf", maf, "--out"]).arg(out.join("d")).output().unwrap();
        assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
        assert_eq!(std::fs::read_to_string(out.join("d.ld.vars")).unwrap(), want, "--maf {maf}");
    }
    let _ = std::fs::remove_dir_all(out);
}

#[test]
fn window_reader_returns_the_window() {
    let table = data().join("sumstats.tsv.gz");
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(&table).unwrap()).read_to_string(&mut text).unwrap();
    for (chr, lo, hi) in [("1", 30u64, 40u64), ("chr1", 0, 5), ("1", 150, 100000), ("1", 77, 77), ("1", 600, 700), ("2", 1, 100)] {
        let want: Vec<&str> = text.lines().skip(1).filter(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let pos: u64 = f[1].parse().unwrap();
            f[0] == chr.trim_start_matches("chr") && pos >= lo && pos <= hi
        }).collect();
        let got = bin().arg("window").arg(&table).arg(format!("{chr}:{lo}-{hi}")).output().unwrap();
        let got = String::from_utf8(got.stdout).unwrap();
        assert_eq!(got.lines().collect::<Vec<_>>(), want, "window {chr}:{lo}-{hi}");
    }
}

/// susie_fast carries exp, log and pow of the reference platform (fast_core's fast_libm), so the recorded
/// tables must come out the same on every platform. Checked first: the fingerprint of selftest.
fn reference_libm() -> bool {
    let here = String::from_utf8(bin().arg("selftest").output().unwrap().stdout).unwrap();
    let here: Vec<&str> = here.lines().filter(|l| l.starts_with("libm")).collect();
    let reference = std::fs::read_to_string(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/golden/libm_fingerprint.txt")).unwrap();
    assert_eq!(here, reference.lines().collect::<Vec<_>>(), "exp, log, pow, fma or sqrt do not give the reference's bits on this machine");
    true
}

/// Two numbers written as text: the same text.
fn same_number(exact: bool, a: &str, b: &str, what: &str) {
    if exact { assert_eq!(a, b, "{what}"); return; }
    let (x, y): (f64, f64) = (a.parse().unwrap(), b.parse().unwrap());
    assert!((x - y).abs() <= 1e-6, "{what}: {x} vs {y}");
}

fn table(path: &Path) -> Vec<Vec<String>> {
    let raw = std::fs::read(path).unwrap();
    let mut text = String::new();
    if path.extension().map(|e| e == "gz").unwrap_or(false) { flate2::read::MultiGzDecoder::new(&raw[..]).read_to_string(&mut text).unwrap(); }
    else { text = String::from_utf8(raw).unwrap(); }
    text.lines().map(|l| l.split('\t').map(|s| s.to_string()).collect()).collect()
}

#[test]
fn finemap_reproduces_recorded_output() {
    let out = tmp("finemap");
    let exact = reference_libm();
    for sharing in [&[][..], &["--no-ld-sharing"][..]] {
        let st = bin().current_dir(data()).args(["finemap", "--regions", "regions.tsv", "--sumstats", "sumstats.tsv.gz", "--bfile", "dummy",
            "--all-variants", "--threads", "2", "--out"]).arg(out.join("f")).args(sharing).output().unwrap();
        assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
        // which regions were fitted and on which variants: exact (columns up to n_cs, minus timings)
        let (got, want) = (table(&out.join("f.regions.tsv")), table(&data().join("expected/finemap.regions.tsv")));
        assert_eq!(got.len(), want.len());
        for (g, w) in got.iter().zip(&want) {
            let key = |r: &Vec<String>| [&r[0..9], &r[11..12]].concat(); // through n_flipped, n and status; max_abs_z and the fit follow
            assert_eq!(key(g), key(w));
        }
        // the PIP of every variant
        let (got, want) = (table(&out.join("f.variants.tsv.gz")), table(&data().join("expected/finemap.variants.tsv.gz")));
        assert_eq!(got.len(), want.len());
        for (g, w) in got.iter().zip(&want).skip(1) {
            assert_eq!(g[..8], w[..8], "variant rows differ");
            assert_eq!(g[11], w[11], "allele flip differs");
            same_number(exact, &g[12], &w[12], &format!("PIP of {} in {}", g[2], g[0]));
        }
    }
    let _ = std::fs::remove_dir_all(out);
}

/// The worked example of examples/README.md (public data: 1000 Genomes, GTEx, an LDL GWAS).
#[test]
fn example_gives_the_expected_tables() {
    let ex = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples");
    let out = tmp("example");
    let exact = reference_libm();
    let st = bin().current_dir(&ex).args(["finemap", "--regions", "data/regions_gtex.tsv", "--sumstats", "data/gtex_liver_sort1.tsv.gz",
        "--bfile", "data/kg38_eur_sort1", "--chr-col", "chromosome", "--pos-col", "position", "--ref-col", "ref", "--alt-col", "alt",
        "--n-col", "an", "--n-scale", "0.5", "--phenotype-col", "molecular_trait_id", "--id-col", "rsid", "--threads", "2", "--out"])
        .arg(out.join("gtex_liver")).output().unwrap();
    assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
    let (got, want) = (table(&out.join("gtex_liver.cs.tsv")), table(&ex.join("expected/gtex_liver.cs.tsv")));
    assert_eq!(got.len(), want.len(), "number of credible sets");
    for (g, w) in got.iter().zip(&want).skip(1) {
        assert_eq!((&g[0], &g[1], &g[2], &g[7]), (&w[0], &w[1], &w[2], &w[7]), "credible set, its size or its top variant");
        for k in [3, 10] { same_number(exact, &g[k], &w[k], &format!("{} of {} {}", want[0][k], g[0], g[1])); } // coverage and the top PIP
    }
    // the memory budget decides how many regions run at once, never the numbers: with a budget
    // far below one region's matrix the three regions run one after the other and give the same files
    let st = bin().current_dir(&ex).args(["finemap", "--regions", "data/regions_gtex.tsv", "--sumstats", "data/gtex_liver_sort1.tsv.gz",
        "--bfile", "data/kg38_eur_sort1", "--chr-col", "chromosome", "--pos-col", "position", "--ref-col", "ref", "--alt-col", "alt",
        "--n-col", "an", "--n-scale", "0.5", "--phenotype-col", "molecular_trait_id", "--id-col", "rsid", "--threads", "2", "--max-memory", "0.0001", "--out"])
        .arg(out.join("gtex_liver_small")).output().unwrap();
    assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
    assert!(String::from_utf8_lossy(&st.stderr).contains("memory budget 0.0 GB"));
    assert_eq!(std::fs::read(out.join("gtex_liver_small.cs.tsv")).unwrap(), std::fs::read(out.join("gtex_liver.cs.tsv")).unwrap(), "credible sets under a tiny memory budget");
    // one fileset per chromosome ("{chr}" in the prefix) gives the same files as the single fileset
    for e in ["bed", "bim", "fam"] { std::fs::copy(ex.join(format!("data/kg38_eur_sort1.{e}")), out.join(format!("panel_chr1.{e}"))).unwrap(); }
    let st = bin().current_dir(&ex).args(["finemap", "--regions", "data/regions_gtex.tsv", "--sumstats", "data/gtex_liver_sort1.tsv.gz", "--bfile"])
        .arg(out.join("panel_chr{chr}")).args(["--chr-col", "chromosome", "--pos-col", "position", "--ref-col", "ref", "--alt-col", "alt",
        "--n-col", "an", "--n-scale", "0.5", "--phenotype-col", "molecular_trait_id", "--id-col", "rsid", "--threads", "2", "--out"])
        .arg(out.join("gtex_liver_bychr")).output().unwrap();
    assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
    assert_eq!(std::fs::read(out.join("gtex_liver_bychr.cs.tsv")).unwrap(), std::fs::read(out.join("gtex_liver.cs.tsv")).unwrap(), "credible sets with a per-chromosome panel");
    let st = bin().args(["ld", "--bfile"]).arg(out.join("panel_chr{chr}")).args(["--region", "1:109000000-110000000", "--threads", "2", "--out"]).arg(out.join("bychr")).output().unwrap();
    assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
    let st = bin().args(["ld", "--bfile"]).arg(ex.join("data/kg38_eur_sort1")).args(["--region", "1:109000000-110000000", "--threads", "2", "--out"]).arg(out.join("single")).output().unwrap();
    assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
    assert_eq!(std::fs::read(out.join("bychr.ld.f32")).unwrap(), std::fs::read(out.join("single.ld.f32")).unwrap(), "LD matrix with a per-chromosome panel");
    let st = bin().current_dir(&ex).args(["finemap", "--regions", "data/regions_gwas.tsv", "--sumstats", "data/ldl_gwas_sort1.tsv.gz",
        "--bfile", "data/kg38_eur_sort1", "--chr-col", "chromosome", "--pos-col", "base_pair_location", "--alt-col", "effect_allele",
        "--ref-col", "other_allele", "--beta-col", "beta", "--se-col", "standard_error", "--n-col", "n", "--id-col", "rsid", "--threads", "2", "--out"])
        .arg(out.join("ldl")).output().unwrap();
    assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
    let (got, want) = (table(&out.join("ldl.regions.tsv")), table(&ex.join("expected/ldl.regions.tsv")));
    // variants read, matched, used and flipped, the sample size and the status (the fit itself does not converge)
    assert_eq!(got[1][..9], want[1][..9]);
    assert_eq!(got[1][10], want[1][10]);
    let _ = std::fs::remove_dir_all(out);
}

/// Which panel variant a row of the table is matched to when several lie at its position with
/// its two alleles (tests/data/make_allele_match.py describes the panel and the table).
#[test]
fn rows_are_matched_to_the_panel_variant_with_their_alleles() {
    let out = tmp("alleles");
    let run = |mode: &str| {
        let st = bin().current_dir(data()).args(["finemap", "--regions", "am_regions.tsv", "--sumstats", "am.tsv.gz", "--bfile", "am",
            "--all-variants", "--threads", "1", "--allele-match", mode, "--out"]).arg(out.join(mode)).output().unwrap();
        assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
        table(&out.join(format!("{mode}.regions.tsv")))[1].clone()
    };
    // exact: 60 panel variants at 59 keys; the one listed twice with different values is left out
    let r = run("exact");
    assert_eq!((r[5].as_str(), r[6].as_str(), r[7].as_str(), r[10].as_str()), ("59", "59", "0", "ok"), "{r:?}");
    assert!(r[18].starts_with("1 panel variants left out"), "{r:?}");
    let vars = table(&out.join("exact.variants.tsv.gz"));
    let matched = |id: &str| vars.iter().find(|v| v[2] == id).map(|v| (v[3].clone(), v[11].clone()));
    for id in ["ins", "del", "one_way"] { assert_eq!(matched(id), Some((id.to_string(), "FALSE".to_string())), "row {id}"); }
    for id in ["other_way", "twice", "twice_again"] { assert_eq!(matched(id), None, "row {id} must not be used"); }
    // first: the insertion and the deletion both go to the first of the two, and the region is not fitted
    let r = run("first");
    assert_eq!(r[10], "duplicate_variant", "{r:?}");
    let _ = std::fs::remove_dir_all(out);
}

/// The two modes. --exact is every correction switched off at once and nothing else; the default
/// (improved) is every correction switched on. Each correction has its own switch.
#[test]
fn exact_mode_is_all_corrections_off() {
    let ex = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples");
    let out = tmp("modes");
    let run = |name: &str, flags: &[&str]| -> std::process::Output {
        bin().current_dir(&ex).args(["finemap", "--regions", "data/regions_gtex.tsv", "--sumstats", "data/gtex_liver_sort1.tsv.gz",
            "--bfile", "data/kg38_eur_sort1", "--chr-col", "chromosome", "--pos-col", "position", "--ref-col", "ref", "--alt-col", "alt",
            "--n-col", "an", "--n-scale", "0.5", "--phenotype-col", "molecular_trait_id", "--id-col", "rsid", "--all-variants", "--threads", "1", "--out"])
            .arg(out.join(name)).args(flags).output().unwrap()
    };
    let files = |name: &str| -> Vec<Vec<u8>> {
        let cs = std::fs::read(out.join(format!("{name}.cs.tsv"))).unwrap();
        let t = table(&out.join(format!("{name}.regions.tsv")));
        let keep: Vec<usize> = (0..t[0].len()).filter(|&i| !t[0][i].starts_with("seconds_")).collect(); // without the three timings
        let regions: Vec<u8> = t.iter().flat_map(|r| keep.iter().map(|&i| r[i].clone()).collect::<Vec<_>>().join("\t").into_bytes()).collect();
        let vars = table(&out.join(format!("{name}.variants.tsv.gz"))).iter().flat_map(|r| r.join("\t").into_bytes()).collect();
        vec![cs, regions, vars]
    };
    for (name, flags) in [("exact", &["--exact"][..]), ("off", &["--allele-match", "first", "--number-parsing", "fread", "--own-coverage", "false"][..]),
                          ("default", &[][..]), ("on", &["--allele-match", "exact", "--number-parsing", "exact", "--own-coverage", "true"][..])] {
        let st = run(name, flags);
        assert!(st.status.success(), "{name}: {}", String::from_utf8_lossy(&st.stderr));
    }
    assert_eq!(files("exact"), files("off"), "--exact against the three switches off");
    assert_eq!(files("default"), files("on"), "the default against the three switches on");
    // --exact cannot be combined with a correction switched on
    for flags in [&["--exact", "--own-coverage"][..], &["--exact", "--allele-match", "exact"][..], &["--exact", "--number-parsing", "exact"][..]] {
        let st = run("refused", flags);
        assert_eq!(st.status.code(), Some(2), "{flags:?}: {}", String::from_utf8_lossy(&st.stderr));
        assert!(String::from_utf8_lossy(&st.stderr).contains("--exact"), "{flags:?}");
    }
    let _ = std::fs::remove_dir_all(out);
}

/// The correction of the coverage column on a bundled case where it matters: susieR reports
/// another set's coverage for a set kept after an impure one. The improved mode gives each set
/// its own and says so; the exact mode gives susieR's. Members and purity are the same.
#[test]
fn own_coverage_is_corrected_and_reported() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/golden/case15_big_set");
    let out = tmp("coverage");
    std::fs::create_dir_all(&out).unwrap();
    let run = |name: &str, flags: &[&str]| -> (String, Vec<Vec<String>>) {
        let st = bin().args(["fit", "--ld"]).arg(dir.join("ld.f64")).args(["--ld-format", "f64", "--seed", "1", "--threads", "1", "--out"]).arg(out.join(name))
            .args(["--n", "300000", "--estimate-prior-variance", "false", "--z-bin", "{dir}/z.f64"].iter().map(|a| a.replace("{dir}", dir.to_str().unwrap()))).args(flags).output().unwrap();
        assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
        (String::from_utf8_lossy(&st.stderr).to_string(), table(&out.join(format!("{name}.cs.tsv"))))
    };
    let (log, improved) = run("improved", &[]);
    let (log_exact, exact) = run("exact", &["--exact"]);
    assert!(log.contains("is corrected"), "the improved mode must say that it corrected a coverage: {log}");
    assert!(!log_exact.contains("is corrected"), "{log_exact}");
    assert_eq!(improved.len(), exact.len());
    let mut changed = 0;
    for (i, e) in improved.iter().zip(&exact) {
        assert_eq!((&i[0], &i[1], &i[3..]), (&e[0], &e[1], &e[3..]), "only the coverage column may differ");
        if i[2] != e[2] { changed += 1; }
    }
    assert!(changed > 0);
    assert!(std::fs::read_to_string(out.join("improved.summary.json")).unwrap().contains(&format!("\"coverage_corrected_sets\": {changed}")));
    assert!(std::fs::read_to_string(out.join("exact.summary.json")).unwrap().contains("\"exact_mode\": true"));
    let _ = std::fs::remove_dir_all(out);
}

/// `fit` reads decimal text as R does only in the exact mode. "2.36258437532526" is a number that
/// R (read.table, as.numeric, data.table::fread) reads one unit in the last place too low.
#[test]
fn fit_reads_numbers_as_r_only_in_exact_mode() {
    let out = tmp("parsing");
    std::fs::create_dir_all(&out).unwrap();
    std::fs::write(out.join("z.tsv"), "id\tz\na\t2.36258437532526\nb\t0.5\n").unwrap();
    std::fs::write(out.join("ld.txt"), "1 0.1\n0.1 1\n").unwrap();
    let z_of = |name: &str, flags: &[&str]| -> String {
        let st = bin().args(["fit", "--n", "5000", "--threads", "1", "--sumstats"]).arg(out.join("z.tsv")).arg("--ld").arg(out.join("ld.txt"))
            .args(["--ld-format", "text", "--out"]).arg(out.join(name)).args(flags).output().unwrap();
        assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
        let t = table(&out.join(format!("{name}.variants.tsv")));
        let zc = t[0].iter().position(|h| h == "z").unwrap();
        t[1][zc].clone()
    };
    let nearest = f64::from_bits(0x4002e692a310802b);
    let as_r = f64::from_bits(0x4002e692a310802a);
    assert_eq!(z_of("default", &[]).parse::<f64>().unwrap(), nearest);
    assert_eq!(z_of("on", &["--number-parsing", "exact"]).parse::<f64>().unwrap(), nearest);
    assert_eq!(z_of("exact", &["--exact"]).parse::<f64>().unwrap(), as_r);
    assert_eq!(z_of("fread", &["--number-parsing", "fread"]).parse::<f64>().unwrap(), as_r);
    let st = bin().args(["fit", "--exact", "--number-parsing", "exact", "--n", "5000", "--sumstats"]).arg(out.join("z.tsv")).arg("--ld").arg(out.join("ld.txt"))
        .arg("--out").arg(out.join("x")).output().unwrap();
    assert_eq!(st.status.code(), Some(2));
    let _ = std::fs::remove_dir_all(out);
}

/// Inputs that must be refused with a message, not half-read or silently reinterpreted.
#[test]
fn bad_inputs_are_refused() {
    let out = tmp("refuse");
    let err = |args: &[&str]| -> (i32, String) {
        let st = bin().current_dir(data()).args(args).arg("--out").arg(out.join("x")).output().unwrap();
        (st.status.code().unwrap(), String::from_utf8_lossy(&st.stderr).to_string())
    };
    let base = ["finemap", "--sumstats", "sumstats.tsv.gz", "--bfile", "dummy", "--threads", "1"];
    let with = |extra: &[&str]| -> Vec<String> { base.iter().chain(extra).map(|s| s.to_string()).collect() };
    let call = |extra: &[&str]| { let v = with(extra); err(&v.iter().map(|s| s.as_str()).collect::<Vec<_>>()) };
    // a table cut off in the middle: the window that runs into the cut is an error, not a short region
    let cut = out.join("cut.tsv.gz");
    let whole = std::fs::read(data().join("sumstats.tsv.gz")).unwrap();
    std::fs::write(&cut, &whole[..whole.len() / 2]).unwrap();
    std::fs::copy(data().join("sumstats.tsv.gz.tbi"), out.join("cut.tsv.gz.tbi")).unwrap();
    let st = bin().arg("window").arg(&cut).arg("1:0-100000").output().unwrap();
    assert_eq!(st.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&st.stderr).contains("truncated"), "{}", String::from_utf8_lossy(&st.stderr));
    // regions that name a phenotype, a table without the column to select it by
    let (code, msg) = call(&["--regions", "regions.tsv", "--phenotype-col", "no_such_column"]);
    assert!(code != 0 && msg.contains("no_such_column"), "{code} {msg}");
    // region lists
    for (name, text, want) in [("twice", "region_id\tchr\tstart\tend\nr\t1\t0\t200\nr\t1\t10\t300\n", "more than once"),
                               ("reversed", "region_id\tchr\tstart\tend\nr\t1\t200\t100\n", "larger than end")] {
        let path = out.join(format!("{name}.tsv"));
        std::fs::write(&path, text).unwrap();
        let (code, msg) = call(&["--regions", path.to_str().unwrap()]);
        assert_eq!(code, 2, "{name}");
        assert!(msg.contains(want), "{name}: {msg}");
    }
    // options
    for (extra, want) in [(&["--regions", "regions.tsv", "--threads", "2"][..], "given twice"), (&["--regions", "regions.tsv", "--n-purity", "1"][..], "--n-purity"),
                          (&["--regions", "regions.tsv", "--allele-match", "best"][..], "--allele-match"), (&["--regions", "regions.tsv", "--seed", "4294967297"][..], "--seed")] {
        let (code, msg) = call(extra);
        assert_eq!(code, 2, "{extra:?}");
        assert!(msg.contains(want), "{extra:?}: {msg}");
    }
    // a switch given as false is off
    let files = |tag: &str, extra: &[&str]| {
        let st = bin().current_dir(data()).args(["finemap", "--regions", "regions.tsv", "--sumstats", "sumstats.tsv.gz", "--bfile", "dummy", "--threads", "1"])
            .args(extra).arg("--out").arg(out.join(tag)).output().unwrap();
        assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
        table(&out.join(format!("{tag}.variants.tsv.gz"))).len()
    };
    assert_eq!(files("off", &["--all-variants", "false"]), files("absent", &[]));
    assert!(files("on", &["--all-variants"]) > files("absent2", &[]));
    let _ = std::fs::remove_dir_all(out);
}

/// One block of bgzip and a tabix index for it (`tabix -s 1 -b 2 -e 2`), written here because the tests
/// have neither program to call. Only for a table whose rows are all on chromosome 1 at positions below
/// 16,385: one window of the linear index, which is all the reader of `finemap` takes from the index.
fn write_bgzip_with_index(path: &Path, text: &str) {
    use std::io::Write;
    let mut crc = flate2::Crc::new();
    crc.update(text.as_bytes());
    let mut z = flate2::write::DeflateEncoder::new(Vec::new(), flate2::Compression::default());
    z.write_all(text.as_bytes()).unwrap();
    let z = z.finish().unwrap();
    assert!(z.len() + 26 <= 65536, "the table does not fit in one bgzip block");
    let mut file = vec![31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0]; // gzip header with the BC field
    file.extend(((z.len() + 25) as u16).to_le_bytes());                         // block size minus one
    file.extend(&z);
    file.extend(crc.sum().to_le_bytes());
    file.extend((text.len() as u32).to_le_bytes());
    file.extend([31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0]); // the empty block that ends a bgzip file
    std::fs::write(path, file).unwrap();
    let first_row = text.find('\n').unwrap() as u64 + 1; // virtual offset of the first row: block 0, behind the header
    let mut tbi = b"TBI\x01".to_vec();
    // one reference, generic format, columns of chromosome, start and end, comment character, no lines skipped, names
    for v in [1i32, 0, 1, 2, 2, b'#' as i32, 0, 2] { tbi.extend(v.to_le_bytes()); }
    tbi.extend(b"1\0");
    tbi.extend(1i32.to_le_bytes()); tbi.extend(0u32.to_le_bytes()); tbi.extend(1i32.to_le_bytes()); // one bin, number 0, one chunk
    tbi.extend(first_row.to_le_bytes()); tbi.extend((text.len() as u64).to_le_bytes());           // the chunk: all the rows
    tbi.extend(1i32.to_le_bytes()); tbi.extend(first_row.to_le_bytes());                           // linear index: one window
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    gz.write_all(&tbi).unwrap();
    std::fs::write(format!("{}.tbi", path.display()), gz.finish().unwrap()).unwrap();
}

/// No command reads a p-value (AGENTS.md). A table that has a p column, with a p of 0 and one written
/// as 1e-400 (below the smallest double, as a large study stores it), gives the files of the table
/// without it, byte for byte: `finemap` on the bundled table of tests/data and `fit` on the bundled case01_plain,
/// in both modes. The column sits between the standard error and the next one.
#[test]
fn a_p_value_column_changes_nothing() {
    let out = tmp("pvalue");
    // the p column of each row: zero, 1e-400, a number that rounds to the smallest double, NA, ordinary values
    let p_values = ["0", "1e-400", "4.9e-324", "NA", "0.03", "1", "5e-8", "0", "0.5", "1e-400"];
    let with_p = |text: &str, after: usize| -> String {
        text.lines().enumerate().map(|(k, l)| {
            let mut f: Vec<&str> = l.split('\t').collect();
            f.insert(after + 1, if k == 0 { "p_value" } else { p_values[(k - 1) % p_values.len()] });
            f.join("\t") + "\n"
        }).collect()
    };
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(data().join("sumstats.tsv.gz")).unwrap()).read_to_string(&mut text).unwrap();
    let table_p = with_p(&text, 5); // chr pos REF ALT beta se | p_value | N phenotype_id snp
    write_bgzip_with_index(&out.join("sumstats_p.tsv.gz"), &table_p);
    // the file really has the column, and the reader returns it with its values
    let rows = bin().arg("window").arg(out.join("sumstats_p.tsv.gz")).arg("1:0-100000").output().unwrap();
    let rows = String::from_utf8(rows.stdout).unwrap();
    assert_eq!(rows.lines().count(), text.lines().count() - 1, "the table with the p column is read whole");
    assert!(rows.lines().any(|l| l.split('\t').nth(6) == Some("0")) && rows.lines().any(|l| l.split('\t').nth(6) == Some("1e-400")));

    let finemap = |sumstats: &Path, name: &str, mode: &str| -> Vec<String> {
        let mut cmd = bin();
        cmd.current_dir(data()).args(["finemap", "--regions", "regions.tsv", "--all-variants", "--threads", "1", "--bfile", "dummy", "--sumstats"]).arg(sumstats)
            .arg("--out").arg(out.join(name));
        if !mode.is_empty() { cmd.arg(mode); }
        let st = cmd.output().unwrap();
        assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
        let t = table(&out.join(format!("{name}.regions.tsv")));
        let keep: Vec<usize> = (0..t[0].len()).filter(|&i| !t[0][i].starts_with("seconds_")).collect(); // without the three timings
        let regions: String = t.iter().map(|r| keep.iter().map(|&i| r[i].clone()).collect::<Vec<_>>().join("\t") + "\n").collect();
        let vars: String = table(&out.join(format!("{name}.variants.tsv.gz"))).iter().map(|r| r.join("\t") + "\n").collect();
        vec![std::fs::read_to_string(out.join(format!("{name}.cs.tsv"))).unwrap(), regions, vars]
    };
    for mode in ["", "--exact"] {
        let (plain, with) = (finemap(&data().join("sumstats.tsv.gz"), "plain", mode), finemap(&out.join("sumstats_p.tsv.gz"), "with_p", mode));
        assert!(!plain[0].is_empty() && plain[2].len() > 1000, "the run must fit something"); // credible sets and variants were written
        for (k, what) in ["credible sets", "regions", "variants"].iter().enumerate() { assert_eq!(plain[k], with[k], "finemap {mode}: a p column changed the {what}"); }
    }

    // fit: beta and standard error of the 20 variants of a bundled case, as a text table
    let case = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/golden/case01_plain");
    let read = |name: &str| -> Vec<f64> { std::fs::read(case.join(name)).unwrap().chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect() };
    let (beta, se) = (read("bhat.f64"), read("shat.f64"));
    let plain: String = std::iter::once("id\tbeta\tse\n".to_string()).chain((0..beta.len()).map(|k| format!("v{k}\t{:?}\t{:?}\n", beta[k], se[k]))).collect();
    std::fs::write(out.join("fit.tsv"), &plain).unwrap();
    std::fs::write(out.join("fit_p.tsv"), with_p(&plain, 2)).unwrap(); // id beta se | p_value
    for mode in ["", "--exact"] {
        let run = |table: &str, name: &str| -> Vec<String> {
            let mut cmd = bin();
            cmd.args(["fit", "--n", "200", "--threads", "1", "--ld-format", "f64", "--sumstats"]).arg(out.join(table)).arg("--ld").arg(case.join("ld.f64")).arg("--out").arg(out.join(name));
            if !mode.is_empty() { cmd.arg(mode); }
            let st = cmd.output().unwrap();
            assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
            // the summary without its two timings
            let summary: String = std::fs::read_to_string(out.join(format!("{name}.summary.json"))).unwrap().lines().filter(|l| !l.contains("\"seconds_")).map(|l| l.to_string() + "\n").collect();
            vec![summary, std::fs::read_to_string(out.join(format!("{name}.variants.tsv"))).unwrap(), std::fs::read_to_string(out.join(format!("{name}.cs.tsv"))).unwrap()]
        };
        let (a, b) = (run("fit.tsv", "fit_plain"), run("fit_p.tsv", "fit_with_p"));
        assert!(a[1].len() > 500, "the run must write the variants");
        for (k, what) in ["summary", "variants", "credible sets"].iter().enumerate() { assert_eq!(a[k], b[k], "fit {mode}: a p column changed the {what}"); }
    }
    let _ = std::fs::remove_dir_all(out);
}
