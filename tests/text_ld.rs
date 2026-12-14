// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! Text LD matrices (`fit --ld matrix.txt`): every ordinary export of a matrix, with or without a
//! header line, with or without row names, with text or numeric labels, separated by tabs, blanks
//! or commas, either fits as the plain numeric file does or is refused with the cause. Labels
//! are compared with the ids of the table: a permutation is reordered by name in the default mode
//! (with a Note) and stops `--exact`; other names stop both. (Issue 71 of fast-genetics/skills.)
use std::path::{Path, PathBuf};
use std::process::Command;

const P: usize = 6;
const IDS: [&str; P] = ["rs10", "rs20", "rs30", "rs40", "rs50", "rs60"];
const POS: [&str; P] = ["1000", "2000", "3000", "4000", "5000", "6000"];
const Z: [f64; P] = [7.5, 6.9, 1.2, -0.4, 0.3, -2.2];

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("susie_fast_textld_{name}_{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}
/// An AR(1) correlation matrix with 0.6^|i-j|, as text that is not a round binary number.
fn matrix() -> Vec<Vec<String>> {
    (0..P).map(|i| (0..P).map(|j| format!("{}", 0.6f64.powi((i as i32 - j as i32).abs()))).collect()).collect()
}
fn sumstats(dir: &Path, with_ids: bool) -> PathBuf {
    let f = dir.join(if with_ids { "z_ids.tsv" } else { "z_plain.tsv" });
    let mut s = String::from(if with_ids { "snp\tz\n" } else { "z\n" });
    for i in 0..P { if with_ids { s += &format!("{}\t{}\n", IDS[i], Z[i]); } else { s += &format!("{}\n", Z[i]); } }
    std::fs::write(&f, s).unwrap();
    f
}
fn fit(dir: &Path, sums: &Path, ld: &Path, exact: bool, tag: &str) -> (bool, String, String) {
    let mut c = Command::new(env!("CARGO_BIN_EXE_susie_fast"));
    c.args(["fit", "--sumstats"]).arg(sums).arg("--ld").arg(ld).args(["--n", "5000", "--L", "3", "--seed", "1", "--threads", "1", "--out"]).arg(dir.join(tag));
    if exact { c.arg("--exact"); }
    let o = c.output().unwrap();
    let table = std::fs::read_to_string(dir.join(format!("{tag}.variants.tsv"))).unwrap_or_default();
    (o.status.success(), String::from_utf8_lossy(&o.stderr).to_string(), table)
}
#[derive(Clone, Copy, PartialEq, Debug)]
enum Head { None, Plain, CornerEmpty, CornerLabel }
fn render(m: &[Vec<String>], head: Head, rownames: bool, labels: &[&str], row_labels: &[&str], sep: char, quote: bool) -> String {
    let q = |x: &str| if quote { format!("\"{x}\"") } else { x.to_string() };
    let s = sep.to_string();
    let mut lines: Vec<String> = Vec::new();
    match head {
        Head::None => {}
        Head::Plain => lines.push(labels.iter().map(|x| q(x)).collect::<Vec<_>>().join(&s)),
        Head::CornerEmpty => lines.push(format!("{}{}{}", if sep == ' ' { "\"\"".to_string() } else { String::new() }, s, labels.iter().map(|x| q(x)).collect::<Vec<_>>().join(&s))),
        Head::CornerLabel => lines.push(format!("{}{}{}", q("snp"), s, labels.iter().map(|x| q(x)).collect::<Vec<_>>().join(&s))),
    }
    for (i, r) in m.iter().enumerate() {
        let mut f: Vec<String> = Vec::new();
        if rownames { f.push(q(row_labels[i])); }
        f.extend(r.iter().cloned());
        lines.push(f.join(&s));
    }
    lines.join("\n") + "\n"
}
fn reference(dir: &Path, exact: bool) -> String {
    let ld = dir.join("plain.tsv");
    std::fs::write(&ld, render(&matrix(), Head::None, false, &[], &[], '\t', false)).unwrap();
    let (ok, err, t) = fit(dir, &sumstats(dir, true), &ld, exact, "ref");
    assert!(ok, "reference failed: {err}");
    t
}

#[test]
fn every_ordinary_layout_fits_as_the_plain_file_does() {
    let dir = tmp("grid");
    for exact in [true, false] {
        let want = reference(&dir, exact);
        assert!(want.contains("rs10"));
        let mut n = 0;
        for head in [Head::None, Head::Plain, Head::CornerEmpty, Head::CornerLabel] {
            for rownames in [false, true] {
                if !rownames && matches!(head, Head::CornerEmpty | Head::CornerLabel) { continue; }
                for labels in [&IDS, &POS] {
                    for sep in ['\t', ' ', ','] {
                        for quote in [false, true] {
                            if head == Head::CornerEmpty && sep == ' ' && !quote { continue; }   // an empty cell cannot be written with blanks
                            let f = dir.join("layout.txt");
                            std::fs::write(&f, render(&matrix(), head, rownames, labels, labels, sep, quote)).unwrap();
                            for with_ids in [true, false] {
                                // without ids in the table nothing can be compared: the order is the table's
                                let (ok, err, got) = fit(&dir, &sumstats(&dir, with_ids), &f, exact, "lay");
                                let what = format!("exact={exact} head={head:?} rownames={rownames} labels={} sep={sep:?} quote={quote} ids={with_ids}: {err}", labels[0]);
                                assert!(ok, "refused: {what}");
                                let want_here = if with_ids { want.clone() } else { want.replace("rs10", "1").replace("rs20", "2").replace("rs30", "3").replace("rs40", "4").replace("rs50", "5").replace("rs60", "6") };
                                assert_eq!(got, want_here, "wrong fit: {what}");
                                assert!(!err.contains("Note:"), "{what}: {err}");
                                n += 1;
                            }
                        }
                    }
                }
            }
        }
        assert!(n > 100, "{n}");
    }
    let _ = std::fs::remove_dir_all(dir);
}

#[test]
fn generic_labels_of_unnamed_matrices_are_not_names() {
    // R write.table on a matrix without dimnames: "V1".. and "1"..; pandas on an array: 0..p-1
    let dir = tmp("generic");
    let want = reference(&dir, false);
    let v: Vec<String> = (1..=P).map(|i| format!("V{i}")).collect();
    let n1: Vec<String> = (1..=P).map(|i| i.to_string()).collect();
    let n0: Vec<String> = (0..P).map(|i| i.to_string()).collect();
    for lab in [v, n1, n0] {
        let l: Vec<&str> = lab.iter().map(|s| s.as_str()).collect();
        for (head, rn) in [(Head::Plain, true), (Head::CornerEmpty, true), (Head::Plain, false)] {
            let f = dir.join("g.txt");
            std::fs::write(&f, render(&matrix(), head, rn, &l, &l, '\t', false)).unwrap();
            let (ok, err, got) = fit(&dir, &sumstats(&dir, true), &f, false, "g");
            assert!(ok && got == want, "{lab:?} {head:?} {rn}: {err}");
        }
    }
}

#[test]
fn reordered_labels_are_reordered_by_name_or_stop_exact() {
    let dir = tmp("perm");
    let want = reference(&dir, false);
    // the whole matrix in the order of the ids reversed, labels intact
    let order: Vec<usize> = (0..P).rev().collect();
    let m = matrix();
    let rev: Vec<Vec<String>> = order.iter().map(|&i| order.iter().map(|&j| m[i][j].clone()).collect()).collect();
    let labels: Vec<&str> = order.iter().map(|&i| IDS[i]).collect();
    for (head, rn) in [(Head::Plain, true), (Head::CornerLabel, true), (Head::Plain, false)] {
        let f = dir.join("rev.tsv");
        std::fs::write(&f, render(&rev, head, rn, &labels, &labels, '\t', false)).unwrap();
        let (ok, err, got) = fit(&dir, &sumstats(&dir, true), &f, false, "rev");
        assert!(ok, "{head:?} {rn}: {err}");
        assert_eq!(got, want, "{head:?} {rn}: reordering by name gives another fit");
        assert!(err.contains("Note:") && err.contains("reorder"), "{err}");
        let (ok, err, _) = fit(&dir, &sumstats(&dir, true), &f, true, "rev_exact");
        assert!(!ok && err.contains("another order") && err.contains("--exact"), "{err}");
    }
}

#[test]
fn other_names_and_bad_files_are_refused_with_the_cause() {
    let dir = tmp("bad");
    let other: Vec<&str> = vec!["a", "b", "c", "d", "e", "f"];
    let f = dir.join("m.tsv");
    for exact in [false, true] {
        std::fs::write(&f, render(&matrix(), Head::Plain, true, &other, &other, '\t', false)).unwrap();
        let (ok, err, _) = fit(&dir, &sumstats(&dir, true), &f, exact, "o");
        assert!(!ok && err.contains("not the ids"), "{err}");
    }
    // a decimal comma inside a tab-separated file
    let mut m = matrix();
    for i in 0..P { m[i][i] = "1,0".to_string(); }
    std::fs::write(&f, render(&m, Head::None, false, &[], &[], '\t', false)).unwrap();
    let (ok, err, _) = fit(&dir, &sumstats(&dir, true), &f, false, "c");
    assert!(!ok && err.contains("1,0") && err.contains(f.to_str().unwrap()), "{err}");
    // one line too many or too few
    let text = render(&matrix(), Head::None, false, &[], &[], '\t', false);
    std::fs::write(&f, text.lines().take(P - 1).collect::<Vec<_>>().join("\n")).unwrap();
    let (ok, err, _) = fit(&dir, &sumstats(&dir, true), &f, false, "l");
    assert!(!ok && err.contains("lines") && err.contains("header"), "{err}");
    // rows of different width
    std::fs::write(&f, text.replacen("\t", "\t0.1\t", 1)).unwrap();
    let (ok, err, _) = fit(&dir, &sumstats(&dir, true), &f, false, "w");
    assert!(!ok && err.contains("fields"), "{err}");
}
