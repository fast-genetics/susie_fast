# Notes on susieR and the stock pipeline

What was learned about the original while porting it: the errors that susie_fast corrects by
default, and behaviour that looks odd but is intended and therefore reproduced in both modes.

"The original" is `susieR::susie_rss()` (0.12.35 and 0.14.2) and, for `susie_fast finemap`,
the usual steps around it: `tabix`, `data.table::fread`, `plink2 --r-unphased`.

`--exact` turns all three corrections off at once and gives the original's output bit for bit.
Each correction also has its own switch.

| Correction | Switch, improved (default) | Switch, as the original | Part of |
|---|---|---|---|
| A credible set gets its own coverage | `--own-coverage true` | `--own-coverage false` | susieR |
| A row is matched to the panel variant with its REF and ALT | `--allele-match exact` | `--allele-match first` | the R pipeline |
| Decimal text is parsed to the nearest double | `--number-parsing exact` | `--number-parsing fread` | R's readers |

None of them changes which variants are in a credible set or the method of the fit. The first
changes one column of the credible-set table. The other two change the input of the fit, and
with it the result, in the regions where they apply.

## What is reported to susieR's maintainers

Each point below has a line **Upstream:** that says whether it is reported as an issue in
susieR's repository, by the organisation's rule (`port-tool`, step 7, "Reporting an error to
the original"): an error is reported when it gives a wrong number or selection without a stop
or a telling warning on input reachable through documented options, or when a documented
feature cannot run at all.

Checked on 14 December 2026: the head of susieR's default branch is commit `30aac05`
(1 December 2026), version 2.0.0, not released; the release on CRAN is 0.14.2 (5 June 2025).
Nothing here is marked `report`: the one error of susieR itself is fixed on that branch, and
the other two are not susieR's.

## 1. The coverage of a credible set can be another set's

**Upstream:** fixed upstream in 2.0.0, not yet released. The default branch has the missing
line (`claimed_coverage <- claimed_coverage[is_pure]`, `R/susie_get_functions.R` line 436 at
commit `30aac05`); 0.14.2, the release on CRAN, does not. It would meet the rule otherwise
(a wrong coverage, without a warning, with the default options), so it is not reported again.

**What susieR does.** In susieR 0.12.35 and 0.14.2, `susie_get_cs()` (file `R/susie_utils.R`)
computes one coverage per candidate set, drops the sets that fail the purity filter, and ends
with

```r
is_pure = which(purity[, 1] >= threshold)
cs = cs[is_pure]
purity = purity[is_pure, ]
ordering = order(purity[, 1], decreasing = TRUE)
return(list(cs = cs[ordering], ..., coverage = claimed_coverage[ordering], ...))
```

`cs` and `purity` are cut down to the pure sets before they are ordered, `claimed_coverage` is
not. So `claimed_coverage[ordering]` indexes the unfiltered vector with positions of the
filtered one, and whenever a set is dropped for purity and a later set is kept, the kept set is
given the coverage of another set. The development version of susieR has the missing line
(`claimed_coverage <- claimed_coverage[is_pure]`).

**What susie_fast does.** It reports for each set the sum of its own `alpha`, which is the
definition. When this changes a value, the run says so: one line on standard error, the field
`coverage_corrected_sets` in `<out>.summary.json`, and for `finemap` the region's `message`.

**Example on the bundled data.**

```bash
d=tests/golden/case15_big_set
susie_fast fit --ld $d/ld.f64 --ld-format f64 --z-bin $d/z.f64 --n 300000 \
    --estimate-prior-variance false --out improved
susie_fast fit --ld $d/ld.f64 --ld-format f64 --z-bin $d/z.f64 --n 300000 \
    --estimate-prior-variance false --out exact --exact
```

The first run prints `the coverage of 2 credible set(s) is corrected`. The last two rows of
the two `.cs.tsv` files:

| set | variant | its PIP | coverage, improved | coverage, `--exact` (susieR) |
|---|---:|---:|---:|---:|
| L9 | 109 | 0.99528 | 0.99528 | 0.95078 |
| L10 | 47 | 0.96214 | 0.96214 | 0.99528 |

Both sets hold one variant, so their coverage is that variant's `alpha`. susieR gives L10 the
value of L9, and L9 the value of a set that was dropped.
[`susieR_coverage_issue.R`](susieR_coverage_issue.R) shows the same in 20 lines of R with
susieR's own function.

**How often.** 129 of 2,748 credible sets in 800 GWAS loci and 38 of 2,343 in 1,800 eQTL
regions. The value changes by up to 0.05. See
[`VALIDATION.md`](VALIDATION.md#the-two-modes-compared).

## 2. Matching a row of summary statistics to the panel

**Upstream:** not reported: an error of a pipeline step around the original (the join of the
summary statistics with the panel), not of susieR's own code.

**What the R pipeline does.** It joins the summary statistics and the panel on position and
the unordered pair of alleles. Where the panel has two variants at one position with the same
two alleles the other way round (an insertion and its mirror deletion, common in the 1000
Genomes 30x panel), the join takes the first of the two, whatever the row's REF and ALT say.
The z score of that row can then be given to the wrong variant, with the wrong sign. If two
rows claim the same panel variant, the region fails.

**What susie_fast does.** The row goes to the panel variant with its REF and ALT. A panel
variant that two different rows still claim is left out, and the number is written in the
region's `message`.

**Small example.** A panel with `chr1:1000 A/AT` and `chr1:1000 AT/A`, and a row
`chr1:1000 REF=AT ALT=A`. The join on the unordered pair matches both panel variants and keeps
the first, `A/AT`, with the effect flipped. The exact match takes `AT/A`.

**A real example.** LDL cholesterol GWAS GCST90239658, locus chr10:92829885-93329885, 1000
Genomes 30x panel. The row `10:92918416 REF=CT ALT=C` has z = 6.3. The R join gives it to
`chr10:92918416:C:CT` with z = -6.3. That fit does not converge and returns 10 credible sets;
with the row on `chr10:92918416:CT:C` it converges with 4.

**How often.** Of 769 GWAS loci, 302 have at least one row matched to another variant, the
PIPs change by more than 1e-6 in 188 and a credible set changes in 38; 31 further loci are
only fitted with the correction. Of 1,800 eQTL regions a credible set changes in 7. See
[`VALIDATION.md`](VALIDATION.md#the-two-modes-compared).

## 3. Reading decimal numbers

**Upstream:** not reported: a difference in the last digit of an input that changed no
credible set on 2,600 public regions; and the readers are R's and data.table's, not susieR's.

**What R does.** `read.table`, `as.numeric` and `data.table::fread` do not always return the
double nearest to a decimal string. They collect the digits in an integer and divide by a power
of ten in extended precision, and the result is rounded twice. For a few values in 10,000 it
is one unit in the last place away from what `strtod` and every correctly rounding parser
return. The three R readers agree with each other: on 1.6 million strings with up to 17
significant digits, `as.numeric` and `fread` gave the same double every time.

**What susie_fast does.** It parses to the nearest double. `--number-parsing fread` reads as R
does. The switch applies to the text inputs of `fit` (`--sumstats`, a text `--ld`) and to
`finemap`. Numbers that arrive in binary are not parsed: `--z-bin`, and everything that
`susie_fast_rss()` hands over from R.

**Example.** The text `2.36258437532526` is the double `0x4002e692a310802b`. R reads it as
`0x4002e692a310802a`:

```r
sprintf("%a", as.numeric("2.36258437532526"))   # 0x1.2e692a310802ap+1 in R, ...802bp+1 is nearest
```

**How much it matters.** One unit in the last place of an input. In most regions the PIPs do
not change at all. Where a misread z-score belongs to a variant in a credible set and the LD is
strong, the PIPs move in the tenth decimal. Over 800 GWAS loci and 1,800 eQTL regions the
PIPs changed in about one region in eight, by 1.1e-7 at most. No credible set changed. It is a
correction because the nearest double is what the file says.

## Odd but intended, reproduced in both modes

* **Random numbers.** For a credible set with more than `n_purity` (100) variants, susieR
  computes the purity on a random sample of 100 of them, drawn from R's generator. susie_fast
  implements R's Mersenne Twister and `sample()`, so `--seed` gives what `set.seed()` gives.
* **The last iteration.** susieR stops when the ELBO grows by less than `tol`, or at
  `max_iter`. A fit that hits `max_iter` is returned as it is, flagged `converged = FALSE`, in
  susie_fast as in susieR. APOE and the MHC with LDL cholesterol do this at the default 100
  iterations.
* **Results depend on the BLAS.** susieR's numbers are those of the BLAS that R is linked to.
  "Identical" in this repository means identical to R with the reference BLAS. With OpenBLAS
  or MKL, susieR itself gives slightly different last digits, see
  [`VALIDATION.md`](VALIDATION.md#what-depends-on-the-machine).
