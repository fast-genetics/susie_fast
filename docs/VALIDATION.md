# Validation

susie_fast claims to give the numbers of `susieR::susie_rss()` and the LD matrix of
`plink2 --r-unphased`. This document says how that claim was tested, on what, with which
result, and how to repeat the public part of it.

## Result in brief

All numbers come from the final binary (commit 4f2d8fc).

* Stage 2: 39,768 fitted regions in seven datasets, 1,878,306 fits (up to 44 configurations,
  susieR 0.12.35 and 0.14.2). 1,878,306 bit-identical to stock susieR, 0 different. Every
  LD matrix byte-identical to plink2's.
* End to end: the batch command on 31,300 fitted public regions, both susieR versions: same
  variants, z, `n`, credible sets and iterations in every region, PIP difference 0.
* Production run: 491,682 loci of a run made in August 2026 reproduced with 0 differences.
* Another installation (Ubuntu 22.04, glibc 2.35): 10,530 of 10,530 fits bit-identical with
  R's reference BLAS. With OpenBLAS, susieR itself moves; see
  [What depends on the machine](#what-depends-on-the-machine).
* One susieR quirk (the `coverage` of a credible set can belong to another set) was found,
  shown with a 20-line script, and is already corrected in the development version of susieR.

## Design

Every region goes through two stages.

**Stage 1, the stock reference** ([`validation/03_stock_reference.R`](../validation/03_stock_reference.R)).
The summary statistics of the region are read with `tabix` and `data.table::fread`, matched
to the reference panel by position and alleles, and the LD matrix is computed with
`plink2 --r-unphased square bin4 ref-based` (plink2 v2.00a6). `susieR::susie_rss()` is then run on
that matrix under every configuration below, once with susieR 0.12.35 and once with 0.14.2
(the two releases on CRAN the tool reproduces). Of each fit an MD5 digest is kept. The digest
covers the bit pattern of every element of `alpha`, `mu`, `mu2`, `lbf_variable`, `V`, `KL`,
`lbf`, the ELBO of every iteration, `sigma2`, `pi`, `XtXr`, the column scale factors, `niter`,
`converged`, `null_index`, the PIPs and the credible sets with their index, purity and
coverage (signed zeros and the kind of NaN are not distinguished). A fit that stops with an error is recorded with its error
message. This stage is slow (it is stock susieR) and runs once.

**Stage 2, the comparison** ([`validation/04_compare_fast.R`](../validation/04_compare_fast.R)).
`susie_fast ld` recomputes the matrix, and the file must have the MD5 sum of plink2's file.
`susie_fast fit` is run under every configuration and susieR version, and the digest of its
output must equal the stored one. Where stock susieR stopped with an error, susie_fast must stop
with the same message. Nothing is compared with a tolerance in this stage. A fit either has
the same bits or it counts as different. This stage is cheap and was repeated whenever the code
changed.

**End to end** ([`validation/05_compare_finemap.R`](../validation/05_compare_finemap.R)).
Stage 2 hands susie_fast the variant list and z-scores that R prepared. The batch command
`susie_fast finemap` does its own reading, matching, allele orientation and choice of `n`, so
its output is compared with the stock default fits as well: same variants in the same order,
same z, same `n`, same credible sets, same number of iterations, and PIPs equal to 1e-13
relative (they pass through text here). The stage-1 script matches a row of the table to the
first panel variant with its two alleles in either order, so this comparison runs the batch
command with `--allele-match first`. Its default, `exact`, differs only where the panel holds
two variants at one position with the alleles the other way round; how many regions that
touches is counted separately.

**Other installations** ([`validation/09_other_r_builds.R`](../validation/09_other_r_builds.R)).
Stock susieR is rerun inside a container with a different C library (Ubuntu 22.04, glibc 2.35
instead of RHEL 8, glibc 2.28), once with R's reference BLAS and once with OpenBLAS, and
compared with susie_fast in the same container and with stock susieR of stage 1.

### Configurations

Each region is fitted under 44 configurations of `susie_rss()`
([`validation/configs.R`](../validation/configs.R)), with both susieR versions, so 88 fits per
region.

| Group | Configurations |
|---|---|
| Defaults | `z` and `n` with all defaults |
| Number of effects | `L` = 1, 2, 5, 20 |
| Credible sets | `coverage` = 0.9, 0.99, `min_abs_corr` = 0, 0.8, `n_purity` = 10 |
| Residual variance | `estimate_residual_variance = TRUE`, `residual_variance = 0.8` |
| Prior variance | `estimate_prior_method` = `"EM"`, `"simple"`, `estimate_prior_variance = FALSE`, `scaled_prior_variance` = 0.05, 0.9, `check_prior = FALSE`, `check_null_threshold = 0.1`, `prior_tol = 0.01` |
| Input form | `z` without `n`, `z` without `n` and `prior_variance = 10`, `bhat` and `shat` with `n`, with `n` and `var_y`, without `n` |
| Weights | `prior_weights` (random), `prior_weights` with a third of them zero, `null_weight` = 0.1, 0.5 |
| Scaling | `standardize = FALSE` |
| Iterations | `max_iter` = 5, 500, `tol` = 1e-5, 0.1 |
| Refinement | `refine = TRUE` |
| Combinations | residual variance with EM, null weight with prior weights, refine with null weight, refine with residual variance, `L = 3` with coverage 0.9, EM and residual variance, no `n` with `"simple"`, `L = 5` and `prior_variance = 20`, `bhat`/`shat` with `var_y`, residual variance and no standardisation, zero prior weights with refine and `L = 4`, null weight with residual variance and `"simple"` |

The standard errors and prior weights of the `bhat`/`shat` and weight configurations are drawn
with a seed that is stored per region, so both stages see the same input.

### Datasets

All coordinates are GRCh38. Nothing was lifted over.

| Dataset | Summary statistics | LD panel | Regions | Configurations |
|---|---|---|---|---|
| `gtex` | GTEx v8 eQTL of 49 tissues from the eQTL Catalogue, 10,107 genes | 1000 Genomes 30x, EUR (the 525 founders) | 6,089 windows of 200 kb, 500 kb or 1 Mb around the lead variant | all 44 |
| `gtex_light` | same | same | the other 23,119 windows of the same list | 9: defaults, `L = 5`, residual variance, EM, coverage 0.99, `bhat`/`shat`, prior weights, null weight, no `n` |
| `gtex_full_window` | same | same | 490 genes at the full published window (2 Mb), up to 20,000 variants | 6: defaults, `L = 5`, residual variance, EM, prior weights, `bhat`/`shat` |
| `gtex_all_ancestry_panel` | same | 1000 Genomes 30x, all ancestries (the 2,590 founders of the 3,202 samples), a panel that does not match the study | 2,009 windows | all 44 |
| `gwas` | Four GWAS from the GWAS Catalog, harmonised files: coronary artery disease (Aragam 2022, GCST90132314), LDL, triglycerides and total cholesterol (Graham 2021, GCST90239658, GCST90239664, GCST90239676) | 1000 Genomes EUR | 800 windows around genome-wide significant loci, up to 3,000 variants | 40 (all but the four with `refine`) |
| `gwas_refine` | same | same | 120 windows, up to 2,000 variants | the four with `refine = TRUE` |
| `interval` | Regions of the production run this tool was written for: GTEx, MacroMap and HipSci macrophage eQTL, response eQTL and six GWAS | INTERVAL whole-genome sequences (11,863 samples, not public) | 12,000 loci drawn from that run, a quarter of them loci where susieR did not converge and a fifth loci with three or more credible sets | all 44 |

The split of the GTEx list into `gtex` and `gtex_light`, the smaller configuration sets of the
large regions and the separate `refine` set exist because stock susieR is the expensive part:
`refine = TRUE` on a GWAS locus with a mismatched panel runs for hours. A GWAS locus against a
1000 Genomes panel is also the hard case for the algorithm. Most of these fits do not converge
in 100 iterations, and that is intended, since a non-converged fit has gone through every
iteration and compares more arithmetic than a clean one.

Regions that stage 1 did not fit (fewer than 20 shared variants, more variants than the limit
of the dataset, a variant listed twice with different values) are counted in the results by
status. A stock fit that ran longer than the time limit of stage 1 has no reference and is
not compared. They are listed too.

## Results

### Stage 2, fit by fit

| Dataset | Regions | Fitted | LD identical to plink2 | Fits | Identical | Different | Stock stopped with an error |
|---|---|---|---|---|---|---|---|
| `gtex` | 6,089 | 5,902 | 5,902 | 519,206 | 519,206 | 0 | 8,466 |
| `gtex_light` | 23,119 | 22,407 | 22,407 | 403,325 | 403,325 | 0 | 9,049 |
| `gtex_full_window` | 490 | 486 | 486 | 5,832 | 5,832 | 0 | 150 |
| `gtex_all_ancestry_panel` | 2,009 | 1,924 | 1,924 | 169,157 | 169,157 | 0 | 3,366 |
| `gwas` | 800 | 613 | 613 | 49,032 | 49,032 | 0 | 1,546 |
| `gwas_refine` | 120 | 99 | 99 | 792 | 792 | 0 | 0 |
| `interval` | 8,337 | 8,337 | 8,337 | 730,962 | 730,962 | 0 | 34,198 |
| **Total** | **40,964** | **39,768** | **39,768** | **1,878,306** | **1,878,306** | **0** | **56,775** |

A region counts as fitted when stage 1 fitted it. The others were left out by stage 1 by
design: more variants than the limit of the dataset (`skipped_too_large`), fewer than 20
variants shared with the panel (`too_few_shared`, `too_few_sumstats`), a panel variant
claimed by two different rows (`duplicate_variant`), or a stock run killed for memory
(`stock_killed`, 4 full windows). Of the 12,000 INTERVAL loci drawn, the stock reference was
finished for 8,337 within the compute budget; the rest were not run.

3,028 stock fits in 788 regions ran past the time limit of stage 1 (600
seconds per fit, 4 hours per region) and have no reference. They are not counted above. Nearly
all (2,992) are fits with `refine = TRUE`, 2,694 of the 3,028 on INTERVAL loci.

Every configuration was compared in every dataset where it ran:

| Configuration | Fits | Identical | Different | Stock stopped with an error | Stock hours | susie_fast hours |
|---|---|---|---|---|---|---|
| `L1` | 33,552 | 33,552 | 0 | 0 | 4.9 | 0.2 |
| `L2` | 33,552 | 33,552 | 0 | 0 | 9.3 | 0.4 |
| `L20` | 33,550 | 33,550 | 0 | 60 | 94.6 | 6.6 |
| `L5` | 79,338 | 79,338 | 0 | 2 | 44.1 | 3.0 |
| `bhat_shat` | 79,338 | 79,338 | 0 | 0 | 76.5 | 5.7 |
| `bhat_shat_no_n` | 33,552 | 33,552 | 0 | 5,882 | 45.8 | 2.3 |
| `bhat_shat_var_y` | 33,552 | 33,552 | 0 | 8 | 49.0 | 10.1 |
| `check_null_thr_0.1` | 33,552 | 33,552 | 0 | 0 | 44.5 | 2.7 |
| `check_prior_false` | 33,552 | 33,552 | 0 | 0 | 47.9 | 3.4 |
| `combo_L3_cov_EM_erv` | 33,552 | 33,552 | 0 | 2,456 | 12.7 | 0.5 |
| `combo_erv_EM` | 33,552 | 33,552 | 0 | 2,856 | 30.5 | 0.9 |
| `combo_no_n_simple_L5` | 33,552 | 33,552 | 0 | 0 | 16.2 | 1.0 |
| `combo_null_erv_simple` | 33,552 | 33,552 | 0 | 2,116 | 21.5 | 0.5 |
| `combo_null_pw` | 33,552 | 33,552 | 0 | 3 | 44.8 | 4.8 |
| `combo_pw0_refine_L4` | 32,446 | 32,446 | 0 | 0 | 143.2 | 8.7 |
| `combo_refine_erv` | 31,768 | 31,768 | 0 | 7,988 | 245.7 | 15.5 |
| `combo_refine_null` | 31,496 | 31,496 | 0 | 3 | 308.8 | 39.4 |
| `combo_var_y_erv_nostd` | 33,551 | 33,551 | 0 | 7,034 | 43.4 | 4.6 |
| `coverage_0.9` | 33,552 | 33,552 | 0 | 0 | 48.4 | 3.4 |
| `coverage_0.99` | 78,366 | 78,366 | 0 | 0 | 75.3 | 5.5 |
| `default` | 79,338 | 79,338 | 0 | 0 | 84.3 | 5.7 |
| `est_resid_var` | 79,337 | 79,337 | 0 | 12,282 | 89.2 | 5.5 |
| `max_iter_5` | 33,552 | 33,552 | 0 | 0 | 12.6 | 0.9 |
| `max_iter_500` | 33,521 | 33,521 | 0 | 314 | 125.4 | 7.7 |
| `min_abs_corr_0` | 33,552 | 33,552 | 0 | 0 | 48.3 | 3.4 |
| `min_abs_corr_0.8` | 33,552 | 33,552 | 0 | 0 | 48.3 | 3.4 |
| `n_purity_10` | 33,552 | 33,552 | 0 | 0 | 48.3 | 3.4 |
| `no_est_prior_var` | 33,552 | 33,552 | 0 | 0 | 45.5 | 3.1 |
| `no_n` | 78,365 | 78,365 | 0 | 9,835 | 92.4 | 5.2 |
| `no_n_prior_var_10` | 33,552 | 33,552 | 0 | 5,904 | 45.4 | 2.3 |
| `null_weight_0.1` | 78,366 | 78,366 | 0 | 3 | 71.0 | 7.7 |
| `null_weight_0.5` | 33,552 | 33,552 | 0 | 3 | 42.2 | 4.7 |
| `prior_method_EM` | 79,338 | 79,338 | 0 | 0 | 60.1 | 2.4 |
| `prior_method_simple` | 33,552 | 33,552 | 0 | 0 | 23.2 | 0.8 |
| `prior_tol_0.01` | 33,552 | 33,552 | 0 | 0 | 47.9 | 3.4 |
| `prior_weights` | 79,338 | 79,338 | 0 | 4 | 75.7 | 5.7 |
| `prior_weights_zeros` | 33,552 | 33,552 | 0 | 6 | 42.0 | 2.7 |
| `refine` | 31,394 | 31,394 | 0 | 0 | 334.4 | 24.4 |
| `resid_var_0.8` | 33,552 | 33,552 | 0 | 16 | 57.3 | 4.1 |
| `scaled_prior_var_0.05` | 33,552 | 33,552 | 0 | 0 | 48.4 | 3.4 |
| `scaled_prior_var_0.9` | 33,552 | 33,552 | 0 | 0 | 48.3 | 3.4 |
| `standardize_false` | 33,552 | 33,552 | 0 | 0 | 48.5 | 3.4 |
| `tol_0.1` | 33,552 | 33,552 | 0 | 0 | 34.9 | 2.3 |
| `tol_1e_5` | 33,552 | 33,552 | 0 | 0 | 57.6 | 4.3 |

`stock stopped with an error` is included in `identical`: where susieR stops (most often
"The estimated prior variance is unreasonably large", or residual variance estimation on a
mismatched panel), susie_fast stops with the same message.

### End to end

`susie_fast finemap --allele-match first --number-parsing fread --all-variants`, compared with
the stock default fits of stage 1 by
[`validation/05_compare_finemap.R`](../validation/05_compare_finemap.R):

| Dataset | Regions fitted by both | Same variants, `n`, z, credible sets, iterations | Largest relative PIP difference |
|---|---|---|---|
| `gtex` | 5,870 | 5,870 | 0 |
| `gtex_light` | 22,407 | 22,407 | 0 |
| `gtex_full_window` | 486 | 486 | 0 |
| `gtex_all_ancestry_panel` | 1,924 | 1,924 | 0 |
| `gwas` | 613 | 613 | 0 |

The same for susieR 0.12.35 and 0.14.2. (The batch command runs on more regions than stage 1
fitted, for example windows above the variant limit of stage 1; only regions both fitted are
compared.)

How often the default matching (`exact`) uses other variants than `first`
([`validation/05b_compare_matching.R`](../validation/05b_compare_matching.R)):

| Dataset | Fitted by both | Regions with at least one variant matched differently | Of those, same number of credible sets |
|---|---|---|---|
| `gtex` and `gtex_light` | 29,184 | 2,005 (6.9 %) | 1,923 |
| `gtex_full_window` | 490 | 78 (16 %) | 78 |
| `gtex_all_ancestry_panel` | 2,007 | 419 (21 %) | 398 |
| `gwas` | 769 | 302 (39 %) | 275 |

The median is 2 variants per affected region. 31 GWAS regions that `first` cannot fit
(`duplicate_variant`) are fitted by `exact`, which leaves out the panel variant two rows claim.

### The production run

[`validation/07_compare_stage04.R`](../validation/07_compare_stage04.R) compares every locus of
the August 2026 run (plink2 + susieR 0.12.35, INTERVAL panel, refit at `L = 1` when IBSS does
not converge, purity from the LD matrix) with `susie_fast finemap --refit-L1-if-not-converged
--purity-from-ld --number-parsing fread --allele-match first --susier-version 0.12.35`. The
stored results are text with 15 significant digits.

| | Stock | susie_fast | Different |
|---|---|---|---|
| Loci (status, variants, flips, iterations, number of sets) | 491,682 | 491,682 | 0 |
| Credible sets (size, coverage, purity, top variant) | 436,696 | 436,696 | 0 |
| Credible-set members (PIP, z, orientation) | 14,109,070 | 14,109,070 | 0 |
| Largest relative PIP difference | | | 5.0e-15 (text rounding) |
| Time | 647 locus-hours | 38 thread-hours | |

### Speed

The time of the fits in stage 2 (one thread per fit on both sides, Ice Lake nodes of the same type) is
3,039 CPU-hours for stock susieR against 232 for susie_fast, 13 times less. Per
configuration the ratio runs from 4.9 (`bhat`/`shat` with `var_y`) to 40. The LD matrices took
24.1 hours with plink2 and 1.1 with susie_fast, but the plink2 figure includes starting a
process and reading the panel for every region.

The whole batch command on every GTEx v8 gene-tissue pair with a credible set in the eQTL
Catalogue (162,002 regions at their published windows, mean 6,100 variants, 1000 Genomes EUR
panel), one chromosome per 16-core Ice Lake node: 6.9 hours of wall time in all, 89 CPU-hours,
of which 78 thread-hours are the fits, 8 the LD and 7 reading. Chromosome 21 (2,852 regions):

| Threads | 1 | 2 | 4 | 8 | 16 | 32 | 16 (Sapphire Rapids) |
|---|---|---|---|---|---|---|---|
| Seconds | 4,129 | 2,558 | 1,295 | 636 | 421 | 279 | 393 |
| Peak memory (GB) | 0.8 | 1.3 | 2.7 | 5.2 | 11.2 | 22.2 | 13.7 |

## What depends on the machine

susieR's last digits are not a property of susieR alone. R takes `exp`, `log` and `pow` from
the C library of the system, and matrix products from whichever BLAS it is linked to, so two
installations of the same susieR release can disagree in the last bits, and after a hundred
iterations sometimes in more. susie_fast calls the C library of the machine it runs on and
sums in the order of R's reference BLAS. The check below measures what that means in practice.

1,170 fitted regions of the `gtex` dataset (40 chunks) were rerun with stock susieR 0.14.2
in a second installation, a container with R 4.3.1 on Ubuntu 22.04 (glibc 2.35), under nine
configurations (defaults, `L = 1`, `L = 20`, residual variance, EM, no `n`, null weight,
`refine`, coverage 0.99), which gives 10,530 fits. Stock susieR stops with an error in 267 of
them, and susie_fast stops with the same error in all 267.

| Comparison | Fits | Bit-identical | Largest PIP difference of a fit: median, 99th percentile, maximum | Fits with different credible sets |
|---|---|---|---|---|
| susie_fast against stock susieR, both in the container, R with its reference BLAS | 10,530 | 10,530 | 0, 0, 0 | 0 |
| susie_fast against stock susieR, both in the container, R with OpenBLAS | 10,530 | 297 | 4.8e-11, 5.3e-9, 2.2e-3 | 27 of 10,263 |
| stock susieR in the container (reference BLAS) against stock susieR of stage 1 (RHEL 8, glibc 2.28) | 10,530 | 3,081 | default fits: 0, 2.7e-9, 3.8e-8 | default fits: 0 of 1,170 |
| stock susieR in the container (OpenBLAS) against stock susieR of stage 1 | 10,530 | 289 | default fits: 1.7e-10, 5.3e-9, 2.8e-4 | default fits: 2 of 1,170 |

Read row by row:

* With the reference BLAS, susie_fast gives the bits of the R installation it runs beside, on
  both systems. That is the claim of this repository.
* With OpenBLAS, R itself computes other last digits, and susie_fast, which follows the
  reference BLAS, differs from it by about 1e-10 in a typical fit. In 11 of 10,263 fits the
  largest PIP difference was above 1e-6, in 27 a credible set differed, and in 10 the number
  of iterations differed. In 14 of the 27 (all with EM) the PIPs agree to 2e-12 and a set
  still differs, so a variant or a set sits exactly on a threshold there and the last digit
  decides.
* The last two rows compare stock susieR with stock susieR and do not involve susie_fast.
  Two installations of the same release agree bit for bit in fewer than a third of the fits
  when only the C library differs, and in fewer than 3 % when the BLAS differs too.

So a difference in the tenth digit between susie_fast and an R session elsewhere is the size
of the difference between two R sessions. Summary tables of this check are made by
[`validation/09b_summarise_other_builds.R`](../validation/09b_summarise_other_builds.R).

## The coverage column of susieR

One behaviour of susieR looked like a defect and is reported here because susie_fast copies it
by default. It concerns only the `coverage` value reported for a credible set. Membership of
the sets, PIPs and purity are not affected.

**What happens.** In susieR 0.12.35 and 0.14.2, `susie_get_cs()` computes one coverage per
candidate set, drops the sets that fail the purity filter, and then reports

```r
is_pure = which(purity[, 1] >= threshold)
cs = cs[is_pure]
purity = purity[is_pure, ]
ordering = order(purity[, 1], decreasing = TRUE)
return(list(cs = cs[ordering], ..., coverage = claimed_coverage[ordering], ...))
```

`cs` and `purity` are subset to the pure sets before they are ordered. `claimed_coverage` is
not, so `claimed_coverage[ordering]` indexes the unfiltered vector with positions of the
filtered one. Whenever a set is dropped for purity and a later set is kept, the kept set is
given the coverage of another set.

**Evidence.**

1. The code above, which is the released source.
2. [`docs/susieR_coverage_issue.R`](susieR_coverage_issue.R) builds a three-effect case with
   susieR's own `susie_get_cs()` and compares the reported coverage with the sum of the set's
   `alpha`, which is the definition. They disagree.
3. The development version of susieR (2.0.0 on GitHub) has the line
   `claimed_coverage <- claimed_coverage[is_pure]` before the ordering, which is the correction.
4. In the production run this tool was written for (491,682 loci, 436,696 credible sets),
   5,985 sets (1.4 %) carry a coverage that is not their own. This is the number of sets whose
   coverage changes when the loci are rerun with `--own-coverage`, which reports for each set
   the sum of its own `alpha`. In 5,945 of them the two values differ by more than 1e-12. No
   other column of any output table changes.

**What susie_fast does.** By default it reports what susieR reports, so that outputs can be
compared file against file. `--own-coverage` gives each set its own value.

## Reproducing the public part

Everything below uses public data. It needs R (with `susieR`, `data.table`, `dplyr`),
plink2, tabix, about 250 GB of disk and, for the full campaign, a cluster. Any subset of the
region lists can be run on one machine.

```bash
T=/path/to/workdir
validation/public/01_download.sh $T 4            # 1000 Genomes 30x, GTEx v8 (eQTL Catalogue), four GWAS
validation/public/01b_verify_downloads.sh $T 8   # gzip -t on every file
validation/public/02_build_1000g_panel.sh $T 8   # PLINK filesets kg38_eur and kg38_all
Rscript validation/public/03_make_regions.R $T 600 $T/regions   # region lists (or use the shipped ones)
```

The shipped region lists ([`validation/public/regions/`](../validation/public/regions)) are
the ones this campaign used. Their `sumstats` column is relative to the download directory, so
prefix it with `$T/` (or regenerate the lists with the line above, which gives the same regions
only if the eQTL Catalogue files have not changed).

Stage 1 and stage 2 work on chunks of a region list, so they can run as array jobs. A chunk
is `<regions> <chunk number> <number of chunks>`.

```bash
validation/public/02b_split_panel_by_chr.sh $T/kg38_eur 4     # per-chromosome copies, see below
export PANEL="$T/kg38_eur_chr{chr}" SCRATCH=$T/tmp TMPDIR=$T/tmp
export SUSIER_LIBS="v01235=/path/to/R/library/with/0.12.35;v0142=/path/to/R/library/with/0.14.2"
export COLS="chr=chromosome,pos=position,REF=ref,ALT=alt,N=an,phenotype_id=molecular_trait_id" N_SCALE=0.5   # GTEx
# GWAS: COLS="chr=chromosome,pos=base_pair_location,REF=other_allele,ALT=effect_allele,se=standard_error,N=n" N_SCALE=1

Rscript validation/03_stock_reference.R regions.gtex.tsv 0 974 $T/stock_gtex     # stage 1, chunk 0 of 974
SUSIE_FAST_BIN=bin/susie_fast Rscript validation/04_compare_fast.R $T/stock_gtex 0 $T/compare_gtex   # stage 2
Rscript validation/08_summarise.R $T/summary gtex=$T/compare_gtex               # the tables of this document
```

Settings of the datasets of this campaign: `MAX_P` (largest region fitted) 6000 by default,
20000 for the full windows and 3000 for the GWAS; `CONFIGS` (a comma list of configuration
names) to fit only some; `FIT_TIMEOUT=600` seconds per stock fit and `REGION_TIMEOUT=14400`
per region, after which stock fits are recorded as timeouts and left out of the comparison.

Three things learnt the hard way are built into the scripts.

* **Per-chromosome panels.** plink2 parses the variant table of the whole fileset in every
  call. A few hundred concurrent jobs doing that once per region slowed a shared filesystem to
  a crawl. `02b_split_panel_by_chr.sh` makes per-chromosome filesets with the same genotypes
  in the same order, and `PANEL` takes a `{chr}` placeholder.
* **No `fread()` on a compressed table for its header.** `data.table::fread()` decompresses the
  whole `.gz` file into the temporary directory, about 30 GB per GTEx table, even to read
  zero rows. Stage 1 reads the header with `gzfile()`.
* **Checkpoints.** Stage 1 writes a checkpoint after every region (`stock_<chunk>.rds.part`)
  and fits each region in a child process, so a job that hits its time or memory limit loses
  one region. A rerun resumes from the checkpoint. `03b_finalise_partial.R <stock dir>` turns
  the checkpoints of chunks that were never completed into chunk files, which then hold the
  regions that were finished.

The end-to-end check runs the batch command on the same region list and compares with the
stock default fits of stage 1:

```bash
bin/susie_fast finemap --regions regions.gtex.tsv --bfile $T/kg38_eur \
  --chr-col chromosome --pos-col position --ref-col ref --alt-col alt --n-col an --n-scale 0.5 \
  --phenotype-col molecular_trait_id --all-variants --number-parsing fread --allele-match first \
  --susier-version 0.14.2 \
  --out $T/e2e_gtex --threads 16
Rscript validation/05_compare_finemap.R $T/stock_gtex $T/e2e_gtex 0.14.2 $T/e2e_gtex.tsv
```

The second-installation check is `validation/09_other_r_builds.R <stock dir> <chunk> <out.tsv>`,
started from the R installation to be tested, with `SUSIE_FAST_BIN` and `PANEL` set as above.

