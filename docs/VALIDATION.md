# Validation

susie_fast claims to give the numbers of `susieR::susie_rss()` and the LD matrix of
`plink2 --r-unphased`. This document says how that claim was tested, on what, with which
result, and how to repeat it. The original public campaign used one 4-core machine with version 2.0.0.
The [held-out review](#held-out-review) tested 2.2.3 and the 2.2.4 candidate.

## Result in brief

* **Single fits.** 92 regions, each fitted by stock susieR 0.14.2 and by `susie_fast fit --exact`
  on the same LD matrix. All 92 passed the original checks for PIPs, credible sets and coverage.
  The coverage check used 15 significant digits (see [Design](#design)).
* **Whole runs.** 2,399 regions from summary statistics to credible sets, by a pipeline in R
  (tabix, `data.table::fread`, plink2, susieR 0.14.2) and by `susie_fast finemap --exact`:
  both fit 2,368, with the same variants in the same order, the same number of iterations,
  4,294,769 identical PIPs and 4,825 credible sets identical in label, size, coverage and member
  variants (members were compared set by set in version 2.2.2). The other 31 fail in both.
* **In all.** 2,460 regions were fitted by both programs, the 92 single fits and the 2,368
  whole runs counted separately: none differs.
* **LD.** The matrix of `susie_fast ld` is byte-identical to the file of plink2 in 97 regions.
* **Options and the older release.** 16 small synthetic regions under 44 configurations of
  `susie_rss()`, with susieR 0.12.35 and 0.14.2: the 1,408 stored results are part of the
  test suite.
* **The default mode against `--exact`.** Three corrections, counted one by one on 2,600
  regions, see [The two modes compared](#the-two-modes-compared).
* **One error of susieR** (the `coverage` of a credible set can belong to another set) was
  found, shown with a 20-line script, and is already corrected in the development version of
  susieR.

Times and memory of all of these runs are in [`BENCHMARKS.md`](BENCHMARKS.md).

## Held-out review

On 17 December 2026, camwolford directed a fresh GPT-6 session in Codex to
review **v2.2.3**, commit `05ec797`. Claude Opus 5.5 in Claude Code wrote the
original port (initial commit `f58957d`). The reviewer locked the
[manifest](https://github.com/fast-genetics/skills/issues/111#issuecomment-7812603871)
before seeing the implementation, tests or earlier reviews. Separate agents
implemented the fixes after the [first verdict](https://github.com/fast-genetics/skills/issues/111#issuecomment-7812710298)
and [findings](https://github.com/fast-genetics/skills/issues/111#issuecomment-7812729093).

The [spent set and replay instructions](../validation/heldout/2026-12-17/)
include the scripts, hashes and per-call results. There were 281 R calls per
susieR version, 12 LD matrices, 14 fits, 10 batch runs and two damaged files.
The set covers a public chromosome 19 region, simulated families with missing
genotypes, reordered and flipped variants, empty windows, large statistics,
invalid inputs and seeded combinations of model settings. No call duplicated
the bundled key. The 16 golden regions have 7, 20, 40 or 150 variants, all
different from the held-out dimensions. The panel was newly simulated.

| Full matches against the original, including dimensions, errors and exits | Exact | Default |
|---|---:|---:|
| [First run on 2.2.3](../validation/heldout/2026-12-17/first.tsv) | 39/600 | 52/600 |
| [Replay on the local 2.2.4 candidate](../validation/heldout/2026-12-17/candidate.tsv) | 583/600 | 571/600 |

* **R results.** In exact mode all 542 successful fits matched every numerical
  bit on both runs. The old wrapper returned `XtXr` as a vector, breaking
  matrix indexing. The fix restored its one-column shape and susieR's
  diagnostic for both LD dimension mismatches. The other 14 matching errors
  stayed unchanged. The two modes differed only in 25 default coverage
  corrections, each checked by summing the member probabilities independently.
* **Four unsupported calls.** Each version was asked for a vector prior and
  the deprecated `z_ld_weight`. These stay in both denominators. The wrapper
  now gives a direct scalar-only diagnostic for vector priors.
* **Thirteen invocation errors.** The reviewer passed `--exact` to `ld`,
  which has just one mode. All 12 calls exited 2, leaving the chained fit
  without its matrix. The original driver was replayed unchanged. In a separate
  check on both builds, plain `ld` matched PLINK byte for byte for all matrices
  and ordered ID files, and the chained exact fit matched susieR.
* **Additional error found by reading the wrapper.** With three effect estimates
  and two or four standard errors, 2.2.3 silently repeated or truncated
  `shat` and returned PIPs. Both originals stop. The patch checks lengths
  before writing inputs. The [new test](../tests/wrapper.R) failed on 2.2.3
  and passed with both pinned originals and both modes of 2.2.4, including a
  shared standard error and a matching vector.
* **Validation evidence.** The old single-fit check missed a one-bit coverage
  change and could use default results when exact files were absent. The
  mode comparison missed replacement of a non-leading member. The
  [regression checks](../tests/validators.R) now distinguish those mutations
  and require the missing evidence. The historical tables below retain their
  original measurements and describe their precision.

The comparison detected a one-byte mutation of the third alpha value. Comparing
both runs directly found only the R shape and diagnostic changes above. All
507 CLI output files agreed after excluding progress, timing, version and
temporary path differences. The release build, self-test, 17 Rust tests
(including 1,408 golden fits), both R regression scripts and release checks
for the three other compilation targets passed. No Rust computation path
changed. Public verification used the held-out inputs. The full historical
benchmark campaign was not repeated.

## Design

**The original.** susieR 0.14.2 in R 4.5.3 with the reference BLAS and LAPACK 3.11, plink2
2.0.0-b.1.4, tabix and `data.table`. [`container/original/`](../container/original) builds
this installation as a container (it also holds susieR 0.12.35). "Identical" always means
identical to this R on the same machine.

**Data.** GRCh38 throughout, nothing lifted over.

| Kind | Source |
|---|---|
| LD panel | 1000 Genomes 30x: the 633 Europeans, and all 3,202 people as a panel that does not match the study |
| GWAS | Four harmonised files of the GWAS Catalog: coronary artery disease (GCST90132314), LDL cholesterol, triglycerides and total cholesterol (GCST90239658, GCST90239664, GCST90239676) |
| eQTL | GTEx v8 from the eQTL Catalogue: whole blood, liver, adipose |
| Synthetic | Genotypes with LD and known causal variants, made by [`make_synthetic.R`](../validation/bench/make_synthetic.R) |

**Single fits** ([`bench_region.sh`](../validation/bench/bench_region.sh)). For one region
the summary statistics are matched to the panel in R, plink2 writes the LD matrix,
`susie_fast ld` writes it again, and the two files are compared byte by byte. Stock
`susie_rss()` and `susie_fast fit --exact` are then run on that matrix with the same
arguments. Compared: the PIPs as read by R (maximum absolute difference zero), the members
of each credible set and its coverage rounded to 15 significant digits. That rounding could hide
a one-bit difference. The old script could also substitute default output if exact output was
missing. The historical count records what passed those checks. Since 2.2.4, the validator
requires the exact files and compares the binary64 values of PIPs and coverage, parsed with
`strtod` through Perl in the reference container. Run `Rscript tests/validators.R` from the
repository root for checks with altered and missing output. The same fit
is also called from R with `susie_fast_rss()`. The 92 regions were chosen to be hard:

* one GWAS locus and one eQTL gene in windows growing from 50 kb to 4 Mb (168 to 12,097 variants),
* `L` from 1 to 90, and `refine = TRUE`,
* APOE and the MHC with LDL cholesterol, which do not converge in 100 iterations,
* the MHC in ten windows for two GWAS, and the HLA genes in blood,
* a panel that does not match the study,
* synthetic regions by number of variants, number of causal variants (1 to 80), strength of
  LD (neighbour correlation up to 0.999) and panel size.

In five further regions of the MHC (15,000 to 20,000 variants) stock susieR ran out of its
12 GB and there is nothing to compare.

**Whole runs** ([`bench_regions.sh`](../validation/bench/bench_regions.sh)). A list of regions
goes through [`stock_pipeline.R`](../validation/bench/stock_pipeline.R) (tabix, fread, the
join to the panel, plink2, `susie_rss()` with defaults) and through one
`susie_fast finemap --exact --all-variants`.
[`compare_pipeline.R`](../validation/bench/compare_pipeline.R) compares, region by region,
which variants were used and in which order, the number of iterations, every PIP and every
credible set with its coverage and its member variants (`stock_pipeline.R` writes the members of
every set to `PREFIX.members.tsv`; `compare_pipeline.R` compares them with the variants that carry
the set's label in `susie_fast`'s table). PIPs pass through text here and are compared as the numbers
that were written. Until version 2.2.1 the comparison covered label, size and coverage of each set
but not its members; the members of all 4,825 sets were compared afterwards (2,368 regions, the
four lists below, `--exact`): 4,825 of 4,825 identical, none differing, none under another label.
The default mode, not part of this claim, gave on the same regions 4,634 sets with the same members
as stock, 136 with the same label and other members, 55 only in stock and 47 only in `susie_fast`
(45 of 2,274 regions; the three corrections of [The two modes compared](#the-two-modes-compared)
change the input of the fit).

| Regions | Fitted by both | PIPs compared | Different | Credible sets (members compared) | Different |
|---|---:|---:|---:|---:|---:|
| 800 loci of the four GWAS, 500 kb to 1 Mb | 769 | 1,512,041 | 0 | 2,748 | 0 |
| 1,000 genes, whole blood | 1,000 | 1,570,881 | 0 | 1,325 | 0 |
| 300 genes, adipose | 300 | 607,848 | 0 | 440 | 0 |
| 299 genes, liver | 299 | 603,999 | 0 | 312 | 0 |

The 31 GWAS loci that are not fitted have a panel variant claimed by two rows of the summary
statistics; the R pipeline stops there and so does the exact mode (the default mode fits
them, see below). 337 of the 769 fitted GWAS loci do not converge in 100 iterations, in both
programs. That is intended: a fit that runs through every iteration compares more arithmetic
than a clean one. A 300th liver gene (17,868 variants, in the MHC) was left out because the R
pipeline ran out of the machine's memory on it.

**Options and the older release** ([`tests/golden.rs`](../tests/golden.rs)). 16 small
synthetic regions ([`synthetic_regions.R`](../validation/synthetic_regions.R): plain ones,
missing and zero z-scores, huge z-scores, duplicated variants, a matrix that is not symmetric
or has no unit diagonal, a tiny `n`, a credible set with more than 100 variants) were fitted
by stock susieR 0.12.35 and 0.14.2 under the 44 configurations below
([`configs.R`](../validation/configs.R)). Of each of the 1,408 fits a digest is stored that
covers the bit pattern of `alpha`, `mu`, `mu2`, `lbf_variable`, `V`, `KL`, `lbf`, the ELBO of
every iteration, `sigma2`, the PIPs and the credible sets with purity and coverage, or the
error message where susieR stops. The test suite fits all of them with susie_fast.

The stored results were made in the container of the original
([`container/original/`](../container/original)) on Linux x86-64 with a current C maths
library (glibc 2.35, 2.36 and 2.39 give the same `exp`, `log` and `pow`). On every pull
request each of the 1,408 digests has to agree: every number of every fit, not only the
PIPs. The same holds for the tables of the batch command that the tests compare. On the
other platforms see [Other platforms](#other-platforms).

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

## What depends on the machine

susieR's last digits are not a property of susieR alone. R takes `exp`, `log` and `pow` from
the C library of the system, and matrix products from whichever BLAS it is linked to, so two
installations of the same susieR release can disagree in the last bits. The reference of
this repository is R on Linux x86-64 (glibc) with the reference BLAS. susie_fast sums in the
order of the reference BLAS and carries the three functions of glibc itself (`fast_libm` of
[fast_core](https://github.com/fast-genetics/fast_core)), so it is built to give the bits of
that R on every machine. What has been run on the other platforms is under
[Other platforms](#other-platforms).

**`exp`, `log` and `pow`.** `fast_libm` follows glibc's code (2.39; the three functions are
the same from 2.28 on) operation for operation, with a fused multiply-add in exactly the
places where the compiled library has one; these places were read from the disassembly of
the library. It has its own answer key and is compared with glibc 2.39 in fast_core's CI on
every push. Until version 2.2.0 susie_fast carried its own copy of the three functions,
which had been compared with glibc 2.35 on 3.2 billion arguments and with glibc 2.39 on 320
million; the two copies give the same bits on 30 million arguments of every kind, and the
1,408 stored susieR results, made with glibc 2.39, are compared in every number. (glibc
older than 2.28 has other functions, whose results differ from these in a few arguments
per million; R on such a system differs from the reference in the same way, susie_fast
does not.)

**BLAS.** With OpenBLAS, R itself computes other last digits. Six of the benchmark regions
were fitted by the same susieR 0.14.2 linked to OpenBLAS: its PIPs differ from those of R
with the reference BLAS (and so from susie_fast) by up to 1.2e-9, with the same credible sets
([`BENCHMARKS.md`](BENCHMARKS.md#stock-susier-linked-to-openblas)). A difference of that size
between susie_fast and an R session elsewhere is the difference between two R sessions.

**Long-double sums.** R sums in `long double`, which has 80 bits on x86-64. susie_fast does
these sums with the x87 unit where it can and otherwise with the same arithmetic written in
integers (`fast_base::ld` and `f80` of fast_core); the two are tested against each other on
random input there, and gave the same output files on 300 real regions.

### Other platforms

Linux on x86-64 is the reference platform, and everything above was measured there. A
release holds the binary for it; on Linux arm64, macOS and Windows susie_fast is built from
source. What is known about those platforms:

* **Last built and tested on a machine of each kind: version 2.2.0.** The release workflow
  of 2 December 2026 ran `cargo test --release` and `selftest` on a runner of each kind: the
  1,408 bundled fits, the LD matrix against plink2's file and the batch command on the
  example data.

  | Platform | The 1,408 fits, the LD matrix, the batch tables (version 2.2.0) | Long-double sums |
  |---|---|---|
  | Linux arm64 | every number identical to the reference | in software |
  | macOS, Apple silicon | every number identical to the reference | in software |
  | Windows x86-64 | every number identical to the reference | in software |

* **Since version 2.2.1 no workflow of this repository runs on them.** A release holds the
  Linux x86-64 binary and the containers only (fast-genetics/skills, issue 26). The current
  code is checked for these platforms by compiling only: `cargo check --release --tests`
  passes for the targets `aarch64-unknown-linux-gnu`, `aarch64-apple-darwin` and
  `x86_64-pc-windows-msvc`. Beside that, the plain path of the vector code is run on x86-64:
  the LD matrix test of `tests/pipeline.rs` caps the instruction level with
  `SUSIE_FAST_SIMD`, down to 1, and compares with plink2's file. The routines the numbers
  rest on, the maths functions and the long-double sums among them, are tested on all four
  platforms in [fast_core](https://github.com/fast-genetics/fast_core).
* **That is weaker than running the tests there.** The identical results in the table are
  those of version 2.2.0, before the runtime moved to fast_core
  ([below](#the-move-to-fast_core)). For the current code they are expected on these
  platforms and have not been measured. `selftest` and `cargo test --release` check a build
  on the machine where it is made.

Up to version 2.1.1 susie_fast called the maths library of the system, and the PIPs on macOS
and Windows differed from the reference by up to 4.4e-8, as susieR's own do between these
systems. No comparison with R on these platforms was made: R on macOS or Windows is not the
reference, and its last digits differ from R on Linux.

`susie_fast selftest` checks the three functions and fits four bundled cases, which must give
the stored PIPs of susieR bit for bit, on any machine.

## The coverage column of susieR

One behaviour of susieR is a defect, and susie_fast corrects it by default (`--exact` or
`--own-coverage false` reproduce it). It concerns only the `coverage` value reported for a
credible set. Membership of the sets, PIPs and purity are not affected.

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
4. In 800 GWAS loci and 1,800 eQTL regions, 129 of 2,748 and 38 of 2,343 credible sets carry
   a coverage that is not their own (see [The two modes compared](#the-two-modes-compared)).
   No other column of any output table changes.

**What susie_fast does.** Since version 2.0.0 each set gets its own value by default, and the
run says when that changed a value. Up to 1.0.0 the default was susieR's value.

## The two modes compared

The default (improved) mode differs from `--exact` by three corrections, described in
[`SUSIE_NOTES.md`](SUSIE_NOTES.md). To measure each, `susie_fast finemap` was run six times
on the same regions: `--exact`, the default, and `--exact`'s settings with one correction
switched on at a time. The regions are public: 800 loci of four GWAS (LDL cholesterol, total
cholesterol, triglycerides, coronary artery disease; 200 each, 500 kb to 1 Mb around a lead
variant) and 1,800 gene-tissue pairs of GTEx v8, with the 1000 Genomes 30x panel.
[`validation/bench/compare_modes.R`](../validation/bench/compare_modes.R) made the counts.
The historical script compared variant counts and used each set's size and leading variant
as a proxy for membership. It could miss changes among other members. The table retains
those results. Since 2.2.4 the script compares the ordered panel IDs and every member of
each set. The separate comparison with the stock pipeline above uses its own member files.

In `--exact` the R pipeline's result is reproduced: 769 GWAS loci fitted and 31 not
(`duplicate_variant`), 2,748 credible sets; 1,800 eQTL regions fitted, 2,343 credible sets.

| Correction alone | Data | Regions whose PIPs change | Largest PIP change | above 1e-6 | above 0.01 | Regions with a detected set change | Sets with another coverage |
|---|---|---:|---:|---:|---:|---:|---:|
| `--own-coverage true` | GWAS | 0 | 0 | 0 | 0 | 0 | 129 in 41 loci (up to 0.05) |
| | eQTL | 0 | 0 | 0 | 0 | 0 | 38 in 22 regions (up to 0.05) |
| `--allele-match exact` | GWAS | 271 of 769 | 1 | 188 | 37 | 38, and 31 more loci fitted | 642 |
| | eQTL | 125 of 1,800 | 1 | 95 | 7 | 7 | 170 |
| `--number-parsing exact` | GWAS | 161 of 769 | 1.1e-7 | 0 | 0 | 0 | 380 (up to 3.6e-8) |
| | eQTL | 165 of 1,800 | 1.1e-8 | 0 | 0 | 0 | 213 (up to 2.0e-9) |
| all three (the default) | GWAS | 359 of 769 | 1 | 188 | 37 | 38, and 31 more loci fitted | 904 |
| | eQTL | 271 of 1,800 | 1 | 95 | 7 | 7 | 377 |

**The discrete differences and which answer is right.** Every region with a detected
set change (38 and 7) is a region where the correction matched a row to another panel
variant. In the GWAS loci 390 rows moved to the mirror variant at their position. An example
from the LDL cholesterol GWAS (GCST90239658), locus chr10:92829885-93329885: the row
`10:92918416 REF=CT ALT=C` (z = 6.3) is a deletion. The panel has `chr10:92918416:C:CT` and
`chr10:92918416:CT:C`. The R join takes the first, the insertion, and turns the sign of z.
With `--allele-match exact` the row goes to the deletion. The R pipeline's fit of that locus
does not converge and returns 10 credible sets, several of them around a variant with
|z| below 1 and a PIP of 1, the usual sign of a z-score that contradicts the LD. The corrected
fit converges after 89 iterations with 4 sets. The variant with its REF and ALT is the one
the row describes, so the corrected match is right. The 31 loci that only the default mode
fits are those where two rows of the summary statistics claim one panel variant under the R
join; the default leaves that one panel variant out and says so in `message`.

**The numerical differences.** Number parsing changes an input by one unit in the last place
(relative 1e-16). The largest effect on a PIP was 1.1e-7, in a GWAS locus that runs to the
iteration limit; no set changed its members. The coverage correction changes no number
except the coverage column.

## The move to fast_core

Since version 2.2.1 the runtime under the fit is taken from the shared library
[fast_core](https://github.com/fast-genetics/fast_core): `exp`, `log` and `pow` (`fast_libm`),
the 80-bit sums and `mean` (`fast_base`, `fast_rstats`), R's generator and `sample()`
(`fast_rlib`), `Brent_fmin` (`fast_rstats`), the LD matrix of plink2 and its `--maf` filter
(`fast_plink2`), and the tabix reader (`fast_tabix`). Each has its own answer key against
its original in the library. The campaign of this document was run with version 2.0.0 and
was not run again in full. What was done for the move:

* **Routine by routine**, before the old code was removed: `exp`, `log`, `pow(x, -1)` and
  `R_pow` on 30 million arguments of every kind; sums, means, running sums, products and
  medians on 300,000 vectors; `set.seed()`, `sample()` and `.Random.seed` for five seeds and
  eleven sizes; the minimiser on 200,000 functions; the scaling of `fread`'s number parsing
  on 3 million numbers. Every result has the same bits.
* **The bundled cases**: the 1,408 stored results of stock susieR, and the tables of
  `tests/pipeline.rs`, as before.
* **LD**: 27 synthetic panels (3 to 20,000 people, no to very many missing calls,
  non-founders) at `--maf 0.01` and `0`, each level of vector instructions: 81 matrices
  byte-identical to those of plink2 2.0.0-b.1.4 (`validation/02_ld_vs_plink2.sh`).
* **Versions 2.2.0 and 2.2.1 side by side** on the 63 loci of the four GWAS that lie on
  chromosomes 19, 21 and 22, with the panel of 633 Europeans built as above: `finemap
  --exact --all-variants`, the default mode, and `--exact --refine` on the 11 loci of
  `gwas_refine`. 137 runs, 623 credible sets, 301,801 PIPs: every table is identical, the
  timing columns apart.
* **Time**: unchanged (the LD matrix of 5,900 variants on one and four threads and at each
  level of vector instructions, fits of 2,950 variants, whole runs; best of 5 each).

One difference between susie_fast's reading of numbers with `--number-parsing fread` and the
library's port of `fread` (`fast_base::fread`) was found and left as it is: for a number whose
decimal exponent is beyond 27 after its digits are counted (such as `1.5e-30`), and for an
integer of more than 18 digits, susie_fast returns the nearest double, while `fread` scales
by an inexact power of ten and can differ in the last bit. Betas and standard errors of
that size do not occur in the campaign. susie_fast keeps its own reading, so no result
changes; the question is filed in fast-genetics/skills, issue 19.

## Reproducing it

It needs R (with `susieR` 0.14.2 and `data.table`), plink2 and tabix, or the container of
[`container/original/`](../container/original), and about 250 GB of disk for the downloads.

```bash
T=/path/to/workdir
validation/public/01_download.sh $T 4            # 1000 Genomes 30x, GTEx v8 (eQTL Catalogue), four GWAS
validation/public/01b_verify_downloads.sh $T 8   # gzip -t on every file
validation/public/02_build_1000g_panel.sh $T 8   # PLINK filesets kg38_eur and kg38_all
validation/public/02b_split_panel_by_chr.sh $T/kg38_eur 4     # one fileset per chromosome
```

The region lists are shipped in [`validation/public/regions/`](../validation/public/regions).
Their `sumstats` column is relative to the download directory;
[`make_regions_list.R`](../validation/bench/make_regions_list.R) puts the path in front and
picks the rows of one study.

```bash
B=validation/bench
export OUT=$T/results WORK=$T/tmp SUSIE_FAST=bin/susie_fast PLINK2=plink2 RSCRIPT=Rscript TABIX=tabix BGZIP=bgzip
export COLS="chr=chromosome,pos=base_pair_location,REF=other_allele,ALT=effect_allele,se=standard_error,N=n" N_SCALE=1
export FAST_COLS="--chr-col chromosome --pos-col base_pair_location --ref-col other_allele --alt-col effect_allele --se-col standard_error --n-col n"

# one region: LDL cholesterol at SORT1, 800 kb, then the same with L = 20
$B/bench_region.sh sort1 $T/gwas/GCST90239658.h.tsv.gz 1 108874968 109674968 NA $T/kg38_eur_chr1
$B/bench_region.sh sort1_L20 $T/gwas/GCST90239658.h.tsv.gz 1 108874968 109674968 NA $T/kg38_eur_chr1 L=20

# whole runs: the first 10 and 100 GWAS loci with susie_fast, the first 10 also with the R pipeline
Rscript $B/make_regions_list.R validation/public/regions/gwas_main.tsv.gz . $T $OUT/regions_gwas.tsv
$B/bench_regions.sh $OUT/regions_gwas.tsv "$T/kg38_eur_chr{chr}" "10 100" "10"

Rscript $B/summarise_bench.R $OUT > summary.md      # the tables of BENCHMARKS.md
Rscript $B/plot_bench.R $OUT docs/img               # the charts
```

For GTEx tables the columns are
`COLS="chr=chromosome,pos=position,REF=ref,ALT=alt,N=an,phenotype_id=molecular_trait_id" N_SCALE=0.5`
and `FAST_COLS="--chr-col chromosome --pos-col position --ref-col ref --alt-col alt --n-col an --n-scale 0.5 --phenotype-col molecular_trait_id"`.
The header of each script lists its other settings (repeats, threads, memory limit).

Two things learnt the hard way are built into the scripts.

* **Per-chromosome panels.** plink2 parses the variant table of the whole fileset in every
  call. `02b_split_panel_by_chr.sh` makes per-chromosome filesets with the same genotypes in
  the same order, and the panel argument takes a `{chr}` placeholder.
* **No `fread()` on a compressed table for its header.** `data.table::fread()` decompresses the
  whole `.gz` file into the temporary directory, about 30 GB per GTEx table, even to read
  zero rows. The scripts read the region with tabix.

The bundled cases are made by `Rscript validation/make_golden.R tests/golden`, in an R that
has both susieR releases.
