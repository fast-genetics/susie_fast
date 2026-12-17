# Using susie_fast (notes for AI agents and scripts)

`susie_fast` is one command-line binary. It runs SuSiE fine-mapping from summary statistics
(`susieR::susie_rss()`) and returns the numbers susieR returns (all of them with `--exact`; by
default with three errors of the original pipeline corrected, see "The two modes"). Use it
when many regions have to be fine-mapped; for a handful, plain susieR is fine.

## What of the original is here, and what is not

susie_fast is not all of susieR. It covers fine-mapping from summary statistics, from the LD
matrix to the credible sets.

| Here | As |
|---|---|
| `susie_rss()` of susieR 0.14.2 and 0.12.35, with its model options, the credible sets and `refine` | `fit`, `finemap`, `susie_fast_rss()` |
| The LD matrix of `plink2 --r-unphased` and its `--maf` filter, from a PLINK1 fileset | `ld`, `finemap` |
| The pipeline around them (a window of a tabix-indexed table, matching to the panel, many regions) | `finemap` |

| Not here | Why |
|---|---|
| `susie()` on individual-level data | another code path of susieR, with an answer key of its own to build |
| Every other function of susieR (`susie_suff_stat()`, the trend filter and the rest) | not ported so far |
| The plotting functions | presentation |
| The development version 2.0.0 of susieR | an unreleased rewrite; a released version can be added beside the two that are covered |
| Panels that are not PLINK1 binary filesets (VCF, PGEN) | other readers, each with cases of its own |
| The sex chromosomes | other dosage rules, with cases of their own |

To have a part added, look first whether it is listed here, then propose it in an issue of
[fast-genetics/skills](https://github.com/fast-genetics/skills/issues) that names this tool: a part
of susieR is added to this tool, not made as a new one. The method is the
[`extend-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/extend-tool/SKILL.md).

## Get it

```bash
curl -L -o susie_fast https://github.com/fast-genetics/susie_fast/releases/latest/download/susie_fast-x86_64-linux
chmod +x susie_fast && ./susie_fast selftest     # Linux x86-64, glibc 2.17 or newer, nothing else needed
```

Other platforms (Linux arm64, macOS on M chips, Windows): no binary is released; build from
source with `cargo build --release` (a Rust toolchain is all it needs) and run
`target/release/susie_fast selftest`. Linux x86-64 is the reference platform (`--exact` is
bit-identical to susieR there). On the others the numbers were bit for bit the same in the
last run on a machine of each kind, for version 2.2.0; the current code is not tested there
(expected the same, not measured), so run `selftest`. Containers:
`ghcr.io/fast-genetics/susie_fast:X.Y.Z` (Docker) and `susie_fast-X.Y.Z-x86_64.sif` on the release
page (`apptainer run susie_fast-X.Y.Z-x86_64.sif ...`).

## Pick the command

| you have | command |
|---|---|
| many regions, summary statistics in a tabix-indexed table, a PLINK reference panel | `susie_fast finemap` |
| one region: z-scores (or beta and se) and an LD matrix already on disk | `susie_fast fit` |
| a PLINK panel and a list of variants, and you want the LD matrix | `susie_fast ld` |
| an R session with `z` and the LD matrix `R` in memory | `susie_fast_rss()` of `r/susie_fast.R` |

Every command prints its options with `--help`. Nothing is read from stdin, nothing is
interactive, and there is no config file. An option given twice is an error. On/off options
(`--all-variants`, `--refine`, ...) are on when given alone or with `true`, off with `false`.

## The two modes

| Mode | Flag | What it gives |
|---|---|---|
| Improved | none (the default) | susieR's fit, with three errors of the original pipeline corrected |
| Exact | `--exact` | the output of susieR and the stock R pipeline, bit for bit, errors included |

Use `--exact` to reproduce a published analysis or to compare with susieR. The method of the fit is the
same in both modes. On the same input numbers, `alpha`, `mu`, PIPs, ELBO, the members of each
credible set and its purity are identical; the last two corrections change the input numbers
(by one unit in the last place, or by which variant a row is given to). The corrections, each with its own switch:

| Correction | Switch (default first) | Commands | What the original does |
|---|---|---|---|
| Coverage of a credible set | `--own-coverage true\|false` | `fit`, `finemap`, `susie_fast_rss()` | susieR up to 0.14.2 can report another set's coverage for a set kept after an impure one |
| Which panel variant a row matches | `--allele-match exact\|first` | `finemap` | a join on the unordered allele pair takes the first of two panel variants at one position (an insertion and a deletion) |
| Reading decimal numbers | `--number-parsing exact\|fread` | `fit` (text inputs), `finemap` | R (`read.table`, `as.numeric`, `data.table::fread`) does not always return the double nearest to the text |

`--exact` is the three right-hand values at once and cannot be combined with a left-hand
one. When a correction changed a result, the run says so: `fit` on stderr and as
`coverage_corrected_sets` in `PREFIX.summary.json`, `finemap` in the region's `message`.
Until version 1.0.0 the default reported susieR's coverage; from 2.0.0 that needs
`--exact` or `--own-coverage false`.

## `finemap`: the batch command

```bash
susie_fast finemap \
  --regions regions.tsv \
  --sumstats sumstats.tsv.gz \
  --bfile /path/to/panel_prefix \
  --out results/batch1 \
  --threads 8
```

Inputs

* `regions.tsv`: tab-separated with a header. Required columns `region_id` (unique), `chr`,
  `start`, `end` (1-based, inclusive). Optional `sumstats` (a file for that region, overrides
  `--sumstats`) and `phenotype` (keep only rows with that value in the phenotype column, for
  molecular QTL tables that hold many genes; the table's column is named with
  `--phenotype-col`). Other columns are copied to `PREFIX.regions.tsv`.
* Summary statistics: tab-separated, bgzip-compressed and tabix-indexed (`.tbi`), with a header
  line. Needs chromosome, position, two alleles, beta, standard error and sample size. Column
  names are set with `--chr-col`, `--pos-col`, `--ref-col`, `--alt-col`, `--beta-col`,
  `--se-col`, `--n-col`, `--phenotype-col`. **beta must be the effect of the `--alt-col`
  allele.** If the sample-size column counts alleles, add `--n-scale 0.5`. For one fixed sample
  size use `--n 12345`.
  No p-value is read, by any command: z is beta over standard error (or the `z` given to
  `fit`), so a p-value that the table stores as 0 loses nothing; the test
  `a_p_value_column_changes_nothing` (`tests/pipeline.rs`) adds a p column, holding a 0 and a
  1e-400, to the table of `finemap` and of `fit` (both from the bundled data) and requires the
  same output.
* `--sumstats` may contain `{column}` placeholders filled from the region's row, for example
  `--sumstats 'gwas/{trait}_chr{chr}.tsv.gz'`. The value is used as written in the regions
  file (a region on `chr1` gives `..._chrchr1...`).
* Panel: PLINK1 binary fileset (the three files `prefix.bed`, `prefix.bim`, `prefix.fam`),
  sorted by position. For one fileset per chromosome put `{chr}` in the prefix:
  `--bfile 'panel/chr{chr}'` reads `panel/chr1.bed`, ..., `panel/chr22.bed` (quote it, so the
  shell leaves the braces alone). Chromosome names with or without `chr` both work, in every
  input. Only chromosomes 1-22.
* Matching: a row is matched to the panel variant at its position with its two alleles. If
  the panel has two such variants with the alleles the other way round (an insertion and a
  deletion), the row goes to the one with its REF and ALT (the panel's first allele being
  ALT, as plink2 writes a fileset from a VCF). A panel variant that two different rows claim
  is left out, and the region's `message` says how many were. `--allele-match first` takes the
  first panel variant instead and does not fit a region with a clash (`duplicate_variant`).

Outputs (`--out PREFIX`)

* `PREFIX.regions.tsv`: one row per region, the columns of the regions file followed by
  `n_sumstats` (rows read), `n_panel` (panel variants in the window), `n_used` (variants
  fitted), `n_flipped` (variants whose ALT is the panel's second allele), `n`, `max_abs_z`,
  `status`, `converged`, `niter`, `fitted_L`, `n_cs`, three timings and `message`.
  `status` is `ok` or the reason nothing was fitted (`too_few_sumstats`, `too_few_shared`,
  `too_few_after_maf`, `too_many_variants`, `susie_prior_variance`, `susie_error`,
  `duplicate_variant`, `not_autosomal`, `no_sample_size`, `input_error`, `internal_error`).
  Rows are ordered by chromosome 1 to 22, then position, whatever the order of the input.
* `PREFIX.cs.tsv`: one row per credible set (`region_id`, `cs`, `size`, `coverage`, purity,
  top variant and its PIP).
* `PREFIX.variants.tsv.gz`: one row per variant in a credible set, with its PIP. Add
  `--all-variants` to get every variant of every region (then `cs` is `NA` outside sets).

Exit status: 0 = finished (regions that could not be fitted are reported in the table, not as
an error). 1 = finished, but some regions have status `input_error` (their table is missing,
truncated, not bgzip-compressed or lacks a column) or `internal_error`. 2 = nothing was run:
bad arguments, or the regions file or the panel could not be read. The directory of `--out`
is created if it does not exist.

Check after a run: `status` counts in `PREFIX.regions.tsv`, and `converged == FALSE` rows.
A region that did not converge still has credible sets; treat them with caution or rerun with
`--refit-L1-if-not-converged`. With that option `converged` and `niter` still describe the
first fit, and `fitted_L` is 1 where the sets come from the refit with one effect.

## `fit`: one region

```bash
susie_fast fit --sumstats region.tsv --ld region.ld.f32 --n 50000 --out results/region1
```

* `region.tsv`: a table with a header, one row per variant **in the order of the LD matrix**.
  It needs a `z` column, or `beta` and `se` (other names: `--z-col`, `--beta-col`, `--se-col`).
* `--ld`: the p x p correlation matrix. Accepted: raw float32 or float64 (what
  `plink2 --r-unphased square bin4` or `bin8` writes, and what `susie_fast ld` writes), NumPy
  `.npy`, or a text matrix (`--ld-format` if the file name does not tell). The signs must
  refer to the same alleles as the z-scores. In the matrix of `susie_fast ld` and of plink2 the
  correlation is between counts of the first allele of the panel's variant file (column 5),
  so each z must be the effect of that allele.
* A text matrix (tab, comma or blank separated, `.gz` allowed; the first line decides the
  separator, a comma inside a tab- or blank-separated file is refused, never read as a decimal
  point) has p lines, or p + 1 with a header line, and rows of p fields, or p + 1 with a row name
  first (a header then has p fields, or p + 1 with a corner cell). The layout is decided from
  these counts, not from what the first line looks like, so R `write.table`, `write.csv`,
  `fwrite`, pandas `to_csv` and `plink2 --r-unphased square` text all read, with text or numeric
  labels; anything else is refused and the message names the file and the cause.
  **Labels are compared with the `id` column of the z table (`--id-col`)**: in the default mode a
  matrix whose labels are the same ids in another order is reordered by name (a `Note:` line on
  stderr says so), labels that are other names stop the run; with `--exact` the matrix is read
  by position as susieR would, and labels showing another order stop the run. Labels that only
  number the variants (V1..Vp, 1..p, 0..p-1, or numbers when the ids are names) are not
  compared. **If the z table has no id column, labels cannot be compared and the matrix is read by
  position, in the order of the table.** Binary and `.npy` matrices have no labels.
* Writes `PREFIX.summary.json` (converged, niter, ELBO, ...), `PREFIX.variants.tsv` (PIP per
  variant) and `PREFIX.cs.tsv`. `--full` adds the alpha, mu, mu2 and lbf_variable matrices.
* Exit status 3 means susieR itself would have stopped with an error on this input; the message
  is susieR's and is also in `PREFIX.summary.json`.

## From R: `susie_fast_rss()`

```r
source("r/susie_fast.R")       # one file, base R only; susieR need not be installed
fit <- susie_fast_rss(z = z, R = R, n = n, L = 10, coverage = 0.95)
fit$pip; fit$sets$cs; fit$converged
```

* Takes the arguments of `susieR::susie_rss()` (`z` or `bhat` and `shat`, `R`, `n`, `var_y`,
  `prior_weights`, and the model options listed below under their R names, for example
  `estimate_prior_method = "EM"`, `refine = TRUE`). An argument susie_fast does not have stops
  the call. Supply one standard error per effect, or a single `shat` shared by all effects.
  The options `scaled_prior_variance` and `prior_variance` each take a scalar. The deprecated
  `z_ld_weight` argument is unsupported.
* Returns a list of class `susie` with `alpha`, `mu`, `mu2`, `lbf_variable`, `V`, `KL`,
  `lbf`, `elbo`, `sigma2`, `pi`, `pip`, `niter`, `converged`, `null_index`, `XtXr`,
  `X_column_scale_factors` and `sets` (`cs`, `purity`, `cs_index`, `coverage`). With
  `exact = TRUE` this is bit for bit what `susie_rss()` returns; by default
  `sets$coverage` is each set's own (see "The two modes"), everything else is the same.
  `XtXr` is a one-column matrix, including the extra row for a nonzero null weight.
  Where susieR stops with an error on supported inputs, the call stops with susieR's message.
* The binary is taken from the argument `susie_fast`, else the environment variable
  `SUSIE_FAST_BIN`, else the PATH. `susier_version = "0.12.35"` selects the older release.
* The matrix is written to `tmpdir` as doubles (8 bytes x p^2: 3.2 GB for 20,000 variants) and
  removed afterwards. Point `tmpdir` at a local disk with that much room.
* For more than a few regions do not loop over this function. Write the regions table and run
  `finemap` once from R, then read its tables:
  `system2("susie_fast", c("finemap", "--regions", "regions.tsv", "--sumstats", "gwas.tsv.gz", "--bfile", "panel", "--out", "results/run1"))`,
  `data.table::fread("results/run1.cs.tsv")`.

## `ld`: the LD matrix alone

```bash
susie_fast ld --bfile /path/to/panel_prefix --region 1:109100000-109500000 --out results/region1
```

* Gives the matrix `plink2 --r-unphased square bin4 ref-based` gives, after the same `--maf`
  filter (default 0.01, `--maf 0` keeps every variant). `--variants FILE` restricts it to the
  listed variant ids. Without `--region` the whole panel index is read, which is slow on a
  large panel.
* Writes `PREFIX.ld.f32` (p x p float32, row-major), `PREFIX.ld.vars` (the variant ids in the
  order of the matrix) and `PREFIX.ld.json` (counts and timings). The matrix file can be
  passed to `fit --ld` as it is.
* A variant without a single genotype call among the founders is kept, as plink2 keeps it, and
  its row is NaN; susieR stops on such a matrix, and so does `fit`.

## Model options

The options carry susie_rss()'s names and defaults: `--L 10`, `--coverage 0.95`,
`--min-abs-corr 0.5`, `--estimate-residual-variance false`, `--estimate-prior-method optim`,
`--max-iter 100`, `--tol 1e-3`, `--null-weight 0`, `--refine false`, and the rest in
`susie_fast fit --help`. `--susier-version 0.14.2` (default) or `0.12.35` selects which susieR
release is reproduced (with `--exact`, bit for bit).

## Things that go wrong

* **Allele orientation.** In `finemap` it is handled (z is flipped where the summary statistics'
  ALT is the panel's second allele). In `fit` it is your job: the LD matrix and the z-scores
  must be about the same alleles.
* **No sample size.** Without `n`, susieR (and so susie_fast) assumes n is infinite; give it.
* **gzip instead of bgzip.** The summary statistics must be compressed with `bgzip` and indexed
  with `tabix`; plain gzip is refused with a message saying so.
* **Mismatched LD.** Many `converged = FALSE` or `susie_prior_variance` regions mean the LD
  panel does not fit the summary statistics (different population, or flipped alleles).
* **Memory.** A region needs about 4 bytes x p^2 while it is worked on (p = variants in the
  region; 20,000 variants = 1.6 GB), plus about 10 bits x p x panel samples for the genotypes.
  `finemap` schedules regions so that this estimate for those in flight fits a budget, by
  default 60 % of the memory available to the process (it reads the limit of the batch job it
  runs in). Set it with `--max-memory GB`, below the limit of the job, not at it: the budget
  is an estimate, not a hard cap. Results do not depend on it. A single region larger than the
  budget still runs, alone.
* **Truncated or mismatched tables.** A table that ends without bgzip's end-of-file block, or
  an index that does not belong to its table, gives `input_error` for the regions that read
  it, never a shorter region.
* **Results differ in the 8th digit from an R session.** R built against OpenBLAS or MKL gives
  slightly different last digits than R's own reference BLAS; susie_fast matches the reference
  BLAS exactly. See the README.
* **Reproducing an existing R pipeline to the last bit.** Add `--exact`. It turns the three
  corrections of the default mode off: the coverage of a credible set, the allele match and
  the number parsing (see "The two modes").

## Do not

* Do not pass a VCF or PGEN panel; convert it with `plink2 --make-bed` first.
* Do not expect individual-level `susie()`; only `susie_rss()` is reproduced.
* Do not sort or subset the variants of `fit` inputs separately for the table and the matrix.
* Do not expect chromosome X to work.
* Do not use `--n-purity` below 2 or `--threads 0`; both are refused.

# Improving this repository

## Build and test

```bash
./build.sh                                   # cargo build --release, copies bin/susie_fast, runs selftest
cargo test --release -- --test-threads=1     # about two minutes
Rscript tests/wrapper.R target/release/susie_fast   # base R, both versions and modes
Rscript tests/validators.R                   # data.table, Perl and gzip
```

* `tests/golden.rs` runs the bundled cases (`tests/golden/`, 16 inputs under many settings and
  both susieR versions) with `--exact` and compares a digest of the output with the stored
  result of stock susieR (`manifest.tsv`). It needs no R.
* `tests/pipeline.rs` runs `finemap`, `ld` and the switches of the two modes on `tests/data`.
* `tests/text_ld.rs` reads one small matrix in every ordinary text layout (header, row names, text or numeric labels, three separators) and checks each either fits as the plain file does or is refused with the cause; and the label rules (reordered by name, `--exact` stops).
* CI (`.github/workflows/ci.yml`) runs the build, `selftest` and both test files on every
  push and pull request.

## Which file holds what

| File | Holds |
|---|---|
| `src/susie.rs` | the fit: `susie_rss()` of susieR, operation for operation, and the credible sets |
| `src/xtx.rs`, `src/simd.rs` | the matrix products in the summation order of R's reference BLAS; the vector code |
| `src/ld80.rs`, `src/rmath.rs`, `src/rrng.rs` | R's long-double sums, its maths helpers, `set.seed()` and `sample()`: thin calls into fast_core |
| `src/panel.rs` | reading a PLINK fileset; the LD matrix of `plink2 --r-unphased` is plink_fast's `fast_plink2` |
| `src/finemap.rs`, `src/io.rs` | the batch command: reading summary statistics, matching to the panel, scheduling, output tables; `io.rs` also reads the text LD matrix of `fit` (layout and labels) |
| `src/cli.rs` | options, help texts, `fit`, `ld`, `selftest` |
| [fast_core](https://github.com/fast-genetics/fast_core), pinned by tag in `Cargo.toml` | glibc's `exp`, `log` and `pow` (`fast_libm`), 80-bit arithmetic (`fast_base`), R's generator and `R_pow` (`fast_rlib`), `Brent_fmin` and `mean` (`fast_rstats`), the tabix reader (`fast_tabix`), each with its own answer key |
| [plink_fast](https://github.com/fast-genetics/plink_fast), pinned by tag in `Cargo.toml` | plink2's LD matrix and `--maf` filter (`fast_plink2`), with its own answer key; the crate was in fast_core up to its 0.12.0 and is the same code |
| `r/susie_fast.R` | `susie_fast_rss()` for R users |
| `validation/` | the campaign against stock susieR; `validation/bench/` the benchmarks on public data |
| `docs/` | `VALIDATION.md`, `BENCHMARKS.md`, `SUSIE_NOTES.md` (errors of the original), `DETAILS.md`, charts in `img/` |

## Rules for a change

* A change to a code path that affects results (anything in the first five rows of the table)
  comes with the validation rerun: the bundled cases, and the public campaign of
  [`docs/VALIDATION.md`](docs/VALIDATION.md#reproducing-the-public-part). `--exact` must stay
  bit-identical to stock susieR with the reference BLAS.
* **Raising the tag of a shared crate** (`fast_core`, `plink_fast`) is not a change to a code path that affects
  results: a released routine there never changes a bit, and that repository's CI holds it
  to that. It comes with the bundled key (`cargo test --release -- --test-threads=1`), which CI runs on the pull request, and
  with nothing more; the public campaign is for changes to the code of this repository.
  The pull request is opened by the crate's release, and says whether a routine used here
  was rewritten: then see [CONTRIBUTING.md, "Raising a pin"](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md#raising-a-pin).
* The order of floating-point operations is part of the result. Do not reorder sums, replace
  a division by a multiplication, or link a BLAS.
* **Adding a correction** (an error of the original that the default mode should fix): give
  it a named switch with the improved value as default and the original's as the other;
  make `--exact` select the original's and refuse the combination with the improved value;
  write to the log or the region's `message` when it changed a result; add a test to
  `tests/pipeline.rs`; count on the public regions how often it changes a result
  (`validation/bench/compare_modes.R`); describe it in `docs/SUSIE_NOTES.md` with the
  original's source line and an example, and in the README's folded section. Every error
  written down in `docs/SUSIE_NOTES.md`, corrected or not, gets its **Upstream:** line there
  (report it to susieR's maintainers or not, and why), by the rule of the `port-tool` skill,
  step 7; no agent files a report on its own.
* **Adding a speed-up** that changes no result: show that the bundled cases and the public
  campaign are still bit-identical. A speed-up that changes a discrete result is not accepted.
* **Adding a bundled case:** add the region to `validation/synthetic_regions.R`, then run
  `validation/make_golden.R tests/golden` with stock susieR, once per susieR version
  (`SUSIER_LIB=/opt/susieR_0.12.35` for the older one), inside the container of
  `container/original/` on a Linux x86-64 machine with glibc 2.28 or newer (R takes `exp`,
  `log` and `pow` from it). It writes the inputs and the rows of
  `manifest.tsv`. Commit both, and cut `tests/golden/selftest_pips.f64` again if a case of
  `selftest` changed. Only synthetic or public data.
* Benchmarks: `validation/bench/bench_region.sh` (one region, stock against susie_fast) and
  `bench_regions.sh` (whole runs) write the tables that `summarise_bench.R` and
  `plot_bench.R` turn into `docs/BENCHMARKS.md` and the charts.
* **Platforms.** Linux x86-64 is the reference: bit-identical to susieR in exact mode. macOS
  (Apple silicon), Windows x86-64 and Linux arm64 are built natively and must give the same
  numbers, bit for bit; the tests have no tolerance. They were last run on a machine of each
  kind for version 2.2.0 (the release workflow of 2 December 2026). Since then no workflow
  runs there, and the current code is checked only by compiling and by the portable paths run
  on x86-64, which is weaker than running the tests there (`docs/VALIDATION.md`, "Other
  platforms"). To get the same numbers, `exp`, `log` and `pow(x, -1)`
  are not taken from the system: fast_core's `fast_libm` has glibc's, with its own answer
  key. Never call `f64::exp`, `ln`, `powf` or another libm function in code that produces
  results; use `fast_libm`, and add a missing function there with its key, not here. No code
  that only one architecture can run without a portable path beside it (`src/simd.rs`: the
  AVX versions are x86-64 only; the x87 sums and the same arithmetic in integers are
  fast_core's `fast_base::ld`, tested against each other there).
  Check the other targets before pushing: `cargo check --release --tests --target aarch64-apple-darwin`
  (and `x86_64-pc-windows-msvc`, `aarch64-unknown-linux-gnu`), after `rustup target add`.
* **The shared library.** A routine of R, of glibc, of plink2 or of tabix that is missing is
  added to fast_core with its answer key, not written here.
* **CI minutes:** no budget; keep runs short all the same. `ci.yml` runs on Linux only, once per pull
  request and on main. `release.yml` builds and tests the Linux x86-64 binary when a new version
  reaches main. Started by hand (`gh workflow run release.yml --ref <branch>`), it builds and tests
  the Linux x86-64 binary and the Apptainer image and publishes nothing. No workflow here
  runs on macOS, Windows or Linux arm64: the portable path beside `src/simd.rs` is tested
  on Linux x86-64, and the shared routines on all four platforms in fast_core
  and, for plink2's LD matrix, in plink_fast.
  `ci_minutes.sh` of the port-tool skill counts the billed minutes; report them at a release.
* **Releasing.** A release is made by merging a pull request: raise `version` in
  `Cargo.toml` and write `docs/releases/vX.Y.Z.md` (what changed, and any result that
  changes) in it. A new version without its notes fails the pull request. When it is merged,
  `release.yml` builds and tests the Linux x86-64 binary, builds the Apptainer image and
  runs `selftest` in it, tags the merge commit `vX.Y.Z`, publishes the release with the
  notes, the binary, the image and their checksums, and pushes the Docker image
  `ghcr.io/fast-genetics/susie_fast`. Nobody makes a tag or an image by hand. No binary is
  released for the other platforms (fast-genetics/skills, issue 26).
  The container of the original is published as its recipe only (`container/original/`):
  it holds R, plink2 and some hundred conda packages under many licences, so the image is
  not put into a release unless the maintainers decide so.
* Contributions: [CONTRIBUTING.md](CONTRIBUTING.md).

## What must never be written here

This repository is public, with its whole history: every
commit of every branch, commit messages, branch names, release files, container images, CI
logs, and the text of issues, pull requests and their comments. A session that has worked on
a cluster or with private data knows things that must not arrive here. Before every commit,
push, issue, pull request and comment, read what you are about to write and look for:

* **Restricted data and what is derived from it:** genotypes, per-variant statistics, LD
  matrices, per-locus or per-sample results. Aggregate counts and timings of a private run
  may be reported, marked as private, if its data access agreement allows it; if you do not
  know that it does, ask.
* **What identifies an unpublished analysis:** the names of its cohorts, datasets, traits or
  studies, its dates, its design, the names of its pipeline stages, its file layout. Write
  "a private production run", not what it was.
* **Where the work ran:** the names of clusters, partitions, queues, accounts and projects,
  host names, user names, home and scratch paths, job logs and job ids.
* **Credentials:** tokens, keys, passwords, and the contents of environment variables.
* **Links into private places:** private documents, internal chats, private repositories.

Test data and examples are synthetic or public and downloadable, never a piece of private
data cut small. Validation scripts that are committed run on public data only; a script
written for a private run stays out of the repository.

If you are not sure whether something may be said, do not write it: describe it in general
terms and ask the person who directs the work. If you find that something of this kind is
already in the repository, in an issue or in a pull request, say so to that person at once,
without repeating it in a new public text, and do not rewrite history on your own.

## Contributing, and where the work is tracked

The organisation's rules are written in one place and hold here:
[CONTRIBUTING.md of fast-genetics/skills](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md).
Read it before starting work: where issues are filed and how work is tracked, who merges a
pull request (the rule differs for members of the organisation and for contributors from
outside), and the bar a tool must meet. The method for making a tool is the
[`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md).
