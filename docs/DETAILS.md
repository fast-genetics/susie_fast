# susie_fast: details

The long form of what the [README](../README.md) summarises.

## What you get

| | stock (plink2 + susieR) | susie_fast |
|---|---|---|
| 800 GWAS loci, from summary statistics to credible sets, one thread | 3.7 h, 15 GB | 14 min, 3.3 GB |
| 1,000 whole-blood eQTL genes, the same | 50 min, 10.8 GB | 4 min, 3.1 GB |
| One fit of 12,097 variants (LDL cholesterol at SORT1, 4 Mb) | 643 s, 11.5 GB | 7.4 s, 1.2 GB |
| Every gene with a published credible set in three GTEx tissues (11,842 regions of 2 Mb, 1000 Genomes panel), 4 threads | not run | 2 h 4 min, 10.3 GB |
| Numbers | | bit-identical to susieR 0.14.2 or 0.12.35 with R's reference BLAS |

## Use

### Many regions at once

```bash
susie_fast finemap \
  --regions regions.tsv \
  --sumstats gwas.tsv.gz \
  --bfile reference_panel \
  --chr-col chromosome --pos-col base_pair_location \
  --alt-col effect_allele --ref-col other_allele \
  --beta-col beta --se-col standard_error --n-col n \
  --out results/gwas --threads 8
```

* `regions.tsv` has the columns `region_id`, `chr`, `start`, `end`, and optionally `sumstats`
  and `phenotype`.
* `gwas.tsv.gz` is compressed with bgzip and indexed with tabix, and has a header line.
* `reference_panel` is the prefix of a PLINK1 binary fileset. The LD matrix of every region
  is computed from it. For one fileset per chromosome write `--bfile 'panel/chr{chr}'`.

It writes `results/gwas.regions.tsv` (one row per region: status, variants used, converged,
number of credible sets), `results/gwas.cs.tsv` (one row per credible set) and
`results/gwas.variants.tsv.gz` (PIP of every variant in a credible set; `--all-variants` for
all of them). The column flags above are the GWAS Catalog's harmonised format; the defaults are
`chr pos REF ALT beta se N`. For molecular QTL tables that hold many genes, put the gene in a
`phenotype` column of the regions file and name the table's gene column with `--phenotype-col`.

A complete, runnable example on public data is in [`examples/`](../examples).

### One region

```bash
susie_fast fit --sumstats region.tsv --ld region.ld.f32 --n 50000 --out results/region
susie_fast ld  --bfile reference_panel --region 1:1000000-2000000 --out region   # the LD matrix alone
```

`fit` takes a table with a `z` column (or `beta` and `se`), in the order of the LD matrix, and
the matrix as raw float32/float64, `.npy` or text.

### Options

The model options have susie_rss()'s names and defaults:

`--L` `--coverage` `--min-abs-corr` `--n-purity` `--estimate-residual-variance`
`--residual-variance` `--estimate-prior-variance` `--estimate-prior-method optim|EM|simple`
`--scaled-prior-variance` `--prior-variance` `--null-weight` `--standardize` `--max-iter`
`--tol` `--check-null-threshold` `--prior-tol` `--check-prior` `--refine`,
prior weights per variant, input as z or as beta and se (with or without `--var-y`), with or
without `n`.

Not available: `z_ld_weight` (susieR advises against it), `s_init`, `track_fit`, `check_input`,
`maf`/`maf_thresh`, trend filtering, individual-level data (`susie()`), and chromosome X.
`susie_fast <command> --help` lists everything; [AGENTS.md](../AGENTS.md) is a compact usage guide
for scripts and AI agents. Two more commands exist for checking an installation:
`susie_fast selftest` (checks the pieces of R arithmetic that are reimplemented, fits four
bundled cases and compares their PIPs with stored results of susieR 0.14.2; exit code 0 if all
is well) and `susie_fast window table.gz chr:start-end` (the lines the built-in tabix reader
returns).

## Validation

The campaigns below were run on public data with version 2.0.0. The 1,408 stored results are
checked by the tests of the current version, and the move of the runtime to fast_core in 2.2.1
was checked separately. The details, the datasets and the scripts are in
[`docs/VALIDATION.md`](VALIDATION.md).

* **Fits, bit for bit.** 92 regions (GWAS loci and eQTL genes in windows up to 4 Mb, `L`
  from 1 to 90, `refine`, APOE, the MHC, a panel that does not match the study, synthetic
  data), each fitted by stock susieR 0.14.2 and by `susie_fast fit --exact` on the same LD
  matrix: every PIP has the same bits and every credible set is the same.
* **LD, byte for byte.** The LD matrix of 97 regions is the file plink2 writes.
* **The batch command, end to end.** `susie_fast finemap` reads, matches, orients and fits by
  itself. On 2,368 regions (769 GWAS loci, 1,599 eQTL genes) it used the same variants and
  iterations as the same steps done in R, with 4.3 million PIPs and 4,825 credible sets
  identical.
* **Options and the older release.** 16 small synthetic regions under 44 configurations of
  `susie_rss()` (`L`, coverage, purity, residual variance, the three prior-variance methods,
  z or beta and se, with and without `n` and `var_y`, prior weights, null weight, `refine`,
  iteration limits and combinations), with susieR 0.12.35 and 0.14.2: 1,408 stored results
  that the test suite checks.

### What the result rests on

Identity with susieR needs more than susieR's own code. This is everything a number of the
output depends on, and where susie_fast takes it from:

| What | In the original | In susie_fast |
|---|---|---|
| The model fit, the order of every sum | susieR 0.14.2 and 0.12.35, the code path of `susie_rss()` | ported operation for operation: `src/susie.rs` |
| Matrix products | R's reference BLAS | the same order of operations: `src/xtx.rs`, `src/simd.rs` |
| Sums in `long double` (80 bits) | R's sums and means | fast_core (`fast_base::ld`): x87 where it exists, the same arithmetic in integers elsewhere |
| `exp`, `log`, `pow` | the C library of the system (glibc on the reference platform) | carried: fast_core (`fast_libm`), the bits of glibc |
| Distribution and helper functions | R's `dnorm`, `max`, `median`, Brent's minimiser | ported: `src/rmath.rs`, fast_core (`fast_rstats`) |
| Random numbers | R's Mersenne Twister, `set.seed()`, `sample()` | ported: fast_core (`fast_rlib`) |
| The LD matrix | `plink2 --r-unphased` | ported: plink_fast (`fast_plink2`); `src/panel.rs` reads the fileset |
| Reading the tables | tabix, `data.table::fread` (its number parsing) | own code: fast_core (`fast_tabix`), `src/finemap.rs` |

Nothing is taken from the machine. The parts marked fast_core are the organisation's shared
library, `fast_core` ([fast-genetics/skills, issue 19](https://github.com/fast-genetics/skills/issues/19)),
pinned by tag in `Cargo.toml`.

### What "the same numbers" means, exactly

* susie_fast reproduces **susieR 0.14.2** (current CRAN release, the default) and **0.12.35**
  (`--susier-version 0.12.35`). The two differ in one formula. The development version 2.0.0 on
  GitHub is a rewrite and is not covered.
* The comparison is bit for bit: every element of `alpha`, `mu`, `mu2`, `lbf_variable`, `V`,
  `KL`, `lbf`, the ELBO of every iteration, `sigma2`, the PIPs and the credible sets with their
  purity and coverage.
* It holds against **R on Linux x86-64 using its reference BLAS** (R's default when built from
  source, and CRAN's Windows and macOS builds). R takes `exp`, `log` and `pow` from the maths library of the
  system, so R on macOS or Windows gives other last digits than R on Linux. Since version 2.2.0
  susie_fast carries the three functions of glibc, the reference platform's, and does not follow
  the machine it runs on; up to 2.1.1 it called the system library
  ([`docs/VALIDATION.md`](VALIDATION.md#what-depends-on-the-machine)).
* susieR's own numbers are not bit-reproducible across installations. Two things move its last
  digits: an optimised BLAS (OpenBLAS, MKL) instead of the reference one, and another C maths
  library. On six benchmark regions, susieR 0.14.2 with OpenBLAS differed from the same
  susieR with the reference BLAS by up to 1.2e-9 in a PIP, with the same credible sets.
  Details are in [`docs/VALIDATION.md`](VALIDATION.md#what-depends-on-the-machine).
* The LD matrix is byte-identical to what `plink2 --r-unphased square bin4 ref-based` writes
  (plink2 2.0.0-b.1.4): unphased correlation, pairwise deletion of missing calls, founders only.
  The code path is chosen from the CPU at run time (AVX-512, AVX2 or plain) and all three give
  the same bytes; `SUSIE_FAST_SIMD=1|2|3` forces one, for testing. `SUSIE_FAST_SIMD=1` is the
  plain path without vector instructions: the tests compare the LD matrix of all three paths
  with plink2, and the fits of the 16 bundled cases are byte-identical with and without it.

### The two modes

The default is the improved mode: the original with three errors corrected. `--exact` turns
the three corrections off at once and gives susieR and the R pipeline bit for bit; everything
in "the same numbers" above is about `--exact`. Each correction has its own switch.

* **Coverage of a credible set** (`--own-coverage true|false`). In susieR up to 0.14.2,
  `susie_get_cs()` drops the sets that fail the purity filter but takes the reported coverage
  from the unfiltered list, so a set kept after a dropped one is given a coverage that is not
  its own. The improved mode reports each set's own value and says so in the log when a value
  changed. Membership, PIPs and purity are the same in both modes.
* **Matching a row to the panel** (`--allele-match exact|first`). Where the panel has two
  variants at one position with the same two alleles the other way round (an insertion and a
  deletion, common in the 1000 Genomes 30x panel), the improved mode gives the row to the one
  with its REF and ALT, and a panel variant that two different rows claim is left out and
  counted in the region's `message`. A pipeline that joins on the unordered allele pair takes
  the first of the two and drops the region on a clash; `first` does that.
* **Reading decimal numbers** (`--number-parsing exact|fread`). R does not always return the
  double nearest to a decimal string: `read.table`, `as.numeric` and `data.table::fread` are
  one unit in the last place off for a few values in 10,000. The improved mode parses exactly;
  `fread` reads as R does. It applies to the text inputs of `fit` and to `finemap`. Numbers
  handed over in binary (`--z-bin`, and everything `susie_fast_rss()` passes from R) are not
  parsed and are the same in both modes.

The long form, with an example on the bundled data, is in
[`SUSIE_NOTES.md`](SUSIE_NOTES.md); how often each correction changed a result is in
[`VALIDATION.md`](VALIDATION.md#the-two-modes-compared).

## How it is fast without changing the result

* The LD matrix is computed from bit-packed genotypes with population counts (AVX-512 where
  the CPU has it, chosen at run time) and stays in single precision, as plink2 writes it.
* `X'X` is never materialised; the product `X'X b` is computed once per effect and iteration
  instead of three times, in the summation order of R's reference BLAS; effects with zero prior
  variance cost nothing; the product for the ELBO shares a pass over the matrix with the next
  effect.
* R's long-double sums are done in x87 extended precision, so they round the way R's do.
* In batch mode, regions that cover the same variants (one gene in many tissues) share one LD
  matrix.
* Regions run in parallel threads; tabix-indexed tables are read without spawning `tabix`.

## Limitations

* One binary is released, for Linux x86-64, the reference platform. Linux arm64, macOS and
  Windows build from source; there the long-double sums are done in software. The results
  there were identical to the reference when last run on such machines, for version 2.2.0; the
  current code is only compiled for them, which is weaker than running the tests
  ([`docs/VALIDATION.md`](VALIDATION.md#other-platforms)).
* Reference panels as PLINK1 binary filesets, autosomes only.
* A region needs about 4 bytes x (its variants)² of memory while it is worked on, plus about
  10 bits per variant and panel sample. The batch command schedules regions so that this
  estimate stays within a budget (`--max-memory`, by default 60 % of what the job has).
  The budget is an estimate and not a hard cap. In the largest test (11,842 genes of three
  GTEx tissues at 2 Mb, MHC included, on 4 threads) the peak was 10.3 GB against a budget of
  8.3 GB on a machine with 15.6 GB.

## Reproducing the validation

All of the data are public. [`validation/`](../validation) holds the
scripts: download 1000 Genomes (30x, GRCh38), GTEx v8 summary statistics from the eQTL
Catalogue and four GWAS from the GWAS Catalog, build the panel, pick regions, run stock susieR
and plink2, and compare. See [`docs/VALIDATION.md`](VALIDATION.md).
