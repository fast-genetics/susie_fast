<h1 align="center">susie_fast</h1>

<p align="center"><b>SuSiE fine-mapping from summary statistics.<br>The numbers of <code>susieR::susie_rss()</code>, bit for bit, in 24× less CPU time.</b></p>

<p align="center">
  <a href="https://github.com/fast-genetics/susie_fast/releases/latest"><img alt="release" src="https://img.shields.io/github/v/release/fast-genetics/susie_fast?color=2a78d6"></a>
  <a href="LICENSE"><img alt="license" src="https://img.shields.io/badge/license-GPL--3.0-2a78d6"></a>
  <a href="#install"><img alt="platform" src="https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-59636e"></a>
  <a href="docs/VALIDATION.md"><img alt="validated" src="https://img.shields.io/badge/validated-2%2C460%20regions%20identical-1baf7a"></a>
</p>

| 24× | 0 of 2,460 | 1 file |
|:---:|:---:|:---:|
| less CPU time than `susie_rss()` for the model fit | regions differ from susieR 0.14.2 | no dependencies; Linux, macOS, Windows |

susie_fast is a rewrite of susieR's summary-statistics fit in Rust, together with the work
around it: reading the summary statistics, matching them to a reference panel and computing
the LD matrix. It does not change the method. It repeats susieR's arithmetic step for step,
so the output is the same.

For a handful of regions, use susieR. This tool is for thousands and more.

It covers `susie_rss()` and the LD matrix, not all of susieR: [what is here and what is not](AGENTS.md#what-of-the-original-is-here-and-what-is-not).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/speedup-dark.svg">
  <img alt="susie_fast needs 24 times less CPU time than susieR for the model fit and 15 times less than a typical pipeline for a whole run" src="docs/img/speedup-light.svg" width="760">
</picture>

<sub><b>Model fit</b> is the comparison with susieR itself: <code>susie_rss()</code> against <code>susie_fast fit</code> on the same LD matrix, 92 regions. <b>Whole pipeline</b> is everything from the summary statistics to the credible sets for 800 GWAS loci and 1,599 eQTL genes. susieR does not read summary statistics or compute LD, so users build that part themselves; the comparison here is a common way to do it (tabix, <code>data.table::fread</code>, plink2 and susieR in one R script) against one <code>susie_fast finemap</code> command. Public data, one thread for both, one 4-core machine. Times are CPU time (user plus system); wall time and memory are in <a href="docs/BENCHMARKS.md">docs/BENCHMARKS.md</a>.</sub>

## Install

```bash
curl -L -o susie_fast https://github.com/fast-genetics/susie_fast/releases/latest/download/susie_fast-x86_64-linux
chmod +x susie_fast && ./susie_fast selftest
```

One file, nothing else to install. That is the Linux binary for Intel or AMD processors
(x86-64, glibc 2.17 or newer), the reference platform: its exact mode is bit-identical to
susieR on the same machine. On other systems build it from source, which needs a Rust
toolchain and a minute:

```bash
git clone https://github.com/fast-genetics/susie_fast && cd susie_fast
cargo build --release && target/release/susie_fast selftest
```

| System | Results |
|---|---|
| Linux, arm64 | identical to the reference for version 2.2.0 (run on 2 December 2026) |
| macOS on Apple silicon | identical to the reference for version 2.2.0 (run on 2 December 2026) |
| Windows, x86-64 | identical to the reference for version 2.2.0 (run on 2 December 2026) |

"Identical" is every number of the 1,408 bundled fits, the LD matrix and the tables of the
batch example, as run on a machine of each kind for version 2.2.0, the last version built and
tested there. Since 2.2.1 no workflow runs on these systems: a release is tested on Linux
x86-64, the code is only compiled for the other three targets, and the routines the numbers
rest on are tested on all four platforms in
[fast_core](https://github.com/fast-genetics/fast_core). For the current code, identical
results are expected there and have not been measured, which is weaker than running the tests
([docs/VALIDATION.md](docs/VALIDATION.md#other-platforms)). R takes `exp`, `log` and `pow`
from the maths library of the operating system, so susieR itself gives other last digits on
macOS and Windows than on Linux. susie_fast carries the three functions of the reference
platform, and the runs of 2.2.0 gave the same numbers on all four platforms
([docs/VALIDATION.md](docs/VALIDATION.md#what-depends-on-the-machine)). `susie_fast selftest`
checks a build on your machine. Releases up to 2.2.0 also hold binaries for Linux ARM, macOS
and Windows.

Containers. Docker: `docker run --rm ghcr.io/fast-genetics/susie_fast:latest --help`.
Apptainer / Singularity: `susie_fast-X.Y.Z-x86_64.sif` on the release page, built from
source with tabix inside; `apptainer run susie_fast-X.Y.Z-x86_64.sif --help`. The
installation of the original that everything here is compared with (R, susieR 0.14.2,
plink2, tabix) is built by the recipe in [`container/original/`](container/original).
From source: `./build.sh` (needs a Rust toolchain).

## Quick start

```bash
susie_fast finemap \
  --regions regions.tsv --sumstats gwas.tsv.gz --bfile 'panel/chr{chr}' \
  --chr-col chromosome --pos-col base_pair_location --alt-col effect_allele --ref-col other_allele \
  --beta-col beta --se-col standard_error --n-col n \
  --out results/gwas --threads 8
```

This fine-maps every region in `regions.tsv` (`region_id chr start end`) and writes one table
per region, one per credible set and one per variant. A runnable example on public data is in
[`examples/`](examples).

By default susie_fast runs with the corrections listed under
[Errors of susieR that are fixed here](#errors-that-are-fixed). `--exact` gives the results
of susieR and the stock R pipeline exactly, errors included, for reproducing an existing
analysis.

### From R

susieR users can stay in R. [`r/susie_fast.R`](r/susie_fast.R) is one file of base R with
`susie_fast_rss()`, which takes the arguments of `susie_rss()`, runs the binary and returns
an object with the fields of a susieR fit (with `exact = TRUE`, every bit as susieR computes
it):

```r
source("r/susie_fast.R")                        # needs the susie_fast binary on the PATH
fit <- susie_fast_rss(z = z, R = R, n = n)      # instead of susieR::susie_rss(z = z, R = R, n = n)
fit$pip; fit$sets$cs
```

For many regions, call `finemap` once instead of looping in R (`system2("susie_fast",
c("finemap", ...))` and read the three tables): it also reads the summary statistics and
computes the LD matrices.

## Is it really the same?

| What was compared with susieR 0.14.2 and plink2 | How much | Different |
|---|---:|---:|
| Whole runs from summary statistics, against the same steps done in R: variants, PIPs, credible sets | 2,368 regions, 4.3 million PIPs | **0** |
| Single fits: growing regions, many effects, `refine`, the MHC, APOE, synthetic data | 92 regions | **0** |
| LD matrices against `plink2 --r-unphased` | 97 regions | **0** |
| Small synthetic regions under 44 settings of `susie_rss()`, susieR 0.12.35 and 0.14.2 (the bundled tests) | 1,408 fits | **0** |

The comparison is of the exact mode (`--exact`). "Same" means bit-identical to R with its
reference BLAS on the same machine. Details in [`docs/VALIDATION.md`](docs/VALIDATION.md).

Everything is public data (1000 Genomes 30x, GTEx v8 from the eQTL Catalogue, four GWAS from
the GWAS Catalog) and can be repeated by anyone with the scripts in
[`validation/`](validation).

<a name="errors-that-are-fixed"></a>
<details>
<summary><b>Errors of susieR that are fixed here</b></summary>

The default mode corrects three errors. `--exact` turns all three off, and each has its own
switch. Counts are from 800 loci of four GWAS and 1,800 GTEx gene-tissue pairs, all public,
each run in both modes. Source lines and examples: [docs/SUSIE_NOTES.md](docs/SUSIE_NOTES.md).

**A row of summary statistics matched to the wrong panel variant** (`--allele-match`). The
usual R join matches on position and the unordered pair of alleles. Where the panel has an
insertion and its mirror deletion at one position, the join takes the first, so a deletion's
z-score can go to the insertion with its sign turned round. susie_fast matches on REF and
ALT. This is the correction that changes results: a credible set differs in 38 of 769 GWAS
loci and in 7 of 1,800 eQTL regions, and 31 GWAS loci that the R pipeline does not fit at all
(two rows claim one panel variant) are fitted.

**The coverage of a credible set can be another set's** (`--own-coverage`). susieR up to
0.14.2 orders the coverage values with the wrong index after sets are dropped for purity.
susie_fast reports each set's own coverage. 129 of 2,748 GWAS sets and 38 of 2,343 eQTL sets
get another value, by up to 0.05. PIPs and the members of the sets do not change.

**Decimal numbers read one bit off** (`--number-parsing`). R's readers (`read.table`,
`fread`) return, for a few values in 10,000, the double next to the nearest one. susie_fast
reads the nearest. PIPs move in about one region in eight, by 1.1e-7 at most; no credible set
changed.

The default mode has no speed-up that leaves susieR's path of operations: apart from these
three corrections it computes what the exact mode computes. `--exact` turns all of this off.

</details>

<details>
<summary><b>Commands and options</b></summary>

| Command | Does |
|---|---|
| `finemap` | many regions: read, match to the panel, LD, fit, credible sets |
| `fit` | one region with z-scores and an LD matrix you already have |
| `ld` | the LD matrix alone, as `plink2 --r-unphased square bin4 ref-based` writes it |

Model options keep `susie_rss()`'s names and defaults: `--L`, `--coverage`, `--min-abs-corr`,
`--n-purity`, `--estimate-residual-variance`, `--estimate-prior-method optim|EM|simple`,
`--null-weight`, `--refine`, `--max-iter`, `--tol` and more. `--susier-version 0.12.35`
reproduces the older release. Everything is in [AGENTS.md](AGENTS.md) and
`susie_fast <command> --help`.

</details>

<details>
<summary><b>How it was validated</b></summary>

All on public data, on one machine. 92 single regions and 2,368 regions in whole runs (GWAS
loci and eQTL genes of three tissues) were each fitted by stock susieR 0.14.2 and by
`susie_fast --exact`. Every PIP was bit-identical, every credible set the same, and every LD
matrix byte-identical to plink2's. The options of `susie_rss()` and the older release 0.12.35
are covered by 1,408 stored fits of small synthetic regions in the test suite. The default
mode was then compared with the exact mode on 2,600 regions, correction by correction. Full
report: [docs/VALIDATION.md](docs/VALIDATION.md).

These runs were made with version 2.0.0. Since version 2.2.1 the runtime under the fit (the
maths functions, R's sums and generator, the LD matrix, the tabix reader) comes from the
shared library [fast_core](https://github.com/fast-genetics/fast_core); for that step every
replaced routine was compared with the library's, the 1,408 stored fits pass, and versions
2.2.0 and 2.2.1 wrote identical tables for 63 GWAS loci
([docs/VALIDATION.md](docs/VALIDATION.md#the-move-to-fast_core)).

Behaviour of susieR that looks odd but is intended is reproduced in both modes: the purity
of a credible set with more than 100 variants is computed on a random sample (R's generator
is ported, so `--seed` gives what `set.seed()` gives), and a fit that reaches `max_iter` is
returned unconverged.

</details>

<details>
<summary><b>Time and memory as the problem grows</b></summary>

One 4-core virtual machine, one thread for both programs, CPU time (user plus system) of the
whole process; wall time is beside it in the tables.
Stock is susieR 0.14.2 in R 4.5.3 with its reference BLAS; in the whole runs it is tabix, fread,
plink2 and susieR in one R session. All tables: [docs/BENCHMARKS.md](docs/BENCHMARKS.md).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/bench_fit_time-dark.svg">
  <img alt="CPU time of one fit by number of variants: stock susieR 643 seconds at 12,097 variants, susie_fast 7.4 seconds" src="docs/img/bench_fit_time-light.svg" width="760">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/bench_fit_memory-dark.svg">
  <img alt="Peak memory of one fit by number of variants, stock susieR against susie_fast" src="docs/img/bench_fit_memory-light.svg" width="760">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/bench_batch_gwas_time-dark.svg">
  <img alt="Time of a whole run by number of GWAS loci: 800 loci take 12,969 CPU seconds with the stock pipeline and 780 with susie_fast" src="docs/img/bench_batch_gwas_time-light.svg" width="760">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/bench_batch_time-dark.svg">
  <img alt="Time of a whole run by number of genes: 1,000 genes take 2,503 CPU seconds with the stock pipeline and 192 with susie_fast" src="docs/img/bench_batch_time-light.svg" width="760">
</picture>

| Hard case (CPU time) | Variants | Stock susieR | susie_fast | From R (`susie_fast_rss`) |
|---|---:|---:|---:|---:|
| LDL cholesterol at SORT1, 4 Mb | 12,097 | 643 s, 11.5 GB | 7.4 s, 1.2 GB | 18 s |
| LDL cholesterol in the MHC, 2 Mb | 20,039 | out of memory (12 GB) | 14 s, 3.1 GB | - |
| LDL cholesterol at APOE, 1 Mb (does not converge in 100 iterations) | 3,755 | 66 s | 1.1 s | 2.4 s |
| Coronary artery disease at 9p21, 400 kb, `refine = TRUE` | 1,018 | 209 s | 13 s | 13 s |
| 80 causal variants, `L = 90` (synthetic) | 4,000 | 484 s | 48 s | 49 s |
| 800 GWAS loci, from summary statistics | 1.5 million in all | 3.6 h, 15 GB | 13 min, 3.3 GB | - |

**Where the original is good enough.** One ordinary locus (2,000 variants) takes susieR 26
seconds. For a handful of loci of that size there is nothing to gain. The original stops
being practical at about 10,000 variants in a region (ten minutes and most of 16 GB), with
many effects (`L` above 30), and with thousands of regions.

</details>

<details>
<summary><b>How it is fast without changing the result</b></summary>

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

</details>

<details>
<summary><b>Limitations</b></summary>

* In scope is fine-mapping from summary statistics from start to end: reading the summary
  statistics, matching them to the panel, the LD matrix (`ld`), the fit of `susie_rss()`
  with its options (`fit`), and all of it for many regions in one call (`finemap`).
* Out of scope, with the reason: `susie()` on individual-level data (another code path of
  susieR, with an answer key of its own to build); the plotting functions (presentation);
  the development version 2.0.0 of susieR (an unreleased rewrite; a released version can be
  added beside the two that are covered); panels that are not PLINK1 binary filesets, and
  the sex chromosomes (other readers and other dosage rules, each with cases of its own).
  Each can be proposed as an addition.
* Random numbers: susieR draws them in one place, the purity of a credible set with more
  than 100 variants. Both modes draw exactly as R does after `set.seed(seed)`, once per
  region, so the result is the same for the same seed and does not depend on the threads
  or on the order of the regions.
* A region needs about 4 bytes x (its variants)² of memory while it is worked on, plus about
  10 bits per variant and panel sample. The batch command schedules regions so that this
  estimate stays within a budget (`--max-memory`, by default 60 % of what the job has).
  The budget is an estimate and not a hard cap. In the largest test (11,842 genes of three
  GTEx tissues at 2 Mb, MHC included, on 4 threads) the peak was 10.3 GB against a budget of
  8.3 GB on a machine with 15.6 GB.

</details>

## Upstream and licence

| | |
|---|---|
| Original | [susieR](https://github.com/stephenslab/susieR) 0.14.2 and 0.12.35, by Gao Wang, Peter Carbonetto, Yuxin Zou, Kaiqian Zhang and Matthew Stephens |
| Licence of the original | BSD 3-clause |
| What was ported | `src/susie.rs` follows the summary-statistics code path of susieR (`susie_rss()`), operation for operation |
| Other code followed | R (GPL-2.0 or later): Brent's minimiser, the seeding of `set.seed()`, `sample()` and the Mersenne Twister. PLINK 2 (GPL-3.0 or later): the unphased correlation of `--r-unphased`. Notices in [THIRD_PARTY.md](THIRD_PARTY.md) |
| Licence of susie_fast | GPL-3.0-or-later |

## More

- [AGENTS.md](AGENTS.md): every command and option, compact, for people, scripts and AI agents, and how to work on this repository
- [docs/VALIDATION.md](docs/VALIDATION.md): how it was tested, and how to repeat it
- [docs/BENCHMARKS.md](docs/BENCHMARKS.md): time and memory on public data, region by region
- [docs/SUSIE_NOTES.md](docs/SUSIE_NOTES.md): the errors of susieR and of the R pipeline that are corrected, with examples
- [docs/DETAILS.md](docs/DETAILS.md): all timings, every way of calling it, what "the same numbers" means exactly, and the two modes
- [CONTRIBUTING.md](CONTRIBUTING.md): how to report a result that differs from the original, and how to contribute

Written by Claude (Anthropic's AI model) under the direction of nickhir.

## How to cite

SuSiE is the work of Gao Wang, Abhishek Sarkar, Peter Carbonetto, Yuxin Zou and Matthew
Stephens. Please cite their papers:

* Wang G, Sarkar A, Carbonetto P, Stephens M (2020). [A simple new approach to variable
  selection in regression, with application to genetic fine mapping](https://doi.org/10.1111/rssb.12388).
  *JRSS B* 82:1273-1300.
* Zou Y, Carbonetto P, Wang G, Stephens M (2022). [Fine-mapping from summary data with the
  "Sum of Single Effects" model](https://doi.org/10.1371/journal.pgen.1010299). *PLoS Genetics*
  18:e1010299.

If susie_fast computed the LD matrices from a panel, it did so as `plink2 --r-unphased` does;
then cite PLINK 2 too:

* Chang CC, Chow CC, Tellier LCAM, Vattikuti S, Purcell SM, Lee JJ (2015). [Second-generation
  PLINK: rising to the challenge of larger and richer datasets](https://doi.org/10.1186/s13742-015-0047-8).
  *GigaScience* 4:7.

In your methods, also say that you used susie_fast, which version, and whether you ran it
with `--exact`. A sentence to copy; change the version to the one you ran
(`susie_fast --version`), and the susieR version to 0.12.35 if you used
`--susier-version 0.12.35`.

**With `--exact`:**

> Fine-mapping was performed with SuSiE ([Wang et al., 2020](https://doi.org/10.1111/rssb.12388); [Zou et al., 2022](https://doi.org/10.1371/journal.pgen.1010299)) using susie_fast v2.2.1, a reimplementation of `susieR::susie_rss()` that, run with `--exact` as here, reproduces the results of susieR 0.14.2 exactly.

**Without `--exact` (the default mode):**

> Fine-mapping was performed with SuSiE ([Wang et al., 2020](https://doi.org/10.1111/rssb.12388); [Zou et al., 2022](https://doi.org/10.1371/journal.pgen.1010299)) using susie_fast v2.2.1, a reimplementation of `susieR::susie_rss()` that, in the default mode used here, gives the results of susieR 0.14.2 apart from three documented corrections: summary statistics are matched to panel variants on both alleles, each credible set reports its own coverage, and decimal numbers are read exactly.
