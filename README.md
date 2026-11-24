<h1 align="center">susie_fast</h1>

<p align="center"><b>SuSiE fine-mapping from summary statistics.<br>The numbers of <code>susieR::susie_rss()</code>, bit for bit, at 13× less CPU time.</b></p>

<p align="center">
  <a href="https://github.com/fast-genetics/susie_fast/releases/latest"><img alt="release" src="https://img.shields.io/github/v/release/fast-genetics/susie_fast?color=2a78d6"></a>
  <a href="LICENSE"><img alt="license" src="https://img.shields.io/badge/license-GPL--3.0-2a78d6"></a>
  <a href="#install"><img alt="platform" src="https://img.shields.io/badge/platform-Linux%20x86--64-59636e"></a>
  <a href="docs/VALIDATION.md"><img alt="validated" src="https://img.shields.io/badge/validated-1%2C878%2C306%20fits%20identical-1baf7a"></a>
</p>

| 13× | 0 of 1,878,306 | 1 file |
|:---:|:---:|:---:|
| less CPU time for the fits | fits differ from stock susieR | no dependencies, Linux x86-64 |

susie_fast is a rewrite of susieR's summary-statistics fit in Rust, together with the work
around it: reading the summary statistics, matching them to a reference panel and computing
the LD matrix. It does not change the method. It repeats susieR's arithmetic step for step,
so the output is the same.

For a handful of regions, use susieR. This tool is for hundreds of thousands.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/speedup-dark.svg">
  <img alt="susie_fast needs 13 times less CPU time for the model fit, 22 times less for the LD calculation and 17 times less for a full run" src="docs/img/speedup-light.svg" width="760">
</picture>

<sub>Fine-mapping a region takes two expensive steps. <b>LD calculation</b> computes the correlations between all variants of the region in a reference panel, which a stock pipeline does with plink2. <b>Model fit</b> is the SuSiE fit itself, <code>susie_rss()</code>. <b>Full run</b> is a real fine-mapping run of 491,682 loci from start to end: reading the summary statistics, LD and fit.</sub>

## Install

```bash
curl -L -o susie_fast https://github.com/fast-genetics/susie_fast/releases/latest/download/susie_fast-x86_64-linux
chmod +x susie_fast && ./susie_fast selftest
```

One file, nothing else to install. Linux on Intel or AMD (x86-64), glibc 2.17 or newer. On
other systems (a Mac, ARM) use the container, which runs the same binary:
`apptainer pull docker://ghcr.io/fast-genetics/susie_fast:latest` or
`docker run --rm ghcr.io/fast-genetics/susie_fast:latest --help`. From source: `./build.sh` (needs a
Rust toolchain).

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

## Is it really the same?

| What was compared with the original | How much | Different |
|---|---:|---:|
| `susie_rss()` fits, 44 settings, susieR 0.12.35 and 0.14.2 | 1,878,306 fits in 39,768 regions | **0** |
| LD matrices against `plink2 --r-unphased` | 39,768 regions | **0** |
| `susie_fast finemap` against the same steps done in R, public data | 31,300 regions | **0** |
| A real fine-mapping run (susieR 0.12.35 + plink2), end to end | 491,682 loci | **0** |

"Same" means bit-identical to R with its reference BLAS on the same machine. Details in
[`docs/VALIDATION.md`](docs/VALIDATION.md).

The runs on public data (1000 Genomes, GTEx v8 from the eQTL Catalogue, four GWAS from the
GWAS Catalog) can be repeated by anyone with the scripts in [`validation/`](validation). The
others use the INTERVAL reference panel, which is not public.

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

39,768 regions from GTEx v8 (49 tissues), four GWAS and a production run were fitted by stock
susieR and by susie_fast under 44 settings and both susieR versions. All 1,878,306 fits were
bit-identical (`alpha`, `mu`, `mu2`, `lbf`, ELBO, PIPs, credible sets), and every LD matrix
was byte-identical to plink2's. "Identical" means identical to R with its reference BLAS on
the same machine. Full report: [docs/VALIDATION.md](docs/VALIDATION.md).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/speedup_by_setting-dark.svg">
  <img alt="Speed-up per susie_rss setting, from 4.9 to 40 times" src="docs/img/speedup_by_setting-light.svg" width="760">
</picture>

</details>

<details>
<summary><b>Time per fit</b></summary>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/fit_time-dark.svg">
  <img alt="Median time of one fit by region size, stock susieR against susie_fast" src="docs/img/fit_time-light.svg" width="760">
</picture>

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

* x86-64 Linux only. The exact long-double arithmetic is x87; there is no ARM version.
* Reference panels as PLINK1 binary filesets, autosomes only.
* A region needs about 4 bytes x (its variants)² of memory while it is worked on, plus about
  10 bits per variant and panel sample. The batch command schedules regions so that this
  estimate stays within a budget (`--max-memory`, by default 60 % of what the job has).
  The budget is an estimate and not a hard cap. In the largest test (the 9,630 gene-tissue
  pairs of chromosome 6, MHC included, on 16 threads) the peak was 35.3 GB against a budget
  of 33.9 GB in a job with 56.5 GB. On the other 21 chromosomes it stayed below 22 GB.

</details>

## Upstream and licence

| | |
|---|---|
| Original | [susieR](https://github.com/stephenslab/susieR) 0.14.2 and 0.12.35, by Gao Wang, Peter Carbonetto, Yuxin Zou, Kaiqian Zhang and Matthew Stephens |
| Licence of the original | BSD 3-clause |
| What was ported | `src/susie.rs` follows the summary-statistics code path of susieR (`susie_rss()`), operation for operation |
| Other code followed | R (GPL-2.0 or later): Brent's minimiser, the seeding of `set.seed()`, `sample()` and the Mersenne Twister. PLINK 2 (GPL-3.0 or later): the unphased correlation of `--r-unphased`. Notices in [THIRD_PARTY.md](THIRD_PARTY.md) |
| Licence of susie_fast | GPL-3.0-or-later |

The method is SuSiE by Gao Wang, Abhishek Sarkar, Peter Carbonetto, Yuxin Zou and Matthew
Stephens; please cite their papers, not this repository:

* Wang G, Sarkar A, Carbonetto P, Stephens M (2020). A simple new approach to variable selection
  in regression, with application to genetic fine mapping. *JRSS B* 82:1273-1300.
* Zou Y, Carbonetto P, Wang G, Stephens M (2022). Fine-mapping from summary data with the "Sum
  of Single Effects" model. *PLoS Genetics* 18:e1010299.

## More

- [AGENTS.md](AGENTS.md): every command and option, compact, for people, scripts and AI agents
- [docs/VALIDATION.md](docs/VALIDATION.md): how it was tested, and how to repeat it
- [docs/DETAILS.md](docs/DETAILS.md): all timings, every way of calling it, what "the same numbers" means exactly, and what of susieR is reproduced on purpose
- Agent skill: [fast-genetics/skills](https://github.com/fast-genetics/skills)
- [Contributing](https://github.com/fast-genetics/.github/blob/main/CONTRIBUTING.md), and how to report a result that differs from the original

Written by Claude (Anthropic's AI model) under the direction of nickhir.
