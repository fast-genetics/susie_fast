# susie_fast

SuSiE fine-mapping from summary statistics, with the numbers `susieR::susie_rss()` gives, for
when there are a great many regions to fine-map.

`susie_fast` is a rewrite in Rust of the summary-statistics code path of
[susieR](https://github.com/stephenslab/susieR) (Wang et al. 2020, Zou et al. 2022) together
with everything around it in a fine-mapping run: reading the summary-statistic window, matching
it to a reference panel, computing the LD matrix (as `plink2 --r-unphased` does) and extracting
credible sets. It does not change the method. It repeats susieR's arithmetic operation for
operation, so the output is the same, and it needs 13 to 17 times less CPU time.

The code was written by Claude (Anthropic's AI model) for and under the direction of nickhir,
and validated against stock susieR and plink2 on 39,768 regions under up to 44
configurations of `susie_rss()` and both released susieR versions, 1,878,306 fits in all, every
one of them bit-identical (see [Validation](#validation)).

For a handful of regions, use susieR. This tool is for hundreds of thousands.

## What you get

| | stock (plink2 + susieR) | susie_fast |
|---|---|---|
| CPU time of the fits of the validation (1,878,306 fits, 44 configurations) | 3,039 h | 232 h |
| CPU time of the LD matrices of the validation (39,768 regions) | 24.1 h (plink2) | 1.1 h |
| A production run of 491,682 loci (reading, LD, fit, credible sets) | 647 h | 38 h |
| Every GTEx v8 gene-tissue pair with a credible set in the eQTL Catalogue (162,002 regions, 1000 Genomes panel), one 16-core node | not run | 6.9 h wall, 89 CPU-hours |
| Numbers | | bit-identical to susieR 0.14.2 or 0.12.35 with R's reference BLAS |

## Install

Linux on x86-64 (Intel or AMD). One file, nothing else to install:

```bash
curl -L -o susie_fast https://github.com/fast-genetics/susie_fast/releases/latest/download/susie_fast-x86_64-linux
chmod +x susie_fast
./susie_fast selftest
```

It runs on any Linux with glibc 2.17 or newer. It takes `exp`, `log` and `pow` from the
system's C library, as R does, which is what makes its numbers equal susieR's on the same machine.

As a container (Apptainer / Singularity or Docker):

```bash
apptainer pull docker://ghcr.io/fast-genetics/susie_fast:latest     # writes susie_fast_latest.sif
apptainer run susie_fast_latest.sif finemap --help
docker run --rm ghcr.io/fast-genetics/susie_fast:latest finemap --help
```

Inside the container the container's C library is used, so its numbers equal those of
susieR run in the same container.

From source (needs a Rust toolchain, https://rustup.rs):

```bash
git clone https://github.com/fast-genetics/susie_fast && cd susie_fast
./build.sh            # needs a Rust toolchain (https://rustup.rs); writes bin/susie_fast
bin/susie_fast selftest
```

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

A complete, runnable example on public data is in [`examples/`](examples).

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
`susie_fast <command> --help` lists everything; [AGENTS.md](AGENTS.md) is a compact usage guide
for scripts and AI agents. Two more commands exist for checking an installation:
`susie_fast selftest` and `susie_fast window table.gz chr:start-end` (the lines the built-in
tabix reader returns).

## Validation

Every claim below was measured with the final binary of this repository; the details, the
datasets and the scripts are in [`docs/VALIDATION.md`](docs/VALIDATION.md).

* **Fits, bit for bit.** 39,768 regions from seven datasets (GTEx v8 eQTL of 49 tissues from
  the eQTL Catalogue with a matching and a mismatched 1000 Genomes panel, four GWAS from the
  GWAS Catalog, and loci of a production run with the INTERVAL panel), each fitted by stock
  susieR 0.12.35 and 0.14.2 under up to 44 configurations of `susie_rss()` (`L`, coverage,
  purity, residual variance, the three prior-variance methods, z or beta and se, with and
  without `n` and `var_y`, prior weights, null weight, `refine`, iteration limits and
  combinations). 1,878,306 fits compared: 1,878,306 identical, 0 different. Where stock susieR stopped
  with an error, susie_fast stopped with the same message.
* **LD, byte for byte.** The LD matrix of every one of the 39,768 fitted regions is the file
  plink2 writes.
* **The batch command, end to end.** `susie_fast finemap` reads, matches, orients and fits by
  itself. On the 31,300 fitted public regions it used the same variants, z, `n`, credible sets
  and iterations as the stock pipeline, with PIPs identical, for both susieR versions.
* **A real production run.** All 491,682 loci of a fine-mapping run made in August 2026 with
  plink2 and susieR 0.12.35 (436,696 credible sets, 14.1 million credible-set members) were
  reproduced with 0 differences.

### What "the same numbers" means, exactly

* susie_fast reproduces **susieR 0.14.2** (current CRAN release, the default) and **0.12.35**
  (`--susier-version 0.12.35`). The two differ in one formula. The development version 2.0.0 on
  GitHub is a rewrite and is not covered.
* The comparison is bit for bit: every element of `alpha`, `mu`, `mu2`, `lbf_variable`, `V`,
  `KL`, `lbf`, the ELBO of every iteration, `sigma2`, the PIPs and the credible sets with their
  purity and coverage.
* It holds against **R using its reference BLAS** (R's default when built from source, and
  CRAN's Windows and macOS builds) on the same machine. R takes `exp`, `log` and `pow` from the
  system maths library, and susie_fast calls the same library, so it follows the machine it
  runs on. Checked on RHEL 8 (glibc 2.28) and Ubuntu 22.04 (glibc 2.35).
* susieR's own numbers are not bit-reproducible across installations. Two things move its last
  digits: an optimised BLAS (OpenBLAS, MKL) instead of the reference one, and a different glibc.
  Against R with OpenBLAS, the largest PIP difference of a fit was 5e-11 in the median and
  2e-3 at most, and 27 of 10,263 fits had a different credible set. Stock susieR against
  stock susieR on two glibc versions agreed bit for bit in 3,081 of 10,530 fits (in the
  default fits the largest PIP difference was 4e-8 and the credible sets were the same). Details are in
  [`docs/VALIDATION.md`](docs/VALIDATION.md#what-depends-on-the-machine).
* The LD matrix is byte-identical to what `plink2 --r-unphased square bin4 ref-based` writes
  (plink2 v2.00a6): unphased correlation, pairwise deletion of missing calls, founders only.
  The code path is chosen from the CPU at run time (AVX-512, AVX2 or plain) and all three give
  the same bytes; `SUSIE_FAST_SIMD=1|2|3` forces one, for testing.

### Things susieR does that are reproduced on purpose

* `coverage` of a credible set can be another set's. In susieR up to 0.14.2, `susie_get_cs()`
  drops the sets that fail the purity filter but takes the reported coverage from the unfiltered
  list, so a set kept after a dropped one is given a coverage that is not its own. Membership,
  PIPs and purity are unaffected. [`docs/susieR_coverage_issue.R`](docs/susieR_coverage_issue.R)
  shows it in 20 lines; the development version of susieR indexes it correctly. Pass
  `--own-coverage` to get each set's own value.
* A summary-statistic row is matched to the panel by position and alleles. Where the panel
  has two variants at one position with the same two alleles the other way round (an insertion
  and a deletion, common in the 1000 Genomes 30x panel), the row goes to the one with its REF
  and ALT, and a panel variant that two different rows claim is left out and counted in the
  region's `message`. A pipeline that joins on the unordered allele pair takes the first of
  the two instead and drops the region on a clash; `--allele-match first` does that, and it is
  the mode in which the batch command was compared with the R pipeline.
* Text is read as R reads it only if you ask. `data.table::fread` does not always return the
  double nearest to a decimal string. susie_fast parses exactly by default;
  `--number-parsing fread` reproduces fread, which matters only for reproducing an existing R
  pipeline to the last bit.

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

* x86-64 Linux only. The exact long-double arithmetic is x87; there is no ARM version.
* Reference panels as PLINK1 binary filesets, autosomes only.
* A region needs about 4 bytes x (its variants)² of memory while it is worked on, plus about
  10 bits per variant and panel sample. The batch command schedules regions so that this
  estimate stays within a budget (`--max-memory`, by default 60 % of what the job has).
  The budget is an estimate and not a hard cap. In the largest test (the 9,630 gene-tissue
  pairs of chromosome 6, MHC included, on 16 threads) the peak was 35.3 GB against a budget
  of 33.9 GB in a job with 56.5 GB. On the other 21 chromosomes it stayed below 22 GB.

## Reproducing the validation

Everything except the INTERVAL reference panel is public. [`validation/`](validation) holds the
scripts: download 1000 Genomes (30x, GRCh38), GTEx v8 summary statistics from the eQTL
Catalogue and four GWAS from the GWAS Catalog, build the panel, pick regions, run stock susieR
and plink2, and compare. See [`docs/VALIDATION.md`](docs/VALIDATION.md).

## Licence and credit

GPL-3.0-or-later. The algorithm is SuSiE by Gao Wang, Abhishek Sarkar, Peter Carbonetto, Yuxin
Zou and Matthew Stephens; please cite their papers, not this repository, for the method:

* Wang G, Sarkar A, Carbonetto P, Stephens M (2020). A simple new approach to variable selection
  in regression, with application to genetic fine mapping. *JRSS B* 82:1273-1300.
* Zou Y, Carbonetto P, Wang G, Stephens M (2022). Fine-mapping from summary data with the "Sum
  of Single Effects" model. *PLoS Genetics* 18:e1010299.

Parts of the code are ports of routines of R (Brent's minimiser, the Mersenne Twister seeding and
`sample()`), which are GPL; the LD computation follows PLINK 2 (Chang et al. 2015). The notices
of susieR, R and PLINK are in [THIRD_PARTY.md](THIRD_PARTY.md).
