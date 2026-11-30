# Using susie_fast (notes for AI agents and scripts)

`susie_fast` is one command-line binary. It runs SuSiE fine-mapping from summary statistics
(`susieR::susie_rss()`) and returns the numbers susieR returns. Use it when many regions have to
be fine-mapped; for a handful, plain susieR is fine.

## Get it

```bash
curl -L -o susie_fast https://github.com/fast-genetics/susie_fast/releases/latest/download/susie_fast-x86_64-linux
chmod +x susie_fast && ./susie_fast selftest     # Linux x86-64, glibc 2.17 or newer, nothing else needed
```

Container: `apptainer pull docker://ghcr.io/fast-genetics/susie_fast:latest` (or `docker run ghcr.io/fast-genetics/susie_fast:latest`).

## Pick the command

| you have | command |
|---|---|
| many regions, summary statistics in a tabix-indexed table, a PLINK reference panel | `susie_fast finemap` |
| one region: z-scores (or beta and se) and an LD matrix already on disk | `susie_fast fit` |
| a PLINK panel and a list of variants, and you want the LD matrix | `susie_fast ld` |

Every command prints its options with `--help`. Nothing is read from stdin, nothing is
interactive, and there is no config file. An option given twice is an error. On/off options
(`--all-variants`, `--refine`, ...) are on when given alone or with `true`, off with `false`.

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
* Writes `PREFIX.summary.json` (converged, niter, ELBO, ...), `PREFIX.variants.tsv` (PIP per
  variant) and `PREFIX.cs.tsv`. `--full` adds the alpha, mu, mu2 and lbf_variable matrices.
* Exit status 3 means susieR itself would have stopped with an error on this input; the message
  is susieR's and is also in `PREFIX.summary.json`.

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
release is reproduced.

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
* **Reproducing an existing R pipeline to the last bit.** Add `--allele-match first
  --number-parsing fread` to `finemap`: a pipeline that joins on the unordered pair of alleles
  takes the first panel variant, and `data.table::fread` does not always return the double
  nearest to a decimal string (susie_fast parses exactly by default).
* **`coverage` of a credible set.** susieR up to 0.14.2 can report another set's coverage
  for a set kept after one that failed the purity filter; susie_fast copies this. Membership,
  PIPs and purity are not affected. `--own-coverage` reports each set's own value.

## Do not

* Do not pass a VCF or PGEN panel; convert it with `plink2 --make-bed` first.
* Do not expect individual-level `susie()`; only `susie_rss()` is reproduced.
* Do not sort or subset the variants of `fit` inputs separately for the table and the matrix.
* Do not expect chromosome X to work.
* Do not use `--n-purity` below 2 or `--threads 0`; both are refused.

## What must never be written here

This repository is public, or will be made public with its whole history at once: every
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

## Where the work is tracked

* The organisation's board is https://github.com/orgs/fast-genetics/projects/1.
* Every issue of the organisation is filed in one repository,
  [fast-genetics/skills](https://github.com/fast-genetics/skills/issues), whatever tool it is
  about, and is added to the board automatically. Do not file issues in the tool
  repositories or in `.github`.
* Labels: the tool (`cojo_fast`, `susie_fast`, `skills`, `org`), `new-tool`, and what an issue
  waits for (`decision`, `needs-owner`, `needs-cluster`).
* Before starting work, read the open issues; when work is done, tick its boxes or close the
  issue and name the commit. A project board cannot be read through a repository's API, so
  an agent without access to it reads the issue list instead, which holds the same items:
  `gh api "repos/fast-genetics/skills/issues?state=open&per_page=100"`.
* The rules for contributions are in
  [CONTRIBUTING.md](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md), the
  method for making a tool in the
  [`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md).
