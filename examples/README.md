# Example: the SORT1 locus

A 400 kb window around *SORT1* on chromosome 1 (GRCh38), small enough to ship with the
repository and made only of public data:

| file in `data/` | what | source |
|---|---|---|
| `kg38_eur_sort1` (PLINK fileset) | 633 European samples, 1,489 variants | 1000 Genomes Project, 30x, GRCh38 |
| `gtex_liver_sort1.tsv.gz` | liver eQTL statistics for *SORT1*, *CELSR2* and *PSRC1* | GTEx v8 through the eQTL Catalogue (dataset QTD000266) |
| `ldl_gwas_sort1.tsv.gz` | LDL cholesterol GWAS | Graham et al. 2021, GWAS Catalog GCST90239658 |
| `regions_gtex.tsv`, `regions_gwas.tsv` | the regions to fine-map | |

Both tables are bgzip-compressed and tabix-indexed, as `finemap` needs. Run everything from this
directory, with `susie_fast` on your PATH (or `../bin/susie_fast`).

## 1. Three eQTLs in one call

The regions file names the gene of each region in its `phenotype` column; the table's gene
column is `molecular_trait_id`. The sample size is half the allele number (`an`).

```bash
mkdir -p out
susie_fast finemap \
  --regions data/regions_gtex.tsv \
  --sumstats data/gtex_liver_sort1.tsv.gz \
  --bfile data/kg38_eur_sort1 \
  --chr-col chromosome --pos-col position --ref-col ref --alt-col alt \
  --n-col an --n-scale 0.5 --phenotype-col molecular_trait_id --id-col rsid \
  --all-variants --out out/gtex_liver
```

`out/gtex_liver.cs.tsv` has one row per credible set. All three genes share a two-variant set
led by rs12740374, the variant shown experimentally to drive this locus (Musunuru et al. 2010):

```
region_id     cs  size  coverage  min_abs_corr  top_id      top_pip
SORT1_liver   L1  2     0.979     0.997         rs12740374  0.912
SORT1_liver   L2  31    0.952     0.687         rs604349    0.753
CELSR2_liver  L1  2     0.984     0.997         rs12740374  0.602
PSRC1_liver   L1  2     0.952     0.997         rs12740374  0.813
```

The three regions cover the same variants, so the LD matrix is computed once and shared.

## 2. A GWAS locus, and what a poor LD match looks like

```bash
susie_fast finemap \
  --regions data/regions_gwas.tsv \
  --sumstats data/ldl_gwas_sort1.tsv.gz \
  --bfile data/kg38_eur_sort1 \
  --chr-col chromosome --pos-col base_pair_location \
  --alt-col effect_allele --ref-col other_allele \
  --beta-col beta --se-col standard_error --n-col n --id-col rsid \
  --out out/ldl
```

`out/ldl.regions.tsv` reports `converged = FALSE`: with 1.2 million GWAS samples and z-scores
near 90, a panel of 525 founders is too small and too different to describe the LD of the study,
and SuSiE's iterations do not settle. The lead variant is still rs12740374, but the other
"credible sets" of this run should not be trusted. This is susieR's behaviour, reproduced; the
remedy is a larger, better matched panel, not a different program.

## 3. The pieces separately, and a check against susieR

```bash
# the LD matrix of the variants that were used for SORT1, as plink2 would write it
zcat out/gtex_liver.variants.tsv.gz | awk -F'\t' '$1 == "SORT1_liver" {print $4}' > out/sort1.ids
susie_fast ld --bfile data/kg38_eur_sort1 --variants out/sort1.ids --out out/sort1

Rscript compare_with_susieR.R      # needs R with susieR 0.14.2
```

The script fits the same region with stock `susieR::susie_rss()` and prints the largest
difference in PIP: 0 with R on its reference BLAS, around 1e-9 with an optimised BLAS.

`expected/` holds the tables these commands produced on the machine the tool was validated on.
