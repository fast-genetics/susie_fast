# Benchmarks of susie_fast

Every number on this page was measured on one machine, on public data, and is written by
[`validation/bench/summarise_bench.R`](../validation/bench/summarise_bench.R) from the timing files of
[`validation/bench/`](../validation/bench). The charts in the README come from the same files.

* **Machine.** Virtual machine, 4 cores of an Intel Xeon Platinum 8358 (2.6 GHz), 15.6 GB of memory.
* **Where the data were, and what else ran.** Panels, summary statistics and LD matrices on a network share (CIFS). The runs were made one at a time.
* **CPU time is what is compared.** Ratios, totals and charts are in CPU time (user plus system). Wall time is beside it in the tables; on a network share it depends on the storage.
* **The original.** susieR 0.14.2 (`susie_rss()`) in R 4.5.3 with the reference BLAS and LAPACK 3.11, one thread. For whole runs: tabix, `data.table::fread`, plink2 2.0.0-b.1.4 (`--r-unphased`) and susieR in one R session. [`container/original/`](../container/original) builds this exact installation as an Apptainer image (`apptainer build susieR_original.sif container/original/susieR_original.def`, no root needed).
* **susie_fast.** Version 2.0.0, one thread unless stated. "Exact mode" is `--exact`.
* **Data.** 1000 Genomes 30x (3,202 people; 633 Europeans as the LD panel unless stated), four GWAS from the GWAS Catalog (LDL cholesterol GCST90239658, triglycerides GCST90239664, total cholesterol GCST90239676, coronary artery disease GCST90132314), GTEx v8 eQTL summary statistics of three tissues from the eQTL Catalogue (whole blood, liver, adipose), and synthetic regions made by `validation/bench/make_synthetic.R`.
* **Limits.** A single fit could use 12 GB and two hours. Whole runs had the whole machine. The runs of the original of more than an hour (3.6 h for 800 GWAS loci, 5.0 h for all four whole runs together) were measured in full, before the port-tool skill asked for such runs to be estimated from smaller cases: they are measurements, not estimates.
* **Two comparisons.** *Model fit*: `susie_rss()` against `susie_fast fit` on the same LD matrix. This is the comparison with susieR itself. *Whole pipeline*: from summary statistics to credible sets. susieR does not read summary statistics or compute LD, so there is no original for that part; the comparison is a common way to do it (the four tools above in one R script, [`stock_pipeline.R`](../validation/bench/stock_pipeline.R)) against one `susie_fast finemap` command.
* **Model fit in brief.** 92 regions: susieR 9,258 CPU s, susie_fast 378 CPU s, 24 times less (10 to 206 times per region; in wall time 9,277 s and 380 s). All 92 passed the original single-fit checks described below.
* **Whole pipeline in brief.** 800 GWAS loci, 1,000 blood genes, 300 adipose genes and 299 liver genes: the typical pipeline needs 18,000 CPU s (5.0 h), susie_fast 1,212 CPU s (20 min), 15 times less (in wall time 18,688 s and 1,337 s, 14 times). Peak memory on the 800 GWAS loci: 15 GB against 3.3 GB. Of the 2,399 regions both fit 2,368 (31 GWAS loci fail in both for a duplicated variant), and in exact mode all 4,294,769 PIPs and 4,825 credible sets are identical.

  | Step, summed over the 2,399 regions (wall time; the steps are timed inside the process) | Typical pipeline | susie_fast |
  |---|---:|---:|
  | Reading the summary statistics, matching to the panel (tabix, fread) | 1,237 s | 141 s |
  | LD matrix (plink2, and reading its output into R) | 1,818 s | 304 s |
  | Model fit (susieR) | 15,605 s | 817 s |
  | Whole process | 18,688 s | 1,337 s |

* **A run the original did not finish.** With 300 liver genes the original was killed when the machine ran out of memory (15 GB); one gene in the MHC has 17,868 variants. The table of whole runs therefore has the original at 299 liver genes and susie_fast at both 299 and 300.
* **All genes of three tissues.** susie_fast alone, 11,842 genes with a published credible set, 2 Mb windows, four threads: 2 h 4 min of wall time and 10.3 GB at the peak, in each mode.

In these historical single-fit tables, “identical” means the validator found zero PIP
difference after reading the numbers in R, matching set members and coverage equal at
15 significant digits. Missing exact output could fall back to the default. The
[revised checks](VALIDATION.md#design) require exact output and compare all bits of coverage.
The table and timings retain the original results.

Times are CPU seconds (user plus system) of the whole process (start, reading the LD matrix, fit, writing), the least of the repeats, one thread. Ratios are in CPU time; wall-clock seconds are beside them. "From R" is susie_fast called from an R session, the session included.

## One GWAS locus, growing window (LDL cholesterol at SORT1) 

| region | variants | L_or_args | iterations | sets | stock CPU s | susie_fast CPU s | ratio | from R CPU s | stock wall s | susie_fast wall s | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| size_ldl_sort1_w50000 | 168 |  | 100 | 4 | 2.54 | 0.05 | 50.8 | 0.26 | 2.6 | 0.05 | 0.27 | 0.00 | identical |
| size_ldl_sort1_w100000 | 270 |  | 100 | 6 | 2.91 | 0.08 | 36.4 | 0.3 | 2.97 | 0.09 | 0.27 | 0.00 | identical |
| size_ldl_sort1_w200000 | 516 |  | 88 | 7 | 3.84 | 0.14 | 27.4 | 0.37 | 3.87 | 0.15 | 0.27 | 0.01 | identical |
| size_ldl_sort1_w400000 | 1,088 |  | 100 | 7 | 8.68 | 0.38 | 22.8 | 0.68 | 8.75 | 0.4 | 0.35 | 0.01 | identical |
| size_ldl_sort1_w800000 | 2,229 |  | 100 | 8 | 25.8 | 1.03 | 25 | 1.62 | 26 | 1.04 | 0.65 | 0.04 | identical |
| size_ldl_sort1_w1500000 | 4,260 |  | 100 | 8 | 83.5 | 1.71 | 48.8 | 3.24 | 83.7 | 1.72 | 1.86 | 0.15 | identical |
| size_ldl_sort1_w2500000 | 7,047 |  | 100 | 8 | 216 | 3.24 | 66.5 | 6.93 | 216 | 3.27 | 4.64 | 0.39 | identical |
| size_ldl_sort1_w4000000 | 12,097 |  | 100 | 8 | 643 | 7.42 | 86.6 | 18 | 643 | 7.44 | 11.46 | 1.15 | identical |

## Three more GWAS loci (CAD 9p21, triglycerides APOA5, total cholesterol LDLR) 

| region | variants | L_or_args | iterations | sets | stock CPU s | susie_fast CPU s | ratio | from R CPU s | stock wall s | susie_fast wall s | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| size_cad_9p21_w100000 | 285 |  | 100 | 7 | 3.05 | 0.08 | 38.1 | 0.31 | 3.09 | 0.09 | 0.27 | 0.00 | identical |
| size_tg_apoa5_w100000 | 366 |  | 100 | 8 | 3.64 | 0.17 | 21.4 | 0.39 | 3.7 | 0.18 | 0.27 | 0.00 | identical |
| size_tc_ldlr_w100000 | 426 |  | 100 | 7 | 3.89 | 0.18 | 21.6 | 0.41 | 3.93 | 0.19 | 0.27 | 0.00 | identical |
| size_cad_9p21_w400000 | 1,018 |  | 100 | 7 | 8.3 | 0.43 | 19.3 | 0.71 | 8.35 | 0.44 | 0.33 | 0.01 | identical |
| size_tg_apoa5_w400000 | 1,753 |  | 100 | 9 | 17.1 | 0.7 | 24.4 | 1.16 | 17.2 | 0.72 | 0.47 | 0.03 | identical |
| size_tc_ldlr_w400000 | 1,392 |  | 100 | 8 | 13.7 | 0.75 | 18.3 | 1.09 | 13.8 | 0.76 | 0.39 | 0.02 | identical |
| size_cad_9p21_w1500000 | 4,774 |  | 100 | 8 | 123 | 8.19 | 15.1 | 10 | 124 | 8.24 | 2.18 | 0.18 | identical |
| size_tg_apoa5_w1500000 | 5,828 |  | 100 | 9 | 162 | 3.13 | 51.7 | 5.87 | 162 | 3.22 | 2.99 | 0.27 | identical |
| size_tc_ldlr_w1500000 | 4,721 |  | 100 | 10 | 111 | 7.64 | 14.5 | 9.55 | 111 | 7.68 | 2.14 | 0.18 | identical |
| size_cad_9p21_w2500000 | 8,615 |  | 100 | 9 | 404 | 28.9 | 14 | 34.4 | 404 | 29 | 6.52 | 0.58 | identical |
| size_tg_apoa5_w2500000 | 9,318 |  | 100 | 9 | 395 | 8.6 | 45.9 | 15 | 396 | 8.64 | 6.91 | 0.68 | identical |
| size_tc_ldlr_w2500000 | 7,868 |  | 100 | 10 | 286 | 19.2 | 14.9 | 23.7 | 287 | 19.2 | 5.72 | 0.49 | identical |

## eQTL, growing window (SORT1 in liver and blood) 

| region | variants | L_or_args | iterations | sets | stock CPU s | susie_fast CPU s | ratio | from R CPU s | stock wall s | susie_fast wall s | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| size_blood_sort1_w100000 | 252 |  | 4 | 0 | 1.63 | 0 | 163 | 0.22 | 1.74 | 0.03 | 0.27 | 0.00 | identical |
| size_blood_sort1_w400000 | 1,002 |  | 2 | 0 | 1.97 | 0.01 | 197 | 0.29 | 2.04 | 0.03 | 0.31 | 0.01 | identical |
| size_blood_sort1_w1000000 | 2,654 |  | 2 | 0 | 3.86 | 0.08 | 48.2 | 0.82 | 3.92 | 0.1 | 0.65 | 0.06 | identical |
| size_liver_sort1_w100000 | 246 |  | 13 | 3 | 1.79 | 0.01 | 179 | 0.22 | 1.83 | 0.01 | 0.27 | 0.00 | identical |
| size_liver_sort1_w400000 | 966 |  | 9 | 2 | 2.36 | 0.03 | 78.7 | 0.32 | 2.41 | 0.05 | 0.32 | 0.01 | identical |
| size_liver_sort1_w1000000 | 2,557 |  | 6 | 1 | 5.03 | 0.17 | 29.6 | 0.91 | 5.1 | 0.19 | 0.62 | 0.05 | identical |
| size_liver_sort1_w2000000 | 4,522 |  | 6 | 1 | 10.9 | 0.74 | 14.7 | 2.49 | 11 | 0.76 | 1.53 | 0.16 | identical |
| size_blood_sort1_w2000000 | 4,686 |  | 3 | 0 | 8.65 | 0.51 | 17 | 2.38 | 8.73 | 0.53 | 1.55 | 0.18 | identical |

## Number of single effects L 

| region | variants | L_or_args | iterations | sets | stock CPU s | susie_fast CPU s | ratio | from R CPU s | stock wall s | susie_fast wall s | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| L_ldl_sort1_L1 | 2,229 | L=1 | 2 | 1 | 2.99 | 0.03 | 99.7 | 0.62 | 3.07 | 0.05 | 0.53 | 0.04 | identical |
| L_ldl_sort1_L2 | 2,229 | L=2 | 4 | 2 | 3.17 | 0.03 | 106 | 0.64 | 3.23 | 0.07 | 0.53 | 0.04 | identical |
| L_ldl_sort1_L5 | 2,229 | L=5 | 18 | 3 | 5.68 | 0.21 | 27 | 0.8 | 5.86 | 0.23 | 0.59 | 0.04 | identical |
| L_ldl_sort1_L10 | 2,229 | L=10 | 100 | 8 | 25.5 | 0.91 | 28 | 1.51 | 25.6 | 0.93 | 0.65 | 0.04 | identical |
| L_ldl_sort1_L20 | 2,229 | L=20 | 100 | 11 | 46.2 | 1.59 | 29 | 2.16 | 46.5 | 1.63 | 0.59 | 0.04 | identical |
| L_ldl_sort1_L50 | 2,229 | L=50 | 100 | 23 | 115 | 5.67 | 20.2 | 6.03 | 115 | 5.76 | 0.63 | 0.04 | identical |
| L_ldl_sort1_2500kb_L1 | 7,047 | L=1 | 2 | 1 | 10.3 | 0.47 | 21.8 | 4.29 | 10.3 | 0.48 | 3.17 | 0.39 | identical |
| L_ldl_sort1_2500kb_L5 | 7,047 | L=5 | 18 | 3 | 35.3 | 1.83 | 19.3 | 5.68 | 35.4 | 1.86 | 3.25 | 0.39 | identical |
| L_ldl_sort1_2500kb_L20 | 7,047 | L=20 | 100 | 13 | 439 | 6 | 73.1 | 9.87 | 439 | 6.03 | 3.78 | 0.39 | identical |
| L_ldl_sort1_2500kb_L50 | 7,047 | L=50 | 100 | 26 | 1,073 | 32.6 | 32.9 | 36.3 | 1,075 | 32.7 | 4.45 | 0.39 | identical |

## Hard cases 

| region | variants | L_or_args | iterations | sets | stock CPU s | susie_fast CPU s | ratio | from R CPU s | stock wall s | susie_fast wall s | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| hard_apoe_ldl_1mb | 3,755 |  | 100 | 9 | 65.5 | 1.1 | 59.5 | 2.37 | 65.7 | 1.12 | 1.20 | 0.11 | identical |
| hard_apoe_ldl_1mb_L20 | 3,755 | L=20 | 100 | 9 | 122 | 2.1 | 58.2 | 3.36 | 123 | 2.13 | 1.26 | 0.11 | identical |
| hard_refine_ldl_sort1_400kb | 1,088 | refine=TRUE | 100 | 8 | 206 | 9.69 | 21.3 | 10 | 206 | 9.75 | 0.46 | 0.01 | identical |
| hard_allpanel_ldl_sort1_1500kb | 6,108 |  | 78 | 10 | 136 | 8.33 | 16.3 | 11.2 | 136 | 8.36 | 3.55 | 0.30 | identical |
| hard_mhc_ldl_1mb | 16,679 |  | 100 | 10 | - | 10.4 | - | - | - | 10.5 | - | 2.18 | stock failed |
| hard_mhc_blood_hla_dqa1_2mb | 18,395 |  | 19 | 5 | - | 29.5 | - | - | - | 29.6 | - | 2.65 | stock failed |
| hard_mhc_ldl_2mb | 20,039 |  | 100 | 10 | - | 14.3 | - | - | - | 14.4 | - | 3.14 | stock failed |
| hard_apoe_ldl_1mb_L50 | 3,755 | L=50 | 100 | 9 | 316 | 5.21 | 60.7 | 6.56 | 317 | 5.24 | 1.20 | 0.11 | identical |

## The MHC in ten 500 kb windows, two GWAS 

| region | variants | L_or_args | iterations | sets | stock CPU s | susie_fast CPU s | ratio | from R CPU s | stock wall s | susie_fast wall s | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| mhc_ldl_29000000 | 2,092 |  | 100 | 9 | 25.5 | 1.9 | 13.4 | 2.51 | 25.6 | 1.92 | 0.54 | 0.04 | identical |
| mhc_cad_29000000 | 2,073 |  | 4 | 0 | 3.5 | 0.08 | 43.8 | 0.63 | 3.57 | 0.1 | 0.49 | 0.04 | identical |
| mhc_cad_29500000 | 6,760 |  | 13 | 0 | 34.5 | 3.08 | 11.2 | 6.6 | 35.1 | 3.1 | 3.03 | 0.36 | identical |
| mhc_ldl_30000000 | 3,835 |  | 100 | 4 | 78.8 | 3.46 | 22.8 | 4.76 | 79.1 | 3.49 | 1.49 | 0.12 | identical |
| mhc_cad_30000000 | 3,810 |  | 2 | 0 | 6.02 | 0.18 | 33.4 | 1.52 | 6.23 | 0.2 | 1.12 | 0.12 | identical |
| mhc_ldl_30500000 | 2,667 |  | 100 | 10 | 37.5 | 1.99 | 18.8 | 2.76 | 37.6 | 2.01 | 0.76 | 0.06 | identical |
| mhc_cad_30500000 | 2,629 |  | 9 | 0 | 6.2 | 0.25 | 24.8 | 1 | 6.26 | 0.26 | 0.72 | 0.06 | identical |
| mhc_ldl_31000000 | 10,700 |  | 100 | 5 | 498 | 20.5 | 24.3 | 28.4 | 499 | 20.5 | 8.13 | 0.90 | identical |
| mhc_cad_31000000 | 10,430 |  | 8 | 1 | 51.2 | 4.66 | 11 | 12.2 | 51.4 | 4.75 | 6.67 | 0.86 | identical |
| mhc_ldl_31500000 | 1,903 |  | 100 | 5 | 18.8 | 0.67 | 28 | 1.17 | 18.9 | 0.68 | 0.45 | 0.03 | identical |
| mhc_cad_31500000 | 1,888 |  | 9 | 0 | 3.99 | 0.12 | 33.2 | 0.6 | 4.03 | 0.13 | 0.45 | 0.03 | identical |
| mhc_ldl_32000000 | 3,979 |  | 100 | 2 | 78.4 | 1.46 | 53.7 | 2.88 | 78.7 | 1.47 | 1.53 | 0.13 | identical |
| mhc_cad_32000000 | 3,878 |  | 6 | 1 | 8.58 | 0.53 | 16.2 | 1.86 | 8.72 | 0.55 | 1.21 | 0.12 | identical |
| mhc_ldl_32500000 | 10,566 |  | 100 | 7 | 455 | 5.64 | 80.6 | 13.5 | 455 | 5.68 | 7.93 | 0.88 | identical |
| mhc_cad_32500000 | 10,121 |  | 6 | 0 | 42 | 2.49 | 16.9 | 9.81 | 42.1 | 2.52 | 6.62 | 0.81 | identical |
| mhc_ldl_33000000 | 3,562 |  | 13 | 0 | 12.2 | 0.55 | 22.3 | 1.71 | 12.3 | 0.56 | 1.11 | 0.10 | identical |
| mhc_cad_33000000 | 3,530 |  | 7 | 0 | 8.23 | 0.48 | 17.1 | 1.64 | 8.29 | 0.49 | 1.08 | 0.10 | identical |
| mhc_cad_28500000 | 2,067 |  | 8 | 0 | 4.12 | 0.13 | 31.7 | 0.69 | 4.17 | 0.14 | 0.49 | 0.04 | identical |
| mhc_ldl_29500000 | 8,039 |  | 87 | 8 | 262 | 16.6 | 15.8 | 21 | 263 | 16.8 | 5.71 | 0.51 | identical |
| mhc_ldl_28500000 | 2,100 |  | 100 | 10 | 25.2 | 1.72 | 14.7 | 2.31 | 25.4 | 1.74 | 0.55 | 0.04 | identical |

## HLA genes, blood eQTL, 1 Mb 

| region | variants | L_or_args | iterations | sets | stock CPU s | susie_fast CPU s | ratio | from R CPU s | stock wall s | susie_fast wall s | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| mhc_blood_HLA-A | 11,099 |  | 5 | 1 | 44.8 | 3.52 | 12.7 | 12.2 | 44.9 | 3.54 | 7.45 | 0.97 | identical |
| mhc_blood_HLA-C | 12,427 |  | 24 | 5 | 174 | 16.4 | 10.6 | 27.6 | 174 | 16.4 | 9.63 | 1.21 | identical |
| mhc_blood_HLA-B | 11,884 |  | 10 | 1 | 78.1 | 7.5 | 10.4 | 17.5 | 78.3 | 7.56 | 9.10 | 1.11 | identical |
| mhc_blood_HLA-DRB1 | 14,306 |  | 25 | 4 | - | 20 | - | - | - | 20.1 | - | 1.61 | stock failed |
| mhc_blood_HLA-DQA1 | 15,270 |  | 27 | 9 | - | 29.2 | - | - | - | 29.2 | - | 1.83 | stock failed |
| mhc_blood_HLA-DPB1 | 12,442 |  | 6 | 1 | 66.7 | 4.15 | 16.1 | 15.2 | 66.9 | 4.21 | 9.31 | 1.22 | identical |

## Refinement 

| region | variants | L_or_args | iterations | sets | stock CPU s | susie_fast CPU s | ratio | from R CPU s | stock wall s | susie_fast wall s | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| refine_ldl_sort1_800kb | 2,229 | refine=TRUE | 100 | 8 | 776 | 23.9 | 32.4 | 24.6 | 776 | 24 | 1.05 | 0.04 | identical |
| refine_cad_9p21_400kb | 1,018 | refine=TRUE | 100 | 9 | 209 | 12.6 | 16.6 | 12.9 | 209 | 12.6 | 0.42 | 0.01 | identical |
| refine_ldl_apoe_400kb | 1,463 | refine=TRUE | 100 | 9 | 383 | 14.2 | 27 | 14.5 | 383 | 14.2 | 0.66 | 0.02 | identical |
| refine_liver_sort1_1mb | 2,557 | refine=TRUE | 3 | 1 | 12.9 | 0.58 | 22.2 | 1.31 | 12.9 | 0.59 | 0.92 | 0.05 | identical |

## Synthetic: variants 

| region | variants | L_or_args | iterations | sets | stock CPU s | susie_fast CPU s | ratio | from R CPU s | stock wall s | susie_fast wall s | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| synth_size_p250 | 250 |  | 3 | 1 | 1.62 | 0 | 162 | 0.21 | 1.74 | 0.01 | 0.26 | 0.00 | identical |
| synth_size_p500 | 500 |  | 3 | 3 | 1.68 | 0 | 168 | 0.23 | 1.75 | 0.01 | 0.27 | 0.00 | identical |
| synth_size_p1000 | 1,000 |  | 4 | 3 | 2.06 | 0.01 | 206 | 0.3 | 2.14 | 0.03 | 0.32 | 0.01 | identical |
| synth_size_p2000 | 2,000 |  | 3 | 3 | 3.21 | 0.06 | 53.5 | 0.62 | 3.4 | 0.08 | 0.47 | 0.03 | identical |
| synth_size_p4000 | 4,000 |  | 3 | 3 | 7.06 | 0.36 | 19.6 | 1.82 | 7.46 | 0.41 | 1.21 | 0.13 | identical |
| synth_size_p8000 | 8,000 |  | 3 | 3 | 20.3 | 1.02 | 19.9 | 5.86 | 20.4 | 1.08 | 3.99 | 0.50 | identical |
| synth_size_p12000 | 12,000 |  | 3 | 3 | 40.9 | 2.2 | 18.6 | 12.5 | 41.1 | 2.25 | 8.67 | 1.13 | identical |

## Synthetic: causal variants 

| region | variants | L_or_args | iterations | sets | stock CPU s | susie_fast CPU s | ratio | from R CPU s | stock wall s | susie_fast wall s | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| synth_signals_k1_L10 | 4,000 | L=10 | 2 | 1 | 6.27 | 0.19 | 33 | 1.63 | 6.37 | 0.21 | 1.26 | 0.13 | identical |
| synth_signals_k5_L10 | 4,000 | L=10 | 3 | 5 | 7.12 | 0.27 | 26.4 | 1.72 | 7.2 | 0.28 | 1.31 | 0.13 | identical |
| synth_signals_k10_L20 | 4,000 | L=20 | 6 | 10 | 13.7 | 0.67 | 20.4 | 2.09 | 13.8 | 0.69 | 1.60 | 0.13 | identical |
| synth_signals_k20_L30 | 4,000 | L=30 | 7 | 20 | 20.1 | 1.27 | 15.8 | 2.76 | 20.3 | 1.3 | 1.48 | 0.13 | identical |
| synth_signals_k40_L50 | 4,000 | L=50 | 7 | 40 | 29.4 | 2.33 | 12.6 | 3.72 | 29.6 | 2.36 | 1.48 | 0.13 | identical |
| synth_signals_k80_L90 | 4,000 | L=90 | 80 | 17 | 484 | 48.2 | 10 | 49.4 | 485 | 48.3 | 1.60 | 0.13 | identical |

## Synthetic: strength of LD 

| region | variants | L_or_args | iterations | sets | stock CPU s | susie_fast CPU s | ratio | from R CPU s | stock wall s | susie_fast wall s | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| synth_ld_rho0.5 | 4,000 |  | 3 | 3 | 7.15 | 0.24 | 29.8 | 1.67 | 7.2 | 0.26 | 1.34 | 0.13 | identical |
| synth_ld_rho0.9 | 4,000 |  | 4 | 3 | 8.07 | 0.28 | 28.8 | 1.72 | 8.14 | 0.29 | 1.33 | 0.13 | identical |
| synth_ld_rho0.99 | 4,000 |  | 5 | 3 | 8.5 | 0.51 | 16.7 | 1.94 | 8.58 | 0.52 | 1.26 | 0.13 | identical |
| synth_ld_rho0.999 | 4,000 |  | 7 | 3 | 10.3 | 0.44 | 23.5 | 1.89 | 10.5 | 0.45 | 1.47 | 0.13 | identical |

## Synthetic: people in the panel 

| region | variants | L_or_args | iterations | sets | stock CPU s | susie_fast CPU s | ratio | from R CPU s | stock wall s | susie_fast wall s | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| synth_panel_n500 | 4,000 |  | 2 | 0 | 6.09 | 0.17 | 35.8 | 1.61 | 6.13 | 0.19 | 1.17 | 0.13 | identical |
| synth_panel_n2000 | 4,000 |  | 3 | 1 | 7.13 | 0.22 | 32.4 | 1.66 | 7.2 | 0.24 | 1.24 | 0.13 | identical |
| synth_panel_n10000 | 4,000 |  | 4 | 3 | 7.89 | 0.32 | 24.7 | 1.74 | 7.98 | 0.33 | 1.28 | 0.13 | identical |
| synth_panel_n50000 | 4,000 |  | 3 | 3 | 7.06 | 0.24 | 29.4 | 1.66 | 7.11 | 0.25 | 1.23 | 0.13 | identical |

## Stock susieR linked to OpenBLAS

PIP difference: stock on OpenBLAS against stock on the reference BLAS (which susie_fast --exact equals).

| region | variants | reference BLAS CPU s | OpenBLAS CPU s | susie_fast CPU s | largest PIP difference |
| --- | --- | --- | --- | --- | --- |
| size_ldl_sort1_w400000 | 1,088 | 8.68 | 8.1 | 0.38 | 1.3e-15 |
| size_ldl_sort1_w800000 | 2,229 | 25.8 | 23.5 | 1.03 | 4.4e-12 |
| size_ldl_sort1_w1500000 | 4,260 | 83.5 | 75.9 | 1.71 | 9.3e-13 |
| size_ldl_sort1_w2500000 | 7,047 | 216 | 190 | 3.24 | 9.3e-13 |
| size_ldl_sort1_w4000000 | 12,097 | 643 | 515 | 7.42 | 1.2e-09 |
| synth_size_p8000 | 8,000 | 20.3 | 19 | 1.02 | 0.0e+00 |

## Totals

* Regions fitted by both programs: 92. CPU time: stock susieR 9,258 s in total, susie_fast 378 s (one thread), 24.5 times less. Wall time: 9,277 s and 380 s.
* Ratio per region, CPU time: smallest 10, median 24.9, largest 206.
* Exact mode against stock susieR: 92 of 92 regions passed the original checks for PIPs, credible sets and coverage.
* Regions stock susieR did not finish (memory limit of 12 GB): 5 (hard_mhc_ldl_1mb, hard_mhc_blood_hla_dqa1_2mb, hard_mhc_ldl_2mb, mhc_blood_HLA-DRB1, mhc_blood_HLA-DQA1).
* Regions where the default mode differs from the exact mode: PIPs in 11 (largest difference 1e-09), coverage of 21 credible sets in 8 regions.

## The LD matrix, plink2 against susie_fast ld, one thread

CPU seconds. All matrices byte-identical: TRUE 

| region | variants | plink2 CPU s | susie_fast CPU s | plink2 GB | susie_fast GB |
| --- | --- | --- | --- | --- | --- |
| size_ldl_sort1_w50000 | 168 | 0.45 | 0.36 | 0.13 | 0.23 |
| size_ldl_sort1_w200000 | 516 | 0.43 | 0.37 | 0.12 | 0.23 |
| size_tc_ldlr_w400000 | 1,392 | 0.45 | 0.18 | 0.05 | 0.08 |
| mhc_ldl_28500000 | 2,100 | 0.66 | 0.46 | 0.11 | 0.19 |
| refine_liver_sort1_1mb | 2,557 | 0.85 | 0.6 | 0.15 | 0.25 |
| hard_apoe_ldl_1mb_L50 | 3,755 | 1.18 | 0.59 | 0.10 | 0.18 |
| synth_ld_rho0.999 | 4,000 | 3.76 | 1.34 | 0.09 | 0.15 |
| synth_signals_k5_L10 | 4,000 | 12.8 | 4.52 | 0.13 | 0.20 |
| hard_allpanel_ldl_sort1_1500kb | 6,108 | 5.59 | 2.83 | 0.30 | 0.61 |
| mhc_ldl_29500000 | 8,039 | 4.14 | 2.4 | 0.33 | 0.67 |
| mhc_blood_HLA-B | 11,884 | 8.71 | 4.95 | 0.64 | 1.27 |
| hard_mhc_ldl_2mb | 20,039 | 24.2 | 13.7 | 1.66 | 3.31 |

Sum over 97 regions: plink2 437 CPU s, susie_fast 209 CPU s.

## LD step by number of people in the panel

| panel | people | variants | plink2 CPU s | susie_fast CPU s |
| --- | --- | --- | --- | --- |
| first_100 | 100 | 3,554 | 0.8 | 0.33 |
| first_250 | 250 | 3,595 | 0.87 | 0.33 |
| first_500 | 500 | 3,720 | 1.05 | 0.36 |
| first_1000 | 1,000 | 3,848 | 1.4 | 0.47 |
| first_2000 | 2,000 | 3,848 | 1.94 | 0.67 |
| all | 3,202 | 3,848 | 2.28 | 0.88 |
| copies_4 | 12,808 | 3,848 | 6.6 | 2.46 |
| copies_16 | 51,232 | 3,848 | 25.5 | 8.45 |

## Whole runs: from summary statistics to credible sets

Stock is tabix + fread + plink2 + susieR in one R session per run.

| set | regions | program | threads | CPU s | wall s | peak GB |
| --- | --- | --- | --- | --- | --- | --- |
| adipose | 1 | susie_fast_default | 1 | 4.89 | 5.29 | 0.48 |
| adipose | 1 | susie_fast_default | 4 | 5.77 | 3.11 | 0.48 |
| adipose | 1 | susie_fast_exact | 1 | 4.86 | 5.33 | 0.48 |
| adipose | 1 | susie_fast_exact | 4 | 5.79 | 2.98 | 0.48 |
| adipose | 10 | susie_fast_default | 1 | 7.16 | 10.4 | 1.21 |
| adipose | 10 | susie_fast_default | 4 | 8.11 | 6 | 1.28 |
| adipose | 10 | susie_fast_exact | 1 | 7.14 | 10.24 | 1.21 |
| adipose | 10 | susie_fast_exact | 4 | 8.06 | 6 | 1.28 |
| adipose | 100 | susie_fast_default | 1 | 51.18 | 59.41 | 2.61 |
| adipose | 100 | susie_fast_default | 4 | 58.46 | 23.37 | 2.96 |
| adipose | 100 | susie_fast_exact | 1 | 51.3 | 58.98 | 2.61 |
| adipose | 100 | susie_fast_exact | 4 | 58.98 | 22.28 | 2.93 |
| adipose | 300 | stock | 1 | 1,376 | 1,368 | 10.46 |
| adipose | 300 | susie_fast_default | 1 | 130 | 143 | 3.11 |
| adipose | 300 | susie_fast_default | 4 | 150 | 52.35 | 3.45 |
| adipose | 300 | susie_fast_exact | 1 | 130 | 143 | 3.10 |
| adipose | 300 | susie_fast_exact | 4 | 148 | 50.24 | 3.51 |
| blood | 1 | stock | 1 | 10.38 | 10.63 | 1.02 |
| blood | 1 | susie_fast_default | 1 | 0.93 | 2.74 | 0.11 |
| blood | 1 | susie_fast_default | 4 | 1.06 | 1.53 | 0.11 |
| blood | 1 | susie_fast_exact | 1 | 0.94 | 1.94 | 0.11 |
| blood | 1 | susie_fast_exact | 4 | 1.04 | 1.93 | 0.11 |
| blood | 3 | susie_fast_default | 1 | 1.61 | 6.43 | 0.31 |
| blood | 3 | susie_fast_default | 4 | 1.73 | 5.97 | 0.32 |
| blood | 3 | susie_fast_exact | 1 | 1.62 | 5.38 | 0.31 |
| blood | 3 | susie_fast_exact | 4 | 1.74 | 4.14 | 0.32 |
| blood | 10 | stock | 1 | 33.28 | 49.77 | 1.31 |
| blood | 10 | susie_fast_default | 1 | 3.84 | 9.92 | 0.88 |
| blood | 10 | susie_fast_default | 4 | 3.98 | 12.29 | 0.95 |
| blood | 10 | susie_fast_exact | 1 | 3.84 | 14.87 | 0.88 |
| blood | 10 | susie_fast_exact | 4 | 4.06 | 12.39 | 0.95 |
| blood | 30 | susie_fast_default | 1 | 9.49 | 28.64 | 2.15 |
| blood | 30 | susie_fast_default | 4 | 9.55 | 22.89 | 2.25 |
| blood | 30 | susie_fast_exact | 1 | 9.5 | 30.14 | 2.15 |
| blood | 30 | susie_fast_exact | 4 | 9.66 | 14.11 | 2.20 |
| blood | 100 | stock | 1 | 304 | 384 | 3.36 |
| blood | 100 | susie_fast_default | 1 | 23.28 | 36.01 | 2.42 |
| blood | 100 | susie_fast_default | 4 | 24.1 | 25.38 | 2.49 |
| blood | 100 | susie_fast_exact | 1 | 23.12 | 35.6 | 2.42 |
| blood | 100 | susie_fast_exact | 4 | 24.41 | 15.71 | 2.50 |
| blood | 300 | susie_fast_default | 1 | 67.11 | 97.88 | 2.82 |
| blood | 300 | susie_fast_default | 4 | 70.51 | 50.14 | 2.97 |
| blood | 300 | susie_fast_exact | 1 | 67.25 | 86.53 | 2.82 |
| blood | 300 | susie_fast_exact | 4 | 71.11 | 28.9 | 2.98 |
| blood | 1,000 | stock | 1 | 2,503 | 3,018 | 10.84 |
| blood | 1,000 | susie_fast_default | 1 | 192 | 243 | 3.13 |
| blood | 1,000 | susie_fast_default | 4 | 200 | 103 | 4.14 |
| blood | 1,000 | susie_fast_exact | 1 | 193 | 232 | 3.15 |
| blood | 1,000 | susie_fast_exact | 4 | 201 | 89 | 3.28 |
| gwas | 1 | stock | 1 | 5.22 | 6.01 | 0.47 |
| gwas | 1 | susie_fast_default | 1 | 0.48 | 0.7 | 0.20 |
| gwas | 1 | susie_fast_default | 4 | 0.49 | 0.51 | 0.20 |
| gwas | 1 | susie_fast_exact | 1 | 0.46 | 0.54 | 0.20 |
| gwas | 1 | susie_fast_exact | 4 | 0.48 | 0.51 | 0.20 |
| gwas | 3 | susie_fast_default | 1 | 6.51 | 7.35 | 0.60 |
| gwas | 3 | susie_fast_default | 4 | 6.82 | 6.07 | 0.62 |
| gwas | 3 | susie_fast_exact | 1 | 6.45 | 7.27 | 0.60 |
| gwas | 3 | susie_fast_exact | 4 | 6.68 | 6.05 | 0.62 |
| gwas | 10 | stock | 1 | 141 | 145 | 1.82 |
| gwas | 10 | susie_fast_default | 1 | 10.31 | 12.16 | 1.16 |
| gwas | 10 | susie_fast_default | 4 | 11.21 | 7.79 | 1.28 |
| gwas | 10 | susie_fast_exact | 1 | 10.39 | 12.41 | 1.16 |
| gwas | 10 | susie_fast_exact | 4 | 11.04 | 7.25 | 1.26 |
| gwas | 30 | susie_fast_default | 1 | 22.38 | 26.26 | 2.12 |
| gwas | 30 | susie_fast_default | 4 | 24.56 | 10.99 | 2.28 |
| gwas | 30 | susie_fast_exact | 1 | 20.21 | 23.61 | 2.02 |
| gwas | 30 | susie_fast_exact | 4 | 21.9 | 9.86 | 2.18 |
| gwas | 100 | susie_fast_default | 1 | 67.41 | 76.03 | 2.61 |
| gwas | 100 | susie_fast_default | 4 | 74.46 | 26.34 | 2.82 |
| gwas | 100 | susie_fast_exact | 1 | 65.35 | 72.12 | 2.56 |
| gwas | 100 | susie_fast_exact | 4 | 71.41 | 23.33 | 2.82 |
| gwas | 300 | susie_fast_default | 1 | 280 | 301 | 2.67 |
| gwas | 300 | susie_fast_default | 4 | 306 | 93.67 | 2.92 |
| gwas | 300 | susie_fast_exact | 1 | 256 | 273 | 2.65 |
| gwas | 300 | susie_fast_exact | 4 | 279 | 85.35 | 2.93 |
| gwas | 800 | stock | 1 | 12,969 | 13,179 | 14.98 |
| gwas | 800 | susie_fast_default | 1 | 780 | 829 | 3.32 |
| gwas | 800 | susie_fast_default | 4 | 860 | 246 | 3.89 |
| gwas | 800 | susie_fast_exact | 1 | 723 | 775 | 3.32 |
| gwas | 800 | susie_fast_exact | 4 | 788 | 243 | 3.78 |
| liver | 1 | susie_fast_default | 1 | 1.07 | 1.39 | 0.17 |
| liver | 1 | susie_fast_default | 4 | 1.17 | 0.87 | 0.17 |
| liver | 1 | susie_fast_exact | 1 | 1.07 | 1.32 | 0.17 |
| liver | 1 | susie_fast_exact | 4 | 1.17 | 0.89 | 0.17 |
| liver | 10 | susie_fast_default | 1 | 9.62 | 12.22 | 1.12 |
| liver | 10 | susie_fast_default | 4 | 10.95 | 5.29 | 1.33 |
| liver | 10 | susie_fast_exact | 1 | 9.53 | 11.89 | 1.12 |
| liver | 10 | susie_fast_exact | 4 | 10.97 | 5.29 | 1.34 |
| liver | 100 | susie_fast_default | 1 | 71.95 | 80.56 | 3.64 |
| liver | 100 | susie_fast_default | 4 | 83.22 | 30.01 | 3.76 |
| liver | 100 | susie_fast_exact | 1 | 71.54 | 81.18 | 3.64 |
| liver | 100 | susie_fast_exact | 4 | 82.69 | 28.66 | 3.73 |
| liver | 299 | stock | 1 | 1,152 | 1,123 | 10.79 |
| liver | 299 | susie_fast_default | 1 | 110 | 122 | 2.88 |
| liver | 299 | susie_fast_default | 4 | 130 | 43.46 | 3.41 |
| liver | 299 | susie_fast_exact | 1 | 111 | 120 | 2.90 |
| liver | 299 | susie_fast_exact | 4 | 130 | 42.73 | 3.48 |
| liver | 300 | susie_fast_default | 1 | 143 | 153 | 3.70 |
| liver | 300 | susie_fast_default | 4 | 167 | 53.04 | 4.62 |
| liver | 300 | susie_fast_exact | 1 | 143 | 154 | 3.70 |
| liver | 300 | susie_fast_exact | 4 | 167 | 55.1 | 4.64 |

