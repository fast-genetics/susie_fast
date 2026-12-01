# Benchmarks of susie_fast

Every number on this page was measured on one machine, on public data, and is written by
[`validation/bench/summarise_bench.R`](../validation/bench/summarise_bench.R) from the timing files of
[`validation/bench/`](../validation/bench). The charts in the README come from the same files.

* **Machine.** Virtual machine, 4 cores of an Intel Xeon Platinum 8358 (2.6 GHz), 15.6 GB of memory. The data sit on a network share.
* **The original.** susieR 0.14.2 (`susie_rss()`) in R 4.5.3 with the reference BLAS and LAPACK 3.11, one thread. For whole runs: tabix, `data.table::fread`, plink2 2.0.0-b.1.4 (`--r-unphased`) and susieR in one R session. [`container/original/`](../container/original) builds this exact installation as an Apptainer image (`apptainer build susieR_original.sif container/original/susieR_original.def`, no root needed).
* **susie_fast.** Version 2.0.0, one thread unless stated. "Exact mode" is `--exact`.
* **Data.** 1000 Genomes 30x (3,202 people; 633 Europeans as the LD panel unless stated), four GWAS from the GWAS Catalog (LDL cholesterol GCST90239658, triglycerides GCST90239664, total cholesterol GCST90239676, coronary artery disease GCST90132314), GTEx v8 eQTL summary statistics of three tissues from the eQTL Catalogue (whole blood, liver, adipose), and synthetic regions made by `validation/bench/make_synthetic.R`.
* **Limits.** A single fit could use 12 GB and two hours. Whole runs had the whole machine.
* **Two comparisons.** *Model fit*: `susie_rss()` against `susie_fast fit` on the same LD matrix. This is the comparison with susieR itself. *Whole pipeline*: from summary statistics to credible sets. susieR does not read summary statistics or compute LD, so there is no original for that part; the comparison is a common way to do it (the four tools above in one R script, [`stock_pipeline.R`](../validation/bench/stock_pipeline.R)) against one `susie_fast finemap` command.
* **Model fit in brief.** 92 regions: susieR 9,277 s, susie_fast 380 s, 24 times less (10 to 183 times per region). All 92 identical in exact mode.
* **Whole pipeline in brief.** 800 GWAS loci, 1,000 blood genes, 300 adipose genes and 299 liver genes: the typical pipeline needs 18,688 s (5.2 h), susie_fast 1,337 s (22 min), 14 times less. Peak memory on the 800 GWAS loci: 15 GB against 3.3 GB. Of the 2,399 regions both fit 2,368 (31 GWAS loci fail in both for a duplicated variant), and in exact mode all 4,294,769 PIPs and 4,825 credible sets are identical.

  | Step, summed over the 2,399 regions | Typical pipeline | susie_fast |
  |---|---:|---:|
  | Reading the summary statistics, matching to the panel (tabix, fread) | 1,237 s | 141 s |
  | LD matrix (plink2, and reading its output into R) | 1,818 s | 304 s |
  | Model fit (susieR) | 15,605 s | 817 s |
  | Whole process | 18,688 s | 1,337 s |

* **A run the original did not finish.** With 300 liver genes the original was killed when the machine ran out of memory (15 GB); one gene in the MHC has 17,868 variants. The table of whole runs therefore has the original at 299 liver genes and susie_fast at both 299 and 300.
* **All genes of three tissues.** susie_fast alone, 11,842 genes with a published credible set, 2 Mb windows, four threads: 2 h 4 min and 10.3 GB at the peak, in each mode.

Times are wall-clock seconds of the whole process (start, reading the LD matrix, fit, writing), the fastest of the repeats. One thread unless stated.

## One GWAS locus, growing window (LDL cholesterol at SORT1) 

| region | variants | L_or_args | iterations | sets | stock s | susie_fast s | 4 threads s | from R s | ratio | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| size_ldl_sort1_w50000 | 168 |  | 100 | 4 | 2.6 | 0.05 | 0.06 | 0.32 | 52 | 0.27 | 0.00 | identical |
| size_ldl_sort1_w100000 | 270 |  | 100 | 6 | 2.97 | 0.09 | 0.09 | 0.36 | 33 | 0.27 | 0.00 | identical |
| size_ldl_sort1_w200000 | 516 |  | 88 | 7 | 3.87 | 0.15 | 0.15 | 0.43 | 25.8 | 0.27 | 0.01 | identical |
| size_ldl_sort1_w400000 | 1,088 |  | 100 | 7 | 8.75 | 0.4 | 0.4 | 0.75 | 21.9 | 0.35 | 0.01 | identical |
| size_ldl_sort1_w800000 | 2,229 |  | 100 | 8 | 26 | 1.04 | 1.04 | 1.72 | 25 | 0.65 | 0.04 | identical |
| size_ldl_sort1_w1500000 | 4,260 |  | 100 | 8 | 83.7 | 1.72 | 1.67 | 3.37 | 48.6 | 1.86 | 0.15 | identical |
| size_ldl_sort1_w2500000 | 7,047 |  | 100 | 8 | 216 | 3.27 | 2.86 | 7.05 | 66 | 4.64 | 0.39 | identical |
| size_ldl_sort1_w4000000 | 12,097 |  | 100 | 8 | 643 | 7.44 | 5.61 | 18.2 | 86.5 | 11.46 | 1.15 | identical |

## Three more GWAS loci (CAD 9p21, triglycerides APOA5, total cholesterol LDLR) 

| region | variants | L_or_args | iterations | sets | stock s | susie_fast s | 4 threads s | from R s | ratio | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| size_cad_9p21_w100000 | 285 |  | 100 | 7 | 3.09 | 0.09 | 0.09 | 0.37 | 34.3 | 0.27 | 0.00 | identical |
| size_tg_apoa5_w100000 | 366 |  | 100 | 8 | 3.7 | 0.18 | 0.18 | 0.45 | 20.6 | 0.27 | 0.00 | identical |
| size_tc_ldlr_w100000 | 426 |  | 100 | 7 | 3.93 | 0.19 | 0.19 | 0.51 | 20.7 | 0.27 | 0.00 | identical |
| size_cad_9p21_w400000 | 1,018 |  | 100 | 7 | 8.35 | 0.44 | 0.44 | 0.79 | 19 | 0.33 | 0.01 | identical |
| size_tg_apoa5_w400000 | 1,753 |  | 100 | 9 | 17.2 | 0.72 | 0.71 | 1.24 | 23.8 | 0.47 | 0.03 | identical |
| size_tc_ldlr_w400000 | 1,392 |  | 100 | 8 | 13.8 | 0.76 | 0.76 | 1.17 | 18.1 | 0.39 | 0.02 | identical |
| size_cad_9p21_w1500000 | 4,774 |  | 100 | 8 | 124 | 8.24 | 8.17 | 10.2 | 15 | 2.18 | 0.18 | identical |
| size_tg_apoa5_w1500000 | 5,828 |  | 100 | 9 | 162 | 3.22 | 3.06 | 6.05 | 50.3 | 2.99 | 0.27 | identical |
| size_tc_ldlr_w1500000 | 4,721 |  | 100 | 10 | 111 | 7.68 | 7.51 | 9.73 | 14.5 | 2.14 | 0.18 | identical |
| size_cad_9p21_w2500000 | 8,615 |  | 100 | 9 | 404 | 29 | 11.1 | 34.6 | 13.9 | 6.52 | 0.58 | identical |
| size_tg_apoa5_w2500000 | 9,318 |  | 100 | 9 | 396 | 8.64 | 4.79 | 15.2 | 45.8 | 6.91 | 0.68 | identical |
| size_tc_ldlr_w2500000 | 7,868 |  | 100 | 10 | 287 | 19.2 | 8.37 | 23.8 | 14.9 | 5.72 | 0.49 | identical |

## eQTL, growing window (SORT1 in liver and blood) 

| region | variants | L_or_args | iterations | sets | stock s | susie_fast s | 4 threads s | from R s | ratio | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| size_blood_sort1_w100000 | 252 |  | 4 | 0 | 1.74 | 0.03 | 0.01 | 0.34 | 58 | 0.27 | 0.00 | identical |
| size_blood_sort1_w400000 | 1,002 |  | 2 | 0 | 2.04 | 0.03 | 0.02 | 0.45 | 68 | 0.31 | 0.01 | identical |
| size_blood_sort1_w1000000 | 2,654 |  | 2 | 0 | 3.92 | 0.1 | 0.08 | 0.95 | 39.2 | 0.65 | 0.06 | identical |
| size_liver_sort1_w100000 | 246 |  | 13 | 3 | 1.83 | 0.01 | 0.01 | 0.28 | 183 | 0.27 | 0.00 | identical |
| size_liver_sort1_w400000 | 966 |  | 9 | 2 | 2.41 | 0.05 | 0.04 | 0.38 | 48.2 | 0.32 | 0.01 | identical |
| size_liver_sort1_w1000000 | 2,557 |  | 6 | 1 | 5.1 | 0.19 | 0.2 | 0.98 | 26.8 | 0.62 | 0.05 | identical |
| size_liver_sort1_w2000000 | 4,522 |  | 6 | 1 | 11 | 0.76 | 0.71 | 2.62 | 14.5 | 1.53 | 0.16 | identical |
| size_blood_sort1_w2000000 | 4,686 |  | 3 | 0 | 8.73 | 0.53 | 0.49 | 2.5 | 16.5 | 1.55 | 0.18 | identical |

## Number of single effects L 

| region | variants | L_or_args | iterations | sets | stock s | susie_fast s | 4 threads s | from R s | ratio | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| L_ldl_sort1_L1 | 2,229 | L=1 | 2 | 1 | 3.07 | 0.05 | 0.04 | 0.73 | 61.4 | 0.53 | 0.04 | identical |
| L_ldl_sort1_L2 | 2,229 | L=2 | 4 | 2 | 3.23 | 0.07 | 0.06 | 0.76 | 46.1 | 0.53 | 0.04 | identical |
| L_ldl_sort1_L5 | 2,229 | L=5 | 18 | 3 | 5.86 | 0.23 | 0.22 | 0.91 | 25.5 | 0.59 | 0.04 | identical |
| L_ldl_sort1_L10 | 2,229 | L=10 | 100 | 8 | 25.6 | 0.93 | 0.93 | 1.63 | 27.5 | 0.65 | 0.04 | identical |
| L_ldl_sort1_L20 | 2,229 | L=20 | 100 | 11 | 46.5 | 1.63 | 1.6 | 2.29 | 28.5 | 0.59 | 0.04 | identical |
| L_ldl_sort1_L50 | 2,229 | L=50 | 100 | 23 | 115 | 5.76 | 5.73 | 6.25 | 19.9 | 0.63 | 0.04 | identical |
| L_ldl_sort1_2500kb_L1 | 7,047 | L=1 | 2 | 1 | 10.3 | 0.48 | 0.32 | 4.41 | 21.5 | 3.17 | 0.39 | identical |
| L_ldl_sort1_2500kb_L5 | 7,047 | L=5 | 18 | 3 | 35.4 | 1.86 | 0.86 | 5.82 | 19 | 3.25 | 0.39 | identical |
| L_ldl_sort1_2500kb_L20 | 7,047 | L=20 | 100 | 13 | 439 | 6.03 | 4.84 | 10 | 72.9 | 3.78 | 0.39 | identical |
| L_ldl_sort1_2500kb_L50 | 7,047 | L=50 | 100 | 26 | 1,075 | 32.7 | 18.7 | 36.6 | 32.9 | 4.45 | 0.39 | identical |

## Hard cases 

| region | variants | L_or_args | iterations | sets | stock s | susie_fast s | 4 threads s | from R s | ratio | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| hard_apoe_ldl_1mb | 3,755 |  | 100 | 9 | 65.7 | 1.12 | 1.12 | 2.69 | 58.7 | 1.20 | 0.11 | identical |
| hard_apoe_ldl_1mb_L20 | 3,755 | L=20 | 100 | 9 | 123 | 2.13 | 2.09 | 3.87 | 57.5 | 1.26 | 0.11 | identical |
| hard_refine_ldl_sort1_400kb | 1,088 | refine=TRUE | 100 | 8 | 206 | 9.75 | 9.72 | 10.2 | 21.2 | 0.46 | 0.01 | identical |
| hard_allpanel_ldl_sort1_1500kb | 6,108 |  | 78 | 10 | 136 | 8.36 | 4.35 | 11.6 | 16.3 | 3.55 | 0.30 | identical |
| hard_mhc_ldl_1mb | 16,679 |  | 100 | 10 | - | 10.5 | 7.24 | - | - | - | 2.18 | stock failed |
| hard_mhc_blood_hla_dqa1_2mb | 18,395 |  | 19 | 5 | - | 29.6 | 10.8 | - | - | - | 2.65 | stock failed |
| hard_mhc_ldl_2mb | 20,039 |  | 100 | 10 | - | 14.4 | 9.46 | - | - | - | 3.14 | stock failed |
| hard_apoe_ldl_1mb_L50 | 3,755 | L=50 | 100 | 9 | 317 | 5.24 | 5.24 | 6.71 | 60.5 | 1.20 | 0.11 | identical |

## The MHC in ten 500 kb windows, two GWAS 

| region | variants | L_or_args | iterations | sets | stock s | susie_fast s | 4 threads s | from R s | ratio | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| mhc_ldl_29000000 | 2,092 |  | 100 | 9 | 25.6 | 1.92 | 1.94 | 2.59 | 13.3 | 0.54 | 0.04 | identical |
| mhc_cad_29000000 | 2,073 |  | 4 | 0 | 3.57 | 0.1 | 0.09 | 0.69 | 35.7 | 0.49 | 0.04 | identical |
| mhc_cad_29500000 | 6,760 |  | 13 | 0 | 35.1 | 3.1 | 1.33 | 6.81 | 11.3 | 3.03 | 0.36 | identical |
| mhc_ldl_30000000 | 3,835 |  | 100 | 4 | 79.1 | 3.49 | 3.44 | 4.94 | 22.7 | 1.49 | 0.12 | identical |
| mhc_cad_30000000 | 3,810 |  | 2 | 0 | 6.23 | 0.2 | 0.18 | 1.79 | 31.2 | 1.12 | 0.12 | identical |
| mhc_ldl_30500000 | 2,667 |  | 100 | 10 | 37.6 | 2.01 | 1.96 | 2.86 | 18.7 | 0.76 | 0.06 | identical |
| mhc_cad_30500000 | 2,629 |  | 9 | 0 | 6.26 | 0.26 | 0.26 | 1.08 | 24.1 | 0.72 | 0.06 | identical |
| mhc_ldl_31000000 | 10,700 |  | 100 | 5 | 499 | 20.5 | 9.18 | 28.8 | 24.3 | 8.13 | 0.90 | identical |
| mhc_cad_31000000 | 10,430 |  | 8 | 1 | 51.4 | 4.75 | 2.66 | 12.4 | 10.8 | 6.67 | 0.86 | identical |
| mhc_ldl_31500000 | 1,903 |  | 100 | 5 | 18.9 | 0.68 | 0.68 | 1.25 | 27.8 | 0.45 | 0.03 | identical |
| mhc_cad_31500000 | 1,888 |  | 9 | 0 | 4.03 | 0.13 | 0.13 | 0.67 | 31 | 0.45 | 0.03 | identical |
| mhc_ldl_32000000 | 3,979 |  | 100 | 2 | 78.7 | 1.47 | 1.43 | 3.02 | 53.5 | 1.53 | 0.13 | identical |
| mhc_cad_32000000 | 3,878 |  | 6 | 1 | 8.72 | 0.55 | 0.49 | 1.98 | 15.9 | 1.21 | 0.12 | identical |
| mhc_ldl_32500000 | 10,566 |  | 100 | 7 | 455 | 5.68 | 4.2 | 13.7 | 80.1 | 7.93 | 0.88 | identical |
| mhc_cad_32500000 | 10,121 |  | 6 | 0 | 42.1 | 2.52 | 1.29 | 10 | 16.7 | 6.62 | 0.81 | identical |
| mhc_ldl_33000000 | 3,562 |  | 13 | 0 | 12.3 | 0.56 | 0.53 | 1.84 | 22 | 1.11 | 0.10 | identical |
| mhc_cad_33000000 | 3,530 |  | 7 | 0 | 8.29 | 0.49 | 0.45 | 1.76 | 16.9 | 1.08 | 0.10 | identical |
| mhc_cad_28500000 | 2,067 |  | 8 | 0 | 4.17 | 0.14 | 0.14 | 0.76 | 29.8 | 0.49 | 0.04 | identical |
| mhc_ldl_29500000 | 8,039 |  | 87 | 8 | 263 | 16.8 | 7.52 | 21.2 | 15.7 | 5.71 | 0.51 | identical |
| mhc_ldl_28500000 | 2,100 |  | 100 | 10 | 25.4 | 1.74 | 1.73 | 2.39 | 14.6 | 0.55 | 0.04 | identical |

## HLA genes, blood eQTL, 1 Mb 

| region | variants | L_or_args | iterations | sets | stock s | susie_fast s | 4 threads s | from R s | ratio | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| mhc_blood_HLA-A | 11,099 |  | 5 | 1 | 44.9 | 3.54 | 1.63 | 12.5 | 12.7 | 7.45 | 0.97 | identical |
| mhc_blood_HLA-C | 12,427 |  | 24 | 5 | 174 | 16.4 | 6.07 | 27.8 | 10.6 | 9.63 | 1.21 | identical |
| mhc_blood_HLA-B | 11,884 |  | 10 | 1 | 78.3 | 7.56 | 3 | 17.6 | 10.4 | 9.10 | 1.11 | identical |
| mhc_blood_HLA-DRB1 | 14,306 |  | 25 | 4 | - | 20.1 | 7.55 | - | - | - | 1.61 | stock failed |
| mhc_blood_HLA-DQA1 | 15,270 |  | 27 | 9 | - | 29.2 | 10.1 | - | - | - | 1.83 | stock failed |
| mhc_blood_HLA-DPB1 | 12,442 |  | 6 | 1 | 66.9 | 4.21 | 2 | 15.4 | 15.9 | 9.31 | 1.22 | identical |

## Refinement 

| region | variants | L_or_args | iterations | sets | stock s | susie_fast s | 4 threads s | from R s | ratio | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| refine_ldl_sort1_800kb | 2,229 | refine=TRUE | 100 | 8 | 776 | 24 | 24.1 | 24.6 | 32.4 | 1.05 | 0.04 | identical |
| refine_cad_9p21_400kb | 1,018 | refine=TRUE | 100 | 9 | 209 | 12.6 | 12.5 | 13 | 16.5 | 0.42 | 0.01 | identical |
| refine_ldl_apoe_400kb | 1,463 | refine=TRUE | 100 | 9 | 383 | 14.2 | 14.4 | 14.6 | 27 | 0.66 | 0.02 | identical |
| refine_liver_sort1_1mb | 2,557 | refine=TRUE | 3 | 1 | 12.9 | 0.59 | 0.61 | 1.38 | 21.9 | 0.92 | 0.05 | identical |

## Synthetic: variants 

| region | variants | L_or_args | iterations | sets | stock s | susie_fast s | 4 threads s | from R s | ratio | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| synth_size_p250 | 250 |  | 3 | 1 | 1.74 | 0.01 | 0.01 | 0.31 | 174 | 0.26 | 0.00 | identical |
| synth_size_p500 | 500 |  | 3 | 3 | 1.75 | 0.01 | 0.01 | 0.34 | 175 | 0.27 | 0.00 | identical |
| synth_size_p1000 | 1,000 |  | 4 | 3 | 2.14 | 0.03 | 0.03 | 0.42 | 71.3 | 0.32 | 0.01 | identical |
| synth_size_p2000 | 2,000 |  | 3 | 3 | 3.4 | 0.08 | 0.08 | 0.73 | 42.5 | 0.47 | 0.03 | identical |
| synth_size_p4000 | 4,000 |  | 3 | 3 | 7.46 | 0.41 | 0.33 | 2.09 | 18.2 | 1.21 | 0.13 | identical |
| synth_size_p8000 | 8,000 |  | 3 | 3 | 20.4 | 1.08 | 0.62 | 6.07 | 18.9 | 3.99 | 0.50 | identical |
| synth_size_p12000 | 12,000 |  | 3 | 3 | 41.1 | 2.25 | 1.32 | 12.8 | 18.3 | 8.67 | 1.13 | identical |

## Synthetic: causal variants 

| region | variants | L_or_args | iterations | sets | stock s | susie_fast s | 4 threads s | from R s | ratio | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| synth_signals_k1_L10 | 4,000 | L=10 | 2 | 1 | 6.37 | 0.21 | 0.18 | 1.82 | 30.3 | 1.26 | 0.13 | identical |
| synth_signals_k5_L10 | 4,000 | L=10 | 3 | 5 | 7.2 | 0.28 | 0.26 | 1.98 | 25.7 | 1.31 | 0.13 | identical |
| synth_signals_k10_L20 | 4,000 | L=20 | 6 | 10 | 13.8 | 0.69 | 0.65 | 2.39 | 20 | 1.60 | 0.13 | identical |
| synth_signals_k20_L30 | 4,000 | L=30 | 7 | 20 | 20.3 | 1.3 | 1.27 | 3.1 | 15.6 | 1.48 | 0.13 | identical |
| synth_signals_k40_L50 | 4,000 | L=50 | 7 | 40 | 29.6 | 2.36 | 2.3 | 4.14 | 12.5 | 1.48 | 0.13 | identical |
| synth_signals_k80_L90 | 4,000 | L=90 | 80 | 17 | 485 | 48.3 | 48.6 | 49.5 | 10 | 1.60 | 0.13 | identical |

## Synthetic: strength of LD 

| region | variants | L_or_args | iterations | sets | stock s | susie_fast s | 4 threads s | from R s | ratio | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| synth_ld_rho0.5 | 4,000 |  | 3 | 3 | 7.2 | 0.26 | 0.22 | 1.83 | 27.7 | 1.34 | 0.13 | identical |
| synth_ld_rho0.9 | 4,000 |  | 4 | 3 | 8.14 | 0.29 | 0.26 | 1.84 | 28.1 | 1.33 | 0.13 | identical |
| synth_ld_rho0.99 | 4,000 |  | 5 | 3 | 8.58 | 0.52 | 0.48 | 2.1 | 16.5 | 1.26 | 0.13 | identical |
| synth_ld_rho0.999 | 4,000 |  | 7 | 3 | 10.5 | 0.45 | 0.42 | 2.02 | 23.2 | 1.47 | 0.13 | identical |

## Synthetic: people in the panel 

| region | variants | L_or_args | iterations | sets | stock s | susie_fast s | 4 threads s | from R s | ratio | stock GB | susie_fast GB | exact mode vs stock |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| synth_panel_n500 | 4,000 |  | 2 | 0 | 6.13 | 0.19 | 0.16 | 1.75 | 32.3 | 1.17 | 0.13 | identical |
| synth_panel_n2000 | 4,000 |  | 3 | 1 | 7.2 | 0.24 | 0.2 | 1.79 | 30 | 1.24 | 0.13 | identical |
| synth_panel_n10000 | 4,000 |  | 4 | 3 | 7.98 | 0.33 | 0.3 | 1.91 | 24.2 | 1.28 | 0.13 | identical |
| synth_panel_n50000 | 4,000 |  | 3 | 3 | 7.11 | 0.25 | 0.22 | 1.8 | 28.4 | 1.23 | 0.13 | identical |

## Stock susieR linked to OpenBLAS

PIP difference: stock on OpenBLAS against stock on the reference BLAS (which susie_fast --exact equals).

| region | variants | reference BLAS s | OpenBLAS 1 thread s | OpenBLAS 4 threads s | susie_fast 1 thread s | susie_fast 4 threads s | largest PIP difference |
| --- | --- | --- | --- | --- | --- | --- | --- |
| size_ldl_sort1_w400000 | 1,088 | 8.75 | 8.88 | 7.76 | 0.4 | 0.4 | 1.3e-15 |
| size_ldl_sort1_w800000 | 2,229 | 26 | 23.6 | 21.1 | 1.04 | 1.04 | 4.4e-12 |
| size_ldl_sort1_w1500000 | 4,260 | 83.7 | 76.1 | 65.1 | 1.72 | 1.67 | 9.3e-13 |
| size_ldl_sort1_w2500000 | 7,047 | 216 | 191 | 151 | 3.27 | 2.86 | 9.3e-13 |
| size_ldl_sort1_w4000000 | 12,097 | 643 | 515 | 408 | 7.44 | 5.61 | 1.2e-09 |
| synth_size_p8000 | 8,000 | 20.4 | 19 | 17.5 | 1.08 | 0.62 | 0.0e+00 |

## Totals

* Regions fitted by both programs: 92. Stock susieR 9,277 s in total, susie_fast 380 s (one thread): 24.4 times.
* Ratio per region: smallest 10, median 24.6, largest 183.
* Exact mode against stock susieR: 92 of 92 regions identical (PIPs to the last bit, credible sets, coverage).
* Regions stock susieR did not finish (memory limit of 12 GB): 5 (hard_mhc_ldl_1mb, hard_mhc_blood_hla_dqa1_2mb, hard_mhc_ldl_2mb, mhc_blood_HLA-DRB1, mhc_blood_HLA-DQA1).
* Regions where the default mode differs from the exact mode: PIPs in 11 (largest difference 1e-09), coverage of 21 credible sets in 8 regions.

## The LD matrix, plink2 against susie_fast ld, one thread

CPU seconds (the share the data sit on makes wall time noisy). All matrices byte-identical: TRUE 

| region | variants | plink2 CPU s | susie_fast CPU s | plink2 GB | susie_fast GB |
| --- | --- | --- | --- | --- | --- |
| size_ldl_sort1_w50000 | 168 | 0.39 | 0.23 | 0.13 | 0.23 |
| size_ldl_sort1_w200000 | 516 | 0.38 | 0.25 | 0.12 | 0.23 |
| size_tc_ldlr_w400000 | 1,392 | 0.44 | 0.12 | 0.05 | 0.08 |
| mhc_ldl_28500000 | 2,100 | 0.58 | 0.3 | 0.11 | 0.19 |
| refine_liver_sort1_1mb | 2,557 | 0.74 | 0.45 | 0.15 | 0.25 |
| hard_apoe_ldl_1mb_L50 | 3,755 | 1.1 | 0.43 | 0.10 | 0.18 |
| synth_ld_rho0.999 | 4,000 | 3.65 | 1.19 | 0.09 | 0.15 |
| synth_signals_k5_L10 | 4,000 | 12.7 | 4.34 | 0.13 | 0.20 |
| hard_allpanel_ldl_sort1_1500kb | 6,108 | 5.26 | 2.31 | 0.30 | 0.61 |
| mhc_ldl_29500000 | 8,039 | 3.88 | 1.82 | 0.33 | 0.67 |
| mhc_blood_HLA-B | 11,884 | 8.07 | 3.81 | 0.64 | 1.27 |
| hard_mhc_ldl_2mb | 20,039 | 22.4 | 10.6 | 1.66 | 3.31 |

Sum over 97 regions: plink2 415 CPU s, susie_fast 171 CPU s.

## LD step by number of people in the panel

| panel | people | variants | plink2 CPU s | susie_fast CPU s |
| --- | --- | --- | --- | --- |
| first_100 | 100 | 3,554 | 0.74 | 0.22 |
| first_250 | 250 | 3,595 | 0.8 | 0.23 |
| first_500 | 500 | 3,720 | 1 | 0.26 |
| first_1000 | 1,000 | 3,848 | 1.33 | 0.34 |
| first_2000 | 2,000 | 3,848 | 1.85 | 0.56 |
| all | 3,202 | 3,848 | 2.2 | 0.75 |
| copies_4 | 12,808 | 3,848 | 6.5 | 2.3 |
| copies_16 | 51,232 | 3,848 | 25.3 | 8.21 |

## Whole runs: from summary statistics to credible sets

Stock is tabix + fread + plink2 + susieR in one R session per run.

| set | regions | program | threads | wall s | CPU s | peak GB |
| --- | --- | --- | --- | --- | --- | --- |
| adipose | 1 | susie_fast_default | 1 | 5.29 | 4.54 | 0.48 |
| adipose | 1 | susie_fast_default | 4 | 3.11 | 5.05 | 0.48 |
| adipose | 1 | susie_fast_exact | 1 | 5.33 | 4.46 | 0.48 |
| adipose | 1 | susie_fast_exact | 4 | 2.98 | 5.1 | 0.48 |
| adipose | 10 | susie_fast_default | 1 | 10.4 | 6.31 | 1.21 |
| adipose | 10 | susie_fast_default | 4 | 6 | 6.76 | 1.28 |
| adipose | 10 | susie_fast_exact | 1 | 10.24 | 6.18 | 1.21 |
| adipose | 10 | susie_fast_exact | 4 | 6 | 6.8 | 1.28 |
| adipose | 100 | susie_fast_default | 1 | 59.41 | 47.77 | 2.61 |
| adipose | 100 | susie_fast_default | 4 | 23.37 | 52.74 | 2.96 |
| adipose | 100 | susie_fast_exact | 1 | 58.98 | 47.99 | 2.61 |
| adipose | 100 | susie_fast_exact | 4 | 22.28 | 53.28 | 2.93 |
| adipose | 300 | stock | 1 | 1,368 | 1,279 | 10.46 |
| adipose | 300 | susie_fast_default | 1 | 143 | 124 | 3.11 |
| adipose | 300 | susie_fast_default | 4 | 52.35 | 138 | 3.45 |
| adipose | 300 | susie_fast_exact | 1 | 143 | 124 | 3.10 |
| adipose | 300 | susie_fast_exact | 4 | 50.24 | 137 | 3.51 |
| blood | 1 | stock | 1 | 10.63 | 9.31 | 1.02 |
| blood | 1 | susie_fast_default | 1 | 2.74 | 0.85 | 0.11 |
| blood | 1 | susie_fast_default | 4 | 1.53 | 0.93 | 0.11 |
| blood | 1 | susie_fast_exact | 1 | 1.94 | 0.86 | 0.11 |
| blood | 1 | susie_fast_exact | 4 | 1.93 | 0.91 | 0.11 |
| blood | 3 | susie_fast_default | 1 | 6.43 | 1.38 | 0.31 |
| blood | 3 | susie_fast_default | 4 | 5.97 | 1.48 | 0.32 |
| blood | 3 | susie_fast_exact | 1 | 5.38 | 1.39 | 0.31 |
| blood | 3 | susie_fast_exact | 4 | 4.14 | 1.46 | 0.32 |
| blood | 10 | stock | 1 | 49.77 | 30.85 | 1.31 |
| blood | 10 | susie_fast_default | 1 | 9.92 | 3.23 | 0.88 |
| blood | 10 | susie_fast_default | 4 | 12.29 | 3.26 | 0.95 |
| blood | 10 | susie_fast_exact | 1 | 14.87 | 3.17 | 0.88 |
| blood | 10 | susie_fast_exact | 4 | 12.39 | 3.29 | 0.95 |
| blood | 30 | susie_fast_default | 1 | 28.64 | 7.98 | 2.15 |
| blood | 30 | susie_fast_default | 4 | 22.89 | 7.98 | 2.25 |
| blood | 30 | susie_fast_exact | 1 | 30.14 | 8.07 | 2.15 |
| blood | 30 | susie_fast_exact | 4 | 14.11 | 8 | 2.20 |
| blood | 100 | stock | 1 | 384 | 289 | 3.36 |
| blood | 100 | susie_fast_default | 1 | 36.01 | 21.62 | 2.42 |
| blood | 100 | susie_fast_default | 4 | 25.38 | 22.08 | 2.49 |
| blood | 100 | susie_fast_exact | 1 | 35.6 | 21.45 | 2.42 |
| blood | 100 | susie_fast_exact | 4 | 15.71 | 22.23 | 2.50 |
| blood | 300 | susie_fast_default | 1 | 97.88 | 64.3 | 2.82 |
| blood | 300 | susie_fast_default | 4 | 50.14 | 66.59 | 2.97 |
| blood | 300 | susie_fast_exact | 1 | 86.53 | 64.46 | 2.82 |
| blood | 300 | susie_fast_exact | 4 | 28.9 | 66.86 | 2.98 |
| blood | 1,000 | stock | 1 | 3,018 | 2,379 | 10.84 |
| blood | 1,000 | susie_fast_default | 1 | 243 | 188 | 3.13 |
| blood | 1,000 | susie_fast_default | 4 | 103 | 194 | 4.14 |
| blood | 1,000 | susie_fast_exact | 1 | 232 | 189 | 3.15 |
| blood | 1,000 | susie_fast_exact | 4 | 89 | 194 | 3.28 |
| gwas | 1 | stock | 1 | 6.01 | 4.77 | 0.47 |
| gwas | 1 | susie_fast_default | 1 | 0.7 | 0.37 | 0.20 |
| gwas | 1 | susie_fast_default | 4 | 0.51 | 0.35 | 0.20 |
| gwas | 1 | susie_fast_exact | 1 | 0.54 | 0.37 | 0.20 |
| gwas | 1 | susie_fast_exact | 4 | 0.51 | 0.35 | 0.20 |
| gwas | 3 | susie_fast_default | 1 | 7.35 | 6.08 | 0.60 |
| gwas | 3 | susie_fast_default | 4 | 6.07 | 6.26 | 0.62 |
| gwas | 3 | susie_fast_exact | 1 | 7.27 | 6 | 0.60 |
| gwas | 3 | susie_fast_exact | 4 | 6.05 | 6.1 | 0.62 |
| gwas | 10 | stock | 1 | 145 | 138 | 1.82 |
| gwas | 10 | susie_fast_default | 1 | 12.16 | 9.52 | 1.16 |
| gwas | 10 | susie_fast_default | 4 | 7.79 | 10.09 | 1.28 |
| gwas | 10 | susie_fast_exact | 1 | 12.41 | 9.56 | 1.16 |
| gwas | 10 | susie_fast_exact | 4 | 7.25 | 9.92 | 1.26 |
| gwas | 30 | susie_fast_default | 1 | 26.26 | 20.77 | 2.12 |
| gwas | 30 | susie_fast_default | 4 | 10.99 | 22.63 | 2.28 |
| gwas | 30 | susie_fast_exact | 1 | 23.61 | 18.75 | 2.02 |
| gwas | 30 | susie_fast_exact | 4 | 9.86 | 19.93 | 2.18 |
| gwas | 100 | susie_fast_default | 1 | 76.03 | 65.08 | 2.61 |
| gwas | 100 | susie_fast_default | 4 | 26.34 | 70.34 | 2.82 |
| gwas | 100 | susie_fast_exact | 1 | 72.12 | 63.04 | 2.56 |
| gwas | 100 | susie_fast_exact | 4 | 23.33 | 67.87 | 2.82 |
| gwas | 300 | susie_fast_default | 1 | 301 | 274 | 2.67 |
| gwas | 300 | susie_fast_default | 4 | 93.67 | 297 | 2.92 |
| gwas | 300 | susie_fast_exact | 1 | 273 | 252 | 2.65 |
| gwas | 300 | susie_fast_exact | 4 | 85.35 | 270 | 2.93 |
| gwas | 800 | stock | 1 | 13,179 | 12,758 | 14.98 |
| gwas | 800 | susie_fast_default | 1 | 829 | 768 | 3.32 |
| gwas | 800 | susie_fast_default | 4 | 246 | 836 | 3.89 |
| gwas | 800 | susie_fast_exact | 1 | 775 | 711 | 3.32 |
| gwas | 800 | susie_fast_exact | 4 | 243 | 767 | 3.78 |
| liver | 1 | susie_fast_default | 1 | 1.39 | 0.97 | 0.17 |
| liver | 1 | susie_fast_default | 4 | 0.87 | 0.99 | 0.17 |
| liver | 1 | susie_fast_exact | 1 | 1.32 | 0.93 | 0.17 |
| liver | 1 | susie_fast_exact | 4 | 0.89 | 0.98 | 0.17 |
| liver | 10 | susie_fast_default | 1 | 12.22 | 8.54 | 1.12 |
| liver | 10 | susie_fast_default | 4 | 5.29 | 9.27 | 1.33 |
| liver | 10 | susie_fast_exact | 1 | 11.89 | 8.49 | 1.12 |
| liver | 10 | susie_fast_exact | 4 | 5.29 | 9.41 | 1.34 |
| liver | 100 | susie_fast_default | 1 | 80.56 | 67.77 | 3.64 |
| liver | 100 | susie_fast_default | 4 | 30.01 | 75.75 | 3.76 |
| liver | 100 | susie_fast_exact | 1 | 81.18 | 67.53 | 3.64 |
| liver | 100 | susie_fast_exact | 4 | 28.66 | 75.19 | 3.73 |
| liver | 299 | stock | 1 | 1,123 | 1,069 | 10.79 |
| liver | 299 | susie_fast_default | 1 | 122 | 104 | 2.88 |
| liver | 299 | susie_fast_default | 4 | 43.46 | 118 | 3.41 |
| liver | 299 | susie_fast_exact | 1 | 120 | 104 | 2.90 |
| liver | 299 | susie_fast_exact | 4 | 42.73 | 117 | 3.48 |
| liver | 300 | susie_fast_default | 1 | 153 | 135 | 3.70 |
| liver | 300 | susie_fast_default | 4 | 53.04 | 153 | 4.62 |
| liver | 300 | susie_fast_exact | 1 | 154 | 135 | 3.70 |
| liver | 300 | susie_fast_exact | 4 | 55.1 | 152 | 4.64 |

