# Tables of the benchmarks, as Markdown.
# Usage: Rscript summarise_bench.R <results directory> > summary.md
# Reads info.tsv, timings.tsv, timings_regions.tsv, timings_ld_panel.tsv. A region that was run twice counts once (the last run).
# Times are CPU seconds (user plus system); wall-clock seconds stand beside them. Of repeated runs the least counts.
res <- commandArgs(trailingOnly = TRUE)[1]
info <- read.delim(file.path(res, "info.tsv"), check.names = FALSE)
# Rows from older validators used 15-digit coverage or had no exact output.
for (k in c("binary64_checked", "exact_coverage_identical", "cs_identical", "pip_identical_text", "max_abs_pip_diff"))
    if (!k %in% names(info)) info[[k]] <- NA
info <- info[!duplicated(info$label, fromLast = TRUE), ]
blas <- info[grepl("^openblas_", info$label), ]      # stock susieR on OpenBLAS: extra runs of regions listed elsewhere
info <- info[!grepl("^openblas_", info$label), ]
tim <- read.delim(file.path(res, "timings.tsv")); tim$cpu_s <- tim$user_s + tim$sys_s
ok <- tim[tim$exit == 0, ]
best <- aggregate(cbind(cpu_s, wall_s, maxrss_kb) ~ label + step, ok, min)
get <- function(label, step, col = "cpu_s") { v <- best[[col]][match(paste(label, step), paste(best$label, best$step))]; v }
f <- function(x, d = 3) { x <- as.numeric(x); trimws(ifelse(is.na(x), "-", ifelse(abs(x) >= 100 | x == round(x), formatC(round(x), format = "d", big.mark = ","), formatC(signif(x, d), format = "fg", digits = d)))) }
gb <- function(kb) ifelse(is.na(kb), "-", sprintf("%.2f", kb / 1e6))
md <- function(d) { cat("|", paste(names(d), collapse = " | "), "|\n|", paste(rep("---", ncol(d)), collapse = " | "), "|\n"); for (i in seq_len(nrow(d))) cat("|", paste(unlist(d[i, ]), collapse = " | "), "|\n"); cat("\n") }
yes <- function(x) !is.na(x) & as.logical(x)
same <- function(i) ifelse(!is.na(i$stock_error) & nzchar(i$stock_error), "stock failed",
                    ifelse(!yes(i$binary64_checked) | is.na(i$exact_coverage_identical), "unchecked",
                    ifelse(!is.na(i$max_abs_pip_diff) & i$max_abs_pip_diff == 0 & yes(i$pip_identical_text) &
                           yes(i$cs_identical) & yes(i$exact_coverage_identical), "identical", "DIFFERENT")))
tab <- function(i) {
    stock <- get(i$label, "stock_fit"); fast <- get(i$label, "fast_fit_t1")
    data.frame(region = i$label, variants = f(i$p, 6), L_or_args = ifelse(is.na(i$args) | i$args == "", "", i$args), iterations = i$fast_niter, sets = i$fast_n_cs,
               `stock CPU s` = f(stock), `susie_fast CPU s` = f(fast), ratio = f(stock / pmax(fast, 0.01)), `from R CPU s` = f(get(i$label, "fast_from_r")),
               `stock wall s` = f(get(i$label, "stock_fit", "wall_s")), `susie_fast wall s` = f(get(i$label, "fast_fit_t1", "wall_s")), `stock GB` = gb(get(i$label, "stock_fit", "maxrss_kb")), `susie_fast GB` = gb(get(i$label, "fast_fit_t1", "maxrss_kb")),
               `exact mode vs stock` = same(i), check.names = FALSE)
}
groups <- list("One GWAS locus, growing window (LDL cholesterol at SORT1)" = "^size_ldl_", "Three more GWAS loci (CAD 9p21, triglycerides APOA5, total cholesterol LDLR)" = "^size_(cad|tg|tc)_",
               "eQTL, growing window (SORT1 in liver and blood)" = "^size_(liver|blood)_", "Number of single effects L" = "^L_|^L2_", "Hard cases" = "^hard_",
               "The MHC in ten 500 kb windows, two GWAS" = "^mhc_(ldl|cad)_", "HLA genes, blood eQTL, 1 Mb" = "^mhc_blood_", "Refinement" = "^refine_",
               "Synthetic: variants" = "^synth_size", "Synthetic: causal variants" = "^synth_signals",
               "Synthetic: strength of LD" = "^synth_ld", "Synthetic: people in the panel" = "^synth_panel")
cat("# Benchmarks of susie_fast, one fit per region\n\nTimes are CPU seconds (user plus system) of the whole process (start, reading the LD matrix, fit, writing), the least of the repeats, one thread. Ratios are in CPU time; wall-clock seconds are beside them. \"From R\" is susie_fast called from an R session, the session included.\n\n")
for (g in names(groups)) { i <- info[grepl(groups[[g]], info$label), ]; if (nrow(i)) { cat("##", g, "\n\n"); md(tab(i)) } }

# stock on OpenBLAS, next to stock on the reference BLAS (the same region under its first label)
if (nrow(blas)) { cat("## Stock susieR linked to OpenBLAS\n\nPIP difference: stock on OpenBLAS against stock on the reference BLAS (which susie_fast --exact equals).\n\n")
    base <- sub("^openblas_", "", blas$label); base <- ifelse(base %in% info$label, base, paste0("size_", base))
    md(data.frame(region = base, variants = f(blas$p, 6), `reference BLAS CPU s` = f(get(base, "stock_fit")), `OpenBLAS CPU s` = f(get(blas$label, "stock_fit_openblas_t1")), `susie_fast CPU s` = f(get(base, "fast_fit_t1")),
                  `largest PIP difference` = sprintf("%.1e", as.numeric(blas$stock_openblas_t1_max_abs_pip_diff)), check.names = FALSE)) }

# totals over every region that both programs finished
both <- info$label[!is.na(get(info$label, "stock_fit")) & !is.na(get(info$label, "fast_fit_t1"))]
cat("## Totals\n\n")
cat(sprintf("* Regions fitted by both programs: %d. CPU time: stock susieR %s s in total, susie_fast %s s (one thread), %s times less. Wall time: %s s and %s s.\n", length(both), f(sum(get(both, "stock_fit")), 6), f(sum(get(both, "fast_fit_t1")), 6),
            f(sum(get(both, "stock_fit")) / sum(get(both, "fast_fit_t1"))), f(sum(get(both, "stock_fit", "wall_s")), 6), f(sum(get(both, "fast_fit_t1", "wall_s")), 6)))
r <- get(both, "stock_fit") / pmax(get(both, "fast_fit_t1"), 0.01)      # the clock counts in hundredths of a second
cat(sprintf("* Ratio per region, CPU time: smallest %s, median %s, largest %s.\n", f(min(r)), f(median(r)), f(max(r))))
i <- info[info$label %in% both, ]
cat(sprintf("* Exact mode against stock susieR: %d of %d regions identical (PIPs to the last bit, credible sets, coverage).\n", sum(same(i) == "identical"), nrow(i)))
cat(sprintf("* Regions stock susieR did not finish (memory limit of 12 GB): %d (%s).\n", sum(same(info) == "stock failed"), paste(info$label[same(info) == "stock failed"], collapse = ", ")))
cat(sprintf("* Regions where the default mode differs from the exact mode: PIPs in %d (largest difference %.2g), coverage of %d credible sets in %d regions.\n\n",
            sum(info$default_max_abs_pip_diff > 0, na.rm = TRUE), max(info$default_max_abs_pip_diff, na.rm = TRUE), sum(info$n_cs_coverage_corrected, na.rm = TRUE), sum(info$n_cs_coverage_corrected > 0, na.rm = TRUE)))

# LD step
ld <- aggregate(cbind(wall_s, cpu_s, maxrss_kb) ~ label + step, ok[ok$step %in% c("plink2_ld", "fast_ld") & !grepl("^openblas_", ok$label), ], min)
w <- reshape(ld, idvar = "label", timevar = "step", direction = "wide"); w$p <- info$p[match(w$label, info$label)]; w <- w[order(w$p), ]
cat("## The LD matrix, plink2 against susie_fast ld, one thread\n\nCPU seconds. All matrices byte-identical:", all(info$ld_identical == "yes"), "\n\n")
k <- w[round(seq(1, nrow(w), length.out = min(12, nrow(w)))), ]
md(data.frame(region = k$label, variants = f(k$p, 6), `plink2 CPU s` = f(k$cpu_s.plink2_ld), `susie_fast CPU s` = f(k$cpu_s.fast_ld), `plink2 GB` = gb(k$maxrss_kb.plink2_ld), `susie_fast GB` = gb(k$maxrss_kb.fast_ld), check.names = FALSE))
cat(sprintf("Sum over %d regions: plink2 %s CPU s, susie_fast %s CPU s.\n\n", nrow(w), f(sum(w$cpu_s.plink2_ld), 5), f(sum(w$cpu_s.fast_ld), 5)))

p <- file.path(res, "timings_ld_panel.tsv")
if (file.exists(p)) { d <- read.delim(p); d$cpu_s <- d$user_s + d$sys_s; b <- aggregate(cbind(cpu_s, maxrss_kb) ~ panel + samples + variants + step, d, min)
    w <- reshape(b, idvar = c("panel", "samples", "variants"), timevar = "step", direction = "wide"); w <- w[order(w$samples), ]
    cat("## LD step by number of people in the panel\n\n")
    md(data.frame(panel = w$panel, people = f(w$samples, 6), variants = f(w$variants, 6), `plink2 CPU s` = f(w$cpu_s.plink2_ld), `susie_fast CPU s` = f(w$cpu_s.fast_ld), check.names = FALSE)) }

# whole runs
p <- file.path(res, "timings_regions.tsv")
if (file.exists(p)) { d <- read.delim(p); d <- d[d$exit == 0, ]; d$cpu_s <- d$user_s + d$sys_s; b <- aggregate(cbind(cpu_s, wall_s, maxrss_kb) ~ n_regions + program + threads, d, min)
    b$set <- sub("_[0-9]+$", "", b$n_regions); b$n <- as.numeric(sub(".*_", "", b$n_regions)); b <- b[order(b$set, b$n, b$program, b$threads), ]
    cat("## Whole runs: from summary statistics to credible sets\n\nStock is tabix + fread + plink2 + susieR in one R session per run.\n\n")
    md(data.frame(set = b$set, regions = f(b$n, 6), program = b$program, threads = b$threads, `CPU s` = f(b$cpu_s, 4), `wall s` = f(b$wall_s, 4), `peak GB` = gb(b$maxrss_kb), check.names = FALSE)) }
