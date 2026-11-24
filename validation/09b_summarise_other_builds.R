# Summary of the second-installation check: the per-chunk tables of 09_other_r_builds.R.
# Usage: Rscript 09b_summarise_other_builds.R <label=dir/prefix> [<label=dir/prefix> ...]
# e.g.   Rscript 09b_summarise_other_builds.R reference=out/reference_ openblas=out/openblas_
suppressPackageStartupMessages({library(data.table); library(dplyr)})
sets <- strsplit(commandArgs(trailingOnly = TRUE), "=")
d <- bind_rows(lapply(sets, function(s) {
    files <- list.files(dirname(s[2]), paste0("^", basename(s[2]), ".*\\.tsv$"), full.names = TRUE)
    bind_rows(lapply(files, fread, data.table = FALSE)) %>% mutate(build = s[1])
}))
cat("\n== susie_fast against stock susieR in the same installation ==\n")
d %>% group_by(build) %>% summarise(regions = n_distinct(region_id), fits = n(), stock_stopped_with_error = sum(stock_error), same_error = sum(stock_error & fast_error),
    identical = sum(identical), compared_pips = sum(!is.na(pip_maxdiff)), pip_diff_median = median(pip_maxdiff, na.rm = TRUE),
    pip_diff_q99 = quantile(pip_maxdiff, 0.99, na.rm = TRUE), pip_diff_max = max(pip_maxdiff, na.rm = TRUE), pip_diff_above_1e6 = sum(pip_maxdiff > 1e-6, na.rm = TRUE),
    different_sets = sum(!same_sets, na.rm = TRUE), different_niter = sum(!same_niter, na.rm = TRUE), same_sets = sum(same_sets, na.rm = TRUE)) %>%
    as.data.frame() %>% print(digits = 3)
cat("\n== by configuration ==\n")
d %>% group_by(build, config) %>% summarise(fits = n(), identical = sum(identical), pip_diff_max = max(c(pip_maxdiff, -Inf), na.rm = TRUE),
    different_sets = sum(!same_sets, na.rm = TRUE), .groups = "drop") %>% as.data.frame() %>% print(digits = 3)
cat("\n== stock susieR in this installation against stock susieR of stage 1 (another machine or C library) ==\n")
d %>% filter(!is.na(stock_identical_to_stage1)) %>% group_by(build) %>% summarise(fits = n(), bit_identical = sum(stock_identical_to_stage1)) %>% as.data.frame() %>% print()
d %>% filter(config == "default", !is.na(stock_pip_maxdiff_to_stage1)) %>% group_by(build) %>%
    summarise(default_fits = n(), pip_diff_median = median(stock_pip_maxdiff_to_stage1), pip_diff_q99 = quantile(stock_pip_maxdiff_to_stage1, 0.99),
              pip_diff_max = max(stock_pip_maxdiff_to_stage1), same_sets = sum(stock_same_sets_as_stage1)) %>% as.data.frame() %>% print(digits = 3)
