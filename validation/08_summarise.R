# Tables of the equivalence campaign from the per-chunk comparison files of 04_compare_fast.R.
# Usage: Rscript 08_summarise.R <out dir> <label=compare_dir> [<label=compare_dir> ...]
suppressPackageStartupMessages({library(data.table); library(dplyr)})
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
sets <- strsplit(a[-1], "=")
d <- bind_rows(lapply(sets, function(s) {
    files <- list.files(s[2], "^compare_.*\\.tsv\\.gz$", full.names = TRUE)
    bind_rows(lapply(files, fread, data.table = FALSE)) %>% mutate(dataset = s[1])
}))
reg <- d %>% distinct(dataset, region_id, .keep_all = TRUE)
ok <- d %>% filter(status == "ok")
# stock fits abandoned at the time limit of stage 1 have no result to compare with
timed_out <- ok %>% filter(is.na(identical))
fwrite(timed_out, file.path(out, "stock_timeouts.tsv"), sep = "\t")
ok <- ok %>% filter(!is.na(identical))
okreg <- reg %>% filter(status == "ok")
cat("\n== regions ==\n")
regions <- reg %>% group_by(dataset) %>% summarise(regions = n(), fitted = sum(status == "ok"), LD_identical_to_plink2 = sum(ld_identical, na.rm = TRUE),
    LD_entries_compared = sum(as.numeric(p)^2, na.rm = TRUE), median_variants = median(p, na.rm = TRUE), max_variants = max(p, na.rm = TRUE)) %>% as.data.frame()
print(regions); fwrite(regions, file.path(out, "regions.tsv"), sep = "\t")
cat("\n== regions by status of stage 1 ==\n")
statuses <- reg %>% count(dataset, status, name = "regions") %>% as.data.frame()
print(statuses); fwrite(statuses, file.path(out, "region_status.tsv"), sep = "\t")
cat("\n== fits by dataset and susieR version ==\n")
fits <- ok %>% group_by(dataset, susier) %>% summarise(fits = n(), identical = sum(identical), different = sum(!identical), stock_stopped_with_error = sum(stock_error),
    not_converged = sum(!converged, na.rm = TRUE), with_credible_sets = sum(n_cs > 0, na.rm = TRUE), sets_over_100_variants = sum(max_cs > 100, na.rm = TRUE),
    .groups = "drop") %>% as.data.frame()
print(fits); fwrite(fits, file.path(out, "fits.tsv"), sep = "\t")
cat("\n== fits by configuration ==\n")
cfg <- ok %>% group_by(config) %>% summarise(fits = n(), identical = sum(identical), different = sum(!identical), stock_stopped_with_error = sum(stock_error),
    stock_hours = sum(stock_s) / 3600, susie_fast_hours = sum(fast_s, na.rm = TRUE) / 3600) %>% mutate(speedup = stock_hours / susie_fast_hours) %>% as.data.frame()
print(cfg, digits = 4); fwrite(cfg, file.path(out, "configurations.tsv"), sep = "\t")
cat("\n== time of one fit (default configuration), by number of variants ==\n")
tim <- ok %>% filter(config == "default") %>% mutate(variants = cut(p, c(0, 500, 1000, 2000, 3000, 5000, 8000, 20000), dig.lab = 5)) %>% group_by(dataset, variants) %>%
    summarise(fits = n(), stock_susieR_median_s = median(stock_s), susie_fast_median_s = median(fast_s, na.rm = TRUE), stock_total_h = sum(stock_s) / 3600,
              susie_fast_total_h = sum(fast_s, na.rm = TRUE) / 3600, .groups = "drop") %>% mutate(speedup_total = stock_total_h / susie_fast_total_h) %>% as.data.frame()
print(tim, digits = 3); fwrite(tim, file.path(out, "fit_time.tsv"), sep = "\t")
cat("\n== time of one LD matrix, by number of variants ==\n")
ldt <- okreg %>% mutate(variants = cut(p, c(0, 500, 1000, 2000, 3000, 5000, 8000, 20000), dig.lab = 5)) %>% group_by(dataset, variants) %>%
    summarise(regions = n(), plink2_median_s = median(plink_s), susie_fast_median_s = median(fast_ld_s), plink2_total_h = sum(plink_s) / 3600,
              susie_fast_total_h = sum(fast_ld_s) / 3600, .groups = "drop") %>% mutate(speedup_total = plink2_total_h / susie_fast_total_h) %>% as.data.frame()
print(ldt, digits = 3); fwrite(ldt, file.path(out, "ld_time.tsv"), sep = "\t")
bad <- ok %>% filter(!identical)
fwrite(bad, file.path(out, "different_fits.tsv"), sep = "\t")
cat(sprintf("\nstock fits abandoned at the time limit and not compared: %d\n", nrow(timed_out)))
cat(sprintf("\nTOTAL: %d regions, %d fitted, %d fits compared, %d identical, %d different; LD identical for %d of %d regions; stock %.0f CPU-hours, susie_fast %.1f\n",
            nrow(reg), nrow(okreg), nrow(ok), sum(ok$identical), nrow(bad), sum(okreg$ld_identical), nrow(okreg), sum(ok$stock_s) / 3600, sum(ok$fast_s, na.rm = TRUE) / 3600))
