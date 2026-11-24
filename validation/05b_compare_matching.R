# How often do the two ways of matching summary statistics to the panel differ?
# `susie_fast finemap --allele-match first` (the first panel variant with the row's two alleles,
# as the stage-1 script and many pipelines do) against the default `exact` (the panel variant
# with the row's REF and ALT), both run with --all-variants on the same regions.
#
# Usage: Rscript 05b_compare_matching.R <prefix of the 'first' run> <prefix of the 'exact' run> <out.tsv>
suppressPackageStartupMessages({library(data.table); library(dplyr)})
a <- commandArgs(trailingOnly = TRUE)
regions <- function(prefix) fread(paste0(prefix, ".regions.tsv"), data.table = FALSE) %>% select(region_id, status, n_used, n_flipped, n_cs, message)
used <- function(prefix) fread(paste0(prefix, ".variants.tsv.gz"), select = c("region_id", "panel_id", "flipped"), data.table = FALSE)
r <- regions(a[1]) %>% inner_join(regions(a[2]), by = "region_id", suffix = c("_first", "_exact"))
v_first <- used(a[1]); v_exact <- used(a[2])
other <- bind_rows(anti_join(v_first, v_exact, by = c("region_id", "panel_id", "flipped")), anti_join(v_exact, v_first, by = c("region_id", "panel_id", "flipped"))) %>%
    count(region_id, name = "variants_matched_differently")
r <- r %>% left_join(other, by = "region_id") %>% mutate(variants_matched_differently = coalesce(variants_matched_differently, 0L))
fwrite(r, a[3], sep = "\t")
both <- r %>% filter(status_first == "ok", status_exact == "ok")
cat(sprintf("%d regions; fitted by both: %d, of which %d use the same variants and %d differ (median %g variants of a region, same number of credible sets in %d)\n",
            nrow(r), nrow(both), sum(both$variants_matched_differently == 0), sum(both$variants_matched_differently > 0),
            median(both$variants_matched_differently[both$variants_matched_differently > 0]),
            sum(both$n_cs_first[both$variants_matched_differently > 0] == both$n_cs_exact[both$variants_matched_differently > 0])))
cat(sprintf("not fitted with 'first' because two rows claim one panel variant (duplicate_variant): %d, of which fitted with 'exact': %d\n",
            sum(r$status_first == "duplicate_variant"), sum(r$status_first == "duplicate_variant" & r$status_exact == "ok")))
cat(sprintf("regions fitted with 'exact' in which panel variants were left out as ambiguous: %d\n", sum(r$status_exact == "ok" & !is.na(r$message_exact) & r$message_exact != "")))
