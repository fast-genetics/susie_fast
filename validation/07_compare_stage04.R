# The original production run this tool was written for (491,682 loci fine-mapped with plink2 +
# susieR 0.12.35 in August 2026, INTERVAL panel) against the same loci through
# `susie_fast finemap --refit-L1-if-not-converged --purity-from-ld --number-parsing fread
#  --allele-match first --susier-version 0.12.35`. The stored results are text with 15 significant digits, so numbers
# are compared to a relative 1e-14. The inputs of this comparison are not public.
#
# Usage: Rscript 07_compare_stage04.R <stock 04_susie dir> <new out dir> <out dir>
suppressPackageStartupMessages({library(data.table); library(dplyr)})
a <- commandArgs(trailingOnly = TRUE)
S <- a[1]; N <- a[2]; out <- a[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
same <- function(x, y) (is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & (x == y | abs(x - y) <= 1e-14 * pmax(abs(x), abs(y))))
rd <- function(f) if (file.exists(f)) fread(f, data.table = FALSE, na.strings = "NA") else NULL
one <- function(id) {
    tag <- sprintf("task%05d", id)
    nl <- rd(file.path(N, paste0(tag, "_stock.regions.tsv")))
    if (is.null(nl)) return(NULL)
    ol <- rd(file.path(S, sprintf("loci_%s.tsv", tag)))
    l <- ol %>% inner_join(nl %>% select(locus_id, status, n_sumstats, n_panel, n_used, n_flipped, max_abs_z, converged, niter, fitted_L, n_cs,
                                         seconds_sumstats, seconds_ld, seconds_susie), by = "locus_id", suffix = c("", ".new"))
    num <- function(x) as.numeric(x)
    locus_ok <- l$status == l$status.new & same(num(l$n_ss_window), num(l$n_sumstats)) & same(num(l$n_panel_window), num(l$n_panel)) &
        same(num(l$n_used), num(l$n_used.new)) & same(num(l$n_flipped), num(l$n_flipped.new)) & same(l$max_abs_z, l$max_abs_z.new) &
        same(num(l$converged), num(l$converged.new)) & same(num(l$n_iter), num(l$niter)) & same(num(l$fitted_L), num(l$fitted_L.new)) & same(num(l$n_cs), num(l$n_cs.new))
    oc <- rd(file.path(S, sprintf("cs_%s.tsv", tag))); nc <- rd(file.path(N, paste0(tag, "_stock.cs.tsv")))
    wc <- rd(file.path(N, paste0(tag, "_own.cs.tsv")))
    ov <- rd(file.path(S, sprintf("cs_variants_%s.tsv.gz", tag))); nv <- rd(file.path(N, paste0(tag, "_stock.variants.tsv.gz")))
    n0 <- function(x) if (is.null(x)) 0L else nrow(x)
    st <- data.frame(task = id, loci_stock = nrow(ol), loci_new = nrow(nl), loci_joined = nrow(l), loci_differ = sum(!locus_ok),
                     sets_stock = n0(oc), sets_new = n0(nc), sets_unmatched = 0L, sets_differ = 0L, members_stock = n0(ov), members_new = n0(nv),
                     members_unmatched = 0L, pip_differ = 0L, pip_max_rel = 0, coverage_not_own = 0L,
                     stock_s = sum(ol$elapsed_s), new_s = sum(nl$seconds_sumstats + nl$seconds_ld + nl$seconds_susie))
    if (n0(oc) + n0(nc) > 0) {
        if (n0(oc) == 0 || n0(nc) == 0) { st$sets_unmatched <- max(n0(oc), n0(nc)) } else {
            k <- oc %>% full_join(nc, by = c("locus_id" = "region_id", "cs"))
            v <- ov %>% full_join(nv, by = c("locus_id" = "region_id", "cs", "panel_id"))
            both <- v %>% filter(!is.na(pip.x), !is.na(pip.y))
            own <- nc %>% inner_join(wc, by = c("region_id", "cs"), suffix = c("", ".own"))
            st$sets_unmatched <- sum(is.na(k$cs_size) | is.na(k$size))
            st$sets_differ <- sum(!(same(num(k$cs_size), num(k$size)) & same(k$cs_coverage, k$coverage) & same(k$purity_min_abs_corr, k$min_abs_corr) &
                                    same(k$purity_mean_abs_corr, k$mean_abs_corr) & k$top_snp == k$top_id & same(k$top_pip.x, k$top_pip.y)), na.rm = TRUE)
            st$members_unmatched <- sum(is.na(v$pip.x) | is.na(v$pip.y))
            st$pip_differ <- sum(!same(both$pip.x, both$pip.y) | !same(both$z.x, both$z.y) | both$flipped.x != both$flipped.y)
            st$pip_max_rel <- max(c(0, abs(both$pip.x - both$pip.y) / pmax(both$pip.x, both$pip.y)))
            st$coverage_not_own <- sum(abs(own$coverage - own$coverage.own) > 1e-12)
        }
    }
    list(st = st, bad = l[!locus_ok, c("task", "locus_id")])
}
res <- lapply(1:629, one); res <- res[!vapply(res, is.null, TRUE)]
st <- bind_rows(lapply(res, `[[`, "st"))
fwrite(st, file.path(out, "task_summary.tsv"), sep = "\t")
fwrite(bind_rows(lapply(res, `[[`, "bad")), file.path(out, "locus_differences.tsv"), sep = "\t")
tot <- st %>% summarise(tasks = n(), across(c(loci_stock, loci_new, loci_joined, loci_differ, sets_stock, sets_new, sets_unmatched, sets_differ, members_stock,
    members_new, members_unmatched, pip_differ, coverage_not_own), sum), pip_max_rel = max(pip_max_rel), stock_locus_hours = sum(stock_s) / 3600, new_thread_hours = sum(new_s) / 3600)
print(t(tot))
