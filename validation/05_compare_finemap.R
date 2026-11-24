# End-to-end check of `susie_fast finemap`: its regions, variants, PIPs and credible sets against
# the stock default fits kept by stage 1 (03_stock_reference.R), which were built by tabix,
# fread, plink2 and susieR. The fit itself is compared bit for bit elsewhere (04); this checks
# everything around it: which variants are used, their order and orientation, n, and the output.
# PIPs are compared to 1e-13 relative because they pass through text here.
#
# Usage: Rscript 05_compare_finemap.R <stock_dir> <finemap out prefix> <susieR version> <out.tsv>
# finemap must have been run with --all-variants --number-parsing fread --allele-match first
# --susier-version <version>. Stage 1 matches a row to the first panel variant with its two
# alleles, which is what --allele-match first does; under the default (exact) a region with an
# insertion and a deletion at one position can use other variants than stage 1 did.
suppressPackageStartupMessages({library(data.table); library(dplyr)})
a <- commandArgs(trailingOnly = TRUE)
stock <- unlist(lapply(list.files(a[1], "^stock_.*\\.rds$", full.names = TRUE), readRDS), recursive = FALSE)
ver <- a[3]
reg <- fread(paste0(a[2], ".regions.tsv"), data.table = FALSE)
vars <- fread(paste0(a[2], ".variants.tsv.gz"), data.table = FALSE)
sets <- fread(paste0(a[2], ".cs.tsv"), data.table = FALSE)
vars_by <- split(vars, vars$region_id); sets_by <- split(sets, sets$region_id)
res <- bind_rows(lapply(stock, function(s) {
    r <- reg %>% filter(region_id == s$region_id)
    if (!nrow(r)) return(data.frame(region_id = s$region_id, in_finemap = FALSE))
    out <- data.frame(region_id = s$region_id, in_finemap = TRUE, stock_status = s$status, new_status = r$status)
    d <- s$default_fit[[ver]]
    if (s$status != "ok" || is.null(d)) return(out)
    v <- vars_by[[s$region_id]]
    if (is.null(v)) return(cbind(out, same_variants = FALSE))
    same_ids <- identical(v$panel_id, s$ids)
    cs_stock <- if (length(d$cs)) paste(names(d$cs), vapply(d$cs, paste, "", collapse = ","), sep = ":") else character(0)
    cs_new <- if (same_ids) {
        m <- lapply(strsplit(v$cs, ","), function(x) x[x != "NA" & !is.na(x)])
        nm <- unique(unlist(m)); nm <- nm[order(match(nm, sets_by[[s$region_id]]$cs))]
        vapply(nm, function(k) paste(k, paste(which(vapply(m, function(x) k %in% x, TRUE)), collapse = ","), sep = ":"), "")
    } else character(0)
    cbind(out, same_variants = same_ids, same_n = r$n == s$n, same_z = same_ids && all(abs(v$z * ifelse(v$flipped, -1, 1) - s$z) <= 1e-13 * abs(s$z)),
          pip_max_rel = if (same_ids) max(abs(v$pip - d$pip) / pmax(abs(d$pip), 1e-300)) else NA,
          same_sets = identical(unname(cs_new), cs_stock), same_niter = r$niter == d$niter, same_converged = r$converged == d$converged)
}))
fwrite(res, a[4], sep = "\t")
ok <- res %>% filter(in_finemap, stock_status == "ok", !is.na(same_variants))
cat(sprintf("%d regions; status agrees for %d; of %d fitted: same variants %d, same n %d, same z %d, same sets %d, same iterations %d, largest relative PIP difference %.2g\n",
            nrow(res), sum(res$stock_status == res$new_status | (res$stock_status != "ok" & res$new_status != "ok"), na.rm = TRUE), nrow(ok),
            sum(ok$same_variants), sum(ok$same_n), sum(ok$same_z), sum(ok$same_sets), sum(ok$same_niter), max(ok$pip_max_rel, na.rm = TRUE)))
