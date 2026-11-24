# Synthetic regions, including edge cases, run under every configuration against stock susieR.
# Usage: Rscript 01_synthetic.R <first_seed> <last_seed> <out.tsv>   (susieR version = the one on .libPaths)
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "compare_lib.R")); source(file.path(here, "configs.R")); source(file.path(here, "synthetic_regions.R"))
load_susier()
a <- commandArgs(trailingOnly = TRUE)
seeds <- as.integer(a[1]):as.integer(a[2])
res <- do.call(rbind, lapply(seeds, function(seed) {
    r <- one_region(seed)
    cfgs <- make_configs(r$z, r$n, seed)
    do.call(rbind, lapply(names(cfgs), function(nm) {
        args <- cfgs[[nm]]
        stock <- run_stock(args, r$R, seed = seed)
        dir <- tempfile("sf_")
        fast <- run_fast(args, r$R, seed = seed, dir = dir)
        unlink(dir, recursive = TRUE)
        cmp <- compare_fits(stock, fast)
        bad <- sum(cmp[setdiff(names(cmp), "both_error")], na.rm = TRUE) + sum(is.na(cmp))
        data.frame(seed = seed, kind = r$kind, p = r$p, n = r$n, config = nm, both_error = cmp[["both_error"]],
                   identical = bad == 0, niter = if (is.null(stock$error)) stock$niter else NA,
                   n_cs = if (is.null(stock$error)) length(stock$sets$cs) else NA,
                   # how far apart the two are when they are not identical (R on an optimised BLAS)
                   pip_maxdiff = if (is.null(stock$error) && is.null(fast$error) && length(stock$pip) == length(fast$pip)) max(abs(stock$pip - fast$pip)) else NA,
                   same_sets = if (is.null(stock$error) && is.null(fast$error)) identical(lapply(unname(stock$sets$cs), as.integer), lapply(fast$sets, function(f) f$cs)) else NA,
                   detail = if (bad == 0) "" else paste(names(cmp)[is.na(cmp) | cmp != 0], collapse = ","),
                   stock_error = if (is.null(stock$error)) "" else substr(squash(stock$error), 1, 60),
                   fast_error = if (is.null(fast$error)) "" else substr(squash(fast$error), 1, 60),
                   stock_s = stock$seconds, fast_s = fast$seconds)
    }))
}))
write.table(res, a[3], sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("susieR %s: %d fits, %d identical, %d not\n", packageVersion("susieR"), nrow(res), sum(res$identical), sum(!res$identical)))
