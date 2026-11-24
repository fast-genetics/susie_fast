# How far is susie_fast from stock susieR in an R installation other than the reference one?
# R linked against an optimised BLAS (OpenBLAS, MKL) sums matrix products in a different order
# than R's reference BLAS, so susieR itself returns slightly different last digits there. This
# script runs stock susieR in whatever R it is started from and susie_fast on the same regions
# (inputs from stage 1, 03_stock_reference.R) and reports the largest PIP difference and
# whether the credible sets are the same. It also compares stock susieR here with stock susieR
# as it ran in stage 1 (another machine, another maths library), fit by fit.
#
# Usage: Rscript 09_other_r_builds.R <stock_dir> <chunk> <out.tsv> [config,config,...]
# Environment: PANEL ("{chr}" in it for per-chromosome filesets), SUSIE_FAST_BIN, SUSIER_LIB, SCRATCH.
suppressPackageStartupMessages({library(data.table); library(dplyr)})
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "compare_lib.R")); source(file.path(here, "configs.R"))
a <- commandArgs(trailingOnly = TRUE)
only <- if (length(a) > 3) strsplit(a[4], ",")[[1]] else c("default", "L1", "L20", "est_resid_var", "prior_method_EM", "no_n", "null_weight_0.1", "refine", "coverage_0.99")
ver <- load_susier()
stock <- readRDS(file.path(a[1], sprintf("stock_%05d.rds", as.integer(a[2]))))
tmp <- tempfile("blas_", tmpdir = Sys.getenv("SCRATCH", tempdir())); dir.create(tmp, recursive = TRUE)
res <- bind_rows(lapply(stock, function(s) {
    if (s$status != "ok") return(NULL)
    writeLines(s$ids, file.path(tmp, "ids.txt"))
    system2(fast_bin(), c("ld", "--bfile", gsub("{chr}", sub("^chr", "", s$chr), Sys.getenv("PANEL"), fixed = TRUE), "--region", sprintf("%s:%d-%d", s$chr, s$start, s$end), "--variants", file.path(tmp, "ids.txt"),
                          "--maf", "0.01", "--out", file.path(tmp, "r"), "--threads", "1"), stdout = FALSE, stderr = FALSE)
    ld_file <- file.path(tmp, "r.ld.f32")
    ld <- matrix(readBin(ld_file, "numeric", size = 4, n = s$p^2), s$p, s$p)
    cfgs <- make_configs(s$z, s$n, s$config_seed)
    bind_rows(lapply(intersect(only, names(cfgs)), function(nm) {
        st <- run_stock(cfgs[[nm]], ld, seed = 1)
        fa <- run_fast(cfgs[[nm]], ld_file, seed = 1, version = ver, dir = file.path(tmp, "fit"))
        both <- is.null(st$error) && is.null(fa$error)
        # the same stock fit as computed in stage 1, on the machine and R installation of stage 1
        there <- s$fits %>% filter(susier == ver, config == nm)
        there_fit <- if (nm == "default") s$default_fit[[ver]] else NULL
        data.frame(region_id = s$region_id, p = s$p, susier = ver, config = nm, identical = fit_digest(st) == fit_digest(fa),
                   stock_identical_to_stage1 = if (nrow(there)) fit_digest(st) == there$digest[1] else NA,
                   stock_pip_maxdiff_to_stage1 = if (!is.null(there_fit) && is.null(st$error)) max(abs(st$pip - there_fit$pip)) else NA,
                   stock_same_sets_as_stage1 = if (!is.null(there_fit) && is.null(st$error)) identical(unname(st$sets$cs), unname(there_fit$cs)) else NA,
                   stock_error = !is.null(st$error), fast_error = !is.null(fa$error),
                   pip_maxdiff = if (both) max(abs(st$pip - fa$pip)) else NA,
                   same_sets = if (both) identical(lapply(unname(st$sets$cs), as.integer), lapply(fa$sets, function(f) f$cs)) else NA,
                   same_niter = if (both) st$niter == fa$niter else NA)
    }))
}))
fwrite(res, a[3], sep = "\t")
unlink(tmp, recursive = TRUE)
cat(sprintf("stock susieR here against stock susieR of stage 1: %d of %d fits bit-identical; default configuration: largest PIP difference %.3g, same credible sets in %d of %d\n",
            sum(res$stock_identical_to_stage1, na.rm = TRUE), sum(!is.na(res$stock_identical_to_stage1)), max(c(res$stock_pip_maxdiff_to_stage1, -Inf), na.rm = TRUE),
            sum(res$stock_same_sets_as_stage1, na.rm = TRUE), sum(!is.na(res$stock_same_sets_as_stage1))))
cat(sprintf("%s, BLAS %s: %d fits, %d identical, largest PIP difference %.3g, same credible sets in %d of %d, same iteration count in %d\n", R.version.string,
            extSoftVersion()[["BLAS"]], nrow(res), sum(res$identical), max(res$pip_maxdiff, na.rm = TRUE), sum(res$same_sets, na.rm = TRUE),
            sum(!is.na(res$same_sets)), sum(res$same_niter, na.rm = TRUE)))
