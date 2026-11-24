# Stage 2 of the equivalence campaign (cheap, repeatable): for every region of a stage-1 chunk,
# recompute the LD matrix with susie_fast and compare it with plink2's, then fit every
# configuration with susie_fast and compare the digest of each fit with the stored stock one.
#
# Usage: Rscript 04_compare_fast.R <stock_dir> <chunk> <out_dir>
# Environment: PANEL, SUSIE_FAST_BIN, SCRATCH, THREADS.
suppressPackageStartupMessages({library(data.table); library(dplyr)})
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "compare_lib.R")); source(file.path(here, "configs.R"))
a <- commandArgs(trailingOnly = TRUE)
chunk <- as.integer(a[2]); out_dir <- a[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
PANEL <- Sys.getenv("PANEL"); threads <- Sys.getenv("THREADS", "1")
stock <- readRDS(file.path(a[1], sprintf("stock_%05d.rds", chunk)))
tmp <- tempfile("fastcmp_", tmpdir = Sys.getenv("SCRATCH", tempdir())); dir.create(tmp, recursive = TRUE)
res <- bind_rows(lapply(stock, function(s) {
    base <- data.frame(region_id = s$region_id, status = s$status)
    if (s$status != "ok") return(base)
    writeLines(s$ids, file.path(tmp, "ids.txt"))
    t0 <- proc.time()[["elapsed"]]
    # PANEL may hold "{chr}" for per-chromosome filesets, as in stage 1
    system2(fast_bin(), c("ld", "--bfile", gsub("{chr}", sub("^chr", "", s$chr), PANEL, fixed = TRUE), "--region", sprintf("%s:%d-%d", s$chr, s$start, s$end), "--variants", file.path(tmp, "ids.txt"),
                          "--maf", "0.01", "--out", file.path(tmp, "r"), "--threads", threads), stdout = FALSE, stderr = FALSE)
    ld_s <- proc.time()[["elapsed"]] - t0
    ld_file <- file.path(tmp, "r.ld.f32")
    ld_matrix_s <- if (file.exists(file.path(tmp, "r.ld.json"))) as.numeric(sub(".*: *([0-9.]+),?$", "\\1", grep("seconds_matrix", readLines(file.path(tmp, "r.ld.json")), value = TRUE))) else NA
    ld_same <- file.exists(ld_file) && identical(readLines(file.path(tmp, "r.ld.vars")), s$ids) && unname(tools::md5sum(ld_file)) == s$ld_md5
    cfgs <- make_configs(s$z, s$n, s$config_seed)
    out <- bind_rows(lapply(seq_len(nrow(s$fits)), function(k) {
        f <- s$fits[k, ]
        # a stock fit that was abandoned for running too long has nothing to be compared with
        if (identical(f$digest, "error:timeout")) return(data.frame(susier = f$susier, config = f$config, identical = NA, stock_error = TRUE,
            converged = NA, niter = NA, n_cs = NA, max_cs = NA, stock_s = f$stock_s, fast_s = NA, fast_call_s = NA))
        fast <- run_fast(cfgs[[f$config]], ld_file, seed = 1, version = f$susier, dir = file.path(tmp, "fit"), threads = threads)
        data.frame(susier = f$susier, config = f$config, identical = fit_digest(fast) == f$digest, stock_error = f$error,
                   converged = f$converged, niter = f$niter, n_cs = f$n_cs, max_cs = f$max_cs, stock_s = f$stock_s,
                   fast_s = if (is.null(fast$fit_seconds)) NA else fast$fit_seconds, fast_call_s = fast$seconds)
    }))
    unlink(file.path(tmp, "fit"), recursive = TRUE)
    # plink_s and fast_ld_call_s are whole commands (each reads the panel's variant index);
    # fast_ld_s is the matrix alone, which is what a batch run pays per region
    cbind(base, p = s$p, n = s$n, ld_identical = ld_same, plink_s = s$plink_s, fast_ld_s = ld_matrix_s, fast_ld_call_s = ld_s, out)
}))
fwrite(res, file.path(out_dir, sprintf("compare_%05d.tsv.gz", chunk)), sep = "\t")
unlink(tmp, recursive = TRUE)
ok <- res %>% filter(status == "ok")
cat(sprintf("chunk %d: %d regions, %d fits, %d identical, %d different, LD identical for %d of %d regions\n", chunk, n_distinct(ok$region_id), nrow(ok),
            sum(ok$identical), sum(!ok$identical), n_distinct(ok$region_id[ok$ld_identical]), n_distinct(ok$region_id)))
