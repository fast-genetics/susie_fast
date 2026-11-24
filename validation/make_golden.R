# Writes the golden files of the bundled regression test (tests/golden): small synthetic regions,
# every configuration, and for each the digest of the fit stock susieR returns. `cargo test` then
# checks susie_fast against these digests without needing R.
# Usage: Rscript make_golden.R <tests/golden dir>     run once per susieR version (SUSIER_LIB)
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "compare_lib.R")); source(file.path(here, "configs.R")); source(file.path(here, "synthetic_regions.R"))
ver <- load_susier()
out <- commandArgs(trailingOnly = TRUE)[1]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
rows <- do.call(rbind, lapply(1:16, function(seed) {
    r <- one_region(seed, max_p = 40)
    case <- sprintf("case%02d_%s", seed, r$kind)
    d <- file.path(out, case); dir.create(d, showWarnings = FALSE)
    wb <- function(x, name) writeBin(as.double(x), file.path(d, name))
    wb(as.vector(t(r$R)), "ld.f64")
    cfgs <- make_configs(r$z, r$n, seed)
    do.call(rbind, lapply(names(cfgs), function(nm) {
        args <- cfgs[[nm]]
        flags <- c(fast_flags(args), if (r$kind == "dimnames") "--dimnames-asymmetric")
        if (!is.null(args$z)) { wb(args$z, "z.f64"); flags <- c(flags, "--z-bin", "{dir}/z.f64") }
        if (!is.null(args$bhat)) { wb(args$bhat, "bhat.f64"); wb(args$shat, "shat.f64"); flags <- c(flags, "--bhat-bin", "{dir}/bhat.f64", "--shat-bin", "{dir}/shat.f64") }
        if (!is.null(args$prior_weights)) {
            f <- if (any(args$prior_weights == 0)) "pw0.f64" else "pw.f64"
            wb(args$prior_weights, f); flags <- c(flags, "--prior-weights-bin", paste0("{dir}/", f))
        }
        fit <- run_stock(args, r$R, seed = 1)
        ok <- is.null(fit$error)
        row <- data.frame(case = case, susier = ver, config = nm, flags = paste(flags, collapse = " "), digest = fit_digest(fit),
                          niter = if (ok) fit$niter else NA, n_cs = if (ok) length(fit$sets$cs) else NA, n_pip = if (ok) length(fit$pip) else 0)
        attr(row, "pip") <- if (ok) fit$pip else numeric(0)
        row
    }))
}))
# the PIPs of every fit, back to back in manifest order: used when the test runs on a machine whose
# maths library differs from the one that made the digests (see tests/golden.rs)
pips <- unlist(lapply(1:16, function(seed) {
    r <- one_region(seed, max_p = 40); cfgs <- make_configs(r$z, r$n, seed)
    unlist(lapply(cfgs, function(args) { fit <- run_stock(args, r$R, seed = 1); if (is.null(fit$error)) fit$pip else numeric(0) }))
}))
writeBin(as.double(pips), file.path(out, paste0("pips_", ver, ".f64")))
f <- file.path(out, "manifest.tsv")
old <- if (file.exists(f)) read.delim(f, quote = "") else NULL
old <- old[old$susier != ver, ]
write.table(rbind(old, rows), f, sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(system2(fast_bin(), "selftest", stdout = TRUE) |> grep(pattern = "^libm", value = TRUE), file.path(out, "libm_fingerprint.txt"))
cat(nrow(rows), "golden fits for susieR", ver, "\n")
