# Helpers for the equivalence tests: run stock susieR::susie_rss() and susie_fast on the same
# inputs and compare every number of the two fits bit for bit.
#
# SUSIE_FAST_BIN  path of the susie_fast binary
# SUSIER_LIB      optional R library holding the susieR version to compare against

load_susier <- function() {
    lib <- Sys.getenv("SUSIER_LIB")
    suppressPackageStartupMessages(library(susieR, lib.loc = if (nzchar(lib)) lib else NULL))
    as.character(packageVersion("susieR"))
}

fast_bin <- function() Sys.getenv("SUSIE_FAST_BIN", "susie_fast")

# Arguments of susie_rss() -> command-line flags of `susie_fast fit`
fast_flags <- function(args) {
    map <- c(L = "--L", coverage = "--coverage", min_abs_corr = "--min-abs-corr", n_purity = "--n-purity",
             estimate_residual_variance = "--estimate-residual-variance", residual_variance = "--residual-variance",
             estimate_prior_variance = "--estimate-prior-variance", estimate_prior_method = "--estimate-prior-method",
             scaled_prior_variance = "--scaled-prior-variance", prior_variance = "--prior-variance",
             null_weight = "--null-weight", standardize = "--standardize", max_iter = "--max-iter", tol = "--tol",
             check_null_threshold = "--check-null-threshold", prior_tol = "--prior-tol", check_prior = "--check-prior",
             refine = "--refine", n = "--n", var_y = "--var-y")
    out <- character(0)
    for (k in names(args)) {
        if (!k %in% names(map)) next
        v <- args[[k]]
        out <- c(out, map[[k]], if (is.logical(v)) tolower(as.character(v)) else format(v, digits = 17, scientific = FALSE))
    }
    out
}

# Run susie_fast on (z | bhat, shat), R and the susie_rss() arguments in `args`.
# `R` is the matrix, or the path of a raw float32 file (what plink2 bin4 and `susie_fast ld` write).
run_fast <- function(args, R, seed = 1, version = as.character(packageVersion("susieR")), dir = tempfile("sf_"), threads = 1) {
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    wb <- function(x, name) { f <- file.path(dir, name); writeBin(as.double(x), f); f }
    ld <- if (is.character(R)) c(R, "--ld-format", "f32") else c(wb(as.vector(t(R)), "ld.f64"), "--ld-format", "f64")
    cmd <- c("fit", "--exact", "--ld", ld, "--out-bin", file.path(dir, "out"),
             "--seed", seed, "--susier-version", version, "--threads", threads, fast_flags(args))
    if (!is.null(args$z)) cmd <- c(cmd, "--z-bin", wb(args$z, "z.f64"))
    if (!is.null(args$bhat)) cmd <- c(cmd, "--bhat-bin", wb(args$bhat, "bhat.f64"))
    if (!is.null(args$shat)) cmd <- c(cmd, "--shat-bin", wb(rep_len(args$shat, length(args$bhat)), "shat.f64"))
    if (!is.null(args$prior_weights)) cmd <- c(cmd, "--prior-weights-bin", wb(args$prior_weights, "pw.f64"))
    unlink(file.path(dir, "out"), recursive = TRUE)
    t0 <- proc.time()[["elapsed"]]
    status <- suppressWarnings(system2(fast_bin(), cmd, stdout = FALSE, stderr = FALSE))
    secs <- proc.time()[["elapsed"]] - t0
    out <- file.path(dir, "out")
    if (file.exists(file.path(out, "error.txt")))
        return(list(error = paste(readLines(file.path(out, "error.txt"), warn = FALSE), collapse = "\n"), seconds = secs))
    if (status != 0) return(list(error = paste("susie_fast exit status", status), seconds = secs))
    rd <- function(name) { f <- file.path(out, paste0(name, ".f64")); readBin(f, "double", n = file.size(f) / 8) }
    meta <- rd("meta"); L <- meta[1]; p <- meta[2]
    mat <- function(name) matrix(rd(name), L, p, byrow = TRUE)
    s <- rd("sets"); sets <- list(); i <- 1
    while (i <= length(s)) {
        k <- s[i + 1]
        sets[[length(sets) + 1]] <- list(index = s[i], coverage = s[i + 2], purity = s[i + 3:5], cs = as.integer(s[i + 5 + seq_len(k)]))
        i <- i + 6 + k
    }
    list(alpha = mat("alpha"), mu = mat("mu"), mu2 = mat("mu2"), lbf_variable = mat("lbf_variable"), V = rd("V"), KL = rd("KL"),
         lbf = rd("lbf"), elbo = rd("elbo"), pi = rd("pi"), XtXr = rd("XtXr"), csd = rd("csd"), pip = rd("pip"),
         sigma2 = meta[3], converged = meta[4] == 1, niter = meta[5], null_index = meta[6], sets = sets,
         seconds = secs,            # the whole call: start-up, reading the matrix, the fit, writing
         fit_seconds = meta[8])     # the fit alone, what susie_rss() is timed on
}

# Run stock susieR; an R error becomes list(error = message).
# `timeout` (seconds) abandons a fit that runs too long; it is then reported as an error "timeout".
run_stock <- function(args, R, seed = 1, timeout = Inf) {
    set.seed(seed)
    t0 <- proc.time()[["elapsed"]]
    setTimeLimit(elapsed = timeout, transient = TRUE)
    fit <- tryCatch(suppressWarnings(suppressMessages(do.call(susieR::susie_rss, c(args, list(R = R))))),
                    error = function(e) list(error = if (grepl("reached elapsed time limit", conditionMessage(e))) "timeout" else conditionMessage(e)))
    setTimeLimit(elapsed = Inf)
    fit$seconds <- proc.time()[["elapsed"]] - t0
    fit
}

squash <- function(x) gsub("[[:space:]]+", " ", x)

# Number of elements that differ in any bit, per field. All zero = identical fits.
compare_fits <- function(stock, fast) {
    if (!is.null(stock$error) || !is.null(fast$error)) {
        same <- !is.null(stock$error) && !is.null(fast$error) && squash(stock$error) == squash(fast$error)
        return(c(error_mismatch = as.integer(!same), both_error = as.integer(!is.null(stock$error) && !is.null(fast$error))))
    }
    nd <- function(a, b) if (length(a) != length(b)) NA_integer_ else sum(!(a == b | (is.na(a) & is.na(b))))
    sc <- stock$sets
    n_sets <- length(sc$cs)
    sets_diff <- if (n_sets != length(fast$sets)) NA_integer_ else if (n_sets == 0) 0L else sum(vapply(seq_len(n_sets), function(i) {
        f <- fast$sets[[i]]
        as.integer(!identical(as.integer(sc$cs[[i]]), f$cs)) + (names(sc$cs)[i] != paste0("L", f$index)) + (sc$cs_index[i] != f$index) +
            (sc$coverage[i] != f$coverage) + sum(!(unlist(sc$purity[i, ]) == f$purity | (is.na(unlist(sc$purity[i, ])) & is.na(f$purity))))
    }, numeric(1)))
    c(error_mismatch = 0L, both_error = 0L,
      alpha = nd(as.vector(stock$alpha), as.vector(fast$alpha)), mu = nd(as.vector(stock$mu), as.vector(fast$mu)),
      mu2 = nd(as.vector(stock$mu2), as.vector(fast$mu2)), lbf_variable = nd(as.vector(stock$lbf_variable), as.vector(fast$lbf_variable)),
      V = nd(stock$V, fast$V), KL = nd(stock$KL, fast$KL), lbf = nd(stock$lbf, fast$lbf), elbo = nd(stock$elbo, fast$elbo),
      sigma2 = nd(stock$sigma2, fast$sigma2), pi = nd(stock$pi, fast$pi), XtXr = nd(as.vector(stock$XtXr), fast$XtXr),
      csd = nd(stock$X_column_scale_factors, fast$csd), pip = nd(stock$pip, fast$pip),
      niter = nd(stock$niter, fast$niter), converged = nd(stock$converged, fast$converged),
      null_index = nd(stock$null_index, fast$null_index), sets = sets_diff)
}

# A fit reduced to one digest: every number of it, in a fixed order. Two fits with the same digest
# hold the same numbers (signed zeros and the kind of NaN are not distinguished). Works on a stock
# susieR object and on what run_fast() returns.
fit_digest <- function(fit) {
    if (!is.null(fit$error)) return(paste0("error:", squash(fit$error)))
    stock <- inherits(fit, "susie")
    tm <- function(m) as.vector(t(m))
    sets <- if (stock) {
        sc <- fit$sets
        if (length(sc$cs)) unlist(lapply(seq_along(sc$cs), function(i) c(sc$cs_index[i], sc$coverage[i], unlist(sc$purity[i, ]), sc$cs[[i]]))) else numeric(0)
    } else {
        if (length(fit$sets)) unlist(lapply(fit$sets, function(f) c(f$index, f$coverage, f$purity, f$cs))) else numeric(0)
    }
    x <- c(tm(fit$alpha), tm(fit$mu), tm(fit$mu2), tm(fit$lbf_variable), fit$V, fit$KL, fit$lbf, fit$elbo, fit$sigma2, fit$pi,
           as.vector(fit$XtXr), if (stock) fit$X_column_scale_factors else fit$csd, fit$pip, fit$niter, as.numeric(fit$converged),
           fit$null_index, length(sets), sets)
    x <- as.double(x) + 0
    x[is.na(x)] <- NaN
    f <- tempfile("dg_")
    writeBin(x, f)
    d <- unname(tools::md5sum(f))
    unlink(f)
    d
}
