# susie_fast from R: a drop-in for susieR::susie_rss() that runs the susie_fast binary.
#
#   source("susie_fast.R")
#   fit <- susie_fast_rss(z = z, R = R, n = n, L = 10)      # the arguments of susie_rss()
#   fit$pip; fit$sets$cs
#
# The LD matrix and the z-scores are written to a temporary directory as raw doubles, the
# binary fits the model, and the result is read back with every bit kept. The list returned
# has the fields of a susieR fit (alpha, mu, mu2, lbf_variable, V, KL, lbf, elbo, sigma2, pi,
# pip, niter, converged, null_index, XtXr, X_column_scale_factors, sets) and the class
# "susie", so susieR's own functions (susie_get_cs, susie_plot, ...) accept it. Nothing but
# base R is needed; susieR does not have to be installed.
#
# exact = TRUE gives every number as susieR gives it (the exact mode, `--exact`). The default
# is the improved mode, which differs in one thing: each credible set is reported with its
# own coverage (fit$sets$coverage), where susieR up to 0.14.2 can report another set's.
#
# The binary is looked up in the argument `susie_fast`, then in the environment variable
# SUSIE_FAST_BIN, then on the PATH.
#
# When many regions are fine-mapped, do not loop over this function: write a regions table
# and call `susie_fast finemap` once (system2("susie_fast", c("finemap", ...))), which also
# reads the summary statistics and computes the LD matrices. See AGENTS.md.

susie_fast_rss <- function(z = NULL, R, n = NULL, bhat = NULL, shat = NULL, var_y = NULL, prior_weights = NULL, ...,
                           exact = FALSE, susier_version = NULL, threads = 1, seed = 1,
                           susie_fast = Sys.getenv("SUSIE_FAST_BIN", "susie_fast"), tmpdir = tempdir(), keep_files = FALSE) {
    args <- list(...)
    flags <- c(L = "--L", coverage = "--coverage", min_abs_corr = "--min-abs-corr", n_purity = "--n-purity",
               estimate_residual_variance = "--estimate-residual-variance", residual_variance = "--residual-variance",
               estimate_prior_variance = "--estimate-prior-variance", estimate_prior_method = "--estimate-prior-method",
               scaled_prior_variance = "--scaled-prior-variance", prior_variance = "--prior-variance",
               null_weight = "--null-weight", standardize = "--standardize", max_iter = "--max-iter", tol = "--tol",
               check_null_threshold = "--check-null-threshold", prior_tol = "--prior-tol", check_prior = "--check-prior",
               refine = "--refine")
    unknown <- setdiff(names(args), names(flags))
    if (length(unknown)) stop("susie_fast_rss: argument(s) not available in susie_fast: ", paste(unknown, collapse = ", "))
    for (k in intersect(names(args), c("scaled_prior_variance", "prior_variance"))) {
        if (length(args[[k]]) != 1L) stop("susie_fast_rss: ", k, " must be a scalar")
    }

    # Check dimensions before the matrix loses its shape in the raw file.
    if (!is.matrix(R)) stop("R must be a square matrix")
    if (is.null(z) && is.null(bhat)) stop('argument "bhat" is missing, with no default')
    p <- if (is.null(z)) length(bhat) else length(z)
    if (nrow(R) != p)
        stop(sprintf("The dimension of R (%d x %d) does not agree with expected (%d x %d)", nrow(R), ncol(R), p, p))
    if (!is.null(n) && n <= 1) stop("n must be greater than 1")
    if (is.null(z) == (is.null(bhat) || is.null(shat)))
        stop("Please provide either z or (bhat, shat), but not both")
    if (is.null(z)) {
        # Only the scalar shorthand is expanded by susieR.
        if (length(shat) == 1L) shat <- rep(shat, p)
        if (length(shat) != p) stop("The lengths of bhat and shat do not agree")
    }
    if (p == 0L) {
        if (identical(susier_version, "0.12.35")) stop("subscript out of bounds")
        stop("Input vector z should have at least one element")
    }
    if (ncol(R) != p)
        stop(sprintf("The dimension of XtX (%d by %d) does not agree with expected (%d by %d)", p, ncol(R), p, p))

    dir <- tempfile("susie_fast_", tmpdir = tmpdir); dir.create(dir, recursive = TRUE)
    if (!keep_files) on.exit(unlink(dir, recursive = TRUE), add = TRUE)
    wb <- function(x, name) { f <- file.path(dir, name); writeBin(as.double(x), f); f }
    # the matrix, row by row as doubles; written in blocks so that no second copy of it is made
    ld <- file.path(dir, "ld.f64"); con <- file(ld, "wb"); block <- max(1L, as.integer(2^24 %/% p))
    for (s in seq(1L, p, by = block)) { e <- min(p, s + block - 1L); writeBin(as.double(t(R[s:e, , drop = FALSE])), con) }
    close(con)
    cmd <- c("fit", "--ld", ld, "--ld-format", "f64", "--out-bin", file.path(dir, "out"), "--seed", seed, "--threads", threads)
    if (exact) cmd <- c(cmd, "--exact")   # susieR's numbers, its coverage error included
    if (!is.null(susier_version)) cmd <- c(cmd, "--susier-version", susier_version)
    fmt <- function(v) if (is.logical(v)) tolower(as.character(v)) else if (is.numeric(v)) format(v, digits = 17, scientific = FALSE) else as.character(v)
    for (k in names(args)) cmd <- c(cmd, flags[[k]], fmt(args[[k]]))
    if (!is.null(n)) cmd <- c(cmd, "--n", fmt(n))
    if (!is.null(var_y)) cmd <- c(cmd, "--var-y", fmt(var_y))
    if (!is.null(z)) cmd <- c(cmd, "--z-bin", wb(z, "z.f64"))
    else cmd <- c(cmd, "--bhat-bin", wb(bhat, "bhat.f64"), "--shat-bin", wb(shat, "shat.f64"))
    if (!is.null(prior_weights)) cmd <- c(cmd, "--prior-weights-bin", wb(prior_weights, "pw.f64"))
    log <- file.path(dir, "log.txt")
    status <- suppressWarnings(system2(susie_fast, cmd, stdout = log, stderr = log))
    out <- file.path(dir, "out")
    if (file.exists(file.path(out, "error.txt"))) stop(paste(readLines(file.path(out, "error.txt"), warn = FALSE), collapse = "\n"), call. = FALSE)   # susieR's own message
    if (status != 0) stop("susie_fast failed (exit status ", status, "): ", paste(readLines(log, warn = FALSE), collapse = "\n"), call. = FALSE)
    rd <- function(name) { f <- file.path(out, paste0(name, ".f64")); readBin(f, "double", n = file.size(f) / 8) }
    meta <- rd("meta"); L <- meta[1]; pp <- meta[2]
    mat <- function(name) matrix(rd(name), L, pp, byrow = TRUE)
    s <- rd("sets"); cs <- list(); idx <- integer(0); cov <- numeric(0); pur <- list(); i <- 1
    while (i <= length(s)) {
        k <- s[i + 1]
        idx <- c(idx, as.integer(s[i])); cov <- c(cov, s[i + 2]); pur[[length(pur) + 1]] <- s[i + 3:5]
        cs[[paste0("L", as.integer(s[i]))]] <- as.integer(s[i + 5 + seq_len(k)]); i <- i + 6 + k
    }
    cover <- if (is.null(args$coverage)) 0.95 else args$coverage
    sets <- if (length(cs)) list(cs = cs, purity = setNames(as.data.frame(do.call(rbind, pur), row.names = names(cs)), c("min.abs.corr", "mean.abs.corr", "median.abs.corr")),
                                 cs_index = idx, coverage = cov, requested_coverage = cover) else list(cs = NULL, coverage = NULL, requested_coverage = cover)
    nm <- names(z); if (is.null(nm)) nm <- names(bhat)
    pip <- rd("pip"); names(pip) <- nm
    fit <- list(alpha = mat("alpha"), mu = mat("mu"), mu2 = mat("mu2"), lbf_variable = mat("lbf_variable"), V = rd("V"), KL = rd("KL"), lbf = rd("lbf"),
                elbo = rd("elbo"), sigma2 = meta[3], pi = rd("pi"), XtXr = matrix(rd("XtXr"), ncol = 1L), X_column_scale_factors = rd("csd"),
                converged = meta[4] == 1, niter = meta[5], null_index = meta[6], pip = pip, sets = sets, seconds_fit = meta[8])
    class(fit) <- "susie"
    fit
}
