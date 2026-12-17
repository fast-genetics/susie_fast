# From the repository root, Rscript tests/wrapper.R target/release/susie_fast
# To verify the stored answers in container/original, run this script there
# with "stock" and a version in place of the binary, once for each version.
args <- commandArgs(TRUE)
stock <- identical(args[1], "stock")
versions <- c("0.14.2", "0.12.35")
if (stock) {
    stopifnot(args[2] %in% versions)
    versions <- args[2]
    if (versions == "0.12.35") library(susieR, lib.loc = "/opt/susieR_0.12.35") else library(susieR)
    stopifnot(as.character(packageVersion("susieR")) == versions)
} else {
    source("r/susie_fast.R")
    binary <- normalizePath(args[1], mustWork = TRUE)
}

b <- c(.4, .5, -.2)
mismatch <- "The lengths of bhat and shat do not agree"
either <- "Please provide either z or (bhat, shat), but not both"
missing_b <- 'argument "bhat" is missing, with no default'
wrong_size <- "The dimension of R (3 x 3) does not agree with expected (2 x 2)"
for (ver in versions) for (exact in if (stock) TRUE else c(TRUE, FALSE)) {
    rss <- function(..., R = diag(3)) {
        if (stock) susie_rss(..., R = R, n = 81)
        else susie_fast_rss(..., R = R, n = 81, susier_version = ver, exact = exact, susie_fast = binary)
    }
    error_is <- function(expected, ...) {
        got <- tryCatch({ rss(...); "<fit returned>" }, error = conditionMessage)
        if (!identical(got, expected)) stop("Expected '", expected, "', got '", got, "'")
    }
    error_is(mismatch, bhat = b, shat = c(.1, .2))
    error_is(mismatch, bhat = b, shat = c(.1, .2, .3, .4))
    error_is(mismatch, bhat = b, shat = numeric())
    error_is(either, bhat = b)
    error_is(either, z = b, bhat = b, shat = .1)
    error_is(missing_b)
    error_is(missing_b, shat = .1)
    error_is(wrong_size, z = b[1:2])
    error_is(wrong_size, bhat = b[1:2], shat = .1)
    error_is("The dimension of R (2 x 3) does not agree with expected (3 x 3)", z = b, R = matrix(1, 2, 3))
    error_is("The dimension of XtX (3 by 2) does not agree with expected (3 by 3)", z = b, R = matrix(1, 3, 2))
    error_is(if (ver == "0.12.35") "subscript out of bounds" else "Input vector z should have at least one element",
             z = numeric(), R = matrix(numeric(), 0, 0))

    if (!stock) {
        error_is("susie_fast_rss: scaled_prior_variance must be a scalar", z = b, scaled_prior_variance = c(.1, .2))
        error_is("susie_fast_rss: prior_variance must be a scalar", z = b, prior_variance = c(10, 20))
        error_is("susie_fast_rss: argument(s) not available in susie_fast: z_ld_weight", z = b, z_ld_weight = .03)
    }

    # The numbers below are sprintf("%a", ...) from the two pinned originals.
    scalar <- rss(bhat = b, shat = .1)
    vector <- rss(bhat = b, shat = c(.1, .2, .3))
    null <- rss(z = c(4, 5, -2), null_weight = .2)
    if (ver == "0.14.2") {
        pip <- c(0x1.fd04d04bc6dadp-1, 0x1.ffd4326f84cc9p-1, 0x1.2edc0c6e1e79p-1)
        residual <- c(0x1.e323c63d24d3ap+4, 0x1.c3dd03c30596ep+3, -0x1.de8c44ace4dc8p-2)
    } else {
        pip <- c(0x1.fd04d04a3e578p-1, 0x1.ffd4326f8f9e8p-1, 0x1.2edc0c6bd6776p-1)
        residual <- c(0x1.e323c63d1d98p+4, 0x1.c3dd03c3055bdp+3, -0x1.de8c44ace537dp-2)
    }
    stopifnot(identical(scalar$pip, pip, num.eq = FALSE),
              identical(vector$XtXr, matrix(residual), num.eq = FALSE),
              identical(dim(null$XtXr), c(4L, 1L)), null$XtXr[4, 1] == 0)
    message("Passed for susieR ", ver, if (!stock) paste(", exact =", exact))
}
