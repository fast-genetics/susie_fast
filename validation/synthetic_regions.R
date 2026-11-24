# Synthetic regions for the tests, one kind per edge case. one_region(seed) returns
# list(kind, p, n, z, R); `max_p` caps the size (the bundled golden tests use small regions).
kinds <- c("plain", "plain", "plain", "f64_ld", "duplicates", "na_z", "zero_z", "huge_z", "tiny", "mismatch",
           "nonunit_diag", "asym_small", "asym_large", "dimnames", "tiny_n", "big_set")
one_region <- function(seed, max_p = 400) {
    set.seed(seed)
    kind <- kinds[1 + seed %% length(kinds)]
    p <- if (kind == "tiny") sample(c(1, 2, 3, 7), 1) else if (kind == "big_set") 400 else sample(c(20, 60, 150, 400), 1)
    p <- if (kind == "big_set") min(p, max(max_p, 150)) else min(p, max_p)
    n_ref <- sample(c(80, 300, 1000), 1)
    n <- if (kind == "tiny_n") sample(c(2, 3, 5), 1) else sample(c(200, 5000, 300000), 1)
    base <- matrix(rnorm(n_ref * p), n_ref, p)
    rho <- if (kind == "big_set") 0.995 else sample(c(0.5, 0.9, 0.98), 1)
    if (p > 1) for (j in 2:p) base[, j] <- rho * base[, j - 1] + sqrt(1 - rho^2) * base[, j]
    X <- matrix(rbinom(n_ref * p, 2, pnorm(base * 0.8 - 0.3)), n_ref, p)
    X[, apply(X, 2, sd) == 0] <- rbinom(n_ref, 2, 0.3)
    if (kind == "duplicates" && p > 4) { X[, 3] <- X[, 2]; X[, p] <- 2 - X[, 1] }
    R <- if (p == 1) matrix(1) else cor(X)
    R[is.na(R)] <- 0; diag(R) <- 1
    if (kind != "f64_ld") { f <- tempfile(); writeBin(as.vector(R), f, size = 4); R <- matrix(readBin(f, "numeric", size = 4, n = p^2), p, p); unlink(f) }
    b <- rep(0, p); nc <- sample(0:min(4, p), 1); if (nc) b[sample(p, nc)] <- rnorm(nc, 0, sample(c(0.03, 0.1, 0.5), 1))
    z <- as.vector(R %*% b) * sqrt(n) + rnorm(p)
    if (kind == "na_z") z[sample(p, max(1, p %/% 10))] <- NA
    if (kind == "zero_z") z[] <- 0
    if (kind == "huge_z") z <- z * 40
    if (kind == "mismatch" && p > 10) z[sample(p, 5)] <- -3 * z[sample(p, 5)]
    if (kind == "nonunit_diag") R <- 0.9 * R + diag(runif(p, 0.05, 0.3), p)
    if (kind == "asym_small" && p > 2) R[2, 1] <- R[2, 1] * (1 + 1e-15)
    if (kind == "asym_large" && p > 2) R[3, 1] <- R[3, 1] + 0.01
    if (kind == "dimnames") colnames(R) <- paste0("v", seq_len(p))
    list(kind = kind, p = p, n = n, z = z, R = R)
}
