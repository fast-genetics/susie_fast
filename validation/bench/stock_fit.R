# One stock fit: read plink2's LD matrix and the z-scores, run susieR::susie_rss().
# Usage: Rscript stock_fit.R <dir> <out prefix> [name=value ...]    (susie_rss arguments, e.g. L=20 refine=TRUE)
# Writes <out prefix>.pip.tsv, <out prefix>.cs.tsv and <out prefix>.info.tsv (seconds of reading and of the fit).
a <- commandArgs(trailingOnly = TRUE); d <- a[1]; out <- a[2]
extra <- lapply(strsplit(a[-(1:2)], "="), function(x) type.convert(x[2], as.is = TRUE)); names(extra) <- vapply(strsplit(a[-(1:2)], "="), `[`, "", 1)
suppressPackageStartupMessages(library(susieR))
t0 <- proc.time()[["elapsed"]]
z <- read.delim(file.path(d, "z.tsv")); n <- as.integer(readLines(file.path(d, "n.txt"))); p <- nrow(z)
R <- matrix(readBin(file.path(d, "ld.unphased.vcor1.bin"), "numeric", size = 4, n = p^2), p, p)
t1 <- proc.time()[["elapsed"]]
set.seed(1)
fit <- tryCatch(suppressWarnings(suppressMessages(do.call(susie_rss, c(list(z = z$z, R = R, n = n), extra)))), error = function(e) list(error = conditionMessage(e)))
t2 <- proc.time()[["elapsed"]]
ok <- is.null(fit$error)
write.table(data.frame(p = p, n = n, read_s = t1 - t0, fit_s = t2 - t1, error = if (ok) "" else gsub("[[:space:]]+", " ", fit$error),
                       converged = if (ok) fit$converged else NA, niter = if (ok) fit$niter else NA, n_cs = if (ok) length(fit$sets$cs) else NA),
            paste0(out, ".info.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (ok) {
    write.table(data.frame(id = z$id, pip = sprintf("%.17g", fit$pip)), paste0(out, ".pip.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    cs <- fit$sets$cs
    cov <- if (length(cs)) sprintf("%.17g", fit$sets$coverage) else character(0)
    write.table(data.frame(cs = as.character(names(cs)), size = as.integer(lengths(cs)), members = vapply(cs, function(x) paste(x, collapse = ","), ""), coverage = cov)[order(as.character(names(cs))), ],
                paste0(out, ".cs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
