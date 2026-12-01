# susie_fast called from an R session that already holds z and the LD matrix (r/susie_fast.R):
# the time an R user sees, writing the matrix and reading the result included.
# Usage: Rscript fast_from_r.R <dir> <out prefix> [name=value ...]
a <- commandArgs(trailingOnly = TRUE); d <- a[1]; out <- a[2]
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "..", "..", "r", "susie_fast.R"))
extra <- lapply(strsplit(a[-(1:2)], "="), function(x) type.convert(x[2], as.is = TRUE)); names(extra) <- vapply(strsplit(a[-(1:2)], "="), `[`, "", 1)
z <- read.delim(file.path(d, "z.tsv")); n <- as.integer(readLines(file.path(d, "n.txt"))); p <- nrow(z)
R <- matrix(readBin(file.path(d, "ld.unphased.vcor1.bin"), "numeric", size = 4, n = p^2), p, p)
t1 <- proc.time()[["elapsed"]]
fit <- tryCatch(do.call(susie_fast_rss, c(list(z = z$z, R = R, n = n, tmpdir = d), extra)), error = function(e) list(error = conditionMessage(e)))
t2 <- proc.time()[["elapsed"]]
write.table(data.frame(call_s = t2 - t1, error = if (is.null(fit$error)) "" else gsub("[[:space:]]+", " ", fit$error)), paste0(out, ".info.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (is.null(fit$error)) write.table(data.frame(id = z$id, pip = sprintf("%.17g", fit$pip)), paste0(out, ".pip.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
