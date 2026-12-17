# Compare the stock fit and the susie_fast fit of one region, and append one row to info.tsv.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "binary64.R"))
a <- commandArgs(trailingOnly = TRUE); d <- a[1]
row <- data.frame(label = a[2], p = as.integer(a[3]), n = as.integer(a[4]), ld_identical = a[5], args = a[6])
st <- file.path(d, "stock.info.tsv")
fj <- readLines(file.path(d, "fast_t1.summary.json"))
num <- function(key) { m <- regmatches(fj, regexpr(sprintf('"%s": *[^,}]+', key), fj)); if (length(m)) sub(".*: *", "", m[1]) else NA }
row$fast_niter <- num("niter"); row$fast_converged <- num("converged"); row$fast_n_cs <- num("n_credible_sets")
row$fast_read_s <- num("seconds_read"); row$fast_fit_s <- num("seconds_fit")
# stock susieR is compared with the exact mode; the default (improved) mode is compared with the exact mode
pips <- function(path) {
    tab <- read.delim(path, colClasses = "character")
    stopifnot(all(c("id", "pip") %in% names(tab)), nrow(tab) == row$p, row$p > 0)
    tab$pip <- binary64(tab$pip)
    tab
}
sets <- function(path) {
    tab <- read.delim(path, colClasses = "character")
    stopifnot(all(c("cs", "members", "coverage") %in% names(tab)), !anyNA(tab$cs), !anyDuplicated(tab$cs))
    tab$coverage <- binary64(tab$coverage)
    tab[order(tab$cs), ]
}
fd <- pips(file.path(d, "fast_t1.variants.tsv"))
fv <- pips(file.path(d, "fast_exact.variants.tsv"))
ft <- sets(file.path(d, "fast_exact.cs.tsv"))
row$default_max_abs_pip_diff <- max(abs(fd$pip - fv$pip))
if (file.exists(st)) {
    s <- read.delim(st)
    row$stock_read_s <- s$read_s; row$stock_fit_s <- s$fit_s; row$stock_niter <- s$niter; row$stock_converged <- s$converged; row$stock_n_cs <- s$n_cs; row$stock_error <- s$error
    if (is.na(s$error) || !nzchar(s$error)) {
        sp <- pips(file.path(d, "stock.pip.tsv"))
        row$max_abs_pip_diff <- max(abs(sp$pip - fv$pip))
        row$pip_identical_text <- identical(sp$id, fv$id) && identical(sp$pip, fv$pip, num.eq = FALSE)
        sc <- sets(file.path(d, "stock.cs.tsv"))
        stopifnot(nrow(sc) == s$n_cs)
        # A variant can be in two sets. Compare the full membership of each label.
        mem <- function(x) lapply(strsplit(x, ","), function(m) sort(as.integer(m)))
        row$cs_identical <- identical(sc$cs, ft$cs) && identical(mem(sc$members), mem(ft$members))
        row$exact_coverage_identical <- identical(sc$cs, ft$cs) && identical(sc$coverage, ft$coverage, num.eq = FALSE)
        row$binary64_checked <- TRUE
        im <- sets(file.path(d, "fast_t1.cs.tsv"))
        row$n_cs_coverage_corrected <- sum(im$coverage[match(ft$cs, im$cs)] != ft$coverage)
    }
} else row$stock_error <- "no stock result (killed or timed out)"
for (f in Sys.glob(file.path(d, "stock_openblas_t*.info.tsv"))) {      # stock susieR on OpenBLAS: its time, and how far its PIPs move
    tag <- sub(".info.tsv", "", basename(f), fixed = TRUE); o <- read.delim(f)
    row[[paste0(tag, "_fit_s")]] <- o$fit_s; row[[paste0(tag, "_niter")]] <- o$niter
    pf <- sub(".info.tsv", ".pip.tsv", f, fixed = TRUE)
    if (file.exists(pf)) row[[paste0(tag, "_max_abs_pip_diff")]] <- max(abs(pips(pf)$pip - fv$pip))
}
fr <- file.path(d, "from_r.info.tsv")
if (file.exists(fr)) { row$from_r_call_s <- read.delim(fr)$call_s; if (file.exists(file.path(d, "from_r.pip.tsv"))) row$from_r_pip_identical <- identical(pips(file.path(d, "from_r.pip.tsv"))$pip, (if (file.exists(file.path(d, "stock.pip.tsv"))) pips(file.path(d, "stock.pip.tsv")) else fv)$pip, num.eq = FALSE) }
out <- a[7]
all <- if (file.exists(out)) { old <- read.delim(out); for (k in setdiff(names(row), names(old))) old[[k]] <- NA; for (k in setdiff(names(old), names(row))) row[[k]] <- NA; rbind(old, row[names(old)]) } else row
write.table(all, out, sep = "\t", quote = FALSE, row.names = FALSE)
print(row)
