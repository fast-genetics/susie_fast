# Compare the stock fit and the susie_fast fit of one region, and append one row to info.tsv.
a <- commandArgs(trailingOnly = TRUE); d <- a[1]
row <- data.frame(label = a[2], p = as.integer(a[3]), n = as.integer(a[4]), ld_identical = a[5], args = a[6])
st <- file.path(d, "stock.info.tsv")
fj <- readLines(file.path(d, "fast_t1.summary.json"))
num <- function(key) { m <- regmatches(fj, regexpr(sprintf('"%s": *[^,}]+', key), fj)); if (length(m)) sub(".*: *", "", m[1]) else NA }
row$fast_niter <- num("niter"); row$fast_converged <- num("converged"); row$fast_n_cs <- num("n_credible_sets")
row$fast_read_s <- num("seconds_read"); row$fast_fit_s <- num("seconds_fit")
# stock susieR is compared with the exact mode; the default (improved) mode is compared with the exact mode
fd <- read.delim(file.path(d, "fast_t1.variants.tsv"))
ev <- file.path(d, "fast_exact.variants.tsv")
fv <- if (file.exists(ev)) read.delim(ev) else fd
row$default_max_abs_pip_diff <- max(abs(fd$pip - fv$pip))      # not 0 where R misreads a z-score of the text file by one bit
if (file.exists(st)) {
    s <- read.delim(st)
    row$stock_read_s <- s$read_s; row$stock_fit_s <- s$fit_s; row$stock_niter <- s$niter; row$stock_converged <- s$converged; row$stock_n_cs <- s$n_cs; row$stock_error <- s$error
    if (file.exists(file.path(d, "stock.pip.tsv"))) {
        sp <- read.delim(file.path(d, "stock.pip.tsv"))
        row$max_abs_pip_diff <- max(abs(sp$pip - fv$pip))
        row$pip_identical_text <- all(sprintf("%.15g", sp$pip) == sprintf("%.15g", fv$pip))
        sc <- read.delim(file.path(d, "stock.cs.tsv"))
        # members from the table of sets, not from the variant table: a variant can be in two sets
        ft <- read.delim(file.path(d, if (file.exists(ev)) "fast_exact.cs.tsv" else "fast_t1.cs.tsv"), colClasses = "character")
        mem <- function(x) lapply(strsplit(as.character(x), ","), function(m) sort(as.integer(m)))
        row$cs_identical <- nrow(sc) == nrow(ft) && identical(mem(sc$members[order(sc$cs)]), mem(ft$members[order(ft$cs)])) && identical(sort(as.character(sc$cs)), sort(ft$cs))
        # the coverage column: the exact mode must print susieR's value, the improved mode each set's own
        cov <- function(f) { x <- read.delim(f); if (nrow(x)) setNames(sprintf("%.15g", x$coverage), x$cs) else character(0) }
        ex <- file.path(d, "fast_exact.cs.tsv")
        if (file.exists(ex) && "coverage" %in% names(sc)) {
            sv <- setNames(sprintf("%.15g", sc$coverage), sc$cs); e <- cov(ex); im <- cov(file.path(d, "fast_t1.cs.tsv"))
            row$exact_coverage_identical <- length(sv) == length(e) && isTRUE(all(e[names(sv)] == sv))
            row$n_cs_coverage_corrected <- sum(im[names(e)] != e)
        }
    }
} else row$stock_error <- "no stock result (killed or timed out)"
for (f in Sys.glob(file.path(d, "stock_openblas_t*.info.tsv"))) {      # stock susieR on OpenBLAS: its time, and how far its PIPs move
    tag <- sub(".info.tsv", "", basename(f), fixed = TRUE); o <- read.delim(f)
    row[[paste0(tag, "_fit_s")]] <- o$fit_s; row[[paste0(tag, "_niter")]] <- o$niter
    pf <- sub(".info.tsv", ".pip.tsv", f, fixed = TRUE)
    if (file.exists(pf)) row[[paste0(tag, "_max_abs_pip_diff")]] <- max(abs(read.delim(pf)$pip - fv$pip))
}
fr <- file.path(d, "from_r.info.tsv")
if (file.exists(fr)) { row$from_r_call_s <- read.delim(fr)$call_s; if (file.exists(file.path(d, "from_r.pip.tsv"))) row$from_r_pip_identical <- identical(read.delim(file.path(d, "from_r.pip.tsv"))$pip, (if (file.exists(file.path(d, "stock.pip.tsv"))) read.delim(file.path(d, "stock.pip.tsv")) else fv)$pip) }
out <- a[7]
all <- if (file.exists(out)) { old <- read.delim(out); for (k in setdiff(names(row), names(old))) old[[k]] <- NA; for (k in setdiff(names(old), names(row))) row[[k]] <- NA; rbind(old, row[names(old)]) } else row
write.table(all, out, sep = "\t", quote = FALSE, row.names = FALSE)
print(row)
