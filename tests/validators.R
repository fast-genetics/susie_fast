# Rscript tests/validators.R from the repository root (also needs data.table, Perl and gzip).
root <- normalizePath("validation/bench")
scratch <- tempfile()
dir.create(scratch)
setwd(scratch)
run <- function(script, args, succeeds = TRUE) {
    out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                   c(shQuote(file.path(root, paste0(script, ".R"))), args),
                                   stdout = TRUE, stderr = TRUE))
    if (is.null(attr(out, "status")) != succeeds) stop(script, "\n", paste(out, collapse = "\n"))
    out
}
writeLines('{"niter": 2, "converged": true, "n_credible_sets": 1, "seconds_read": 1, "seconds_fit": 1}',
           "fast_t1.summary.json")
writeLines(c("read_s\tfit_s\tniter\tconverged\tn_cs\terror", "1\t1\t2\tTRUE\t1\tNA"), "stock.info.tsv")
pip <- function(path, p) writeLines(c("id\tpip", paste("s1", p, sep = "\t")), path)
cs <- function(path, p) writeLines(c("cs\tsize\tmembers\tcoverage", paste("L1", 1, 1, p, sep = "\t")), path)
pip("stock.pip.tsv", "0.5")
pip("fast_t1.variants.tsv", "0.5")
cs("stock.cs.tsv", "0.5")
cs("fast_t1.cs.tsv", "0.5")
next_double <- "0.50000000000000011"
single <- function(p, coverage, succeeds = TRUE) {
    if (!is.null(p)) pip("fast_exact.variants.tsv", p)
    if (!is.null(coverage)) cs("fast_exact.cs.tsv", coverage)
    run("compare_region", c(".", "size_ldl_test", "1", "80", "yes", "default", "info.tsv"), succeeds)
    if (succeeds) tail(read.delim("info.tsv"), 1)
}
same <- single("0.500", "0.5000")
pip_change <- single(next_double, "0.5")
cov_change <- single("0.5", next_double)
print(rbind(same, pip_change, cov_change)[c("pip_identical_text", "exact_coverage_identical")])

# Changing the second member alone keeps both the set size and its top variant.
batch <- function(p, panel, labels) {
    writeLines(c("region_id\tstatus\tn_used\tn_cs", "reg\tok\t3\t2"), paste0(p, ".regions.tsv"))
    writeLines(c("region_id\tcs\tsize\tcoverage\ttop_panel_id", "reg\tL1\t2\t0.98\trs1",
                 "reg\tL2\t1\t0.8\trs1"), paste0(p, ".cs.tsv"))
    f <- gzfile(paste0(p, ".variants.tsv.gz"), "wt")
    writeLines(c("region_id\tpanel_id\tcs\tpip", paste("reg", panel, labels, c(.8, .18, .02), sep = "\t")), f)
    close(f)
}
for (p in c("ex", "copy", "swap", "replace"))
    batch(p, c("rs1", if (p == "replace") "rs4" else "rs2", "rs3"),
          if (p == "swap") c("L1,L2", "NA", "L1") else c("L1,L2", "L1", "NA"))
invisible(run("compare_modes", c("ex", "same=copy", "member=swap", "variant=replace")))
m <- read.delim("ex.modes.tsv")
print(m[c("run", "variants_differ", "sets_members_differ")])
stopifnot(same$pip_identical_text, same$exact_coverage_identical,
          !pip_change$pip_identical_text, pip_change$exact_coverage_identical,
          cov_change$pip_identical_text, !cov_change$exact_coverage_identical,
          identical(m$variants_differ, c(0L, 0L, 1L)), identical(m$sets_members_differ, c(0L, 1L, 1L)))

# No credible sets is valid. A missing member in a declared set is not.
writeLines(c("region_id\tstatus\tn_used\tn_cs", "reg\tok\t3\t0"), "empty.regions.tsv")
writeLines("region_id\tcs\tsize\tcoverage\ttop_panel_id", "empty.cs.tsv")
f <- gzfile("empty.variants.tsv.gz", "wt")
writeLines(c("region_id\tpanel_id\tcs\tpip", paste("reg", c("rs1","rs2","rs3"), "NA", 0, sep = "\t")), f)
close(f)
invisible(run("compare_modes", c("empty", "same=empty", "extra=ex")))
stopifnot(identical(read.delim("empty.modes.tsv")$sets_in_one_only, c(0L, 2L)))
batch("missing", c("rs1", "rs2", "rs3"), c("L1,L2", "NA", "NA"))
invisible(run("compare_modes", c("ex", "short=missing"), FALSE))

# Missing evidence cannot be replaced with the default result or reported as a match.
unlink("fast_exact.variants.tsv")
single(NULL, "0.5", FALSE)
unlink("fast_exact.cs.tsv")
single("0.5", NULL, FALSE)
writeLines(c("cs\tsize\tmembers", "L1\t1\t1"), "fast_exact.cs.tsv")
single("0.5", NULL, FALSE)
writeLines(c("label\tstep\twall_s\tuser_s\tsys_s\tmaxrss_kb\texit",
             paste("size_ldl_test", c("fast_fit_t1", "stock_fit", "fast_ld", "plink2_ld"),
                   1, 1, 0, 4000, 0, sep = "\t")), "timings.tsv")
count <- function(row) {
    write.table(row, "info.tsv", quote = FALSE, row.names = FALSE, sep = "\t")
    grep("Exact mode against stock", run("summarise_bench", "."), value = TRUE)
}
stopifnot(any(grepl("1 of 1", count(same))), any(grepl("0 of 1", count(cov_change))))
same$exact_coverage_identical <- NA
stopifnot(any(grepl("0 of 1", count(same))))
cat("Validator controls passed\n")
