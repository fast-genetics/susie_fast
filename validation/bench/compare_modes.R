# The improved mode against the exact mode, one correction at a time (port-tool skill, step 7).
# Usage: Rscript compare_modes.R <prefix of the --exact run> <label=prefix of another run> ...
# Every run is `susie_fast finemap --all-variants` on the same regions. For each run: the regions
# whose status, variants or number of credible sets differ from the exact mode, the credible sets
# whose members or coverage differ, and the largest difference of a PIP.
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "binary64.R"))
rd <- function(p) {
    r <- fread(paste0(p, ".regions.tsv"), colClasses = list(character = "region_id"))
    sets <- fread(paste0(p, ".cs.tsv"), colClasses = list(character = c("region_id", "cs", "coverage")))
    v <- fread(cmd = paste("zcat", shQuote(paste0(p, ".variants.tsv.gz"))),
               colClasses = list(character = c("region_id", "panel_id", "cs", "pip")))
    stopifnot(all(c("region_id", "status", "n_cs", "n_used") %in% names(r)),
              all(c("region_id", "panel_id", "cs", "pip") %in% names(v)),
              all(c("region_id", "cs", "size", "coverage") %in% names(sets)),
              !anyDuplicated(r$region_id), !anyNA(v$panel_id),
              !anyDuplicated(v, by = c("region_id", "panel_id")),
              !anyDuplicated(sets, by = c("region_id", "cs")))
    v[, pip := binary64(pip)]
    sets[, coverage := binary64(coverage)]
    # A variant can belong to multiple sets. Keep the IDs themselves, including
    # the non-leading members, without joining them into a delimited string.
    ids <- v[!is.na(cs) & cs != "NA" & cs != "",
             .(cs = as.character(unlist(strsplit(cs, ",", fixed = TRUE)))), by = .(region_id, panel_id)]
    members <- ids[, .(members = list(sort(panel_id))), by = .(region_id, cs)]
    sets <- merge(sets, members, by = c("region_id", "cs"), all = TRUE)
    stopifnot(all(lengths(sets$members) == sets$size))
    fitted <- r[status == "ok"]
    counts <- function(t) tabulate(match(t$region_id, fitted$region_id), nbins = nrow(fitted))
    stopifnot(all(sets$region_id %in% fitted$region_id), all(v$region_id %in% fitted$region_id),
              all(fitted$n_cs == counts(sets)), all(fitted$n_used == counts(v)))
    list(r = r, c = sets, v = v)
}
ex <- rd(a[1])
cat(sprintf("exact mode: %d regions, %d fitted, %d credible sets, %d variants\n", nrow(ex$r), sum(ex$r$status == "ok"), nrow(ex$c), nrow(ex$v)))
res <- rbindlist(lapply(strsplit(a[-1], "="), function(x) {
    o <- rd(x[2])
    stopifnot(setequal(ex$r$region_id, o$r$region_id))
    m <- merge(ex$r[, .(region_id, status, n_cs)], o$r[, .(region_id, status2 = status, n_cs2 = n_cs)], by = "region_id")
    cs <- merge(ex$c[, .(region_id, cs, members, coverage)], o$c[, .(region_id, cs, members2 = members, coverage2 = coverage)], by = c("region_id", "cs"), all = TRUE)
    common <- cs[!is.na(coverage) & !is.na(coverage2)]
    both <- m[status == "ok" & status2 == "ok", region_id]
    # Compare the variants in output order even when the two counts agree.
    variants <- function(t) t[region_id %in% both, .(ids = list(panel_id)), by = region_id][order(region_id), ids]
    changed <- function(a, b) sum(!vapply(seq_along(a), function(i) identical(a[[i]], b[[i]]), FALSE))
    v <- merge(ex$v[, .(region_id, panel_id, pip)], o$v[, .(region_id, panel_id, pip2 = pip)], by = c("region_id", "panel_id"))
    vd <- v[, .(d = max(abs(pip - pip2))), by = region_id]
    data.table(run = x[1], regions = nrow(m), status_differs = m[, sum(status != status2)],
               variants_differ = changed(variants(ex$v), variants(o$v)),
               n_cs_differs = m[status == "ok" & status2 == "ok", sum(n_cs != n_cs2)],
               sets_in_one_only = cs[, sum(is.na(coverage) | is.na(coverage2))],
               sets_members_differ = changed(common$members, common$members2),
               sets_coverage_differs = common[, sum(coverage != coverage2)],
               regions_pip_differs = vd[, sum(d > 0)], max_abs_pip_diff = if (nrow(vd)) max(vd$d) else NA_real_,
               regions_pip_differs_1e6 = vd[, sum(d > 1e-6)])
}))
print(res)
fwrite(res, paste0(a[1], ".modes.tsv"), sep = "\t")
