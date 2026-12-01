# The improved mode against the exact mode, one correction at a time (port-tool skill, step 7).
# Usage: Rscript compare_modes.R <prefix of the --exact run> <label=prefix of another run> ...
# Every run is `susie_fast finemap --all-variants` on the same regions. For each run: the regions
# whose status, variants or number of credible sets differ from the exact mode, the credible sets
# whose members or coverage differ, and the largest difference of a PIP.
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
gz <- function(f) fread(cmd = paste("zcat", shQuote(f)))   # fread reads .gz only with R.utils
rd <- function(p) list(r = fread(paste0(p, ".regions.tsv")), c = fread(paste0(p, ".cs.tsv")), v = gz(paste0(p, ".variants.tsv.gz")))
ex <- rd(a[1])
cat(sprintf("exact mode: %d regions, %d fitted, %d credible sets, %d variants\n", nrow(ex$r), sum(ex$r$status == "ok"), nrow(ex$c), nrow(ex$v)))
res <- rbindlist(lapply(strsplit(a[-1], "="), function(x) {
    o <- rd(x[2])
    m <- merge(ex$r[, .(region_id, status, n_variants = n_used, n_cs)], o$r[, .(region_id, status2 = status, n_variants2 = n_used, n_cs2 = n_cs)], by = "region_id")
    cs <- merge(ex$c[, .(region_id, cs, members = paste(size, top_panel_id), coverage)], o$c[, .(region_id, cs, members2 = paste(size, top_panel_id), coverage2 = coverage)], by = c("region_id", "cs"), all = TRUE)
    v <- merge(ex$v[, .(region_id, panel_id, pip)], o$v[, .(region_id, panel_id, pip2 = pip)], by = c("region_id", "panel_id"))
    vd <- v[, .(d = max(abs(pip - pip2))), by = region_id]
    data.table(run = x[1], regions = nrow(m), status_differs = m[, sum(status != status2)],
               variants_differ = m[status == "ok" & status2 == "ok", sum(n_variants != n_variants2)],
               n_cs_differs = m[status == "ok" & status2 == "ok", sum(n_cs != n_cs2)],
               sets_in_one_only = cs[, sum(is.na(members) | is.na(members2))],
               sets_members_differ = cs[!is.na(members) & !is.na(members2), sum(members != members2)],
               sets_coverage_differs = cs[!is.na(members) & !is.na(members2), sum(coverage != coverage2)],
               regions_pip_differs = vd[, sum(d > 0)], max_abs_pip_diff = vd[, max(d)],
               regions_pip_differs_1e6 = vd[, sum(d > 1e-6)])
}))
print(res)
fwrite(res, paste0(a[1], ".modes.tsv"), sep = "\t")
