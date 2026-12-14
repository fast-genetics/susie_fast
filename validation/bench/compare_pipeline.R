# Do the stock pipeline and susie_fast finemap give the same result on a list of regions?
# Usage: Rscript compare_pipeline.R <stock prefix> <susie_fast prefix>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
gz <- function(f) fread(cmd = paste("zcat", shQuote(f)))   # fread reads .gz only with R.utils
s <- gz(paste0(a[1], ".pip.tsv.gz")); f <- gz(paste0(a[2], ".variants.tsv.gz"))
sr <- fread(paste0(a[1], ".regions.tsv")); fr <- fread(paste0(a[2], ".regions.tsv"))
both <- intersect(sr[status == "ok", region_id], fr[status == "ok", region_id])
s <- s[region_id %in% both]; f <- f[region_id %in% both]
same_vars <- s[, .(v = paste(id, collapse = " ")), by = region_id][f[, .(v = paste(panel_id, collapse = " ")), by = region_id], on = "region_id"][, sum(v == i.v)]
m <- merge(s, f[, .(region_id, id = panel_id, fast_pip = pip)], by = c("region_id", "id"))
it <- merge(sr[, .(region_id, niter, n_cs)], fr[, .(region_id, fast_niter = niter, fast_n_cs = n_cs)], by = "region_id")[region_id %in% both]
sc <- if (file.exists(paste0(a[1], ".cs.tsv")) && file.size(paste0(a[1], ".cs.tsv")) > 1) fread(paste0(a[1], ".cs.tsv")) else data.table(region_id = character(), cs = character(), size = integer(), coverage = numeric())
fc <- fread(paste0(a[2], ".cs.tsv"))[region_id %in% both, .(region_id, cs, fast_size = size, fast_coverage = coverage)]
cm <- merge(sc[region_id %in% both], fc, by = c("region_id", "cs"), all = TRUE)
# the members of every set: the variants of the fast table that carry the set's label in `cs`, against the stock table of members
mem_file <- paste0(a[1], ".members.tsv")
if (file.exists(mem_file) && file.size(mem_file) > 1) {
    sm <- fread(mem_file)[region_id %in% both, .(m = paste(sort(id), collapse = "|")), by = .(region_id, cs)]
    fv <- f[region_id %in% both & !is.na(cs) & cs != "NA" & cs != ""][, .(cs = unlist(strsplit(as.character(cs), ","))), by = .(region_id, id = panel_id)]
    fm <- fv[, .(fm = paste(sort(id), collapse = "|")), by = .(region_id, cs)]
    mm <- merge(sm, fm, by = c("region_id", "cs"), all = TRUE)
    cat(sprintf("members of credible sets: stock %d, susie_fast %d, same set with the same member variants: %d, different: %d\n",
                nrow(sm), nrow(fm), mm[!is.na(m) & !is.na(fm) & m == fm, .N], mm[is.na(m) | is.na(fm) | m != fm, .N]))
} else cat("members of credible sets: not compared (no <stock prefix>.members.tsv)\n")
# 17 significant digits give back the same double, so == is a comparison of every bit
cat(sprintf("stock fitted %d, susie_fast fitted %d, both %d\nsame variants in the same order: %d regions\nsame iterations: %d, same number of credible sets: %d\nPIPs compared: %d, different: %d (largest difference %.2g)\ncredible sets: stock %d, susie_fast %d, same set with the same size and coverage: %d\n",
            sum(sr$status == "ok"), sum(fr$status == "ok"), length(both), same_vars, sum(it$niter == it$fast_niter), sum(it$n_cs == it$fast_n_cs),
            nrow(m), m[, sum(pip != fast_pip)], m[, max(abs(pip - fast_pip))],
            nrow(sc[region_id %in% both]), nrow(fc), cm[, sum(!is.na(size) & !is.na(fast_size) & size == fast_size & coverage == fast_coverage)]))
