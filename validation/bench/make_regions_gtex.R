# Region list for the "number of regions" benchmark: genes of one GTEx tissue with a published
# credible set, on the given chromosomes, a window of <width> around the centre of the
# published window, in a fixed random order.
# Usage: Rscript make_regions_gtex.R <gtex_all.tsv.gz> <dataset id, e.g. QTD000356> <chromosomes, e.g. 1,6,19,22> <width bp> <data dir> <out.tsv>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
r <- fread(cmd = paste("zcat", shQuote(a[1]))); r <- r[grepl(a[2], sumstats) & chr %in% as.integer(strsplit(a[3], ",")[[1]])]
w <- as.integer(a[4]); mid <- (r$start + r$end) %/% 2
r[, `:=`(start = pmax(1L, mid - w %/% 2L), end = mid + w %/% 2L, sumstats = file.path(a[5], sumstats))]
set.seed(1); r <- r[sample(.N)]
fwrite(r, a[6], sep = "\t", quote = FALSE, na = "NA")
cat(nrow(r), "regions\n")
