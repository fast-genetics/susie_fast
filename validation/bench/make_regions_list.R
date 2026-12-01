# Region list for a batch benchmark: the rows of a list of validation/public/regions whose
# summary-statistics file matches a pattern, in a fixed random order, with the path of the
# data directory put in front of the file name.
# Usage: Rscript make_regions_list.R <list.tsv.gz> <pattern, e.g. QTD000266 or .> <data dir> <out.tsv> [at most N]
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
r <- fread(cmd = paste("zcat", shQuote(a[1]))); r <- r[grepl(a[2], sumstats)]
r[, sumstats := file.path(a[3], sumstats)]
set.seed(1); r <- r[sample(.N)]
if (length(a) > 4) r <- head(r, as.integer(a[5]))
fwrite(r, a[4], sep = "\t", quote = FALSE, na = "NA")
cat(nrow(r), "regions\n")
