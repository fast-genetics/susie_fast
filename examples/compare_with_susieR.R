# The SORT1 liver eQTL of the example, fitted by stock susieR on the LD matrix that
# `susie_fast ld` writes, next to the susie_fast result. Run from the examples/ directory after
# the commands in README.md:   Rscript compare_with_susieR.R
library(susieR)
ss <- read.delim(gzfile("data/gtex_liver_sort1.tsv.gz"))
ss <- ss[ss$molecular_trait_id == "ENSG00000134243", ]
ss <- ss[!duplicated(ss[, c("position", "ref", "alt")]), ]            # one row per variant
ids <- readLines("out/sort1.ld.vars")                                   # the variants of the matrix, in order
ss$panel_id <- sprintf("chr%s:%d:%s:%s", ss$chromosome, ss$position, ss$ref, ss$alt)
ss <- ss[match(ids, ss$panel_id), ]
p <- length(ids)
R <- matrix(readBin("out/sort1.ld.f32", "numeric", size = 4, n = p^2), p, p)
fit <- susie_rss(z = ss$beta / ss$se, R = R, n = as.integer(median(ss$an / 2)))
fast <- read.delim(gzfile("out/gtex_liver.variants.tsv.gz"))
fast <- fast[fast$region_id == "SORT1_liver", ]
cat("variants:", p, " same order:", identical(fast$panel_id, ids), "\n")
cat("largest difference in PIP:", max(abs(fit$pip - fast$pip)), "\n")
print(fit$sets$cs)
