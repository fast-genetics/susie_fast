# z-scores in the order of the LD matrix that plink2 wrote, oriented to the panel's first allele.
# Usage: Rscript make_z.R <dir> [N_SCALE]   reads shared.tsv and ld.unphased.vcor1.bin.vars, writes z.tsv and n.txt
suppressPackageStartupMessages({library(data.table); library(dplyr)})
a <- commandArgs(trailingOnly = TRUE); d <- a[1]; n_scale <- if (length(a) > 1) as.numeric(a[2]) else 1
vars <- readLines(file.path(d, "ld.unphased.vcor1.bin.vars"))
al <- data.frame(panel_id = vars) %>% left_join(fread(file.path(d, "shared.tsv"), data.table = FALSE), by = "panel_id")
flip <- toupper(al$ALT) == toupper(al$A2)
fwrite(data.frame(id = vars, z = (al$beta / al$se) * if_else(flip, -1, 1)), file.path(d, "z.tsv"), sep = "\t")
writeLines(as.character(as.integer(median(al$N * n_scale, na.rm = TRUE))), file.path(d, "n.txt"))
