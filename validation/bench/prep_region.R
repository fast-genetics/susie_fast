# Match the summary statistics of one region to the reference panel, the way the stock
# pipeline of validation/03_stock_reference.R does (tabix, fread, position and alleles).
# Usage: Rscript prep_region.R <sumstats.tsv.gz> <chr> <start> <end> <phenotype or NA> <panel prefix> <out dir>
# Environment: COLS (name map, as in docs/VALIDATION.md), TABIX.
# Writes <out dir>/keep.txt (panel ids) and <out dir>/shared.tsv.
suppressPackageStartupMessages({library(data.table); library(dplyr)})
a <- commandArgs(trailingOnly = TRUE)
ss_file <- a[1]; chr <- a[2]; start <- as.integer(a[3]); end <- as.integer(a[4]); pheno <- a[5]; panel <- a[6]; out <- a[7]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
colmap <- strsplit(strsplit(Sys.getenv("COLS", ""), ",")[[1]], "=")
con <- gzfile(ss_file); h <- strsplit(readLines(con, n = 1), "\t")[[1]]; close(con)
for (m in colmap) h[h == m[2]] <- m[1]
lines <- system2(Sys.getenv("TABIX", "tabix"), c(ss_file, sprintf("%s:%d-%d", chr, start, end)), stdout = TRUE)
ss <- fread(text = lines, header = FALSE, col.names = h, data.table = FALSE)
if (pheno != "NA") ss <- ss %>% filter(phenotype_id == pheno)
ss <- ss %>% filter(!is.na(beta), se > 0) %>% distinct(pos, REF, ALT, beta, se, .keep_all = TRUE)
allele_key <- function(pos, a, b) paste(pos, pmin(toupper(a), toupper(b)), pmax(toupper(a), toupper(b)), sep = "_")
bim <- fread(paste0(panel, ".bim"), header = FALSE, col.names = c("chr", "panel_id", "cm", "pos", "A1", "A2"), data.table = FALSE)
pw <- bim %>% filter(pos >= start, pos <= end) %>% mutate(key = allele_key(pos, A1, A2)) %>% distinct(key, .keep_all = TRUE)
shared <- ss %>% mutate(key = allele_key(pos, ALT, REF)) %>% inner_join(pw %>% select(key, panel_id, A1, A2), by = "key")
shared <- shared %>% filter(!key %in% key[duplicated(key)])    # a panel variant claimed by two rows is left out
fwrite(shared %>% select(panel_id), file.path(out, "keep.txt"), col.names = FALSE, quote = FALSE)
fwrite(shared %>% select(panel_id, A1, A2, ALT, beta, se, N), file.path(out, "shared.tsv"), sep = "\t")
cat(sprintf("prep: %d rows of summary statistics, %d panel variants in the window, %d shared\n", nrow(ss), nrow(pw), nrow(shared)))
