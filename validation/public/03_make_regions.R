# Regions for the public validation.
#   GTEx: genes for which the eQTL Catalogue reports a credible set, per tissue. The window is
#         centred on the lead variant of the gene's first set; its half-width is drawn from
#         100 kb, 250 kb, 500 kb and 1 Mb so that region sizes span a wide range.
#   GWAS: one window per genome-wide significant locus (|z| > 5.4513, leads at least 500 kb apart),
#         same half-widths.
# Usage: Rscript 03_make_regions.R <download dir> <genes per tissue> <out prefix> [both | gtex | gwas]
# Writes <out>.gtex.tsv, <out>.gwas.tsv (region_id, chr, start, end, sumstats, phenotype) and
# <out>.gtex_all.tsv (every gene with a set, at the published 2 Mb window, for the timing run).
suppressPackageStartupMessages({library(data.table); library(dplyr)})
a <- commandArgs(trailingOnly = TRUE)
dir <- a[1]; per_tissue <- as.integer(a[2]); out <- a[3]; which <- if (length(a) > 3) a[4] else "both"
set.seed(20261117)
widths <- c(1e5, 2.5e5, 5e5, 1e6); width_p <- c(0.20, 0.45, 0.30, 0.05)
datasets <- fread(file.path(dir, "gtex/datasets.txt"), header = FALSE, col.names = c("id", "tissue"), data.table = FALSE)

if (which %in% c("both", "gtex")) {
gtex_all <- bind_rows(lapply(seq_len(nrow(datasets)), function(i) {
    d <- datasets[i, ]
    cs <- fread(file.path(dir, "gtex", paste0(d$id, ".credible_sets.tsv.gz")), data.table = FALSE)
    cs %>% group_by(molecular_trait_id) %>% slice_max(pip, n = 1, with_ties = FALSE) %>% ungroup() %>%
        mutate(lead_pos = as.integer(sub("^chr[^_]+_([0-9]+)_.*$", "\\1", variant)),
               chr = sub("^chr", "", sub(":.*$", "", region)),
               # the published window of a gene near a chromosome start begins below zero ("chr19:-468240-1531760")
               pub_start = pmax(1L, as.integer(sub("^[^:]*:(-?[0-9]+)-[0-9]+$", "\\1", region))), pub_end = as.integer(sub("^.*-", "", region))) %>%
        filter(chr %in% as.character(1:22)) %>%
        transmute(tissue = d$tissue, dataset = d$id, phenotype = molecular_trait_id, chr, lead_pos, pub_start, pub_end,
                  sumstats = file.path(dir, "gtex", paste0(d$id, ".all.tsv.gz")))
}))
fwrite(gtex_all %>% transmute(region_id = paste("gtex", tissue, phenotype, sep = "::"), chr, start = pmax(1L, pub_start), end = pub_end, sumstats, phenotype),
       paste0(out, ".gtex_all.tsv"), sep = "\t")
gtex <- gtex_all %>% group_by(dataset) %>% slice_sample(n = per_tissue) %>% ungroup() %>%
    mutate(half = sample(widths, n(), replace = TRUE, prob = width_p),
           start = pmax(1L, pub_start, as.integer(lead_pos - half)), end = pmin(pub_end, as.integer(lead_pos + half))) %>%
    transmute(region_id = paste("gtex", tissue, phenotype, sprintf("%s:%d-%d", chr, start, end), sep = "::"), chr, start, end, sumstats, phenotype)
fwrite(gtex, paste0(out, ".gtex.tsv"), sep = "\t")
cat(nrow(gtex), "GTEx regions,", nrow(gtex_all), "GTEx genes with a set\n")

}

if (which %in% c("both", "gwas")) {
set.seed(20261118)
gwas_files <- list.files(file.path(dir, "gwas"), pattern = "\\.h\\.tsv\\.gz$", full.names = TRUE)
gwas <- bind_rows(lapply(gwas_files, function(f) {
    # significance and the ranking of leads use |z| (5.4513 is p = 5e-8), not the p-value column:
    # p-values below 1e-308 are stored as 0 and tie. Needs about 4 GB of memory.
    d <- fread(f, select = c("chromosome", "base_pair_location", "beta", "standard_error"), data.table = FALSE) %>%
        filter(chromosome %in% 1:22, standard_error > 0, abs(beta / standard_error) > 5.4513) %>%
        mutate(abs_z = abs(beta / standard_error)) %>% arrange(desc(abs_z))
    leads <- list()
    while (nrow(d)) {
        lead <- d %>% slice(1)
        leads[[length(leads) + 1]] <- lead
        d <- d %>% filter(!(chromosome == lead$chromosome & abs(base_pair_location - lead$base_pair_location) < 5e5))
    }
    id <- sub("\\.h\\.tsv\\.gz$", "", basename(f))
    bind_rows(leads) %>% mutate(half = sample(widths, n(), replace = TRUE, prob = width_p),
                     start = pmax(1L, as.integer(base_pair_location - half)), end = as.integer(base_pair_location + half)) %>%
        transmute(region_id = paste("gwas", id, sprintf("%s:%d-%d", chromosome, start, end), sep = "::"), chr = as.character(chromosome),
                  start, end, sumstats = f, phenotype = NA_character_)
}))
fwrite(gwas, paste0(out, ".gwas.tsv"), sep = "\t", na = "NA")
cat(nrow(gwas), "GWAS regions\n")
}
