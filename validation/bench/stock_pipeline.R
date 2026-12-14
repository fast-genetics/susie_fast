# The stock pipeline over a list of regions, in one R session: for every region tabix + fread,
# matching to the panel, plink2 for the LD matrix, susieR::susie_rss() with default settings.
# Usage: Rscript stock_pipeline.R <regions.tsv> <panel prefix with {chr}> <out prefix> <scratch dir>
# Environment: COLS, N_SCALE, PLINK2, TABIX as in docs/VALIDATION.md.
# Writes <out prefix>.regions.tsv (one row per region with the seconds of each step and the time
# since the start of the session) and <out prefix>.pip.tsv.gz (region, variant, PIP with 17 digits) and
# <out prefix>.cs.tsv (region, credible set, size, coverage) and <out prefix>.members.tsv (region, credible set,
# variant id: the members of every set).
t_session <- proc.time()[["elapsed"]]
suppressPackageStartupMessages({library(data.table); library(dplyr); library(susieR)})
a <- commandArgs(trailingOnly = TRUE)
regions <- fread(a[1], data.table = FALSE) %>% mutate(chr = as.character(chr)); PANEL <- a[2]; out <- a[3]; tmp <- a[4]
dir.create(tmp, showWarnings = FALSE, recursive = TRUE); dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
PLINK2 <- Sys.getenv("PLINK2", "plink2"); TABIX <- Sys.getenv("TABIX", "tabix"); N_SCALE <- as.numeric(Sys.getenv("N_SCALE", "1"))
colmap <- strsplit(strsplit(Sys.getenv("COLS", ""), ",")[[1]], "=")
headers <- list(); bims <- list()
ss_header <- function(f) {
    if (is.null(headers[[f]])) { con <- gzfile(f); h <- strsplit(readLines(con, n = 1), "\t")[[1]]; close(con); for (m in colmap) h[h == m[2]] <- m[1]; headers[[f]] <<- h }
    headers[[f]]
}
panel_of <- function(chr) gsub("{chr}", sub("^chr", "", chr), PANEL, fixed = TRUE)
read_bim <- function(chr) {     # the variant table of a chromosome is read once per session
    if (is.null(bims[[chr]])) bims[[chr]] <<- fread(paste0(panel_of(chr), ".bim"), header = FALSE, col.names = c("chr", "panel_id", "cm", "pos", "A1", "A2"), data.table = FALSE) %>% select(panel_id, pos, A1, A2)
    bims[[chr]]
}
allele_key <- function(pos, a, b) paste(pos, pmin(toupper(a), toupper(b)), pmax(toupper(a), toupper(b)), sep = "_")
el <- function() proc.time()[["elapsed"]]
pips <- list(); css <- list(); mems <- list()
res <- bind_rows(lapply(seq_len(nrow(regions)), function(i) {
    r <- regions[i, ]; t0 <- el()
    row <- data.frame(region_id = r$region_id, status = "ok", p = NA, n = NA, read_s = NA, plink_s = NA, fit_s = NA, niter = NA, converged = NA, n_cs = NA)
    done <- function(status) { row$status <- status; row$since_start_s <- el() - t_session; row }
    lines <- system2(TABIX, c(r$sumstats, sprintf("%s:%d-%d", r$chr, r$start, r$end)), stdout = TRUE)
    if (!length(lines)) return(done("too_few_sumstats"))
    ss <- fread(text = lines, header = FALSE, col.names = ss_header(r$sumstats), data.table = FALSE)
    if (!is.na(r$phenotype)) ss <- ss %>% filter(phenotype_id == r$phenotype)
    ss <- ss %>% filter(!is.na(beta), se > 0) %>% distinct(pos, REF, ALT, beta, se, .keep_all = TRUE)
    if (nrow(ss) < 20) return(done("too_few_sumstats"))
    pw <- read_bim(r$chr) %>% filter(pos >= r$start, pos <= r$end) %>% mutate(key = allele_key(pos, A1, A2)) %>% distinct(key, .keep_all = TRUE)
    shared <- ss %>% mutate(key = allele_key(pos, ALT, REF)) %>% inner_join(pw %>% select(key, panel_id, A1, A2), by = "key")
    if (anyDuplicated(shared$key)) return(done("duplicate_variant"))
    if (nrow(shared) < 20) return(done("too_few_shared"))
    keep <- file.path(tmp, "keep.txt"); prefix <- file.path(tmp, "ld"); bin <- paste0(prefix, ".unphased.vcor1.bin"); vars_file <- paste0(bin, ".vars")
    unlink(c(bin, vars_file)); fwrite(shared %>% select(panel_id), keep, col.names = FALSE, quote = FALSE)
    t1 <- el()
    system2(PLINK2, c("--bfile", panel_of(r$chr), "--extract", keep, "--maf", "0.01", "--r-unphased", "square", "bin4", "ref-based", "--threads", "1", "--out", prefix), stdout = FALSE, stderr = FALSE)
    t2 <- el()
    if (!file.exists(vars_file)) return(done("no_ld_matrix"))
    vars <- readLines(vars_file); p <- length(vars)
    if (p < 20) return(done("too_few_after_maf"))
    al <- data.frame(panel_id = vars) %>% left_join(shared, by = "panel_id")
    z <- (al$beta / al$se) * if_else(toupper(al$ALT) == toupper(al$A2), -1, 1); n <- as.integer(median(al$N * N_SCALE, na.rm = TRUE))
    R <- matrix(readBin(bin, "numeric", size = 4, n = p^2), p, p)
    t3 <- el(); set.seed(1)
    fit <- tryCatch(suppressWarnings(suppressMessages(susie_rss(z = z, R = R, n = n))), error = function(e) list(error = conditionMessage(e)))
    t4 <- el()
    row$p <- p; row$n <- n; row$read_s <- (t1 - t0) + (t3 - t2); row$plink_s <- t2 - t1; row$fit_s <- t4 - t3
    if (!is.null(fit$error)) return(done("susie_error"))
    row$niter <- fit$niter; row$converged <- fit$converged; row$n_cs <- length(fit$sets$cs)
    pips[[i]] <<- data.frame(region_id = r$region_id, id = vars, pip = sprintf("%.17g", fit$pip))
    if (length(fit$sets$cs)) css[[i]] <<- data.frame(region_id = r$region_id, cs = names(fit$sets$cs), size = lengths(fit$sets$cs), coverage = sprintf("%.17g", fit$sets$coverage))
    if (length(fit$sets$cs)) mems[[i]] <<- data.frame(region_id = r$region_id, cs = rep(names(fit$sets$cs), lengths(fit$sets$cs)), id = vars[unlist(fit$sets$cs)])
    done("ok")
}))
fwrite(res, paste0(out, ".regions.tsv"), sep = "\t")
fwrite(bind_rows(pips), paste0(out, ".pip.tsv.gz"), sep = "\t")
fwrite(bind_rows(css), paste0(out, ".cs.tsv"), sep = "\t")
fwrite(bind_rows(mems), paste0(out, ".members.tsv"), sep = "\t")
cat(sprintf("stock pipeline: %d regions, %d fitted, %.1f s\n", nrow(res), sum(res$status == "ok"), el() - t_session))
