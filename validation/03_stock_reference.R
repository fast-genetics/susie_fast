# Stage 1 of the equivalence campaign (the expensive one, run once): for every region build the
# inputs the stock way (tabix window, fread, plink2 LD), fit stock susieR under every
# configuration and every susieR version, and keep one digest per fit.
#
# Usage: Rscript 03_stock_reference.R <regions.tsv> <chunk> <n_chunks> <out_dir>
# Environment: PANEL (PLINK1 prefix, "{chr}" in it for per-chromosome filesets), PLINK2, TABIX, SUSIER_LIBS ("name=lib;name=lib", empty lib =
# default library), MAX_P (skip larger regions), SCRATCH, CONFIGS (comma list, default all),
# FIT_TIMEOUT (seconds after which a stock fit is abandoned and recorded as a timeout),
# REGION_TIMEOUT (seconds after which the remaining fits of a region are recorded as timeouts).
# regions.tsv: region_id, chr, start, end, sumstats, phenotype (NA = no filter).
# Summary statistics: bgzip + tabix with a header. COLS maps the names used here to the file's,
# e.g. COLS="chr=chromosome,pos=position,REF=ref,ALT=alt,N=an,phenotype_id=molecular_trait_id";
# N_SCALE multiplies N (0.5 if the column counts alleles).
suppressPackageStartupMessages({library(data.table); library(dplyr)})
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "compare_lib.R")); source(file.path(here, "configs.R"))
a <- commandArgs(trailingOnly = TRUE)
chunk <- as.integer(a[2]); n_chunks <- as.integer(a[3]); out_dir <- a[4]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_file <- file.path(out_dir, sprintf("stock_%05d.rds", chunk))
if (file.exists(out_file)) quit(save = "no")
PANEL <- Sys.getenv("PANEL"); PLINK2 <- Sys.getenv("PLINK2", "plink2"); TABIX <- Sys.getenv("TABIX", "tabix")
MAX_P <- as.integer(Sys.getenv("MAX_P", "6000"))
only <- strsplit(Sys.getenv("CONFIGS", ""), ",")[[1]]
libs <- strsplit(strsplit(Sys.getenv("SUSIER_LIBS", "default="), ";")[[1]], "=")
libs <- setNames(lapply(libs, function(x) if (length(x) > 1) x[2] else ""), vapply(libs, `[`, "", 1))
regions <- fread(a[1], data.table = FALSE) %>% mutate(chr = as.character(chr)) %>% filter(row_number() %% n_chunks == chunk %% n_chunks)
tmp <- tempfile("stockref_", tmpdir = Sys.getenv("SCRATCH", tempdir())); dir.create(tmp, recursive = TRUE)

# Finished regions are kept in a partial file, so a job that hits its time limit loses only the
# region it was working on, and a rerun of the chunk continues where it stopped.
part_file <- paste0(out_file, ".part")
done <- if (file.exists(part_file)) readRDS(part_file) else list()
# PANEL may hold "{chr}" for per-chromosome filesets. plink2 parses the whole variant table of
# a fileset in every call, so per-chromosome files cut what each region reads many times over.
panel_of <- function(chr) gsub("{chr}", sub("^chr", "", chr), PANEL, fixed = TRUE)
per_chr <- grepl("{chr}", PANEL, fixed = TRUE)
read_bim <- function(prefix) fread(paste0(prefix, ".bim"), header = FALSE, col.names = c("chr", "panel_id", "cm", "pos", "A1", "A2"), data.table = FALSE) %>%
    mutate(chr = sub("^chr", "", as.character(chr))) %>% select(chr, panel_id, pos, A1, A2)
# With per-chromosome filesets the variant table is read per region, inside the region's child
# process, so the parent process stays small. A whole-genome table is read once, here.
bim_all <- if (per_chr) NULL else read_bim(PANEL) %>% filter(chr %in% sub("^chr", "", regions$chr[!regions$region_id %in% names(done)]))
allele_key <- function(pos, a, b) paste(pos, pmin(toupper(a), toupper(b)), pmax(toupper(a), toupper(b)), sep = "_")
headers <- list()
colmap <- strsplit(strsplit(Sys.getenv("COLS", ""), ",")[[1]], "=")
N_SCALE <- as.numeric(Sys.getenv("N_SCALE", "1"))
ss_header <- function(f) {
    if (is.null(headers[[f]])) {
        # only the first line is read. fread() on a .gz file first decompresses the WHOLE file
        # into the temporary directory, tens of gigabytes for a genome-wide table.
        con <- gzfile(f); h <- strsplit(readLines(con, n = 1), "\t")[[1]]; close(con)
        for (m in colmap) h[h == m[2]] <- m[1]
        headers[[f]] <<- h
    }
    headers[[f]]
}

# the inputs of one region, built as the stock pipeline builds them
region_inputs <- function(r) {
    lines <- system2(TABIX, c(r$sumstats, sprintf("%s:%d-%d", r$chr, r$start, r$end)), stdout = TRUE)
    if (!length(lines)) return(list(status = "too_few_sumstats"))
    ss <- fread(text = lines, header = FALSE, col.names = ss_header(r$sumstats), data.table = FALSE)
    if (!is.na(r$phenotype)) ss <- ss %>% filter(phenotype_id == r$phenotype)
    ss <- ss %>% filter(!is.na(beta), se > 0)
    # the eQTL Catalogue repeats a row for every rsID of a variant: rows that agree in alleles,
    # beta and se are one observation
    ss <- ss %>% distinct(pos, REF, ALT, beta, se, .keep_all = TRUE)
    if (nrow(ss) < 20) return(list(status = "too_few_sumstats"))
    bim <- if (per_chr) read_bim(panel_of(r$chr)) else bim_all
    pw <- bim %>% filter(chr == sub("^chr", "", r$chr), pos >= r$start, pos <= r$end) %>% mutate(key = allele_key(pos, A1, A2)) %>% distinct(key, .keep_all = TRUE)
    shared <- ss %>% mutate(key = allele_key(pos, ALT, REF)) %>% inner_join(pw %>% select(key, panel_id, A1, A2), by = "key")
    if (anyDuplicated(shared$key)) return(list(status = "duplicate_variant"))
    if (nrow(shared) < 20) return(list(status = "too_few_shared"))
    if (nrow(shared) > 3 * MAX_P) return(list(status = "skipped_too_large"))
    keep <- file.path(tmp, "keep.txt"); prefix <- file.path(tmp, "ld")
    bin <- paste0(prefix, ".unphased.vcor1.bin"); vars_file <- paste0(bin, ".vars")
    unlink(c(bin, vars_file))
    fwrite(shared %>% select(panel_id), keep, col.names = FALSE, quote = FALSE)
    t0 <- proc.time()[["elapsed"]]
    system2(PLINK2, c("--bfile", panel_of(r$chr), "--extract", keep, "--maf", "0.01", "--r-unphased", "square", "bin4", "ref-based", "--out", prefix), stdout = FALSE, stderr = FALSE)
    plink_s <- proc.time()[["elapsed"]] - t0
    if (!file.exists(vars_file)) return(list(status = "no_ld_matrix"))
    vars <- readLines(vars_file); p <- length(vars)
    if (p < 20) return(list(status = "too_few_after_maf"))
    if (p > MAX_P) return(list(status = "skipped_too_large"))
    al <- data.frame(panel_id = vars) %>% left_join(shared, by = "panel_id")
    flip <- toupper(al$ALT) == toupper(al$A2)
    list(status = "ok", ids = vars, z = (al$beta / al$se) * if_else(flip, -1, 1), n = as.integer(median(al$N * N_SCALE, na.rm = TRUE)), p = p,
         ld_md5 = unname(tools::md5sum(bin)), bin = bin, plink_s = plink_s, n_sumstats = nrow(ss), n_panel = nrow(pw))
}

one_region_result <- function(i, r) {
    inp <- region_inputs(r)
    out <- list(region_id = r$region_id, chr = r$chr, start = r$start, end = r$end, status = inp$status)
    if (inp$status != "ok") return(out)
    ld <- matrix(readBin(inp$bin, "numeric", size = 4, n = inp$p^2), inp$p, inp$p)
    cfgs <- make_configs(inp$z, inp$n, i)
    if (length(only)) cfgs <- cfgs[intersect(names(cfgs), only)]
    default_fit <- list()
    t_start <- proc.time()[["elapsed"]]
    fits <- bind_rows(lapply(names(libs), function(v) {
        if ("susieR" %in% loadedNamespaces()) unloadNamespace("susieR")
        suppressPackageStartupMessages(library(susieR, lib.loc = if (nzchar(libs[[v]])) libs[[v]] else NULL))
        ver <- as.character(packageVersion("susieR"))
        bind_rows(lapply(names(cfgs), function(nm) {
            # a region on which the fits keep running into their time limit would never end within
            # a job: once REGION_TIMEOUT is used up, the remaining fits are recorded as timeouts
            fit <- if (proc.time()[["elapsed"]] - t_start > REGION_TIMEOUT) list(error = "timeout", seconds = 0) else
                run_stock(cfgs[[nm]], ld, seed = 1, timeout = FIT_TIMEOUT)
            ok <- is.null(fit$error)
            # the default fit is kept in full (PIPs and sets) for the end-to-end comparison
            if (nm == "default" && ok) default_fit[[ver]] <<- list(pip = fit$pip, cs = fit$sets$cs, coverage = fit$sets$coverage,
                                                                 purity = fit$sets$purity, converged = fit$converged, niter = fit$niter)
            data.frame(susier = ver, config = nm, digest = fit_digest(fit), error = !ok, converged = if (ok) fit$converged else NA,
                       niter = if (ok) fit$niter else NA, n_cs = if (ok) length(fit$sets$cs) else NA,
                       max_cs = if (ok && length(fit$sets$cs)) max(lengths(fit$sets$cs)) else 0L, stock_s = fit$seconds)
        }))
    }))
    c(out, inp[c("ids", "z", "n", "p", "ld_md5", "plink_s", "n_sumstats", "n_panel")], list(config_seed = i, fits = fits, default_fit = default_fit))
}
FIT_TIMEOUT <- as.numeric(Sys.getenv("FIT_TIMEOUT", "3600"))
REGION_TIMEOUT <- as.numeric(Sys.getenv("REGION_TIMEOUT", "14400"))
res <- lapply(seq_len(nrow(regions)), function(i) {
    r <- regions[i, ]
    if (!is.null(done[[r$region_id]])) return(done[[r$region_id]])
    # Each region runs in a child process. If the operating system kills the child (a region
    # that needs more memory than the job has), the region is recorded as such and the chunk
    # carries on with the next one.
    t_region <- proc.time()[["elapsed"]]
    region_result <- parallel::mccollect(parallel::mcparallel(one_region_result(i, r)))[[1]]
    if (inherits(region_result, "try-error")) stop(region_result)
    if (is.null(region_result)) region_result <- list(region_id = r$region_id, chr = r$chr, start = r$start, end = r$end, status = "stock_killed")
    done[[r$region_id]] <<- region_result
    saveRDS(done, paste0(part_file, ".tmp")); file.rename(paste0(part_file, ".tmp"), part_file)
    # one line per finished region, so that the progress of a running chunk can be followed
    # (time, index, regions in the chunk, region, status, seconds for the region, seconds of the plink2 call:
    # a plink2 call of more than a few seconds means the filesystem is congested)
    cat(sprintf("%s\t%d\t%d\t%s\t%s\t%.0f\t%.1f\n", format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), i, nrow(regions), r$region_id, region_result$status,
                proc.time()[["elapsed"]] - t_region, if (is.null(region_result$plink_s)) NA else region_result$plink_s),
        file = paste0(out_file, ".progress"), append = TRUE)
    region_result
})
saveRDS(res, paste0(out_file, ".tmp")); file.rename(paste0(out_file, ".tmp"), out_file)
unlink(tmp, recursive = TRUE)
cat(sprintf("chunk %d: %d regions, %d with fits\n", chunk, length(res), sum(vapply(res, function(x) x$status == "ok", TRUE))))
