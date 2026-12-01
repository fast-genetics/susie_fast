# Synthetic study for the benchmarks: genotypes with LD, a phenotype with known causal variants,
# and the summary statistics of the marginal regressions. Nothing here comes from real people.
# Usage: Rscript make_synthetic.R <out prefix> <samples> <variants> <rho> <causal> <seed> [h2 per causal variant, 0.01]
# Environment: BGZIP, TABIX.
#
# Haplotypes: a latent Gaussian AR(1) process along the region with correlation <rho> between
# neighbours, cut at the quantile of each variant's allele frequency (uniform on 0.05 to 0.5).
# rho = 0.5 gives almost no LD, 0.99 long blocks, 0.999 a region in near-complete LD.
# A person is the sum of two haplotypes. The causal variants are evenly spaced around the
# centre, each explains <h2> of the variance of y (together at most half), with alternating signs.
#
# Writes <out prefix>.bed/.bim/.fam (chromosome 1, a variant every 100 bp from position 1001;
# the same people are the LD panel, so the LD is in-sample), <out prefix>.sumstats.tsv.gz with
# its tabix index, in the column layout of a harmonised GWAS Catalog file, and
# <out prefix>.causal.txt.
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]; n <- as.integer(a[2]); p <- as.integer(a[3]); rho <- as.numeric(a[4]); k <- as.integer(a[5]); seed <- as.integer(a[6])
h2 <- if (length(a) > 6) as.numeric(a[7]) else 0.01
h2 <- min(h2, 0.5 / k)      # all causal variants together explain at most half of the variance
set.seed(seed)
maf <- runif(p, 0.05, 0.5); cut <- qnorm(maf)
causal <- sort(unique(round(p / 2 + (seq_len(k) - (k + 1) / 2) * min(p / (k + 1), 150))))
pos <- 1000L + 100L * seq_len(p)
ids <- sprintf("1:%d:G:A", pos)
writeLines(sprintf("1\t%s\t0\t%d\tA\tG", ids, pos), paste0(out, ".bim"))
writeLines(sprintf("S%d\tS%d\t0\t0\t0\t-9", seq_len(n), seq_len(n)), paste0(out, ".fam"))
bed <- file(paste0(out, ".bed"), "wb"); writeBin(as.raw(c(0x6c, 0x1b, 0x01)), bed)
pad <- (4L - n %% 4L) %% 4L; code <- c(3L, 2L, 0L)     # copies of A1 (0, 1, 2) -> the two bits of the .bed
x <- rnorm(2L * n); s <- sqrt(1 - rho^2)
gsum <- numeric(p); gss <- numeric(p)
G <- matrix(0L, n, length(causal)); store <- vector("list", p)
tmp <- tempfile(tmpdir = dirname(out)); gcon <- file(tmp, "wb")     # genotypes as bytes, for the second pass
for (j in seq_len(p)) {
    if (j > 1) x <- rho * x + s * rnorm(2L * n)
    h <- x < cut[j]
    g <- h[seq_len(n)] + h[n + seq_len(n)]
    m <- matrix(c(code[g + 1L], rep(0L, pad)), nrow = 4)
    writeBin(as.raw(colSums(m * c(1L, 4L, 16L, 64L))), bed)
    writeBin(as.raw(g), gcon)
    w <- match(j, causal); if (!is.na(w)) G[, w] <- g
}
close(bed); close(gcon)
b <- sqrt(h2) * rep_len(c(1, -1), length(causal))
y <- as.vector(scale(G) %*% b) + rnorm(n, sd = sqrt(max(0.05, 1 - h2 * length(causal))))
y <- (y - mean(y)) / sd(y)
gcon <- file(tmp, "rb"); r <- numeric(p)
for (j in seq_len(p)) { g <- as.integer(readBin(gcon, "raw", n)); r[j] <- if (sd(g) > 0) cor(g, y) else NA }
close(gcon); unlink(tmp)
se <- sqrt((1 - r^2) / (n - 2))
ss <- data.frame(chromosome = 1L, base_pair_location = pos, effect_allele = "A", other_allele = "G", beta = sprintf("%.10g", r),
                 standard_error = sprintf("%.10g", se), n = n, variant_id = ids)[!is.na(r), ]
tsv <- paste0(out, ".sumstats.tsv")
write.table(ss, tsv, sep = "\t", quote = FALSE, row.names = FALSE)
unlink(paste0(tsv, c(".gz", ".gz.tbi")))
system2(Sys.getenv("BGZIP", "bgzip"), c("-f", tsv))
system2(Sys.getenv("TABIX", "tabix"), c("-f", "-s", "1", "-b", "2", "-e", "2", "-S", "1", paste0(tsv, ".gz")))
writeLines(c(sprintf("# samples %d variants %d rho %g seed %d h2 per causal variant %g", n, p, rho, seed, h2), ids[causal]), paste0(out, ".causal.txt"))
cat(sprintf("synthetic %s: %d samples, %d variants, %d causal, largest |z| %.1f\n", basename(out), n, p, length(causal), max(abs(r / se), na.rm = TRUE)))
