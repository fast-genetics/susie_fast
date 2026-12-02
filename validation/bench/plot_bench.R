# Charts of the benchmarks, as hand-written SVG in a light and a dark version (docs/img/).
# Usage: Rscript plot_bench.R <results directory> <output directory>
# Reads info.tsv, timings.tsv and timings_regions.tsv as written by bench_region.sh and bench_regions.sh.
a <- commandArgs(trailingOnly = TRUE)
res <- a[1]; out <- a[2]
info <- read.delim(file.path(res, "info.tsv"), check.names = FALSE)
info <- info[!duplicated(info$label, fromLast = TRUE), ]
tim <- read.delim(file.path(res, "timings.tsv")); tim$cpu_s <- tim$user_s + tim$sys_s      # CPU time is what the charts show
tim <- tim[tim$exit == 0, ]
# one row per label and step: the repeat with the least CPU time, and the peak memory in GB
best <- aggregate(cbind(cpu_s, maxrss_kb) ~ label + step, tim, min)
best$gb <- best$maxrss_kb / 1e6
best$p <- info$p[match(best$label, info$label)]

theme <- list(light = list(bg = "#ffffff", text = "#1f2328", sub = "#59636e", grid = "#e7e7e4", stock = "#898781", fast = "#2a78d6", fast4 = "#7fb2ee"),
              dark  = list(bg = "#0d1117", text = "#f0f6fc", sub = "#9198a1", grid = "#30363d", stock = "#898781", fast = "#3987e5", fast4 = "#1f4f8f"))
fmt <- function(v) formatC(v, format = "fg", digits = 3, big.mark = ",", flag = "")

# Line chart with both axes on a log scale. series: list of list(name, colour key, x, y).
line_chart <- function(name, title, subtitle, series, xlab, unit, alt) {
    series <- lapply(series, function(s) { o <- order(s$x); k <- is.finite(s$y[o]) & s$y[o] > 0; s$x <- s$x[o][k]; s$y <- s$y[o][k]; s })
    series <- series[vapply(series, function(s) length(s$x) > 0, TRUE)]
    xs <- unlist(lapply(series, `[[`, "x")); ys <- unlist(lapply(series, `[[`, "y"))
    W <- 760; H <- 380; x0 <- 62; x1 <- 740; y0 <- 324; y1 <- 84
    lx <- range(log10(xs)); ly <- c(floor(min(log10(ys))), ceiling(max(log10(ys))))
    if (diff(lx) == 0) lx <- lx + c(-0.5, 0.5)
    px <- function(x) x0 + (log10(x) - lx[1]) / diff(lx) * (x1 - x0)
    py <- function(y) y0 - (log10(y) - ly[1]) / diff(ly) * (y0 - y1)
    for (mode in names(theme)) {
        t <- theme[[mode]]
        s <- sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" role="img" aria-label="%s" font-family="-apple-system,BlinkMacSystemFont,\'Segoe UI\',\'Noto Sans\',Helvetica,Arial,sans-serif">', W, H, W, H, alt)
        s <- c(s, sprintf('<rect width="%d" height="%d" fill="%s"/>', W, H, t$bg),
               sprintf('<text x="0" y="22" font-size="17" font-weight="600" fill="%s">%s</text>', t$text, title),
               sprintf('<text x="0" y="44" font-size="13" fill="%s">%s</text>', t$sub, subtitle))
        lxpos <- 0
        for (q in series) {
            s <- c(s, sprintf('<rect x="%.0f" y="58" width="12" height="12" rx="2" fill="%s"/><text x="%.0f" y="69" font-size="13" fill="%s">%s</text>', lxpos, t[[q$col]], lxpos + 18, t$text, q$name))
            lxpos <- lxpos + 34 + 7.2 * nchar(q$name)
        }
        for (e in seq(ly[1], ly[2])) {
            y <- py(10^e)
            s <- c(s, sprintf('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="1"/><text x="%d" y="%.1f" font-size="12" fill="%s" text-anchor="end">%s %s</text>', x0, y, x1 + 10, y, t$grid, x0 - 8, y + 4, t$sub, fmt(10^e), unit))
        }
        for (x in sort(unique(series[[1]]$x))) s <- c(s, sprintf('<text x="%.1f" y="%d" font-size="12" fill="%s" text-anchor="middle">%s</text>', px(x), y0 + 20, t$sub, fmt(x)))
        s <- c(s, sprintf('<text x="%d" y="%d" font-size="12" fill="%s" text-anchor="middle">%s</text>', (x0 + x1) %/% 2, y0 + 42, t$sub, xlab))
        for (q in series) {
            s <- c(s, sprintf('<polyline fill="none" stroke="%s" stroke-width="2" points="%s"/>', t[[q$col]], paste(sprintf("%.1f,%.1f", px(q$x), py(q$y)), collapse = " ")),
                   sprintf('<circle cx="%.1f" cy="%.1f" r="3.5" fill="%s"/>', px(q$x), py(q$y), t[[q$col]]))
        }
        # the last value of each line, written above its point; labels that would collide are moved apart
        ex <- vapply(series, function(q) px(q$x[length(q$x)]), 0); ev <- vapply(series, function(q) q$y[length(q$y)], 0)
        ey <- py(ev) - 9; o <- order(ey)
        if (length(ev) > 2) ey[which.min(ev)] <- py(min(ev)) + 18      # the lowest of three lines is labelled below its point
        for (i in seq_along(o)[-1]) if (ey[o[i]] - ey[o[i - 1]] < 14 && abs(ex[o[i]] - ex[o[i - 1]]) < 60) ey[o[i]] <- py(ev[o[i]]) + 18
        s <- c(s, sprintf('<text x="%.1f" y="%.1f" font-size="12" fill="%s" text-anchor="end">%s %s</text>', ex, ey, t$text, fmt(ev), unit))
        writeLines(paste(c(s, "</svg>"), collapse = ""), file.path(out, sprintf("%s-%s.svg", name, mode)))
    }
}
pick <- function(prefix, step, col) { b <- best[startsWith(best$label, prefix) & best$step == step, ]; list(x = b$p, y = b[[col]]) }
ser <- function(name, col, d) c(list(name = name, col = col), d)

# 1 and 2: one GWAS locus (LDL cholesterol at SORT1), growing window
pre <- "size_ldl_sort1_"
line_chart("bench_fit_time", "Time of one fit as the region grows", "CPU seconds, default settings; LDL cholesterol GWAS at SORT1, 1000 Genomes panel",
           list(ser("stock susieR", "stock", pick(pre, "stock_fit", "cpu_s")), ser("susie_fast", "fast", pick(pre, "fast_fit_t1", "cpu_s"))),
           "variants in the region", "s", "Time of one fit by number of variants, stock susieR against susie_fast")
line_chart("bench_fit_memory", "Peak memory of one fit as the region grows", "GB; LDL cholesterol GWAS at SORT1, 1000 Genomes panel",
           list(ser("stock susieR", "stock", pick(pre, "stock_fit", "gb")), ser("susie_fast", "fast", pick(pre, "fast_fit_t1", "gb"))),
           "variants in the region", "GB", "Peak memory of one fit by number of variants, stock susieR against susie_fast")

# 3: many regions in one run (the whole pipeline: read, match, LD, fit, write)
f <- file.path(res, "timings_regions.tsv")
if (file.exists(f)) {
    r <- read.delim(f); r <- r[r$exit == 0, ]; r$cpu_s <- r$user_s + r$sys_s
    r$set <- sub("_[0-9]+$", "", r$n_regions); r$n <- as.numeric(sub(".*_", "", r$n_regions))
    b <- aggregate(cpu_s ~ set + n + program + threads, r, min)
    g <- function(set, prog, th) { k <- b[b$set == set & b$program == prog & b$threads == th, ]; list(x = k$n, y = k$cpu_s) }
    batch <- function(name, set, title, sub, xlab)
        line_chart(name, title, sub, list(ser("tabix + plink2 + susieR", "stock", g(set, "stock", 1)), ser("susie_fast", "fast", g(set, "susie_fast_default", 1))),
                   xlab, "s", paste("Time of a whole run by number of", xlab, "stock pipeline against susie_fast"))
    batch("bench_batch_time", "blood", "Time of a whole run as the number of genes grows",
          "CPU seconds, from summary statistics to credible sets; GTEx whole blood eQTL, 1000 Genomes panel", "genes fine-mapped")
    if (any(b$set == "gwas")) batch("bench_batch_gwas_time", "gwas", "Time of a whole run as the number of GWAS loci grows",
          "CPU seconds, from summary statistics to credible sets; four lipid and heart GWAS, 1000 Genomes panel", "loci fine-mapped")
}

# 4: synthetic data, number of true signals (L follows the number of signals)
if (any(startsWith(best$label, "synth_signals_"))) {
    k <- function(step) { b <- best[startsWith(best$label, "synth_signals_") & best$step == step, ]; list(x = as.numeric(sub(".*_k([0-9]+).*", "\\1", b$label)), y = b$cpu_s) }
    line_chart("bench_signals_time", "Time of one fit as the number of signals grows", "CPU seconds; synthetic region, L set above the number of causal variants",
               list(ser("stock susieR", "stock", k("stock_fit")), ser("susie_fast, 1 thread", "fast", k("fast_fit_t1"))),
               "causal variants", "s", "Time of one fit by number of causal variants, stock susieR against susie_fast")
}

# 5: the chart at the top of the README. Three totals, stock as the full bar and susie_fast as its share.
bar_chart <- function(name, rows, alt) {
    W <- 760; H <- 250; x0 <- 0; x1 <- 560
    for (mode in names(theme)) {
        t <- theme[[mode]]
        s <- c(sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" role="img" aria-label="%s" font-family="-apple-system,BlinkMacSystemFont,\'Segoe UI\',\'Noto Sans\',Helvetica,Arial,sans-serif">', W, H, W, H, alt),
               sprintf('<rect width="%d" height="%d" fill="%s"/>', W, H, t$bg))
        for (i in seq_along(rows)) { r <- rows[[i]]; y <- 8 + (i - 1) * 80; w <- max(3, (x1 - x0) * r$fast / r$stock)
            s <- c(s, sprintf('<text x="0" y="%d" font-size="14" font-weight="600" fill="%s">%s</text><text x="%d" y="%d" font-size="12" fill="%s" text-anchor="end">%s</text>', y + 12, t$text, r$name, W, y + 12, t$sub, r$what),
                   sprintf('<rect x="%d" y="%d" width="%d" height="18" rx="3" fill="%s"/><text x="%d" y="%d" font-size="12" fill="%s">%s %s</text>', x0, y + 20, x1 - x0, t$stock, x1 + 8, y + 33, t$sub, r$stock_label, fmt_big(r$stock, r$unit)),
                   sprintf('<rect x="%d" y="%d" width="%.1f" height="18" rx="3" fill="%s"/><text x="%.1f" y="%d" font-size="12" fill="%s">susie_fast %s</text><text x="%d" y="%d" font-size="14" font-weight="600" fill="%s" text-anchor="end">%s× less</text>',
                           x0, y + 42, w, t$fast, x0 + w + 8, y + 55, t$text, fmt_big(r$fast, r$unit), W, y + 55, t$fast, formatC(r$stock / r$fast, format = "fg", digits = 2))) }
        writeLines(paste(c(s, "</svg>"), collapse = ""), file.path(out, sprintf("%s-%s.svg", name, mode)))
    }
}
fmt_big <- function(v, unit) if (v >= 7200) sprintf("%.1f h", v / 3600) else if (v >= 120) sprintf("%.0f min", v / 60) else sprintf("%.0f s", v)
both <- intersect(best$label[best$step == "stock_fit"], best$label[best$step == "fast_fit_t1"]); both <- both[!grepl("^openblas_", both)]
tot <- function(step) sum(best$cpu_s[best$step == step & best$label %in% both])
ldt <- aggregate(cpu_s ~ label + step, tim[tim$step %in% c("plink2_ld", "fast_ld") & !grepl("^openblas_", tim$label), ], min)
r <- read.delim(file.path(res, "timings_regions.tsv")); r <- r[r$exit == 0 & r$threads == 1, ]; r$cpu_s <- r$user_s + r$sys_s
r$set <- sub("_[0-9]+$", "", r$n_regions); r$n <- as.numeric(sub(".*_", "", r$n_regions))
b <- aggregate(cpu_s ~ set + n + program, r, min); st <- b[b$program == "stock", ]; st <- st[st$n == ave(st$n, st$set, FUN = max), ]      # the largest stock run of each set
fa <- merge(st[, c("set", "n")], b[b$program == "susie_fast_default", ])
bar_chart("speedup", list(
    list(name = "Model fit, against susieR", what = sprintf("%d regions, same LD matrix for both, CPU time", length(both)), stock = tot("stock_fit"), fast = tot("fast_fit_t1"), stock_label = "susie_rss()", unit = "s"),
    list(name = "Whole pipeline, against a typical one", what = sprintf("%s regions from summary statistics to credible sets, CPU time", formatC(sum(st$n), big.mark = ",", format = "d")), stock = sum(st$cpu_s), fast = sum(fa$cpu_s), stock_label = "tabix + fread + plink2 + susieR", unit = "s")),
    "Time of susie_fast against susieR for the model fit, and against a typical pipeline for a whole run")
cat(sprintf("speedup chart: fit %.0f / %.0f s (%d regions); LD %.0f / %.0f CPU s; whole run %.0f / %.0f s (%d regions: %s)\n", tot("stock_fit"), tot("fast_fit_t1"), length(both),
            sum(ldt$cpu_s[ldt$step == "plink2_ld"]), sum(ldt$cpu_s[ldt$step == "fast_ld"]), sum(st$cpu_s), sum(fa$cpu_s), sum(st$n), paste(st$set, st$n, collapse = ", ")))
