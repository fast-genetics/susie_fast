# In susieR <= 0.14.2, susie_get_cs() can report the `coverage` of a different credible set.
#
# The function builds one coverage value per candidate set, then drops the sets that fail the
# purity filter, but takes the reported values with claimed_coverage[ordering] WITHOUT first
# dropping the same sets from claimed_coverage. Whenever a set is filtered out for purity and a
# later set is kept, the kept set is given a coverage that belongs to another set.
#
# This script builds such a case with susieR's own functions and compares the reported coverage
# with the definition (the sum of the set's posterior probabilities, alpha).
# Run with:  Rscript susieR_coverage_issue.R        (any susieR up to 0.14.2)
suppressPackageStartupMessages(library(susieR))
cat("susieR", as.character(packageVersion("susieR")), "\n")

# three single effects over six variables; variables 1-2 and 5-6 are highly correlated pairs,
# variables 3-4 are uncorrelated
alpha <- rbind(c(0.50, 0.48, 0.02, 0.00, 0.00, 0.00),    # L1: {1, 2}        pure
               c(0.00, 0.00, 0.60, 0.36, 0.04, 0.00),    # L2: {3, 4}        NOT pure
               c(0.00, 0.00, 0.00, 0.00, 0.99, 0.01))    # L3: {5}           pure
Xcorr <- diag(6); Xcorr[1, 2] <- Xcorr[2, 1] <- 0.99; Xcorr[5, 6] <- Xcorr[6, 5] <- 0.99
fit <- list(alpha = alpha, V = c(1, 1, 1), null_index = 0)
class(fit) <- "susie"

sets <- susie_get_cs(fit, Xcorr = Xcorr, coverage = 0.95, min_abs_corr = 0.5)
true_coverage <- vapply(seq_along(sets$cs), function(i) sum(alpha[sets$cs_index[i], sets$cs[[i]]]), 0)
print(data.frame(set = names(sets$cs), variables = vapply(sets$cs, paste, "", collapse = ","),
                 reported_coverage = sets$coverage, sum_of_alpha = true_coverage))
cat("reported coverage equals the sum of alpha for every set:", isTRUE(all.equal(sets$coverage, true_coverage)), "\n")
