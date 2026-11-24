# The option configurations every region is run under. Each is a list of susie_rss() arguments
# (without R); `base` holds z and n of the region. Returns a named list.
make_configs <- function(z, n, rng_seed) {
    set.seed(rng_seed)
    p <- length(z)
    shat <- runif(p, 0.5, 2) / sqrt(n)
    bhat <- z * shat
    pw <- runif(p)
    pw0 <- pw; pw0[sample(p, max(1, p %/% 3))] <- 0
    zn <- list(z = z, n = n)
    cfg <- list(
        default                 = zn,
        L1                      = c(zn, L = 1),
        L2                      = c(zn, L = 2),
        L5                      = c(zn, L = 5),
        L20                     = c(zn, L = 20),
        coverage_0.9            = c(zn, coverage = 0.9),
        coverage_0.99           = c(zn, coverage = 0.99),
        min_abs_corr_0          = c(zn, min_abs_corr = 0),
        min_abs_corr_0.8        = c(zn, min_abs_corr = 0.8),
        n_purity_10             = c(zn, n_purity = 10),
        est_resid_var           = c(zn, estimate_residual_variance = TRUE),
        resid_var_0.8           = c(zn, residual_variance = 0.8),
        prior_method_EM         = c(zn, estimate_prior_method = "EM"),
        prior_method_simple     = c(zn, estimate_prior_method = "simple"),
        no_est_prior_var        = c(zn, estimate_prior_variance = FALSE),
        scaled_prior_var_0.05   = c(zn, scaled_prior_variance = 0.05),
        scaled_prior_var_0.9    = c(zn, scaled_prior_variance = 0.9),
        no_n                    = list(z = z),
        no_n_prior_var_10       = list(z = z, prior_variance = 10),
        bhat_shat               = list(bhat = bhat, shat = shat, n = n),
        bhat_shat_var_y         = list(bhat = bhat, shat = shat, n = n, var_y = 1.3),
        bhat_shat_no_n          = list(bhat = bhat, shat = shat),
        prior_weights           = c(zn, list(prior_weights = pw)),
        prior_weights_zeros     = c(zn, list(prior_weights = pw0)),
        null_weight_0.1         = c(zn, null_weight = 0.1),
        null_weight_0.5         = c(zn, null_weight = 0.5),
        standardize_false       = c(zn, standardize = FALSE),
        max_iter_5              = c(zn, max_iter = 5),
        max_iter_500            = c(zn, max_iter = 500),
        tol_1e_5                = c(zn, tol = 1e-5),
        tol_0.1                 = c(zn, tol = 0.1),
        refine                  = c(zn, refine = TRUE),
        check_null_thr_0.1      = c(zn, check_null_threshold = 0.1),
        check_prior_false       = c(zn, check_prior = FALSE),
        prior_tol_0.01          = c(zn, prior_tol = 0.01),
        combo_erv_EM            = c(zn, estimate_residual_variance = TRUE, estimate_prior_method = "EM"),
        combo_null_pw           = c(zn, list(prior_weights = pw), null_weight = 0.2),
        combo_refine_null       = c(zn, refine = TRUE, null_weight = 0.1),
        combo_refine_erv        = c(zn, refine = TRUE, estimate_residual_variance = TRUE),
        combo_L3_cov_EM_erv     = c(zn, L = 3, coverage = 0.9, estimate_prior_method = "EM", estimate_residual_variance = TRUE),
        combo_no_n_simple_L5    = list(z = z, L = 5, estimate_prior_method = "simple", prior_variance = 20),
        combo_var_y_erv_nostd   = list(bhat = bhat, shat = shat, n = n, var_y = 0.7, estimate_residual_variance = TRUE, standardize = FALSE),
        combo_pw0_refine_L4     = c(zn, list(prior_weights = pw0), refine = TRUE, L = 4),
        combo_null_erv_simple   = c(zn, null_weight = 0.3, estimate_residual_variance = TRUE, estimate_prior_method = "simple")
    )
    cfg
}
