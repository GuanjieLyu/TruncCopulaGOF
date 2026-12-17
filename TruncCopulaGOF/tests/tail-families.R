library(TruncCopulaGOF)

# Pooled ranks of a simulated, continuously truncated t sample (df = 4).
x <- c(5, 33, 10, 6, 2, 18, 19, 7, 21, 13, 36, 23, 22, 12, 26, 27,
       39, 17, 4, 42, 20, 14, 35, 3, 28, 8, 15, 1, 16, 29, 9, 11)
y <- c(41, 50, 55, 63, 34, 40, 53, 58, 61, 30, 38, 52, 49, 31, 48, 45,
       44, 37, 62, 57, 46, 32, 60, 64, 51, 25, 56, 54, 43, 47, 24, 59)
families <- c("clayton", "gumbel", "gaussian", "t")
fits <- trunc_copula_gof(x, y, 19L, 8711L, family = families, t_df = 4)
stopifnot(identical(names(fits), families), all(vapply(fits, inherits, logical(1), "htest")))
statistics <- vapply(fits, function(z) unname(z$statistic), numeric(1))
probabilities <- vapply(fits, function(z) z$p.value, numeric(1))
stopifnot(max(abs(statistics - c(0.02979380, 0.03559647, 0.03185036, 0.03409138))) < 3e-7,
          all(probabilities == c(0.15, 0.05, 0.10, 0.05)),
          all(vapply(fits, function(z) z$diagnostics$score_rank == 2L*length(x)-1L, logical(1))),
          fits$t$diagnostics$t_df == 4, identical(fits$t$diagnostics$df_estimated, FALSE),
          length(fits$t$estimate) == 1L)
free <- trunc_copula_gof(x, y, 19L, 8711L, family = "t", t_df = NULL)
stopifnot(inherits(free, "htest"), identical(free$diagnostics$df_estimated, TRUE),
          free$diagnostics$score_rank == 2L*length(x), free$diagnostics$association_dimension == 2L,
          identical(names(free$estimate), c("rho", "df")),
          abs(free$estimate[["df"]] - 1.6043331) < 3e-4,
          abs(unname(free$statistic) - 0.064049) < 1e-6, free$p.value == 0.05)
for (bad in list(c(2, 4), Inf, 0, NaN, -1, "4"))
    stopifnot(inherits(try(trunc_copula_gof(x, y, family = "t", t_df = bad),
                          silent = TRUE), "try-error"))

# The fixed-fit integration check is a diagnostic for the reported statistic.
for (fit in list(fits$gaussian, fits$clayton)) {
    d <- fit$diagnostics
    stopifnot(d$integration_resolved, is.finite(d$integrated_CvM),
              d$integrated_CvM >= 0, d$max_cdf_difference >= 0,
              d$max_cdf_difference <= 1, d$max_x_mass > 0, d$max_y_mass < 1,
              (1 + sum(fit$replicates >= fit$statistic)) / (1 + fit$B) == fit$p.value)
}
