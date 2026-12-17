library(TruncCopulaGOF)

compare_ranks <- function(x, y, candidates) {
    go <- function(...) trunc_copula_gof(x, y, B = 59L, seed = 345L,
                                          family = candidates, t_df = 4, ...)
    default <- go()
    cdf <- go(orientation = "CDF")
    for (f in candidates) {
        a <- default[[f]]
        b <- cdf[[f]]
        stopifnot(inherits(a, "htest"), inherits(b, "htest"),
                  a$orientation == "survival", b$orientation == "cdf",
                  identical(a$replicates, b$replicates), identical(a$margins, b$margins),
                  identical(a$estimate, -b$estimate), identical(a$tau, b$tau),
                  identical(a$statistic, b$statistic), identical(a$p.value, b$p.value),
                  a$observation_probability > 0, a$observation_probability <= 1,
                  a$diagnostics$bootstrap_refits == 0L, b$diagnostics$bootstrap_refits == 0L,
                  a$diagnostics$rank_rule %in% c("hazard", "midpoint"),
                  all(a$margins$x$time == sort(x)), all(a$margins$y$time == sort(y)))
        for (m in a$margins) {
            stopifnot(max(abs(m$cdf - cumsum(m$mass))) < 1e-12,
                      max(abs(m$observed_cdf - cumsum(m$observed_mass))) < 1e-12,
                      max(abs(m$survival + m$cdf - 1)) < 1e-12)
        }
    }
}

# Reflection changes the sign of the association coordinate but leaves the
# fit and all multiplier draws invariant for these five families.
x <- c(30, 20, 44, 5, 2, 31, 35, 6, 10, 3, 1, 29, 16, 13, 14, 4,
       12, 18, 7, 8, 19, 49, 37, 36, 11, 22, 26, 25, 17, 9, 34, 27)
y <- c(55, 59, 48, 56, 63, 47, 41, 23, 21, 40, 38, 62, 54, 33, 46, 57,
       64, 42, 58, 32, 53, 61, 45, 43, 15, 60, 28, 51, 50, 24, 52, 39)
families <- c("plackett", "fgm", "frank")
compare_ranks(x, y, families)
x <- c(5, 33, 10, 6, 2, 18, 19, 7, 21, 13, 36, 23, 22, 12, 26, 27,
       39, 17, 4, 42, 20, 14, 35, 3, 28, 8, 15, 1, 16, 29, 9, 11)
y <- c(41, 50, 55, 63, 34, 40, 53, 58, 61, 30, 38, 52, 49, 31, 48, 45,
       44, 37, 62, 57, 46, 32, 60, 64, 51, 25, 56, 54, 43, 47, 24, 59)
families <- c("gaussian", "t")
compare_ranks(x, y, families)

for (bad in list("", NA_character_, "c", NULL, 1, c("cdf", "survival"), matrix("cdf"))) {
    err <- tryCatch(trunc_copula_gof(x, y, orientation = bad), error = identity)
    stopifnot(inherits(err, "error"), grepl("orientation", conditionMessage(err)))
}
