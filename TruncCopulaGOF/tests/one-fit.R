library(TruncCopulaGOF)

# A tie-free rank configuration with overlap and a known reference fit.
x <- c(8, 3, 35, 6, 5, 23, 15, 2, 1, 40, 29, 13, 27, 16, 24, 12,
       19, 20, 22, 11, 14, 31, 21, 9, 41, 39, 10, 18, 26, 17, 7, 4)
y <- c(28, 55, 37, 50, 64, 46, 63, 53, 57, 48, 61, 54, 34, 52, 30,
       60, 45, 38, 33, 58, 25, 32, 49, 56, 42, 43, 47, 62, 59, 44, 51, 36)
set.seed(397)
rng_before <- .Random.seed
result <- trunc_copula_gof(x, y, B = 9, seed = 771)
# Nine fixed normalized exponential draws from the verified complete score.
expected_draws <- c(0.0178375656447, 0.0150831234419, 0.0207061151891,
                    0.0078145967621, 0.0321094010310, 0.0137890881208,
                    0.0201958664394, 0.0666824463139, 0.0677087976462)
stopifnot(inherits(result, "htest"),
          identical(.Random.seed, rng_before),
          abs(unname(result$statistic) - 0.02173116855) < 2e-7,
          length(result$replicates) == length(expected_draws),
          max(abs(result$replicates - expected_draws)) < 2e-7,
          result$p.value == 0.4,
          result$p.value == (1 + sum(result$replicates >= result$statistic)) / 10)

# Invalid observations and multiplier counts must terminate before calibration.
err <- function(x, y) tryCatch(trunc_copula_gof(x, y, B = 9), error = conditionMessage)
stopifnot(grepl("subject 2", err(c(1, NA, 3), c(6, 7, 8)), fixed = TRUE),
          grepl("subject 3", err(c(1, 2, 8), c(6, 7, 8)), fixed = TRUE),
          grepl("Repeated y at subject 2", err(1:3, c(6, 6, 8)), fixed = TRUE),
          grepl("matrix index range", err(seq_len(46341), seq_len(46341) + 1), fixed = TRUE))
stopifnot(inherits(try(trunc_copula_gof(x, x, B = 9), silent = TRUE), "try-error"),
          inherits(try(trunc_copula_gof(x, y, B = 1.5), silent = TRUE), "try-error"))
