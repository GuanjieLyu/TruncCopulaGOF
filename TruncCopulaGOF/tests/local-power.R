library(TruncCopulaGOF)

# Directional strengths for independently specified population spectra.
h <- c(0, 2, 4, 8)

# One null reference and one mode give an independent exact formula:
# the signs of (Z + h - W) and (Z + h + W) must agree.
one <- data.frame(eigenvalue = 1, drift_squared = 1)
p <- trunc_copula_local_power(c(0, 1), one, alpha = .5, B = 1)
stopifnot(max(abs(p$power - (pnorm(p$h / sqrt(2))^2 +
                             pnorm(-p$h / sqrt(2))^2))) < 5e-7)
stopifnot(abs(trunc_copula_local_power(1, one, B = Inf)$power -
              pchisq(qchisq(.95, 1), 1, ncp = 1, lower.tail = FALSE)) < 1e-10)

# Independent alternative-density integration for three unequal modes.
three <- data.frame(eigenvalue = c(.7, .2, .1), drift_squared = .3 * c(.7, .2, .1))
for (i in seq_len(3)) {
    B <- c(19, 999, Inf)[i]
    target <- c(.136793023, .150289382, .150610108)[i]
    stopifnot(abs(trunc_copula_local_power(1.5, three, B = B)$power - target) < 5e-7)
}
scaled <- rbind(7 * three[3:1, ], c(0, 0))
stopifnot(abs(trunc_copula_local_power(1.5, scaled)$power - .150289382) < 5e-7)
lambda <- c(.4, .3, .2, .1)
four <- data.frame(eigenvalue = lambda, drift_squared = .3 * lambda)
stopifnot(abs(trunc_copula_local_power(1.5, four, B = 19)$power - .176509903) < 5e-7)

# The attainable size can be lower than alpha. A zero projected drift
# gives this size identically. An unattainable rejection has zero power.
three$drift_squared <- 0
stopifnot(all(trunc_copula_local_power(h, three, alpha = .11, B = 19)$power == .1),
          all(trunc_copula_local_power(h, one, B = 9)$power == 0))
rejects <- function(...) inherits(try(trunc_copula_local_power(...), silent = TRUE),
                                  "try-error")
stopifnot(rejects(NaN, one), rejects(1, one, alpha = 0), rejects(1, one, B = 3.5),
          rejects(1, data.frame(eigenvalue = 0, drift_squared = 1)),
          rejects(1, data.frame(eigenvalue = c(1, 0), drift_squared = c(0, 1))),
          rejects(1, data.frame(eigenvalue = 1, drift_squared = -1)))
