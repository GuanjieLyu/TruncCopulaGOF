library(TruncCopulaGOF)

# For a one-mode Gaussian limit, the critical absolute normal deviate is
# available directly, even when 1 - alpha rounds to one.
one <- data.frame(eigenvalue = 1, drift_squared = 1)
alpha <- 1e-30
h <- c(0, 1, 4, -4, 12)
z <- qnorm(alpha / 2, lower.tail = FALSE)
expected <- pnorm(h - z) + pnorm(-h - z)
p <- trunc_copula_local_power(h, one, alpha = alpha, B = Inf)
stopifnot(all.equal(p$power, expected, tolerance = 1e-12))

# Different marginal energy units still give the same noncentrality.
# The ratio delta / lambda is outside floating-point range here.
wide <- data.frame(eigenvalue = 1e-300, drift_squared = 1e300)
stopifnot(abs(trunc_copula_local_power(1e-300, wide, B = Inf)$power -
              trunc_copula_local_power(1, one, B = Inf)$power) < 1e-11)
equal <- data.frame(eigenvalue = c(2, 2), drift_squared = c(1, 3))
stopifnot(all.equal(trunc_copula_local_power(c(0, 1, 2), equal, B = Inf)$power,
                    pchisq(qchisq(.95, 2), 2, ncp = c(0, 2, 8), lower.tail = FALSE),
                    tolerance = 1e-11))

# Independent Rice density for two unit-variance coordinates.
cut <- qchisq(1e-100, 2, lower.tail = FALSE)
expected <- integrate(function(q) {
    .5 * exp(-.5 * (sqrt(q) - sqrt(90))^2) *
        besselI(sqrt(q * 90), 0, expon.scaled = TRUE)
}, cut, Inf, abs.tol = 0, rel.tol = 1e-10)$value
tail <- trunc_copula_local_power(sqrt(45), equal, alpha = 1e-100, B = Inf)$power
stopifnot(abs(tail / expected - 1) < 1e-10)

# Shared evaluations at several strengths agree with separate integrations.
mixed <- data.frame(eigenvalue = c(1, .5, .25), drift_squared = c(.2, 0, .4))
h <- seq(0, 4, length.out = 9)
for (B in c(19, 999, Inf)) {
    together <- trunc_copula_local_power(h, mixed, B = B)$power
    separate <- vapply(h, function(x) trunc_copula_local_power(x, mixed, B = B)$power,
                       numeric(1))
    # Strengths share the quadrature order; separate calls can stop earlier.
    tol <- if (B == 19) 5e-7 else 1e-12
    stopifnot(max(abs(together - separate)) < tol)
}
