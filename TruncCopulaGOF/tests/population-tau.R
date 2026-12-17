library(TruncCopulaGOF)
tau <- get("population_tau", envir = asNamespace("TruncCopulaGOF"))

# Fitted examples use either the entry and survival ranks or the two CDFs.
reference <- c(frank = -4.36835967709315, plackett = -1.81185883657647,
               gaussian = -0.520825045380938, fgm = -0.353243477769901,
               clayton = 0.839711764887614, gumbel = 2, t = 0.5)
expected <- c(-0.414785710405719, -0.385386063835662, -0.348751224398094,
              -0.0784985506155335, 0.295703167930794, 1/2, 1/3)
for (i in seq_along(reference)) {
    family <- names(reference)[i]
    result <- tau(family, reference[i], "cdf")
    stopifnot(length(result) == 1L, is.null(names(result)),
              abs(result - expected[i]) < 5e-13,
              identical(-result, tau(family, reference[i], "survival")))
}

# Directly integrate 4 C(u,v) c(u,v) - 1 over the unit square. Negative
# Frank parameters avoid cancellation in the exponential expressions.
direct_tau <- function(family, a) {
    integrand <- function(v, u) {
        if (family == "plackett") {
            k <- exp(a)
            b <- 1 + (k - 1) * (u + v)
            d <- b^2 - 4 * k * (k - 1) * u * v
            cdf <- 2 * k * u * v / (b + sqrt(d))
            density <- k * (1 + (k - 1) * (u + v - 2*u*v)) / d^1.5
        } else {
            b <- expm1(-a)
            d <- expm1(-a*u) * expm1(-a*v)
            cdf <- -log1p(d / b) / a
            density <- -a * b * exp(-a * (u + v)) / (b + d)^2
        }
        4 * cdf * density - 1
    }
    inner <- function(u) {
        stats::integrate(function(v) integrand(v, u), 0, 1,
                         rel.tol = 1e-10)$value
    }
    stats::integrate(Vectorize(inner), 0, 1, rel.tol = 1e-10)$value
}
for (family in c("frank", "plackett")) {
    slope <- if (family == "frank") 1/9 else 2/9
    upper <- if (family == "frank") 20 else 5
    stopifnot(tau(family, 0, "cdf") == 0,
              abs(tau(family, 1e-12, "cdf") / 1e-12 - slope) < 1e-15)
    for (a in c(0.125, 0.125001, 2, upper)) {
        value <- tau(family, -a, "cdf")
        stopifnot(value == -tau(family, a, "cdf"),
                  abs(value - direct_tau(family, -a)) < 1e-10)
    }
}
stopifnot(abs(direct_tau("plackett", 3) - tau("plackett", 3, "cdf")) < 1e-10)
