# Kendall's tau on two increasing time scales. Reflecting the event
# coordinate reverses concordance. For t copulas only rho enters tau.
population_tau <- function(family, theta, orientation) {
    a <- unname(theta[1L])
    tau <- switch(family,
        frank = frank_tau(a),
        fgm = 2 * a / 9,
        plackett = plackett_tau(a),
        clayton = a / (a + 2),
        gumbel = (a - 1) / a,
        gaussian =, t = 2 * asin(a) / pi,
        stop("Unknown copula family.", call. = FALSE))
    if (orientation == "survival") -tau else tau
}

frank_tau <- function(theta) {
    # The Debye formula loses precision near independence.
    x <- abs(theta)
    if (x <= 0.125) {
        z <- x * x
        return(theta * (1/9 + z * (-1/900 + z * (1/52920 +
                     z * (-1/2721600 + z/131725440)))))
    }
    d <- stats::integrate(function(t) t / expm1(t), 0, x, rel.tol = 1e-12)$value
    sign(theta) * (1 + 4 * (d / x - 1) / x)
}

plackett_tau <- function(theta) {
    # theta is the log odds ratio. For k = exp(abs(theta)), a = k - 1,
    # tau = 1 - 4 integral C_u C_v. Set r = |u+v-1| and s = |u-v|.
    # On r+s <= 1 this gives twice the integral of
    # (k^2 s^2 - r^2) / (k - a r^2 + k a s^2). Integrate s analytically.
    # Near zero expand that rational integrand in theta, integrating
    # r^i s^j as i! j! / (i+j+2)! to avoid cancellation.
    x <- abs(theta)
    if (x <= 0.125) {
        z <- x * x
        return(theta * (2/9 + z * (-2/675 + z * (1/66150 +
                     z * (1/661500 - z * 47/493970400)))))
    }
    a <- expm1(x)
    k <- 1 + a
    inner <- function(r) {
        m <- 1 + a * (1 - r^2)
        v <- sqrt(k * a / m)
        (1 - r) * k / a - (k / a + r^2 / m) * atan((1 - r) * v) / v
    }
    2 * sign(theta) * stats::integrate(inner, 0, 1, rel.tol = 1e-12)$value
}
