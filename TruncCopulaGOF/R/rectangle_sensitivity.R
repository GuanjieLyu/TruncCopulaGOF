# Integrate the same fitted margins and copula over each latent rank bin.
# These diagnostics use the existing fit and do not enter its multiplier law.
archimedean_corners <- function(u, v, theta, family) {
    cij <- matrix(0, length(u), length(v))
    iu <- which(u > 0 & u < 1)
    iv <- which(v > 0 & v < 1)
    a <- outer(-log(u[iu]), rep(1, length(iv)))
    b <- outer(rep(1, length(iu)), -log(v[iv]))
    if (family == "gumbel") {
        la <- log(a)
        lb <- log(b)
        log_z <- pmax(la, lb) + log1p(exp(-theta * abs(la-lb))) / theta
        cij[iu, iv] <- exp(-exp(log_z))
    } else if (theta == 0) {
        cij[iu, iv] <- outer(u[iu], v[iv])
    } else {
        # Compute S = exp(theta*a) + exp(theta*b) - 1. Near independence,
        # log S = theta*(a+b) + log(1-(1-exp(-theta*a))*(1-exp(-theta*b))).
        interaction <- expm1(-theta*a) * expm1(-theta*b)
        small <- interaction < 0.5
        log_c <- matrix(0, length(iu), length(iv))
        log_c[small] <- -a[small] - b[small] - log1p(-interaction[small]) / theta
        shift <- theta * pmax(a[!small], b[!small])
        log_c[!small] <- -(shift + log(exp(theta*a[!small] - shift) +
                          exp(theta*b[!small] - shift) - exp(-shift))) / theta
        cij[iu, iv] <- exp(log_c)
    }
    cij[length(u), ] <- v
    cij[, length(v)] <- u
    cij
}

# Node and weight pairs for integrating on [0,1]. Applying sin^2(pi*s/2)
# puts more points in the tails and makes the endpoint Jacobian vanish.
rectangle_quadrature <- function(order) {
    k <- seq_len(order - 1L)
    d <- k / sqrt(4*k*k - 1)
    jacobi <- matrix(0, order, order)
    jacobi[cbind(k, k+1L)] <- d
    jacobi[cbind(k+1L, k)] <- d
    eig <- eigen(jacobi, symmetric = TRUE)
    s <- (1 + eig$values) / 2
    list(left = sinpi(s/2)^2, right = cospi(s/2)^2,
         weight = eig$vectors[1L, ]^2 * (pi/2) * sinpi(s))
}

elliptical_rectangles <- function(fit, family, order) {
    x <- fit$x_mass
    y <- rev(fit$y_mass)
    n <- length(x)
    # Both tails are accumulated separately to represent probabilities
    # arbitrarily close to 1 through their complements.
    xleft <- c(0, head_cumulative(x))
    xright <- rev(c(0, head_cumulative(rev(x))))
    vleft <- head_cumulative(y)
    vright <- rev(head_cumulative(rev(y)))
    marginal_quantile <- if (family == "t") function(p) stats::qt(p, fit$df) else stats::qnorm
    quantiles <- function(lower, upper) {
        q <- marginal_quantile(pmin(lower, upper))
        ifelse(lower <= upper, q, -q)
    }
    v <- quantiles(vleft, vright)
    conditional <- if (family == "t") {
        function(z) stats::pt(z, df = fit$df + 1)
    } else stats::pnorm
    corr <- fit$theta
    spread <- sqrt((1 - corr) * (1 + corr))
    rule <- rectangle_quadrature(order)
    row_cdf <- matrix(0, n, n-1L)
    for (k in seq_len(order)) {
        z <- quantiles(xleft + x * rule$left[k], xright + x * rule$right[k])
        sd <- if (family == "t") spread * sqrt((fit$df + z^2) / (fit$df + 1)) else spread
        if (any(!is.finite(c(v, z, sd)))) stop("Conditional quantile outside numerical range.")
        row_cdf <- row_cdf + rule$weight[k] * conditional(outer(-corr*z, v, "+") / sd)
    }
    cdf <- cbind(0, row_cdf, 1)
    x * (cdf[, -1L, drop=FALSE] - cdf[, -(n+1L), drop=FALSE])
}

midpoint_sensitivity <- function(prep, fit) {
    failure <- function(why, change = NA_real_) {
        list(integrated_CvM = NA_real_, max_cdf_difference = NA_real_,
             quadrature_change = change, integration_resolved = FALSE,
             integration_detail = why)
    }
    tryCatch({
        n <- prep$n
        family <- prep$family
        exact <- family %in% c("gumbel", "clayton")
        tol <- 1e-8
        compare <- function(mass) {
            # Corner differencing may yield a few negative units of roundoff.
            if (any(!is.finite(mass)) || min(mass) < -64*.Machine$double.eps)
                stop("Rectangle probabilities violate nonnegativity.")
            mass[mass < 0] <- 0
            if (!reflect_grid(prep)) mass <- mass[, n:1L, drop=FALSE]
            margin_error <- max(abs(rowSums(mass) - fit$x_mass),
                                abs(colSums(mass) - fit$y_mass))
            mass[!prep$allowed] <- 0
            total <- sum(mass)
            if (!is.finite(total) || total <= 0) stop("Observable rectangle mass is zero.")
            list(cdf = ch_cumulative(mass / total), margin_error = margin_error)
        }
        if (exact) {
            u <- c(0, cumsum(fit$x_mass))
            v <- c(0, cumsum(if (reflect_grid(prep)) fit$y_mass else rev(fit$y_mass)))
            u[n+1L] <- v[n+1L] <- 1
            cdf <- archimedean_corners(u, v, fit$theta, family)
            end <- -(n+1L)
            mass <- cdf[-1L, -1L] - cdf[end, -1L] - cdf[-1L, end] + cdf[end, end]
            current <- compare(mass)
            change <- 0
            if (current$margin_error > tol) return(failure("Integrated margins failed their check."))
        } else {
            previous <- NULL
            change <- NA_real_
            resolved <- FALSE
            budget <- if (family == "gaussian") 32e6 else 8e6
            for (order in c(6L, 12L, 24L, 48L, 96L, 192L, 384L)) {
                if (as.double(n)^2 * order > budget)
                    return(failure("Rectangle quadrature work limit reached.", change))
                current <- compare(elliptical_rectangles(fit, family, order))
                if (!is.null(previous)) {
                    change <- max(abs(current$cdf - previous))
                    if (change <= tol && current$margin_error <= tol) {
                        resolved <- TRUE
                        break
                    }
                }
                previous <- current$cdf
            }
            if (!resolved) return(failure("Successive rectangle integrals failed to stabilize.", change))
        }
        empirical <- ch_cumulative(prep$counts / n)
        midpoint <- ch_cumulative(fit$prob)
        list(integrated_CvM = n * mean((empirical - current$cdf)^2),
             max_cdf_difference = max(abs(midpoint - current$cdf)),
             quadrature_change = change, integration_resolved = TRUE)
    }, error = function(e) failure(conditionMessage(e)))
}

