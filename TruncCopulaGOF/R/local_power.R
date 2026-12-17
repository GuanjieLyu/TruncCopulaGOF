# Population power of the projected Gaussian CvM under a specified local path.
trunc_copula_local_power <- function(h, spectrum, alpha = 0.05, B = 999L) {
    numeric_vector <- function(x) is.numeric(x) && is.null(dim(x)) &&
        length(x) > 0L && all(is.finite(x))
    if (!numeric_vector(h))
        stop("h must be a nonempty finite numeric vector.", call. = FALSE)
    if (!is.data.frame(spectrum) || !nrow(spectrum) ||
        !all(c("eigenvalue", "drift_squared") %in% names(spectrum)))
        stop("Supply a spectrum with columns eigenvalue and drift_squared.", call. = FALSE)
    lambda <- spectrum$eigenvalue
    delta <- spectrum$drift_squared
    if (!numeric_vector(lambda) || !numeric_vector(delta) || any(lambda < 0) ||
        any(delta < 0) || !any(lambda > 0) || any(lambda == 0 & delta > 0))
        stop("Spectrum entries must be finite and nonnegative, with positive covariance ",
             "rank and zero drift in zero-variance modes.", call. = FALSE)
    if (!numeric_vector(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1)
        stop("alpha must lie strictly between zero and one.", call. = FALSE)
    if (!is.numeric(B) || !is.null(dim(B)) || length(B) != 1L || is.na(B) ||
        B < 1 || (is.finite(B) && (B > .Machine$integer.max || B != floor(B))))
        stop("B must be a positive integer or Inf.", call. = FALSE)
    B <- as.double(B)
    null_size <- alpha
    if (is.finite(B)) {
        # Match the package's floating-point comparison of the plus-one p-value.
        k <- floor(alpha * (B + 1))
        if ((k + 1) / (B + 1) <= alpha) k <- k + 1
        if (k / (B + 1) > alpha) k <- k - 1
        null_size <- k / (B + 1)
    }
    result <- data.frame(h = unname(h), power = null_size, null_size = null_size,
                         alpha = alpha, B = B)
    if (null_size == 0 || !any(h != 0) || !any(delta > 0)) return(result)

    keep <- lambda > 0
    lambda <- lambda[keep]
    delta <- delta[keep]
    strengths <- unique(abs(h[h != 0]))
    mixture_weights <- NULL
    if (all(lambda == lambda[1L])) {
        # One common eigenvalue reduces the complete sum to a noncentral
        # chi-square. Work directly with upper-tail probabilities.
        df <- length(lambda)
        largest <- max(delta)
        log_shift <- (log(largest) - log(lambda[1L]) + log(sum(delta / largest))) / 2
        shift <- exp(log(strengths) + log_shift)
        cutoff <- function(p) stats::qchisq(p, df, lower.tail = FALSE)
        tails <- lapply(shift, local_chisq_tail, df = df)
    } else {
        # Normalize the energy before numerical inversion to give null mean one.
        scale <- max(lambda)
        lam <- lambda / scale
        trace <- sum(lam)
        drift <- sqrt(delta) / sqrt(scale) / sqrt(trace)
        lam <- lam / trace
        if (any(lam == 0) || any(!is.finite(drift)))
            stop("The supplied spectrum exceeds numerical range.", call. = FALSE)
        tol <- 1e-9
        limit <- local_upper_bound(lam, rep(0, length(lam)), tol / 100)
        null_tail <- local_tail(lam, rep(0, length(lam)), limit, tol)
        cutoff <- function(p) {
            if (any(p <= tol | p >= 1 - tol))
                stop("The requested null quantile exceeds the inversion precision.", call. = FALSE)
            vapply(p, function(u) stats::uniroot(function(q) u - null_tail(q),
                   c(0, limit), tol = 1e-11)$root, numeric(1))
        }
        scalar_tails <- lapply(strengths, function(strength)
            local_tail(lam, strength * drift, limit, tol))
        tails <- lapply(scalar_tails, function(tail) function(q) vapply(q, tail, numeric(1)))
        # Ruben's mixtures for one spectrum have the same central chi-square
        # components at every strength. Only their mixture weights differ.
        components <- lapply(scalar_tails, attr, which = "mixture_weights", exact = TRUE)
        if (length(strengths) > 1L && all(lengths(components) > 0L)) {
            max_terms <- max(lengths(components))
            mixture_weights <- matrix(0, max_terms, length(strengths))
            for (i in seq_along(components))
                mixture_weights[seq_along(components[[i]]), i] <- components[[i]]
            mix_df <- length(lam) + 2 * (seq_len(max_terms) - 1L)
            mix_scale <- min(lam)
        }
    }
    evaluate <- function(p, weights) {
        cuts <- cutoff(p)
        if (!is.null(mixture_weights)) {
            upper <- vapply(cuts, function(q)
                stats::pchisq(q / mix_scale, mix_df, lower.tail = FALSE), numeric(length(mix_df)))
            return(drop(crossprod(mixture_weights, upper %*% weights)))
        }
        vapply(tails, function(tail) sum(weights * tail(cuts)), numeric(1))
    }
    if (is.infinite(B)) {
        power <- evaluate(alpha, 1)
    } else {
        previous <- rep(Inf, length(tails))
        for (order in c(8L, 16L, 32L, 64L, 128L, 256L)) {
            rule <- local_beta_rule(k, B + 1 - k, order)
            # Discard only nodes with negligible aggregate probability mass.
            keep <- rule$weight > 1e-13 / order
            power <- evaluate(rule$p[keep], rule$weight[keep])
            if (max(abs(power - previous)) < 5e-7) break
            if (order == 256L) {
                # When a boundary shape is one, derivatives of the quantile
                # integrand can be large at that endpoint. Adaptive integration
                # on the uniform probability scale independently resolves it.
                eps <- 5e-8
                power <- vapply(tails, function(tail) {
                    integrand <- function(u) {
                        p <- stats::qbeta(u, k, B + 1 - k)
                        tail(cutoff(p))
                    }
                    stats::integrate(integrand, eps, 1 - eps, abs.tol = 2e-7,
                                     rel.tol = 2e-7, subdivisions = 400L)$value
                }, numeric(1))
            }
            previous <- power
        }
    }
    result$power[h != 0] <- power[match(abs(h[h != 0]), strengths)]
    result
}

# Upper tail of a scaled-to-unit noncentral chi-square, with shift equal
# to the length of the Gaussian mean vector. In one dimension use both
# normal tails directly, including at very small significance levels.
local_chisq_tail <- function(shift, df) {
    if (df == 1L) {
        return(function(q) {
            root <- sqrt(q)
            stats::pnorm(shift - root) + stats::pnorm(-shift - root)
        })
    }
    bound <- -stats::qnorm(1e-14)
    function(q) {
        probability <- rep(1, length(q))
        # Projection onto the mean direction bounds the probability inside
        # the ball by Phi(sqrt(q) - shift), even for unrepresentable ncp.
        use <- shift <= sqrt(q) + bound
        if (!any(use)) return(probability)
        ncp <- shift^2
        # R obtains upper tails by subtraction at large noncentralities.
        # In the far right tail sum the positive Poisson mixture instead.
        far <- use & ncp >= 80 & q > df + ncp + 6 * sqrt(2 * (df + 2 * ncp))
        ordinary <- use & !far
        if (any(ordinary)) probability[ordinary] <- stats::pchisq(
            q[ordinary], df, ncp = ncp, lower.tail = FALSE)
        if (any(far)) {
            mean <- ncp / 2
            end <- stats::qpois(.Machine$double.xmin, mean, lower.tail = FALSE)
            start <- stats::qpois(.Machine$double.xmin, mean)
            indices <- seq.int(start, end)
            weights <- stats::dpois(indices, mean)
            degrees <- df + 2 * indices
            probability[far] <- vapply(q[far], function(x)
                sum(weights * stats::pchisq(x, degrees, lower.tail = FALSE)), numeric(1))
        }
        probability
    }
}

# From a positive exponential moment at s = 1 / (4 * max(lambda)).
local_upper_bound <- function(lambda, mu, tol) {
    s <- 0.25 / max(lambda)
    den <- 1 - 2 * s * lambda
    sum(mu^2 / den) + (-log(tol) - 0.5 * sum(log(den))) / s
}

# For a fixed shift return P{sum (sqrt(lambda) Z + mu)^2 > q}.
local_tail <- function(lambda, mu, qmax, tol) {
    sd <- sqrt(lambda)
    # One component alone places all but tol of the law above the cutoff.
    if (any(mu > sqrt(qmax) + stats::qnorm(1 - tol) * sd))
        return(function(q) 1)
    s <- 0.5 / max(lambda)
    den <- 1 + 2 * s * lambda
    if (s * (qmax - sum(mu^2 / den)) - 0.5 * sum(log(den)) < log(tol))
        return(function(q) 1)
    if (all(lambda == lambda[1L])) {
        ncp <- sum((mu / sd)^2)
        return(function(q) stats::pchisq(q / lambda[1L], df = length(lambda),
                                          ncp = ncp, lower.tail = FALSE))
    }
    if (length(lambda) <= 16L) {
        mixture <- local_chisq_mixture(lambda, mu, tol)
        if (!is.null(mixture)) return(mixture)
    }
    if (length(lambda) == 2L) {
        # Condition on the smaller-variance normal coordinate and integrate the
        # interval probability for the other coordinate inside the disk.
        j <- which.min(lambda)
        i <- 3L - j
        return(function(q) {
            if (q <= 0) return(1)
            lo <- max(-9, (-sqrt(q) - mu[j]) / sd[j])
            hi <- min(9, (sqrt(q) - mu[j]) / sd[j])
            if (hi <= lo) return(1)
            integrand <- function(z) {
                rad <- sqrt(pmax(0, q - (sd[j] * z + mu[j])^2))
                stats::dnorm(z) * (stats::pnorm((rad - mu[i]) / sd[i]) -
                                   stats::pnorm((-rad - mu[i]) / sd[i]))
            }
            1 - stats::integrate(integrand, lo, hi, abs.tol = tol,
                                 rel.tol = tol, subdivisions = 500L)$value
        })
    }

    # The odd Fourier series of the periodic step agrees with the upper-tail
    # indicator on (q - period, q + period). Chernoff controls probability
    # outside that interval. The decreasing central CF bounds the shifted CF.
    period <- max(qmax, local_upper_bound(lambda, mu, tol / 4))
    fundamental <- pi / period
    modes <- 32L
    repeat {
        first <- 2 * modes + 1
        a2 <- (2 * first * fundamental * lambda)^2
        slope <- 0.5 * sum(a2 / (1 + a2))
        bound <- (2 / pi) * exp(-0.25 * sum(log1p(a2))) * (1 / first + 0.5 / slope)
        if (bound < tol / 4) break
        modes <- 2L * modes
        if (modes > 1048576L)
            stop("The spectrum is too slowly decaying for accurate Fourier inversion.",
                 call. = FALSE)
    }
    odd <- 2 * seq_len(modes) - 1
    freq <- fundamental * odd
    coef <- complex(length.out = modes)
    batch <- max(1L, min(128L, floor(2e5 / length(lambda))))
    for (start in seq.int(1L, modes, by = batch)) {
        idx <- start:min(modes, start + batch - 1L)
        a <- outer(2 * lambda, freq[idx])
        den <- 1 + a^2
        log_mod <- -0.25 * colSums(log1p(a^2)) -
            freq[idx] * colSums(mu^2 * a / den)
        phase <- 0.5 * colSums(atan(a)) + freq[idx] * colSums(mu^2 / den)
        coef[idx] <- (2 / pi) * exp(log_mod + 1i * phase) / odd[idx]
    }
    function(q) {
        if (q <= 0) return(1)
        min(1, max(0, 0.5 + sum(Im(coef * exp(-1i * q * freq)))))
    }
}

# Positive mixture of scaled central chi-squares (Ruben's expansion).
# The omitted coefficient mass bounds the absolute tail probability error.
local_chisq_mixture <- function(lambda, mu, tol) {
    scale <- min(lambda)
    ratio <- scale / lambda
    a <- 1 - ratio
    ncp <- (mu / sqrt(lambda))^2
    log_first <- 0.5 * (sum(log(ratio)) - sum(ncp))
    max_index <- 4096L
    if (log_first < log(.Machine$double.xmin) ||
        sum((a + ncp) / ratio) / 2 >= max_index) return(NULL)
    weights <- coeff <- numeric(max_index + 1L)
    weights[1L] <- total <- exp(log_first)
    powers <- rep(1, length(lambda))
    for (j in seq_len(max_index)) {
        coeff[j] <- 0.5 * sum(powers * (a + j * ncp * ratio))
        powers <- powers * a
        ix <- seq_len(j)
        weights[j + 1L] <- sum(coeff[ix] * weights[j + 1L - ix]) / j
        total <- total + weights[j + 1L]
        if (1 - total <= tol / 4) {
            weights <- weights[seq_len(j + 1L)]
            df <- length(lambda) + 2 * (0:j)
            tail <- function(q) sum(weights * stats::pchisq(q / scale, df, lower.tail = FALSE))
            attr(tail, "mixture_weights") <- weights
            return(tail)
        }
    }
    NULL
}

# Gauss-Jacobi quadrature for the probability scale of the null order statistic.
local_beta_rule <- function(a, b, order) {
    u <- b - 1
    v <- a - 1
    d <- 2 * (0:(order - 1L)) + u + v
    diag_j <- ((v - u) / (d + 2)) * ((v + u) / pmax(d, 1))
    j <- seq_len(order - 1L)
    e <- 2 * j + u + v
    off <- (2 / e) * sqrt((j * (j + u) / (e - 1)) *
                           ((j + v) * (j + u + v) / (e + 1)))
    mat <- diag(diag_j)
    mat[cbind(j, j + 1L)] <- mat[cbind(j + 1L, j)] <- off
    eig <- eigen(mat, symmetric = TRUE)
    list(p = (eig$values + 1) / 2, weight = eig$vectors[1L, ]^2)
}
