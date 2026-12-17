# Internally the second coordinate is always a survival rank. Clayton
# and Gumbel on increasing ranks require an actual reflection of the grid.
reflect_grid <- function(prep) {
    identical(prep$orientation, "cdf") && prep$family %in% c("clayton", "gumbel")
}

# The latent integration nodes are the centers of their probability bins.
# X ranks increase with entry time. Event survival ranks run in reverse.
midpoint_mass_geometry <- function(logits, reverse = FALSE) {
    mass <- exp(logits - max(logits))
    mass <- mass / sum(mass)
    ordered <- if (reverse) rev(mass) else mass
    mid <- c(0, head_cumulative(ordered)) + 0.5 * ordered
    if (any(!is.finite(mid)) || any(mass <= 0) || any(mid <= 0 | mid >= 1))
        stop("The fitted marginal masses have no representable interior midpoints.",
             call. = FALSE)
    list(mass = mass, rank = if (reverse) rev(mid) else mid)
}

head_cumulative <- function(x) cumsum(x)[-length(x)]

# Average conditional negative log likelihood in normalized log-mass
# coordinates. Its cell derivative is fitted probability minus observed
# frequency, including the derivative of the truncation normalizer.
midpoint_evaluate <- function(par, prep, df, gradient = TRUE) {
    estimate_df <- identical(prep$family, "t") && is.null(df)
    k <- if (estimate_df) 2L else 1L
    n <- prep$n
    x <- midpoint_mass_geometry(par[k + seq_len(n)])
    y <- midpoint_mass_geometry(par[k + n + seq_len(n)], reverse = TRUE)
    theta <- par[1L]
    if (estimate_df) df <- exp(par[2L])
    # The non-t families ignore the scalar df argument to the native grid.
    reflected <- reflect_grid(prep)
    v <- if (reflected) 1 - y$rank else y$rank
    kernel <- function(nu)
        .Call(C_tail_grid, x$rank, v, as.double(theta), prep$family,
              if (is.null(nu)) 4.0 else as.double(nu))
    scores <- kernel(df)
    # Both the likelihood gradient and the projection differentiate
    # with respect to the internal survival coordinate.
    if (reflected) scores$dv <- -scores$dv
    logmass <- outer(log(x$mass), log(y$mass), "+") + scores$logc
    logmass[!prep$allowed] <- -Inf
    shift <- max(logmass)
    mass <- exp(logmass - shift)
    denominator <- sum(mass)
    value <- shift + log(denominator) - mean(logmass[cbind(prep$ix, prep$iy)])
    if (!is.finite(value))
        stop("The conditional midpoint likelihood is nonfinite.", call. = FALSE)
    if (!gradient) return(value)

    prob <- mass / denominator
    delta <- prob - prep$counts / n
    dependence <- sum(delta * scores$dt)
    if (estimate_df) {
        # The t marginal quantiles depend on df. Holding the probability
        # ranks fixed differentiates both quantiles and the log density.
        h <- 2e-5
        hi <- kernel(df * exp(h))$logc
        lo <- kernel(df * exp(-h))$logc
        scores$dlogdf <- (hi - lo) / (2 * h)
        dependence <- c(dependence, sum(delta * scores$dlogdf))
    }
    gx <- rowSums(delta * scores$du)
    gy <- colSums(delta * scores$dv)
    # A logit changes all masses through the simplex normalization. The
    # derivative of a mid-rank includes half of its own mass increment.
    tail_x <- rev(c(0, head_cumulative(rev(gx)))) + 0.5 * gx
    head_y <- c(0, head_cumulative(gy)) + 0.5 * gy
    gradient_x <- rowSums(delta) + x$mass * (tail_x - sum(gx * x$rank) - sum(delta))
    gradient_y <- colSums(delta) + y$mass * (head_y - sum(gy * y$rank) - sum(delta))
    g <- c(dependence, gradient_x, gradient_y)
    # Each time occurs once on either empirical margin.
    residual <- max(abs(dependence), n * abs(gradient_x), n * abs(gradient_y))
    if (!is.finite(residual)) stop("Nonfinite midpoint likelihood scores.", call. = FALSE)
    list(theta = theta, df = df, x_mass = x$mass, y_mass = y$mass,
         u = x$rank, v = y$rank, prob = prob, scores = scores,
         value = value, gradient = g, score_residual = residual)
}

midpoint_fit <- function(prep, spec, df = NULL) {
    estimate_df <- identical(prep$family, "t") && is.null(df)
    n <- prep$n
    # The independence risk-set masses give a positive, truncation-adjusted
    # starting point. Every benchmark value is scored under the candidate.
    # In particular a fixed-df t copula with zero correlation is dependent.
    reference_prep <- prep
    reference_prep$family <- "frank"
    reference <- bs_independence_reference(reference_prep)
    logits <- c(log(reference$r), log(reference$s))
    interval <- c(spec$lower, spec$upper)
    initial_at_df <- function(log_df = numeric()) {
        objective <- function(theta)
            midpoint_evaluate(c(theta, log_df, logits), prep, df, gradient = FALSE)
        optimum <- stats::optimize(objective, interval)
        neutral <- max(interval[1], min(interval[2], 0))
        candidates <- c(optimum$minimum, neutral, interval)
        values <- c(optimum$objective, vapply(candidates[-1L], objective, numeric(1)))
        best <- which.min(values)
        list(par = c(candidates[best], log_df, logits), value = values[best])
    }
    if (estimate_df) {
        starts <- lapply(log(c(0.5, 2, 4, 10, 30)), initial_at_df)
        initial <- starts[[which.min(vapply(starts, function(z) z$value, numeric(1)))]]
    } else {
        initial <- initial_at_df()
    }
    lower <- if (estimate_df) c(spec$lower, log(0.1)) else spec$lower
    upper <- if (estimate_df) c(spec$upper, log(200)) else spec$upper
    k <- length(lower)
    scale <- c(rep(1, k), rep(1 / sqrt(n), 2L * n))
    # Report numerical equality to a parameter bound at rounding precision.
    at_boundary <- function(par) {
        a <- par[seq_len(k)]
        gap <- 32 * .Machine$double.eps * pmax(1, abs(lower), abs(upper))
        a - lower <= gap | upper - a <= gap
    }
    target <- min(1e-6, 1 / n)
    objective_limit <- initial$value + min(n^-2, 1e-10)
    cached_par <- cached <- NULL
    deadline <- unname(proc.time()["elapsed"]) + 12
    evaluate <- function(z) {
        if (identical(z, cached_par)) return(cached)
        if (proc.time()["elapsed"] >= deadline)
            stop("The original midpoint fit exceeded its 12-second optimization budget.",
                 call. = FALSE)
        ans <- midpoint_evaluate(z / scale, prep, df)
        cached_par <<- z
        cached <<- ans
        ans
    }
    solution <- stats::optim(initial$par * scale,
        fn = function(z) evaluate(z)$value,
        gr = function(z) evaluate(z)$gradient / scale,
        method = "L-BFGS-B", lower = c(lower, rep(-Inf, 2L * n)),
        upper = c(upper, rep(Inf, 2L * n)),
        control = list(maxit = 2000L, factr = 0, pgtol = 0, lmm = 15L))
    par <- solution$par / scale
    boundary <- at_boundary(par)
    if (any(boundary)) {
        is_df <- estimate_df && boundary[2L]
        parameter <- if (is_df) "degrees of freedom" else "association"
        endpoint <- if (is_df) exp(par[2L]) else par[1L]
        stop("The ", spec$label, " ", parameter,
             " estimate reached its fitting boundary (", signif(endpoint, 7L),
             "). Regular calibration requires an interior estimate.",
             call. = FALSE)
    }
    fit <- midpoint_evaluate(par, prep, df)
    if (fit$value > objective_limit || fit$score_residual > target)
        stop("The ", spec$label, " midpoint fit failed its likelihood or score check ",
             "(score residual ", signif(fit$score_residual, 3L), ").", call. = FALSE)
    fit
}
