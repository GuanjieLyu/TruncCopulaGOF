# A normalized log-mass tilt changes both a cell width and its copula rank.
# The columns span every zero-sum mass perturbation. Each axis is constructed
# in increasing copula-rank order and returned in physical threshold order.
complete_margin_axis <- function(mass, rank, contrasts, hazard = NULL, reverse = FALSE) {
    width <- sweep(contrasts, 2L, drop(crossprod(mass, contrasts)))
    n <- length(mass)
    if (is.null(hazard)) {
        delta <- width * mass
        left <- apply(delta, 2L, cumsum) - 0.5 * delta
        right <- -apply(delta[n:1L, , drop = FALSE], 2L, cumsum)[n:1L, , drop = FALSE] + 0.5 * delta
        # Sum from the nearer endpoint; the total increment is zero.
        left[rank > 0.5, ] <- right[rank > 0.5, , drop = FALSE]
        transport <- left
    } else {
        # Differentiate the exact inverse hazard map taking normalized
        # masses proportional to rank_i * hazard_i back to the ranks.
        derivative <- width
        for (i in 2:n)
            derivative[i, ] <- (hazard[i] * width[i, ] + derivative[i - 1L, ]) / (1 + hazard[i])
        transport <- sweep(derivative, 2L, derivative[n, ]) * rank
    }
    order <- if (reverse) n:1L else seq_len(n)
    list(width = width[order, , drop = FALSE], rank = transport[order, , drop = FALSE])
}

# Keep fitted population margins separate from the fitted conditional
# row and column sums. All returned values are in increasing time order.
margin_summary <- function(time, mass, observed) {
    cdf <- cumsum(mass)
    observed_cdf <- cumsum(observed)
    n <- length(time)
    cdf[n] <- observed_cdf[n] <- 1
    data.frame(time = time, mass = mass, cdf = cdf,
               survival = c(rev(cumsum(rev(mass[-1L]))), 0),
               observed_mass = observed, observed_cdf = observed_cdf,
               row.names = NULL)
}

complete_cell_design <- function(prep, fit) {
    n <- prep$n
    contrasts <- stats::contr.helmert(n)
    contrasts <- sweep(contrasts, 2L, sqrt(colSums(contrasts^2)), "/") * sqrt(n)
    midpoint <- !is.null(fit$x_mass)
    if (midpoint) {
        prob <- fit$prob
        x_mass <- fit$x_mass
        y_mass <- fit$y_mass
        logmass <- outer(log(x_mass), log(y_mass), "+") + fit$scores$logc
        max_x_mass <- max(fit$x_mass)
        max_y_mass <- max(fit$y_mass)
        X <- complete_margin_axis(fit$x_mass, fit$u, contrasts)
        Y <- complete_margin_axis(rev(fit$y_mass), rev(fit$v), contrasts, reverse = TRUE)
    } else {
        out <- ch_objective(fit$par, prep, gradient = FALSE, details = TRUE)
        prob <- out$prob
        mass <- mc_geometry(fit$par, prep)
        x_mass <- mass$r
        y_mass <- rev(mass$s)
        logmass <- out$logmass
        max_x_mass <- max(mass$r)
        max_y_mass <- max(mass$s)
        z <- out$margins
        X <- complete_margin_axis(mass$r, z$u, contrasts, hazard = z$h)
        Y <- complete_margin_axis(mass$s, rev(z$v), contrasts, hazard = rev(z$lambda), reverse = TRUE)
    }
    if (any(!is.finite(prob)) || any(prob < 0) || abs(sum(prob) - 1) > 1e-10 ||
        any(prob[!prep$allowed] != 0) || any(prob[prep$allowed] <= 0))
        stop("The complete projection requires positive representable mass on every admissible cell.")
    # Normalize over the entire grid before estimating retention. The
    # quadrature weights need not sum to one before conditioning.
    weights <- exp(logmass - max(logmass))
    retention <- sum(weights[prep$allowed]) / sum(weights)
    margins <- list(x = margin_summary(prep$x, x_mass, rowSums(prob)),
                    y = margin_summary(prep$y, y_mass, colSums(prob)))
    cells <- which(prob > 0)
    ij <- arrayInd(cells, c(n, n))
    ix <- ij[, 1L]
    iy <- ij[, 2L]
    if (midpoint) {
        scores <- fit$scores
        association <- matrix(scores$dt[cells], ncol = 1L)
        if (!is.null(scores$dlogdf)) association <- cbind(association, scores$dlogdf[cells])
        du <- scores$du[cells]
        dv <- scores$dv[cells]
    } else {
        association <- matrix(out$scores$dt[cells], ncol = 1L)
        du <- out$scores$du[cells]
        dv <- out$scores$dv[cells]
    }
    if (any(!is.finite(association)) || any(!is.finite(du)) || any(!is.finite(dv)))
        stop("The complete projection has nonfinite derivatives on an admissible cell.")
    obs <- match(prep$ix + n * (prep$iy - 1L), cells)
    if (anyNA(obs)) stop("An observed pair has zero fitted probability.")
    obs_score <- cbind(association[obs, , drop = FALSE],
        X$width[ix[obs], , drop = FALSE] + X$rank[ix[obs], , drop = FALSE] * du[obs],
        Y$width[iy[obs], , drop = FALSE] + Y$rank[iy[obs], , drop = FALSE] * dv[obs])
    list(n = n, prob = prob, cells = cells, X = X, Y = Y, association = association, du = du, dv = dv,
         margins = margins, observation_probability = retention,
         max_x_mass = max_x_mass, max_y_mass = max_y_mass,
         # Original subject centering cancels any shared fitted-law score mean.
         centered = t(sweep(obs_score, 2L, colMeans(obs_score))))
}

complete_grid <- function(d, values) {
    grid <- matrix(0, d$n, d$n)
    grid[d$cells] <- values
    grid
}

# Each margin score has a width term plus one rank term multiplied by its
# cell log-density derivative. Marginal grid sums assemble all Fisher blocks.
complete_information <- function(d) {
    Q <- d$prob
    q <- Q[d$cells]
    Qx <- complete_grid(d, q * d$du)
    Qy <- complete_grid(d, q * d$dv)
    axis_mean <- function(axis, mass, derivative)
        drop(crossprod(axis$width, mass) + crossprod(axis$rank, derivative))
    axis_gram <- function(axis, mass, derivative, square) {
        cross <- crossprod(axis$width, axis$rank * derivative)
        crossprod(axis$width * sqrt(mass)) + cross + t(cross) + crossprod(axis$rank * sqrt(square))
    }
    mean_score <- c(drop(crossprod(q, d$association)),
        axis_mean(d$X, rowSums(Q), rowSums(Qx)), axis_mean(d$Y, colSums(Q), colSums(Qy)))
    XX <- axis_gram(d$X, rowSums(Q), rowSums(Qx), rowSums(complete_grid(d, q * d$du^2)))
    YY <- axis_gram(d$Y, colSums(Q), colSums(Qy), colSums(complete_grid(d, q * d$dv^2)))
    XY <- crossprod(d$X$width, Q %*% d$Y$width + Qy %*% d$Y$rank) +
        crossprod(d$X$rank, Qx %*% d$Y$width + complete_grid(d, q * d$du * d$dv) %*% d$Y$rank)
    k <- ncol(d$association)
    AX <- AY <- matrix(0, k, d$n - 1L)
    for (a in seq_len(k)) {
        qa <- q * d$association[, a]
        Qa <- complete_grid(d, qa)
        AX[a, ] <- axis_mean(d$X, rowSums(Qa), rowSums(complete_grid(d, qa * d$du)))
        AY[a, ] <- axis_mean(d$Y, colSums(Qa), colSums(complete_grid(d, qa * d$dv)))
    }
    AA <- crossprod(d$association * sqrt(q))
    gram <- rbind(cbind(AA, AX, AY), cbind(t(AX), XX, XY), cbind(t(AY), t(XY), YY))
    list(gram = gram - tcrossprod(mean_score), mean = mean_score, Qx = Qx, Qy = Qy)
}

# Integrate the projected CDF curves over all n^2 empirical thresholds.
# The X-width field at entry index i is 1{i <= t} sum_{j<=s} q_ij;
# analogous fields use q*du and the two transposed Y grids. Their pairwise
# products can be integrated by row/column suffixes and matrix products.
complete_threshold_kernel <- function(prep, d, info, influence) {
    n <- d$n
    k <- ncol(d$association)
    q <- d$prob[d$cells]
    prefix <- function(x) .Call(C_grid_cumsum, x, TRUE, FALSE)
    suffix <- function(x) .Call(C_grid_cumsum, x, TRUE, TRUE)
    base <- c(list(ch_cumulative(d$prob)), lapply(seq_len(k), function(j)
        ch_cumulative(complete_grid(d, q * d$association[, j]))))
    X <- list(prefix(d$prob), prefix(info$Qx))
    Y <- list(prefix(t(d$prob)), prefix(t(info$Qy)))
    xtail <- lapply(X, suffix)
    ytail <- lapply(Y, suffix)
    map <- lapply(0:3, function(i) 1L + k + i * n + seq_len(n))
    nfields <- 1L + k + 4L * n
    gram <- matrix(0, nfields, nfields)
    moments <- matrix(0, n, nfields)
    covers <- n + 1 - outer(seq_len(n), seq_len(n), pmax)
    ox <- prep$ix
    oy <- prep$iy
    for (j in seq_along(base)) {
        f <- base[[j]]
        right <- suffix(f)
        above <- .Call(C_grid_cumsum, f, FALSE, TRUE)
        moments[, j] <- .Call(C_grid_cumsum, right, FALSE, TRUE)[cbind(ox, oy)]
        for (l in seq_along(base)) gram[j, l] <- sum(f * base[[l]])
        for (l in 1:2) {
            ix <- map[[l]]
            iy <- map[[2L + l]]
            gram[j, ix] <- gram[ix, j] <- rowSums(above * X[[l]])
            gram[j, iy] <- gram[iy, j] <- rowSums(t(right) * Y[[l]])
        }
    }
    for (j in 1:2) {
        ix <- map[[j]]
        iy <- map[[2L + j]]
        moments[, ix] <- covers[ox, , drop = FALSE] * t(xtail[[j]][, oy, drop = FALSE])
        moments[, iy] <- covers[oy, , drop = FALSE] * t(ytail[[j]][, ox, drop = FALSE])
        for (l in 1:2) {
            jx <- map[[l]]
            jy <- map[[2L + l]]
            gram[ix, jx] <- covers * tcrossprod(X[[j]], X[[l]])
            gram[iy, jy] <- covers * tcrossprod(Y[[j]], Y[[l]])
            gram[ix, jy] <- xtail[[j]] * t(ytail[[l]])
            gram[jy, ix] <- t(gram[ix, jy])
        }
    }
    assoc <- influence[seq_len(k), , drop = FALSE]
    hx <- influence[k + seq_len(n - 1L), , drop = FALSE]
    hy <- influence[k + n - 1L + seq_len(n - 1L), , drop = FALSE]
    coeff <- rbind(-crossprod(info$mean, influence), assoc, d$X$width %*% hx, d$X$rank %*% hx,
                   d$Y$width %*% hy, d$Y$rank %*% hy)
    # Check the actual subject-average CDF derivative before centering K.
    ij <- arrayInd(d$cells, c(n, n))
    means <- rowMeans(coeff)
    field <- means[1L] + drop(d$association %*% means[1L + seq_len(k)]) +
        means[map[[1L]]][ij[, 1L]] + d$du * means[map[[2L]]][ij[, 1L]] +
        means[map[[3L]]][ij[, 2L]] + d$dv * means[map[[4L]]][ij[, 2L]]
    center_error <- max(abs(ch_cumulative(complete_grid(d, q * field))))
    if (!is.finite(center_error) || center_error >= 1e-8)
        stop("The complete score CDF derivatives failed their centering check.")
    mixed <- moments %*% coeff
    raw <- covers[ox, ox, drop = FALSE] * covers[oy, oy, drop = FALSE]
    kernel <- (raw - mixed - t(mixed) + crossprod(coeff, gram %*% coeff)) / as.double(n)^2
    kernel <- (kernel + t(kernel)) / 2
    avg <- rowMeans(kernel)
    kernel <- sweep(sweep(kernel, 1L, avg), 2L, avg) + mean(avg)
    kernel <- (kernel + t(kernel)) / 2
    kernel_error <- max(abs(rowMeans(kernel)))
    if (any(!is.finite(kernel)) || kernel_error >= 1e-8)
        stop("The complete score kernel failed its numerical checks.")
    list(kernel = kernel, center_error = center_error, kernel_error = kernel_error)
}

complete_fitted_projection <- function(prep, fit) {
    d <- complete_cell_design(prep, fit)
    info <- complete_information(d)
    mat <- info$gram
    p <- nrow(mat)
    if (length(d$cells) <= p)
        stop("There are too few admissible cells to identify the complete score.")
    scale <- sqrt(diag(mat))
    if (any(!is.finite(scale)) || any(scale <= 0))
        stop("The complete score has a nonpositive or nonfinite information diagonal.")
    corr <- mat / outer(scale, scale)
    values <- eigen(corr, symmetric = TRUE, only.values = TRUE)$values
    if (min(values) <= max(values) * p * 64 * .Machine$double.eps)
        stop("The fitted complete score is numerically rank deficient.")
    factor <- chol(corr)
    influence <- backsolve(factor, forwardsolve(t(factor), d$centered / scale)) / scale
    error <- max(abs(mat %*% influence - d$centered)) / max(1, abs(d$centered))
    if (!is.finite(error) || error >= 1e-8) stop("The complete score information solve failed.")
    out <- complete_threshold_kernel(prep, d, info, influence)
    list(statistic = prep$n * mean(ch_cumulative(prep$counts / prep$n - d$prob)^2),
         margins = d$margins, observation_probability = d$observation_probability,
         kernel = out$kernel, diagnostics = list(score_rank = p,
             association_dimension = ncol(d$association), gram_condition = max(values) / min(values),
             min_scaled_eigen = min(values), arithmetic = "complete-score block Cholesky",
             max_x_mass = d$max_x_mass, max_y_mass = d$max_y_mass,
             solve_residual = error, centering_error = out$center_error,
             kernel_center_error = out$kernel_error))
}
