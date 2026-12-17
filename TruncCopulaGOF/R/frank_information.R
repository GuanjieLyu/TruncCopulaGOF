# Curvature check used only for the original Frank fit with empty joint anchors.
fr_obs_information <- function(par, prep) {
    n <- prep$nr
    z <- bs_full_pack(par, prep)
    e <- stats::contr.helmert(n)
    e <- sweep(e, 2L, sqrt(colSums(e^2)), "/")
    # Remove one additive log-mass coordinate for each normalized margin.
    basis <- matrix(0, length(z), length(z) - 2L)
    basis[1L, 1L] <- 1
    basis[1L + seq_len(n), 1L + seq_len(n - 1L)] <- sqrt(n) * e
    basis[1L + n + seq_len(n), n + seq_len(n - 1L)] <- sqrt(n) * e
    step <- .Machine$double.eps^(1/3)
    jac <- vapply(seq_len(ncol(basis)), function(j) {
        d <- step * basis[, j]
        (sr_native_objective(z + d, prep)$gradient -
         sr_native_objective(z - d, prep)$gradient) / (2 * step)
    }, numeric(length(z)))
    H <- crossprod(basis, jac)
    if (any(!is.finite(H)) || any(diag(H) <= 0))
        stop("The alternate estimate has nonpositive or nonfinite observed information.")
    scaled <- H / outer(sqrt(diag(H)), sqrt(diag(H)))
    disagreement <- norm(scaled - t(scaled), type = "2")
    values <- eigen((scaled + t(scaled)) / 2, symmetric = TRUE, only.values = TRUE)$values
    threshold <- max(disagreement, nrow(scaled) * 64 * .Machine$double.eps * max(values))
    if (min(values) <= threshold)
        stop("Observed information at the alternate estimate is not positive definite to numerical resolution.")
    c(min_scaled_eigen = min(values), scaled_condition = max(values)/min(values),
      derivative_disagreement = disagreement)
}
