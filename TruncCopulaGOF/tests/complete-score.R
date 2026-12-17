library(TruncCopulaGOF)

# Independently differentiate the normalized probabilities, use an explicit
# cell-by-threshold matrix, then project via SVD with every score direction.
# The fixture uses unequal margins and a nonrectangular observable grid.
ns <- asNamespace("TruncCopulaGOF")
n <- 10L
data <- data.frame(x = c(.01,.04,.11,.19,.24,.32,.41,.47,.53,.6),
                   y = c(.42,.20,.81,.27,.65,.71,.55,.83,.74,.92))
xlog <- .35 * sin(seq_len(n))
ylog <- .48 * cos(seq_len(n) / 1.3)
E <- stats::contr.helmert(n)
E <- sweep(E, 2L, sqrt(colSums(E^2)), "/") * sqrt(n)
cases <- list(frank = 2.8, fgm = -.25, plackett = .65, gumbel = 1.9,
              clayton = .8, gaussian = -.35, clayton = 1.35, gumbel = 1.6,
              t = .25, t = .45)

for (i in seq_along(cases)) {
    family <- names(cases)[i]
    prep <- ns$ch_prepare(data, family)
    if (duplicated(names(cases))[i] && family != "t") prep$orientation <- "cdf"
    k <- if (i == length(cases)) 2L else 1L
    midpoint <- family %in% c("gumbel","clayton","gaussian","t")
    df <- if (family == "t" && k == 1L) 5 else NULL
    # The hazard likelihood stores Y in survival-rank order. The midpoint
    # likelihood stores Y in physical order, so the two independent charts
    # need different baseline logits to describe the same latent masses.
    z <- c(cases[[i]], if (k == 2L) log(3.8), xlog, if (midpoint) ylog else rev(ylog))
    if (midpoint) {
        fit <- ns$midpoint_evaluate(z, prep, df)
        prob <- function(z) ns$midpoint_evaluate(z, prep, df)$prob
    } else {
        par <- ns$bs_par_from_masses(z[1L], exp(xlog), exp(ylog))
        fit <- list(par = par)
        prob <- function(z) ns$sr_native_objective(z, prep)$prob
    }
    p <- 2L * (n - 1L) + k
    basis <- matrix(0, length(z), p)
    basis[seq_len(k), seq_len(k)] <- diag(k)
    basis[k + seq_len(n), k + seq_len(n - 1L)] <- E
    basis[k + n + seq_len(n), k + n - 1L + seq_len(n - 1L)] <- E
    q <- prob(z)
    cells <- which(q > 0)
    step <- 1e-5
    scores <- vapply(seq_len(p), function(j) {
        increment <- step * basis[, j]
        (log(prob(z + increment)[cells]) - log(prob(z - increment)[cells])) / (2 * step)
    }, numeric(length(cells)))
    root <- sqrt(q[cells])
    scores <- sweep(scores, 2L, drop(crossprod(q[cells], scores)))
    weighted <- scores * root
    U <- svd(sweep(weighted, 2L, sqrt(colSums(weighted^2)), "/"), nu = p, nv = 0L)$u
    ij <- arrayInd(cells,c(n,n))
    threshold <- arrayInd(seq_len(n^2),c(n,n))
    indic <- outer(ij[,1L], threshold[,1L], "<=") & outer(ij[,2L], threshold[,2L], "<=")
    obs <- match(prep$ix + n * (prep$iy - 1L), cells)
    moments <- crossprod(U, indic * root)
    residual <- indic[obs,,drop=FALSE] - (U[obs,,drop=FALSE] / root[obs]) %*% moments
    residual <- sweep(residual, 2L, colMeans(residual))
    kernel <- tcrossprod(residual) / n^2
    actual <- ns$complete_fitted_projection(prep, fit)
    mx <- exp(xlog) / sum(exp(xlog))
    my <- exp(ylog) / sum(exp(ylog))
    if (midpoint) {
        full <- outer(mx, my) * exp(fit$scores$logc)
    } else {
        full <- exp(ns$ch_objective(par, prep, FALSE, TRUE)$logmass)
    }
    stopifnot(max(abs(actual$margins$x$mass - mx)) < 1e-12,
              max(abs(actual$margins$y$mass - my)) < 1e-12,
              max(abs(actual$margins$x$observed_mass - rowSums(q))) < 1e-12,
              max(abs(actual$margins$y$observed_mass - colSums(q))) < 1e-12,
              abs(actual$observation_probability - sum(full[prep$allowed])/sum(full)) < 1e-12)
    if (identical(prep$orientation, "cdf")) {
        # Differentiate the actual objective including the reflected rank.
        numeric_score <- vapply(seq_along(z), function(j) {
            dz <- numeric(length(z))
            dz[j] <- step
            (ns$midpoint_evaluate(z + dz, prep, df, FALSE) -
             ns$midpoint_evaluate(z - dz, prep, df, FALSE)) / (2 * step)
        }, numeric(1))
        stopifnot(max(abs(fit$gradient - numeric_score)) < 1e-8)
        # Direct corner probabilities of the ordinary increasing-rank copula.
        u <- c(0, cumsum(mx))
        v <- c(0, cumsum(my))
        u[n+1L] <- v[n+1L] <- 1
        C <- ns$archimedean_corners(u, v, z[1L], family)
        rectangles <- t(diff(t(diff(C))))
        rectangles[!prep$allowed] <- 0
        integrated <- n * mean(ns$ch_cumulative(prep$counts/n - rectangles/sum(rectangles))^2)
        check <- ns$midpoint_sensitivity(prep, fit)
        stopifnot(check$integration_resolved, abs(check$integrated_CvM - integrated) < 1e-12)
    }
    T <- n * mean((colMeans(indic[obs,,drop=FALSE]) - crossprod(q[cells], indic))^2)
    reference <- ns$multiplier_energies(kernel, 59L, 427L)
    result <- ns$multiplier_energies(actual$kernel, 59L, 427L)
    stopifnot(abs(T - actual$statistic) < 1e-11, max(abs(kernel - actual$kernel)) < 5e-8,
              max(abs(reference - result)) < 5e-8, actual$diagnostics$score_rank == p,
              actual$diagnostics$association_dimension == k)
}

# Three separated pairs give six admissible cells and at most five centered
# directions. An estimated-df t fit requires six; the complete method must
# report this rather than reducing the score dimension.
triangle <- ns$ch_prepare(data.frame(x = c(0,2,4), y = c(1,3,5)), "t")
overfull <- ns$midpoint_evaluate(c(.2, log(4), rep(0,6L)), triangle, NULL)
failure <- tryCatch(ns$complete_fitted_projection(triangle, overfull), error = conditionMessage)
stopifnot(is.character(failure), grepl("too few admissible cells", failure, fixed = TRUE))
