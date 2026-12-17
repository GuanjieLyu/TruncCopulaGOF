# Likelihood benchmarks for the original joint fit.

df_T <- function(s, lambda) {
  if (lambda == 0) {
    return(s)
  }
  -expm1(-lambda * s) / lambda
}

df_pair_p <- function(t) {
  h <- numeric(length(t))
  small <- abs(t) < 1e-4
  h[small] <- 1 + t[small] / 2 + t[small]^2 / 12 - t[small]^4 / 720
  pos <- !small & t >= 0
  neg <- !small & t < 0
  h[pos] <- t[pos] / (-expm1(-t[pos]))
  h[neg] <- (-t[neg]) * exp(t[neg]) / (-expm1(t[neg]))
  1 / (1 + h)
}

df_copula <- function(u, v, theta) {
  # Exact endpoint identities are imposed, without modifying interior values.
  if (theta == 0) {
    ans <- u * v
  } else if (theta > 0) {
    a <- theta * u
    b <- theta * v
    m <- pmin(a, b)
    den <- exp(m - a) + exp(m - b) - exp(m - a - b) - exp(m - theta)
    ans <- (m - log(den) + log(-expm1(-theta))) / theta
  } else {
    # Reflection makes the positive-theta stable expression available.
    ans <- u - df_copula(u, 1 - v, -theta)
  }
  ans[u == 0 | v == 0] <- 0
  ans[u == 1] <- v[u == 1]
  ans[v == 1] <- u[v == 1]
  ans
}

df_fit <- function(prep) {
  # Comparable-pair concordance identifies the pilot parameter. The corner
  # probabilities at b=max(X) and c=min(Y) reconstruct its marginal profiles.
  data <- prep$data
  n <- prep$n
  b <- max(data$x)
  c <- min(data$y)
  if (!(b > c)) stop("Natural sample overhang anchors do not overlap")
  S <- function(x, y, left = FALSE) {
    if (left) {
      sum(data$x <= x & data$y >= y) / n
    } else {
      sum(data$x <= x & data$y > y) / n
    }
  }
  # List each unordered pair in increasing order of its first subject.
  lengths <- (n - 1L):1L
  ii <- rep.int(seq_len(n - 1L), lengths)
  jj <- sequence(lengths, from = 2L:n)
  xmax <- pmax(data$x[ii], data$x[jj])
  ymin <- pmin(data$y[ii], data$y[jj])
  comparable <- xmax < ymin
  ii <- ii[comparable]
  jj <- jj[comparable]
  if (!length(ii)) stop("No comparable pairs")
  concordant <- as.numeric((data$x[ii] - data$x[jj]) * (data$y[ii] - data$y[jj]) > 0)
  if (all(concordant == 0) || all(concordant == 1)) stop("Finite pair root unavailable")
  # The number with X <= xmax and Y > ymin equals the X rank minus
  # the lower-rectangle count. This evaluates all comparable pairs once.
  ix <- pmax(prep$ix[ii], prep$ix[jj])
  iy <- pmin(prep$iy[ii], prep$iy[jj])
  counts <- ch_cumulative(prep$counts)
  survival_count <- as.integer(ix - counts[cbind(ix, iy)])
  stopifnot(all(survival_count > 0L))
  # Many pairs share the same empirical survival count. Evaluate their
  # probability once and gather it in pair order for the root equation.
  survival_grid <- seq_len(max(survival_count)) / n
  equation <- function(lambda) {
    p <- df_pair_p(lambda * survival_grid)
    sum(concordant - p[survival_count]) / length(concordant)
  }
  lo <- -1
  hi <- 1
  flo <- equation(lo)
  fhi <- equation(hi)
  while (flo > 0 && abs(lo) < 2^20) {
    lo <- lo * 2
    flo <- equation(lo)
  }
  while (fhi < 0 && hi < 2^20) {
    hi <- hi * 2
    fhi <- equation(hi)
  }
  if (!is.finite(flo) || !is.finite(fhi) || flo > 0 || fhi < 0) stop("Pair root could not be bracketed")
  root <- stats::uniroot(equation, c(lo, hi), tol = 1e-11)
  lambda <- root$root
  Sbb <- S(b, b)
  Scc <- S(c, c, left = TRUE)
  Scb <- S(c, b)
  if (min(Sbb, Scc, Scb) <= 0) stop("One or more natural overhang anchors are empty")
  Tbb <- df_T(Sbb, lambda)
  Tcc <- df_T(Scc, lambda)
  Tcb <- df_T(Scb, lambda)
  R <- Tbb * Tcc / Tcb
  L <- lambda * R
  if (!all(is.finite(c(Tbb, Tcc, Tcb, R, L))) || R <= 0 || L >= 1) {
    stop(structure(
      list(
        message = "Reconstructed Frank branch is inadmissible; no clipping applied",
        call = NULL, diagnostics = list(
          lambda = lambda, Sbb = Sbb, Scc_left = Scc, Scb = Scb,
          Tbb = Tbb, Tcc = Tcc, Tcb = Tcb, R = R, L = L, pair_residual = equation(lambda),
          comparable_pairs = length(ii), concordant_pairs = sum(concordant)
        )
      ),
      class = c("df_fit_error", "error", "condition")
    ))
  }
  theta <- -log1p(-L)
  x <- prep$x
  y <- prep$y
  Sxb <- vapply(x, function(t) S(t, b), numeric(1))
  Scy <- vapply(y, function(t) S(c, t), numeric(1))
  rX <- df_T(Sxb, lambda) * Tcc / Tcb
  rV <- df_T(Scy, lambda) * Tbb / Tcb
  if (lambda == 0) {
    F <- Sxb / Sbb
    Vafter <- Scy / Scc
  } else {
    if (any(1 - lambda * rX <= 0) || any(1 - lambda * rV <= 0)) {
      stop("Reconstructed marginal log argument is nonpositive")
    }
    F <- log1p(-lambda * rX) / log1p(-L)
    Vafter <- log1p(-lambda * rV) / log1p(-L)
  }
  # The first Y survival is evaluated just AFTER y1; the anchor above is
  # evaluated just BEFORE c=y1. Thus the first Y jump is retained.
  Fboundary <- c(0, F)
  Vboundary <- c(1, Vafter)
  U <- matrix(Fboundary, n + 1, n + 1)
  V <- matrix(Vboundary, n + 1, n + 1, byrow = TRUE)
  valid_cells <- function(corners) {
    Xdiff <- corners[-1, , drop = FALSE] - corners[-(n + 1), , drop = FALSE]
    mass <- Xdiff[, -(n + 1), drop = FALSE] - Xdiff[, -1, drop = FALSE]
    all(is.finite(mass)) && min(mass) >= 0 && sum(mass[prep$allowed]) > 0
  }
  valid <- valid_cells(df_copula(U, V, theta))
  arithmetic <- NULL
  if (!valid && theta != 0 && abs(theta) <= 0.1) {
    # Retry the same exact CDF with arithmetic stable near independence.
    corners <- -log1p((expm1(-theta * U) / expm1(-theta)) * expm1(-theta * V)) / theta
    corners[U == 0 | V == 0] <- 0
    corners[U == 1] <- V[U == 1]
    corners[V == 1] <- U[V == 1]
    valid <- valid_cells(corners)
    arithmetic <- "log1p/expm1"
  }
  if (!valid) {
    stop("Reconstructed exact copula cell law is not nonnegative and normalizable")
  }
  list(lambda = lambda, Sbb = Sbb, Scc_left = Scc, transform_L = L,
       pilot_arithmetic = arithmetic)
}

bs_frank_partials <- function(u, v, theta) {
  stopifnot(all(u >= 0 & u <= 1), all(v >= 0 & v <= 1))
  if (theta == 0) {
    return(list(Cu = v, Cv = u))
  }
  t <- abs(theta)
  vp <- if (theta > 0) v else 1 - v
  a <- t * u
  b <- t * vp
  if (t < 0.1) {
    den <- -expm1(-t) - (-expm1(-a)) * (-expm1(-b))
    if (theta > 0) {
      cu <- exp(-a) * (-expm1(-b)) / den
      cv <- exp(-b) * (-expm1(-a)) / den
    } else {
      cu <- exp(-b) * (-expm1(-t * v)) / den
      cv <- exp(-b) * (-expm1(-a)) / den
    }
  } else {
    m <- pmin(a, b)
    aa <- exp(m - a)
    bb <- exp(m - b)
    den <- aa + bb - exp(m - a - b) - exp(m - t)
    if (theta > 0) cu <- aa * (-expm1(-b)) / den else cu <- bb * (-expm1(-t * v)) / den
    cv <- bb * (-expm1(-a)) / den
  }
  cu[v == 0] <- 0
  cu[v == 1] <- 1
  cv[u == 0] <- 0
  cv[u == 1] <- 1
  list(Cu = cu, Cv = cv)
}

bs_bounded_pilot <- function(raw, prep, theta_limit = 20) {
  # An inadmissible raw Frank branch can still supply a finite pair root and
  # usable anchors. Map those to the fixed compact interval for the benchmark.
  if (inherits(raw, "error")) {
    if (is.null(raw$diagnostics)) stop(conditionMessage(raw))
    d <- raw$diagnostics
    lambda <- d$lambda
    Tbb <- d$Tbb
    Tcc <- d$Tcc
    L <- d$L
  } else {
    lambda <- raw$lambda
    Tbb <- df_T(raw$Sbb, lambda)
    Tcc <- df_T(raw$Scc_left, lambda)
    L <- raw$transform_L
  }
  if (any(!is.finite(c(lambda, Tbb, Tcc, L))) || min(Tbb, Tcc) <= 0) {
    stop("Bounded pilot requires finite pair root and positive anchor transforms")
  }
  lower <- -expm1(theta_limit)
  upper <- -expm1(-theta_limit)
  if (L <= lower) {
    theta <- -theta_limit
    regularized <- TRUE
  } else if (L >= upper) {
    theta <- theta_limit
    regularized <- TRUE
  } else {
    theta <- -log1p(-L)
    regularized <- FALSE
  }
  weights <- prep$counts[cbind(prep$ix, prep$iy)] / prep$n
  b <- max(prep$x)
  c <- min(prep$y)
  sx <- vapply(prep$x, function(x) sum(weights[prep$data$x <= x & prep$data$y > b]), numeric(1))
  sy <- vapply(prep$y, function(y) sum(weights[prep$data$x <= c & prep$data$y > y]), numeric(1))
  qx <- df_T(sx, lambda) / Tbb
  qv <- df_T(sy, lambda) / Tcc
  # Mathematically these are nested-event ratios in [0,1]. Allow only
  # rounding-scale correction, independently recorded, not model clipping.
  roundoff <- max(0, -qx, -qv, qx - 1, qv - 1, abs(utils::tail(qx, 1) - 1), abs(utils::tail(qv, 1)))
  if (roundoff > 1e-12) stop("Bounded-pilot profile ratios violate nested-event ordering")
  qx <- pmax(0, pmin(1, qx))
  qv <- pmax(0, pmin(1, qv))
  # These nested-event endpoints are identities, even if two equivalent
  # weighted summations differ by one rounding unit.
  qx[length(qx)] <- 1
  qv[length(qv)] <- 0
  M <- function(q) {
    ans <- if (theta == 0) q else -log1p(q * expm1(-theta)) / theta
    ans[q == 0] <- 0
    ans[q == 1] <- 1
    ans
  }
  list(
    theta = theta, F = M(qx), Vafter = M(qv), regularized = regularized,
    raw_branch_available = !inherits(raw, "error"), raw_transform_L = L,
    maximum_ratio_roundoff = roundoff, lambda = lambda
  )
}

bs_independence_reference <- function(prep) {
  n <- prep$nr
  P <- prep$counts / prep$n
  px <- rowSums(P)
  py <- colSums(P)
  probs <- P[cbind(prep$ix, prep$iy)]
  # A cross-margin tie belongs to neither of the strictly admissible
  # entry/event pairs at that time. The active sets differ on the two axes.
  cx <- vapply(prep$x, function(t) sum(probs[prep$data$x <= t & prep$data$y > t]), numeric(1))
  cy <- vapply(prep$y, function(t) sum(probs[prep$data$x < t & prep$data$y >= t]), numeric(1))
  ax <- px / cx
  ay <- py / cy
  r <- ax * c(rev(cumprod(rev(1 - ax)))[-1], 1)
  s <- ay * c(1, cumprod(1 - ay)[-n])
  if (any(!is.finite(c(r, s))) || any(c(r, s) <= 0)) stop("Disconnected empirical risk: positive independence reference unavailable")
  par <- bs_par_from_masses(0, r, s)
  ob <- ch_objective(par, prep, details = TRUE)
  err <- max(abs(rowSums(ob$prob) - px), abs(colSums(ob$prob) - py))
  if (err > 1e-9) stop("Independence reference margin identity failed")
  list(par = par, objective = ob$value / prep$n, margin_error = err, r = r, s = s)
}

# Vary the copula parameter while holding the
# independence reference's mass coordinates fixed. All candidates are
# feasible values of the selected family's conditional likelihood.
bs_fixed_margin_reference <- function(prep, independence, theta_limit) {
  par <- independence$par
  objective <- function(theta) {
    par[1L] <- theta
    ch_objective(par, prep, gradient = FALSE)$value / prep$n
  }
  interval <- c(-theta_limit, theta_limit)
  optimum <- stats::optimize(objective, interval)
  candidates <- c(0, optimum$minimum, interval)
  values <- c(independence$objective, optimum$objective,
              objective(interval[1L]), objective(interval[2L]))
  best <- which.min(values)
  par[1L] <- candidates[best]
  list(par = par, objective = values[best])
}

bs_references <- function(prep, theta_limit) {
  ind <- bs_independence_reference(prep)
  if (prep$family != "frank") {
    benchmark <- bs_fixed_margin_reference(prep, ind, theta_limit)
    return(list(independence = ind, pilot_benchmark = benchmark, pilot_ok = TRUE,
                best = benchmark, tolerance = min(prep$nr^-2, 1e-10)))
  }
  raw <- tryCatch(df_fit(prep), error = function(e) e)
  raw_ok <- !inherits(raw, "error")
  pilot <- tryCatch(bs_bounded_pilot(raw, prep, theta_limit), error = function(e) e)
  pilot_ok <- !inherits(pilot, "error")
  regularized <- pilot_ok && isTRUE(pilot$regularized)
  message <- if (regularized) {
    "raw pilot regularized to fixed theta interval"
  } else if (pilot_ok) {
    "proper direct pilot"
  } else {
    conditionMessage(pilot)
  }
  if (pilot_ok && abs(pilot$theta) > theta_limit) {
    pilot_ok <- FALSE
    message <- "Direct pilot outside fixed compact theta interval; no clipping"
  }
  benchmark <- NULL
  if (pilot_ok) {
    x <- prep$x
    y <- prep$y
    # Selection at an event time requires X < y, and at entry it requires Y > x.
    Fbefore <- function(t) {
      ii <- findInterval(t, x, left.open = TRUE)
      c(0, pilot$F)[ii + 1]
    }
    Vstep <- function(t) {
      ii <- findInterval(t, y)
      c(1, pilot$Vafter)[ii + 1]
    }
    kx <- bs_frank_partials(pilot$F, Vstep(x), pilot$theta)$Cu
    ky <- bs_frank_partials(Fbefore(y), pilot$Vafter, pilot$theta)$Cv
    if (any(!is.finite(c(kx, ky))) || any(c(kx, ky) <= 0)) {
      pilot_ok <- FALSE
      message <- "Direct pilot selection probabilities nonpositive; no clipping"
    } else {
      r <- rowSums(prep$counts) / kx
      s <- colSums(prep$counts) / ky
      r <- r / sum(r)
      s <- s / sum(s)
      par <- bs_par_from_masses(pilot$theta, r, s)
      benchmark <- list(
        par = par, objective = ch_objective(par, prep)$value / prep$n,
        r = r, s = s, kx = kx, ky = ky, theta = pilot$theta
      )
    }
  }
  best <- if (pilot_ok && benchmark$objective < ind$objective) benchmark else ind
  list(
    independence = ind, pilot_benchmark = benchmark, pilot_ok = pilot_ok,
    raw_pilot_ok = raw_ok, pilot_regularized = regularized,
    pilot_profile = if (pilot_ok) pilot else NULL,
    pilot_status = message, best = best, pilot_arithmetic = raw$pilot_arithmetic,
    tolerance = min(prep$nr^-2, 1e-10)
  )
}
