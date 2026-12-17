# Family scores, latent hazard jumps and the conditional observed law.

cg_exponential_ratio <- function(t) {
  # S(t)=(1-exp(-t))/t and its derivative, including their limits at zero.
  # Only called with 0<=t<=.25. The convergent series is evaluated until both
  # the value and derivative terms are below rounding precision; it is not a
  # fixed second-order approximation to the statistical copula model.
  stopifnot(all(is.finite(t)), all(t >= 0), all(t <= .25))
  term <- t * 0 + 1
  value <- term
  derivative <- t * 0
  derivative_term <- t * 0 - 0.5
  for (k in 1:40) {
    term <- term * (-t) / (k + 1)
    if (k > 1) derivative_term <- derivative_term * (-t) * k / ((k - 1) * (k + 1))
    value <- value + term
    derivative <- derivative + derivative_term
    if (k >= 4 && max(abs(term)) < 1e-18 && max(abs(derivative_term)) < 1e-18) break
  }
  list(value = value, derivative = derivative, terms = k)
}

cg_frank_exact <- function(u, v, theta) {
  stopifnot(
    length(theta) == 1, is.finite(theta), all(u >= 0 & u <= 1),
    all(v >= 0 & v <= 1)
  )
  if (theta < 0) {
    ans <- cg_frank_exact(u, 1 - v, -theta)
    ans$dv <- -ans$dv
    ans$dt <- -ans$dt
    return(ans)
  }
  if (theta <= .25) {
    tt <- cg_exponential_ratio(theta)
    uu <- cg_exponential_ratio(theta * u)
    vv <- cg_exponential_ratio(theta * v)
    K <- tt$value - theta * u * v * uu$value * vv$value
    dK <- tt$derivative - u * v * (uu$value * vv$value +
      theta * (u * uu$derivative * vv$value + v * uu$value * vv$derivative))
    return(list(
      logc = log(tt$value) - theta * (u + v) - 2 * log(K),
      du = -theta + 2 * theta * v * vv$value * exp(-theta * u) / K,
      dv = -theta + 2 * theta * u * uu$value * exp(-theta * v) / K,
      dt = tt$derivative / tt$value - u - v - 2 * dK / K
    ))
  }
  a <- theta * u
  b <- theta * v
  mm <- pmin(a, b)
  aa <- exp(mm - a)
  bb <- exp(mm - b)
  ab <- exp(mm - a - b)
  tt <- exp(mm - theta)
  den <- aa + bb - ab - tt
  dtden <- (-u * aa - v * bb + (u + v) * ab + tt) / den
  list(
    logc = log(theta) + log(-expm1(-theta)) - theta * (u + v) + 2 * mm - 2 * log(den),
    du = -theta + 2 * theta * (aa - ab) / den,
    dv = -theta + 2 * theta * (bb - ab) / den,
    dt = 1 / theta + 1 / expm1(theta) - u - v - 2 * dtden
  )
}

cg_family_scores <- function(u, v, theta, family = "frank") {
  if (family == "frank") return(cg_frank_exact(u, v, theta))
  if (!is.double(u)) storage.mode(u) <- "double"
  if (!is.double(v)) storage.mode(v) <- "double"
  .Call(C_family_scores, u, v, as.double(theta), family)
}

ch_prepare <- function(data, family = "frank") {
  x <- sort(unique(data$x))
  y <- sort(unique(data$y))
  nr <- length(x)
  nc <- length(y)
  stopifnot(nr == nrow(data), nc == nrow(data), all(data$x < data$y))
  ix <- match(data$x, x)
  iy <- match(data$y, y)
  counts <- matrix(as.double(tabulate(ix + nr * (iy - 1), nr * nc)), nr, nc)
  allowed <- outer(x, y, "<")
  list(
    data = data, x = x, y = y, nr = nr, nc = nc, n = nrow(data), ix = ix, iy = iy,
    counts = counts, allowed = allowed, family = family
  )
}

ch_unpack <- function(par, prep) {
  # The first X hazard and the last Y hazard are fixed. Physical grid columns
  # increase in observed Y, so their latent survival ranks decrease.
  h <- c(1, exp(par[seq.int(2, prep$nr)]))
  lambda <- c(exp(par[seq.int(prep$nr + 1, prep$nr + prep$nc - 1)]), 1)
  H <- c(rev(cumsum(rev(h)))[-1], 0)
  L <- c(0, cumsum(lambda)[-prep$nc])
  list(theta = par[1], h = h, lambda = lambda, H = H, L = L, u = exp(-H), v = exp(-L))
}

ch_objective <- function(par, prep, gradient = TRUE, details = FALSE) {
  z <- ch_unpack(par, prep)
  u <- matrix(z$u, prep$nr, prep$nc)
  v <- matrix(z$v, prep$nr, prep$nc, byrow = TRUE)
  cop <- cg_family_scores(u, v, z$theta, prep$family)
  logmass <- cop$logc - outer(z$H, z$L, "+") + outer(log(z$h), log(z$lambda), "+")
  shift <- max(logmass[prep$allowed])
  mass <- exp(logmass - shift) * prep$allowed
  total <- sum(mass)
  q <- mass / total
  lognormalizer <- shift + log(total)
  occupied <- prep$counts > 0
  value <- -sum(prep$counts[occupied] * logmass[occupied]) + prep$n * lognormalizer
  if (!is.finite(value)) stop("Nonfinite hazard likelihood")
  ans <- list(value = value)
  if (gradient) {
    # Differentiating the truncation normalizer contributes n*q to each score.
    # The cumulative sums propagate these cell scores to the free marginal jumps.
    W <- prep$n * q - prep$counts
    ru <- rowSums(W * (1 + u * cop$du))
    cv <- colSums(W * (1 + v * cop$dv))
    before <- c(0, cumsum(ru)[-prep$nr])
    after <- c(rev(cumsum(rev(cv)))[-1], 0)
    gh <- rowSums(W) - z$h * before
    gl <- colSums(W) - z$lambda * after
    ans$gradient <- c(sum(W * cop$dt), gh[-1], gl[-prep$nc])
  }
  if (details) {
    ans <- c(ans, list(
      prob = q, lognormalizer = lognormalizer,
      normalizer = exp(lognormalizer), margins = z, logmass = logmass, scores = cop
    ))
  }
  ans
}

ch_cumulative <- function(m) {
  .Call(C_grid_cumsum, .Call(C_grid_cumsum, m, FALSE, FALSE), TRUE, FALSE)
}
