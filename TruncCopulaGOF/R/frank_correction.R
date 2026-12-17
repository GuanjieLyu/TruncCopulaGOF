# Matrix-free Newton correction for the original Frank fit. The two
# log-mass blocks each have an additive null direction. Work on their
# centered subspaces and rescale the association and marginal coordinates.
sr_frank_polish <- function(prep, par, deadline, target, theta_limit,
                           objective_full = sr_native_objective, maxsteps = 3L) {
  n <- prep$nr
  ix <- 1L + seq_len(n)
  iy <- n + ix
  residual_scale <- c(1, rep(n, 2L * n))
  scale <- c(10, rep(sqrt(n), 2L * n))
  center <- function(v) {
    v[ix] <- v[ix] - mean(v[ix])
    v[iy] <- v[iy] - mean(v[iy])
    v
  }
  evaluations <- 0L
  evaluate <- function(x) {
    if (proc.time()[3] >= deadline) stop("correction deadline")
    z <- x * scale
    stopifnot(abs(z[1]) < theta_limit)
    a <- objective_full(z, prep)
    evaluations <<- evaluations + 1L
    list(g = center(a$gradient * scale), worst = a$residuals$worst,
         value = a$value, par = a$par)
  }
  x <- center(bs_full_pack(par, prep) / scale)
  current <- evaluate(x)
  history <- list()
  status <- "step limit"
  for (j in seq_len(maxsteps)) {
    if (current$worst <= target) break
    out <- tryCatch({
      # Approximately solve H step = g using directional gradient differences.
      r <- p <- current$g
      rr <- sum(r^2)
      step <- numeric(length(r))
      for (k in seq_len(40L)) {
        normp <- sqrt(sum(p^2))
        if (!is.finite(normp) || normp == 0) stop("invalid search direction")
        d <- p / normp
        h <- min(1e-5, (theta_limit - abs(x[1] * scale[1])) /
                     (2 * scale[1] * max(abs(d[1]), 1e-10)))
        if (h < 1e-10) stop("too close to boundary")
        Hp <- (evaluate(x + h * d)$g - evaluate(x - h * d)$g) * (normp / (2 * h))
        den <- sum(p * Hp)
        if (!is.finite(den) || den <= 0) stop("nonpositive directional curvature")
        step <- step + (rr / den) * p
        r <- center(r - (rr / den) * Hp)
        # Convert back to the relative marginal and absolute theta scores.
        if (max(abs(r / scale) * residual_scale) <= 0.05 * target) break
        rrnew <- sum(r^2)
        p <- center(r + (rrnew / rr) * p)
        rr <- rrnew
      }
      # Check the actual nonlinear scores and objective before taking a step.
      accepted <- FALSE
      for (a in 0:15) {
        xx <- center(x - step * 2^(-a))
        if (abs(xx[1] * scale[1]) >= theta_limit) next
        trial <- evaluate(xx)
        if (trial$value <= current$value + 1e-12 && trial$worst < current$worst) {
          accepted <- TRUE
          break
        }
      }
      if (!accepted) stop("no safe improvement")
      list(x = xx, nextfit = trial, k = k, halvings = a)
    }, error = identity)
    if (inherits(out, "error")) {
      status <- conditionMessage(out)
      break
    }
    history[[j]] <- c(before=current$worst, after=out$nextfit$worst,
                      delta=out$nextfit$value-current$value, products=out$k,
                      halvings=out$halvings)
    x <- out$x
    current <- out$nextfit
  }
  if (current$worst <= target) status <- "polish_target_met"
  list(par=current$par, status=status, history=history, evaluations=evaluations)
}
