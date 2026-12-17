# Evaluate the ordinary fit in both hazard and mass coordinates.

mc_log_lambert <- function(a) {
  # Solve t+exp(t)=a; h=exp(t) is the positive Lambert W(exp(a)).
  t <- if (a > 1) log(a) - log1p(log(a) / a) else a - exp(a)
  for (j in 1:20) {
    ee <- exp(t)
    change <- (t + ee - a) / (1 + ee)
    t <- t - change
    if (abs(change) < 2e-15 * (1 + abs(t))) break
  }
  t
}

mc_mass_to_hazard <- function(r) {
  stopifnot(all(is.finite(r)), all(r > 0))
  r <- r / sum(r)
  n <- length(r)
  logz <- numeric(n)
  logz[1] <- log(r[1])
  logh <- numeric(n)
  for (k in 2:n) {
    logh[k] <- mc_log_lambert(log(r[k]) - logz[k - 1])
    logz[k] <- log(r[k]) - logh[k]
  }
  list(h = exp(logh), u = exp(logz - logz[n]))
}

mc_geometry <- function(par, prep) {
  z <- ch_unpack(par, prep)
  A <- z$u * z$h
  B <- rev(z$v * z$lambda)
  r <- A / sum(A)
  s <- B / sum(B)
  list(r = r, s = s)
}

bs_par_from_masses <- function(theta, r, s) {
  X <- mc_mass_to_hazard(r)
  Y <- mc_mass_to_hazard(rev(s))
  c(theta, log(X$h[-1]), rev(log(Y$h[-1])))
}

bs_full_pack <- function(par, prep) {
  m <- mc_geometry(par, prep)
  ar <- log(m$r)
  as <- log(m$s)
  c(par[1], ar - mean(ar), as - mean(as))
}

nb_mass_geometry <- function(h) {
  u <- exp(-c(rev(cumsum(rev(h)))[-1], 0))
  logL <- -c(rev(cumsum(rev(log1p(h))))[-1], 0)
  L <- exp(logL)
  # d_i=L_i-L_{i-1}; the first jump h_1=1 is a fixed endpoint convention.
  d <- c(L[1], L[-1] * h[-1] / (1 + h[-1]))
  t <- exp(log(u) - logL)
  list(u = u, L = L, d = d, t = t)
}

nb_residuals <- function(par, prep) {
  # Independently reconstruct the two log-mass score blocks and divide each
  # component by its observed marginal probability.
  n <- prep$nr
  stopifnot(n == prep$nc, n == nrow(prep$data), all(prep$counts >= 0))
  z <- ch_unpack(par, prep)
  obj <- ch_objective(par, prep, details = TRUE)
  q <- obj$prob
  P <- prep$counts / sum(prep$counts)
  cp <- obj$scores
  X <- nb_mass_geometry(z$h)
  Y <- nb_mass_geometry(rev(z$lambda))
  bx <- rowSums((P - q) * cp$du)
  by <- rev(colSums((P - q) * cp$dv))
  gx <- rev(cumsum(rev(bx * X$t))) - sum(bx * X$u)
  gy <- rev(cumsum(rev(by * Y$t))) - sum(by * Y$u)
  px <- rowSums(P)
  pyrev <- rev(colSums(P))
  ex <- rowSums(q) - px - X$d * gx
  eyrev <- rev(colSums(q)) - pyrev - Y$d * gy
  # Independent translation back to free log-hazard objective derivatives.
  gh <- ex - z$h * c(0, cumsum(ex)[-n])
  glrev <- eyrev - rev(z$lambda) * c(0, cumsum(eyrev)[-n])
  translated <- c(gh[-1], rev(glrev)[-n])
  relx <- max(abs(ex) / px)
  rely <- max(abs(eyrev) / pyrev)
  th <- abs(obj$gradient[1]) / sum(prep$counts)
  list(
    n = n, objective = obj$value, normalized_objective = obj$value / sum(prep$counts),
    relative_x = relx, relative_y = rely, theta_score = th,
    worst = max(relx, rely, th), epsilon_n = 1 / n,
    sufficient_numeric_pass = max(relx, rely, th) <= 1 / n,
    raw_normalized_gradient = max(abs(obj$gradient)) / sum(prep$counts),
    sum_ex = sum(ex), sum_ey = sum(eyrev),
    translated_score_error = max(abs(translated - obj$gradient[-1] / sum(prep$counts))),
    sum_d_error = max(abs(sum(X$d) - 1), abs(sum(Y$d) - 1)),
    rank_reconstruction_error = max(abs(X$u - z$u), abs(Y$u - rev(z$v))),
    minimum_observation_probability = min(P[P > 0]),
    detail = rbind(
      data.frame(margin = "X", index = 1:n, p = px, residual = ex, relative = ex / px),
      data.frame(
        margin = "Y", index = 1:n, p = rev(pyrev), residual = rev(eyrev),
        relative = rev(eyrev / pyrev)
      )
    )
  )
}

bs_certificate <- function(par, prep, references, theta_limit) {
  invalid <- function(reason) {
    list(
      likelihood_domination = FALSE, objective_excess = Inf,
      stationarity = FALSE, strict_stationarity = FALSE, theta_interior = FALSE,
      theta_feasible = FALSE, accepted = FALSE, pilot_available = references$pilot_ok,
      residuals = NULL, invalid_reason = reason, global_optimality_certified = FALSE
    )
  }
  if (length(par) != 2 * prep$nr - 1 || any(!is.finite(par)) || abs(par[1]) > theta_limit) {
    return(invalid("Candidate outside finite fixed-theta parameter space"))
  }
  r <- tryCatch(nb_residuals(par, prep), error = function(e) e)
  if (inherits(r, "error") || !is.finite(r$worst) || !is.finite(r$normalized_objective)) {
    return(invalid("Candidate objective or mass residual is not finite"))
  }
  objective <- r$normalized_objective
  domination <- objective <= references$best$objective + references$tolerance
  interior <- abs(par[1]) < theta_limit
  list(
    likelihood_domination = domination,
    objective_excess = objective - references$best$objective,
    stationarity = r$sufficient_numeric_pass, strict_stationarity = r$worst <= 1e-8,
    theta_interior = interior, theta_feasible = TRUE,
    accepted = domination && r$sufficient_numeric_pass && interior,
    pilot_available = references$pilot_ok,
    residuals = r, global_optimality_certified = FALSE
  )
}
