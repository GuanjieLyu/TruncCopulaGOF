# Checked optimization in scaled, centered log-mass coordinates.

sr_native_objective <- function(z, prep) {
  counts <- prep$counts
  if (!is.double(counts)) storage.mode(counts) <- "double"
  ans <- .Call(C_fg_eval, as.double(z), counts, prep$allowed, prep$family)
  ans$residuals <- list(worst = ans$worst)
  ans
}

sr_fit <- function(prep, seconds = 12, refs = NULL, theta_limit,
                   target = min(1e-6, 1 / prep$nr), objective_full = sr_native_objective) {
  tic <- proc.time()[3]
  deadline <- tic + seconds
  if (is.null(refs)) refs <- bs_references(prep, theta_limit)
  initial <- refs$best$par
  initial_cert <- bs_certificate(initial, prep, refs, theta_limit)
  if (initial_cert$accepted && initial_cert$residuals$worst <= target) {
    return(list(
      par = initial, last_candidate = initial, certificate = initial_cert,
      status = "initial_checked", evaluations = 0, elapsed_seconds = proc.time()[3] - tic
    ))
  }
  n <- prep$nr
  px <- rowSums(prep$counts) / prep$n
  py <- rev(colSums(prep$counts)) / prep$n
  par <- bs_full_pack(initial, prep)
  scale <- c(1, sqrt(px), sqrt(py))
  # The parameter vector holds theta, increasing X log masses, and log
  # masses in reverse Y order. Both margin blocks are centered before scaling.
  to_hazard <- function(z) {
    softmax <- function(x) {
      y <- exp(x - max(x))
      y / sum(y)
    }
    bs_par_from_masses(z[1], softmax(z[2:(n + 1)]), rev(softmax(z[(n + 2):(2 * n + 1)])))
  }
  best_par <- par * scale
  best_value <- initial_cert$residuals$normalized_objective
  best_residual <- initial_cert$residuals$worst
  accepted_par <- NULL
  status <- "not_started"
  cached_par <- NULL
  cached_evaluation <- NULL
  evaluations <- 0L
  progress <- list()
  width <- max(36, 8 * log(n + 1))
  obj <- function(z) {
    if (!is.null(cached_par) && identical(z, cached_par)) {
      return(cached_evaluation)
    }
    if (proc.time()[3] >= deadline) stop("time_budget_reached")
    z0 <- z / scale
    ev <- objective_full(z0, prep)
    evaluations <<- evaluations + 1L
    if (!is.finite(ev$value) || any(!is.finite(ev$gradient))) stop("nonfinite_objective")
    ev$gradient <- ev$gradient / scale
    cached_par <<- z
    cached_evaluation <<- ev
    worst <- ev$residuals$worst
    feasible <- is.finite(z0[1]) && abs(z0[1]) < theta_limit
    if (feasible && ev$value < best_value) {
      best_par <<- z
      best_value <<- ev$value
      best_residual <<- worst
      progress[[length(progress) + 1L]] <<- c(
        evaluation = evaluations, seconds = proc.time()[3] - tic,
        objective = ev$value, residual = worst
      )
    }
    # A trial point may meet the certificate before the optimizer's own tighter stop.
    # Preserve it explicitly even if a later line-search return is interrupted.
    if (feasible && worst <= target && ev$value <= refs$best$objective + refs$tolerance) {
      accepted_par <<- z
      stop("checked_stationarity_target_met")
    }
    ev
  }
  for (expansion in 0:3) {
    if (proc.time()[3] >= deadline) {
      status <- "time_budget_reached"
      break
    }
    lo <- c(-theta_limit, rep(-width, length(par) - 1)) * scale
    hi <- c(theta_limit, rep(width, length(par) - 1)) * scale
    opt <- tryCatch(stats::optim(best_par, function(z) obj(z)$value, function(z) obj(z)$gradient,
      method = "L-BFGS-B", lower = lo, upper = hi,
      control = list(maxit = 2000, factr = 0, pgtol = 0, lmm = 15)
    ), error = function(e) e)
    if (inherits(opt, "error")) {
      status <- conditionMessage(opt)
      break
    }
    status <- if (abs(opt$par[1L]) >= theta_limit) {
      "parameter_boundary"
    } else {
      paste0("optimizer_return_", opt$convergence)
    }
    if (!any(abs(best_par[-1] / scale[-1]) >= width - 1e-5)) break
    width <- 2 * width
  }
  final_scaled <- if (is.null(accepted_par)) best_par else accepted_par
  hazard_par <- to_hazard(final_scaled / scale)
  polishing <- NULL
  if (is.null(accepted_par) &&
    proc.time()[3] < deadline && best_residual < 1e-3) {
    polish <- if (prep$family == "frank") sr_frank_polish else sr_late_polish
    polishing <- tryCatch(polish(prep, hazard_par, deadline, target, theta_limit, objective_full),
      error = function(e) list(par = hazard_par, status = conditionMessage(e), history = list(), evaluations = 0L)
    )
    hazard_par <- polishing$par
  }
  # Recompute both likelihood and stationarity in hazard coordinates.
  certificate <- bs_certificate(hazard_par, prep, refs, theta_limit)
  pass <- isTRUE(certificate$accepted) && certificate$residuals$worst <= target
  list(
    par = if (pass) hazard_par else NULL, last_candidate = hazard_par, certificate = certificate,
    status = if (pass) "accepted_checked_fit" else "unresolved", optimizer_status = status,
    evaluations = evaluations, progress = progress,
    retained_objective = best_value, retained_residual = best_residual,
    late_polish = polishing,
    elapsed_seconds = proc.time()[3] - tic, global_optimality_certified = FALSE
  )
}

sr_late_polish <- function(prep, par, deadline, target, theta_limit,
                           objective_full = sr_native_objective, maxsteps = 3L) {
  # Fix one log mass per axis to remove the two additive null directions.
  # Finite-difference Newton steps are accepted only when stationarity improves.
  n <- prep$nr
  px <- rowSums(prep$counts) / prep$n
  py <- rev(colSums(prep$counts)) / prep$n
  reference_x <- which.max(px)
  reference_y <- which.max(py)
  z0 <- bs_full_pack(par, prep)
  z0[2:(n + 1)] <- z0[2:(n + 1)] - z0[1 + reference_x]
  z0[(n + 2):(2 * n + 1)] <- z0[(n + 2):(2 * n + 1)] - z0[n + 1 + reference_y]
  idx <- c(1, 1 + setdiff(1:n, reference_x), n + 1 + setdiff(1:n, reference_y))
  scale <- c(1, sqrt(px[-reference_x]), sqrt(py[-reference_y]))
  x <- z0[idx] * scale
  evaluations <- 0L
  fun <- function(xx) {
    if (proc.time()[3] >= deadline) stop("late_polish_deadline")
    zz <- z0
    zz[idx] <- xx / scale
    ans <- objective_full(zz, prep)
    ans$g <- ans$gradient[idx] / scale
    evaluations <<- evaluations + 1L
    ans
  }
  current <- fun(x)
  history <- list()
  status <- "polish_step_limit"
  for (iter in seq_len(maxsteps)) {
    if (current$residuals$worst <= target) {
      status <- "polish_target_met"
      break
    }
    result <- tryCatch(
      {
        p <- length(x)
        H <- matrix(NA_real_, p, p)
        for (j in seq_len(p)) {
          h <- 1e-4 * max(1, abs(x[j]))
          xp <- xm <- x
          if (j == 1L && abs(x[j]) + h >= theta_limit) {
            # Keep the finite-difference evaluation inside the copula domain.
            xp[j] <- x[j] - sign(x[j]) * h
            H[, j] <- (fun(xp)$g - current$g) / (xp[j] - x[j])
          } else {
            xp[j] <- xp[j] + h
            xm[j] <- xm[j] - h
            H[, j] <- (fun(xp)$g - fun(xm)$g) / (2 * h)
          }
        }
        H <- (H + t(H)) / 2
        R <- chol(H)
        step <- backsolve(R, forwardsolve(t(R), current$g))
        accepted <- FALSE
        trial <- NULL
        for (halvings in 0:15) {
          xx <- x - step / 2^halvings
          if (abs(xx[1]) >= theta_limit) next
          trial <- fun(xx)
          if (trial$value <= current$value + 1e-12 && trial$residuals$worst < current$residuals$worst) {
            accepted <- TRUE
            break
          }
        }
        list(accepted = accepted, trial = trial, x = xx, step_fraction = 2^-halvings)
      },
      error = function(e) e
    )
    if (inherits(result, "error")) {
      status <- conditionMessage(result)
      break
    }
    if (!result$accepted) {
      status <- "polish_no_safe_improvement"
      break
    }
    history[[length(history) + 1]] <- c(
      before = current$residuals$worst,
      after = result$trial$residuals$worst, step_fraction = result$step_fraction
    )
    current <- result$trial
    x <- result$x
  }
  if (current$residuals$worst <= target) status <- "polish_target_met"
  list(par = current$par, status = status, history = history, evaluations = evaluations)
}
