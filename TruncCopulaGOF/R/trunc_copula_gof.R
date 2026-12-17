# For each candidate, estimate both margins and its copula parameter once.
trunc_copula_gof <- function(x, y, B = 999L, seed = NULL, family = "frank",
                             t_df = NULL, orientation = "survival") {
    valid_margin <- function(z) is.numeric(z) && is.null(dim(z))
    if (!valid_margin(x) || !valid_margin(y))
        stop("Supply entry times (x) and event times (y) as numeric vectors.", call. = FALSE)
    if (length(x) != length(y))
        stop("x and y must contain the same number of subjects.", call. = FALSE)
    if (length(x) < 3L)
        stop("At least three observed pairs are required.", call. = FALSE)
    if (as.double(length(x))^2 > .Machine$integer.max)
        stop("The observed threshold grid exceeds the supported matrix index range.", call. = FALSE)
    invalid <- match(TRUE, !is.finite(x) | !is.finite(y), nomatch = 0L)
    if (invalid)
        stop("Both times must be finite. Check subject ", invalid, ".", call. = FALSE)
    invalid <- match(TRUE, x >= y, nomatch = 0L)
    if (invalid)
        stop("Entry must precede the event (x < y). Check subject ", invalid, ".", call. = FALSE)
    for (margin in c("x", "y")) {
        duplicate <- anyDuplicated(if (margin == "x") x else y)
        if (duplicate)
            stop("The continuous-data test requires distinct times within each margin. ",
                 "Repeated ", margin, " at subject ", duplicate, ".", call. = FALSE)
    }
    valid_integer <- function(z) {
        is.numeric(z) && length(z) == 1L && is.null(dim(z)) &&
            is.finite(z) && z == trunc(z) && abs(z) <= .Machine$integer.max
    }
    if (!valid_integer(B) || B < 1)
        stop("B must be a positive integer.", call. = FALSE)
    if (!is.null(seed) && !valid_integer(seed))
        stop("seed must be NULL or a single integer.", call. = FALSE)
    if (!is.character(orientation) || length(orientation) != 1L ||
        !is.null(dim(orientation)) || is.na(orientation) ||
        !tolower(orientation) %in% c("survival", "cdf"))
        stop('orientation must be either "survival" or "cdf".', call. = FALSE)
    orientation <- unname(tolower(orientation))
    choices <- c("frank", "fgm", "plackett", "gumbel", "clayton", "gaussian", "t")
    if (!is.character(family) || !length(family) || !is.null(dim(family)) ||
        anyNA(family) || !all(tolower(family) %in% choices))
        stop("Choose candidate names from ", paste(choices, collapse = ", "), ".", call. = FALSE)
    family <- unname(tolower(family))
    if (anyDuplicated(family))
        stop("Each candidate family must appear only once.", call. = FALSE)
    if (!is.null(t_df) && (!is.numeric(t_df) || !is.null(dim(t_df)) ||
        length(t_df) != 1L || !is.finite(t_df) || t_df <= 0))
        stop("t_df must be NULL or one finite positive number.", call. = FALSE)

    B <- as.integer(B)
    data_name <- paste(deparse1(substitute(x)), "and", deparse1(substitute(y)))
    prep <- ch_prepare(data.frame(x = x, y = y), family = family[1L])
    prep$orientation <- orientation
    run <- function(candidate) {
        prep$family <- candidate
        test_one_family(prep, B, seed, data_name, t_df)
    }
    if (length(family) == 1L) return(run(family))
    results <- lapply(family, function(candidate) tryCatch(run(candidate), error = identity))
    structure(results, names = family, class = c("trunc_copula_gof_list", "list"))
}

print.trunc_copula_gof_list <- function(x, ...) {
    completed <- vapply(x, inherits, logical(1), "htest")
    values <- data.frame(Family = names(x), Ranks = "", Tau.XY = "", CvM = rep("", length(x)),
                         p.value = rep("", length(x)), Details = rep("", length(x)))
    for (i in seq_along(x)) {
        fit <- x[[i]]
        if (!completed[i]) {
            values$Details[i] <- paste("Unavailable:", conditionMessage(fit))
            next
        }
        values$Ranks[i] <- fit$orientation
        values$Tau.XY[i] <- formatC(fit$tau, digits = 4, format = "f")
        values$CvM[i] <- formatC(fit$statistic, digits = 5, format = "g", flag = "#")
        values$p.value[i] <- format.pval(fit$p.value, digits = 4)
        if (inherits(fit, "trunc_midpoint_htest")) {
            values$Details[i] <- if (isTRUE(fit$diagnostics$integration_resolved))
                "Experimental midpoint fit" else "Experimental midpoint fit (integration unresolved)"
        }
    }
    cat("Copula goodness-of-fit tests under dependent left truncation\n\n")
    print(values, row.names = FALSE, right = FALSE)
    invisible(x)
}

test_one_family <- function(prep, B, seed, data_name, t_df = NULL) {
    spec <- switch(prep$family,
        frank = list(label = "Frank", parameter = "Frank theta", limit = 20),
        fgm = list(label = "FGM", parameter = "FGM theta", limit = 1 - 1e-8),
        plackett = list(label = "Plackett", parameter = "Plackett log odds ratio", limit = 5),
        clayton = list(label = "Clayton", parameter = "Clayton theta", lower = 0, upper = 10),
        gumbel = list(label = "Gumbel", parameter = "Gumbel theta", lower = 1, upper = 8),
        gaussian = list(label = "Gaussian", parameter = "rho", lower = -.98, upper = .98),
        t = list(label = "Student t", parameter = "rho", lower = -.98, upper = .98))
    midpoint <- !is.null(spec$lower)
    if (midpoint) {
        fit <- midpoint_fit(prep, spec, t_df)
        theta <- fit$theta
        residual <- fit$score_residual
    } else {
        fit <- checked_copula_fit(prep, spec)
        theta <- fit$par[1L]
        residual <- fit$certificate$residuals$worst
    }
    setup <- tryCatch(
        complete_fitted_projection(prep, fit),
        error = function(e) stop("Multiplier projection failed: ", conditionMessage(e),
                                 call. = FALSE)
    )
    draws <- multiplier_energies(setup$kernel, B, seed)
    setup$diagnostics$multiplier <- "normalized exponential"
    setup$diagnostics$bootstrap_refits <- 0L
    setup$diagnostics$score_residual <- unname(residual)
    if (!midpoint)
        setup$diagnostics <- c(setup$diagnostics, fit$reference_diagnostics)
    if (prep$family == "frank") {
        correction <- fit$late_polish
        setup$diagnostics$frank_correction <- !is.null(correction)
        setup$diagnostics$correction_evaluations <-
            if (is.null(correction)) 0L else correction$evaluations
    }
    if (midpoint) {
        check <- midpoint_sensitivity(prep, fit)
        setup$diagnostics <- c(setup$diagnostics, check)
    }
    # Reversing the event rank changes only the parameter sign in the
    # reflection-closed families. Their fitted probabilities and score
    # spaces are identical in both coordinates, including for estimated df.
    orientation <- if (is.null(prep$orientation)) "survival" else prep$orientation
    if (orientation == "cdf" && !reflect_grid(prep)) theta <- -theta
    setup$diagnostics$rank_rule <- if (midpoint) "midpoint" else "hazard"
    estimate <- stats::setNames(unname(theta), spec$parameter)
    if (prep$family == "t") {
        setup$diagnostics$t_df <- unname(fit$df)
        setup$diagnostics$df_estimated <- is.null(t_df)
        if (is.null(t_df)) estimate <- c(estimate, df = unname(fit$df))
        else spec$label <- paste0("Student t (df = ", format(t_df), ")")
    }

    structure(list(
        statistic = c(CvM = unname(setup$statistic)),
        parameter = c(B = B),
        p.value = (1 + sum(draws >= setup$statistic)) / (B + 1),
        estimate = estimate,
        orientation = orientation,
        tau = population_tau(prep$family, theta, orientation),
        margins = setup$margins,
        observation_probability = setup$observation_probability,
        method = paste(spec$label, if (orientation == "cdf") "(CDF ranks)" else "(survival ranks)",
                       "copula goodness-of-fit test with dependent truncation",
                       "(complete-score exponential multiplier)"),
        data.name = data_name,
        n = prep$n, B = B, replicates = draws, diagnostics = setup$diagnostics,
        family = prep$family
    ), class = if (midpoint) c("trunc_midpoint_htest", "htest") else "htest")
}

print.trunc_midpoint_htest <- function(x, ...) {
    NextMethod("print")
    d <- x$diagnostics
    if (isTRUE(d$integration_resolved)) {
        cat("Fixed-fit cell integration gives CvM", format(signif(d$integrated_CvM, 5)),
            "and maximum CDF difference", format(signif(d$max_cdf_difference, 4)), "\n")
    } else cat("Fixed-fit cell integration could not verify the midpoint approximation.\n")
    cat("The reported p-value uses the experimental midpoint fit.\n")
    invisible(x)
}

checked_copula_fit <- function(prep, spec) {
    score_tolerance <- min(1e-6, 1 / prep$n)
    prefix <- paste("Original", spec$label, "fit failed")
    report_error <- function(e)
        stop(prefix, ": ", conditionMessage(e), call. = FALSE)
    refs <- tryCatch(bs_references(prep, theta_limit = spec$limit), error = report_error)
    fallback <- prep$family == "frank" && !isTRUE(refs$pilot_ok) &&
        identical(refs$pilot_status, "One or more natural overhang anchors are empty")
    if (fallback)
        refs$best <- bs_fixed_margin_reference(prep, refs$independence, spec$limit)
    if (is.null(refs$independence) || (!fallback &&
        (!isTRUE(refs$pilot_ok) || is.null(refs$pilot_benchmark))))
        stop(prefix, ": ", refs$pilot_status,
             call. = FALSE)
    fit <- tryCatch(
        sr_fit(prep, refs = refs, seconds = 12, theta_limit = spec$limit,
               target = score_tolerance, objective_full = sr_native_objective),
        error = report_error
    )
    cert <- fit$certificate
    if (is.null(fit$par) && identical(fit$optimizer_status, "parameter_boundary"))
        stop(prefix, ": the copula parameter reached the fitting boundary; ",
             "regular calibration requires an interior estimate.", call. = FALSE)
    if (is.null(fit$par) || !isTRUE(cert$accepted) ||
        (!fallback && !isTRUE(cert$pilot_available)) ||
        !isTRUE(cert$theta_interior) || !isTRUE(cert$residuals$worst <= score_tolerance) ||
        !isTRUE(cert$objective_excess <= refs$tolerance))
    {
        detail <- if (!is.null(fit$late_polish)) fit$late_polish$status else fit$optimizer_status
        stop(prefix, " to yield an interior estimate meeting the likelihood and score checks.",
             if (length(detail)) paste0(" Solver status: ", detail, "."),
             call. = FALSE)
    }
    if (fallback) {
        if (abs(fit$par[1L]) + .Machine$double.eps^(1/3) >= spec$limit)
            stop(prefix, ": alternate estimate is numerically on the boundary.", call. = FALSE)
        info <- tryCatch(fr_obs_information(fit$par, prep), error = report_error)
        fit$reference_diagnostics <- list(alternate_reference = TRUE,
            direct_pilot_available = FALSE, observed_information = info,
            reference_objectives = c(independence = refs$independence$objective,
                                     fixed_margins = refs$best$objective),
            objective_excess = cert$objective_excess)
    } else if (!is.null(refs$pilot_arithmetic)) {
        fit$reference_diagnostics <- list(pilot_arithmetic = refs$pilot_arithmetic)
    }
    fit
}

multiplier_energies <- function(kernel, B, seed) {
    n <- nrow(kernel)
    if (!is.null(seed)) {
        had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        if (had_seed) saved_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        on.exit({
            if (had_seed) assign(".Random.seed", saved_seed, envir = .GlobalEnv)
            else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
                rm(list = ".Random.seed", envir = .GlobalEnv)
        })
        set.seed(seed)
    }
    # Each column supplies the weights of one subject across all draws.
    weights <- matrix(stats::rexp(as.double(B) * n), nrow = B, ncol = n)
    draws <- numeric(B)
    # Apply the dense kernel in blocks to limit additional B by n work arrays.
    batch_size <- max(1, min(B, floor(1e6 / n)))
    for (first in seq(1, B, by = batch_size)) {
        rows <- seq.int(first, min(B, first + batch_size - 1))
        w <- weights[rows, , drop = FALSE]
        xi <- w / rowMeans(w) - 1
        energy <- rowSums((xi %*% kernel) * xi) / n
        if (any(!is.finite(energy)) || any(energy < -1e-11 * pmax(1, rowMeans(xi^2))))
            stop("Numerically invalid multiplier energy.", call. = FALSE)
        draws[rows] <- pmax(energy, 0)
    }
    draws
}
