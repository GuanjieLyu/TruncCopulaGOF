library(TruncCopulaGOF)

# Perturb a fitted marginal jump so this test exercises the correction
# independently of the platform's L-BFGS-B stopping point.
ns <- asNamespace("TruncCopulaGOF")
prep <- ns$ch_prepare(example_pairs[, c("x", "y")], family = "frank")
refs <- ns$bs_references(prep, theta_limit = 20)
start <- ns$sr_fit(prep, refs = refs, theta_limit = 20)$par
stopifnot(!is.null(start))
start[2L] <- start[2L] + 1e-4
before <- ns$bs_certificate(start, prep, refs, 20)
stopifnot(before$residuals$worst > 1e-6, before$residuals$worst < 1e-3)

polish <- ns$sr_frank_polish
answer <- polish(prep, start, Inf, 1e-6, 20)
after <- ns$bs_certificate(answer$par, prep, refs, 20)
stopifnot(after$accepted, after$residuals$worst <= 1e-6,
          after$objective_excess <= before$objective_excess + 1e-12,
          answer$evaluations > 1L, length(answer$history) > 0L)

# A flat gradient gives zero directional curvature. The solver must
# preserve the starting point instead of attempting a Newton step.
flat <- ns$sr_native_objective(ns$bs_full_pack(start, prep), prep)
stalled <- polish(prep, start, Inf, 1e-6, 20,
                  objective_full = function(z, prep) flat)
stopifnot(!length(stalled$history), max(abs(stalled$par - start)) < 1e-10)

# An expired deadline must prevent even the first objective evaluation.
called <- FALSE
expired <- try(polish(prep, start, -Inf, 1e-6, 20,
                      objective_full = function(z, prep) {
                          called <<- TRUE
                          flat
                      }), silent = TRUE)
stopifnot(!called, inherits(expired, "try-error") || !length(expired$history))
