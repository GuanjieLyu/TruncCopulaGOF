library(TruncCopulaGOF)

# Pooled ranks retain the full observation triangle and all empirical thresholds.
x <- c(30, 20, 44, 5, 2, 31, 35, 6, 10, 3, 1, 29, 16, 13, 14, 4,
       12, 18, 7, 8, 19, 49, 37, 36, 11, 22, 26, 25, 17, 9, 34, 27)
y <- c(55, 59, 48, 56, 63, 47, 41, 23, 21, 40, 38, 62, 54, 33, 46, 57,
       64, 42, 58, 32, 53, 61, 45, 43, 15, 60, 28, 51, 50, 24, 52, 39)
families <- c("plackett", "fgm", "frank")
set.seed(19811)
prior_seed <- .Random.seed
fits <- trunc_copula_gof(x, y, 19L, 8711L, family = families)
stopifnot(identical(names(fits), families), identical(prior_seed, .Random.seed),
          all(vapply(fits, inherits, logical(1), "htest")))
statistics <- vapply(fits, function(fit) unname(fit$statistic), numeric(1))
mass_range <- function(fit) {
    probabilities <- unlist(fit$diagnostics[c("max_x_mass", "max_y_mass")], use.names = FALSE)
    length(probabilities) == 2L && all(probabilities >= 1 / fit$n & probabilities < 1)
}
stopifnot(all(vapply(fits, mass_range, logical(1))))
mixed <- fits
mixed$fgm <- simpleError("Example of an unavailable fit")
printed <- capture.output(print(mixed))
stopifnot(inherits(fits, "trunc_copula_gof_list"),
          all(vapply(families, function(id) any(grepl(id, printed, fixed = TRUE)), logical(1))),
          any(grepl("Example of an unavailable fit", printed, fixed = TRUE)))
p_values <- vapply(fits, function(fit) fit$p.value, numeric(1))
stopifnot(max(abs(statistics - c(0.02043189, 0.01966761, 0.02018691))) < 3e-7,
          all(p_values == c(0.05, 0.20, 0.05)),
          all(vapply(fits, function(z) z$diagnostics$score_rank == 2L*length(x)-1L, logical(1))))
for (family in families) {
    one <- trunc_copula_gof(x, y, 19L, 8711L, family = family)
    stopifnot(one$family == family, fits[[family]]$family == family,
              isTRUE(all.equal(one$replicates, fits[[family]]$replicates,
                               tolerance = 1e-10)))
}
stopifnot(inherits(try(trunc_copula_gof(x, y, 1L, family = "misspelled"),
                       silent = TRUE), "try-error"),
          inherits(try(trunc_copula_gof(x, y, 1L, family = c("fgm", "FGM")),
                       silent = TRUE), "try-error"))
