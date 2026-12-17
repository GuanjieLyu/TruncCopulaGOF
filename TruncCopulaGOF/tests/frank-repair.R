library(TruncCopulaGOF)

# Pooled physical-time ranks from two archived datasets. Both vector order and
# pooled ranks matter: the former fixes subject-to-multiplier assignments.
entry <- c(9, 94, 90, 97, 119, 3, 42, 44, 91, 4, 45, 10, 38, 33, 102, 5,
           26, 32, 6, 34, 17, 11, 16, 31, 15, 22, 82, 108, 1, 64, 58, 37,
           69, 12, 76, 56, 7, 54, 67, 43, 96, 8, 21, 23, 77, 24, 81, 55,
           83, 29, 40, 71, 78, 73, 46, 41, 70, 2, 79, 20, 61, 110, 35, 84)
event <- c(13, 122, 128, 121, 124, 106, 100, 57, 125, 25, 92, 28, 104, 50,
           109, 14, 47, 39, 88, 60, 52, 48, 51, 89, 19, 59, 115, 111, 18,
           120, 112, 68, 107, 53, 126, 103, 27, 62, 127, 80, 116, 63, 74, 49,
           93, 36, 99, 75, 101, 30, 72, 85, 113, 117, 66, 87, 98, 65, 86,
           105, 95, 118, 123, 114)
stopifnot(sum(entry <= min(event) & event > max(entry)) == 0L)
set.seed(741)
rng <- .Random.seed
both <- trunc_copula_gof(entry, event, B = 999L, seed = 61010001L,
                         family = c("frank", "plackett"))
f <- both$frank
stopifnot(identical(.Random.seed, rng), inherits(f, "htest"),
          isTRUE(f$diagnostics$alternate_reference),
          identical(f$diagnostics$direct_pilot_available, FALSE),
          f$diagnostics$observed_information[["min_scaled_eigen"]] >
              f$diagnostics$observed_information[["derivative_disagreement"]],
          abs(unname(f$statistic) - 0.00776390614984968) < 2e-8,
          abs(unname(f$estimate) - (-4.77286)) < 2e-5,
          f$p.value == .724, sum(f$replicates >= f$statistic) == 723L,
          inherits(both$plackett, "htest"), both$plackett$p.value == .716)

entry <- c(40, 39, 74, 89, 71, 7, 17, 31, 102, 94, 66, 76, 4, 46, 9, 35,
           48, 77, 6, 27, 5, 14, 58, 36, 32, 28, 16, 50, 34, 1, 19, 30,
           26, 24, 57, 25, 43, 81, 29, 18, 65, 42, 38, 23, 54, 79, 22, 56,
           8, 20, 95, 15, 64, 51, 13, 80, 2, 10, 45, 11, 12, 21, 3, 33)
event <- c(125, 73, 108, 118, 107, 67, 93, 115, 109, 117, 103, 121, 49, 114,
           63, 78, 61, 111, 83, 59, 99, 112, 123, 116, 97, 60, 87, 62, 68,
           126, 88, 47, 98, 82, 92, 124, 101, 85, 44, 90, 100, 55, 86, 105,
           106, 84, 91, 96, 122, 75, 128, 72, 104, 69, 120, 110, 113, 52,
           70, 53, 119, 127, 37, 41)
f <- trunc_copula_gof(entry, event, B = 999L, seed = 61020569L)
stopifnot(inherits(f, "htest"), identical(.Random.seed, rng),
          !isTRUE(f$diagnostics$alternate_reference),
          abs(unname(f$statistic) - 0.0134524781618939) < 2e-8,
          abs(unname(f$estimate) - .1164356) < 2e-5,
          f$p.value == .536, sum(f$replicates >= f$statistic) == 535L)
