library(TruncCopulaGOF)

# This ties an entry to another subject's event. Each margin remains tie free.
data <- example_pairs
data$x[which.min(data$x)] <- min(data$y)
stopifnot(all(data$x < data$y), any(data$x %in% data$y),
          anyDuplicated(data$x) == 0, anyDuplicated(data$y) == 0)

# The independence reference must reproduce both empirical observed margins.
prepare <- getFromNamespace("ch_prepare", "TruncCopulaGOF")
independence <- getFromNamespace("bs_independence_reference", "TruncCopulaGOF")
prep <- prepare(data, "plackett")
ref <- independence(prep)
prob <- outer(ref$r, ref$s) * outer(prep$x, prep$y, "<")
prob <- prob / sum(prob)
stopifnot(max(abs(rowSums(prob) - rowSums(prep$counts) / prep$n)) < 1e-12,
          max(abs(colSums(prob) - colSums(prep$counts) / prep$n)) < 1e-12)

result <- with(data, trunc_copula_gof(x, y, B = 9L, seed = 44871L, family = "plackett"))
stopifnot(inherits(result, "htest"), result$family == "plackett",
          abs(unname(result$statistic) - 0.01341282035) < 2e-7,
          length(result$replicates) == 9L, result$p.value == .9,
          result$diagnostics$score_rank == 2L*nrow(data)-1L,
          result$p.value == (1+sum(result$replicates >= result$statistic))/10)
