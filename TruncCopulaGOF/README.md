# TruncCopulaGOF

When entry must precede an event, the observation rule can induce association even if the two times are independent in the population. `trunc_copula_gof()` tests a proposed population copula while accounting for this selection and estimating both margins without specifying their shapes.

## Installation

From the package source directory, run `R CMD INSTALL .` with R and a compatible C compiler. To install a downloaded archive from R, choose the command for your file.

```r
# Source archive (.tar.gz), with a C toolchain
install.packages(file.choose(), repos = NULL, type = "source")

# Windows binary (.zip), with a compatible R installation
install.packages(file.choose(), repos = NULL, type = "win.binary")
```

## Test a copula

```r
library(TruncCopulaGOF)

fit <- with(example_pairs,
    trunc_copula_gof(x, y, family = "frank", B = 999L, seed = 42L))
fit
```

For the 80 simulated subjects in `example_pairs`, the observed Cramér–von Mises (CvM) statistic is about 0.0135. With R's default random-number generator and the seed above, the multiplier p-value is 0.673. This sample gives little evidence against the Frank model. Use `fit$statistic`, `fit$p.value` and `fit$estimate` to extract results.

### Choose the rank convention

Supply the original entry time `x` and uncensored event time `y` in the same units, with `x < y` for each subject. Use distinct measurements within each margin. The function stops on ties and never adds random jitter. If rounding produces ties, comparing plausible orderings can serve as a sensitivity analysis.

The entry rank increases with `x`. Choose the event rank before fitting. One setting applies to every family in a call.

| Setting | Higher event rank means | Clayton lower-tail dependence links |
| --- | --- | --- |
| `orientation = "survival"` (default) | Earlier event | Small entry times and large event times |
| `orientation = "cdf"` | Later event | Small entry times and small event times |

For Clayton and Gumbel this choice changes the hypothesis. The brake-pad and gamma-ray burst applications use `orientation = "cdf"` for Clayton and the default for the other candidates. For Frank, FGM, Plackett, Gaussian and Student t, reflecting the event rank reverses the sign of the association parameter while preserving the model.

### Interpret the results

`fit$estimate` uses the chosen rank convention. `fit$tau` always gives fitted population Kendall's tau for increasing `x` and `y`. A positive value means that later entry tends to accompany later events before truncation.

```r
fit$tau
fit$observation_probability
head(fit$margins$y[c("time", "cdf", "observed_cdf")])
```

At each event time, `cdf` gives the fitted fraction of the population that has experienced the event by then. The corresponding fraction among subjects who meet the entry rule is `observed_cdf`. Both are model predictions. The approximate probability of observation also depends on the fitted model, including its behavior in the excluded region.

The CvM statistic measures disagreement between the empirical and fitted distributions of the recorded pairs. A small p-value gives evidence against the chosen model. Models that predict the same distribution among observed subjects cannot be distinguished with these data.

The complete-score multiplier accounts for estimating the copula parameters and both margins. All `B` draws reuse one fit per candidate. At `B = 999`, p-values are multiples of 0.001. Use `seed` to reproduce the simulated weights.

### Choose a candidate

The accepted names are `"frank"` (default), `"fgm"`, `"plackett"`, `"clayton"`, `"gumbel"`, `"gaussian"` and `"t"`. For Student t, supply `t_df` to fix the degrees of freedom, or omit it to estimate them along with correlation.

```r
fits <- with(example_pairs,
    trunc_copula_gof(x, y, family = c("frank", "gaussian", "t"),
                     t_df = 4, B = 99L, seed = 42L))
fits$gaussian
```

Each p-value addresses its own candidate family. When testing several families, inspect the named list for failed fits and use `conditionMessage()` on the corresponding entry to read the reason. If a single requested candidate fails, the function raises the error directly.

### Check the fit

Calibration is pointwise and requires identification, adequate overlap, control of the density near the rank endpoints and an accurate fit and score calculation. Numerical checks alone cannot establish these conditions or guarantee a global maximum.

Inspect `fit$diagnostics$rank_rule` for the numerical rule used to evaluate the copula density. Clayton, Gumbel, Gaussian and Student t use an experimental midpoint likelihood. Their printed results compare the midpoint CvM with the CvM obtained by integrating cell probabilities at the same estimates. A large difference indicates sensitivity to this approximation. See `?copula_families` for parameter ranges and `?trunc_copula_gof` for diagnostics.

## Calculate directional local power

For a specified retained null law and local alternative, `trunc_copula_local_power()` evaluates the limiting rejection probability from a supplied covariance spectrum and projected drift. In this example the limiting statistic has distribution `(Z + h / 2)^2`, where `Z` is standard normal.

```r
spectrum <- data.frame(eigenvalue = 1, drift_squared = 0.25)
trunc_copula_local_power(c(0, 1, 2), spectrum, B = Inf)
```

The three rejection probabilities are approximately 0.050, 0.079 and 0.170. See `?trunc_copula_local_power` for the population quantities required for a copula application.

## License

MIT © 2026 Guanjie Lyu. [License terms](https://opensource.org/license/mit)
