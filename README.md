# TruncCopulaGOF

**Goodness-of-fit tests for copulas under dependent left truncation**

[Reference manual (PDF)](docs/TruncCopulaGOF_0.7.0-manual.pdf) · [R source package](https://raw.githubusercontent.com/GuanjieLyu/TruncCopulaGOF/main/TruncCopulaGOF_0.7.0.tar.gz) · [Windows binary](https://raw.githubusercontent.com/GuanjieLyu/TruncCopulaGOF/main/TruncCopulaGOF_0.7.0.zip) · [MIT license](TruncCopulaGOF/LICENSE.md)

When a study records subjects only if entry precedes the event, the observed association can differ from the association in the population. `TruncCopulaGOF` tests a proposed population copula while accounting for this selection and estimating both marginal distributions nonparametrically.

The Cramér–von Mises statistic compares the empirical distribution of the recorded pairs with the distribution predicted under the same observation rule. A complete-score multiplier bootstrap accounts for estimation of the copula parameters and both margins. All bootstrap draws reuse a single fit per candidate.

## Installation

To install from GitHub, use R 4.0 or later. The package contains C code, so building from source requires a C compiler. On Windows, use the [Rtools version for your R installation](https://cran.r-project.org/bin/windows/Rtools/).

```r
if (!requireNamespace("remotes", quietly = TRUE)) {
    install.packages("remotes")
}

remotes::install_github(
    "GuanjieLyu/TruncCopulaGOF",
    subdir = "TruncCopulaGOF"
)
```

For 64-bit Windows with R 4.5.x, you can skip compilation by downloading the [Windows binary](https://raw.githubusercontent.com/GuanjieLyu/TruncCopulaGOF/main/TruncCopulaGOF_0.7.0.zip) and selecting the ZIP file when prompted.

```r
install.packages(file.choose(), repos = NULL, type = "win.binary")
```

## Test a Frank copula

The included `example_pairs` dataset contains entry times `x` and uncensored event times `y` for 80 simulated subjects observed under left truncation.

```r
library(TruncCopulaGOF)

fit <- with(example_pairs, trunc_copula_gof(
    x, y, family = "frank", B = 999L, seed = 42L
))

fit
fit$tau
```

With R's default random-number generator, this example gives a CvM statistic of **0.013485** and a **p-value of 0.673**. The data provide little evidence against the Frank family. The fitted value of Kendall’s tau for the population is **−0.213**, indicating that later entry tends to accompany earlier events before truncation.

## Use your own data

Supply one pair per independent subject in the same time units, with `x < y` for every pair. The test assumes continuous, uncensored measurements and requires distinct values within each margin.

Choose the copula family and the event rank convention before fitting. The entry rank always increases with entry time.

| Argument | Interpretation |
| --- | --- |
| `orientation = "survival"` (default) | Earlier events have higher ranks. |
| `orientation = "cdf"` | Later events have higher ranks. |

For Clayton and Gumbel, the choice of event rank changes the hypothesis. For example, use `orientation = "cdf"` for a Clayton copula linking small entry times with small event times. In either convention, `fit$tau` refers to the original entry and event times.

The supported families are `"frank"`, `"fgm"`, `"plackett"`, `"clayton"`, `"gumbel"`, `"gaussian"` and `"t"`. For the Student t copula, specify `t_df` to fix the degrees of freedom or omit it to estimate them. Clayton, Gumbel, Gaussian and Student t use a midpoint approximation. Check `fit$diagnostics` for sensitivity to this approximation.

## Explore the fitted distributions

```r
fit$observation_probability
head(fit$margins$y[c("time", "cdf", "observed_cdf")])
```

The fitted probability of observation is approximately **0.875** in this example. At each event time, `cdf` estimates the fraction of the population that has experienced the event, while `observed_cdf` gives the corresponding estimate among subjects who meet the entry rule. Population estimates depend on how the model describes pairs excluded by truncation.

See the [package guide](TruncCopulaGOF/README.md) for multiple candidates, numerical diagnostics and directional local power. In R, use `?trunc_copula_gof` and `?trunc_copula_local_power` for the full function documentation.

## Citation

Lyu, G. (2026). *TruncCopulaGOF* (R package, version 0.7.0). [GitHub repository](https://github.com/GuanjieLyu/TruncCopulaGOF).
