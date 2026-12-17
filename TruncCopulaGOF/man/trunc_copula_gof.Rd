\name{trunc_copula_gof}
\alias{trunc_copula_gof}
\title{Test a Copula under Left Truncation}
\description{
Fits the chosen copula and both margins to the observed time pairs.
A Cram\enc{é}{e}r--von Mises (CvM) statistic measures the discrepancy between
the observed and fitted distributions after truncation. The p-value
comes from a complete-score multiplier that reuses the fitted model.
}
\usage{
trunc_copula_gof(x, y, B = 999L, seed = NULL, family = "frank",
                 t_df = NULL, orientation = "survival")
}
\arguments{
  \item{x}{Numeric vector of finite entry times, one per independent subject.}
  \item{y}{Numeric vector of finite, uncensored event times, paired with
    \code{x} in the same units and order. Each pair must satisfy
    \code{x < y}. Supply at least three pairs with distinct values within
    each margin.}
  \item{B}{Positive integer number of multiplier draws. The default
    999 gives p-values in increments of 0.001.}
  \item{seed}{Optional integer seed for the multiplier weights. An
    explicit seed preserves the caller's random-number state. With
    \code{NULL} draws use the current R random stream.}
  \item{family}{One family name or a character vector of distinct names.
    Choices are \code{"frank"} (default), \code{"fgm"}, \code{"plackett"},
    \code{"clayton"}, \code{"gumbel"}, \code{"gaussian"} and \code{"t"}.
    Names are case insensitive. An explicit seed gives each candidate
    the same multiplier weights.}
  \item{t_df}{Degrees of freedom for the Student t copula. A finite
    positive value fixes this parameter. With \code{NULL}, the fit
    estimates both correlation and degrees of freedom.}
  \item{orientation}{One event rank convention for all requested
    families. Use \code{"survival"} (default) for \eqn{1-F_Y(Y)}
    or \code{"cdf"} for \eqn{F_Y(Y)}. The entry rank is \eqn{F_X(X)}
    in both cases.}
}
\details{
Supply the original measurements. The observation rule \eqn{X<Y}
applies in either orientation. Ties within either margin stop the test,
and the function never jitters observations. If rounding creates ties,
compare plausible orderings only as a sensitivity analysis, preserving
the ordering of distinct values across both margins.

The null specifies a population copula while leaving both marginal
distributions unspecified. A small p-value indicates that the fitted
model poorly describes the observed pairs. For Clayton and Gumbel,
changing the event rank changes the hypothesis. See
\code{\link{copula_families}} for the interpretation and fitting checks.

Let \eqn{H_n} be the empirical joint CDF of the retained pairs and
\eqn{\widehat H}{Hhat} the corresponding CDF under the fitted model.
The test statistic is
\deqn{T_n=n\int(H_n-\widehat H)^2\,\mathrm{d}(H_{nX}\otimes H_{nY}).}{
T_n = n * mean((H_empirical - H_fitted)^2).}
The mean is taken over all combinations of observed entry and event
thresholds. Each candidate requires one fit, which all multiplier
draws reuse.
}
\section{Multiplier calibration}{
The fitted score includes the free copula parameters and the
\eqn{n-1} marginal mass coordinates on each axis. Write \eqn{S} for the scores centered
under the fitted distribution, \eqn{\widehat I}{Ihat} for their fitted
covariance and \eqn{d_z}{d_z} for their fitted covariance with the
indicator of the lower rectangle at threshold \eqn{z}. Subject
\eqn{i} contributes
\deqn{\psi_i(z)=1\{O_i\le z\}-H_n(z)-d_z^\top\widehat I^{-1}\{S(O_i)-\bar S\}.}{
psi_i(z) = 1(O_i <= z) - H_n(z) - d_z' Ihat^(-1) (S(O_i) - mean(S)).}
Here \eqn{\bar S} is the empirical mean of the observed scores.
The information matrix is computed once on admissible fitted cells.

Draw \eqn{b} assigns weights \eqn{\xi_{bi}=E_{bi}/\bar E_b-1}{xi_bi =
E_bi / mean(E_b) - 1} from independent unit-mean exponential variables.
The simulated statistic \eqn{T_b^*} averages the square of
\eqn{n^{-1/2}\sum_i\xi_{bi}\psi_i(z)} over the same threshold grid.
The reported p-value is
\deqn{p=\{1+\sum_{b=1}^B1(T_b^*\ge T_n)\}/(B+1).}{
p = (1 + sum(replicates >= statistic)) / (B + 1).}
}
\value{
For a single candidate, an \code{"htest"} object. Its components include
\describe{
  \item{\code{statistic}, \code{p.value}}{Observed CvM and upper-tail
    multiplier p-value.}
  \item{\code{family}, \code{orientation}}{Candidate name and event
    rank convention.}
  \item{\code{estimate}}{Named parameter estimates in the chosen
    orientation, including estimated Student t degrees of freedom
    when \code{t_df = NULL}.}
  \item{\code{tau}}{Fitted population Kendall's tau for increasing
    \eqn{X} and \eqn{Y} in either orientation. With survival ranks,
    its sign is the reverse of Kendall's tau for the copula ranks.}
  \item{\code{margins}}{A list with data frames \code{x} and \code{y},
    each sorted by increasing \code{time}. The fitted population
    distribution gives \code{mass}, \code{cdf} and \code{survival}
    (one minus the CDF). The fitted distribution conditional on
    \eqn{X<Y} gives \code{observed_mass} and \code{observed_cdf}.}
  \item{\code{observation_probability}}{Model-based approximation to
    the population probability of \eqn{X<Y}. It divides the sum of
    unnormalized fitted grid weights over admissible pairs by the
    sum over all pairs, including excluded pairs.}
  \item{\code{n}, \code{B}, \code{replicates}}{Number of retained
    subjects, number of draws and vector of simulated statistics.}
  \item{\code{parameter}, \code{method}, \code{data.name}}{Named draw
    count and labels used when printing the test.}
  \item{\code{diagnostics}}{Fit, projection and numerical checks
    described below.}
}
A single failed fit raises an error. For several candidates, the return
value is a named list in the requested order. Each entry is a test
result or an \code{error} condition with the reason for failure.
Each p-value tests the family named in that entry.
}
\section{Diagnostics}{
\code{rank_rule} gives the numerical rule for evaluating the copula
density (\code{"hazard"} or \code{"midpoint"}).
\code{score_rank} is the number of complete-score coordinates, and
\code{association_dimension} counts free copula parameters.
\code{score_residual} describes stationarity of the original fit.
\code{gram_condition} and \code{min_scaled_eigen} describe conditioning
of its scaled information matrix. \code{solve_residual},
\code{centering_error} and \code{kernel_center_error} measure numerical
errors in constructing the projection. \code{bootstrap_refits} is zero.

For Frank, \code{frank_correction} records whether the optimizer
used a matrix-free Newton step to refine the original fit.
\code{correction_evaluations} counts additional objective evaluations
during this refinement. A value of zero means no refinement was needed.
The same likelihood and score checks apply in either case.

\code{max_x_mass} and \code{max_y_mass} give the largest normalized
fitted latent marginal probabilities for entry and event, respectively.
A large value shows how much fitted probability is concentrated on one
support point. These are descriptive measures. For Student t,
\code{t_df} gives the fitted or supplied degrees of freedom and
\code{df_estimated} indicates which was used.

For a midpoint fit, inspect \code{integration_resolved} first.
When it is \code{TRUE}, \code{integrated_CvM} is the CvM obtained by
integrating cells at the same fit, and \code{max_cdf_difference} is the
largest absolute change in the fitted CDF. If it is \code{FALSE},
\code{integration_detail} gives the reason. See
\code{\link{copula_families}} for interpretation.
}
\seealso{\code{\link{example_pairs}}, \code{\link{copula_families}},
\code{\link{trunc_copula_local_power}}}
\examples{
fit <- with(example_pairs,
    trunc_copula_gof(x, y, family = "frank", B = 999L, seed = 42L))
fit
fit$tau
fit$observation_probability

# Compare the fitted event CDF before and after truncation.
head(fit$margins$y[c("time", "cdf", "observed_cdf")])

# Specify both candidates on increasing distribution ranks.
fits <- with(example_pairs,
    trunc_copula_gof(x, y, family = c("frank", "gaussian"),
                     orientation = "cdf", B = 99L, seed = 42L))
fits$gaussian
}
\keyword{htest}
