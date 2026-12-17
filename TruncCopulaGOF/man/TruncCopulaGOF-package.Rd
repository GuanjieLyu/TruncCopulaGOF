\name{TruncCopulaGOF}
\alias{TruncCopulaGOF}
\alias{TruncCopulaGOF-package}
\docType{package}
\title{Copula Fit under Dependent Left Truncation}
\description{
Assess a copula from observed entry and event times while allowing both
times to have unknown marginal distributions.
}
\details{
Start with \code{\link{trunc_copula_gof}} and the \code{\link{example_pairs}}
dataset. For each independent subject, supply the original entry and
uncensored event times with \eqn{X<Y}. By default the copula links the
entry rank \eqn{F_X(X)} to the event survival rank \eqn{1-F_Y(Y)}.
Use \code{orientation = "cdf"} for a copula on the two increasing ranks
\eqn{F_X(X)} and \eqn{F_Y(Y)}.

The Cram\enc{é}{e}r--von Mises statistic compares the observed distribution
of time pairs with the distribution predicted after truncation. The
multiplier procedure accounts for estimation of both margins and the
copula parameters using one fit per candidate. A small p-value indicates
poor fit among observed subjects. Different population models can give
the same distribution after truncation.

See \code{\link{copula_families}} for parameter ranges and numerical
approximations. The pointwise theory requires an identifiable interior
copula model, staggered supports, control of the density near the
rank endpoints and a sufficiently accurate fit and score calculation.
Offering a family in the software does not establish these conditions
for every parameter value or truncation pattern.
}
\author{Guanjie Lyu}
\references{
Lyu, G. (2026). Goodness-of-fit testing for copulas under dependent
left truncation. Manuscript.

Emura, T. and Konno, Y. (2012). A goodness-of-fit test for parametric
models based on dependently truncated data. \emph{Computational Statistics
& Data Analysis}, \bold{56}, 2237--2250. \doi{10.1016/j.csda.2011.12.022}.


Emura, T. and Wang, W. (2012). Nonparametric maximum likelihood
estimation for dependent truncation data based on copulas.
\emph{Journal of Multivariate Analysis}, \bold{110}, 171--188.
\doi{10.1016/j.jmva.2012.03.012}.
}
\seealso{\code{\link{trunc_copula_gof}}, \code{\link{copula_families}},
\code{\link{trunc_copula_local_power}}}
\keyword{package}
\keyword{htest}
