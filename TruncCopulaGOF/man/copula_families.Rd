\name{copula_families}
\alias{copula_families}
\title{Candidate Copula Families}
\description{
The \code{family} and \code{orientation} arguments of
\code{\link{trunc_copula_gof}} jointly specify the copula model.
Parameter ranges and tail dependence below refer to the selected ranks.
}
\details{
\describe{
  \item{\code{"frank"}}{Frank association parameter between -20 and 20.
    Zero gives independence. This is the default family.}
  \item{\code{"fgm"}}{Farlie--Gumbel--Morgenstern coefficient between
    -1 and 1. The numerical search stays \eqn{10^{-8}} inside these
    limits. Zero gives independence.}
  \item{\code{"plackett"}}{Log odds ratio between -5 and 5.
    Exponentiate the returned estimate for the odds ratio.
    A log odds ratio of zero gives independence.}
  \item{\code{"clayton"}}{Positive Clayton branch with lower-tail
    dependence. The search covers 0 to 10, with independence at the
    lower bound.}
  \item{\code{"gumbel"}}{Gumbel--Hougaard family with upper-tail
    dependence. The search covers 1 to 8, with independence at the
    lower bound.}
  \item{\code{"gaussian"}}{Latent normal correlation between -0.98 and
    0.98. Zero gives independence.}
  \item{\code{"t"}}{Student t correlation between -0.98 and 0.98.
    With \code{t_df = NULL}, degrees of freedom are estimated on a
    log scale over 0.1 to 200. A positive \code{t_df} fixes this
    parameter. At finite degrees of freedom, zero correlation still
    allows dependent extremes.}
}
These intervals describe the numerical search. A solution at a fitting
bound can prevent the function from returning a regular test result.
}
\section{Choosing the event rank}{
The entry rank is always \eqn{F_X(X)}. With \code{orientation = "survival"},
the event rank \eqn{1-F_Y(Y)} decreases with event time. With
\code{orientation = "cdf"}, the rank \eqn{F_Y(Y)} increases with event time.
For example, lower-tail dependence in a Clayton model links small
\eqn{X} to large \eqn{Y} under the survival convention and to small
\eqn{Y} under the CDF convention. The brake-pad and gamma-ray burst
applications use \code{orientation = "cdf"} for Clayton and the
survival convention for the other candidates.

Reflecting the event rank changes the model for Clayton and Gumbel.
For Frank, FGM, Plackett, Gaussian and Student t, the same model is
obtained by reversing the sign of the association parameter, leaving
any degrees of freedom unchanged. The returned \code{estimate} uses
the requested convention, while \code{tau} always measures population
association between the original variables.
}
\section{Cell probabilities}{
Each margin places positive masses on the observed times. For an
entry time \eqn{x_i} and event time \eqn{y_j}, a fitted cell has
weight \eqn{r_i s_j c_\theta(u_i,v_j)} if \eqn{x_i<y_j} and zero
otherwise. The weights are normalized over all admissible pairs.
Here \eqn{v_j} denotes the event survival rank. For a CDF copula
the corresponding density is evaluated at \eqn{(u_i,1-v_j)}.

Frank, FGM and Plackett evaluate the density at hazard ranks. In
increasing entry order, set \eqn{z_1=r_1}, solve
\eqn{z_i\log(z_i/z_{i-1})=r_i}{z_i log(z_i/z_(i-1)) = r_i} and use
\eqn{u_i=z_i/z_n}. Reverse the event order for the other margin.
Clayton, Gumbel, Gaussian and Student t use an experimental midpoint
likelihood. Each rank equals the mass preceding its interval plus
half its own mass. This keeps the density evaluations inside the
unit square. The score calculation follows the rule used for fitting.
}
\section{Starting values and likelihood checks}{
The optimizer fits the association and both margins jointly.
Starting values also provide a likelihood benchmark.
\describe{
 \item{Frank}{The starting fit with the higher likelihood is selected
  from the independence fit and a comparable-pair estimate with
  inverse observation weights. When a required empirical probability
  at the earliest event or latest entry is zero, the package instead
  searches over association with the independence masses held fixed.
  Other failures of the preliminary calculation can stop the fit.
  Near a solution a matrix-free Newton step can refine the fit.}
 \item{FGM and Plackett}{The starting association is chosen with
  the independence masses held fixed. The search compares the
  one-dimensional optimum, independence and the search endpoints.}
 \item{Midpoint families}{The same fixed-mass search uses the
  candidate density, including the endpoints and the allowed value
  nearest zero. For estimated Student t degrees of freedom it compares
  starting values of 0.5, 2, 4, 10 and 30. The derivative in the log
  degrees of freedom uses a central difference with step
  \eqn{2\times10^{-5}}{2e-5} at fixed probability ranks.}
}
A fit must have interior copula estimates and an average log
likelihood within \eqn{\min(n^{-2},10^{-10})}{min(n^(-2),1e-10)}
of the benchmark or higher. The largest absolute copula score and
relative marginal score residual must be at most
\eqn{\min(10^{-6},1/n)}{min(1e-6,1/n)}. The 12-second optimization
budget excludes projection and multiplier draws. A failed fit
does not supply a p-value.

These are numerical checks of the implemented fit. They cannot
establish identification, global optimality or all assumptions of
the asymptotic result. The starting procedures above do not compute
the conditional-rank benchmark used in the sufficient construction
in the paper. Under sparse observation different association estimates
can give similar predictions for retained pairs.
}
\section{Complete-score projection}{
Each family uses the same product-weighted statistic and one
projection per fit. The calculation checks positive mass and finite
derivatives on admissible cells. After scaling the information
matrix to unit diagonal, it requires the smallest eigenvalue to
exceed the largest times \eqn{64m} times machine precision, where
\eqn{m} is the number of score coordinates. A Cholesky solve retains
all coordinates. The solve and centering errors must each be below
\eqn{10^{-8}}{1e-8}. A failed projection leaves the test unresolved.
}
\section{Checking a midpoint fit}{
For a midpoint family, the p-value uses the midpoint fit. The function
also integrates the copula probability over each latent rank cell,
applies the same observation mask and compares the two fitted CDFs.
A large change in the CvM or in the fitted CDF indicates sensitivity
to the midpoint approximation. The comparison holds the estimates fixed.

Clayton and Gumbel use copula CDF corner differences. Gaussian and
Student t use numerical quadrature of increasing order \eqn{m}, with
\eqn{n^2m} limited to 32 million and 8 million, respectively. If the
integration check reaches its work limit or fails its accuracy checks,
\code{integration_resolved} is \code{FALSE} and \code{integration_detail}
gives the reason. This diagnostic has no effect on the test.
}
\seealso{\code{\link{trunc_copula_gof}}, \link[=TruncCopulaGOF]{package overview}}
\keyword{htest}
