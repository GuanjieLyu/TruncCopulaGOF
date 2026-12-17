\name{trunc_copula_local_power}
\alias{trunc_copula_local_power}
\title{Calculate Directional Local Power}
\description{
Computes the limiting rejection probability along a specified local
alternative from a supplied population covariance spectrum and projected
CDF drift. This deterministic calculation can be used at the design
stage, given a retained null law and an alternative path.
}
\usage{
trunc_copula_local_power(h, spectrum, alpha = 0.05, B = 999L)
}
\arguments{
  \item{h}{Nonempty vector of finite local strengths. The path parameter
    is \eqn{h/\sqrt{n}}{h/sqrt(n)} for \eqn{n} retained subjects.
    Use zero for the attainable limiting null size.}
  \item{spectrum}{A data frame with numeric columns \code{eigenvalue}
    and \code{drift_squared}. Each row gives one covariance eigenvalue
    and the squared drift coordinate in the same eigenvector.
    Entries must be finite and nonnegative. At least one eigenvalue
    must be positive and a zero eigenvalue requires zero drift.}
  \item{alpha}{Nominal significance level, strictly between zero and one.}
  \item{B}{Positive integer number of independent multiplier draws
    assumed in the finite-draw decision rule. Use \code{Inf} for the
    population null quantile.}
}
\details{
For independent standard normals \eqn{Z_j}, supplied eigenvalues
\eqn{\lambda_j} and squared drift coordinates \eqn{b_j^2}, the
Gaussian limiting statistic has distribution
\deqn{T_h=\sum_j(\sqrt{\lambda_j}Z_j+h b_j)^2.}{
T_h = sum((sqrt(lambda_j) * Z_j + h * b_j)^2).}
Power depends on the chosen null, alternative direction and local
strength. For example, changing the signs of all drift coordinates
leaves this probability unchanged.

For finite \code{B}, define
\eqn{k=\lfloor(B+1)\alpha\rfloor}{k = floor((B+1)*alpha)}.
The attainable null size is \eqn{k/(B+1)}. When \eqn{k=0}, power
is zero. Otherwise the calculation averages over the random critical
value, the \eqn{(B+1-k)}th order statistic of \eqn{B} independent
null statistics. With \code{B = Inf}, the threshold is the population
\eqn{1-\alpha} quantile of \eqn{T_0}.
}
\section{Constructing the spectrum}{
Let \eqn{H_0} be the retained null law and \eqn{W_0} the product of
its observed marginal laws. Remove the component of the specified
departure score explained by the fitted copula parameters and both
latent margins. The remaining score \eqn{a_\perp}{a_res} gives the CDF
drift at a physical threshold \eqn{z} through
\eqn{\Delta(z)=E_{H_0}[1\{O\le z\}a_\perp(O)]}{Delta(z) =
E_H0[1(O <= z) a_res(O)]}.

On a threshold grid let \eqn{K} denote the covariance of the
nuisance-adjusted rectangle process and \eqn{D} the diagonal matrix of
weights from \eqn{W_0}. Use the eigenvalues of
\eqn{D^{1/2}KD^{1/2}}{sqrt(D) K sqrt(D)}. Project
\eqn{D^{1/2}\Delta}{sqrt(D) Delta} onto the same orthonormal
eigenvectors and square each coordinate. The resulting two columns
describe a particular model and path. A fitted-data p-value alone
does not supply them.
}
\value{
A data frame with one row per input strength, in input order.
\code{h} is the supplied strength and \code{power} is its Gaussian
rejection probability. The remaining columns are the attainable
\code{null_size}, the nominal \code{alpha} and the supplied \code{B}.
}
\seealso{\code{\link{trunc_copula_gof}}}
\examples{
# For this spectrum T_h has the same law as (Z + h/2)^2.
spectrum <- data.frame(eigenvalue = 1, drift_squared = 0.25)
trunc_copula_local_power(c(0, 1, 2), spectrum, B = Inf)
}
\keyword{htest}
