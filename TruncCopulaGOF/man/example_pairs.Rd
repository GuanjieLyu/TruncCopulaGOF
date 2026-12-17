\name{example_pairs}
\alias{example_pairs}
\docType{data}
\title{Simulated Entry and Event Times}
\description{
Entry and uncensored event times for 80 independent subjects retained
under dependent left truncation in a simulated Frank model.
}
\usage{example_pairs}
\format{A data frame with 80 rows and two numeric columns.
  \describe{
    \item{x}{Entry time on the interval from 0 to 1.}
    \item{y}{Event time on the interval from 0.5 to 1.5.}
  }
}
\details{
The entry rank \eqn{U} and event survival rank \eqn{V} have a Frank
copula with parameter 3.
Entry times were generated as \eqn{X=0.8U+0.2U^2}. Writing \eqn{W=1-V},
event times were generated as \eqn{Y=0.5+0.8W+0.2W^3}. Only pairs with
\eqn{X<Y} were retained. Rows are in their original sampling order.
}
\source{Simulated from the model in Details using seed 610001009.}
\seealso{\code{\link{trunc_copula_gof}}}
\examples{
head(example_pairs)
all(example_pairs$x < example_pairs$y)
}
\keyword{datasets}
