\name{l2_tipping_at}
\alias{l2_tipping_at}
\title{Evaluate a continuous tipping band at missingness radii}
\usage{l2_tipping_at(tip, radius)}
\arguments{
\item{tip}{A continuous result of \code{l2_tipping_band()}.}
\item{radius}{Numeric missingness radii within the evaluated range.}
}
\description{Evaluate the simultaneous confidence limits without refitting.
Between knots the lower limit comes from the right knot. The squared upper
limit is interpolated linearly in squared missingness radius.}
\value{A data frame in input order. NA in simultaneous_high means no finite
upper certificate. Pointwise limits apply only at evaluated knots. The estimate
is descriptive.}
