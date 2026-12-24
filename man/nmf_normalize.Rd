\name{nmf_normalize}
\alias{nmf_normalize}
\title{Normalize NMF factors and measure activity}
\usage{
nmf_normalize(fit, H = NULL)
}
\arguments{
\item{fit}{An NMF fit or a numeric genes-by-factors basis matrix.}
\item{H}{Numeric factors-by-samples coefficients for a matrix input.}
}
\value{A list with normalized W, absolute activity A, relative activity P, scale and inactive (zero basis) flags. P is missing for empty samples.}
\description{Divide each basis column by its sum and multiply the corresponding coefficient row by that sum. This preserves the product and removes reciprocal factor scaling. Zero basis columns contribute zero.}
