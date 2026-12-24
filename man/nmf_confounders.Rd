\name{nmf_confounders}
\alias{nmf_confounders}
\title{Screen factor activity for associations with sample covariates}
\usage{
nmf_confounders(fit, metadata, flag_threshold = 0.7)
}
\arguments{
\item{fit}{An NMF fit or the result of nmf_normalize.}
\item{metadata}{Data frame with explicit sample IDs as row names.}
\item{flag_threshold}{Minimum absolute association for a review flag.}
}
\description{
Compare relative factor activities with numeric covariates by Spearman
correlation and categorical covariates by the correlation ratio eta.
}
\details{
Sample IDs must match exactly. Use factors for numeric batch codes.
Columns with fewer than four complete observations, constant values,
or fewer than two observations in a category return missing flags.
Effects are marginal associations. They can reflect biological signal,
technical variation or both. No adjustment or significance test is applied.
}
\value{A table of complete sample counts, effect sizes, flags and status.}
\examples{
h <- rbind(1:8, 8:1)
colnames(h) <- letters[1:8]
d <- data.frame(batch = rep(c("A", "B"), each = 4), row.names = colnames(h))
nmf_confounders(nmf_normalize(diag(2), h), d)
}
