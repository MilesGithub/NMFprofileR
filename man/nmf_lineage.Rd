\name{nmf_lineage}
\alias{nmf_lineage}
\title{Trace factor relationships across consecutive NMF ranks}
\usage{
nmf_lineage(fits, threshold = 0.7)
}
\arguments{
\item{fits}{An nmf_profile or list of NMF fits or numeric basis matrices with identical gene sets and distinct ranks inferred from column counts.}
\item{threshold}{Minimum positive correlation for a link, at most one.}
}
\value{
A list with nodes, edges, paths, comparisons and threshold. Persistence
divides primary path transitions by all possible transitions in the contiguous
block. Isolated ranks and constant factors have undefined persistence.
}
\description{
Compare gene-aligned basis columns by signed Pearson correlation. Keep
every qualifying edge for split and merge detection. Maximize the sum
of qualifying correlations under one-to-one assignment for primary paths.
Splits and merges describe similarity patterns rather than causal ancestry.
}
\examples{
w <- diag(4)
rownames(w) <- letters[1:4]
x <- nmf_lineage(list(w[, 1:2], w[, 1:3]))
x$paths
nmf_lineage_plot(x)
}
