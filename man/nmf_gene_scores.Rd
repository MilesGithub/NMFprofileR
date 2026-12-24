\name{nmf_gene_scores}
\alias{nmf_gene_scores}
\title{Rank genes by normalized factor loading}
\usage{
nmf_gene_scores(fit, H = NULL, min_share = 0, top_n = NULL)
}
\arguments{
\item{fit}{An NMF fit or a numeric genes-by-factors basis matrix.}
\item{H}{Numeric factors-by-samples coefficients for a matrix input.}
\item{min_share}{Minimum within-gene share in [0,1]. Zero loadings are excluded.}
\item{top_n}{Optional positive integer limit per factor after filtering.}
}
\value{A long table of gene, factor, loading, share, specificity and rank by decreasing loading, breaking ties by gene ID.}
\description{A gene can occur in multiple factors. Specificity is one minus the normalized Shannon entropy of its shares across all factors.}
