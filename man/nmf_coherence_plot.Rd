\name{nmf_coherence_plot}
\alias{nmf_coherence_plot}
\title{Visualize functional similarity or consensus term support}
\usage{
nmf_coherence_plot(x, type = c("similarity", "support"), top_n = 5L)
}
\arguments{
\item{x}{Result of nmf_coherence.}
\item{type}{Pairwise Jaccard within programs or term support by program.}
\item{top_n}{Maximum number of terms per program in the support view.}
}
\description{Visualize significant term overlap and the number and proportion of tested members supporting each term.}
\value{A ggplot object. Grey tiles represent undefined comparisons.}
