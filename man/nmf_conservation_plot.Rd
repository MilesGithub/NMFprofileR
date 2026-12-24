\name{nmf_conservation_plot}
\alias{nmf_conservation_plot}
\title{Plot cross-cohort similarity or a program network}
\usage{
nmf_conservation_plot(x, type = c("heatmap", "network"))
}
\arguments{
\item{x}{Output of nmf_conservation.}
\item{type}{Signed similarity heatmap or cohort-by-program network.}
}
\description{Visualize correlations or the assignment of factors to programs.}
\value{A ggplot. Blank heatmap cells are within-cohort comparisons.
Network lines join factors assigned to the same program.}
