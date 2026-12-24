\name{nmf_activity_plot}
\alias{nmf_activity_plot}
\title{Plot sample activity or gene specificity}
\usage{
nmf_activity_plot(x, type = c("heatmap", "stacked", "margin", "genes", "activity"))
}
\arguments{
\item{x}{Result of nmf_activity or, for genes, nmf_gene_scores.}
\item{type}{Plot type. Missing shares are grey in heatmaps and omitted from bars and distributions.}
}
\value{A ggplot object.}
\description{Plot sample activity or gene specificity}
