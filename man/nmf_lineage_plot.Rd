\name{nmf_lineage_plot}
\alias{nmf_lineage_plot}
\title{Plot primary paths and secondary links across ranks}
\usage{
nmf_lineage_plot(x)
}
\arguments{
\item{x}{Output of nmf_lineage.}
}
\value{A ggplot with factor indices on nodes and one row per primary path.}
\description{Solid segments link primary matches. Dashed lines show additional qualifying links.}
