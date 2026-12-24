\name{nmf_robustness_plot}
\alias{nmf_robustness_plot}
\title{Plot recovery or link sensitivity in a robustness experiment}
\usage{
nmf_robustness_plot(x, type = c("recovery", "thresholds"))
}
\arguments{
\item{x}{Output of nmf_robustness.}
\item{type}{Recovery by scenario or link recall across thresholds.}
}
\description{Compare mean recovery and standard errors or display link
recall with false link counts for negative controls.}
\value{A ggplot object.}
