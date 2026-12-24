\name{nmf_benchmark}
\alias{nmf_benchmark}
\title{Benchmark factor recovery and interpretation on synthetic cohorts}
\usage{
nmf_benchmark(samples = c(24L, 48L), noise = c(0.1, 1.5),
              replicates = 2L, nrun = 2L, nboot = 3L, shared = 2L,
              cutoff = 0.7, seed = 123456L, output_dir = NULL)
}
\arguments{
\item{samples}{Unique sample counts of at least eight per cohort.}
\item{noise}{Unique nonnegative additive noise multipliers.}
\item{replicates}{Number of independently generated cohort pairs per setting.}
\item{nrun}{Number of NMF starts per fit.}
\item{nboot}{Subsampling refits per rank. Zero skips stability.}
\item{shared}{Number of shared programs per pair, from zero to three.}
\item{cutoff}{Positive correlation threshold up to one for recovery and links.}
\item{seed}{Nonnegative integer base seed.}
\item{output_dir}{Optional new directory for TSV tables and an RDS bundle.}
}
\description{
Generate two cohorts per scenario with three planted programs and fit
ranks two through four. Compare raw and normalized assignments on the
same fits. Evaluate recurrence and synthetic term recovery at rank three.
}
\details{
Each cohort has 72 genes in six annotation blocks. Three blocks have
elevated loadings and activity varies across samples. Independent exponential
noise is scaled by mean signal. Noise levels reuse the same latent data.
Match basis columns to truth by maximum total positive Pearson correlation.
Recovery and precision divide matches reaching cutoff by three and fitted
rank respectively. Fit_MiB measures the retained R object, not peak memory.
Stability and persistence bins summarize empirical recovery, not probabilities.
Functional validation uses local hypergeometric tests with BH adjustment
across six blocks per factor. The annotations derive from the planted truth.
}
\value{A list containing summary, fits, factors, calibration, programs and
settings. Failed fits remain in the denominators of attempted runs.}
\examples{
\dontrun{
b <- nmf_benchmark(samples = 24, noise = 0.1, replicates = 1, nboot = 0)
b$summary
}
}
