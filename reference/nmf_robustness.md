# Stress-test NMF on paired synthetic cohorts

Compare Brunet and Lee NMF on matched simulations. Fit at the known
planted rank. Reuse the same inputs for all comparison thresholds.

## Usage

``` r
nmf_robustness(samples = 48L, ranks = c(3L, 5L), replicates = 5L,
  scenarios = NULL, methods = c("brunet", "lee"), nrun = 2L,
  recovery = 0.7, thresholds = c(0.5, 0.7, 0.9),
  seed = 123456L, output_dir = NULL, adaptive_nperm = 0L)
```

## Arguments

- samples:

  Number of samples per cohort, at least twice the largest rank.

- ranks:

  Distinct planted ranks of at least two.

- replicates:

  Number of independent cohort pairs at each rank.

- scenarios:

  Optional subset of baseline, overlap, correlated, weak, rare, noise,
  batch, drift, combined and null. NULL selects all.

- methods:

  One or both of brunet and lee.

- nrun:

  Starts per fit.

- recovery:

  Minimum positive truth correlation, at most one.

- thresholds:

  Positive cross-cohort cutoffs up to one.

- seed:

  Nonnegative base seed.

- adaptive_nperm:

  Zero disables adaptive comparisons. Use at least 19 permutations to
  score adaptive and screened links on the same fits.

- output_dir:

  Optional new directory for tables, figures and RDS.

## Details

Each cohort has 24 genes per planted factor and a distinct final
program. The null shares none. Overlap mixes neighbouring gene blocks.
Correlated activities mix the first two rows. Weak and rare perturb the
first program. Batch adds a shared nuisance signal. Drift replaces one
third of shared markers in cohort B. Combined applies all stressors. A
true link requires both members to recover the same latent program.
Undefined metrics are missing. Standard errors use independent complete
cohort pairs within each condition. Differences are Brunet minus Lee
recovery.

## Value

A list of fits, per-factor matches, paired replicates, summaries, link
diagnostics, method differences and settings.

## Examples

``` r
if (FALSE) { # \dontrun{
x <- nmf_robustness(ranks = 3, scenarios = c("baseline", "weak"))
nmf_robustness_plot(x)
} # }
```
