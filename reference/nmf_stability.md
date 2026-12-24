# Assess NMF factor stability by resampling

Globally match factors one-to-one by positive Pearson correlation of
gene loadings. Unmatched factors score zero. Failed fits are counted
separately. Gene overlap uses normalized exclusive assignments. Activity
concordance uses Spearman correlation of relative activity on distinct
sampled subjects.

## Usage

``` r
nmf_stability(
  expr_matrix,
  rank,
  method = "brunet",
  nrun = 10,
  seed = 123456,
  nboot = 30,
  subsample_frac = 0.8,
  nmf_parallel = FALSE,
  n_cores = NULL,
  sampling = c("subsample", "bootstrap"),
  threshold = 0.8,
  details = FALSE
)
```

## Arguments

- expr_matrix:

  Preprocessed genes-by-samples matrix.

- rank:

  Positive integer factorization rank.

- method, nrun, seed:

  Fit settings and base seed for independent draw and fit seeds.

- nboot:

  Number of random refits.

- subsample_frac:

  Fraction retained without replacement, ignored for bootstrap.

- nmf_parallel, n_cores:

  Parallel fit settings passed to nmf_fit.

- sampling:

  Subsample without replacement or bootstrap the full sample count with
  replacement.

- threshold:

  Positive minimum matched correlation for recovery, at most one.

- details:

  Return both summary and iteration-level draws if TRUE.

## Value

A factor tibble or a list with summary and draws. Stability is the mean
score across valid refits. Score quantiles describe the empirical
distribution. Recovery bounds are 95 percent Wilson intervals for
resampling probability conditional on the observed data, reference fit
and successful refitting. Gene_N and Activity_N count defined
comparisons among positive matches.

## See also

\[nmf_fit()\], \[nmf_rank_diagnostics()\]

## Examples

``` r
if (FALSE) { # \dontrun{
m <- nmf_preprocess(example_expression_data, expression_threshold = 10,
                    variance_quantile = 0.9)
nmf_stability(m, rank = 3, nrun = 10, nboot = 20)
} # }
```
