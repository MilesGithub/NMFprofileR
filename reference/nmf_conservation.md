# Compare factor programs across cohorts

Align shared gene IDs, normalize loadings to unit column sum, then use
complete linkage of signed Pearson correlations. Each program contains
at most one factor from any cohort. Constant factors are excluded.

## Usage

``` r
nmf_conservation(cohorts, ranks = NULL, threshold = 0.7,
                 min_genes = 10L, nperm = 0L, seed = 123456L,
                 output_dir = NULL, matching = c("fixed", "adaptive"),
                 alpha = 0.05, metadata = NULL, flag_threshold = 0.7)
```

## Arguments

- cohorts:

  Named list of basis matrices, fits or profiles, or the named
  directories vector returned by run_nmf_batch.

- ranks:

  Optional single rank or named vector of one rank per cohort. Required
  for directories and multi-rank profiles.

- threshold:

  Minimum correlation, default 0.7 for fixed and 0.4 for adaptive.

- min_genes:

  Minimum number of shared genes, at least three.

- nperm:

  Number of gene-label permutations. Zero disables fixed-mode testing.
  Adaptive defaults to 199.

- seed:

  Nonnegative integer seed for random permutations.

- matching:

  Fixed Pearson cutoff or adaptive permutation screening.

- alpha:

  Maximum permitted global-null pair tail probability.

- metadata:

  Optional named list of sample metadata frames for fitted cohorts.

- flag_threshold:

  Absolute effect threshold for covariate review flags.

- output_dir:

  Optional new directory for tables and the result RDS.

## Details

Use comparable preprocessing and gene identifiers. Every cohort must
have a variable factor. Gene Jaccard uses exclusive maximum normalized
loading, omitting zero rows and ties. The consensus is the mean of
normalized columns. The optional fixed-mode permutation procedure fixes
the first cohort and independently shuffles shared gene labels within
each other cohort, jointly for all its columns. Each replicate repeats
clustering. The maximum group size across that replicate is compared
with observed support, using a plus-one correction. The null assumes
exchangeable genes. Results are exploratory and conditional on the
selected ranks, cohort set, gene intersection and threshold.

Adaptive matching weights Pearson correlation by 0.75 and exclusive gene
Jaccard by 0.25, using zero for undefined overlap. The null shuffles
both components jointly, preserving within-cohort relationships. Each
pair is compared to the maximum score across cohort pairs in every
shuffle. Only pairs passing both the correlation floor and plus-one tail
probability cutoff enter complete linkage. Partial_Candidate indicates a
selected link below 0.7. Pair_P_Max is a global-null diagnostic, not a
program p-value. Program P_Max is unavailable in adaptive mode. With
metadata, the Flag column indicates an association at either endpoint.
No links are removed.

## Value

A list of programs, members, comparisons, consensus loadings, cohort
coverage, excluded factors, null maxima and settings. Recurrence is the
fraction of input cohorts represented. P_Max compares program size with
the largest program in each permuted analysis and is missing when nperm
is zero.

## Examples

``` r
w <- diag(12)
rownames(w) <- paste0("gene", seq_len(12))
x <- nmf_conservation(list(A = w[, 1:2], B = w[, 2:3]))
x$programs
#> # A tibble: 3 × 7
#>   Program Cohorts Recurrence Class        Min_Correlation Mean_Correlation P_Max
#>   <chr>     <int>      <dbl> <chr>                  <dbl>            <dbl> <dbl>
#> 1 P1            1        0.5 single_coho…              NA               NA    NA
#> 2 P2            2        1   shared                     1                1    NA
#> 3 P3            1        0.5 single_coho…              NA               NA    NA
```
