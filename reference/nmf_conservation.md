# Compare factor programs across cohorts

Align shared gene IDs, normalize loadings to unit column sum, then use
complete linkage of signed Pearson correlations. Each program contains
at most one factor from any cohort. Constant factors are excluded.

## Usage

``` r
nmf_conservation(cohorts, ranks = NULL, threshold = 0.7,
                 min_genes = 10L, nperm = 0L, seed = 123456L,
                 output_dir = NULL)
```

## Arguments

- cohorts:

  Named list of basis matrices, fits or profiles, or the named
  directories vector returned by run_nmf_batch.

- ranks:

  Optional single rank or named vector of one rank per cohort. Required
  for directories and multi-rank profiles.

- threshold:

  Minimum positive pairwise correlation, at most one.

- min_genes:

  Minimum number of shared genes, at least three.

- nperm:

  Number of gene-label permutations. Zero disables testing.

- seed:

  Nonnegative integer seed for random permutations.

- output_dir:

  Optional new directory for tables and the result RDS.

## Details

Use comparable preprocessing and gene identifiers. Every cohort must
have a variable factor. Gene Jaccard uses exclusive maximum normalized
loading, omitting zero rows and ties. The consensus is the mean of
normalized columns. The optional permutation procedure fixes the first
cohort and independently shuffles shared gene labels within each other
cohort, jointly for all its columns. Each replicate repeats clustering.
The maximum group size across that replicate is compared with observed
support, using a plus-one correction. The null assumes exchangeable
genes. Results are exploratory and conditional on the selected ranks,
cohort set, gene intersection and threshold.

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
