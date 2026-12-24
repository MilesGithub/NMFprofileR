# Trace factor relationships across consecutive NMF ranks

Compare gene-aligned basis columns by signed Pearson correlation. Keep
every qualifying edge for split and merge detection. Maximize the sum of
qualifying correlations under one-to-one assignment for primary paths.
Splits and merges describe similarity patterns rather than causal
ancestry.

## Usage

``` r
nmf_lineage(fits, threshold = 0.7)
```

## Arguments

- fits:

  An nmf_profile or list of NMF fits or numeric basis matrices with
  identical gene sets and distinct ranks inferred from column counts.

- threshold:

  Minimum positive correlation for a link, at most one.

## Value

A list with nodes, edges, paths, comparisons and threshold. Persistence
divides primary path transitions by all possible transitions in the
contiguous block. Isolated ranks and constant factors have undefined
persistence.

## Examples

``` r
w <- diag(4)
rownames(w) <- letters[1:4]
x <- nmf_lineage(list(w[, 1:2], w[, 1:3]))
x$paths
#> # A tibble: 3 × 7
#>    Path Start   End Length Block_Ranks Persistence Mean_Correlation
#>   <int> <int> <int>  <int>       <int>       <dbl>            <dbl>
#> 1     1     2     3      2           2           1                1
#> 2     2     2     3      2           2           1                1
#> 3     3     3     3      1           2           0               NA
nmf_lineage_plot(x)
```
