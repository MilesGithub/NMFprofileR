# Rank genes by normalized factor loading

A gene can occur in multiple factors. Specificity is one minus the
normalized Shannon entropy of its shares across all factors.

## Usage

``` r
nmf_gene_scores(fit, H = NULL, min_share = 0, top_n = NULL)
```

## Arguments

- fit:

  An NMF fit or a numeric genes-by-factors basis matrix.

- H:

  Numeric factors-by-samples coefficients for a matrix input.

- min_share:

  Minimum within-gene share in \[0,1\]. Zero loadings are excluded.

- top_n:

  Optional positive integer limit per factor after filtering.

## Value

A long table of gene, factor, loading, share, specificity and rank by
decreasing loading, breaking ties by gene ID.
