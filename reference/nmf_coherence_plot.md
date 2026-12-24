# Visualize functional similarity or consensus term support

Visualize significant term overlap and the number and proportion of
tested members supporting each term.

## Usage

``` r
nmf_coherence_plot(x, type = c("similarity", "support"), top_n = 5L)
```

## Arguments

- x:

  Result of nmf_coherence.

- type:

  Pairwise Jaccard within programs or term support by program.

- top_n:

  Maximum number of terms per program in the support view.

## Value

A ggplot object. Grey tiles represent undefined comparisons.
