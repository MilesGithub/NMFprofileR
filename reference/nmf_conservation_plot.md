# Plot cross-cohort similarity or a program network

Visualize correlations or the assignment of factors to programs.

## Usage

``` r
nmf_conservation_plot(x, type = c("heatmap", "network"))
```

## Arguments

- x:

  Output of nmf_conservation.

- type:

  Signed similarity heatmap or cohort-by-program network.

## Value

A ggplot. Blank heatmap cells are within-cohort comparisons. Network
lines join factors assigned to the same program.
