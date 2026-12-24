# Plot sample activity or gene specificity

Plot sample activity or gene specificity

## Usage

``` r
nmf_activity_plot(x, type = c("heatmap", "stacked", "margin", "genes", "activity"))
```

## Arguments

- x:

  Result of nmf_activity or, for genes, nmf_gene_scores.

- type:

  Plot type. Missing shares are grey in heatmaps and omitted from bars
  and distributions.

## Value

A ggplot object.
