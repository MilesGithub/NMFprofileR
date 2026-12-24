# Visualize rank diagnostics

Visualize rank diagnostics

## Usage

``` r
nmf_rank_plot(x, metrics = c("cophenetic", "dispersion", "silhouette"))
```

## Arguments

- x:

  Profile, rank metrics table or long output of nmf_rank_diagnostics.

- metrics:

  Metric names for a profile or wide table. Long tables use all rows.

## Value

An editable ggplot. Panels have independent vertical scales.
