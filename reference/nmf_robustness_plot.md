# Plot recovery or link sensitivity in a robustness experiment

Compare mean recovery and standard errors or display link recall with
false link counts for negative controls.

## Usage

``` r
nmf_robustness_plot(x, type = c("recovery", "thresholds"))
```

## Arguments

- x:

  Output of nmf_robustness.

- type:

  Recovery by scenario or link recall across thresholds.

## Value

A ggplot object.
