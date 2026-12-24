# Quantify normalized sample activity

Activity is reconstructed expression mass on the fitted scale. Relative
activity is a within-sample share, not a cell fraction.

## Usage

``` r
nmf_activity(fit, H = NULL, min_margin = 0)
```

## Arguments

- fit:

  An NMF fit or a numeric genes-by-factors basis matrix.

- H:

  Numeric factors-by-samples coefficients for a matrix input.

- min_margin:

  Minimum gap between the two largest shares in \[0,1\]. Ties within
  1e-12 are always ambiguous. Empty samples are undefined.

## Value

A list of long contributions and a summary with dominant factor, peak
share, margin, normalized Shannon entropy, effective factor count
(exponential of unscaled entropy), tie and ambiguity indicators.
