# Screen factor activity for associations with sample covariates

Compare relative factor activities with numeric covariates by Spearman
correlation and categorical covariates by the correlation ratio eta.

## Usage

``` r
nmf_confounders(fit, metadata, flag_threshold = 0.7)
```

## Arguments

- fit:

  An NMF fit or the result of nmf_normalize.

- metadata:

  Data frame with explicit sample IDs as row names.

- flag_threshold:

  Minimum absolute association for a review flag.

## Details

Sample IDs must match exactly. Use factors for numeric batch codes.
Columns with fewer than four complete observations, constant values, or
fewer than two observations in a category return missing flags. Effects
are marginal associations. They can reflect biological signal, technical
variation or both. No adjustment or significance test is applied.

## Value

A table of complete sample counts, effect sizes, flags and status.

## Examples

``` r
h <- rbind(1:8, 8:1)
colnames(h) <- letters[1:8]
d <- data.frame(batch = rep(c("A", "B"), each = 4), row.names = colnames(h))
nmf_confounders(nmf_normalize(diag(2), h), d)
#> # A tibble: 2 × 7
#>   Factor   Covariate Method     N Effect Flag  Status
#>   <chr>    <chr>     <chr>  <int>  <dbl> <lgl> <chr> 
#> 1 Factor_1 batch     eta        8  0.873 TRUE  ok    
#> 2 Factor_2 batch     eta        8  0.873 TRUE  ok    
```
