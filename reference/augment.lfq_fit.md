# Augment data with fitted values from an lfq_fit object

Returns the fitted and observed frequencies and the Pearson residuals of
the model, one row per lineage and date.

## Usage

``` r
# S3 method for class 'lfq_fit'
augment(x, ...)
```

## Arguments

- x:

  An `lfq_fit` object.

- ...:

  Ignored.

## Value

A tibble with columns: `.date`, `.lineage`, `.fitted_freq`, `.observed`,
`.pearson_resid`.

## Details

This is a method for the
[`generics::augment()`](https://generics.r-lib.org/reference/augment.html)
generic, which lineagefreq re-exports. The function can also be called
by its full name, `augment.lfq_fit(fit)`.

## Examples

``` r
sim <- simulate_dynamics(n_lineages = 3,
  advantages = c("A" = 1.2, "B" = 0.8), seed = 1)
fit <- fit_model(sim)
augment(fit)
#> # A tibble: 60 × 5
#>    .date      .lineage .fitted_freq .observed .pearson_resid
#>    <date>     <chr>           <dbl>     <dbl>          <dbl>
#>  1 2026-12-19 A               0.341     0.332       -0.422  
#>  2 2026-12-19 B               0.324     0.332        0.369  
#>  3 2026-12-19 ref             0.335     0.336        0.0581 
#>  4 2026-12-26 A               0.408     0.442        1.54   
#>  5 2026-12-26 B               0.257     0.248       -0.450  
#>  6 2026-12-26 ref             0.335     0.31        -1.18   
#>  7 2027-01-02 A               0.476     0.472       -0.166  
#>  8 2027-01-02 B               0.198     0.198        0.00254
#>  9 2027-01-02 ref             0.326     0.33         0.175  
#> 10 2027-01-09 A               0.541     0.544        0.137  
#> # ℹ 50 more rows
```
