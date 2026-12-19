# Glance at an lfq_fit object

Returns a single-row tibble of model-level summary statistics.

## Usage

``` r
# S3 method for class 'lfq_fit'
glance(x, ...)
```

## Arguments

- x:

  An `lfq_fit` object.

- ...:

  Ignored.

## Value

A single-row tibble with columns: `engine`, `n_lineages`,
`n_timepoints`, `nobs`, `df`, `logLik`, `AIC`, `BIC`, `pivot`,
`convergence`, `ci_method`, `dispersion`, `df.residual`, `vcov_scale`.
The last three are the Pearson dispersion estimate, its residual degrees
of freedom and the factor applied to the covariance matrix (see
[`fit_model()`](https://cuiweig.github.io/lineagefreq/reference/fit_model.md));
they are `NA` for engines that do not estimate a dispersion.

## Details

This is a method for the
[`generics::glance()`](https://generics.r-lib.org/reference/glance.html)
generic, which lineagefreq re-exports. The function can also be called
by its full name, `glance.lfq_fit(fit)`.

## Examples

``` r
sim <- simulate_dynamics(n_lineages = 3,
  advantages = c("A" = 1.2, "B" = 0.8), seed = 1)
fit <- fit_model(sim)
glance(fit)
#> # A tibble: 1 × 14
#>   engine n_lineages n_timepoints  nobs    df logLik    AIC    BIC pivot
#>   <chr>       <int>        <int> <int> <int>  <dbl>  <dbl>  <dbl> <chr>
#> 1 mlr             3           20 10000     4 -5645. 11297. 11301. ref  
#> # ℹ 5 more variables: convergence <int>, ci_method <chr>, dispersion <dbl>,
#> #   df.residual <int>, vcov_scale <dbl>
```
