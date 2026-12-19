# Tidy an lfq_fit object

Converts model results to a tidy tibble, compatible with the broom
package ecosystem.

## Usage

``` r
# S3 method for class 'lfq_fit'
tidy(x, conf.int = TRUE, conf.level = 0.95, ...)
```

## Arguments

- x:

  An `lfq_fit` object.

- conf.int:

  Include confidence intervals? Default `TRUE`.

- conf.level:

  Confidence level. Default 0.95.

- ...:

  Ignored.

## Value

A tibble with columns: `lineage`, `term`, `estimate`, `std.error`,
`conf.low`, `conf.high`. The standard errors come from the covariance
matrix of the fit, so they include the dispersion factor of a fit with
`ci_method = "quasi"`.

## Details

This is a method for the
[`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html)
generic, which lineagefreq re-exports, so `tidy(fit)` works with
lineagefreq alone as well as with broom attached. The function can also
be called by its full name, `tidy.lfq_fit(fit)`.

## Examples

``` r
sim <- simulate_dynamics(n_lineages = 3,
  advantages = c("A" = 1.2, "B" = 0.8), seed = 1)
fit <- fit_model(sim)
tidy(fit)
#> # A tibble: 4 × 6
#>   lineage term        estimate std.error conf.low conf.high
#>   <chr>   <chr>          <dbl>     <dbl>    <dbl>     <dbl>
#> 1 A       intercept     0.0183   0.0491   -0.0779     0.114
#> 2 A       growth_rate   0.179    0.00585   0.168      0.191
#> 3 B       intercept    -0.0318   0.0679   -0.165      0.101
#> 4 B       growth_rate  -0.234    0.0154   -0.264     -0.204
```
