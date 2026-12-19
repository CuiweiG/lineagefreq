# Population-level selective pressure from variant dynamics

Summarizes the growth rates of a fitted model over the lineages
circulating on each date, weighted by their fitted frequencies. The
summaries are computed from genomic surveillance data alone, without
case counts or other epidemiological data.

## Usage

``` r
selective_pressure(fit, method = c("mean", "variance"))
```

## Arguments

- fit:

  An `lfq_fit` object from
  [`fit_model`](https://cuiweig.github.io/lineagefreq/reference/fit_model.md).

- method:

  Aggregation method: `"mean"` (default) for the frequency-weighted mean
  growth rate \\\bar{\delta}(t)\\, which is measured relative to the
  pivot lineage of the fit, or `"variance"` for the frequency-weighted
  variance of growth rates \\V(t)\\, which does not depend on the pivot.

## Value

A tibble with columns:

- date:

  Date.

- pressure:

  Selective pressure value.

- dominant_lineage:

  Lineage with highest frequency.

- dominant_freq:

  Frequency of dominant lineage.

- pivot:

  Pivot (reference) lineage of the fit. With `method = "mean"`,
  `pressure` is relative to this lineage.

## Details

With \\p_v(t)\\ the fitted frequency and \\\delta_v\\ the growth rate of
lineage \\v\\, the two summaries are \$\$\bar{\delta}(t) = \sum_v p_v(t)
\\ \delta_v, \qquad V(t) = \sum_v p_v(t) \\ (\delta_v -
\bar{\delta}(t))^2 .\$\$ Selective pressure as a summary of variant
frequency dynamics is discussed by Figgins and Bedford (2025).

The growth rates of a fit are differences from its pivot lineage, whose
growth rate is 0 (see
[`fit_model`](https://cuiweig.github.io/lineagefreq/reference/fit_model.md)).
With `method = "mean"` the result is therefore the mean growth rate of
the circulating lineages relative to the pivot. It is positive on a date
when the frequency lies mostly with lineages that grow faster than the
pivot, and negative when it lies mostly with slower ones. Fitting the
same data with another pivot \\r'\\ subtracts the constant
\\\delta\_{r'}\\ from the whole series, so the sign and the level of the
series describe the choice of reference, not the epidemic. Compare
series only between fits with the same pivot, which the `pivot` column
records. The change of the series between two dates does not depend on
the pivot.

With `method = "variance"` the result is the same for every pivot. It
measures how much the growth rates of co-circulating lineages differ: it
is large while lineages with different growth rates share the frequency,
and falls to zero as one lineage takes over. For a fit with constant
growth rates it is also the rate at which the mean changes,
\\d\bar{\delta}/dt = V(t)\\ with \\t\\ in units of `time_scale` days, so
the mean never decreases over time.

Both summaries concern the fitness of lineages relative to each other.
Whether the number of infections grows depends in addition on the
absolute growth rate of the reference, which lineage frequencies do not
determine. The summaries need no case counts, hospitalizations or
wastewater data, which makes them usable where epidemiological reporting
is incomplete or delayed.

## References

Figgins MD, Bedford T (2025). Jointly modeling variant frequencies and
case counts to estimate relative variant severity. *medRxiv*.
[doi:10.1101/2024.12.02.24318334](https://doi.org/10.1101/2024.12.02.24318334)

## Examples

``` r
# \donttest{
sim <- simulate_dynamics(n_lineages = 4,
  advantages = c("A" = 1.4, "B" = 1.1, "C" = 0.8),
  n_timepoints = 15, seed = 1)
fit <- fit_model(sim, engine = "mlr")
sp <- selective_pressure(fit)
sp
#> # A tibble: 15 × 5
#>    date       pressure dominant_lineage dominant_freq pivot
#>    <date>        <dbl> <chr>                    <dbl> <chr>
#>  1 2026-12-19    0.276 A                        0.260 C    
#>  2 2026-12-26    0.317 A                        0.338 C    
#>  3 2027-01-02    0.356 A                        0.421 C    
#>  4 2027-01-09    0.392 A                        0.505 C    
#>  5 2027-01-16    0.424 A                        0.586 C    
#>  6 2027-01-23    0.451 A                        0.660 C    
#>  7 2027-01-30    0.474 A                        0.725 C    
#>  8 2027-02-06    0.492 A                        0.780 C    
#>  9 2027-02-13    0.507 A                        0.826 C    
#> 10 2027-02-20    0.518 A                        0.863 C    
#> 11 2027-02-27    0.527 A                        0.893 C    
#> 12 2027-03-06    0.534 A                        0.916 C    
#> 13 2027-03-13    0.539 A                        0.935 C    
#> 14 2027-03-20    0.543 A                        0.949 C    
#> 15 2027-03-27    0.546 A                        0.961 C    

# The variance does not depend on the pivot of the fit
selective_pressure(fit, method = "variance")
#> # A tibble: 15 × 5
#>    date       pressure dominant_lineage dominant_freq pivot
#>    <date>        <dbl> <chr>                    <dbl> <chr>
#>  1 2026-12-19  0.0405  A                        0.260 C    
#>  2 2026-12-26  0.0400  A                        0.338 C    
#>  3 2027-01-02  0.0378  A                        0.421 C    
#>  4 2027-01-09  0.0341  A                        0.505 C    
#>  5 2027-01-16  0.0297  A                        0.586 C    
#>  6 2027-01-23  0.0249  A                        0.660 C    
#>  7 2027-01-30  0.0204  A                        0.725 C    
#>  8 2027-02-06  0.0163  A                        0.780 C    
#>  9 2027-02-13  0.0129  A                        0.826 C    
#> 10 2027-02-20  0.0101  A                        0.863 C    
#> 11 2027-02-27  0.00781 A                        0.893 C    
#> 12 2027-03-06  0.00602 A                        0.916 C    
#> 13 2027-03-13  0.00463 A                        0.935 C    
#> 14 2027-03-20  0.00355 A                        0.949 C    
#> 15 2027-03-27  0.00272 A                        0.961 C    
# }
```
