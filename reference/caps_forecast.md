# Compositional Adaptive Prediction Sets (CAPS)

Computes prediction intervals for forecast lineage frequencies. For each
horizon the interval is the forecast median plus or minus a radius
estimated from the absolute forecast errors of a rolling-origin backtest
of `data`, clipped to \\\[0, 1\]\\. The interface is experimental and
may change.

## Usage

``` r
caps_forecast(
  fit,
  data,
  horizons = c(7L, 14L, 21L, 28L),
  alpha = 0.05,
  gamma_0 = 0.05,
  method = c("caps", "caps_static", "caps_marginal"),
  n_sim = 1000L,
  ...
)
```

## Arguments

- fit:

  An `lfq_fit` object from
  [`fit_model`](https://cuiweig.github.io/lineagefreq/reference/fit_model.md).
  It supplies the point forecasts and the engine used in the backtest.

- data:

  An `lfq_data` object, normally the data `fit` was estimated from. The
  backtest is run on it.

- horizons:

  Integer vector of forecast horizons in days. Default
  `c(7, 14, 21, 28)`.

- alpha:

  Nominal miscoverage rate. Default 0.05, for 95% intervals.

- gamma_0:

  Base learning rate behind the per-horizon rate stored in `params`.
  Default 0.05. It does not change the intervals.

- method:

  `"caps"` (default) multiplies the radius by the dimension factor given
  in Details. `"caps_static"` and `"caps_marginal"` leave that factor
  out and return the same intervals as each other; `"caps_static"` also
  sets the stored learning rate to zero.

- n_sim:

  Number of parameter draws for the forecasts from `fit`. Default 1000.

- ...:

  Further arguments passed to
  [`backtest`](https://cuiweig.github.io/lineagefreq/reference/backtest.md):
  `origins`, or the engine arguments that
  [`backtest()`](https://cuiweig.github.io/lineagefreq/reference/backtest.md)
  accepts. `engines`, `horizons` and `min_train` are set internally and
  cannot be supplied.

## Value

An object of class `caps_forecast`, a list with elements:

- `forecasts`:

  Tibble with one row per horizon, forecast date and lineage, and
  columns `horizon`, `lineage`, `target_date`, `predicted` (forecast
  median), `lower_param` and `upper_param` (95% parametric interval from
  [`forecast()`](https://cuiweig.github.io/lineagefreq/reference/forecast.md)),
  `caps_lower` and `caps_upper` (CAPS interval), `caps_radius` and
  `caps_method`. Empty if no horizon could be calibrated.

- `params`:

  Named list with one entry per horizon, each a list with `horizon`,
  `R_hat` (variance ratio used), `r_base` (radius before the dimension
  factor), `gamma_h` (learning rate), `alpha_t` (equal to `alpha`),
  `n_cal` (number of backtest errors), `q_base` (quantile of the
  absolute errors), `skew_ratio` and `strategy` (`"quantile"` or
  `"variance-ratio"`). For a horizon with fewer than three backtest
  errors the entry holds only `horizon`, `R_hat = NA`, `r_base = NA`,
  `gamma_h = gamma_0` (whatever the method), `alpha_t`, `n_cal = 0` and
  `q_base = NA`.

- `R_hat`:

  Named numeric vector of estimated variance ratios by horizon, `NA`
  where none could be estimated.

- `psi_K`:

  Dimension factor applied to the radius.

- `method`, `alpha`, `gamma_0`, `horizons`:

  The arguments as supplied.

- `K`, `lineages`:

  Number and names of the lineages in `fit`.

## Details

For each horizon \\h\\ the function takes the parametric forecast of
`fit` from
[`forecast`](https://cuiweig.github.io/lineagefreq/reference/forecast.md)
and runs
[`backtest`](https://cuiweig.github.io/lineagefreq/reference/backtest.md)
on `data` with the engine of `fit` and `min_train = 42`. The backtest
errors (predicted minus observed frequency) at that horizon are pooled
over origins and lineages, and the radius is built in three steps.

1.  \\q(h)\\ is the \\k\\-th smallest of the \\n\\ absolute errors, with
    \\k = \lceil (1-\alpha)(n+1) \rceil\\, the order statistic of split
    conformal prediction. When \\k\\ exceeds \\n\\ the largest error is
    used, which is smaller than that rule asks for.

2.  The variance ratio \\\hat{R}(h)\\ divides the variance implied by
    the 95% intervals of the backtest (their half-width over 1.96,
    squared and averaged) by the mean squared error. Values below one
    indicate intervals that are too narrow. If the mean absolute error
    is at most twice the median absolute error, \\q(h)\\ is multiplied
    by \\\sqrt{\max(1, 1 / \hat{R}(h))}\\; otherwise it is left
    unchanged. Where the ratio cannot be estimated, 0.5 is used.

3.  With `method = "caps"` and more than two lineages the radius is
    multiplied by \$\$\psi(K) = \left( \frac{\Gamma((K - 1)/2 +
    1)}{\pi^{(K - 1)/2}} \right)^{1/(K - 1)}\$\$ where \\K\\ is the
    number of lineages. The factor is below one for 3 to 13 lineages and
    above one from 14.

The same radius is used for every lineage and for every forecast date up
to the horizon, so a date can appear in `forecasts` under more than one
horizon.

Limits of the current implementation:

- The learning rate `gamma_h` is stored but no online update of the
  radius is made. It equals `gamma_0` times \\\max(0, 1 - \hat{R}(h))\\;
  it is zero with `method = "caps_static"`, and `gamma_0` for a horizon
  with fewer than three backtest errors.

- The radius is a conformal quantile multiplied by the two factors
  above, from errors pooled over lineages and overlapping forecast
  origins. The coverage guarantee of split conformal prediction does not
  carry over to it; check empirical coverage, for example with
  [`evaluate_caps`](https://cuiweig.github.io/lineagefreq/reference/evaluate_caps.md).

- The backtest refits the engine with its default settings unless they
  are repeated in `...`, and with the default `origins` it needs at
  least two dates 42 or more days after the first.

- A horizon is left out of `forecasts` without a warning of its own if
  [`forecast()`](https://cuiweig.github.io/lineagefreq/reference/forecast.md)
  fails for it (for example when it is shorter than the interval between
  sampling dates) or if it has fewer than three backtest errors;
  [`backtest()`](https://cuiweig.github.io/lineagefreq/reference/backtest.md)
  warns when it produces no rows at all. If
  [`forecast()`](https://cuiweig.github.io/lineagefreq/reference/forecast.md)
  fails for every horizon, `caps_forecast()` stops with an error.

- `lower_param` and `upper_param` are 95% intervals whatever the value
  of `alpha`.

- The forecasts and the backtest are simulation-based, so results differ
  between calls unless the random seed is set.

## See also

[`evaluate_caps`](https://cuiweig.github.io/lineagefreq/reference/evaluate_caps.md)
to compare coverage on backtest data,
[`conformal_forecast`](https://cuiweig.github.io/lineagefreq/reference/conformal_forecast.md)
and
[`conformal_forecast_joint`](https://cuiweig.github.io/lineagefreq/reference/conformal_forecast_joint.md)
for split conformal intervals,
[`backtest`](https://cuiweig.github.io/lineagefreq/reference/backtest.md).

## Examples

``` r
x <- lfq_data(influenza_h3n2, lineage = clade, date = date,
              count = count, total = total)
fit <- fit_model(x, engine = "mlr")

set.seed(1)
caps <- caps_forecast(fit, x, horizons = 14)
#> [CAPS] Running internal backtest for calibration...
#> [CAPS] Variance ratios: h=14d R=4.43
#> [CAPS] Dimension correction psi(4) = 0.6204
caps
#> 
#> ── CAPS forecast 
#> Method: caps | Alpha: 0.05 | K: 4 lineages
#> Dimension correction psi(4) = 0.6204
#> 
#> h=14d: R_hat=4.433, r_base=0.0371, gamma=0, strategy=variance-ratio, n_cal=64
#> 
#> 8 forecast rows across 1 horizons
caps$forecasts
#> # A tibble: 8 × 10
#>   horizon lineage   target_date predicted lower_param upper_param caps_lower
#>     <int> <chr>     <date>          <dbl>       <dbl>       <dbl>      <dbl>
#> 1      14 2a1b.1    2024-03-17       0.01        0           0.03     0     
#> 2      14 2a1b.2a.1 2024-03-17       0.06        0.02        0.12     0.0370
#> 3      14 2a1b.2a.2 2024-03-17       0.85        0.77        0.92     0.827 
#> 4      14 Other     2024-03-17       0.07        0.03        0.13     0.0470
#> 5      14 2a1b.1    2024-03-24       0.01        0           0.03     0     
#> 6      14 2a1b.2a.1 2024-03-24       0.06        0.02        0.11     0.0370
#> 7      14 2a1b.2a.2 2024-03-24       0.87        0.8         0.93     0.847 
#> 8      14 Other     2024-03-24       0.06        0.02        0.12     0.0370
#> # ℹ 3 more variables: caps_upper <dbl>, caps_radius <dbl>, caps_method <chr>
```
