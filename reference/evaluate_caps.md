# Evaluate CAPS coverage on backtest data

Compares three sets of prediction intervals on the later origins of a
rolling-origin backtest: the parametric intervals stored in `bt`, split
conformal intervals calibrated on the earlier origins, and the CAPS
intervals given by `caps`. Coverage, mean width and Winkler score are
reported by horizon. The interface is experimental and may change.

## Usage

``` r
evaluate_caps(caps, bt)
```

## Arguments

- caps:

  A `caps_forecast` object from
  [`caps_forecast`](https://cuiweig.github.io/lineagefreq/reference/caps_forecast.md).
  It supplies the horizons, `alpha` and the radius for each horizon.

- bt:

  An `lfq_backtest` object from
  [`backtest`](https://cuiweig.github.io/lineagefreq/reference/backtest.md)
  that covers the horizons of `caps`. Rows are not filtered by engine,
  so it should hold one engine, the one used for `caps`.

## Value

A tibble with one row per horizon and columns:

- `horizon`:

  Forecast horizon in days.

- `R_hat`:

  Variance ratio stored in `caps`.

- `para_cov`, `para_width`, `para_winkler`:

  Coverage, mean width and Winkler score of the parametric intervals in
  `bt`.

- `conf_cov`, `conf_width`, `conf_winkler`:

  The same for the split conformal intervals.

- `caps_cov`, `caps_width`, `caps_winkler`:

  The same for the CAPS intervals.

- `n_test`:

  Number of test rows, one per origin and lineage.

A horizon is left out if it has fewer than three calibration or test
rows, or no radius in `caps`. If no horizon remains the tibble is empty.

## Details

The origins in `bt` are sorted by date. The first 60% (rounded down)
form the calibration set and the rest the test set. All statistics are
computed on the test rows of each horizon, pooled over origins and
lineages. Coverage is the share of rows whose observed frequency lies
inside the interval, so it is marginal and not simultaneous across
lineages.

- Parametric: `lower` and `upper` as stored in `bt`.
  [`backtest()`](https://cuiweig.github.io/lineagefreq/reference/backtest.md)
  computes 95% intervals, so these match the nominal level only when
  `alpha` is 0.05.

- Split conformal: `predicted` plus or minus the \\k\\-th smallest of
  the \\n\\ absolute calibration errors, with \\k = \lceil
  (1-\alpha)(n+1) \rceil\\ (the largest error when \\k\\ exceeds \\n\\),
  clipped to \\\[0, 1\]\\.

- CAPS: `predicted` plus or minus `r_base * psi_K` from `caps`, clipped
  to \\\[0, 1\]\\.

The CAPS radius was estimated by
[`caps_forecast()`](https://cuiweig.github.io/lineagefreq/reference/caps_forecast.md)
from its own backtest over all origins of the data it was given. If `bt`
comes from the same data, the test origins contributed to that radius,
whereas the split conformal radius uses the calibration origins only.
The CAPS columns are therefore not an out-of-sample evaluation.

The Winkler score of an interval is its width plus \\2 / \alpha\\ times
the distance by which the observation falls outside it, averaged over
the test rows. Lower is better. `alpha` is taken from `caps` for all
three intervals.

## See also

[`caps_forecast`](https://cuiweig.github.io/lineagefreq/reference/caps_forecast.md),
[`backtest`](https://cuiweig.github.io/lineagefreq/reference/backtest.md),
[`score_forecasts`](https://cuiweig.github.io/lineagefreq/reference/score_forecasts.md)
for other accuracy measures,
[`evaluate_prospective`](https://cuiweig.github.io/lineagefreq/reference/evaluate_prospective.md)
for an expanding-window evaluation of conformal intervals.

## Examples

``` r
x <- lfq_data(influenza_h3n2, lineage = clade, date = date,
              count = count, total = total)
fit <- fit_model(x, engine = "mlr")

# Every second date as a forecast origin keeps the example short.
set.seed(1)
caps <- caps_forecast(fit, x, horizons = 14, origins = 2)
#> [CAPS] Running internal backtest for calibration...
#> [CAPS] Variance ratios: h=14d R=5.88
#> [CAPS] Dimension correction psi(4) = 0.6204
bt <- backtest(x, engines = "mlr", horizons = 14, origins = 2)
# caps is calibrated on x too, so the CAPS columns are in-sample (see Details).
evaluate_caps(caps, bt)
#> # A tibble: 1 × 12
#>   horizon R_hat para_cov para_width para_winkler conf_cov conf_width
#>     <dbl> <dbl>    <dbl>      <dbl>        <dbl>    <dbl>      <dbl>
#> 1      14  5.88        1      0.124        0.124    0.938     0.0627
#> # ℹ 5 more variables: conf_winkler <dbl>, caps_cov <dbl>, caps_width <dbl>,
#> #   caps_winkler <dbl>, n_test <int>
```
