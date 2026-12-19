# Conformal prediction intervals for lineage frequencies

Replaces the parametric intervals of
[`forecast`](https://cuiweig.github.io/lineagefreq/reference/forecast.md)
by intervals whose half-width is an empirical quantile of absolute
forecast errors on the frequency scale. Two methods are available: a
split of the series into a fitting part and a calibration part, and
adaptive conformal inference (ACI) on one-step-ahead forecasts from a
rolling origin. Neither method gives a finite-sample coverage guarantee
for the returned multi-step forecast; Details states what each one does
and does not provide.

## Usage

``` r
conformal_forecast(
  fit,
  data,
  horizon = 28L,
  ci_level = 0.95,
  method = c("split", "aci"),
  cal_fraction = 0.3,
  gamma = 0.05,
  seed = NULL,
  min_train = 42L
)
```

## Arguments

- fit:

  An `lfq_fit` object (any engine).

- data:

  The `lfq_data` object used to fit the model.

- horizon:

  Number of days to forecast. Default 28.

- ci_level:

  Target coverage level. Default 0.95.

- method:

  Conformal method: `"split"` (default) for split conformal prediction,
  or `"aci"` for adaptive conformal inference.

- cal_fraction:

  Fraction of the dates, taken from the end of the series, that forms
  the calibration set (split conformal only). Default 0.3.

- gamma:

  Step size of the adaptive conformal inference update (ACI only).
  Default 0.05. Larger values react faster to misses and give less
  stable interval widths.

- seed:

  Random seed, set before the simulation in
  [`forecast`](https://cuiweig.github.io/lineagefreq/reference/forecast.md)
  that gives the point forecasts. Default `NULL`.

- min_train:

  Minimum number of days between the first date and a forecast origin of
  the rolling-origin step (ACI only). Default 42, as in
  [`backtest`](https://cuiweig.github.io/lineagefreq/reference/backtest.md).

## Value

An `lfq_forecast` object in which `.lower` and `.upper` of the forecast
rows are the conformal bounds, clipped to \\\[0, 1\]\\. The object is
compatible with
[`autoplot`](https://ggplot2.tidyverse.org/reference/autoplot.html) and
other forecast methods.

For `method = "aci"` the object has an attribute `"aci"`, a list with

- trajectory:

  A tibble with one row per lineage and step of the online sequence:
  `lineage`, `step`, `origin_date`, `target_date`, `predicted`,
  `observed`, `score`, `alpha_t`, `radius`, `lower`, `upper` and `err`.

- final:

  A tibble with one row per lineage: the level `alpha` and the
  half-width `radius` used for the forecast rows, and the number of
  scores `n_scores`.

- alpha:

  The target miss rate, `1 - ci_level`.

- gamma:

  The step size.

## Details

**Split method.** The last `cal_fraction` of the dates form the
calibration set. The model is refitted to the earlier dates, and the
scores are the absolute differences between observed and predicted
frequencies on the calibration dates, pooled over lineages and over
dates that lie one to several steps beyond the end of the fitting part.
The half-width is the \\k\\-th smallest of the \\n\\ scores, with \\k =
\lceil (1 - \alpha)(n + 1) \rceil\\ and \\\alpha = 1 -\\ `ci_level`; no
value between two scores is taken. When \\k\\ exceeds \\n\\, that is
when \\(1 - \alpha)(1 + 1/n) \> 1\\, the largest score is used. The
interval is then narrower than that rule asks for, which would be the
whole range; at the default `ci_level` this is the case with fewer than
19 scores. The half-width is applied to every lineage and every forecast
date of the model fitted to all the data.

Split conformal prediction covers a new observation with probability at
least \\1 - \alpha\\ when the calibration scores and the score of the
new observation are exchangeable (Vovk et al. 2005). That condition is
not met here: frequencies at successive dates are not exchangeable, the
calibration errors and the returned forecast come from different fits,
and the scores mix lineages and horizons. The intervals therefore have
no coverage guarantee. Their width is taken from recent out-of-sample
errors, and their coverage on a given data set has to be checked
empirically.

**Adaptive conformal inference** (Gibbs and Candes 2021). Every date
that lies at least `min_train` days after the first date, except the
last date, is used as a forecast origin: the model is refitted to the
data up to the origin and predicts the frequencies at the next observed
date. For each lineage this gives a sequence of out-of-sample
predictions \\\hat y_t\\, observations \\y_t\\ and scores \\s_t =
\|y_t - \hat y_t\|\\, \\t = 1, \ldots, T\\. Starting from \\\alpha_1 =
\alpha\\, step \\t\\

1.  issues the interval \\\hat y_t \pm q_t\\, where \\q_t\\ is the
    empirical \\(1 - \alpha_t)\\ quantile of the earlier scores \\s_1,
    \ldots, s\_{t-1}\\ (the smallest score with at least that fraction
    of them at or below it);

2.  sets \\\mathrm{err}\_t = 1\\ if \\y_t\\ lies outside the interval
    and \\\mathrm{err}\_t = 0\\ otherwise;

3.  updates \\\alpha\_{t+1} = \alpha_t + \gamma (\alpha -
    \mathrm{err}\_t)\\.

The interval is the whole range \\\[0, 1\]\\ when \\\alpha_t \le 0\\,
and also at \\t = 1\\, when there are no earlier scores. It is empty
when \\\alpha_t \ge 1\\; then \\\mathrm{err}\_t = 1\\ and the bounds are
`NA`. The forecast rows of a lineage use the last level,
\\\alpha\_{T+1}\\, and all \\T\\ scores of that lineage by the same
rule. The predictions of the online sequence are the frequencies of the
refitted model at the target date; the forecast rows are centered on the
forecast median, which comes from a simulation. The refits use the
engine and the pivot of `fit` and otherwise the default settings of
[`fit_model`](https://cuiweig.github.io/lineagefreq/reference/fit_model.md)
(and the generation time of a `"piantham"` fit); an origin whose refit
fails is left out. Data with several rows per date and lineage
(locations) are not supported.

What ACI guarantees is a property of the recorded online sequence, for
any sequence of data and without distributional assumptions: \$\$\Bigl\|
\frac{1}{T} \sum\_{t=1}^{T} \mathrm{err}\_t - \alpha \Bigr\| \le
\frac{\max(\alpha_1, 1 - \alpha_1) + \gamma} {\gamma T}\$\$ (Gibbs and
Candes 2021, Proposition 4.1). The long-run frequency of misses of the
one-step-ahead intervals of each lineage approaches \\\alpha\\. The
bound is loose for short series: it is below \\\alpha\\ only when
\\\gamma T\\ exceeds about \\1 / \alpha\\.

ACI does not give the following. It makes no statement about the
coverage probability of a single interval, and it gives no finite-sample
coverage for the returned forecast: the forecast extends over several
steps, while the scores and the bound concern one step ahead. Lineage
frequencies over time are not exchangeable, so the coverage result for
split conformal prediction does not apply either. The procedure reaches
its long-run miss frequency by widening the interval after misses. With
the default `ci_level` and `gamma`, a miss lowers \\\alpha_t\\ by 0.0475
and a covered step raises it by 0.0025, so two misses close together
give \\\alpha_t \le 0\\ and the interval \\\[0, 1\]\\ until enough
covered steps have followed. A short series can therefore end with
whole-range intervals for some lineages.

## References

Vovk V, Gammerman A, Shafer G (2005). *Algorithmic Learning in a Random
World*. Springer.

Gibbs I, Candes E (2021). Adaptive conformal inference under
distribution shift. *Advances in Neural Information Processing Systems*,
34.

## See also

[`forecast`](https://cuiweig.github.io/lineagefreq/reference/forecast.md)
for parametric prediction intervals,
[`calibrate`](https://cuiweig.github.io/lineagefreq/reference/calibrate.md)
for calibration diagnostics.

## Examples

``` r
# \donttest{
sim <- simulate_dynamics(n_lineages = 3,
  advantages = c("A" = 1.2, "B" = 0.8),
  n_timepoints = 20, seed = 1)
fit <- fit_model(sim, engine = "mlr")
fc_conf <- conformal_forecast(fit, sim, horizon = 21)
fc_conf
#> 
#> ── Lineage frequency forecast 
#> Engine: mlr
#> Forecast start: 2027-05-02 | Horizon: 21 days
#> CI level: 95%
#> 60 fitted + 9 forecast rows
#> 
#> # A tibble: 69 × 6
#>    .date      .lineage .median .lower .upper .type 
#>    <date>     <chr>      <dbl>  <dbl>  <dbl> <chr> 
#>  1 2026-12-19 A          0.341  0.341  0.341 fitted
#>  2 2026-12-19 B          0.324  0.324  0.324 fitted
#>  3 2026-12-19 ref        0.335  0.335  0.335 fitted
#>  4 2026-12-26 A          0.408  0.408  0.408 fitted
#>  5 2026-12-26 B          0.257  0.257  0.257 fitted
#>  6 2026-12-26 ref        0.335  0.335  0.335 fitted
#>  7 2027-01-02 A          0.476  0.476  0.476 fitted
#>  8 2027-01-02 B          0.198  0.198  0.198 fitted
#>  9 2027-01-02 ref        0.326  0.326  0.326 fitted
#> 10 2027-01-09 A          0.541  0.541  0.541 fitted
#> # ℹ 59 more rows

# Adaptive conformal inference; the online sequence is kept
fc_aci <- conformal_forecast(fit, sim, horizon = 21, method = "aci")
attr(fc_aci, "aci")$final
#> # A tibble: 3 × 4
#>   lineage  alpha  radius n_scores
#>   <chr>    <dbl>   <dbl>    <int>
#> 1 A       0.0825 0.0187        13
#> 2 B       0.0825 0.00804       13
#> 3 ref     0.0325 0.0208        13
# }
```
