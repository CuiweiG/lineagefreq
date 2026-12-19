# Pseudo-Prospective Evaluation of Conformal Prediction

Simulates real-time deployment on a rolling origin: at each origin the
model is fitted to the data up to that date, and the conformal intervals
of its forecast are calibrated on the errors of earlier forecasts whose
target date has already been observed. The calibration set expands over
time and holds no error from a date after the origin.

## Usage

``` r
evaluate_prospective(
  data,
  engine = "mlr",
  horizons = c(7L, 14L),
  min_train = 42L,
  min_cal = 5L,
  ci_level = 0.95,
  gamma = 0.05,
  ...
)
```

## Arguments

- data:

  An `lfq_data` object.

- engine:

  Character; estimation engine (default `"mlr"`).

- horizons:

  Forecast horizons in days, positive whole numbers (default
  `c(7L, 14L)`). They are used in increasing order, each value once.

- min_train:

  Integer; minimum training window in days (default 42).

- min_cal:

  Integer; minimum number of calibration scores before conformal
  intervals are computed (default 5). Every earlier origin gives one
  score per lineage, so with five or more lineages one earlier origin is
  enough. The call needs at least `min_cal + 1` origins.

- ci_level:

  Numeric in (0,1); nominal coverage (default 0.95).

- gamma:

  Numeric; step size of the ACI update (default 0.05).

- ...:

  Passed to
  [`fit_model()`](https://cuiweig.github.io/lineagefreq/reference/fit_model.md).

## Value

An `lfq_prospective` S3 object (list) with:

- results:

  Tibble with one row per origin, horizon and lineage: origin_date,
  target_date, horizon, lineage, predicted, observed, lower_param,
  upper_param, lower_static, upper_static, lower_aci, upper_aci,
  radius_static, radius_aci, alpha_aci (the ACI level used for the row),
  n_cal (the number of calibration scores), and the coverage indicators
  and widths of the three intervals.

- coverage:

  Tibble summarizing cumulative coverage by method (parametric, static
  conformal, ACI) at each step.

- summary:

  Tibble with method, overall coverage, mean width, Winkler score, over
  the rows for which intervals were issued. An empty ACI interval is
  counted as not covered and enters the mean width and the Winkler score
  of the ACI row as the interval of width zero at the prediction. In
  `results` its bounds and its width are `NA`.

- n_origins:

  Total number of evaluation origins.

## Details

A step is one origin \\t_i\\ and one horizon \\h\\:

1.  Fit the model on data up to \\t_i\\ and forecast the frequencies at
    the target date: the observed date after \\t_i\\ that is closest to
    \\t_i + h\\ and at most three days from it (the earlier one of two
    equally close dates). See the paragraph on target dates below.

2.  The calibration scores are the absolute forecast errors of the
    earlier steps with the same horizon whose target date is not after
    \\t_i\\. Intervals are computed once there are `min_cal` of them,
    counted over all lineages.

3.  Static conformal: the radius is the \\k\\-th smallest of the \\n\\
    calibration scores of all lineages, with \\k = \lceil
    (1-\alpha)(n+1) \rceil\\, the order statistic of split conformal
    prediction; no value between two scores is taken. When \\k\\ exceeds
    \\n\\, that is when \\(1-\alpha)(1+1/n) \> 1\\, the largest score is
    used. The interval is then narrower than that rule asks for, which
    would be the whole range; at the default `ci_level` this is the case
    with fewer than 19 scores. Every lineage of a step has the same
    radius.

4.  ACI: for each lineage, radius = empirical \\(1-\alpha_t)\\ quantile
    of the calibration scores of that lineage, by the rule of
    [`conformal_forecast`](https://cuiweig.github.io/lineagefreq/reference/conformal_forecast.md).
    The interval is the whole range \\\[0, 1\]\\ when \\\alpha_t \le 0\\
    or the lineage has no score yet, and empty (bounds `NA`, counted as
    not covered) when \\\alpha_t \ge 1\\.

5.  Compare the intervals with the observed frequencies.

**Target dates.** The tolerance of three days lets a series whose dates
are a day or two off a regular spacing be evaluated: the observed date
has to lie within three days of \\t_i + h\\. It is never the origin or a
date before it, and a step without such a date is skipped. The forecast
is made for the observed date itself, whether or not that date lies on
the regular spacing on which
[`forecast`](https://cuiweig.github.io/lineagefreq/reference/forecast.md)
places its dates, so a forecast is always scored against an observation
of the same day. With weekly data a horizon of 4 days is therefore a
forecast 7 days ahead, scored against the observation of that day, while
a horizon of 3 days gives no pairs and the call stops with an error. The
column `horizon` holds the horizon asked for and `target_date` the
observed date; the days from `origin_date` to `target_date`, which is
how far ahead the forecast looks, can differ from `horizon` by up to
three.

**What the ACI path provides.** A separate level is kept for each
lineage and horizon, as in
[`conformal_forecast`](https://cuiweig.github.io/lineagefreq/reference/conformal_forecast.md).
It starts at \\\alpha = 1 -\\ `ci_level` and follows the update of Gibbs
and Candes (2021), \$\$\alpha\_{t+1} = \alpha_t + \gamma (\alpha -
\mathrm{err}\_t),\$\$ applied once the target date of step \\t\\ is not
after the current origin. Here \\\mathrm{err}\_t = 1\\ if the observed
frequency of the lineage lies outside its ACI interval at step \\t\\,
and 0 otherwise. The level and the calibration scores at an origin
therefore use only outcomes observed by that origin; no later
observation enters an interval. The level is not restricted to a range;
it has to be able to pass 0 and 1 for the following to hold.

The guarantee is stated for immediate feedback only, that is, one step
ahead: the outcome of every step is known before the next interval of
that horizon is issued, which is the case when the horizon is not longer
than the spacing of the dates. Then, for the \\T\\ steps of a lineage at
a horizon and for any data, \$\$\Bigl\| \frac{1}{T} \sum\_{t=1}^{T}
\mathrm{err}\_t - \alpha \Bigr\| \le \frac{\max(\alpha, 1 - \alpha) +
\gamma} {\gamma T}\$\$ (Gibbs and Candes 2021, Proposition 4.1): a bound
on the long-run miss rate of each lineage. For longer horizons the
outcome of a step is known only after further intervals have been
issued, so that the update uses delayed feedback. No bound is stated for
that case.

The bound concerns the frequency of misses along the sequence of one
lineage at one horizon. The ACI coverage in the `summary` element is one
minus the share of missed rows over all lineages and horizons, a
weighted mean of these frequencies. It is not a coverage probability for
a single interval, and nothing is claimed for all lineages of a date at
once. The bound is loose for short series: it is below \\\alpha\\ only
when \\\gamma T\\ exceeds about \\1 / \alpha\\. The procedure reaches
its long-run frequency by moving the level a long way after each miss:
with the default `ci_level` and `gamma`, two misses close together give
\\\alpha_t \le 0\\ and the interval \\\[0, 1\]\\ until enough covered
steps have followed. On the short series that are usual for lineage data
the level swings so much that the ACI intervals are often the whole
range \\\[0, 1\]\\ or, mainly with a large `gamma`, empty. The static
conformal interval is then the more useful summary of forecast error,
although it has no such property: frequencies at successive dates are
not exchangeable, so the coverage result for split conformal prediction
applies neither to it nor to the parametric interval.

The prediction of a step is the median of the simulation behind
[`forecast`](https://cuiweig.github.io/lineagefreq/reference/forecast.md),
run for the target date; set a seed before the call to reproduce a
result. Each horizon is simulated with a sequence of random numbers of
its own, and all sequences start at the state of the generator at the
call. For a given seed the rows of a horizon in `results` are therefore
the same whatever other horizons are evaluated with it; `coverage` and
`summary` are computed over all horizons of the call. Data with more
than one row per date and lineage (locations) are not supported, and the
call stops for them.

This differs from
[`conformal_forecast()`](https://cuiweig.github.io/lineagefreq/reference/conformal_forecast.md),
which returns one forecast with conformal intervals. Here, the
calibration set expands over time, mimicking a surveillance agency
accumulating validation data.

## References

Gibbs I, Candes E (2021). Adaptive conformal inference under
distribution shift. *Advances in Neural Information Processing Systems*,
34.
