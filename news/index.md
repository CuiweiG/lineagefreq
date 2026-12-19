# Changelog

## lineagefreq 0.6.0

Versions 0.3.0 to 0.6.0 are development versions on GitHub. None of them
has been released on CRAN, where the current version is 0.2.0.

### New features

- [`conformal_forecast_joint()`](https://cuiweig.github.io/lineagefreq/reference/conformal_forecast_joint.md):
  conformal prediction region for the whole frequency vector, with the
  Aitchison distance as the score.
- [`calibrate_joint()`](https://cuiweig.github.io/lineagefreq/reference/calibrate_joint.md):
  joint calibration diagnostics for backtest output.
- [`evaluate_prospective()`](https://cuiweig.github.io/lineagefreq/reference/evaluate_prospective.md):
  expanding-window evaluation of parametric, static conformal and
  adaptive conformal intervals, with a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method.
- [`caps_forecast()`](https://cuiweig.github.io/lineagefreq/reference/caps_forecast.md)
  and
  [`evaluate_caps()`](https://cuiweig.github.io/lineagefreq/reference/evaluate_caps.md):
  CAPS prediction intervals and their evaluation on backtest data.
  Experimental, with no coverage guarantee; added without a version
  change.

### Changes to existing functions

- `alert_threshold(method = "sprt")`: the test is now a sequential
  probability ratio test on the binomial counts of each lineage, with
  the intercept of the logit trend maximized out under each hypothesis,
  so that sample sizes enter the statistic. The former statistic, a sum
  of logit differences of observed frequencies with unit variance, could
  not reach the alert boundary at the default `delta_1` and raised no
  alert. Results change for every data set: growing lineages are now
  flagged, and `statistic` is on a different scale. `delta_0` and
  `delta_1` are changes in logit frequency per week, not per time point.
  `alpha` and `beta` are nominal error rates; the help page states the
  approximation.
- `alert_threshold(method = "sprt")`: `date` is the date at which the
  test stopped for either hypothesis (formerly the last date unless an
  alert was raised). A lineage with fewer than two time points is
  `"inconclusive"` (formerly `"stable"`), and a test that stops for a
  `delta_1` below `delta_0` reports `"declining"`. The call now fails if
  `delta_1` equals `delta_0`, if `alpha` or `beta` is not in (0, 1), or
  if `alpha + beta` is 1 or more.
- `alert_threshold(method = "sprt")`: counts and totals of several
  locations on a date are added, and a lineage without a row for a date,
  or for one location on a date, has a count of zero there, as
  [`fit_model()`](https://cuiweig.github.io/lineagefreq/reference/fit_model.md)
  reads it. Every lineage is tested on all dates of the data. The CUSUM
  is unchanged and still uses only the rows present.
- `conformal_forecast(method = "aci")`: now runs adaptive conformal
  inference (Gibbs and Candes 2021) for each lineage on one-step-ahead
  forecasts from a rolling origin, with scores on the frequency scale.
  The former code used absolute Pearson residuals as half-widths and
  returned the interval \[0, 1\] in every forecast row. Intervals now
  differ between lineages when the series is long enough to calibrate
  them. A short series can still end on the whole range: on
  `cdc_sarscov2_jn1` (19 dates) at the default settings, 7 of the 9
  lineages do. The model is refitted once per origin, so the call takes
  longer. The online sequence of levels and misses is returned in the
  attribute `"aci"`. The new argument `min_train` sets the first origin.
- [`conformal_forecast()`](https://cuiweig.github.io/lineagefreq/reference/conformal_forecast.md):
  the help page no longer describes the intervals as having exact or
  finite-sample coverage. It states what each method guarantees: nothing
  for `method = "split"` on a time series, and the long-run miss
  frequency of the one-step online sequence for `method = "aci"`.
- [`evaluate_prospective()`](https://cuiweig.github.io/lineagefreq/reference/evaluate_prospective.md):
  the ACI intervals now come from the same code as
  `conformal_forecast(method = "aci")`, one online sequence per lineage
  and horizon. The level is no longer held between 0.001 and 0.5, which
  had kept the interval from reaching the whole range after misses and
  so removed the long-run property of the method; it was also one level
  for all lineages and horizons. The help page states what the ACI path
  provides. ACI intervals are now \[0, 1\] more often, and wider on
  average, on short series.
- [`evaluate_prospective()`](https://cuiweig.github.io/lineagefreq/reference/evaluate_prospective.md):
  the calibration scores of a forecast are the errors of earlier origins
  whose target date is not after the forecast origin, and all lineages
  of an origin use the same ones. Formerly the error of one lineage
  entered the calibration of the next lineage at the same target date,
  and with a horizon longer than the spacing of the dates errors entered
  before their target date. Static conformal results change slightly.
  `min_cal` counts scores, as before; the help page now says so. `gamma`
  and `ci_level` are checked.
- [`evaluate_prospective()`](https://cuiweig.github.io/lineagefreq/reference/evaluate_prospective.md):
  the target of a step is the observed date after the origin that is
  closest to the origin plus the horizon and at most three days from it,
  and the forecast is made for that date itself, so that a forecast is
  scored against an observation of the same day. A step without such a
  date is skipped. Formerly, when the origin plus the horizon was not an
  observed date, the first observed date within three days of it was
  taken, which could be the origin itself, part of the training data:
  with dates two days apart and `horizons = 3` every row was of that
  kind. The forecast scored was the one closest in date among those of a
  single forecast to the largest horizon, which
  [`forecast()`](https://cuiweig.github.io/lineagefreq/reference/forecast.md)
  places on the regular spacing of the training dates; for an observed
  date off that spacing it was a forecast for another day. With weekly
  data, `horizons = 3` stops as before because there is no pair to
  score, and a horizon of 4 days, which failed before, is a forecast 7
  days ahead, scored against the observation of that day.
- [`evaluate_prospective()`](https://cuiweig.github.io/lineagefreq/reference/evaluate_prospective.md):
  each horizon is simulated on its own, with a sequence of random
  numbers that starts at the state of the generator at the call. For a
  given seed the rows of a horizon in `results` are therefore the same
  whatever other horizons are asked for. Formerly the horizons of an
  origin shared one forecast to the largest horizon, so the rows of a
  horizon changed with the other horizons of the call, by simulation
  noise on regularly spaced dates. Results of a call with several
  horizons can differ from earlier ones by that noise. `coverage` and
  `summary` are computed over all horizons, as before.
- [`evaluate_prospective()`](https://cuiweig.github.io/lineagefreq/reference/evaluate_prospective.md):
  the call stops for data with more than one row per date and lineage
  (several locations). Such data ended in an unrelated error with the
  default engine and, with `engine = "hier_mlr"`, were scored against
  the rows of the first location. `horizons` must be positive whole
  numbers; a value given twice is used once (it was run twice and its
  rows were duplicated). In the `summary` element an empty ACI interval
  now enters the mean width and the Winkler score of the ACI row as the
  interval of width zero at the prediction.
- Split conformal radius: `conformal_forecast(method = "split")`, the
  static interval of
  [`evaluate_prospective()`](https://cuiweig.github.io/lineagefreq/reference/evaluate_prospective.md),
  [`conformal_forecast_joint()`](https://cuiweig.github.io/lineagefreq/reference/conformal_forecast_joint.md),
  [`caps_forecast()`](https://cuiweig.github.io/lineagefreq/reference/caps_forecast.md)
  and the split conformal comparison of
  [`evaluate_caps()`](https://cuiweig.github.io/lineagefreq/reference/evaluate_caps.md)
  now take the `ceiling((1 - alpha) * (n + 1))`-th smallest of the `n`
  calibration scores, the order statistic that split conformal
  prediction prescribes. They used the interpolated quantile of
  [`stats::quantile()`](https://rdrr.io/r/stats/quantile.html) at the
  level `ceiling((1 - alpha) * (n + 1)) / n`, which lies between that
  score and the next larger one. Intervals can therefore be slightly
  narrower than before, never wider. When the rank exceeds `n` the
  largest score is used, as before, which is narrower than the rule asks
  for; the help pages say so.
- [`forecast()`](https://cuiweig.github.io/lineagefreq/reference/forecast.md):
  a `horizon` shorter than the spacing of the fitted dates gives a
  forecast for the date `horizon` days after the last one. The call
  failed with `wrong sign in 'by' argument`, also from
  [`conformal_forecast()`](https://cuiweig.github.io/lineagefreq/reference/conformal_forecast.md).
- `growth_advantage(type = "doubling_time")`: when the confidence
  interval of the growth rate contains zero, `lower` and `upper` are now
  the part of the set of doubling times that contains the estimate, from
  `log(2)` over the upper growth bound to `Inf` for a positive estimate
  and from `-Inf` to `log(2)` over the lower growth bound for a negative
  one. Formerly they were the sorted reciprocals of the two growth
  bounds, an interval that did not contain the estimate. An infinite
  bound means that the sign of growth is not determined at the
  confidence level. Results are unchanged when the growth rate interval
  excludes zero. A lineage with a missing growth rate now has `NA` in
  `estimate`, `lower` and `upper` (the call failed), and one with a
  missing standard error has `NA` bounds, as for the other types.
- [`fitness_decomposition()`](https://cuiweig.github.io/lineagefreq/reference/fitness_decomposition.md):
  the immune escape component is now
  `(log S_v - log S_ref) * time_scale / generation_time`, the term that
  the model on the help page implies, where `S` is the susceptible
  fraction and `time_scale` is that of the fit (7 days for the built-in
  engines). It was `log(S_ref / S_v) * generation_time / time_scale`:
  the opposite sign, and multiplied by the generation time in units of
  `time_scale` instead of divided by it. A lineage meeting less immunity
  than the pivot therefore had a negative escape contribution. Immunity
  is now averaged over the dates of the fitted period on the log
  susceptibility scale, lineage by lineage, instead of averaging
  immunity first; cross-immunity is applied per date. A lineage without
  an estimate in the period gives `NA` components and a warning, and the
  pivot without one is an error. The printed output names the scale of
  the components.
- [`selective_pressure()`](https://cuiweig.github.io/lineagefreq/reference/selective_pressure.md):
  new column `pivot`. With `method = "mean"` the summary is the mean
  growth rate relative to the pivot of the fit, so its sign and level
  depend on which lineage is the pivot and series are comparable only
  between fits with the same one; the help page says so and no longer
  reads the sign as a property of the epidemic. `method = "variance"`
  does not depend on the pivot. The values returned are unchanged.
- `fit_model(engine = "hier_mlr")`: every location is now fitted with
  one common pivot. With `pivot = NULL` it is chosen from the data of
  all locations together by the rule of the MLR engine. Formerly each
  location chose its own pivot and the pooling then averaged growth
  rates measured against different reference lineages; the pooled
  estimates of such a fit were wrong. A pivot without sequences in a
  location that has reliable time points is now an error naming that
  location.
- [`lfq_data()`](https://cuiweig.github.io/lineagefreq/reference/lfq_data.md):
  a `total` column is kept when duplicate rows are aggregated (the call
  failed with a size error before), and so is any other column that has
  one value within every set of duplicates; a column whose values differ
  within a set is dropped and the warning names it. A supplied `total`
  must now have one value per time point and must not be below the sum
  of the counts there, which would give frequencies above 1; both are
  errors naming the dates. A missing value in `total` is an error naming
  the dates as well; it used to pass the checks and stop the call with
  `missing value where TRUE/FALSE needed`.
- [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`glance()`](https://generics.r-lib.org/reference/glance.html) and
  [`augment()`](https://generics.r-lib.org/reference/augment.html) are
  registered as S3 methods and re-exported from the generics package, so
  `tidy(fit)` works with lineagefreq alone and with broom attached. They
  were exported as plain functions, so only `tidy.lfq_fit(fit)` worked
  without broom. Calls by the full method name still work. generics is a
  new import.
- [`fit_model()`](https://cuiweig.github.io/lineagefreq/reference/fit_model.md)
  with `engine = "mlr"` or `"piantham"`: the estimates are now the
  maximum likelihood estimates to numerical precision. The BFGS result
  is followed by Newton steps with the analytic gradient and Hessian,
  and the covariance matrix is the inverse of that Hessian. Formerly the
  fit ended with BFGS on finite-difference gradients, which stopped
  short of the maximum when counts were large: on the three bundled data
  sets, with the default pivot, the intercepts were off by up to 0.015,
  the growth rates by up to 0.0011 per week, the standard errors by up
  to 0.07% and the log-likelihood by up to 0.008; on the shorter windows
  of these data that
  [`backtest()`](https://cuiweig.github.io/lineagefreq/reference/backtest.md)
  fits, by up to 0.05, 0.002 per week and 0.3%. A fit whose likelihood
  has no maximum, such as one with a lineage that has no sequences in
  the window, is returned as before: the Newton steps do not converge
  there and the BFGS result is kept. Its values for such a lineage are
  not meaningful, as before. New tests compare coefficients, standard
  errors, fitted frequencies and log-likelihood with
  [`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html) (its
  iteration limit and tolerances raised) on the bundled data and on
  simulated counts, to an absolute tolerance of 1e-6 for coefficients
  and fitted frequencies and a relative tolerance of 1e-6 for standard
  errors. Everything computed from an MLR fit, including the fits of
  `engine = "hier_mlr"`, changes by amounts of that size: on the bundled
  data the growth rates move by up to about 0.0011 per week, so results
  obtained with earlier builds of 0.6.0 differ in later digits. When the
  Newton steps converge, `convergence` is 0 and no warning is given,
  whatever the BFGS stage reported; the warning
  `Optimizer did not converge` is raised only when neither stage
  converged.
- [`fit_model()`](https://cuiweig.github.io/lineagefreq/reference/fit_model.md):
  `ci_method`, which was accepted and ignored, now has an effect in the
  MLR engine. `ci_method = "quasi"` multiplies the covariance matrix by
  the Pearson dispersion estimate, the Pearson chi-square statistic of
  the fit divided by (time points - 2) \* (lineages - 1), when that
  estimate is above 1; it is not applied to an estimate of 1 or less,
  nor without residual degrees of freedom. A lineage without any
  sequence in the fitted window is not counted among the lineages. Point
  estimates, log-likelihood, AIC and BIC are unchanged. With two
  lineages the dispersion estimate equals that of
  `glm(family = quasibinomial)`, and so does the scaled covariance
  matrix when the estimate is above 1. In a simulation with
  Dirichlet-multinomial counts of four times the multinomial variance
  (150 series of 12 dates), the 95% intervals of the growth rates
  covered the truth in 95% of cases with `ci_method = "quasi"` and in
  68% with the default. This is a single variance inflation factor, not
  an overdispersed likelihood; it also grows with lack of fit, and it is
  unreliable when expected counts are below 1, which gives a warning. On
  `cdc_sarscov2_jn1` and `cdc_ba2_transition` the estimate is in the
  hundreds or far larger for those two reasons and should not be used;
  on `sarscov2_us_2022` it is 0.88, so nothing is applied. See the help
  page of
  [`fit_model()`](https://cuiweig.github.io/lineagefreq/reference/fit_model.md).
  A value of `ci_method` other than `"wald"` or `"quasi"` is now an
  error, and `engine = "hier_mlr"` accepts `"wald"` only: with `"quasi"`
  it would scale the fits of the single locations and still report Wald
  intervals for the pooled fit. The default, `"wald"`, is as before.
- [`fit_model()`](https://cuiweig.github.io/lineagefreq/reference/fit_model.md):
  MLR fits store `dispersion`, `df_residual` and `vcov_scale` for either
  `ci_method`.
  [`glance()`](https://generics.r-lib.org/reference/glance.html) has the
  new columns `ci_method`, `dispersion`, `df.residual` and `vcov_scale`
  (`NA` for engines without a dispersion estimate), and
  [`summary()`](https://rdrr.io/r/base/summary.html) prints the
  dispersion and whether the covariance matrix was scaled.
- nnet is a new suggested package, used in tests only.
- [`calibrate()`](https://cuiweig.github.io/lineagefreq/reference/calibrate.md)
  leaves out forecast-observation pairs whose prediction interval has
  zero width, since no PIT value is defined for them, and reports how
  many in the new `n_excluded`; pairs with a missing value are left out
  in the same way. Zero-width pairs used to get a PIT of 0, 0.5 or 1
  from a near-zero scale. When PIT values are tied, the
  Kolmogorov-Smirnov test uses the asymptotic p-value without a warning,
  and `ks_test$ties` and [`print()`](https://rdrr.io/r/base/print.html)
  say that the p-value is approximate.

### Documentation

- [`?cdc_sarscov2_jn1`](https://cuiweig.github.io/lineagefreq/reference/cdc_sarscov2_jn1.md)
  and
  [`?cdc_ba2_transition`](https://cuiweig.github.io/lineagefreq/reference/cdc_ba2_transition.md)
  describe how the two tables were built. The source gives weighted
  proportion estimates, not sequence counts; `count` is the share of a
  lineage group times a nominal total of 8,000 per date, so standard
  errors and intervals of a model fitted to it follow from that number
  and say nothing about the precision of the published estimates. The
  help pages no longer call the tables real surveillance data,
  `cdc_ba2_transition` is described as weekly rather than biweekly, the
  lineage groups are listed as they are in the data, and both give the
  dataset identifier of the source.

### Other changes

- [`lfq_stan_available()`](https://cuiweig.github.io/lineagefreq/reference/lfq_stan_available.md)
  no longer passes on the warning from CmdStanR when the `CMDSTAN`
  environment variable points to a missing directory.
- `citation("lineagefreq")` gives the package DOI and the methods paper
  by Abousamra, Figgins and Bedford (2024).
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on the output
  of
  [`evaluate_prospective()`](https://cuiweig.github.io/lineagefreq/reference/evaluate_prospective.md)
  formats its percentage axes without the scales package, which is only
  suggested.
- Removed the `calibration-and-conformal` and `validation-report`
  vignettes and the files in `inst/extdata/engine_comparison/` and
  `inst/validation/`.

## lineagefreq 0.5.1

Not on CRAN.

- [`score_forecasts()`](https://cuiweig.github.io/lineagefreq/reference/score_forecasts.md):
  the standard deviation derived from the interval width for `"crps"`,
  `"log_score"`, `"dss"` and `"calibration"` now has a floor of 0.001
  instead of 1e-10.
- New vignette `validation-report` (removed in 0.6.0).

## lineagefreq 0.5.0

Not on CRAN.

### New features

- [`surveillance_value()`](https://cuiweig.github.io/lineagefreq/reference/surveillance_value.md):
  expected value of information from additional sequences, with a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method.
- [`adaptive_design()`](https://cuiweig.github.io/lineagefreq/reference/adaptive_design.md):
  allocation of sequencing capacity across regions by Thompson sampling
  or UCB.
- [`detection_horizon()`](https://cuiweig.github.io/lineagefreq/reference/detection_horizon.md):
  number of periods until an emerging variant is detected at a given
  sequencing volume.
- [`alert_threshold()`](https://cuiweig.github.io/lineagefreq/reference/alert_threshold.md):
  sequential detection of emerging lineages by SPRT or CUSUM.
- [`surveillance_dashboard()`](https://cuiweig.github.io/lineagefreq/reference/surveillance_dashboard.md):
  multi-panel summary of a fit, its data and an optional backtest.
- New vignette `surveillance-optimization`.

## lineagefreq 0.4.0

Not on CRAN.

### New features

- [`immune_landscape()`](https://cuiweig.github.io/lineagefreq/reference/immune_landscape.md):
  population immunity estimates by lineage and date.
- [`fitness_decomposition()`](https://cuiweig.github.io/lineagefreq/reference/fitness_decomposition.md):
  splits the growth advantage into intrinsic transmissibility and immune
  escape, with [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  and
  [`tidy.fitness_decomposition()`](https://cuiweig.github.io/lineagefreq/reference/tidy.fitness_decomposition.md).
- [`selective_pressure()`](https://cuiweig.github.io/lineagefreq/reference/selective_pressure.md):
  population-level selective pressure from a fitted model.
- [`fit_dms_prior()`](https://cuiweig.github.io/lineagefreq/reference/fit_dms_prior.md):
  penalised multinomial logistic regression with Deep Mutational
  Scanning scores as priors.
- New vignette `immune-aware-fitness`.

## lineagefreq 0.3.0

Not on CRAN.

### New features

- [`calibrate()`](https://cuiweig.github.io/lineagefreq/reference/calibrate.md):
  PIT values, reliability diagram and uniformity test for backtest
  output and forecasts, with a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method.
- [`recalibrate()`](https://cuiweig.github.io/lineagefreq/reference/recalibrate.md):
  isotonic or Platt recalibration of forecast intervals.
- [`conformal_forecast()`](https://cuiweig.github.io/lineagefreq/reference/conformal_forecast.md):
  split conformal and adaptive conformal (ACI) prediction intervals.
- New vignette `calibration-and-conformal` (removed in 0.6.0).

### Changes to existing functions

- [`score_forecasts()`](https://cuiweig.github.io/lineagefreq/reference/score_forecasts.md)
  gains the metrics `"crps"`, `"log_score"`, `"dss"` and
  `"calibration"`, computed under a Gaussian approximation, and returns
  all eight metrics by default (four in 0.2.0).

## lineagefreq 0.2.0

CRAN release: 2026-04-03

### New features

- **Pipe-friendly API**:
  [`lfq_fit()`](https://cuiweig.github.io/lineagefreq/reference/lfq_fit.md),
  [`lfq_advantage()`](https://cuiweig.github.io/lineagefreq/reference/lfq_advantage.md),
  [`lfq_forecast()`](https://cuiweig.github.io/lineagefreq/reference/lfq_forecast.md),
  [`lfq_score()`](https://cuiweig.github.io/lineagefreq/reference/lfq_score.md)
  enable tidyverse-style chaining with `|>`.
- **Engine registry**:
  [`register_engine()`](https://cuiweig.github.io/lineagefreq/reference/register_engine.md)
  /
  [`unregister_engine()`](https://cuiweig.github.io/lineagefreq/reference/unregister_engine.md)
  allow third-party packages to register custom modeling engines,
  similar to the parsnip engine system.
- **[`lfq_summary()`](https://cuiweig.github.io/lineagefreq/reference/lfq_summary.md)**:
  One-row-per-lineage overview combining growth rates, confidence
  intervals, and relative Rt in a single tibble.
- **[`as.data.frame.lfq_data()`](https://cuiweig.github.io/lineagefreq/reference/as.data.frame.lfq_data.md)**:
  Clean tibble export for interoperability.

### Improvements

- [`fit_model()`](https://cuiweig.github.io/lineagefreq/reference/fit_model.md)
  now accepts both built-in and registered engine names.
- [`lfq_engines()`](https://cuiweig.github.io/lineagefreq/reference/lfq_engines.md)
  lists all available engines including custom registrations.
- 251 unit tests (up from 243 in v0.1.0).

## lineagefreq 0.1.0

- Initial CRAN release.
