# Changelog

## lineagefreq 0.6.0 (development version)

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

### Other changes

- `citation("lineagefreq")` gives the package DOI and the methods paper
  by Abousamra, Figgins and Bedford (2024).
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
