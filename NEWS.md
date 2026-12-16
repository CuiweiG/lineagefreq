# lineagefreq 0.6.0 (development version)

Versions 0.3.0 to 0.6.0 are development versions on GitHub. None of
them has been released on CRAN, where the current version is 0.2.0.

## New features

* `conformal_forecast_joint()`: conformal prediction region for the
  whole frequency vector, with the Aitchison distance as the score.
* `calibrate_joint()`: joint calibration diagnostics for backtest
  output.
* `evaluate_prospective()`: expanding-window evaluation of parametric,
  static conformal and adaptive conformal intervals, with a `plot()`
  method.
* `caps_forecast()` and `evaluate_caps()`: CAPS prediction intervals and
  their evaluation on backtest data. Experimental, with no coverage
  guarantee; added without a version change.

## Other changes

* `citation("lineagefreq")` gives the package DOI and the methods paper
  by Abousamra, Figgins and Bedford (2024).
* Removed the `calibration-and-conformal` and `validation-report`
  vignettes and the files in `inst/extdata/engine_comparison/` and
  `inst/validation/`.

# lineagefreq 0.5.1

Not on CRAN.

* `score_forecasts()`: the standard deviation derived from the interval
  width for `"crps"`, `"log_score"`, `"dss"` and `"calibration"` now has
  a floor of 0.001 instead of 1e-10.
* New vignette `validation-report` (removed in 0.6.0).

# lineagefreq 0.5.0

Not on CRAN.

## New features

* `surveillance_value()`: expected value of information from additional
  sequences, with a `plot()` method.
* `adaptive_design()`: allocation of sequencing capacity across regions
  by Thompson sampling or UCB.
* `detection_horizon()`: number of periods until an emerging variant is
  detected at a given sequencing volume.
* `alert_threshold()`: sequential detection of emerging lineages by SPRT
  or CUSUM.
* `surveillance_dashboard()`: multi-panel summary of a fit, its data and
  an optional backtest.
* New vignette `surveillance-optimization`.

# lineagefreq 0.4.0

Not on CRAN.

## New features

* `immune_landscape()`: population immunity estimates by lineage and
  date.
* `fitness_decomposition()`: splits the growth advantage into intrinsic
  transmissibility and immune escape, with `plot()` and
  `tidy.fitness_decomposition()`.
* `selective_pressure()`: population-level selective pressure from a
  fitted model.
* `fit_dms_prior()`: penalised multinomial logistic regression with Deep
  Mutational Scanning scores as priors.
* New vignette `immune-aware-fitness`.

# lineagefreq 0.3.0

Not on CRAN.

## New features

* `calibrate()`: PIT values, reliability diagram and uniformity test for
  backtest output and forecasts, with a `plot()` method.
* `recalibrate()`: isotonic or Platt recalibration of forecast
  intervals.
* `conformal_forecast()`: split conformal and adaptive conformal (ACI)
  prediction intervals.
* New vignette `calibration-and-conformal` (removed in 0.6.0).

## Changes to existing functions

* `score_forecasts()` gains the metrics `"crps"`, `"log_score"`, `"dss"`
  and `"calibration"`, computed under a Gaussian approximation, and
  returns all eight metrics by default (four in 0.2.0).

# lineagefreq 0.2.0

## New features

* **Pipe-friendly API**: `lfq_fit()`, `lfq_advantage()`, `lfq_forecast()`,
  `lfq_score()` enable tidyverse-style chaining with `|>`.
* **Engine registry**: `register_engine()` / `unregister_engine()` allow
  third-party packages to register custom modeling engines, similar to
  the parsnip engine system.
* **`lfq_summary()`**: One-row-per-lineage overview combining growth rates,
  confidence intervals, and relative Rt in a single tibble.
* **`as.data.frame.lfq_data()`**: Clean tibble export for interoperability.

## Improvements

* `fit_model()` now accepts both built-in and registered engine names.
* `lfq_engines()` lists all available engines including custom registrations.
* 251 unit tests (up from 243 in v0.1.0).

# lineagefreq 0.1.0

* Initial CRAN release.
