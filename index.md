# lineagefreq

*Lineage Frequency Dynamics and Growth-Advantage Estimation from Genomic
Surveillance Counts*

![Observed vs MLR-estimated trajectories of SARS-CoV-2 JN.1 lineage
replacement in U.S. CDC surveillance, October 2023 to March
2024](reference/figures/jn1_dynamics.png)

lineagefreq provides a unified pipeline for modeling pathogen lineage
frequencies from genomic surveillance counts. The package implements
multinomial logistic regression and alternative estimation engines,
probabilistic forecasting with configurable prediction horizons, and
integrated calibration diagnostics based on probability integral
transform (PIT) histograms and distribution-free conformal prediction
intervals. Additional modules support immune-aware fitness decomposition
and information-theoretic surveillance optimization.

## Installation

``` r

# Stable release from CRAN
install.packages("lineagefreq")

# Development version from GitHub (recommended for full feature set)
# install.packages("pak")
pak::pak("CuiweiG/lineagefreq")
```

**Note:** The current CRAN release (v0.2.0) provides core modeling,
forecasting, and backtesting functionality. The development version on
GitHub (v0.6.0) adds calibration diagnostics, conformal prediction,
immune-aware fitness decomposition, and surveillance optimization.

## Quick example

``` r

library(lineagefreq)
library(ggplot2)

data(cdc_sarscov2_jn1)
x <- lfq_data(cdc_sarscov2_jn1,
              lineage = lineage, date = date, count = count)

fit <- fit_model(x, engine = "mlr")
growth_advantage(fit, type = "relative_Rt", generation_time = 5)

fc <- forecast(fit, horizon = 28)
autoplot(fc)
```

## Real-data case studies

Figures below use **real U.S. CDC surveillance data**, the CDC data set
*SARS-CoV-2 Variant Proportions*
([data.cdc.gov/jr58-6ysp](https://data.cdc.gov/Laboratory-Surveillance/SARS-CoV-2-Variant-Proportions/jr58-6ysp),
public domain; the surveillance behind it is described by Ma et
al. 2024). Two independent epidemic waves illustrate model behavior
across distinct replacement settings.

Data accessed 2026-03-28. `data-raw/prepare_cdc_data.R` and
`data-raw/prepare_ba2_data.R` build the two data sets from CDC’s
national weighted proportion estimates. Each script keeps a fixed list
of lineages, groups the rest as “Other”, and turns the proportions of
each period into approximate counts with a fixed total of 8,000
sequences, so the counts are not CDC’s sequence counts. The code that
drew the figures in this section is not in the repository.

### Variant replacement dynamics

**JN.1 emergence (Oct 2023 – Mar 2024):** MLR recovers the observed
replacement trajectory from \<1% to \>80%.

![](reference/figures/jn1_dynamics.png)

**BA.1 to BA.2 period (Dec 2021 – Jun 2022):** A well-characterized
Omicron replacement wave with four sequential subvariant sweeps.

![](reference/figures/ba2_dynamics.png)

### Growth advantage estimation

Relative Rt estimates: BA.2 = 1.34x vs BA.1; KP.3 = 1.36x vs JN.1. The
generation times are assumed, not estimated: 3.2 days for the Omicron
BA.\* subvariants and 5.0 days for the JN/KP lineages. For comparison, a
pooled estimate of the Omicron serial interval is 3.1 days (95% CI
2.9–3.2; Du et al. 2022), and in Danish households the secondary attack
rate was 39% with BA.2 and 29% with BA.1 (Lyngse et al. 2022).

![](reference/figures/growth_advantage_comparison.png)

### Frequency forecast

Six-week projection with 95% marginal prediction intervals (pointwise,
not simultaneous). Uncertainty reflects parameter estimation error (MVN
from Fisher information) and multinomial sampling noise (n_eff = 100
sequences/period).

![](reference/figures/forecast_plot.png)

### Forecast accuracy

Rolling-origin out-of-sample evaluation on the BA.2 period:
approximately 4% MAE at 2-week and 8% at 4-week horizon.

![](reference/figures/backtest_plot.png)

## Features

**Model fitting** -
[`fit_model()`](https://cuiweig.github.io/lineagefreq/reference/fit_model.md)
with engines `"mlr"`, `"hier_mlr"`, `"piantham"`, `"fga"`, `"garw"`
(Bayesian engines require [CmdStan](https://mc-stan.org/cmdstanr/)) -
The MLR coefficients, standard errors and log-likelihood are tested
against
[`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html). -
`fit_model(ci_method = "quasi")` multiplies the MLR covariance matrix by
the Pearson dispersion estimate when it is above 1; this is a variance
inflation factor, not an overdispersed likelihood.

**Inference** - Growth advantage in four scales: growth rate, relative
Rt, selection coefficient, doubling time

**Forecasting** - Probabilistic frequency forecasts with parametric
simulation and configurable sampling noise

**Evaluation** - Rolling-origin backtesting via
[`backtest()`](https://cuiweig.github.io/lineagefreq/reference/backtest.md)
with standardized scoring (MAE, RMSE, coverage, WIS) via
[`score_forecasts()`](https://cuiweig.github.io/lineagefreq/reference/score_forecasts.md)

**Prediction calibration** *(v0.3.0+)* -
[`calibrate()`](https://cuiweig.github.io/lineagefreq/reference/calibrate.md):
PIT histograms, reliability diagrams, KS uniformity test -
[`recalibrate()`](https://cuiweig.github.io/lineagefreq/reference/recalibrate.md):
isotonic regression and Platt scaling -
[`conformal_forecast()`](https://cuiweig.github.io/lineagefreq/reference/conformal_forecast.md):
distribution-free prediction intervals via split conformal inference and
adaptive conformal inference - Proper scoring rules: CRPS, log score,
DSS, calibration error

**Immune-aware fitness estimation** *(v0.4.0+)* -
[`immune_landscape()`](https://cuiweig.github.io/lineagefreq/reference/immune_landscape.md):
encode population immunity from seroprevalence, vaccination, or
model-based data -
[`fitness_decomposition()`](https://cuiweig.github.io/lineagefreq/reference/fitness_decomposition.md):
partition growth advantage into intrinsic transmissibility vs immune
escape -
[`fit_dms_prior()`](https://cuiweig.github.io/lineagefreq/reference/fit_dms_prior.md):
penalized MLR with Deep Mutational Scanning escape scores for
early-emergence detection -
[`selective_pressure()`](https://cuiweig.github.io/lineagefreq/reference/selective_pressure.md):
frequency-weighted mean and variance of the fitted growth rates over
time; the mean is relative to the pivot lineage, the variance does not
depend on it

**Surveillance optimization** *(v0.5.0+)* -
[`surveillance_value()`](https://cuiweig.github.io/lineagefreq/reference/surveillance_value.md):
Expected Value of Information for sequencing -
[`adaptive_design()`](https://cuiweig.github.io/lineagefreq/reference/adaptive_design.md):
Thompson sampling / UCB allocation across regions -
[`detection_horizon()`](https://cuiweig.github.io/lineagefreq/reference/detection_horizon.md):
weeks-to-detection under logistic growth -
[`alert_threshold()`](https://cuiweig.github.io/lineagefreq/reference/alert_threshold.md):
SPRT and CUSUM sequential detection -
[`surveillance_dashboard()`](https://cuiweig.github.io/lineagefreq/reference/surveillance_dashboard.md):
multi-panel surveillance quality report

**Surveillance utilities** -
[`summarize_emerging()`](https://cuiweig.github.io/lineagefreq/reference/summarize_emerging.md):
binomial GLM trend tests per lineage -
[`sequencing_power()`](https://cuiweig.github.io/lineagefreq/reference/sequencing_power.md):
minimum sample size for detection -
[`collapse_lineages()`](https://cuiweig.github.io/lineagefreq/reference/collapse_lineages.md),
[`filter_sparse()`](https://cuiweig.github.io/lineagefreq/reference/filter_sparse.md):
preprocessing

**Visualization** -
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
methods for fits, forecasts, and backtest summaries - Colorblind-safe
palettes

**Interoperability** - broom-compatible:
[`tidy()`](https://generics.r-lib.org/reference/tidy.html),
[`glance()`](https://generics.r-lib.org/reference/glance.html),
[`augment()`](https://generics.r-lib.org/reference/augment.html) -
[`as_lfq_data()`](https://cuiweig.github.io/lineagefreq/reference/as_lfq_data.md)
generic for extensible data import -
[`read_lineage_counts()`](https://cuiweig.github.io/lineagefreq/reference/read_lineage_counts.md)
for CSV input

## Supported pathogens

Any pathogen with variant/lineage-resolved sequencing count data:
SARS-CoV-2, influenza, RSV, mpox, and others.

## References

- Abousamra E, Figgins M, Bedford T (2024). Fitness models provide
  accurate short-term forecasts of SARS-CoV-2 variant frequency. *PLOS
  Computational Biology* 20(9):e1012443.
  <doi:10.1371/journal.pcbi.1012443>
- Du Z, Liu C, Wang L, Bai Y, Lau EHY, Wu P, Cowling BJ (2022). Shorter
  serial intervals and incubation periods in SARS-CoV-2 variants than
  the SARS-CoV-2 ancestral strain. *Journal of Travel Medicine*
  29(6):taac052. <doi:10.1093/jtm/taac052>
- Lyngse FP, Kirkeby CT, Denwood M, et al. (2022). Household
  transmission of SARS-CoV-2 Omicron variant of concern subvariants BA.1
  and BA.2 in Denmark. *Nature Communications* 13:5760.
  <doi:10.1038/s41467-022-33498-0>
- Ma KC, Castro J, Lambrou AS, et al. (2024). Genomic surveillance for
  SARS-CoV-2 variants: circulation of Omicron XBB and JN.1 lineages -
  United States, May 2023-September 2024. *MMWR Morbidity and Mortality
  Weekly Report* 73(42):938-945. <doi:10.15585/mmwr.mm7342a1>

## Citation

If you use lineagefreq in published work, please cite both the package
and the methods paper it builds on, as given by:

``` r

citation("lineagefreq")
```

## License

MIT
