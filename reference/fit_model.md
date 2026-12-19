# Fit a lineage frequency model

Unified interface for modeling lineage frequency dynamics. Supports
multiple engines that share the same input/output contract.

## Usage

``` r
fit_model(
  data,
  engine = c("mlr", "hier_mlr", "piantham", "fga", "garw"),
  pivot = NULL,
  horizon = 28L,
  ci_level = 0.95,
  ...
)
```

## Arguments

- data:

  An
  [lfq_data](https://cuiweig.github.io/lineagefreq/reference/lfq_data.md)
  object.

- engine:

  Model engine to use:

  - `"mlr"` (default): Multinomial logistic regression. Fast,
    frequentist, no external dependencies.

  - `"hier_mlr"`: Hierarchical MLR with partial pooling across
    locations. Requires `.location` column in data.

  - `"piantham"`: Piantham approximation converting MLR growth rates to
    relative reproduction numbers. Requires `generation_time` argument.

  - `"fga"`: Fixed growth advantage model (Bayesian via CmdStan).
    Requires 'CmdStan'; check with
    [`lfq_stan_available()`](https://cuiweig.github.io/lineagefreq/reference/lfq_stan_available.md).

  - `"garw"`: Growth advantage random walk model (Bayesian via CmdStan).
    Allows fitness to change over time.

- pivot:

  Reference lineage name. Growth rates are reported relative to this
  lineage (fixed at 0). Default: the lineage with the highest count at
  the earliest time point.

- horizon:

  Forecast horizon in days (stored for later use by
  [`forecast()`](https://cuiweig.github.io/lineagefreq/reference/forecast.md)).
  Default 28.

- ci_level:

  Confidence level for intervals. Default 0.95.

- ...:

  Engine-specific arguments passed to the internal engine function. For
  `engine = "mlr"`: `window`, `ci_method` (`"wald"`, the default, or
  `"quasi"`; see the section on overdispersion), `laplace_smooth`. For
  `engine = "piantham"`: `generation_time` (required) and the arguments
  of the MLR engine. For `engine = "hier_mlr"`: `shrinkage_method`.

## Value

An `lfq_fit` object (S3 class), a list containing:

- engine:

  Engine name (character).

- growth_rates:

  Named numeric vector of growth rates per `time_scale` days (pivot =
  0).

- intercepts:

  Named numeric vector of intercepts.

- pivot:

  Name of pivot lineage.

- lineages:

  Character vector of all lineage names.

- fitted_values:

  Tibble of fitted frequencies.

- residuals:

  Tibble with observed, fitted, Pearson residuals.

- vcov_matrix:

  Variance-covariance matrix.

- ci_method:

  The interval method of the fit.

- dispersion, df_residual, vcov_scale:

  For the `"mlr"` and `"piantham"` engines: the Pearson dispersion
  estimate, its residual degrees of freedom, and the factor by which the
  covariance matrix was multiplied (1 unless `ci_method = "quasi"` and
  the estimate is above 1).

- loglik, aic, bic:

  Model fit statistics.

- nobs, n_timepoints, df:

  Sample and model sizes.

- ci_level, horizon:

  As specified.

- call:

  The matched call.

## Details

The MLR engine models the frequency of lineage \\v\\ at time \\t\\ as:
\$\$p_v(t) = \frac{\exp(\alpha_v + \delta_v t)}{\sum_k \exp(\alpha_k +
\delta_k t)}\$\$ where \\\alpha_v\\ is the intercept, \\\delta_v\\ is
the growth rate per `time_scale` days (default 7), and the pivot lineage
has \\\alpha = \delta = 0\\. Parameters are estimated by maximum
likelihood: `optim(method = "BFGS")` gives a starting value, and Newton
steps with the analytic gradient and Hessian take it to the maximum. The
covariance matrix is the inverse of that Hessian, which is the Fisher
information of this model, and the confidence intervals are asymptotic
Wald intervals with normal quantiles. When the likelihood has no
maximum, for example because a lineage has no sequences in the fitted
window, the Newton steps do not converge; the BFGS result and its
numerical Hessian are then returned, and the estimates and standard
errors of such a lineage are not meaningful. The package tests compare
the estimates, standard errors, fitted frequencies and log-likelihood
with those of
[`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html) on the
bundled data sets and on simulated counts; they agree to six decimal
places or better. The log-likelihood omits the multinomial coefficient,
as [`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html) does
for a matrix of counts.

The constant growth rate assumption is appropriate for monotonic variant
replacement periods (typically 2–4 months). For longer periods or
non-monotonic dynamics, use the `window` argument to restrict the
estimation window, or consider the `"garw"` engine which allows
time-varying growth advantages.

## Overdispersion

The multinomial likelihood treats the sequences of a time point as
independent draws. Sequence counts often vary more than that, for
example when samples come in batches or clusters, and the Wald intervals
are then too narrow. With `ci_method = "quasi"` the MLR engine applies a
quasi-likelihood correction to the covariance matrix:

- The dispersion is estimated as the Pearson statistic over its residual
  degrees of freedom, \\\hat\phi = X^2 / ((T - 2)(K - 1))\\, where
  \\X^2\\ is the sum over time points \\t\\ and lineages \\v\\ of
  \\(y\_{tv} - n_t \hat p\_{tv})^2 / (n_t \hat p\_{tv})\\. Here
  \\y\_{tv}\\ are the counts used in the fit, \\n_t\\ their total at
  time point \\t\\, \\\hat p\_{tv}\\ the fitted frequencies, \\T\\ the
  number of time points with sequences and \\K\\ the number of lineages
  with sequences in the fitted window. The degrees of freedom are the
  \\T(K - 1)\\ free cells minus the \\2(K - 1)\\ parameters. A lineage
  without any sequence in the window is not counted in \\K\\: it has no
  finite estimate, and its cells add about nothing to \\X^2\\.

- If \\\hat\phi \> 1\\, the covariance matrix is multiplied by
  \\\hat\phi\\, so every standard error grows by \\\sqrt{\hat\phi}\\.
  Everything computed from the covariance matrix follows: the intervals
  of
  [`growth_advantage()`](https://cuiweig.github.io/lineagefreq/reference/growth_advantage.md)
  and [`tidy()`](https://generics.r-lib.org/reference/tidy.html), and
  the parameter draws of
  [`forecast()`](https://cuiweig.github.io/lineagefreq/reference/forecast.md).

- The correction is not applied when \\\hat\phi \le 1\\: the factor has
  a floor of 1, so intervals are never narrower than the Wald intervals.
  This differs from `glm(family = quasibinomial)`, which also applies a
  dispersion below 1. Nor is it applied when there are no residual
  degrees of freedom (two time points), which gives a warning.

The point estimates, fitted frequencies, log-likelihood, AIC and BIC are
the same for both methods; AIC and BIC remain those of the multinomial
likelihood. `dispersion`, `df_residual` and `vcov_scale` are stored in
the fit and shown by
[`glance()`](https://generics.r-lib.org/reference/glance.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) for either method.
With two lineages the estimate equals that of
`glm(family = quasibinomial)`, and so does the scaled covariance matrix
when the estimate is above 1.

What the correction does not do:

- It is one factor for all lineages and time points, not a model of the
  extra variation; no Dirichlet-multinomial likelihood is fitted.

- The intervals use normal quantiles, not those of a t distribution on
  the residual degrees of freedom, so with few degrees of freedom they
  remain somewhat too narrow.

- The Pearson statistic cannot tell extra sampling variation from lack
  of fit. Frequencies that do not follow constant growth rates inflate
  the estimate as well.

- The statistic is unreliable when expected counts are small. A cell
  with an expected count far below 1 adds a degree of freedom but almost
  nothing to \\X^2\\ when its count is zero, and a very large term when
  it is not. A warning reports the smallest expected count when any is
  below 1; on `cdc_ba2_transition` such cells make the estimate useless.

- The sampling noise that
  [`forecast()`](https://cuiweig.github.io/lineagefreq/reference/forecast.md)
  adds through `effective_n` is not changed.

With `engine = "hier_mlr"` only `ci_method = "wald"` is accepted; any
other value is an error.

## References

Abousamra E, Figgins M, Bedford T (2024). Fitness models provide
accurate short-term forecasts of SARS-CoV-2 variant frequency. *PLoS
Computational Biology*, 20(9):e1012443.
[doi:10.1371/journal.pcbi.1012443](https://doi.org/10.1371/journal.pcbi.1012443)

Piantham C, Linton NM, Nishiura H (2022). Predicting the trajectory of
replacements of SARS-CoV-2 variants using relative reproduction numbers.
*Viruses*, 14(11):2556.
[doi:10.3390/v14112556](https://doi.org/10.3390/v14112556)

## See also

[`growth_advantage()`](https://cuiweig.github.io/lineagefreq/reference/growth_advantage.md)
to extract fitness estimates,
[`forecast()`](https://cuiweig.github.io/lineagefreq/reference/forecast.md)
for frequency prediction,
[`backtest()`](https://cuiweig.github.io/lineagefreq/reference/backtest.md)
for rolling-origin evaluation.

## Examples

``` r
sim <- simulate_dynamics(
  n_lineages = 3,
  advantages = c("JN.1" = 1.3, "KP.3" = 0.9),
  n_timepoints = 15, seed = 42
)
fit <- fit_model(sim, engine = "mlr")
fit
#> Lineage frequency model (mlr)
#> 3 lineages, 15 time points
#> Date range: 2026-12-19 to 2027-03-27
#> Pivot: "KP.3"
#> 
#> Growth rates (per 7-day unit):
#>   ↑ JN.1: 0.3638
#>   ↑ ref: 0.1122
#> 
#> AIC: 9450; BIC: 9453
```
