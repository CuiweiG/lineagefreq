# Positioning: lineagefreq, evofr, and related tools

Last checked: 2026-11-26.

- lineagefreq state checked: GitHub version 0.6.0. The CRAN release is
  0.2.0, published 2026-04-03 [S1].
- External sources were read on 2026-11-26. Every statement about
  another tool carries a source tag; the tags resolve to URLs in
  Section 6.
- Statements about lineagefreq come from reading its code. Each names
  the file and function.
- Items marked UNVERIFIED could not be confirmed from a primary source.

## 1. Summary

- lineagefreq is an R package. Its default engine fits a multinomial
  logistic regression (MLR) to lineage counts by maximum likelihood,
  converts growth rates to relative reproduction numbers under a fixed
  generation time, forecasts frequencies by parametric simulation, and
  evaluates forecasts by rolling-origin backtesting.
- evofr is the Python package in which Abousamra, Figgins, and Bedford
  (2024) implemented the models they evaluated [S7]. It provides MLR,
  hierarchical MLR, the Piantham model, and renewal-equation models that
  combine case counts with sequence counts, with Bayesian inference
  through numpyro (MAP, variational inference, NUTS) [S3][S4][S5][S8].
- The two packages share one model: MLR with the growth advantage
  computed as exp(growth rate x generation time). lineagefreq's `"fga"`
  and `"garw"` engines carry the names of models in the paper and in
  evofr, but they are different models (Section 4.2).
- lineagefreq implements published methods and is not a new estimation
  algorithm (Section 5). The exception is the pair of interval functions
  `caps_forecast()` and `evaluate_caps()` ("Compositional Adaptive
  Prediction Sets", CAPS), which are not described in any publication.

## 2. What lineagefreq implements (checked against the code)

| Component | Code | Method as implemented | Source cited in the code |
|---|---|---|---|
| MLR (default engine) | `fit_model(engine = "mlr")` calls `.engine_mlr()`; R/fit-model.R, R/engine-mlr.R | Multinomial likelihood with one intercept and one slope per non-pivot lineage; time in weeks since the first date. The pivot defaults to the lineage with the most counts on the first date. Dates whose total is below `min_total` (default 10, set in `lfq_data()`) are dropped. Maximum likelihood with `optim(method = "BFGS")`; covariance from the inverse Hessian (`numDeriv::hessian()` fallback, `MASS::ginv()` if singular); Wald intervals. | Abousamra et al. 2024 |
| Growth-advantage scales | `growth_advantage()`, R/growth-advantage.R | Growth rate per week (delta); relative Rt = exp(delta x g / 7); selection coefficient = relative Rt - 1; signed doubling time 7 log(2) / delta. Intervals are transformed Wald intervals for delta. | Piantham et al. 2022 (Viruses); Abousamra et al. 2024 |
| `"piantham"` engine | `.engine_piantham()`, R/engine-piantham.R | Runs the MLR engine and stores `relative_Rt = exp(delta x g / 7)`. Likelihood, estimates, and AIC are those of `"mlr"`; vignettes/model-comparison.Rmd says the same. | Piantham et al. (2021, 2022) |
| `"hier_mlr"` engine | `.engine_hier_mlr()`, R/engine-hier-mlr.R | Two stages: MLR per location, then each lineage's growth rate is pooled with DerSimonian-Laird random-effects weights, and per-location estimates are shrunk toward the pooled value. Intercepts are pooled with fixed-effect weights. `lfq_engines()` labels it "empirical Bayes shrinkage". | none (the estimator is named in a code comment) |
| `"fga"` engine | `.engine_fga()`, R/engine-fga.R; inst/stan/fga.stan | Bayesian multinomial model in 'Stan': log frequency = initial value + log_rho x t, where t is the observation index (1, 2, ...). Priors Normal(0, 0.5) on log_rho and Normal(0, 2) on initial values. No case counts, no generation time, no renewal equation. Sampled with 'cmdstanr' `$sample()` (default 4 chains, 1000 warmup and 1000 sampling iterations). | none in the file; the name matches FGA in Abousamra et al. 2024 |
| `"garw"` engine | `.engine_garw()`, R/engine-garw.R; inst/stan/garw.stan | As `"fga"`, but log_rho follows a Gaussian random walk over the observation index, with sigma ~ Exponential(10). The linear predictor multiplies the time-specific log_rho by t (garw.stan line 49). The reported growth rate is log(median rho) at the last time point. | none in the file; the name matches GARW in Abousamra et al. 2024 |
| Forecast | `forecast.lfq_fit()`, R/forecast.R | Draws intercept and slope vectors from a multivariate normal with the fit's covariance (`MASS::mvrnorm()`), computes frequencies at future dates spaced at the median data interval, and by default adds multinomial noise with `effective_n = 100`. Returns medians and quantiles. | none |
| Backtest and scores | `backtest()`, `score_forecasts()`, `compare_models()`; R/backtest.R, R/score.R | Refits on all data up to each origin (a trailing `window` can be passed to the MLR engine), forecasts with `forecast(n_sim = 500)` and default sampling noise, and compares the forecast median with the observed frequency at origin + h. Scores: MAE, RMSE, interval coverage, a single-interval WIS, and CRPS, log score, and Dawid-Sebastiani score under a Gaussian approximation whose scale comes from the 95% interval width. | Abousamra et al. 2024; Bracher et al. 2021; Gneiting and Raftery 2007 |
| Calibration and conformal | R/calibration.R, R/recalibrate.R, R/conformal.R, R/conformal-joint.R, R/evaluate-prospective.R, R/caps.R | PIT diagnostics and interval recalibration; split and adaptive conformal intervals; a joint region based on the Aitchison distance; CAPS, which multiplies a split-conformal quantile by two scaling factors. | Gneiting et al. 2007; Platt 1999; Vovk et al. 2005; Gibbs and Candes 2021; Aitchison 1986; nothing for CAPS |
| Other modules | `fitness_decomposition()`, `selective_pressure()`, `fit_dms_prior()`, `surveillance_value()`, `adaptive_design()`, `detection_horizon()`, `alert_threshold()`, `summarize_emerging()`, `sequencing_power()` | Closed-form calculations and heuristics on top of an MLR fit. | Figgins and Bedford preprint; Dadonaite et al. 2023 and Bloom and Neher 2023 (DMS data); Wald 1945 (SPRT); nothing for the EVOI, Thompson-sampling, or UCB functions |

## 3. evofr (main alternative) and other tools

### 3.1 What evofr is

- A Python package for evolutionary forecasting of genetic variants,
  maintained in the Bedford lab GitHub organization; documentation at
  https://blab.github.io/evofr/ [S2][S3].
- Requires Python >= 3.9 and < 4.0. Declared dependencies for 0.2.1:
  jax, jaxlib, numpyro, blackjax, numpy, pandas, matplotlib, seaborn,
  pyyaml [S6].
- License: AGPL-3.0 [S2][S6].

### 3.2 Models (API reference, version 0.2.1)

- MLR family [S4]: `MultinomialLogisticRegression(tau, dir_multinomial,
  xi_prior)`; `HierMLR(tau, pool_scale, xi_prior, xi_by_group)`;
  `MLRSpline`; `InnovationMLR`, which takes parent relations between
  variants through `InnovationSequenceCounts(raw_seq,
  raw_variant_parents, ...)`; `MLRNowcast` with hazard models
  (`BetaHazard`, `LinearHazard`, `LogitRWHazard`, `LogitSplineHazard`)
  and `DelaySequenceCounts(..., max_delay)`. The model registry on the
  same page also lists `HierMLRTime`, `HierMLR_HSGP`,
  `RelativeFitnessDR`, `RelativeFitnessHSGP`, and
  `DistanceMigrationModel`, which that page does not document.
- Piantham model [S4]: `PianthamModel(gen_, SeqLik, forecast_L)`,
  documented as the frequency-dynamics model of Piantham et al. 2021;
  it takes a generation-time input (`gen_`, used by
  `compute_frequency_piantham(..., gen_rev)`).
- Renewal-equation models [S5]: `RenewalModel(g, delays, seed_L,
  forecast_L, k, RLik, CLik, SLik, v_names, basis_fn)` with growth
  options `FixedGA`, `GARW`, `GAPRW`, and `FreeGrowth`; case
  likelihoods `PoisCases`, `NegBinomCases`, `ZIPoisCases`,
  `ZINegBinomCases`; sequence likelihoods `MultinomialSeq` and
  `DirMultinomialSeq`; also `SingleRenewalModel`,
  `RenewalRegressionModel`, and `SplineIncidenceModel`. Abousamra et al.
  describe FGA and GARW as renewal-equation models fit to case counts
  and sequence counts [S7].
- Data classes [S20]: `VariantFrequencies(raw_seq, date_to_index,
  var_names, pivot, aggregation_frequency)`, `HierFrequencies`,
  `CaseCounts`, `CaseFrequencyData`, `HierCases`, `HierarchicalCFData`.
  The pivot is moved to the last position (`format_var_names()`).

### 3.3 Inference

- Classes `InferMAP`, `InferSVI`, `InferFullRank`, `InferNUTS`,
  `InferNUTS_from_MAP`, and `InferMCMC`, with `MCMCHandler` and
  `SVIHandler`, built on numpyro [S8][S6]. The API page gives
  signatures without docstrings; the class names indicate MAP
  estimation, variational inference (including a full-rank guide), and
  NUTS sampling.
- The getting-started notebook fits MLR with
  `InferNUTS(num_samples = 1000, num_warmup = 1000)` and states that
  `tau` is the generation time used to convert relative fitness to a
  growth advantage [S9].
- Abousamra et al. implemented all models with evofr and numpyro and
  used stochastic variational inference for their coverage analysis
  [S7].

### 3.4 Maintenance status (checked 2026-11-26)

- PyPI: latest release 0.2.1, uploaded 2026-06-19; earlier releases
  0.2.0 (2026-02-09) and 0.1.27 (2025-07-29) [S6].
- GitHub: repository not archived; latest commit 2026-06-19 ("Update
  dependencies", tag 0.2.1); 16 open issues and pull requests combined
  (GitHub API count) [S10].
- Downstream use: the README of Nextstrain's forecasts-ncov pipeline
  states that its models are defined in evofr; the pipeline runs daily
  and describes itself as an alpha release; latest push 2026-11-24
  [S11][S12].

### 3.5 Evaluation code

- The evofr API reference lists evofr.data, evofr.models, evofr.infer,
  evofr.posterior, and evofr.plotting. It lists no backtesting or
  scoring module [S3].
- The evaluation code for Abousamra et al. 2024 lives in a separate
  repository (blab/ncov-forecasting-fit, for example
  `script/modelcomp_scores.py`) [S13].

### 3.6 Other comparable tools

Only tools that estimate lineage growth advantages from frequency data
and that could be cited are listed.

| Tool | What it does | Model and inference | Language, license | Status (checked 2026-11-26) | Sources |
|---|---|---|---|---|---|
| covvfit | Estimates relative growth advantages of variants from deconvolved wastewater abundances across locations | Softmax (replicator-type) growth with fitness shared across locations and location-specific offsets for introduction times; quasi-multinomial likelihood; maximum quasi-likelihood by numerical optimization; intervals adjusted with a dispersion parameter | Python, MIT | PyPI 0.3.1 (2025-03-27); latest commit 2026-04-29; not archived | [S14][S15][S16][S17] |
| PyR0 (pyro-cov) | Infers the relative prevalence of all lineages across regions and identifies mutations associated with fitness | Hierarchical Bayesian MLR (Obermeyer et al. 2022), written in Pyro; inference algorithm not checked here (UNVERIFIED) | Python, Apache-2.0 | latest commit on `master` 2023-09-13; not archived | [S18][S19] |

These tools use other inputs (wastewater abundances) or work at another
scale (all lineages and their mutations). The rest of this note compares
lineagefreq with evofr.

## 4. Boundaries between lineagefreq and evofr

### 4.1 The shared model

- MLR: both use a multinomial likelihood with a variant-specific
  intercept and time coefficient [S7]. lineagefreq estimates it by
  maximum likelihood (`.engine_mlr()`, R/engine-mlr.R); evofr estimates
  it by Bayesian inference with priors [S4][S8]. The prior settings of
  evofr's MLR were not checked (UNVERIFIED).
- Growth advantage: Abousamra et al. convert the MLR growth rate delta
  to a growth advantage exp(delta x tau) with a fixed generation time
  tau [S7]. lineagefreq computes the same quantity as
  `growth_advantage(type = "relative_Rt", generation_time = g)` with
  delta per week and g in days (R/growth-advantage.R). evofr returns it
  as `ga` in the posterior samples [S9]; the exact formula in evofr's
  code was not checked (UNVERIFIED).

### 4.2 Same name, different model

- `"fga"` and `"garw"` versus FGA and GARW: the paper describes FGA and
  GARW as renewal-equation models fit to case counts and sequence
  counts [S7]. In evofr they are growth options (`FixedGA`, `GARW`) of
  `RenewalModel`, which takes a generation-time input (`g`), delay
  inputs (`delays`), and case and sequence likelihoods [S5].
  lineagefreq's engines are sequence-only Bayesian multinomial models
  indexed by observation number (inst/stan/fga.stan,
  inst/stan/garw.stan). Their estimates are not
  comparable one-to-one.
- `"hier_mlr"` versus `HierMLR`: lineagefreq pools per-location
  maximum-likelihood growth rates in a second stage
  (R/engine-hier-mlr.R). evofr fits one joint Bayesian model with a
  pooling scale (`pool_scale`) [S4], and Abousamra et al. describe their
  hierarchical MLR as a joint fit with a Normal prior on relative
  fitness across countries [S7]. Similar pooled estimates are expected
  only when every location has ample data.
- `"piantham"` versus `PianthamModel`: lineagefreq's engine applies
  exp(delta x g / 7) to the MLR slope, that is, a fixed generation
  time. evofr's `PianthamModel` takes a generation-time input [S4], and
  Abousamra et al. describe the Piantham model as generalizing MLR to a
  non-fixed generation time [S7]; the original method uses the
  serial-interval distribution [S21].

### 4.3 What lineagefreq covers that evofr does not

Based on the evofr 0.2.1 API reference [S3][S4][S8]:

- Distribution on CRAN as an R package; the default engine needs only
  the packages in Imports, with no Python or JAX environment. Per
  README.md lines 38-41, the CRAN release (0.2.0) does not include the
  calibration, conformal, immunity, and surveillance-optimization
  functions; they and CAPS exist only in the GitHub version.
- Maximum-likelihood fits with Wald intervals, log-likelihood, AIC, and
  BIC, and standard R methods (`coef()`, `vcov()`, `logLik()`,
  `summary()`, `autoplot()`).
- Rolling-origin backtesting and scoring functions (`backtest()`,
  `score_forecasts()`, `compare_models()`, `plot_backtest()`).
- Interval calibration and conformal functions (`calibrate()`,
  `recalibrate()`, `conformal_forecast()`,
  `conformal_forecast_joint()`, `calibrate_joint()`,
  `evaluate_prospective()`, `caps_forecast()`); on CAPS see Section 5.
- Surveillance planning utilities (`sequencing_power()`,
  `detection_horizon()`, `alert_threshold()`, `summarize_emerging()`,
  `surveillance_value()`, `adaptive_design()`,
  `surveillance_dashboard()`).
- An engine registry for third-party engines (`register_engine()`,
  R/engine-registry.R).
- Bundled R datasets: two CDC-derived datasets whose counts are
  reconstructed from published proportions, and two simulated datasets
  (R/data.R).
- MIT license; evofr is AGPL-3.0 [S2]. Copying evofr code into
  lineagefreq would bring AGPL-3.0 obligations, so any comparison
  harness should call evofr as an external tool.

These are features, not evidence of accuracy. No comparison of
lineagefreq with evofr has been run yet.

### 4.4 What evofr covers that lineagefreq does not

- Renewal-equation models that use case counts and sequence counts and
  estimate variant-specific reproduction numbers with fixed, random-walk,
  or free growth advantages, with Poisson, negative binomial, and
  zero-inflated case likelihoods [S5][S7].
- The Piantham model with a generation-time input [S4].
- Joint Bayesian hierarchical MLR across locations (`HierMLR`; registry
  entries `HierMLRTime` and `HierMLR_HSGP`) [S4].
- Smooth time-varying growth in frequency models (`MLRSpline`; basis
  functions including splines and Hilbert-space Gaussian processes)
  [S4][S5].
- Nowcasting models with delay hazards (`MLRNowcast`,
  `DelaySequenceCounts`) [S4]. The delay definition is not documented on
  the API page (UNVERIFIED).
- Models that use parent-child relations between variants
  (`InnovationMLR`) [S4].
- Dirichlet-multinomial sequence likelihoods [S4][S5].
- Posterior inference by NUTS, variational inference, and MAP, with
  posterior saving and loading (`PosteriorHandler`) [S8][S9].
- Use in the reference evaluation (Abousamra et al. 2024) and in
  Nextstrain's daily forecasts [S7][S11].

### 4.5 When a user should prefer evofr

- The analysis needs case counts and variant-specific reproduction
  numbers, time-varying growth advantages, delay-adjusted nowcasts,
  joint pooling across many locations, or full posterior uncertainty.
- The goal is to reproduce Abousamra et al. (2024) or the Nextstrain
  forecasts. lineagefreq's FGA- and GARW-named engines will not
  reproduce those results.
- A Python and JAX environment is acceptable and the AGPL-3.0 license
  fits the project.

### 4.6 When lineagefreq is a reasonable choice

- An R-only workflow that needs single-location MLR estimates with
  likelihood-based intervals and simple rolling-origin checks.
- Teaching or exploratory work with lineage count tables and no case
  data.
- lineagefreq's MLR follows the published model; no comparison has yet
  shown that it reproduces evofr's estimates.

## 5. Relationship to published methods

lineagefreq implements published methods. Its multinomial logistic
regression model, the conversion of growth rates to growth advantages
under a fixed generation time, and the idea of evaluating forecasts at
rolling origins follow Abousamra, Figgins, and Bedford (2024), PLOS
Computational Biology 20(9): e1012443, doi:10.1371/journal.pcbi.1012443.
The `"piantham"` engine reports this fixed-generation-time conversion of
the MLR growth rate; it does not implement the serial-interval model of
Piantham et al. (2021) [S21]. Pooling across locations uses the
DerSimonian-Laird random-effects estimator (DerSimonian and Laird 1986,
doi:10.1016/0197-2456(86)90046-2). The interval tools use split
conformal prediction (Vovk, Gammerman, and Shafer 2005), adaptive
conformal inference (Gibbs and Candes 2021), PIT diagnostics (Gneiting,
Balabdaoui, and Raftery 2007), and interval scores (Bracher et al. 2021).
lineagefreq does not introduce a new estimation algorithm.
`caps_forecast()` and `evaluate_caps()` combine a split-conformal
quantile with scaling factors that are not described in a publication,
and come with no coverage guarantee.

## 6. Sources

All accessed 2026-11-26.

- S1. https://cran.r-project.org/package=lineagefreq (CRAN page:
  version 0.2.0, published 2026-04-03)
- S2. https://github.com/blab/evofr (README, license)
- S3. https://blab.github.io/evofr/ and
  https://blab.github.io/evofr/api_reference.html (documentation
  0.2.1, API package list)
- S4. https://blab.github.io/evofr/source/evofr.models.html (model
  classes and model registry)
- S5. https://blab.github.io/evofr/source/evofr.models.renewal_model.html
  (renewal-equation models and growth and likelihood options)
- S6. https://pypi.org/project/evofr/ (metadata read from
  https://pypi.org/pypi/evofr/json: version 0.2.1, upload dates,
  requires_python, requires_dist, license)
- S7. Abousamra E, Figgins M, Bedford T (2024). Fitness models provide
  accurate short-term forecasts of SARS-CoV-2 variant frequency. PLOS
  Computational Biology 20(9): e1012443.
  https://doi.org/10.1371/journal.pcbi.1012443 (read at
  https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1012443)
- S8. https://blab.github.io/evofr/source/evofr.infer.html (inference
  classes)
- S9. https://blab.github.io/evofr/notebooks/example_mlr.html
  (getting-started notebook)
- S10. https://api.github.com/repos/blab/evofr and
  https://api.github.com/repos/blab/evofr/commits (repository status,
  latest commit, tags)
- S11. https://github.com/nextstrain/forecasts-ncov (README)
- S12. https://api.github.com/repos/nextstrain/forecasts-ncov
  (latest push)
- S13. https://github.com/blab/ncov-forecasting-fit (README)
- S14. https://github.com/cbg-ethz/covvfit (README) and
  https://api.github.com/repos/cbg-ethz/covvfit (status)
- S15. https://cbg-ethz.github.io/covvfit/ and
  https://cbg-ethz.github.io/covvfit/models/ (documentation)
- S16. https://pypi.org/pypi/covvfit/json (version 0.3.1,
  2025-03-27)
- S17. Dreifuss D, Czyz P, Beerenwinkel N (2026). Learning and
  forecasting selection dynamics of SARS-CoV-2 variants from wastewater
  sequencing data using Covvfit. Water Research 301: 126018.
  https://doi.org/10.1016/j.watres.2026.126018 (Crossref metadata)
- S18. https://github.com/broadinstitute/pyro-cov and
  https://api.github.com/repos/broadinstitute/pyro-cov/commits
- S19. Obermeyer F, et al. (2022). Analysis of 6.4 million SARS-CoV-2
  genomes identifies mutations associated with fitness. Science
  376(6599): 1327-1332. https://doi.org/10.1126/science.abm1208
  (Crossref metadata and abstract)
- S20. https://blab.github.io/evofr/source/evofr.data.html (data
  classes)
- S21. Piantham C, Linton NM, Nishiura H, Ito K (2021). Estimating the
  elevated transmissibility of the B.1.1.7 strain over previously
  circulating strains in England using GISAID sequence frequencies.
  medRxiv. https://doi.org/10.1101/2021.03.17.21253775 (Crossref
  metadata and abstract)
- S22. Piantham C, Ito K (2022). Predicting the trajectory of
  replacements of SARS-CoV-2 variants using relative reproduction
  numbers. Viruses 14(11): 2556. https://doi.org/10.3390/v14112556
  (Crossref metadata)
- S23. Figgins MD, Bedford T (2024). Frequency dynamics predict viral
  fitness, antigenic relationships and epidemic growth. medRxiv.
  https://doi.org/10.1101/2024.12.02.24318334 (Crossref metadata and
  abstract)
- S24. https://data.cdc.gov/api/views/jr58-6ysp.json (CDC dataset
  metadata and column descriptions)
- S25. https://doi.org/10.3201/eid2806.220158 (Crossref metadata) and
  https://wwwnc.cdc.gov/eid/article/28/6/22-0158_article
- S26. https://doi.org/10.15585/mmwr.mm7342a1 (Crossref metadata)
- S27. https://doi.org/10.1038/s41467-022-33498-0 (Crossref metadata
  and abstract)
- Other methods named above: DerSimonian R, Laird N (1986).
  Meta-analysis in clinical trials. Controlled Clinical Trials 7(3):
  177-188. https://doi.org/10.1016/0197-2456(86)90046-2 (Crossref
  metadata). Vovk et al. (2005), Gibbs and Candes (2021), Gneiting et
  al. (2007), Bracher et al. (2021), and Aitchison (1986) are cited as
  they appear in the lineagefreq source files; their details were not
  re-checked for this note.

[S1]: https://cran.r-project.org/package=lineagefreq
[S2]: https://github.com/blab/evofr
[S3]: https://blab.github.io/evofr/api_reference.html
[S4]: https://blab.github.io/evofr/source/evofr.models.html
[S5]: https://blab.github.io/evofr/source/evofr.models.renewal_model.html
[S6]: https://pypi.org/project/evofr/
[S7]: https://doi.org/10.1371/journal.pcbi.1012443
[S8]: https://blab.github.io/evofr/source/evofr.infer.html
[S9]: https://blab.github.io/evofr/notebooks/example_mlr.html
[S10]: https://api.github.com/repos/blab/evofr
[S11]: https://github.com/nextstrain/forecasts-ncov
[S12]: https://api.github.com/repos/nextstrain/forecasts-ncov
[S13]: https://github.com/blab/ncov-forecasting-fit
[S14]: https://github.com/cbg-ethz/covvfit
[S15]: https://cbg-ethz.github.io/covvfit/models/
[S16]: https://pypi.org/pypi/covvfit/json
[S17]: https://doi.org/10.1016/j.watres.2026.126018
[S18]: https://github.com/broadinstitute/pyro-cov
[S19]: https://doi.org/10.1126/science.abm1208
[S20]: https://blab.github.io/evofr/source/evofr.data.html
[S21]: https://doi.org/10.1101/2021.03.17.21253775
[S22]: https://doi.org/10.3390/v14112556
[S23]: https://doi.org/10.1101/2024.12.02.24318334
[S24]: https://data.cdc.gov/api/views/jr58-6ysp.json
[S25]: https://doi.org/10.3201/eid2806.220158
[S26]: https://doi.org/10.15585/mmwr.mm7342a1
[S27]: https://doi.org/10.1038/s41467-022-33498-0
