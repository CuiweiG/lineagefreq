#' Fit a lineage frequency model
#'
#' Unified interface for modeling lineage frequency dynamics. Supports
#' multiple engines that share the same input/output contract.
#'
#' @param data An [lfq_data] object.
#' @param engine Model engine to use:
#'   * `"mlr"` (default): Multinomial logistic regression. Fast,
#'     frequentist, no external dependencies.
#'   * `"hier_mlr"`: Hierarchical MLR with partial pooling across
#'     locations. Requires `.location` column in data.
#'   * `"piantham"`: Piantham approximation converting MLR growth
#'     rates to relative reproduction numbers. Requires
#'     `generation_time` argument.
#'   * `"fga"`: Fixed growth advantage model (Bayesian via CmdStan).
#'     Requires 'CmdStan'; check with [lfq_stan_available()].
#'   * `"garw"`: Growth advantage random walk model (Bayesian via
#'     CmdStan). Allows fitness to change over time.
#' @param pivot Reference lineage name. Growth rates are reported
#'   relative to this lineage (fixed at 0). Default: the lineage with
#'   the highest count at the earliest time point.
#' @param horizon Forecast horizon in days (stored for later use by
#'   [forecast()]). Default 28.
#' @param ci_level Confidence level for intervals. Default 0.95.
#' @param ... Engine-specific arguments passed to the internal engine
#'   function. For `engine = "mlr"`: `window`, `ci_method` (`"wald"`,
#'   the default, or `"quasi"`; see the section on overdispersion),
#'   `laplace_smooth`. For `engine = "piantham"`: `generation_time`
#'   (required) and the arguments of the MLR engine. For
#'   `engine = "hier_mlr"`: `shrinkage_method`.
#'
#' @return An `lfq_fit` object (S3 class), a list containing:
#' \describe{
#'   \item{engine}{Engine name (character).}
#'   \item{growth_rates}{Named numeric vector of growth rates per
#'     `time_scale` days (pivot = 0).}
#'   \item{intercepts}{Named numeric vector of intercepts.}
#'   \item{pivot}{Name of pivot lineage.}
#'   \item{lineages}{Character vector of all lineage names.}
#'   \item{fitted_values}{Tibble of fitted frequencies.}
#'   \item{residuals}{Tibble with observed, fitted, Pearson residuals.}
#'   \item{vcov_matrix}{Variance-covariance matrix.}
#'   \item{ci_method}{The interval method of the fit.}
#'   \item{dispersion, df_residual, vcov_scale}{For the `"mlr"` and
#'     `"piantham"` engines: the Pearson dispersion estimate, its
#'     residual degrees of freedom, and the factor by which the
#'     covariance matrix was multiplied (1 unless
#'     `ci_method = "quasi"` and the estimate is above 1).}
#'   \item{loglik, aic, bic}{Model fit statistics.}
#'   \item{nobs, n_timepoints, df}{Sample and model sizes.}
#'   \item{ci_level, horizon}{As specified.}
#'   \item{call}{The matched call.}
#' }
#'
#' @seealso [growth_advantage()] to extract fitness estimates,
#'   [forecast()] for frequency prediction, [backtest()] for
#'   rolling-origin evaluation.
#'
#' @details
#' The MLR engine models the frequency of lineage \eqn{v} at time
#' \eqn{t} as:
#' \deqn{p_v(t) = \frac{\exp(\alpha_v + \delta_v t)}{\sum_k \exp(\alpha_k + \delta_k t)}}
#' where \eqn{\alpha_v} is the intercept, \eqn{\delta_v} is the
#' growth rate per `time_scale` days (default 7), and the pivot
#' lineage has \eqn{\alpha = \delta = 0}. Parameters are estimated
#' by maximum likelihood: `optim(method = "BFGS")` gives a starting
#' value, and Newton steps with the analytic gradient and Hessian take
#' it to the maximum. The covariance matrix is the inverse of that
#' Hessian, which is the Fisher information of this model, and the
#' confidence intervals are asymptotic Wald intervals with normal
#' quantiles. When the likelihood has no maximum, for example because
#' a lineage has no sequences in the fitted window, the Newton steps
#' do not converge; the BFGS result and its numerical Hessian are then
#' returned, and the estimates and standard errors of such a lineage
#' are not meaningful. The package tests
#' compare the estimates, standard errors, fitted frequencies and
#' log-likelihood with those of `nnet::multinom()` on the bundled data
#' sets and on simulated counts; they agree to six decimal places or
#' better. The log-likelihood omits the multinomial coefficient, as
#' `nnet::multinom()` does for a matrix of counts.
#'
#' The constant growth rate assumption is appropriate for monotonic
#' variant replacement periods (typically 2--4 months). For longer
#' periods or non-monotonic dynamics, use the `window` argument to
#' restrict the estimation window, or consider the `"garw"` engine
#' which allows time-varying growth advantages.
#'
#' @section Overdispersion:
#' The multinomial likelihood treats the sequences of a time point as
#' independent draws. Sequence counts often vary more than that, for
#' example when samples come in batches or clusters, and the Wald
#' intervals are then too narrow. With `ci_method = "quasi"` the MLR
#' engine applies a quasi-likelihood correction to the covariance
#' matrix:
#' \itemize{
#'   \item The dispersion is estimated as the Pearson statistic over
#'     its residual degrees of freedom,
#'     \eqn{\hat\phi = X^2 / ((T - 2)(K - 1))}, where \eqn{X^2} is
#'     the sum over time points \eqn{t} and lineages \eqn{v} of
#'     \eqn{(y_{tv} - n_t \hat p_{tv})^2 / (n_t \hat p_{tv})}. Here
#'     \eqn{y_{tv}} are the counts used in the fit, \eqn{n_t} their
#'     total at time point \eqn{t}, \eqn{\hat p_{tv}} the fitted
#'     frequencies, \eqn{T} the number of time points with sequences
#'     and \eqn{K} the number of lineages with sequences in the
#'     fitted window. The degrees of freedom are the \eqn{T(K - 1)}
#'     free cells minus the \eqn{2(K - 1)} parameters. A lineage
#'     without any sequence in the window is not counted in \eqn{K}:
#'     it has no finite estimate, and its cells add about nothing to
#'     \eqn{X^2}.
#'   \item If \eqn{\hat\phi > 1}, the covariance matrix is multiplied
#'     by \eqn{\hat\phi}, so every standard error grows by
#'     \eqn{\sqrt{\hat\phi}}. Everything computed from the covariance
#'     matrix follows: the intervals of [growth_advantage()] and
#'     `tidy()`, and the parameter draws of [forecast()].
#'   \item The correction is not applied when \eqn{\hat\phi \le 1}:
#'     the factor has a floor of 1, so intervals are never narrower
#'     than the Wald intervals. This differs from
#'     `glm(family = quasibinomial)`, which also applies a dispersion
#'     below 1. Nor is it applied when there are no residual degrees
#'     of freedom (two time points), which gives a warning.
#' }
#' The point estimates, fitted frequencies, log-likelihood, AIC and
#' BIC are the same for both methods; AIC and BIC remain those of the
#' multinomial likelihood. `dispersion`, `df_residual` and
#' `vcov_scale` are stored in the fit and shown by `glance()` and
#' `summary()` for either method. With two lineages the estimate
#' equals that of `glm(family = quasibinomial)`, and so does the
#' scaled covariance matrix when the estimate is above 1.
#'
#' What the correction does not do:
#' \itemize{
#'   \item It is one factor for all lineages and time points, not a
#'     model of the extra variation; no Dirichlet-multinomial
#'     likelihood is fitted.
#'   \item The intervals use normal quantiles, not those of a t
#'     distribution on the residual degrees of freedom, so with few
#'     degrees of freedom they remain somewhat too narrow.
#'   \item The Pearson statistic cannot tell extra sampling variation
#'     from lack of fit. Frequencies that do not follow constant
#'     growth rates inflate the estimate as well.
#'   \item The statistic is unreliable when expected counts are small.
#'     A cell with an expected count far below 1 adds a degree of
#'     freedom but almost nothing to \eqn{X^2} when its count is
#'     zero, and a very large term when it is not. A warning reports
#'     the smallest expected count when any is below 1; on
#'     `cdc_ba2_transition` such cells make the estimate useless.
#'   \item The sampling noise that [forecast()] adds through
#'     `effective_n` is not changed.
#' }
#' With `engine = "hier_mlr"` only `ci_method = "wald"` is accepted;
#' any other value is an error.
#'
#' @references
#' Abousamra E, Figgins M, Bedford T (2024). Fitness models provide
#' accurate short-term forecasts of SARS-CoV-2 variant frequency.
#' \emph{PLoS Computational Biology}, 20(9):e1012443.
#' \doi{10.1371/journal.pcbi.1012443}
#'
#' Piantham C, Linton NM, Nishiura H (2022). Predicting the
#' trajectory of replacements of SARS-CoV-2 variants using relative
#' reproduction numbers. \emph{Viruses}, 14(11):2556.
#' \doi{10.3390/v14112556}
#'
#' @examples
#' sim <- simulate_dynamics(
#'   n_lineages = 3,
#'   advantages = c("JN.1" = 1.3, "KP.3" = 0.9),
#'   n_timepoints = 15, seed = 42
#' )
#' fit <- fit_model(sim, engine = "mlr")
#' fit
#'
#' @export
fit_model <- function(data,
                      engine   = c("mlr", "hier_mlr", "piantham", "fga", "garw"),
                      pivot    = NULL,
                      horizon  = 28L,
                      ci_level = 0.95,
                      ...) {

  # Allow both built-in and registered engines
  builtin <- c("mlr", "hier_mlr", "piantham", "fga", "garw")

  # If default vector passed (length > 1), use match.arg
  if (length(engine) > 1L) {
    engine <- match.arg(engine, builtin)
  }

  registered_fn <- .get_registered_engine(engine)

  if (is.null(registered_fn) && !engine %in% builtin) {
    cli::cli_abort(c(
      "Unknown engine {.val {engine}}.",
      "i" = "Available: {.val {c(builtin, names(.get_registry()))}}"
    ))
  }

  if (!is_lfq_data(data)) {
    cli::cli_abort(
      "{.arg data} must be an {.cls lfq_data} object. Use {.fn lfq_data} first."
    )
  }
  assert_prob(ci_level, "ci_level")

  if (!is.null(registered_fn)) {
    result <- registered_fn(data, pivot = pivot, ci_level = ci_level, ...)
  } else {
    result <- switch(engine,
      mlr      = .engine_mlr(data, pivot = pivot, ci_level = ci_level, ...),
      hier_mlr = .engine_hier_mlr(data, pivot = pivot, ci_level = ci_level, ...),
      piantham = .engine_piantham(data, pivot = pivot, ci_level = ci_level, ...),
      fga      = .engine_fga(data, pivot = pivot, ci_level = ci_level, ...),
      garw     = .engine_garw(data, pivot = pivot, ci_level = ci_level, ...)
    )
  }

  result$engine   <- engine
  result$ci_level <- ci_level
  result$horizon  <- as.integer(horizon)
  result$call     <- match.call()

  structure(result, class = c(paste0("lfq_fit_", engine), "lfq_fit"))
}


#' List available modeling engines
#'
#' Returns information about all modeling engines available in
#' lineagefreq. Core engines (mlr, hier_mlr, piantham) are always
#' available. Bayesian engines (fga, garw) require 'CmdStan'.
#'
#' @return A tibble with columns: `engine`, `type`, `time_varying`,
#'   `available`, `description`.
#'
#' @examples
#' lfq_engines()
#'
#' @export
lfq_engines <- function() {
  stan_ok <- lfq_stan_available()
  builtin <- tibble::tibble(
    engine       = c("mlr", "hier_mlr", "piantham", "fga", "garw"),
    type         = c("frequentist", "frequentist", "frequentist",
                     "bayesian", "bayesian"),
    time_varying = c(FALSE, FALSE, FALSE, FALSE, TRUE),
    available    = c(TRUE, TRUE, TRUE, stan_ok, stan_ok),
    description  = c(
      "Multinomial logistic regression (MLE)",
      "Hierarchical MLR with empirical Bayes shrinkage",
      "Piantham Rt approximation from MLR growth rates",
      "Fixed growth advantage (Stan)",
      "Growth advantage random walk (Stan)"
    )
  )

  # Append registered engines
  reg <- .get_registry()
  if (length(reg) > 0) {
    custom <- tibble::tibble(
      engine       = vapply(reg, `[[`, "", "name"),
      type         = vapply(reg, `[[`, "", "type"),
      time_varying = vapply(reg, `[[`, FALSE, "time_varying"),
      available    = TRUE,
      description  = vapply(reg, `[[`, "", "description")
    )
    builtin <- dplyr::bind_rows(builtin, custom)
  }
  builtin
}

