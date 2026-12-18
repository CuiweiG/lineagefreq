#' @title lineagefreq: Lineage Frequency Dynamics from Genomic
#' Surveillance Counts
#'
#' @description
#' Models pathogen lineage frequency dynamics from genomic
#' surveillance count data. Provides a unified `fit_model()`
#' interface with multiple engines (MLR, hierarchical MLR,
#' Piantham), rolling-origin backtesting via `backtest()`,
#' standardized scoring via `score_forecasts()`, emergence
#' detection, and sequencing power analysis.
#'
#' @section Quick start:
#' ```
#' x <- lfq_data(my_counts, lineage = lineage, date = date, count = n)
#' fit <- fit_model(x, engine = "mlr")
#' growth_advantage(fit, generation_time = 5)
#' ```
#'
#' @importFrom rlang .data %||%
#' @importFrom stats optim setNames coef vcov logLik nobs AIC
#'   confint predict residuals rmultinom dmultinom qnorm median
#'   pchisq quantile p.adjust glm binomial rgamma dnorm
#' @importFrom ggplot2 autoplot
#' @keywords internal
"_PACKAGE"

#' @return See the specific method documentation.
#' @export
ggplot2::autoplot

#' Package version and system information
#'
#' Reports lineagefreq version and availability of optional
#' backends. Useful for reproducibility and bug reports.
#'
#' @return A list with components: `version`, `r_version`,
#'   `stan_available`, `engines`.
#'
#' @examples
#' lfq_version()
#'
#' @export
lfq_version <- function() {
  eng <- lfq_engines()
  list(
    version        = as.character(utils::packageVersion("lineagefreq")),
    r_version      = paste0(R.version$major, ".", R.version$minor),
    stan_available = lfq_stan_available(),
    engines        = eng$engine[eng$available]
  )
}

# False-positive NSE bindings from data.frame column references
utils::globalVariables(c("lineage", "count", "date", "variant",
                         "clade", "total", "location", "t_num"))

# Columns referred to by name in conformal_forecast_joint(),
# evaluate_prospective() and plot.lfq_prospective()
utils::globalVariables(c(
  ".date", ".lineage", ".lower", ".lower_joint", ".lower_marginal",
  ".upper", ".upper_joint", ".upper_marginal", "aci", "cov_aci",
  "cov_param", "cov_static", "coverage", "covered_aci", "covered_param",
  "covered_static", "cum_aci", "cum_param", "cum_static", "horizon",
  "joint_wider", "lower_aci", "lower_param", "lower_static", "method",
  "observed", "origin_date", "radius", "radius_aci", "radius_static",
  "static", "step", "upper_aci", "upper_param", "upper_static",
  "width_joint", "width_marginal"
))
