#' @importFrom generics tidy
#' @export
generics::tidy

#' @importFrom generics glance
#' @export
generics::glance

#' @importFrom generics augment
#' @export
generics::augment


#' Tidy an lfq_fit object
#'
#' Converts model results to a tidy tibble, compatible with the
#' broom package ecosystem.
#'
#' This is a method for the [generics::tidy()] generic, which
#' lineagefreq re-exports, so `tidy(fit)` works with lineagefreq
#' alone as well as with broom attached. The function can also be
#' called by its full name, `tidy.lfq_fit(fit)`.
#'
#' @param x An `lfq_fit` object.
#' @param conf.int Include confidence intervals? Default `TRUE`.
#' @param conf.level Confidence level. Default 0.95.
#' @param ... Ignored.
#'
#' @return A tibble with columns: `lineage`, `term`, `estimate`,
#'   `std.error`, `conf.low`, `conf.high`. The standard errors come
#'   from the covariance matrix of the fit, so they include the
#'   dispersion factor of a fit with `ci_method = "quasi"`.
#'
#' @examples
#' sim <- simulate_dynamics(n_lineages = 3,
#'   advantages = c("A" = 1.2, "B" = 0.8), seed = 1)
#' fit <- fit_model(sim)
#' tidy(fit)
#'
#' @export
#' @export tidy.lfq_fit
tidy.lfq_fit <- function(x, conf.int = TRUE, conf.level = 0.95, ...) {
  non_pivot <- setdiff(x$lineages, x$pivot)
  vcov_mat  <- x$vcov_matrix
  z         <- stats::qnorm((1 + conf.level) / 2)

  rows <- list()
  for (v in non_pivot) {
    a_name <- paste0("alpha_", v)
    a_idx  <- match(a_name, colnames(vcov_mat))
    a_est  <- x$intercepts[v]
    a_se   <- if (!is.na(a_idx)) sqrt(max(vcov_mat[a_idx, a_idx], 0)) else NA_real_

    d_name <- paste0("delta_", v)
    d_idx  <- match(d_name, colnames(vcov_mat))
    d_est  <- x$growth_rates[v]
    d_se   <- if (!is.na(d_idx)) sqrt(max(vcov_mat[d_idx, d_idx], 0)) else NA_real_

    rows <- c(rows, list(
      tibble::tibble(
        lineage   = v,
        term      = "intercept",
        estimate  = unname(a_est),
        std.error = a_se,
        conf.low  = if (conf.int) unname(a_est) - z * a_se else NA_real_,
        conf.high = if (conf.int) unname(a_est) + z * a_se else NA_real_
      ),
      tibble::tibble(
        lineage   = v,
        term      = "growth_rate",
        estimate  = unname(d_est),
        std.error = d_se,
        conf.low  = if (conf.int) unname(d_est) - z * d_se else NA_real_,
        conf.high = if (conf.int) unname(d_est) + z * d_se else NA_real_
      )
    ))
  }

  dplyr::bind_rows(rows)
}


#' Glance at an lfq_fit object
#'
#' Returns a single-row tibble of model-level summary statistics.
#'
#' This is a method for the [generics::glance()] generic, which
#' lineagefreq re-exports. The function can also be called by its
#' full name, `glance.lfq_fit(fit)`.
#'
#' @param x An `lfq_fit` object.
#' @param ... Ignored.
#'
#' @return A single-row tibble with columns: `engine`, `n_lineages`,
#'   `n_timepoints`, `nobs`, `df`, `logLik`, `AIC`, `BIC`, `pivot`,
#'   `convergence`, `ci_method`, `dispersion`, `df.residual`,
#'   `vcov_scale`. The last three are the Pearson dispersion estimate,
#'   its residual degrees of freedom and the factor applied to the
#'   covariance matrix (see [fit_model()]); they are `NA` for engines
#'   that do not estimate a dispersion.
#'
#' @examples
#' sim <- simulate_dynamics(n_lineages = 3,
#'   advantages = c("A" = 1.2, "B" = 0.8), seed = 1)
#' fit <- fit_model(sim)
#' glance(fit)
#'
#' @export
#' @export glance.lfq_fit
glance.lfq_fit <- function(x, ...) {
  tibble::tibble(
    engine       = x$engine,
    n_lineages   = length(x$lineages),
    n_timepoints = as.integer(x$n_timepoints),
    nobs         = as.integer(x$nobs),
    df           = as.integer(x$df),
    logLik       = x$loglik,
    AIC          = x$aic,
    BIC          = x$bic,
    pivot        = x$pivot,
    convergence  = as.integer(x$convergence),
    ci_method    = x$ci_method %||% NA_character_,
    dispersion   = x$dispersion %||% NA_real_,
    df.residual  = as.integer(x$df_residual %||% NA_integer_),
    vcov_scale   = x$vcov_scale %||% NA_real_
  )
}


#' Augment data with fitted values from an lfq_fit object
#'
#' Returns the fitted and observed frequencies and the Pearson
#' residuals of the model, one row per lineage and date.
#'
#' This is a method for the [generics::augment()] generic, which
#' lineagefreq re-exports. The function can also be called by its
#' full name, `augment.lfq_fit(fit)`.
#'
#' @param x An `lfq_fit` object.
#' @param ... Ignored.
#'
#' @return A tibble with columns: `.date`, `.lineage`, `.fitted_freq`,
#'   `.observed`, `.pearson_resid`.
#'
#' @examples
#' sim <- simulate_dynamics(n_lineages = 3,
#'   advantages = c("A" = 1.2, "B" = 0.8), seed = 1)
#' fit <- fit_model(sim)
#' augment(fit)
#'
#' @export
#' @export augment.lfq_fit
augment.lfq_fit <- function(x, ...) {
  x$residuals
}
