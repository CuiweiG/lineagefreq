#' Extract growth advantage estimates
#'
#' Computes relative fitness of each lineage from a fitted model.
#' Supports four output formats for different use cases.
#'
#' @param fit An `lfq_fit` object returned by [fit_model()].
#' @param type Output type:
#'   * `"growth_rate"` (default): raw growth rate delta per
#'     `time_scale` days (typically per week).
#'   * `"relative_Rt"`: relative effective reproduction number.
#'     Requires `generation_time`.
#'   * `"selection_coefficient"`: relative Rt minus 1.
#'     Requires `generation_time`.
#'   * `"doubling_time"`: days for frequency ratio vs pivot to
#'     double (positive = growing) or halve (negative = declining).
#'     See Details for the interval.
#' @param generation_time Mean generation time in days. Required for
#'   `type = "relative_Rt"` and `"selection_coefficient"`. Common
#'   values: SARS-CoV-2 approximately 5 days, influenza approximately
#'   3 days.
#' @param ci_level Confidence level for intervals. Default uses the
#'   level from the fitted model.
#'
#' @return A tibble with columns:
#' \describe{
#'   \item{lineage}{Lineage name.}
#'   \item{estimate}{Point estimate.}
#'   \item{lower}{Lower confidence bound.}
#'   \item{upper}{Upper confidence bound.}
#'   \item{type}{Type of estimate.}
#'   \item{pivot}{Name of pivot (reference) lineage.}
#' }
#'
#' @details
#' The `"relative_Rt"` and `"selection_coefficient"` types use the
#' Piantham approximation (Piantham et al. 2022,
#' \doi{10.3390/v14112556}), which assumes:
#' \enumerate{
#'   \item Variants are in their exponential growth phase (not
#'     saturating due to population-level immunity).
#'   \item All variants share the same generation time distribution.
#'   \item Growth advantage reflects transmissibility differences;
#'     immune escape is not separately identified.
#' }
#' Confidence intervals for `"relative_Rt"` are computed in
#' log-space (Wald intervals on log-Rt), which is more accurate
#' than the linear delta method for ratios.
#'
#' The `"doubling_time"` is \eqn{T = \log(2) / \delta} in days, with
#' \eqn{\delta} the growth rate per day (the `"growth_rate"` value
#' divided by `time_scale`); it is negative (a halving time) for a
#' declining lineage. Its interval is the image of the growth rate
#' interval \eqn{[\delta_L, \delta_U]}:
#' \itemize{
#'   \item If \eqn{0 < \delta_L}, the interval is
#'     \eqn{[\log(2) / \delta_U, \log(2) / \delta_L]}; if
#'     \eqn{\delta_U < 0} it is the same expression, with both bounds
#'     negative.
#'   \item If the growth rate interval contains zero, the
#'     corresponding set of doubling times is not an interval: it is
#'     everything above \eqn{\log(2) / \delta_U} together with
#'     everything below \eqn{\log(2) / \delta_L}. The part that
#'     contains the estimate is returned. For a positive estimate
#'     this is `lower` \eqn{= \log(2) / \delta_U} and `upper = Inf`;
#'     for a negative estimate it is `lower = -Inf` and `upper`
#'     \eqn{= \log(2) / \delta_L}.
#' }
#' An infinite bound therefore means that the sign of growth is not
#' determined at this confidence level. The part of the set that is
#' not returned holds the times of opposite sign: halving times
#' longer than \eqn{\log(2) / |\delta_L|} when the estimate is
#' positive, doubling times longer than \eqn{\log(2) / \delta_U} when
#' it is negative. A growth rate estimate of exactly zero is reported
#' as `estimate = Inf` with the interval of a positive estimate. The
#' pivot lineage has `Inf` in all three columns. A lineage whose
#' growth rate estimate is missing has `NA` in all three columns, and
#' one whose standard error is missing has `NA` bounds, as for the
#' other types.
#'
#' @references
#' Piantham C, Linton NM, Nishiura H (2022). Predicting the
#' trajectory of replacements of SARS-CoV-2 variants using
#' relative reproduction numbers. \emph{Viruses}, 14(11):2556.
#' \doi{10.3390/v14112556}
#'
#' Abousamra E, Figgins M, Bedford T (2024). Fitness models provide
#' accurate short-term forecasts of SARS-CoV-2 variant frequency.
#' \emph{PLoS Computational Biology}, 20(9):e1012443.
#' \doi{10.1371/journal.pcbi.1012443}
#'
#' @examples
#' sim <- simulate_dynamics(
#'   n_lineages = 3,
#'   advantages = c("JN.1" = 1.3, "KP.3" = 0.9),
#'   n_timepoints = 15, seed = 42
#' )
#' fit <- fit_model(sim, engine = "mlr")
#'
#' # Growth rates per week
#' growth_advantage(fit, type = "growth_rate")
#'
#' # Relative Rt (needs generation time)
#' growth_advantage(fit, type = "relative_Rt", generation_time = 5)
#'
#' @export
growth_advantage <- function(fit,
                             type = c("growth_rate", "relative_Rt",
                                      "selection_coefficient",
                                      "doubling_time"),
                             generation_time = NULL,
                             ci_level = NULL) {

  if (!inherits(fit, "lfq_fit")) {
    cli::cli_abort("{.arg fit} must be an {.cls lfq_fit} object.")
  }

  type     <- match.arg(type)
  ci_level <- ci_level %||% fit$ci_level

  if (type %in% c("relative_Rt", "selection_coefficient") &&
      is.null(generation_time)) {
    cli::cli_abort(
      "{.arg generation_time} is required for type {.val {type}}."
    )
  }

  delta     <- fit$growth_rates
  pivot     <- fit$pivot
  ts        <- fit$time_scale
  vcov_m    <- fit$vcov_matrix
  non_pivot <- setdiff(fit$lineages, pivot)

  # Standard errors for delta (non-pivot only)
  delta_names <- paste0("delta_", non_pivot)
  delta_se <- stats::setNames(
    vapply(delta_names, function(nm) {
      idx <- match(nm, colnames(vcov_m))
      if (!is.na(idx)) sqrt(max(vcov_m[idx, idx], 0)) else NA_real_
    }, numeric(1L)),
    non_pivot
  )

  z <- stats::qnorm((1 + ci_level) / 2)

  # Build result row by row
  rows <- vector("list", length(fit$lineages))

  for (i in seq_along(fit$lineages)) {
    v <- fit$lineages[i]
    d <- delta[v]

    if (v == pivot) {
      ref_val <- switch(type,
        growth_rate           = 0,
        relative_Rt           = 1,
        selection_coefficient = 0,
        doubling_time         = Inf
      )
      rows[[i]] <- tibble::tibble(
        lineage  = v,
        estimate = ref_val,
        lower    = ref_val,
        upper    = ref_val,
        type     = type,
        pivot    = pivot
      )
      next
    }

    se <- delta_se[v]

    rows[[i]] <- switch(type,

      growth_rate = tibble::tibble(
        lineage  = v,
        estimate = d,
        lower    = d - z * se,
        upper    = d + z * se,
        type     = type,
        pivot    = pivot
      ),

      relative_Rt = {
        tau <- generation_time / ts
        rho <- exp(d * tau)
        tibble::tibble(
          lineage  = v,
          estimate = rho,
          lower    = exp((d - z * se) * tau),
          upper    = exp((d + z * se) * tau),
          type     = type,
          pivot    = pivot
        )
      },

      selection_coefficient = {
        tau <- generation_time / ts
        tibble::tibble(
          lineage  = v,
          estimate = exp(d * tau) - 1,
          lower    = exp((d - z * se) * tau) - 1,
          upper    = exp((d + z * se) * tau) - 1,
          type     = type,
          pivot    = pivot
        )
      },

      doubling_time = {
        # log(2) / delta is decreasing in delta on each side of zero, so
        # a growth rate interval that contains zero maps to two rays.
        # The ray holding the estimate is reported: it ends at the
        # growth bound with the sign of the estimate and is unbounded
        # on the other side.
        tol   <- 1e-10
        d_lo  <- d - z * se
        d_hi  <- d + z * se
        to_dt <- function(x) log(2) / x * ts
        # Doubling time at the growth bound `x` if `x` has the sign
        # `s`; the infinite value `open` if it does not.
        dt_or_open <- function(x, s, open) {
          if (is.na(x)) NA_real_ else if (s * x > tol) to_dt(x) else open
        }

        if (!is.finite(d)) {
          # No growth rate estimate: nothing to report
          dt_est <- NA_real_
          dt_lo  <- NA_real_
          dt_hi  <- NA_real_
        } else if (abs(d) < tol) {
          dt_est <- Inf
          dt_lo  <- dt_or_open(d_hi, 1, Inf)
          dt_hi  <- Inf
        } else if (d > 0) {
          dt_est <- to_dt(d)
          dt_lo  <- to_dt(d_hi)
          dt_hi  <- dt_or_open(d_lo, 1, Inf)
        } else {
          dt_est <- to_dt(d)
          dt_lo  <- dt_or_open(d_hi, -1, -Inf)
          dt_hi  <- to_dt(d_lo)
        }

        tibble::tibble(
          lineage  = v,
          estimate = dt_est,
          lower    = dt_lo,
          upper    = dt_hi,
          type     = type,
          pivot    = pivot
        )
      }
    )
  }

  dplyr::bind_rows(rows)
}
