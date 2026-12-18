#' Population-level selective pressure from variant dynamics
#'
#' Summarizes the growth rates of a fitted model over the lineages
#' circulating on each date, weighted by their fitted frequencies.
#' The summaries are computed from genomic surveillance data alone,
#' without case counts or other epidemiological data.
#'
#' With \eqn{p_v(t)} the fitted frequency and \eqn{\delta_v} the
#' growth rate of lineage \eqn{v}, the two summaries are
#' \deqn{\bar{\delta}(t) = \sum_v p_v(t) \, \delta_v, \qquad
#'   V(t) = \sum_v p_v(t) \, (\delta_v - \bar{\delta}(t))^2 .}
#' Selective pressure as a summary of variant frequency dynamics is
#' discussed by Figgins and Bedford (2025).
#'
#' @param fit An \code{lfq_fit} object from \code{\link{fit_model}}.
#' @param method Aggregation method: \code{"mean"} (default) for
#'   the frequency-weighted mean growth rate \eqn{\bar{\delta}(t)},
#'   which is measured relative to the pivot lineage of the fit, or
#'   \code{"variance"} for the frequency-weighted variance of growth
#'   rates \eqn{V(t)}, which does not depend on the pivot.
#'
#' @return A tibble with columns:
#'   \describe{
#'     \item{date}{Date.}
#'     \item{pressure}{Selective pressure value.}
#'     \item{dominant_lineage}{Lineage with highest frequency.}
#'     \item{dominant_freq}{Frequency of dominant lineage.}
#'     \item{pivot}{Pivot (reference) lineage of the fit. With
#'       \code{method = "mean"}, \code{pressure} is relative to this
#'       lineage.}
#'   }
#'
#' @details
#' The growth rates of a fit are differences from its pivot lineage,
#' whose growth rate is 0 (see \code{\link{fit_model}}). With
#' \code{method = "mean"} the result is therefore the mean growth
#' rate of the circulating lineages relative to the pivot. It is
#' positive on a date when the frequency lies mostly with lineages
#' that grow faster than the pivot, and negative when it lies mostly
#' with slower ones. Fitting the same data with another pivot
#' \eqn{r'} subtracts the constant \eqn{\delta_{r'}} from the whole
#' series, so the sign and the level of the series describe the
#' choice of reference, not the epidemic. Compare series only
#' between fits with the same pivot, which the \code{pivot} column
#' records. The change of the series between two dates does not
#' depend on the pivot.
#'
#' With \code{method = "variance"} the result is the same for every
#' pivot. It measures how much the growth rates of co-circulating
#' lineages differ: it is large while lineages with different growth
#' rates share the frequency, and falls to zero as one lineage takes
#' over. For a fit with constant growth rates it is also the rate at
#' which the mean changes, \eqn{d\bar{\delta}/dt = V(t)} with
#' \eqn{t} in units of \code{time_scale} days, so the mean never
#' decreases over time.
#'
#' Both summaries concern the fitness of lineages relative to each
#' other. Whether the number of infections grows depends in addition
#' on the absolute growth rate of the reference, which lineage
#' frequencies do not determine. The summaries need no case counts,
#' hospitalizations or wastewater data, which makes them usable
#' where epidemiological reporting is incomplete or delayed.
#'
#' @references
#' Figgins MD, Bedford T (2025). Jointly modeling variant frequencies
#' and case counts to estimate relative variant severity.
#' \emph{medRxiv}. \doi{10.1101/2024.12.02.24318334}
#'
#' @examples
#' \donttest{
#' sim <- simulate_dynamics(n_lineages = 4,
#'   advantages = c("A" = 1.4, "B" = 1.1, "C" = 0.8),
#'   n_timepoints = 15, seed = 1)
#' fit <- fit_model(sim, engine = "mlr")
#' sp <- selective_pressure(fit)
#' sp
#'
#' # The variance does not depend on the pivot of the fit
#' selective_pressure(fit, method = "variance")
#' }
#'
#' @export
selective_pressure <- function(fit,
                               method = c("mean", "variance")) {

  if (!inherits(fit, "lfq_fit")) {
    cli::cli_abort("{.arg fit} must be an {.cls lfq_fit} object.")
  }

  method    <- match.arg(method)
  lineages  <- fit$lineages
  deltas    <- fit$growth_rates
  fitted_df <- fit$fitted_values
  dates     <- sort(unique(fitted_df$.date))

  rows <- list()

  for (d in dates) {
    d <- as.Date(d, origin = "1970-01-01")
    sub <- fitted_df[fitted_df$.date == d, ]

    freqs <- stats::setNames(sub$.fitted_freq, sub$.lineage)
    freqs <- freqs[lineages]

    if (method == "mean") {
      # Frequency-weighted mean growth rate, relative to the pivot
      pressure <- sum(freqs * deltas[lineages], na.rm = TRUE)
    } else {
      # Frequency-weighted variance; a common shift of the growth
      # rates, as from another pivot, cancels
      mean_delta <- sum(freqs * deltas[lineages], na.rm = TRUE)
      pressure <- sum(freqs * (deltas[lineages] - mean_delta)^2,
                      na.rm = TRUE)
    }

    dominant <- names(which.max(freqs))
    dominant_freq <- unname(freqs[dominant])

    rows <- c(rows, list(tibble::tibble(
      date           = d,
      pressure       = pressure,
      dominant_lineage = dominant,
      dominant_freq  = dominant_freq,
      pivot          = fit$pivot %||% NA_character_
    )))
  }

  dplyr::bind_rows(rows)
}
