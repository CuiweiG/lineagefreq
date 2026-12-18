#' Decompose variant fitness into transmissibility and immune escape
#'
#' Partitions the observed growth advantage of each lineage into
#' two components: intrinsic transmissibility (fitness in a fully
#' naive population) and immune escape (additional fitness gained
#' from evading population immunity). This decomposition follows the
#' framework of Figgins and Bedford (2025), where the effective
#' fitness of lineage \eqn{v} is modeled as
#' \eqn{f_v(t) = \beta_v \cdot (1 - \pi_v(t))}
#' with \eqn{\beta_v} representing intrinsic transmissibility and
#' \eqn{\pi_v(t)} the proportion of the population with neutralizing
#' immunity against \eqn{v}.
#'
#' @param fit An \code{lfq_fit} object from \code{\link{fit_model}}.
#' @param landscape An \code{immune_landscape} object from
#'   \code{\link{immune_landscape}}.
#' @param generation_time Mean generation time in days. It links the
#'   growth rates of the fit to reproduction numbers (see Details).
#'
#' @return A \code{fitness_decomposition} object (S3 class) with
#'   components:
#'   \describe{
#'     \item{decomposition}{Tibble with one row per lineage and the
#'       columns below. The three components are growth rates
#'       relative to the pivot of the fit, per \code{time_scale} days
#'       of the fit (7 for the built-in engines), and satisfy
#'       \code{observed_advantage = beta + escape_contribution}.
#'       \describe{
#'         \item{\code{lineage}}{Lineage name.}
#'         \item{\code{observed_advantage}}{Fitted growth rate
#'           \eqn{\delta_v}; 0 for the pivot.}
#'         \item{\code{beta}}{Intrinsic transmissibility component,
#'           \eqn{(s / g) \log(\beta_v / \beta_{\text{ref}})}, obtained
#'           as the remainder.}
#'         \item{\code{escape_contribution}}{Immune escape component,
#'           positive for a lineage that meets less immunity than the
#'           pivot.}
#'         \item{\code{transmissibility_fraction},
#'           \code{escape_fraction}}{Absolute values of \code{beta}
#'           and of \code{escape_contribution}, each divided by the
#'           sum of the two absolute values. They add up to 1, and
#'           are shares of the advantage only when the two
#'           components have the same sign. When both components
#'           are zero the two fractions are 0.5. \code{NA} for the
#'           pivot.}
#'       }}
#'     \item{fit}{The input lfq_fit object.}
#'     \item{landscape}{The input immune_landscape.}
#'     \item{generation_time}{Generation time used.}
#'   }
#'
#' @details
#' The effective fitness \eqn{f_v(t)} is read as the effective
#' reproduction number of lineage \eqn{v},
#' \eqn{R_v(t) = \beta_v S_v(t)} with susceptible fraction
#' \eqn{S_v(t) = 1 - \pi_v(t)}, so that relative to the pivot
#' lineage of the fit
#' \deqn{\log\frac{R_v(t)}{R_{\text{ref}}(t)} =
#'   \log\frac{\beta_v}{\beta_{\text{ref}}} +
#'   \log\frac{S_v(t)}{S_{\text{ref}}(t)}.}
#' The package relates the growth rate \eqn{\delta_v} of a fit to
#' the relative reproduction number by
#' \eqn{R_v / R_{\text{ref}} = \exp(\delta_v \, g / s)}, where
#' \eqn{g} is the generation time and \eqn{s} the \code{time_scale}
#' of the fit, both in days (see \code{\link{growth_advantage}}).
#' Multiplying the identity by \eqn{s / g} and averaging over the
#' fitted period gives the decomposition on the scale of the fitted
#' growth rate:
#' \deqn{\delta_v = \frac{s}{g} \log\frac{\beta_v}{\beta_{\text{ref}}}
#'   + \text{escape}_v, \qquad
#'   \text{escape}_v = \frac{s}{g} \,
#'   \overline{\log\frac{S_v}{S_{\text{ref}}}}.}
#' The escape component is computed from the landscape, the bar
#' denoting the mean over its dates within the fitted period, and
#' the intrinsic component \code{beta} is
#' \eqn{\delta_v - \text{escape}_v}. A lineage that meets less
#' immunity than the pivot (\eqn{S_v > S_{\text{ref}}}) has a
#' positive escape component. To express a component as a ratio of
#' reproduction numbers, use \code{exp(component * generation_time /
#' time_scale)}; the two ratios multiply to the relative
#' reproduction number of \code{\link{growth_advantage}}.
#'
#' The fit has one growth rate per lineage for the whole period.
#' If immunity is constant over the period the decomposition is
#' exact under the model. If immunity changes, \eqn{\delta_v} is an
#' average of a growth rate that changes over time, and \code{beta}
#' equals \eqn{(s / g) \log(\beta_v / \beta_{\text{ref}})} only to
#' the extent that this average weights the dates equally.
#'
#' Only immunity estimates dated within the fitted period are used.
#' Several estimates for the same lineage and date are averaged.
#' Susceptible fractions below 0.01 are set to 0.01. A lineage of
#' the fit without an estimate in the period gets \code{NA}
#' components, with a warning; the call fails if this is the pivot.
#'
#' When the landscape holds a cross-immunity matrix \eqn{C}, the
#' immunity against lineage \eqn{j} on a date is taken as
#' \eqn{\min(1, \sum_i \pi_i C_{ij})}, the sum running over the
#' lineages of the landscape. A date enters this calculation only
#' if every lineage with a non-zero weight \eqn{C_{ij}} has an
#' estimate on it.
#'
#' @references
#' Figgins MD, Bedford T (2025). Jointly modeling variant frequencies
#' and case counts to estimate relative variant severity.
#' \emph{medRxiv}. \doi{10.1101/2024.12.02.24318334}
#'
#' @seealso \code{\link{immune_landscape}} for constructing the
#'   immunity input, \code{\link{selective_pressure}} for
#'   population-level summaries of the growth rates.
#'
#' @examples
#' \donttest{
#' sim <- simulate_dynamics(n_lineages = 3,
#'   advantages = c("A" = 1.3, "B" = 0.9),
#'   n_timepoints = 15, seed = 1)
#' fit <- fit_model(sim, engine = "mlr")
#'
#' imm_data <- data.frame(
#'   date = rep(unique(sim$.date), each = 3),
#'   lineage = rep(c("A", "B", "ref"), length(unique(sim$.date))),
#'   immunity = c(rep(c(0.2, 0.5, 0.4),
#'     length(unique(sim$.date))))
#' )
#' il <- immune_landscape(imm_data, date, lineage, immunity)
#' fd <- fitness_decomposition(fit, il, generation_time = 5)
#' fd
#' }
#'
#' @export
fitness_decomposition <- function(fit, landscape, generation_time) {

  if (!inherits(fit, "lfq_fit")) {
    cli::cli_abort("{.arg fit} must be an {.cls lfq_fit} object.")
  }
  if (!inherits(landscape, "immune_landscape")) {
    cli::cli_abort("{.arg landscape} must be an {.cls immune_landscape} object.")
  }
  if (missing(generation_time) || !is.numeric(generation_time) ||
      generation_time <= 0) {
    cli::cli_abort("{.arg generation_time} must be a positive number.")
  }

  pivot    <- fit$pivot
  lineages <- fit$lineages
  non_pivot <- setdiff(lineages, pivot)
  ts       <- fit$time_scale
  tau      <- generation_time / ts

  # Get growth rates
  deltas <- fit$growth_rates

  imm_est <- landscape$estimates

  # Match lineages between fit and landscape
  common <- intersect(lineages, landscape$lineages)
  if (length(common) < 2L) {
    cli::cli_abort(
      "Need at least 2 lineages in common between fit and landscape; found {length(common)}."
    )
  }

  # Immunity estimates dated within the fitted period
  period <- fit$date_range
  imm_est <- imm_est[!is.na(imm_est$immunity) & !is.na(imm_est$date), ]
  if (!is.null(period)) {
    imm_est <- imm_est[imm_est$date >= period[1] &
                         imm_est$date <= period[2], ]
  }
  period_txt <- if (is.null(period)) {
    "the landscape"
  } else {
    paste0("the fitted period (", format(period[1]), " to ",
           format(period[2]), ")")
  }

  if (nrow(imm_est) == 0L) {
    cli::cli_abort(
      "{.arg landscape} has no immunity estimate within {period_txt}."
    )
  }

  # Immunity by date (rows) and lineage of the landscape (columns);
  # NA where a lineage has no estimate on a date
  imm_dates <- sort(unique(as.character(imm_est$date)))
  imm_mat <- matrix(
    NA_real_, nrow = length(imm_dates), ncol = length(landscape$lineages),
    dimnames = list(imm_dates, landscape$lineages)
  )
  by_cell <- tapply(imm_est$immunity,
                    list(as.character(imm_est$date), imm_est$lineage),
                    mean)
  imm_mat[rownames(by_cell), colnames(by_cell)] <- by_cell

  # Apply cross-immunity if available: the immunity against a target
  # lineage on a date is the sum over source lineages of their
  # immunity times the cross-immunity weight. Sources with weight 0
  # do not need an estimate on that date.
  if (!is.null(landscape$cross_immunity)) {
    xim <- landscape$cross_immunity
    eff_mat <- imm_mat
    for (target in colnames(imm_mat)) {
      weights <- xim[colnames(imm_mat), target]
      sources <- weights != 0
      eff_mat[, target] <- drop(
        imm_mat[, sources, drop = FALSE] %*% weights[sources]
      )
    }
    imm_mat <- pmin(eff_mat, 1)
  }

  # Mean log susceptible fraction per lineage of the fit, with
  # S_v = 1 - pi_v and a floor to avoid log(0)
  log_s_all <- colMeans(log(pmax(1 - imm_mat, 0.01)), na.rm = TRUE)
  log_s <- stats::setNames(unname(log_s_all[lineages]), lineages)
  log_s[is.nan(log_s)] <- NA_real_

  if (is.na(log_s[pivot])) {
    cli::cli_abort(
      "No immunity estimate for the pivot {.val {pivot}} within {period_txt}."
    )
  }
  no_est <- non_pivot[is.na(log_s[non_pivot])]
  if (length(no_est) > 0L) {
    cli::cli_warn(
      c("No immunity estimate for {.val {no_est}} within {period_txt}.",
        "i" = "Components that need it are returned as {.code NA}.")
    )
  }

  # Decomposition on the scale of the fitted growth rate. With
  # R_v / R_ref = exp(delta_v * tau) and R_v = beta_v * S_v:
  #   delta_v = log(beta_v / beta_ref) / tau + log(S_v / S_ref) / tau
  # The second term is the escape component: positive when lineage v
  # meets less immunity than the pivot.
  rows <- list()
  for (lin in non_pivot) {
    delta <- unname(deltas[lin])

    escape_component <- unname(log_s[lin] - log_s[pivot]) / tau
    intrinsic_component <- delta - escape_component

    total_abs <- abs(intrinsic_component) + abs(escape_component)
    if (is.na(total_abs)) {
      trans_frac <- NA_real_
      esc_frac   <- NA_real_
    } else if (total_abs < 1e-10) {
      trans_frac <- 0.5
      esc_frac   <- 0.5
    } else {
      trans_frac <- abs(intrinsic_component) / total_abs
      esc_frac   <- abs(escape_component) / total_abs
    }

    rows <- c(rows, list(tibble::tibble(
      lineage                  = lin,
      observed_advantage       = delta,
      beta                     = intrinsic_component,
      escape_contribution      = escape_component,
      transmissibility_fraction = trans_frac,
      escape_fraction          = esc_frac
    )))
  }

  # Add pivot row
  rows <- c(list(tibble::tibble(
    lineage = pivot,
    observed_advantage = 0,
    beta = 0,
    escape_contribution = 0,
    transmissibility_fraction = NA_real_,
    escape_fraction = NA_real_
  )), rows)

  decomp <- dplyr::bind_rows(rows)


  structure(
    list(
      decomposition   = decomp,
      fit             = fit,
      landscape       = landscape,
      generation_time = generation_time
    ),
    class = "fitness_decomposition"
  )
}


#' @export
print.fitness_decomposition <- function(x, ...) {
  cli::cli_h3("Fitness decomposition")
  cli::cli_text(
    "Pivot: {x$fit$pivot}  |  Generation time: {x$generation_time} days"
  )
  cli::cli_text(
    "Components are growth rates per {x$fit$time_scale} days, relative to the pivot"
  )
  cat("\n")
  d <- x$decomposition[!is.na(x$decomposition$transmissibility_fraction), ]
  for (i in seq_len(nrow(d))) {
    row <- d[i, ]
    cli::cli_text(
      "{row$lineage}: {round(row$transmissibility_fraction * 100)}% intrinsic / {round(row$escape_fraction * 100)}% escape (delta = {round(row$observed_advantage, 4)})"
    )
  }
  invisible(x)
}


#' Tidy a fitness decomposition
#'
#' Returns the decomposition table of a \code{fitness_decomposition}
#' object.
#'
#' This is a method for the \code{\link[generics]{tidy}} generic,
#' which lineagefreq re-exports. The function can also be called by
#' its full name, \code{tidy.fitness_decomposition(x)}.
#'
#' @param x A \code{fitness_decomposition} object.
#' @param ... Unused.
#' @return A tibble with the decomposition results.
#' @export
#' @export tidy.fitness_decomposition
tidy.fitness_decomposition <- function(x, ...) {
  x$decomposition
}


#' Plot fitness decomposition
#'
#' Stacked bar plot showing the partition of growth advantage into
#' intrinsic transmissibility and immune escape components.
#'
#' @param x A \code{fitness_decomposition} object.
#' @param ... Unused.
#' @return A ggplot object.
#' @export
plot.fitness_decomposition <- function(x, ...) {

  d <- x$decomposition[x$decomposition$lineage != x$fit$pivot, ]

  plot_data <- tidyr::pivot_longer(
    d[, c("lineage", "beta", "escape_contribution")],
    cols = c("beta", "escape_contribution"),
    names_to = "component",
    values_to = "value"
  )

  plot_data$component <- ifelse(
    plot_data$component == "beta",
    "Intrinsic transmissibility",
    "Immune escape"
  )

  ggplot2::ggplot(plot_data,
    ggplot2::aes(x = .data$lineage, y = .data$value,
                 fill = .data$component)) +
    ggplot2::geom_col(position = "stack", alpha = 0.85) +
    ggplot2::geom_hline(yintercept = 0, linetype = "solid",
                        colour = "grey30") +
    ggplot2::labs(
      x = "Lineage", y = "Growth rate component",
      fill = "Component",
      title = "Fitness decomposition"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
}
