#' Pseudo-Prospective Evaluation of Conformal Prediction
#'
#' Simulates real-time deployment on a rolling origin: at each origin
#' the model is fitted to the data up to that date, and the conformal
#' intervals of its forecast are calibrated on the errors of earlier
#' forecasts whose target date has already been observed. The
#' calibration set expands over time and holds no error from a date
#' after the origin.
#'
#' @param data An \code{lfq_data} object.
#' @param engine Character; estimation engine (default \code{"mlr"}).
#' @param horizons Forecast horizons in days, positive whole numbers
#'   (default \code{c(7L, 14L)}). They are used in increasing order,
#'   each value once.
#' @param min_train Integer; minimum training window in days
#'   (default 42).
#' @param min_cal Integer; minimum number of calibration scores
#'   before conformal intervals are computed (default 5). Every
#'   earlier origin gives one score per lineage, so with five or more
#'   lineages one earlier origin is enough. The call needs at least
#'   \code{min_cal + 1} origins.
#' @param ci_level Numeric in (0,1); nominal coverage (default 0.95).
#' @param gamma Numeric; step size of the ACI update (default 0.05).
#' @param ... Passed to \code{fit_model()}.
#'
#' @return An \code{lfq_prospective} S3 object (list) with:
#'   \describe{
#'     \item{results}{Tibble with one row per origin, horizon and
#'       lineage: origin_date, target_date, horizon, lineage,
#'       predicted, observed, lower_param, upper_param, lower_static,
#'       upper_static, lower_aci, upper_aci, radius_static,
#'       radius_aci, alpha_aci (the ACI level used for the row),
#'       n_cal (the number of calibration scores), and the coverage
#'       indicators and widths of the three intervals.}
#'     \item{coverage}{Tibble summarizing cumulative coverage by
#'       method (parametric, static conformal, ACI) at each step.}
#'     \item{summary}{Tibble with method, overall coverage, mean
#'       width, Winkler score, over the rows for which intervals were
#'       issued. An empty ACI interval is counted as not covered and
#'       enters the mean width and the Winkler score of the ACI row
#'       as the interval of width zero at the prediction. In
#'       \code{results} its bounds and its width are \code{NA}.}
#'     \item{n_origins}{Total number of evaluation origins.}
#'   }
#'
#' @details
#' A step is one origin \eqn{t_i} and one horizon \eqn{h}:
#' \enumerate{
#'   \item Fit the model on data up to \eqn{t_i} and forecast the
#'         frequencies at the target date: the observed date after
#'         \eqn{t_i} that is closest to \eqn{t_i + h} and at most
#'         three days from it (the earlier one of two equally close
#'         dates). See the paragraph on target dates below.
#'   \item The calibration scores are the absolute forecast errors
#'         of the earlier steps with the same horizon whose target
#'         date is not after \eqn{t_i}. Intervals are computed once
#'         there are \code{min_cal} of them, counted over all
#'         lineages.
#'   \item Static conformal: the radius is the \eqn{k}-th smallest
#'         of the \eqn{n} calibration scores of all lineages, with
#'         \eqn{k = \lceil (1-\alpha)(n+1) \rceil}{k = ceiling((1-alpha)(n+1))},
#'         the order statistic of split conformal prediction; no
#'         value between two scores is taken. When \eqn{k} exceeds
#'         \eqn{n}, that is when \eqn{(1-\alpha)(1+1/n) > 1}, the
#'         largest score is used. The interval is then narrower than
#'         that rule asks for, which would be the whole range; at the
#'         default \code{ci_level} this is the case with fewer than
#'         19 scores. Every lineage of a step has the same radius.
#'   \item ACI: for each lineage, radius = empirical
#'         \eqn{(1-\alpha_t)} quantile of the calibration scores of
#'         that lineage, by the rule of
#'         \code{\link{conformal_forecast}}. The interval is the whole
#'         range \eqn{[0, 1]} when \eqn{\alpha_t \le 0} or the lineage
#'         has no score yet, and empty (bounds \code{NA}, counted as
#'         not covered) when \eqn{\alpha_t \ge 1}.
#'   \item Compare the intervals with the observed frequencies.
#' }
#'
#' \strong{Target dates.} The tolerance of three days lets a series
#' whose dates are a day or two off a regular spacing be evaluated:
#' the observed date has to lie within three days of \eqn{t_i + h}.
#' It is never the origin or a date before it, and a step without
#' such a date is skipped. The forecast is made for the observed date
#' itself, whether or not that date lies on the regular spacing on
#' which \code{\link{forecast}} places its dates, so a forecast is
#' always scored against an observation of the same day. With weekly
#' data a horizon of 4 days is therefore a forecast 7 days ahead,
#' scored against the observation of that day, while a horizon of 3
#' days gives no pairs and the call stops with an error. The column
#' \code{horizon} holds the horizon asked for and \code{target_date}
#' the observed date; the days from \code{origin_date} to
#' \code{target_date}, which is how far ahead the forecast looks, can
#' differ from \code{horizon} by up to three.
#'
#' \strong{What the ACI path provides.} A separate level is kept for
#' each lineage and horizon, as in \code{\link{conformal_forecast}}.
#' It starts at \eqn{\alpha = 1 -} \code{ci_level} and follows the
#' update of Gibbs and Candes (2021),
#' \deqn{\alpha_{t+1} = \alpha_t + \gamma (\alpha -
#'   \mathrm{err}_t),}{alpha_{t+1} = alpha_t + gamma (alpha - err_t),}
#' applied once the target date of step \eqn{t} is not after the
#' current origin. Here \eqn{\mathrm{err}_t = 1}{err_t = 1} if the
#' observed frequency of the lineage lies outside its ACI interval at
#' step \eqn{t}, and 0 otherwise. The level and the calibration
#' scores at an origin therefore use only outcomes observed by that
#' origin; no later observation enters an interval. The level is not
#' restricted to a range; it has to be able to pass 0 and 1 for the
#' following to hold.
#'
#' The guarantee is stated for immediate feedback only, that is, one
#' step ahead: the outcome of every step is known before the next
#' interval of that horizon is issued, which is the case when the
#' horizon is not longer than the spacing of the dates. Then, for the
#' \eqn{T} steps of a lineage at a horizon and for any data,
#' \deqn{\Bigl| \frac{1}{T} \sum_{t=1}^{T} \mathrm{err}_t - \alpha
#'   \Bigr| \le \frac{\max(\alpha, 1 - \alpha) + \gamma}
#'   {\gamma T}}{|mean(err_t) - alpha| <=
#'   (max(alpha, 1 - alpha) + gamma) / (gamma T)}
#' (Gibbs and Candes 2021, Proposition 4.1): a bound on the long-run
#' miss rate of each lineage. For longer horizons the outcome of a
#' step is known only after further intervals have been issued, so
#' that the update uses delayed feedback. No bound is stated for that
#' case.
#'
#' The bound concerns the frequency of misses along the sequence of
#' one lineage at one horizon. The ACI coverage in the
#' \code{summary} element is one minus the share of missed rows over
#' all lineages and horizons, a weighted mean of these frequencies.
#' It is not a coverage probability for a single interval, and
#' nothing is claimed for all lineages of a date at once. The bound
#' is loose for short series: it is below \eqn{\alpha} only when
#' \eqn{\gamma T} exceeds about \eqn{1 / \alpha}. The procedure
#' reaches its long-run frequency by moving the level a long way
#' after each miss: with the default \code{ci_level} and
#' \code{gamma}, two misses close together give
#' \eqn{\alpha_t \le 0} and the interval \eqn{[0, 1]} until enough
#' covered steps have followed. On the short series that are usual
#' for lineage data the level swings so much that the ACI intervals
#' are often the whole range \eqn{[0, 1]} or, mainly with a large
#' \code{gamma}, empty. The static conformal interval is then the
#' more useful summary of forecast error, although it has no such
#' property: frequencies at successive dates are not exchangeable,
#' so the coverage result for split conformal prediction applies
#' neither to it nor to the parametric interval.
#'
#' The prediction of a step is the median of the simulation behind
#' \code{\link{forecast}}, run for the target date; set a seed
#' before the call to reproduce a result. Each horizon is simulated
#' with a sequence of random numbers of its own, and all sequences
#' start at the state of the generator at the call. For a given seed
#' the rows of a horizon in \code{results} are therefore the same
#' whatever other horizons are evaluated with it; \code{coverage} and
#' \code{summary} are computed over all horizons of the call. Data
#' with more than one row per date and lineage (locations) are not
#' supported, and the call stops for them.
#'
#' This differs from \code{conformal_forecast()}, which returns one
#' forecast with conformal intervals. Here, the calibration set
#' expands over time, mimicking a surveillance agency accumulating
#' validation data.
#'
#' @references
#' Gibbs I, Candes E (2021). Adaptive conformal inference under
#' distribution shift. \emph{Advances in Neural Information Processing
#' Systems}, 34.
#'
#' @export
evaluate_prospective <- function(data,
                                  engine    = "mlr",
                                  horizons  = c(7L, 14L),
                                  min_train = 42L,
                                  min_cal   = 5L,
                                  ci_level  = 0.95,
                                  gamma     = 0.05,
                                  ...) {

  if (!inherits(data, "lfq_data")) {
    cli::cli_abort("{.arg data} must be an {.cls lfq_data} object.")
  }
  date_lineage <- data.frame(date = data$.date, lineage = data$.lineage)
  if (anyDuplicated(date_lineage) > 0L) {
    cli::cli_abort(paste(
      "{.arg data} must have one row per date and lineage;",
      "locations are not supported."
    ))
  }
  if (!is.numeric(horizons) || length(horizons) == 0L ||
      any(!is.finite(horizons)) || any(horizons < 1) ||
      any(horizons != round(horizons)) ||
      any(horizons > .Machine$integer.max)) {
    cli::cli_abort(
      "{.arg horizons} must be positive whole numbers of days."
    )
  }
  horizons <- sort(unique(as.integer(horizons)))
  assert_prob(ci_level, "ci_level")
  if (!is.numeric(gamma) || length(gamma) != 1L || !is.finite(gamma) ||
      gamma <= 0) {
    cli::cli_abort("{.arg gamma} must be a single positive number.")
  }

  alpha     <- 1 - ci_level
  lineages  <- attr(data, "lineages")
  dates     <- sort(unique(data$.date))
  n_dates   <- length(dates)
  min_date  <- min(dates)
  max_date  <- max(dates)

  # ── Determine all valid origin dates ────────────────────────────────
  eligible <- dates[as.numeric(dates - min_date) >= min_train]
  # Exclude last date (no observation to evaluate against)
  eligible <- eligible[eligible < max_date]

  if (length(eligible) < min_cal + 1L) {
    cli::cli_abort("Too few eligible origins ({length(eligible)}). Need at least {min_cal + 1}.")
  }

  cli::cli_text("Prospective evaluation: {length(eligible)} origins, {length(horizons)} horizons")

  # ── Storage ─────────────────────────────────────────────────────────
  all_results <- list()
  # Per horizon: the calibration scores, each with its lineage and the
  # date at which it becomes known; the ACI outcomes (1 for a miss)
  # that have not been used yet; and the ACI level of each lineage.
  # Levels are kept per horizon so that the outcome at one horizon
  # does not change the interval at another.
  h_keys      <- as.character(horizons)
  empty_rec   <- list(lineage = character(0), value = numeric(0),
                      known = as.Date(character(0)))
  cal_scores  <- stats::setNames(rep(list(empty_rec), length(h_keys)),
                                 h_keys)
  aci_pending <- cal_scores
  alpha_aci   <- stats::setNames(
    rep(list(stats::setNames(rep(alpha, length(lineages)), lineages)),
        length(h_keys)),
    h_keys
  )

  # The forecast of a step is simulated. Each horizon draws its random
  # numbers from a stream of its own, and so do the model fits; all
  # streams start at the state of the generator at the call. The rows
  # of a horizon are then the same whatever other horizons are
  # evaluated with it.
  rng_fit  <- .rng_state()
  rng_h    <- stats::setNames(rep(list(rng_fit), length(h_keys)), h_keys)
  rng_last <- NULL

  # ── Main loop: expanding window ─────────────────────────────────────
  for (idx in seq_along(eligible)) {
    origin <- eligible[idx]

    # Fit model on data up to origin
    train_data <- data[data$.date <= origin, ]
    for (a in c("lineages", "date_range", "n_timepoints",
                "has_location", "min_total")) {
      attr(train_data, a) <- attr(data, a)
    }
    class(train_data) <- class(data)
    attr(train_data, "date_range")   <- range(train_data$.date)
    attr(train_data, "n_timepoints") <- length(unique(train_data$.date))

    .rng_restore(rng_fit)
    fit <- tryCatch(
      fit_model(train_data, engine = engine, ...),
      error = function(e) NULL
    )
    rng_fit <- .rng_state()
    if (is.null(fit)) next

    for (h in horizons) {
      h_key      <- as.character(h)
      target_date <- origin + h

      # The target is the observed date after the origin that is
      # closest to origin + h and at most three days from it; an
      # observation at or before the origin is never a target
      close_dates <- dates[dates > origin &
                             abs(as.numeric(dates - target_date)) <= 3]
      if (length(close_dates) == 0) next
      target_date <- close_dates[
        which.min(abs(as.numeric(close_dates - target_date)))
      ]
      obs_at_target <- data[data$.date == target_date, ]

      # The parametric forecast for the target date itself
      .rng_restore(rng_h[[h_key]])
      fc_at_h <- tryCatch(
        .forecast_at(fit, target_date, ci_level),
        error = function(e) NULL
      )
      rng_h[[h_key]] <- .rng_state()
      rng_last <- rng_h[[h_key]]
      if (is.null(fc_at_h)) next

      # Lineages with a forecast and an observed frequency at the target
      fc_idx  <- match(lineages, fc_at_h$.lineage)
      obs_idx <- match(lineages, obs_at_target$.lineage)
      paired  <- !is.na(fc_at_h$.median[fc_idx]) &
        !is.na(obs_at_target$.freq[obs_idx])
      if (!any(paired)) next

      lins <- lineages[paired]
      pred <- fc_at_h$.median[fc_idx[paired]]
      obs  <- obs_at_target$.freq[obs_idx[paired]]

      # ACI online update of Gibbs and Candes,
      #   alpha_{t+1} = alpha_t + gamma * (alpha - err_t),
      # applied once the outcome of step t is known at this origin.
      # The level is not clipped: it has to be able to pass 0 (whole
      # range) and 1 (empty interval) for the long-run miss frequency
      # to hold.
      pending <- aci_pending[[h_key]]
      level   <- alpha_aci[[h_key]]
      matured <- pending$known <= origin
      for (j in which(matured)) {
        lin_j <- pending$lineage[j]
        level[lin_j] <- level[lin_j] + gamma * (alpha - pending$value[j])
      }
      alpha_aci[[h_key]] <- level
      pending <- lapply(pending, function(z) z[!matured])

      # Calibration scores of the step: those of earlier steps whose
      # target date is not after the origin
      cal_h   <- cal_scores[[h_key]]
      known   <- cal_h$known <= origin
      cal_res <- cal_h$value[known]
      cal_lin <- cal_h$lineage[known]
      n_cal   <- length(cal_res)

      if (n_cal >= min_cal) {
        # Static conformal
        radius_static <- .conformal_quantile(cal_res, alpha)
        lo_s <- pmax(pred - radius_static, 0)
        hi_s <- pmin(pred + radius_static, 1)

        # ACI per lineage, with the internals of conformal_forecast()
        radius_aci <- vapply(lins, function(lin) {
          .aci_radius(cal_res[cal_lin == lin], level[[lin]])
        }, numeric(1), USE.NAMES = FALSE)
        bounds_aci <- .aci_bounds(pred, radius_aci)
        lo_a <- bounds_aci$lower
        hi_a <- bounds_aci$upper

        # A miss is an observation outside the interval; an empty
        # interval (NA bounds) is always a miss
        covered <- !is.na(lo_a) & obs >= lo_a & obs <= hi_a
        pending$lineage <- c(pending$lineage, lins)
        pending$value   <- c(pending$value, as.numeric(!covered))
        pending$known   <- c(pending$known,
                             rep(target_date, length(lins)))
      } else {
        radius_static <- NA_real_
        lo_s <- NA_real_
        hi_s <- NA_real_
        radius_aci <- NA_real_
        lo_a <- NA_real_
        hi_a <- NA_real_
      }
      aci_pending[[h_key]] <- pending

      all_results[[length(all_results) + 1]] <- tibble::tibble(
        origin_date   = origin,
        target_date   = target_date,
        horizon       = h,
        lineage       = lins,
        predicted     = pred,
        observed      = obs,
        lower_param   = fc_at_h$.lower[fc_idx[paired]],
        upper_param   = fc_at_h$.upper[fc_idx[paired]],
        lower_static  = lo_s,
        upper_static  = hi_s,
        lower_aci     = lo_a,
        upper_aci     = hi_a,
        radius_static = radius_static,
        radius_aci    = radius_aci,
        alpha_aci     = unname(level[lins]),
        n_cal         = n_cal
      )

      # The errors of this step become calibration scores once its
      # target date has been reached
      cal_h$lineage <- c(cal_h$lineage, lins)
      cal_h$value   <- c(cal_h$value, abs(pred - obs))
      cal_h$known   <- c(cal_h$known, rep(target_date, length(lins)))
      cal_scores[[h_key]] <- cal_h
    }
  }

  # The generator is left where the last forecast ended, or the last
  # model fit when no forecast was made
  .rng_restore(if (is.null(rng_last)) rng_fit else rng_last)

  results_df <- dplyr::bind_rows(all_results)

  if (nrow(results_df) == 0) {
    cli::cli_abort("No valid forecast-observation pairs produced.")
  }

  # ── Compute cumulative coverage ───────────────────────────────────
  results_df <- results_df |>
    dplyr::mutate(
      covered_param  = observed >= lower_param & observed <= upper_param,
      covered_static = !is.na(lower_static) &
                       observed >= lower_static & observed <= upper_static,
      covered_aci    = !is.na(lower_aci) &
                       observed >= lower_aci & observed <= upper_aci,
      width_param    = upper_param - lower_param,
      width_static   = upper_static - lower_static,
      width_aci      = upper_aci - lower_aci
    )

  # Cumulative coverage over origins (averaging across lineages per origin)
  origin_cov <- results_df |>
    dplyr::filter(!is.na(lower_static)) |>
    dplyr::group_by(origin_date, horizon) |>
    dplyr::summarise(
      cov_param  = mean(covered_param, na.rm = TRUE),
      cov_static = mean(covered_static, na.rm = TRUE),
      cov_aci    = mean(covered_aci, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::arrange(origin_date) |>
    dplyr::mutate(
      cum_param  = cumsum(cov_param) / seq_len(dplyr::n()),
      cum_static = cumsum(cov_static) / seq_len(dplyr::n()),
      cum_aci    = cumsum(cov_aci) / seq_len(dplyr::n()),
      step       = seq_len(dplyr::n())
    )

  # ── Summary statistics ───────────────────────────────────────────
  valid <- results_df |> dplyr::filter(!is.na(lower_static))
  winkler <- function(lo, hi, obs, alpha) {
    w <- hi - lo
    below <- pmax(0, lo - obs)
    above <- pmax(0, obs - hi)
    mean(w + (2 / alpha) * (below + above), na.rm = TRUE)
  }

  # An empty ACI interval (NA bounds) is a miss; in the mean width
  # and the Winkler score it is the interval of width zero at the
  # prediction, so that the three ACI numbers refer to the same rows
  empty_aci <- is.na(valid$lower_aci)
  lo_aci <- ifelse(empty_aci, valid$predicted, valid$lower_aci)
  hi_aci <- ifelse(empty_aci, valid$predicted, valid$upper_aci)

  summary_df <- tibble::tibble(
    method = c("Parametric", "Static conformal", "ACI"),
    coverage = c(
      mean(valid$covered_param, na.rm = TRUE),
      mean(valid$covered_static, na.rm = TRUE),
      mean(valid$covered_aci, na.rm = TRUE)
    ),
    mean_width = c(
      mean(valid$width_param, na.rm = TRUE),
      mean(valid$width_static, na.rm = TRUE),
      mean(hi_aci - lo_aci, na.rm = TRUE)
    ),
    winkler_score = c(
      winkler(valid$lower_param, valid$upper_param, valid$observed, alpha),
      winkler(valid$lower_static, valid$upper_static, valid$observed, alpha),
      winkler(lo_aci, hi_aci, valid$observed, alpha)
    )
  )

  structure(
    list(
      results    = results_df,
      coverage   = origin_cov,
      summary    = summary_df,
      n_origins  = length(unique(results_df$origin_date)),
      ci_level   = ci_level,
      gamma      = gamma
    ),
    class = "lfq_prospective"
  )
}


#' State of the random number generator
#'
#' `.rng_state()` returns `.Random.seed`, which it creates first if no
#' random number has been drawn in the session; `.rng_restore()` puts
#' a state back.
#'
#' @noRd
.rng_state <- function() {
  if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    stats::runif(1L)
  }
  get(".Random.seed", envir = globalenv(), inherits = FALSE)
}

#' @noRd
.rng_restore <- function(state) {
  assign(".Random.seed", state, envir = globalenv())
}


#' @export
print.lfq_prospective <- function(x, ...) {
  cli::cli_h3("Prospective conformal evaluation")
  cli::cli_text("{x$n_origins} origins, {nrow(x$results)} forecast-obs pairs")
  cli::cli_text("Nominal coverage: {x$ci_level * 100}%")
  cli::cli_text("")
  for (i in seq_len(nrow(x$summary))) {
    s <- x$summary[i, ]
    cli::cli_text("{s$method}: coverage={round(s$coverage*100,1)}%, width={round(s$mean_width,4)}, Winkler={round(s$winkler_score,4)}")
  }
  invisible(x)
}


#' Plot Prospective Evaluation Results
#'
#' @param x An \code{lfq_prospective} object.
#' @param type Character; one of \code{"coverage"} (cumulative
#'   coverage over time), \code{"radius"} (conformal radius over
#'   time), or \code{"comparison"} (retrospective vs prospective).
#' @param ... Ignored.
#'
#' @return A ggplot object.
#' @export
plot.lfq_prospective <- function(x, type = c("coverage", "radius",
                                              "comparison"), ...) {
  type <- match.arg(type)

  if (type == "coverage") {
    cov_long <- x$coverage |>
      tidyr::pivot_longer(
        cols = c(cum_param, cum_static, cum_aci),
        names_to = "method", values_to = "coverage"
      ) |>
      dplyr::mutate(
        method = dplyr::case_when(
          method == "cum_param"  ~ "Parametric",
          method == "cum_static" ~ "Static conformal",
          method == "cum_aci"    ~ "ACI"
        )
      )

    ggplot2::ggplot(cov_long,
                    ggplot2::aes(x = step, y = coverage, colour = method)) +
      ggplot2::geom_line(linewidth = 0.6) +
      ggplot2::geom_hline(yintercept = x$ci_level, linetype = "dashed",
                          colour = "grey50") +
      ggplot2::scale_y_continuous(labels = .percent_axis_labels) +
      ggplot2::labs(x = "Evaluation step", y = "Cumulative coverage",
                    colour = NULL) +
      ggplot2::theme_classic()

  } else if (type == "radius") {
    radius_df <- x$results |>
      dplyr::filter(!is.na(radius_static)) |>
      dplyr::group_by(origin_date) |>
      dplyr::summarise(
        static = mean(radius_static, na.rm = TRUE),
        aci    = mean(radius_aci, na.rm = TRUE),
        .groups = "drop"
      ) |>
      tidyr::pivot_longer(cols = c(static, aci),
                          names_to = "method", values_to = "radius") |>
      dplyr::mutate(
        method = dplyr::case_when(
          method == "static" ~ "Static conformal",
          method == "aci"    ~ "ACI"
        )
      )

    ggplot2::ggplot(radius_df,
                    ggplot2::aes(x = origin_date, y = radius, colour = method)) +
      ggplot2::geom_line(linewidth = 0.6) +
      ggplot2::labs(x = "Origin date", y = "Conformal radius",
                    colour = NULL) +
      ggplot2::theme_classic()

  } else {
    # comparison: bar chart of coverage by method
    ggplot2::ggplot(x$summary,
                    ggplot2::aes(x = method, y = coverage,
                                 fill = method)) +
      ggplot2::geom_col(width = 0.6) +
      ggplot2::geom_hline(yintercept = x$ci_level, linetype = "dashed") +
      ggplot2::scale_y_continuous(labels = .percent_axis_labels,
                                  limits = c(0, 1)) +
      ggplot2::labs(x = NULL, y = "Coverage", fill = NULL) +
      ggplot2::theme_classic() +
      ggplot2::theme(legend.position = "none")
  }
}


#' Percent labels for axis breaks
#'
#' Formats proportions as percentages, all with the same number of
#' decimals: the smallest number, up to two, that shows every break
#' without rounding, so that breaks such as 0.925 and 0.95 are shown
#' as "92.5%" and "95.0%". Breaks that need more than two decimals are
#' rounded to two. If two different breaks would then get the same
#' label, decimals are added, up to eight, until the labels differ.
#' The labels are not those of scales::percent_format(), which chooses
#' its accuracy from the range of the breaks and groups thousands.
#' Written in base R so that the plot method does not need the
#' suggested package scales.
#'
#' @noRd
.percent_axis_labels <- function(x) {
  if (length(x) == 0L) return(character(0))
  pct    <- 100 * x
  fmt    <- function(digits) formatC(pct, format = "f", digits = digits)
  digits <- 0L
  while (digits < 2L &&
         any(abs(pct - round(pct, digits)) > 1e-8, na.rm = TRUE)) {
    digits <- digits + 1L
  }
  # Distinct breaks must not share a label
  n_breaks <- length(unique(pct[!is.na(pct)]))
  while (digits < 8L &&
         length(unique(fmt(digits)[!is.na(pct)])) < n_breaks) {
    digits <- digits + 1L
  }
  out <- paste0(fmt(digits), "%")
  out[is.na(x)] <- NA_character_
  out
}
