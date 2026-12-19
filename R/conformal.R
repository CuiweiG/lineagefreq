#' Conformal prediction intervals for lineage frequencies
#'
#' Replaces the parametric intervals of \code{\link{forecast}} by
#' intervals whose half-width is an empirical quantile of absolute
#' forecast errors on the frequency scale. Two methods are available:
#' a split of the series into a fitting part and a calibration part,
#' and adaptive conformal inference (ACI) on one-step-ahead forecasts
#' from a rolling origin. Neither method gives a finite-sample
#' coverage guarantee for the returned multi-step forecast; Details
#' states what each one does and does not provide.
#'
#' @param fit An \code{lfq_fit} object (any engine).
#' @param data The \code{lfq_data} object used to fit the model.
#' @param horizon Number of days to forecast. Default 28.
#' @param ci_level Target coverage level. Default 0.95.
#' @param method Conformal method: \code{"split"} (default) for
#'   split conformal prediction, or \code{"aci"} for adaptive
#'   conformal inference.
#' @param cal_fraction Fraction of the dates, taken from the end of
#'   the series, that forms the calibration set (split conformal
#'   only). Default 0.3.
#' @param gamma Step size of the adaptive conformal inference update
#'   (ACI only). Default 0.05. Larger values react faster to misses
#'   and give less stable interval widths.
#' @param seed Random seed, set before the simulation in
#'   \code{\link{forecast}} that gives the point forecasts. Default
#'   \code{NULL}.
#' @param min_train Minimum number of days between the first date and
#'   a forecast origin of the rolling-origin step (ACI only). Default
#'   42, as in \code{\link{backtest}}.
#'
#' @return An \code{lfq_forecast} object in which \code{.lower} and
#'   \code{.upper} of the forecast rows are the conformal bounds,
#'   clipped to \eqn{[0, 1]}. The object is compatible with
#'   \code{\link[ggplot2]{autoplot}} and other forecast methods.
#'
#'   For \code{method = "aci"} the object has an attribute
#'   \code{"aci"}, a list with
#'   \describe{
#'     \item{trajectory}{A tibble with one row per lineage and step of
#'       the online sequence: \code{lineage}, \code{step},
#'       \code{origin_date}, \code{target_date}, \code{predicted},
#'       \code{observed}, \code{score}, \code{alpha_t}, \code{radius},
#'       \code{lower}, \code{upper} and \code{err}.}
#'     \item{final}{A tibble with one row per lineage: the level
#'       \code{alpha} and the half-width \code{radius} used for the
#'       forecast rows, and the number of scores \code{n_scores}.}
#'     \item{alpha}{The target miss rate, \code{1 - ci_level}.}
#'     \item{gamma}{The step size.}
#'   }
#'
#' @details
#' \strong{Split method.} The last \code{cal_fraction} of the dates
#' form the calibration set. The model is refitted to the earlier
#' dates, and the scores are the absolute differences between observed
#' and predicted frequencies on the calibration dates, pooled over
#' lineages and over dates that lie one to several steps beyond the
#' end of the fitting part. The half-width is the \eqn{k}-th smallest
#' of the \eqn{n} scores, with
#' \eqn{k = \lceil (1 - \alpha)(n + 1) \rceil}{k = ceiling((1 - alpha)(n + 1))}
#' and \eqn{\alpha = 1 -} \code{ci_level}; no value between two
#' scores is taken. When \eqn{k} exceeds \eqn{n}, that is when
#' \eqn{(1 - \alpha)(1 + 1/n) > 1}, the largest score is used. The
#' interval is then narrower than that rule asks for, which would be
#' the whole range; at the default \code{ci_level} this is the case
#' with fewer than 19 scores. The half-width is applied to every
#' lineage and every forecast date of the model fitted to all the
#' data.
#'
#' Split conformal prediction covers a new observation with
#' probability at least \eqn{1 - \alpha} when the calibration scores
#' and the score of the new observation are exchangeable (Vovk et al.
#' 2005). That condition is not met here: frequencies at successive
#' dates are not exchangeable, the calibration errors and the returned
#' forecast come from different fits, and the scores mix lineages and
#' horizons. The intervals therefore have no coverage guarantee. Their
#' width is taken from recent out-of-sample errors, and their coverage
#' on a given data set has to be checked empirically.
#'
#' \strong{Adaptive conformal inference} (Gibbs and Candes 2021).
#' Every date that lies at least \code{min_train} days after the first
#' date, except the last date, is used as a forecast origin: the model
#' is refitted to the data up to the origin and predicts the
#' frequencies at the next observed date. For each lineage this gives
#' a sequence of out-of-sample predictions \eqn{\hat y_t}{yhat_t},
#' observations \eqn{y_t} and scores
#' \eqn{s_t = |y_t - \hat y_t|}{s_t = |y_t - yhat_t|},
#' \eqn{t = 1, \ldots, T}. Starting from \eqn{\alpha_1 = \alpha},
#' step \eqn{t}
#' \enumerate{
#'   \item issues the interval
#'     \eqn{\hat y_t \pm q_t}{yhat_t -/+ q_t}, where
#'     \eqn{q_t} is the empirical \eqn{(1 - \alpha_t)} quantile of the
#'     earlier scores \eqn{s_1, \ldots, s_{t-1}} (the smallest score
#'     with at least that fraction of them at or below it);
#'   \item sets \eqn{\mathrm{err}_t = 1}{err_t = 1} if \eqn{y_t}
#'     lies outside the interval and
#'     \eqn{\mathrm{err}_t = 0}{err_t = 0} otherwise;
#'   \item updates
#'     \eqn{\alpha_{t+1} = \alpha_t + \gamma (\alpha - \mathrm{err}_t)}{alpha_{t+1} = alpha_t + gamma (alpha - err_t)}.
#' }
#' The interval is the whole range \eqn{[0, 1]} when
#' \eqn{\alpha_t \le 0}, and also at \eqn{t = 1}, when there are no
#' earlier scores. It is empty when \eqn{\alpha_t \ge 1}; then
#' \eqn{\mathrm{err}_t = 1}{err_t = 1} and the bounds are \code{NA}.
#' The forecast rows of a lineage use the last level,
#' \eqn{\alpha_{T+1}}, and all \eqn{T} scores of that lineage by the
#' same rule. The predictions of the online sequence are the
#' frequencies of the refitted model at the target date; the forecast
#' rows are centered on the forecast median, which comes from a
#' simulation. The refits use the engine and the pivot of \code{fit}
#' and otherwise the default settings of \code{\link{fit_model}}
#' (and the generation time of a \code{"piantham"} fit); an origin
#' whose refit fails is left out. Data with several rows per date and
#' lineage (locations) are not supported.
#'
#' What ACI guarantees is a property of the recorded online sequence,
#' for any sequence of data and without distributional assumptions:
#' \deqn{\Bigl| \frac{1}{T} \sum_{t=1}^{T} \mathrm{err}_t - \alpha
#'   \Bigr| \le \frac{\max(\alpha_1, 1 - \alpha_1) + \gamma}
#'   {\gamma T}}{|mean(err_t) - alpha| <= (max(alpha_1, 1 - alpha_1) + gamma) / (gamma T)}
#' (Gibbs and Candes 2021, Proposition 4.1). The long-run frequency of
#' misses of the one-step-ahead intervals of each lineage approaches
#' \eqn{\alpha}. The bound is loose for short series: it is below
#' \eqn{\alpha} only when \eqn{\gamma T} exceeds about
#' \eqn{1 / \alpha}.
#'
#' ACI does not give the following. It makes no statement about the
#' coverage probability of a single interval, and it gives no
#' finite-sample coverage for the returned forecast: the forecast
#' extends over several steps, while the scores and the bound concern
#' one step ahead. Lineage frequencies over time are not exchangeable,
#' so the coverage result for split conformal prediction does not
#' apply either. The procedure reaches its long-run miss frequency by
#' widening the interval after misses. With the default
#' \code{ci_level} and \code{gamma}, a miss lowers \eqn{\alpha_t} by
#' 0.0475 and a covered step raises it by 0.0025, so two misses close
#' together give \eqn{\alpha_t \le 0} and the interval \eqn{[0, 1]}
#' until enough covered steps have followed. A short series can
#' therefore end with whole-range intervals for some lineages.
#'
#' @references
#' Vovk V, Gammerman A, Shafer G (2005). \emph{Algorithmic Learning
#' in a Random World}. Springer.
#'
#' Gibbs I, Candes E (2021). Adaptive conformal inference under
#' distribution shift. \emph{Advances in Neural Information
#' Processing Systems}, 34.
#'
#' @seealso \code{\link{forecast}} for parametric prediction
#'   intervals, \code{\link{calibrate}} for calibration diagnostics.
#'
#' @examples
#' \donttest{
#' sim <- simulate_dynamics(n_lineages = 3,
#'   advantages = c("A" = 1.2, "B" = 0.8),
#'   n_timepoints = 20, seed = 1)
#' fit <- fit_model(sim, engine = "mlr")
#' fc_conf <- conformal_forecast(fit, sim, horizon = 21)
#' fc_conf
#'
#' # Adaptive conformal inference; the online sequence is kept
#' fc_aci <- conformal_forecast(fit, sim, horizon = 21, method = "aci")
#' attr(fc_aci, "aci")$final
#' }
#'
#' @export
conformal_forecast <- function(fit, data,
                               horizon      = 28L,
                               ci_level     = 0.95,
                               method       = c("split", "aci"),
                               cal_fraction = 0.3,
                               gamma        = 0.05,
                               seed         = NULL,
                               min_train    = 42L) {

  if (!inherits(fit, "lfq_fit")) {
    cli::cli_abort("{.arg fit} must be an {.cls lfq_fit} object.")
  }
  if (!is_lfq_data(data)) {
    cli::cli_abort("{.arg data} must be an {.cls lfq_data} object.")
  }

  method <- match.arg(method)
  assert_prob(ci_level, "ci_level")

  if (!is.null(seed)) set.seed(seed)

  if (method == "aci") {
    return(.aci_forecast(fit, data, horizon, ci_level, gamma, min_train))
  }

  scores <- .split_conformal_scores(fit, data, cal_fraction, seed)

  # Conformal quantile (Vovk et al. 2005, Theorem 2.2)
  q_hat <- .conformal_quantile(scores, 1 - ci_level)

  # Generate point forecasts from the original fit
  fc_parametric <- forecast(fit, horizon = horizon, ci_level = ci_level,
                            n_sim = 1000L)

  # Replace parametric intervals with conformal intervals
  fc <- fc_parametric
  fc_idx <- fc$.type == "forecast"
  fc$.lower[fc_idx] <- pmax(fc$.median[fc_idx] - q_hat, 0)
  fc$.upper[fc_idx] <- pmin(fc$.median[fc_idx] + q_hat, 1)

  fc
}


#' Split conformal quantile of calibration scores
#'
#' The k-th smallest score with k = ceiling((1 - alpha) * (n + 1)).
#' While (1 - alpha) * (1 + 1 / n) is at most 1,
#' `stats::quantile(scores, type = 1)` at that level gives this score
#' up to the rounding of the product, which can move it one rank up
#' when (1 - alpha) * (n + 1) is a whole number. When k exceeds n the
#' largest score is returned; split conformal prediction asks for an
#' infinite radius there. Missing scores are dropped, and `NA` is
#' returned when none is left.
#'
#' @noRd
.conformal_quantile <- function(scores, alpha) {
  scores <- scores[!is.na(scores)]
  n <- length(scores)
  if (n == 0L) return(NA_real_)
  # The tolerance keeps the rounding error of the product from moving
  # the rank up by one when (1 - alpha) * (n + 1) is a whole number.
  k <- ceiling((1 - alpha) * (n + 1) - 1e-9)
  unname(sort(scores))[min(max(k, 1), n)]
}


#' Compute split conformal calibration scores
#' @noRd
.split_conformal_scores <- function(fit, data, cal_fraction, seed) {

  all_dates <- sort(unique(data$.date))
  n_dates   <- length(all_dates)

  # Temporal split: use the last cal_fraction of dates for calibration
  n_cal    <- max(floor(n_dates * cal_fraction), 2L)
  cal_dates <- utils::tail(all_dates, n_cal)
  train_dates <- utils::head(all_dates, n_dates - n_cal)

  if (length(train_dates) < 3L) {
    cli::cli_abort("Insufficient training data after calibration split.")
  }

  # Refit on training portion
  train_data <- data[data$.date %in% train_dates, ]
  train_data <- structure(
    train_data,
    class        = class(data),
    lineages     = attr(data, "lineages"),
    date_range   = range(train_dates),
    n_timepoints = length(train_dates),
    has_location = attr(data, "has_location"),
    min_total    = attr(data, "min_total")
  )

  refit <- tryCatch(
    fit_model(train_data, engine = fit$engine),
    error = function(e) {
      cli::cli_abort("Model refit failed during conformal calibration: {e$message}")
    }
  )

  # Compute fitted values on calibration dates
  t0 <- min(train_dates)
  ts <- refit$time_scale
  lineages  <- refit$lineages
  non_pivot <- setdiff(lineages, refit$pivot)

  scores <- numeric(0)

  for (d in cal_dates) {
    d <- as.Date(d, origin = "1970-01-01")
    t_val <- as.numeric(d - t0) / ts

    log_num <- stats::setNames(
      c(0, refit$intercepts[non_pivot]),
      c(refit$pivot, non_pivot)
    )[lineages] +
      stats::setNames(
        c(0, refit$growth_rates[non_pivot]),
        c(refit$pivot, non_pivot)
      )[lineages] * t_val

    log_denom <- log_sum_exp(log_num)
    pred_freq <- exp(log_num - log_denom)

    obs <- data[data$.date == d, ]
    for (lin in lineages) {
      obs_row <- obs[obs$.lineage == lin, ]
      if (nrow(obs_row) == 1L) {
        scores <- c(scores, abs(obs_row$.freq - pred_freq[lin]))
      }
    }
  }

  scores
}


#' Forecast with adaptive conformal inference intervals
#'
#' Runs the online update of Gibbs and Candes (2021) per lineage on
#' one-step-ahead forecasts from a rolling origin and applies the last
#' level to the forecast of `fit`.
#'
#' @noRd
.aci_forecast <- function(fit, data, horizon, ci_level, gamma, min_train) {

  if (!is.numeric(gamma) || length(gamma) != 1L || !is.finite(gamma) ||
      gamma <= 0) {
    cli::cli_abort("{.arg gamma} must be a single positive number.")
  }
  if (!is.numeric(min_train) || length(min_train) != 1L ||
      !is.finite(min_train) || min_train < 0) {
    cli::cli_abort(
      "{.arg min_train} must be a single non-negative number of days."
    )
  }

  alpha    <- 1 - ci_level
  one_step <- .rolling_one_step(fit, data, min_train)

  if (nrow(one_step) == 0L) {
    cli::cli_abort(c(
      "No out-of-sample one-step forecast is available for ACI.",
      "i" = paste(
        "An origin needs {min_train} days of data before it and an",
        "observed date after it; a smaller {.arg min_train} gives more",
        "origins."
      ),
      "i" = paste(
        "Each lineage needs a single row per date: data with several",
        "locations are not supported."
      )
    ))
  }

  one_step$score <- abs(one_step$observed - one_step$predicted)

  lineages   <- fit$lineages
  trajectory <- vector("list", length(lineages))
  final      <- vector("list", length(lineages))

  for (i in seq_along(lineages)) {
    lin     <- lineages[i]
    lin_seq <- one_step[one_step$lineage == lin, ]
    lin_seq <- lin_seq[order(lin_seq$target_date), ]
    n_steps <- nrow(lin_seq)

    aci    <- .aci_sequence(lin_seq$score, alpha, gamma)
    bounds <- .aci_bounds(lin_seq$predicted, aci$radius)

    trajectory[[i]] <- tibble::tibble(
      lineage     = rep(lin, n_steps),
      step        = seq_len(n_steps),
      origin_date = lin_seq$origin_date,
      target_date = lin_seq$target_date,
      predicted   = lin_seq$predicted,
      observed    = lin_seq$observed,
      score       = lin_seq$score,
      alpha_t     = aci$alpha_t,
      radius      = aci$radius,
      lower       = bounds$lower,
      upper       = bounds$upper,
      err         = aci$err
    )
    final[[i]] <- tibble::tibble(
      lineage  = lin,
      alpha    = aci$alpha_next,
      radius   = .aci_radius(lin_seq$score, aci$alpha_next),
      n_scores = n_steps
    )
  }

  trajectory <- dplyr::bind_rows(trajectory)
  final      <- dplyr::bind_rows(final)

  # Point forecasts from the original fit
  fc <- forecast(fit, horizon = horizon, ci_level = ci_level,
                 n_sim = 1000L)

  fc_idx <- which(fc$.type == "forecast")
  radius <- final$radius[match(fc$.lineage[fc_idx], final$lineage)]
  bounds <- .aci_bounds(fc$.median[fc_idx], radius)
  fc$.lower[fc_idx] <- bounds$lower
  fc$.upper[fc_idx] <- bounds$upper

  attr(fc, "aci") <- list(
    trajectory = trajectory,
    final      = final,
    alpha      = alpha,
    gamma      = gamma
  )

  fc
}


#' One-step-ahead forecasts from a rolling origin
#'
#' For each origin date at least `min_train` days after the first
#' date (the last date excluded), refits the engine of `fit` to the
#' data up to the origin and predicts the frequencies at the next
#' observed date. Returns one row per origin and lineage with the
#' prediction and the observed frequency; origins whose refit fails
#' are left out.
#'
#' @noRd
.rolling_one_step <- function(fit, data, min_train) {

  all_dates <- sort(unique(data$.date))
  n_dates   <- length(all_dates)

  origin_idx <- which(as.numeric(all_dates - all_dates[1L]) >= min_train)
  origin_idx <- origin_idx[origin_idx < n_dates]

  rows <- list()

  for (i in origin_idx) {
    origin <- all_dates[i]
    target <- all_dates[i + 1L]

    train_data <- data[data$.date <= origin, ]
    train_data <- structure(
      train_data,
      class        = class(data),
      lineages     = attr(data, "lineages"),
      date_range   = c(min(train_data$.date), max(train_data$.date)),
      n_timepoints = length(unique(train_data$.date)),
      has_location = attr(data, "has_location"),
      min_total    = attr(data, "min_total")
    )

    fit_args <- list(data = train_data, engine = fit$engine,
                     pivot = fit$pivot)
    if (!is.null(fit$generation_time)) {
      fit_args$generation_time <- fit$generation_time
    }
    refit <- tryCatch(do.call(fit_model, fit_args),
                      error = function(e) NULL)
    if (is.null(refit)) next

    # Frequencies of the refitted model at the target date
    t_val   <- as.numeric(target - min(refit$date_range)) / refit$time_scale
    log_num <- refit$intercepts[refit$lineages] +
      refit$growth_rates[refit$lineages] * t_val
    pred    <- exp(log_num - log_sum_exp(log_num))

    obs      <- data[data$.date == target, ]
    obs_freq <- vapply(refit$lineages, function(lin) {
      f <- obs$.freq[obs$.lineage == lin]
      if (length(f) == 1L) f else NA_real_
    }, numeric(1))
    keep <- !is.na(obs_freq) & !is.na(pred)
    if (!any(keep)) next

    rows <- c(rows, list(tibble::tibble(
      lineage     = refit$lineages[keep],
      origin_date = origin,
      target_date = target,
      predicted   = unname(pred[keep]),
      observed    = unname(obs_freq[keep])
    )))
  }

  if (length(rows) == 0L) {
    return(tibble::tibble(
      lineage     = character(),
      origin_date = as.Date(character()),
      target_date = as.Date(character()),
      predicted   = numeric(),
      observed    = numeric()
    ))
  }

  dplyr::bind_rows(rows)
}


#' Adaptive conformal inference on a sequence of scores
#'
#' Online update of Gibbs and Candes (2021):
#' alpha_{t+1} = alpha_t + gamma * (alpha - err_t), where err_t is 1 if
#' score t exceeds the radius issued at level alpha_t from the scores
#' before t, and 0 otherwise.
#'
#' @return A list with `alpha_t`, `radius` and `err` (one value per
#'   score) and `alpha_next`, the level after the last update.
#' @noRd
.aci_sequence <- function(scores, alpha, gamma) {
  n_steps <- length(scores)
  alpha_t <- numeric(n_steps)
  radius  <- numeric(n_steps)
  err     <- integer(n_steps)

  level <- alpha
  for (t in seq_len(n_steps)) {
    alpha_t[t] <- level
    radius[t]  <- .aci_radius(scores[seq_len(t - 1L)], level)
    err[t]     <- as.integer(scores[t] > radius[t])
    level      <- level + gamma * (alpha - err[t])
  }

  list(alpha_t = alpha_t, radius = radius, err = err, alpha_next = level)
}


#' Interval half-width at level alpha_t
#'
#' Empirical (1 - alpha_t) quantile of `scores`: the smallest score
#' with at least that fraction of the scores at or below it. `Inf`
#' (whole range) if alpha_t <= 0 or there are no scores, `-Inf` (empty
#' interval) if alpha_t >= 1.
#'
#' alpha_t is a sum of multiples of gamma, so a level within 1e-9 of 0
#' or 1 is taken to be that bound. Without the tolerance a level that is
#' 0 in exact arithmetic can come out just above or just below 0
#' depending on the order of the additions, which differs between
#' platforms, and the interval would then be the whole range on one
#' platform and finite on another.
#'
#' @noRd
.aci_radius <- function(scores, alpha_t) {
  if (alpha_t >= 1 - 1e-9) return(-Inf)
  if (alpha_t <= 1e-9) return(Inf)
  n <- length(scores)
  if (n == 0L) return(Inf)
  # alpha_t is a sum of multiples of gamma; the tolerance keeps its
  # rounding error from moving the rank up by one.
  k <- ceiling(n * (1 - alpha_t) - 1e-9)
  sort(scores)[max(k, 1L)]
}


#' Interval bounds on the frequency scale
#'
#' `center` -/+ `radius`, clipped to lie between 0 and 1; `NA` for an
#' empty interval (`radius = -Inf`).
#'
#' @noRd
.aci_bounds <- function(center, radius) {
  empty <- radius == -Inf
  lower <- pmax(center - radius, 0)
  upper <- pmin(center + radius, 1)
  lower[empty] <- NA_real_
  upper[empty] <- NA_real_
  list(lower = lower, upper = upper)
}
