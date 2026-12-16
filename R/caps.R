#' Compositional Adaptive Prediction Sets (CAPS)
#'
#' Computes prediction intervals for forecast lineage frequencies. For
#' each horizon the interval is the forecast median plus or minus a
#' radius estimated from the absolute forecast errors of a rolling-origin
#' backtest of \code{data}, clipped to \eqn{[0, 1]}. The interface is
#' experimental and may change.
#'
#' @param fit An \code{lfq_fit} object from \code{\link{fit_model}}. It
#'   supplies the point forecasts and the engine used in the backtest.
#' @param data An \code{lfq_data} object, normally the data \code{fit}
#'   was estimated from. The backtest is run on it.
#' @param horizons Integer vector of forecast horizons in days. Default
#'   \code{c(7, 14, 21, 28)}.
#' @param alpha Nominal miscoverage rate. Default 0.05, for 95%
#'   intervals.
#' @param gamma_0 Base learning rate behind the per-horizon rate stored
#'   in \code{params}. Default 0.05. It does not change the intervals.
#' @param method \code{"caps"} (default) multiplies the radius by the
#'   dimension factor given in Details. \code{"caps_static"} and
#'   \code{"caps_marginal"} leave that factor out and return the same
#'   intervals as each other; \code{"caps_static"} also sets the stored
#'   learning rate to zero.
#' @param n_sim Number of parameter draws for the forecasts from
#'   \code{fit}. Default 1000.
#' @param ... Further arguments passed to \code{\link{backtest}}:
#'   \code{origins}, or the engine arguments that \code{backtest()}
#'   accepts. \code{engines}, \code{horizons} and \code{min_train} are
#'   set internally and cannot be supplied.
#'
#' @return An object of class \code{caps_forecast}, a list with elements:
#'   \describe{
#'     \item{\code{forecasts}}{Tibble with one row per horizon, forecast
#'       date and lineage, and columns \code{horizon}, \code{lineage},
#'       \code{target_date}, \code{predicted} (forecast median),
#'       \code{lower_param} and \code{upper_param} (95% parametric
#'       interval from \code{forecast()}), \code{caps_lower} and
#'       \code{caps_upper} (CAPS interval), \code{caps_radius} and
#'       \code{caps_method}. Empty if no horizon could be calibrated.}
#'     \item{\code{params}}{Named list with one entry per horizon, each
#'       a list with \code{horizon}, \code{R_hat} (variance ratio used),
#'       \code{r_base} (radius before the dimension factor),
#'       \code{gamma_h} (learning rate), \code{alpha_t} (equal to
#'       \code{alpha}), \code{n_cal} (number of backtest errors),
#'       \code{q_base} (quantile of the absolute errors),
#'       \code{skew_ratio} and \code{strategy} (\code{"quantile"} or
#'       \code{"variance-ratio"}). For a horizon with fewer than three
#'       backtest errors the entry holds only \code{horizon},
#'       \code{R_hat = NA}, \code{r_base = NA}, \code{gamma_h = gamma_0}
#'       (whatever the method), \code{alpha_t}, \code{n_cal = 0} and
#'       \code{q_base = NA}.}
#'     \item{\code{R_hat}}{Named numeric vector of estimated variance
#'       ratios by horizon, \code{NA} where none could be estimated.}
#'     \item{\code{psi_K}}{Dimension factor applied to the radius.}
#'     \item{\code{method}, \code{alpha}, \code{gamma_0}, \code{horizons}}{The
#'       arguments as supplied.}
#'     \item{\code{K}, \code{lineages}}{Number and names of the lineages
#'       in \code{fit}.}
#'   }
#'
#' @details
#' For each horizon \eqn{h} the function takes the parametric forecast of
#' \code{fit} from \code{\link{forecast}} and runs \code{\link{backtest}}
#' on \code{data} with the engine of \code{fit} and
#' \code{min_train = 42}. The backtest errors (predicted minus observed
#' frequency) at that horizon are pooled over origins and lineages, and
#' the radius is built in three steps.
#' \enumerate{
#'   \item \eqn{q(h)} is the empirical quantile of the \eqn{n} absolute
#'     errors at level
#'     \eqn{\min(1, \lceil (1 - \alpha)(n + 1) \rceil / n)}{min(1, ceiling((1 - alpha)(n + 1)) / n)},
#'     as in split conformal prediction.
#'   \item The variance ratio \eqn{\hat{R}(h)}{R(h)} divides the
#'     variance implied by the 95% intervals of the backtest (their
#'     half-width over 1.96, squared and averaged) by the mean squared
#'     error. Values below one indicate intervals that are too narrow.
#'     If the mean absolute error is at most twice the median absolute
#'     error, \eqn{q(h)} is multiplied by
#'     \eqn{\sqrt{\max(1, 1 / \hat{R}(h))}}{sqrt(max(1, 1 / R(h)))};
#'     otherwise it is left unchanged. Where the ratio cannot be
#'     estimated, 0.5 is used.
#'   \item With \code{method = "caps"} and more than two lineages the
#'     radius is multiplied by
#'     \deqn{\psi(K) = \left( \frac{\Gamma((K - 1)/2 + 1)}{\pi^{(K - 1)/2}} \right)^{1/(K - 1)}}{psi(K) = (gamma((K - 1)/2 + 1) / pi^((K - 1)/2))^(1 / (K - 1))}
#'     where \eqn{K} is the number of lineages. The factor is below one
#'     for 3 to 13 lineages and above one from 14.
#' }
#' The same radius is used for every lineage and for every forecast date
#' up to the horizon, so a date can appear in \code{forecasts} under
#' more than one horizon.
#'
#' Limits of the current implementation:
#' \itemize{
#'   \item The learning rate \code{gamma_h} is stored but no online
#'     update of the radius is made. It equals \code{gamma_0} times
#'     \eqn{\max(0, 1 - \hat{R}(h))}{max(0, 1 - R(h))}; it is zero with
#'     \code{method = "caps_static"}, and \code{gamma_0} for a horizon
#'     with fewer than three backtest errors.
#'   \item The radius is a conformal quantile multiplied by the two
#'     factors above, from errors pooled over lineages and overlapping
#'     forecast origins. The coverage guarantee of split conformal
#'     prediction does not carry over to it; check empirical coverage,
#'     for example with \code{\link{evaluate_caps}}.
#'   \item The backtest refits the engine with its default settings
#'     unless they are repeated in \code{...}, and with the default
#'     \code{origins} it needs at least two dates 42 or more days after
#'     the first.
#'   \item A horizon is left out of \code{forecasts} without a warning
#'     of its own if \code{forecast()} fails for it (for example when it
#'     is shorter than the interval between sampling dates) or if it has
#'     fewer than three backtest errors; \code{backtest()} warns when it
#'     produces no rows at all. If \code{forecast()} fails for every
#'     horizon, \code{caps_forecast()} stops with an error.
#'   \item \code{lower_param} and \code{upper_param} are 95% intervals
#'     whatever the value of \code{alpha}.
#'   \item The forecasts and the backtest are simulation-based, so
#'     results differ between calls unless the random seed is set.
#' }
#'
#' @seealso \code{\link{evaluate_caps}} to compare coverage on backtest
#'   data, \code{\link{conformal_forecast}} and
#'   \code{\link{conformal_forecast_joint}} for split conformal
#'   intervals, \code{\link{backtest}}.
#'
#' @examples
#' x <- lfq_data(influenza_h3n2, lineage = clade, date = date,
#'               count = count, total = total)
#' fit <- fit_model(x, engine = "mlr")
#'
#' set.seed(1)
#' caps <- caps_forecast(fit, x, horizons = 14)
#' caps
#' caps$forecasts
#'
#' @export
caps_forecast <- function(fit,
                          data,
                          horizons = c(7L, 14L, 21L, 28L),
                          alpha    = 0.05,
                          gamma_0  = 0.05,
                          method   = c("caps", "caps_static", "caps_marginal"),
                          n_sim    = 1000L,
                          ...) {

  method <- match.arg(method)

  if (!inherits(fit, "lfq_fit")) {
    cli::cli_abort("{.arg fit} must be an {.cls lfq_fit} object.")
  }
  if (!inherits(data, "lfq_data")) {
    cli::cli_abort("{.arg data} must be an {.cls lfq_data} object.")
  }

  lineages <- fit$lineages
  K        <- length(lineages)

  # ─── Stage 0: Generate parametric forecasts ──────────────────────────
  parametric_forecasts <- list()
  for (h in horizons) {
    fc <- tryCatch(
      forecast(fit, horizon = h, n_sim = n_sim),
      error = function(e) NULL
    )
    if (!is.null(fc)) {
      parametric_forecasts[[as.character(h)]] <- fc
    }
  }

  if (length(parametric_forecasts) == 0) {
    cli::cli_abort("Could not generate parametric forecasts for any horizon.")
  }

  # ─── Stage 1: Internal backtest for calibration ──────────────────────
  cli::cli_text("[CAPS] Running internal backtest for calibration...")

  bt <- tryCatch(
    backtest(data, engines = fit$engine, horizons = horizons,
             min_train = 42L, ...),
    error = function(e) {
      cli::cli_abort("Backtest failed: {e$message}")
    }
  )

  # bt is an lfq_backtest tibble directly
  # Columns: origin_date, target_date, horizon, engine, lineage,
  #          predicted, lower, upper, observed

  # Variance ratios R_hat(h)
  R_hat <- .caps_variance_ratios(bt, horizons)
  cli::cli_text("[CAPS] Variance ratios: {paste(sprintf('h=%dd R=%.2f', horizons, R_hat), collapse = ', ')}")

  # Residuals by horizon
  residuals_by_h <- .caps_residuals_by_horizon(bt, horizons)

  # ─── Stage 2: Horizon-specific CAPS parameters ──────────────────────
  caps_params <- list()
  for (i in seq_along(horizons)) {
    h     <- horizons[i]
    h_key <- as.character(h)
    resids <- residuals_by_h[[h_key]]

    if (is.null(resids) || length(resids) < 3L) {
      caps_params[[h_key]] <- list(
        horizon = h, R_hat = NA_real_, r_base = NA_real_,
        gamma_h = gamma_0, alpha_t = alpha, n_cal = 0L,
        q_base = NA_real_
      )
      next
    }

    Rh <- R_hat[i]
    if (is.na(Rh) || Rh <= 0) Rh <- 0.5

    # Conformal quantile
    n_cal   <- length(resids)
    q_level <- min(ceiling((1 - alpha) * (n_cal + 1)) / n_cal, 1)
    q_base  <- as.numeric(stats::quantile(abs(resids), probs = q_level,
                                           na.rm = TRUE))

    # Adaptive strategy based on residual distribution shape
    skew_ratio <- mean(abs(resids)) / stats::median(abs(resids))

    if (skew_ratio > 2) {
      # Heavy-tailed residuals (e.g., influenza): variance-ratio correction
      # would over-inflate. Use pure quantile instead.
      r_base_h <- q_base
      strategy <- "quantile"
    } else {
      # Approximately symmetric residuals: apply variance-ratio correction
      r_base_h <- q_base * sqrt(max(1, 1 / Rh))
      strategy <- "variance-ratio"
    }

    # Horizon-specific learning rate
    gamma_h <- if (method == "caps_static") 0 else gamma_0 * max(0, 1 - Rh)

    caps_params[[h_key]] <- list(
      horizon = h, R_hat = Rh, r_base = r_base_h,
      gamma_h = gamma_h, alpha_t = alpha,
      n_cal = n_cal, q_base = q_base,
      skew_ratio = skew_ratio, strategy = strategy
    )
  }

  # ─── Stage 3: Compositional dimension correction ────────────────────
  if (K > 2L && method == "caps") {
    psi_K <- (gamma((K - 1) / 2 + 1) / (pi^((K - 1) / 2)))^(1 / (K - 1))
  } else {
    psi_K <- 1
  }
  cli::cli_text("[CAPS] Dimension correction psi({K}) = {round(psi_K, 4)}")

  # ─── Stage 4: Apply CAPS intervals to parametric forecasts ──────────
  result_rows <- list()

  for (h_key in names(parametric_forecasts)) {
    h      <- as.integer(h_key)
    fc     <- parametric_forecasts[[h_key]]
    params <- caps_params[[h_key]]

    if (is.null(params) || is.na(params$r_base)) next

    # Extract forecast rows only (not fitted values)
    fc_future <- fc[fc$.type == "forecast", ]
    if (nrow(fc_future) == 0) next

    # CAPS radius
    r_caps <- params$r_base * psi_K

    # Build result tibble matching backtest column conventions
    for (ri in seq_len(nrow(fc_future))) {
      row <- fc_future[ri, ]
      result_rows[[length(result_rows) + 1L]] <- tibble::tibble(
        horizon       = h,
        lineage       = row$.lineage,
        target_date   = row$.date,
        predicted     = row$.median,
        lower_param   = row$.lower,
        upper_param   = row$.upper,
        caps_lower    = max(0, row$.median - r_caps),
        caps_upper    = min(1, row$.median + r_caps),
        caps_radius   = r_caps,
        caps_method   = method
      )
    }
  }

  forecasts_df <- if (length(result_rows) > 0) {
    dplyr::bind_rows(result_rows)
  } else {
    tibble::tibble()
  }

  # ─── Return ─────────────────────────────────────────────────────────
  structure(
    list(
      forecasts = forecasts_df,
      params    = caps_params,
      R_hat     = R_hat,
      psi_K     = psi_K,
      method    = method,
      alpha     = alpha,
      gamma_0   = gamma_0,
      horizons  = horizons,
      K         = K,
      lineages  = lineages
    ),
    class = "caps_forecast"
  )
}


#' Evaluate CAPS coverage on backtest data
#'
#' Compares three sets of prediction intervals on the later origins of a
#' rolling-origin backtest: the parametric intervals stored in
#' \code{bt}, split conformal intervals calibrated on the earlier
#' origins, and the CAPS intervals given by \code{caps}. Coverage, mean
#' width and Winkler score are reported by horizon. The interface is
#' experimental and may change.
#'
#' @param caps A \code{caps_forecast} object from
#'   \code{\link{caps_forecast}}. It supplies the horizons, \code{alpha}
#'   and the radius for each horizon.
#' @param bt An \code{lfq_backtest} object from \code{\link{backtest}}
#'   that covers the horizons of \code{caps}. Rows are not filtered by
#'   engine, so it should hold one engine, the one used for \code{caps}.
#'
#' @return A tibble with one row per horizon and columns:
#'   \describe{
#'     \item{\code{horizon}}{Forecast horizon in days.}
#'     \item{\code{R_hat}}{Variance ratio stored in \code{caps}.}
#'     \item{\code{para_cov}, \code{para_width}, \code{para_winkler}}{Coverage,
#'       mean width and Winkler score of the parametric intervals in
#'       \code{bt}.}
#'     \item{\code{conf_cov}, \code{conf_width}, \code{conf_winkler}}{The
#'       same for the split conformal intervals.}
#'     \item{\code{caps_cov}, \code{caps_width}, \code{caps_winkler}}{The
#'       same for the CAPS intervals.}
#'     \item{\code{n_test}}{Number of test rows, one per origin and
#'       lineage.}
#'   }
#'   A horizon is left out if it has fewer than three calibration or
#'   test rows, or no radius in \code{caps}. If no horizon remains the
#'   tibble is empty.
#'
#' @details
#' The origins in \code{bt} are sorted by date. The first 60% (rounded
#' down) form the calibration set and the rest the test set. All
#' statistics are computed on the test rows of each horizon, pooled over
#' origins and lineages. Coverage is the share of rows whose observed
#' frequency lies inside the interval, so it is marginal and not
#' simultaneous across lineages.
#' \itemize{
#'   \item Parametric: \code{lower} and \code{upper} as stored in
#'     \code{bt}. \code{backtest()} computes 95% intervals, so these
#'     match the nominal level only when \code{alpha} is 0.05.
#'   \item Split conformal: \code{predicted} plus or minus the quantile
#'     of the absolute calibration errors at level
#'     \eqn{\min(1, \lceil (1 - \alpha)(n + 1) \rceil / n)}{min(1, ceiling((1 - alpha)(n + 1)) / n)},
#'     clipped to \eqn{[0, 1]}.
#'   \item CAPS: \code{predicted} plus or minus \code{r_base * psi_K}
#'     from \code{caps}, clipped to \eqn{[0, 1]}.
#' }
#' The CAPS radius was estimated by \code{caps_forecast()} from its own
#' backtest over all origins of the data it was given. If \code{bt}
#' comes from the same data, the test origins contributed to that
#' radius, whereas the split conformal radius uses the calibration
#' origins only. The CAPS columns are therefore not an out-of-sample
#' evaluation.
#'
#' The Winkler score of an interval is its width plus
#' \eqn{2 / \alpha}{2 / alpha} times the distance by which the
#' observation falls outside it, averaged over the test rows. Lower is
#' better. \code{alpha} is taken from \code{caps} for all three
#' intervals.
#'
#' @seealso \code{\link{caps_forecast}}, \code{\link{backtest}},
#'   \code{\link{score_forecasts}} for other accuracy measures,
#'   \code{\link{evaluate_prospective}} for an expanding-window
#'   evaluation of conformal intervals.
#'
#' @examples
#' x <- lfq_data(influenza_h3n2, lineage = clade, date = date,
#'               count = count, total = total)
#' fit <- fit_model(x, engine = "mlr")
#'
#' # Every second date as a forecast origin keeps the example short.
#' set.seed(1)
#' caps <- caps_forecast(fit, x, horizons = 14, origins = 2)
#' bt <- backtest(x, engines = "mlr", horizons = 14, origins = 2)
#' # caps is calibrated on x too, so the CAPS columns are in-sample (see Details).
#' evaluate_caps(caps, bt)
#'
#' @export
evaluate_caps <- function(caps, bt) {

  if (!inherits(caps, "caps_forecast")) {
    cli::cli_abort("{.arg caps} must be a {.cls caps_forecast} object.")
  }
  if (!inherits(bt, "lfq_backtest")) {
    cli::cli_abort("{.arg bt} must be an {.cls lfq_backtest} object.")
  }

  # Split backtest into calibration (60%) and test (40%)
  origins     <- sort(unique(bt$origin_date))
  n_origins   <- length(origins)
  n_cal       <- floor(0.6 * n_origins)
  cal_origins <- origins[seq_len(n_cal)]
  test_origins <- origins[(n_cal + 1L):n_origins]

  cal_data  <- bt[bt$origin_date %in% cal_origins, ]
  test_data <- bt[bt$origin_date %in% test_origins, ]

  winkler_fn <- function(lo, hi, obs, a = caps$alpha) {
    w   <- hi - lo
    p_l <- ifelse(obs < lo, (2 / a) * (lo - obs), 0)
    p_u <- ifelse(obs > hi, (2 / a) * (obs - hi), 0)
    mean(w + p_l + p_u, na.rm = TRUE)
  }

  results <- list()

  for (h in caps$horizons) {
    h_key  <- as.character(h)
    test_h <- test_data[test_data$horizon == h, ]
    cal_h  <- cal_data[cal_data$horizon == h, ]

    if (nrow(test_h) < 3L || nrow(cal_h) < 3L) next

    # 1. Parametric
    para_cov   <- mean(test_h$observed >= test_h$lower &
                        test_h$observed <= test_h$upper, na.rm = TRUE)
    para_width <- mean(test_h$upper - test_h$lower, na.rm = TRUE)
    para_wink  <- winkler_fn(test_h$lower, test_h$upper, test_h$observed)

    # 2. Standard split conformal
    cal_resids <- abs(cal_h$predicted - cal_h$observed)
    nc         <- length(cal_resids)
    q_conf     <- as.numeric(stats::quantile(
      cal_resids, probs = min(1, ceiling((1 - caps$alpha) * (nc + 1)) / nc)
    ))
    conf_lo    <- pmax(0, test_h$predicted - q_conf)
    conf_hi    <- pmin(1, test_h$predicted + q_conf)
    conf_cov   <- mean(test_h$observed >= conf_lo &
                        test_h$observed <= conf_hi, na.rm = TRUE)
    conf_width <- mean(conf_hi - conf_lo, na.rm = TRUE)
    conf_wink  <- winkler_fn(conf_lo, conf_hi, test_h$observed)

    # 3. CAPS
    params <- caps$params[[h_key]]
    if (is.null(params) || is.na(params$r_base)) next
    r_caps  <- params$r_base * caps$psi_K
    caps_lo <- pmax(0, test_h$predicted - r_caps)
    caps_hi <- pmin(1, test_h$predicted + r_caps)
    caps_cov   <- mean(test_h$observed >= caps_lo &
                        test_h$observed <= caps_hi, na.rm = TRUE)
    caps_width <- mean(caps_hi - caps_lo, na.rm = TRUE)
    caps_wink  <- winkler_fn(caps_lo, caps_hi, test_h$observed)

    results[[h_key]] <- tibble::tibble(
      horizon       = h,
      R_hat         = params$R_hat,
      para_cov      = para_cov,
      para_width    = para_width,
      para_winkler  = para_wink,
      conf_cov      = conf_cov,
      conf_width    = conf_width,
      conf_winkler  = conf_wink,
      caps_cov      = caps_cov,
      caps_width    = caps_width,
      caps_winkler  = caps_wink,
      n_test        = nrow(test_h)
    )
  }

  dplyr::bind_rows(results)
}


#' @export
print.caps_forecast <- function(x, ...) {
  cli::cli_h3("CAPS forecast")
  cli::cli_text("Method: {x$method} | Alpha: {x$alpha} | K: {x$K} lineages")
  cli::cli_text("Dimension correction psi({x$K}) = {round(x$psi_K, 4)}")
  cli::cli_text("")
  for (h_key in names(x$params)) {
    p <- x$params[[h_key]]
    if (!is.na(p$R_hat)) {
      cli::cli_text("  h={h_key}d: R_hat={round(p$R_hat, 3)}, r_base={round(p$r_base, 4)}, gamma={round(p$gamma_h, 4)}, strategy={p$strategy %||% 'unknown'}, n_cal={p$n_cal}")
    }
  }
  if (nrow(x$forecasts) > 0) {
    cli::cli_text("")
    cli::cli_text("{nrow(x$forecasts)} forecast rows across {length(unique(x$forecasts$horizon))} horizons")
  }
  invisible(x)
}


# ── Internal helpers ───────────────────────────────────────────────────

#' Compute variance ratios by horizon from backtest tibble
#' @noRd
.caps_variance_ratios <- function(bt, horizons) {
  R_hat <- numeric(length(horizons))
  names(R_hat) <- as.character(horizons)

  for (i in seq_along(horizons)) {
    h    <- horizons[i]
    bt_h <- bt[bt$horizon == h &
                 !is.na(bt$predicted) & !is.na(bt$observed) &
                 !is.na(bt$lower) & !is.na(bt$upper), ]

    if (nrow(bt_h) < 5L) {
      R_hat[i] <- NA_real_
      next
    }

    pred_var <- mean(((bt_h$upper - bt_h$lower) / (2 * stats::qnorm(0.975)))^2,
                     na.rm = TRUE)
    obs_mse  <- mean((bt_h$predicted - bt_h$observed)^2, na.rm = TRUE)

    R_hat[i] <- if (obs_mse > 1e-15) pred_var / obs_mse else NA_real_
  }

  R_hat
}

#' Compute residuals by horizon from backtest tibble
#' @noRd
.caps_residuals_by_horizon <- function(bt, horizons) {
  res <- list()
  for (h in horizons) {
    bt_h <- bt[bt$horizon == h &
                 !is.na(bt$predicted) & !is.na(bt$observed), ]
    if (nrow(bt_h) > 0) {
      res[[as.character(h)]] <- bt_h$predicted - bt_h$observed
    }
  }
  res
}
