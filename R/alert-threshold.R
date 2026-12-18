#' Sequential detection of emerging variants
#'
#' Applies a sequential probability ratio test (SPRT) or a CUSUM
#' procedure to each lineage, to decide at which time point the data
#' are sufficient to call the lineage "emerging" rather than stable.
#' The SPRT is built on the binomial sampling distribution of the
#' counts, so the amount of sequencing enters the decision; its error
#' rates are approximate (see Details).
#'
#' @param data An \code{lfq_data} object.
#' @param method Detection method: \code{"sprt"} (default) for
#'   the sequential probability ratio test, or \code{"cusum"} for
#'   the cumulative sum control chart.
#' @param alpha Nominal false alarm probability of the SPRT: the
#'   probability of stopping for \code{delta_1} when the growth rate
#'   is \code{delta_0}. Default 0.05. Not used by the CUSUM, apart
#'   from the \code{confidence} column.
#' @param beta Nominal probability that the SPRT stops for
#'   \code{delta_0} when the growth rate is \code{delta_1}. Default
#'   0.10. Not used by the CUSUM.
#' @param delta_0 Growth rate under the null hypothesis, as the change
#'   per week (7 days) in the logit of the lineage frequency. Default
#'   0 (frequency is stable).
#' @param delta_1 Growth rate under the alternative hypothesis, in the
#'   same unit. Default 0.03, a multiplication of the odds
#'   \eqn{p / (1 - p)} by \eqn{e^{0.03} \approx 1.03}{exp(0.03) = 1.03}
#'   per week. Must differ from \code{delta_0} for the SPRT.
#' @param threshold CUSUM decision threshold. Default 5.0.
#'   Only used when \code{method = "cusum"}.
#'
#' @return A tibble with one row per lineage and columns
#' \describe{
#'   \item{lineage}{Lineage name.}
#'   \item{date}{For the SPRT, the date at which the test stopped,
#'     that is the first time point at which a boundary was crossed,
#'     or the last date if no boundary was reached. For the CUSUM, the
#'     date of the alert, or the last date.}
#'   \item{statistic}{Log-likelihood ratio at that date (SPRT) or
#'     CUSUM value.}
#'   \item{alert}{\code{TRUE} if the SPRT stopped for \code{delta_1},
#'     or the CUSUM reached \code{threshold}.}
#'   \item{direction}{For the SPRT: \code{"emerging"} if the test
#'     stopped for \code{delta_1} (\code{"declining"} when
#'     \code{delta_1 < delta_0}), \code{"stable"} if it stopped for
#'     \code{delta_0}, and \code{"inconclusive"} if no boundary was
#'     reached. For the CUSUM: \code{"emerging"} or \code{"stable"}.}
#'   \item{confidence}{\code{1 - alpha}, a nominal value.}
#' }
#'
#' @details
#' \strong{SPRT.} For each lineage, the count \eqn{x_t} out of
#' \eqn{n_t} sequences at time \eqn{t} (in weeks from the first date)
#' is taken as binomial with
#' \deqn{\mathrm{logit}(p_t) = a + \delta t .}{logit(p_t) = a + delta t .}
#' The test is of \eqn{H_0: \delta = \delta_0} against
#' \eqn{H_1: \delta = \delta_1}, with the intercept \eqn{a} as a
#' nuisance parameter. After each time point \eqn{s \ge 2} the
#' statistic is the difference of the two profile log-likelihoods of
#' the first \eqn{s} time points,
#' \deqn{\Lambda_s = \max_a \ell_s(a, \delta_1) -
#'   \max_a \ell_s(a, \delta_0) .}{Lambda_s = max_a l_s(a, delta_1) - max_a l_s(a, delta_0) .}
#' The test stops for \eqn{H_1} at the first \eqn{s} with
#' \eqn{\Lambda_s \ge \log((1-\beta)/\alpha)}{Lambda_s >= log((1 - beta) / alpha)}
#' and for \eqn{H_0} at the first \eqn{s} with
#' \eqn{\Lambda_s \le \log(\beta/(1-\alpha))}{Lambda_s <= log(beta / (1 - alpha))}.
#' Later time points are not used, so a lineage that starts to grow
#' after the test has stopped for \eqn{H_0} is not flagged. As long as
#' the lineage has no sequences at all, or all of them,
#' \eqn{\Lambda_s = 0}.
#'
#' Counts and totals from several locations on the same date are
#' added, so the test is on the pooled series. A lineage without a row
#' for a date, or for one location on a date, is taken to have a count
#' of zero there, and the total of that date and location still enters
#' \eqn{n_t}. This is how \code{\link{fit_model}} reads a missing
#' row. Every lineage is therefore tested on all dates of the data,
#' from the first one.
#'
#' This is the test of Wald (1945) with the nuisance parameter
#' replaced by its maximum-likelihood value under each hypothesis,
#' the large-sample approach to composite hypotheses of Cox (1963).
#' Wald's boundaries give error probabilities of about \code{alpha}
#' and \code{beta} for two simple hypotheses. With an estimated
#' intercept this holds only approximately and in large samples:
#' \code{alpha} and \code{beta} are nominal values, not guaranteed
#' bounds. Three further limits apply. The counts are assumed
#' binomial; overdispersed counts give more false alarms than
#' \code{alpha}. One test is run per lineage, with no adjustment for
#' the number of lineages. The series can end before a boundary is
#' reached (\code{"inconclusive"}), so the probability of an alert
#' within the observed dates can be below \code{1 - beta} for a
#' lineage growing at \code{delta_1}.
#'
#' \strong{Unit of \code{delta}.} \eqn{\delta} is the change per week
#' in the logit of the frequency of the lineage among all sequences.
#' The growth rates of \code{\link{fit_model}} are also per week
#' (\code{time_scale} is 7 days), but they are slopes of
#' \eqn{\log(p_v / p_{\mathrm{pivot}})}{log(p_v / p_pivot)}, relative to
#' the pivot
#' lineage. With two lineages the two definitions agree for the
#' non-pivot lineage. With more than two, the logit slope of lineage
#' \eqn{v} is its growth rate minus the frequency-weighted mean of the
#' growth rates of the other lineages, which changes over time; the
#' linear logit trend is then an approximation.
#'
#' \strong{CUSUM} accumulates changes in the logit of the observed
#' frequency: \eqn{S_t = \max(0, S_{t-1} + (x_t - k))}
#' where \eqn{x_t} is the change in logit frequency between
#' consecutive time points (frequencies clipped to
#' \eqn{[0.001, 0.999]}) and \eqn{k} is the allowance
#' \code{delta_1 / 2}. An alert is raised when \eqn{S_t} reaches
#' \code{threshold}. Sample sizes do not enter, and no error rate is
#' attached to a given \code{threshold}.
#'
#' @references
#' Wald A (1945). Sequential tests of statistical hypotheses.
#' \emph{Annals of Mathematical Statistics}, 16(2), 117--186.
#'
#' Cox DR (1963). Large sample sequential tests for composite
#' hypotheses. \emph{Sankhya: The Indian Journal of Statistics,
#' Series A}, 25(1), 5--12.
#'
#' @seealso \code{\link{summarize_emerging}} for non-sequential
#'   trend tests, \code{\link{detection_horizon}} for prospective
#'   power analysis.
#'
#' @examples
#' \donttest{
#' sim <- simulate_dynamics(n_lineages = 3,
#'   advantages = c("A" = 1.5, "B" = 0.8),
#'   n_timepoints = 15, seed = 1)
#' alerts <- alert_threshold(sim)
#' alerts
#' }
#'
#' @export
alert_threshold <- function(data,
                            method    = c("sprt", "cusum"),
                            alpha     = 0.05,
                            beta      = 0.10,
                            delta_0   = 0,
                            delta_1   = 0.03,
                            threshold = 5.0) {

  if (!is_lfq_data(data)) {
    cli::cli_abort("{.arg data} must be an {.cls lfq_data} object.")
  }

  method   <- match.arg(method)
  lineages <- attr(data, "lineages")
  dates    <- sort(unique(data$.date))

  if (method == "sprt") {
    assert_prob(alpha, "alpha")
    assert_prob(beta, "beta")
    if (alpha + beta >= 1) {
      cli::cli_abort("{.arg alpha} + {.arg beta} must be below 1.")
    }
    if (!is.numeric(delta_0) || length(delta_0) != 1L || !is.finite(delta_0) ||
        !is.numeric(delta_1) || length(delta_1) != 1L || !is.finite(delta_1)) {
      cli::cli_abort(
        "{.arg delta_0} and {.arg delta_1} must be single finite numbers."
      )
    }
    if (delta_1 == delta_0) {
      cli::cli_abort(
        "{.arg delta_1} must differ from {.arg delta_0} for the SPRT."
      )
    }
  }

  if (method == "sprt") {
    # Sequences per date: one total per date and location, added over
    # the locations. It does not depend on which lineages have a row.
    tp_dates <- dates
    n_dates  <- .sprt_date_totals(data, tp_dates)
    t_weeks  <- as.numeric(tp_dates - tp_dates[1L]) / 7
  }

  results <- list()

  for (lin in lineages) {
    lin_data <- data[data$.lineage == lin, ]
    lin_data <- lin_data[order(lin_data$.date), ]

    if (method == "sprt") {
      # Binomial counts per date; rows of several locations are added,
      # and a date or location without a row counts as zero.
      x <- numeric(length(tp_dates))
      if (nrow(lin_data) > 0L) {
        tp_idx <- match(lin_data$.date, tp_dates)
        x_obs  <- rowsum(as.numeric(lin_data$.count), tp_idx,
                         na.rm = TRUE)
        x[as.integer(rownames(x_obs))] <- as.numeric(x_obs)
      }

      sprt <- .sprt_binomial_trend(x, n_dates, t_weeks, delta_0,
                                   delta_1, alpha, beta)

      direction <- switch(sprt$decision,
        h1   = if (delta_1 > delta_0) "emerging" else "declining",
        h0   = "stable",
        none = "inconclusive"
      )

      stop_date <- as.Date(NA)
      if (length(tp_dates) > 0L) stop_date <- tp_dates[sprt$stop]

      results <- c(results, list(tibble::tibble(
        lineage    = lin,
        date       = stop_date,
        statistic  = sprt$statistic,
        alert      = sprt$decision == "h1",
        direction  = direction,
        confidence = 1 - alpha
      )))
      next
    }

    if (nrow(lin_data) < 3L) {
      results <- c(results, list(tibble::tibble(
        lineage    = lin,
        date       = max(lin_data$.date),
        statistic  = 0,
        alert      = FALSE,
        direction  = "stable",
        confidence = 1 - alpha
      )))
      next
    }

    freqs <- lin_data$.freq

    # CUSUM
    k <- delta_1 / 2  # allowance
    cusum <- 0
    alert_raised <- FALSE
    alert_date   <- max(lin_data$.date)

    for (i in 2:length(freqs)) {
      logit_prev <- stats::qlogis(pmin(pmax(freqs[i - 1], 0.001), 0.999))
      logit_curr <- stats::qlogis(pmin(pmax(freqs[i], 0.001), 0.999))
      x <- logit_curr - logit_prev

      cusum <- max(0, cusum + x - k)

      if (cusum >= threshold) {
        alert_raised <- TRUE
        alert_date   <- lin_data$.date[i]
        break
      }
    }

    results <- c(results, list(tibble::tibble(
      lineage    = lin,
      date       = alert_date,
      statistic  = cusum,
      alert      = alert_raised,
      direction  = if (alert_raised) "emerging" else "stable",
      confidence = 1 - alpha
    )))
  }

  dplyr::bind_rows(results)
}


#' Sequences per date for the sequential test
#'
#' Takes one total per date and location (the first, as `lfq_data()`
#' stores the same total on every row of a time point) and adds the
#' totals of the locations of each date. The result is aligned with
#' `dates` and is the same for every lineage.
#'
#' @noRd
.sprt_date_totals <- function(data, dates) {
  key <- as.character(data$.date)
  if (".location" %in% names(data)) {
    key <- paste(key, data$.location, sep = "\r")
  }
  first <- !duplicated(key)
  n_obs <- rowsum(as.numeric(data$.total[first]),
                  match(data$.date[first], dates), na.rm = TRUE)
  n <- numeric(length(dates))
  n[as.integer(rownames(n_obs))] <- as.numeric(n_obs)
  n
}


#' Sequential probability ratio test for a binomial logit trend
#'
#' Counts `x` out of `n` at times `t`, with
#' logit(p_t) = a + delta * t. Tests delta = delta_0 against
#' delta = delta_1 with the intercept maximized out under each
#' hypothesis, after each time point from the second on.
#'
#' @return A list with `statistic` (log-likelihood ratio at the
#'   stopping time), `stop` (index of the time point at which the test
#'   stopped, or of the last one) and `decision` ("h1", "h0" or
#'   "none").
#' @noRd
.sprt_binomial_trend <- function(x, n, t, delta_0, delta_1, alpha, beta) {
  upper_b <- log((1 - beta) / alpha)
  lower_b <- log(beta / (1 - alpha))

  n_tp <- length(x)
  out  <- list(statistic = 0, stop = n_tp, decision = "none")
  if (n_tp < 2L) return(out)

  for (s in 2:n_tp) {
    idx <- seq_len(s)
    llr <- .binom_trend_profile_loglik(x[idx], n[idx], t[idx], delta_1) -
      .binom_trend_profile_loglik(x[idx], n[idx], t[idx], delta_0)

    out$statistic <- llr
    out$stop      <- s
    if (llr >= upper_b) {
      out$decision <- "h1"
      break
    }
    if (llr <= lower_b) {
      out$decision <- "h0"
      break
    }
  }

  out
}


#' Profile log-likelihood of a binomial logit trend with known slope
#'
#' Maximum over the intercept `a` of
#' sum(x * log(p) + (n - x) * log(1 - p)), logit(p) = a + delta * t.
#' The binomial coefficients are left out; they cancel in a
#' likelihood ratio. The function of `a` is concave, and its maximum
#' is the root of sum(n * p) = sum(x).
#'
#' @noRd
.binom_trend_profile_loglik <- function(x, n, t, delta) {
  keep <- n > 0
  x <- x[keep]
  n <- n[keep]
  t <- t[keep]

  sx <- sum(x)
  sn <- sum(n)
  # With no successes, or no failures, the supremum is 0 and is
  # approached as the intercept goes to -Inf or Inf.
  if (sx <= 0 || sx >= sn) return(0)

  offset <- delta * t
  center <- stats::qlogis(sx / sn)
  # The root lies between the intercepts that put the largest and the
  # smallest fitted probability at the pooled frequency.
  lo <- center - max(offset)
  hi <- center - min(offset)

  a_hat <- if (hi - lo < 1e-12) {
    center
  } else {
    stats::uniroot(
      function(a) sum(n * stats::plogis(a + offset)) - sx,
      lower = lo, upper = hi, extendInt = "upX",
      tol = 1e-12, maxiter = 1000L
    )$root
  }

  eta <- a_hat + offset
  sum(x * stats::plogis(eta, log.p = TRUE) +
        (n - x) * stats::plogis(-eta, log.p = TRUE))
}
