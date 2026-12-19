# Tests for pseudo-prospective evaluation

test_that("evaluate_prospective runs on simulated data", {
  dat <- lineagefreq::sarscov2_us_2022
  lfq <- lfq_data(dat, lineage = variant, date = date, count = count)

  result <- evaluate_prospective(lfq, engine = "mlr",
                                  horizons = 14L,
                                  min_train = 42L, min_cal = 3L,
                                  ci_level = 0.95, gamma = 0.05)

  expect_s3_class(result, "lfq_prospective")
  expect_gt(result$n_origins, 0)
  expect_gt(nrow(result$results), 0)
  expect_true(all(c("lower_param", "lower_static", "lower_aci") %in%
                    names(result$results)))
})

test_that("prospective results have valid structure", {
  dat <- lineagefreq::sarscov2_us_2022
  lfq <- lfq_data(dat, lineage = variant, date = date, count = count)

  result <- evaluate_prospective(lfq, engine = "mlr",
                                  horizons = 14L,
                                  min_train = 42L, min_cal = 3L)

  res <- result$results
  # Predictions in [0, 1]
  expect_true(all(res$predicted >= 0 & res$predicted <= 1, na.rm = TRUE))
  expect_true(all(res$observed >= 0 & res$observed <= 1, na.rm = TRUE))

  # Static intervals widen or stay stable over time (calibration set grows)
  valid <- res[!is.na(res$radius_static), ]
  expect_gt(nrow(valid), 2)
  # n_cal should be non-decreasing
  expect_true(all(diff(valid$n_cal) >= 0))
})

test_that("summary contains three methods", {
  dat <- lineagefreq::sarscov2_us_2022
  lfq <- lfq_data(dat, lineage = variant, date = date, count = count)

  result <- evaluate_prospective(lfq, engine = "mlr",
                                  horizons = 14L,
                                  min_train = 42L, min_cal = 3L)

  expect_equal(nrow(result$summary), 3)
  expect_equal(sort(result$summary$method),
               c("ACI", "Parametric", "Static conformal"))
  # Coverage values in [0, 1]
  expect_true(all(result$summary$coverage >= 0 &
                    result$summary$coverage <= 1))
})

test_that("ACI alpha adapts over time", {
  dat <- lineagefreq::sarscov2_us_2022
  lfq <- lfq_data(dat, lineage = variant, date = date, count = count)

  result <- evaluate_prospective(lfq, engine = "mlr",
                                  horizons = 14L,
                                  min_train = 42L, min_cal = 3L,
                                  gamma = 0.1)

  valid <- result$results[!is.na(result$results$alpha_aci), ]
  expect_gt(nrow(valid), 5)
  # Alpha should vary (not all identical)
  expect_gt(stats::sd(valid$alpha_aci), 0)
})

test_that("plot methods produce ggplot objects", {
  dat <- lineagefreq::sarscov2_us_2022
  lfq <- lfq_data(dat, lineage = variant, date = date, count = count)

  result <- evaluate_prospective(lfq, engine = "mlr",
                                  horizons = 14L,
                                  min_train = 42L, min_cal = 3L)

  p1 <- plot(result, type = "coverage")
  expect_s3_class(p1, "gg")

  p2 <- plot(result, type = "radius")
  expect_s3_class(p2, "gg")

  p3 <- plot(result, type = "comparison")
  expect_s3_class(p3, "gg")
})

test_that("percent axis labels show every break exactly", {
  expect_equal(.percent_axis_labels(c(0, 0.25, 0.5, 0.75, 1)),
               c("0%", "25%", "50%", "75%", "100%"))
  expect_equal(.percent_axis_labels(c(0.9, 0.925, 0.95, 0.975)),
               c("90.0%", "92.5%", "95.0%", "97.5%"))
  expect_equal(.percent_axis_labels(c(0.9475, 0.95)),
               c("94.75%", "95.00%"))
  # At most two decimals
  expect_equal(.percent_axis_labels(1 / 3), "33.33%")
  # Breaks outside the limits arrive as NA
  expect_equal(.percent_axis_labels(c(NA, 0.5, 1)), c(NA, "50%", "100%"))
  expect_equal(.percent_axis_labels(numeric(0)), character(0))
})

test_that("percent axis labels agree with scales for regular breaks", {
  skip_if_not_installed("scales")
  breaks <- list(
    c(0, 0.25, 0.5, 0.75, 1),
    c(0.8, 0.85, 0.9, 0.95, 1),
    c(0.9, 0.925, 0.95, 0.975),
    c(0.94, 0.945, 0.95),
    c(NA, 0.6, 0.8, 1)
  )
  for (b in breaks) {
    expect_equal(.percent_axis_labels(b), scales::percent_format()(b))
  }
})

test_that("plot.lfq_prospective labels its axes without scales", {
  # scales is a suggested package; the method must not call it
  plot_method <- getS3method("plot", "lfq_prospective")
  expect_false("scales" %in% all.names(body(plot_method)))

  x <- structure(
    list(
      coverage = tibble::tibble(
        step       = 1:4,
        cum_param  = c(0.900, 0.925, 0.950, 0.950),
        cum_static = c(0.950, 0.950, 0.975, 0.975),
        cum_aci    = c(0.925, 0.950, 0.950, 0.975)
      ),
      summary = tibble::tibble(
        method   = c("Parametric", "Static conformal", "ACI"),
        coverage = c(0.80, 0.90, 0.95)
      ),
      ci_level = 0.95
    ),
    class = "lfq_prospective"
  )
  y_labels <- function(p) {
    lab <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y$get_labels()
    lab[!is.na(lab)]
  }

  expect_equal(y_labels(plot(x, type = "comparison")),
               c("0%", "25%", "50%", "75%", "100%"))
  cov_labels <- y_labels(plot(x, type = "coverage"))
  expect_true(length(cov_labels) >= 2L)
  expect_true(all(grepl("^[0-9]+(\\.[0-9]+)?%$", cov_labels)))
  expect_equal(anyDuplicated(cov_labels), 0L)
})

test_that("percent axis labels of different breaks differ", {
  expect_equal(.percent_axis_labels(c(0.94999, 0.95)),
               c("94.999%", "95.000%"))
  lab <- .percent_axis_labels(c(0, 1e-9))
  expect_equal(length(unique(lab)), 2L)
  expect_equal(.percent_axis_labels(c(0.5, 0.500004, NA)),
               c("50.0000%", "50.0004%", NA))
  # Breaks that differ at two decimals are still rounded to two
  expect_equal(.percent_axis_labels(c(1 / 3, 2 / 3)),
               c("33.33%", "66.67%"))
  expect_equal(.percent_axis_labels(c(0.123456, 0.2)),
               c("12.35%", "20.00%"))
  # Equal breaks keep equal labels
  expect_equal(.percent_axis_labels(c(0.5, 0.5)), c("50%", "50%"))
})

# Recomputes the calibration sizes, the static radius and the ACI
# levels, radii and bounds of an evaluate_prospective() result from its
# predictions and observations alone. A forecast error is available
# as a calibration score, and an ACI outcome for the update, from the
# first origin on or after its target date.
ep_recompute <- function(res, min_cal) {
  r     <- res$results
  alpha <- 1 - res$ci_level
  gamma <- res$gamma
  score <- abs(r$predicted - r$observed)
  out   <- r[, c("origin_date", "horizon", "lineage")]
  out$n_cal <- NA_integer_
  out$radius_static <- out$alpha_aci <- out$radius_aci <- NA_real_
  out$lower_aci <- out$upper_aci <- NA_real_
  miss <- rep(NA, nrow(r))

  for (i in order(r$origin_date)) {
    known <- r$horizon == r$horizon[i] &
      r$origin_date < r$origin_date[i] &
      r$target_date <= r$origin_date[i]
    own   <- known & r$lineage == r$lineage[i]
    n     <- sum(known)
    out$n_cal[i] <- n
    out$alpha_aci[i] <- alpha +
      gamma * sum(alpha - miss[own & !is.na(miss)])
    if (n < min_cal) next

    # The ceiling((1 - alpha)(n + 1))-th smallest score, the largest
    # one when that rank is above n. The product is rounded first, so
    # that its rounding error does not move a whole-number rank up.
    k <- min(ceiling(round((1 - alpha) * (n + 1), 9)), n)
    out$radius_static[i] <- sort(score[known])[k]

    # The level here is summed in one go and in the package step by
    # step, so a level of 0 or 1 can differ in its last bits between
    # the two; both treat a level within 1e-9 of a bound as the bound.
    a_t <- out$alpha_aci[i]
    rad <- if (a_t >= 1 - 1e-9) {
      -Inf
    } else if (a_t <= 1e-9 || !any(own)) {
      Inf
    } else {
      # Smallest score with at least the share 1 - a_t of the scores
      # at or below it; the level is a sum of multiples of gamma, so
      # the rank is taken after rounding
      rank <- ceiling(round(sum(own) * (1 - a_t), 8))
      sort(score[own])[max(rank, 1)]
    }
    out$radius_aci[i] <- rad
    if (rad == -Inf) {
      miss[i] <- TRUE
    } else {
      out$lower_aci[i] <- max(r$predicted[i] - rad, 0)
      out$upper_aci[i] <- min(r$predicted[i] + rad, 1)
      miss[i] <- r$observed[i] < out$lower_aci[i] ||
        r$observed[i] > out$upper_aci[i]
    }
  }
  out$miss <- miss
  out
}

ep_us_data <- function() {
  lfq_data(lineagefreq::sarscov2_us_2022, lineage = variant, date = date,
           count = count)
}

# The bundled weekly series with its k-th date moved to `day(k)` days
# after the first one
ep_moved_data <- function(day) {
  d     <- lineagefreq::sarscov2_us_2022
  dates <- sort(unique(d$date))
  d$date <- dates[1] + day(seq_along(dates))[match(d$date, dates)]
  lfq_data(d, lineage = variant, date = date, count = count)
}

# The steps evaluate_prospective() has to score: for each origin and
# horizon the observed date after the origin that is closest to the
# origin plus the horizon, if one lies within three days of it
ep_steps <- function(dates, horizons, min_train = 42) {
  dates   <- sort(unique(dates))
  origins <- dates[as.numeric(dates - dates[1]) >= min_train &
                     dates < max(dates)]
  steps   <- expand.grid(horizon = horizons, origin_date = origins)
  steps$target_date <- as.Date(NA)
  for (i in seq_len(nrow(steps))) {
    aim  <- steps$origin_date[i] + steps$horizon[i]
    late <- dates[dates > steps$origin_date[i]]
    near <- late[abs(as.numeric(late - aim)) <= 3]
    if (length(near) > 0L) {
      steps$target_date[i] <- near[which.min(abs(as.numeric(near - aim)))]
    }
  }
  steps[!is.na(steps$target_date), ]
}

test_that("evaluate_prospective runs unclipped ACI per lineage", {
  lfq <- ep_us_data()
  set.seed(42)
  res <- suppressMessages(evaluate_prospective(
    lfq, horizons = 7L, min_cal = 3L, ci_level = 0.9, gamma = 0.1
  ))
  r   <- res$results
  chk <- ep_recompute(res, min_cal = 3L)

  # Weekly data and a horizon of a week: every outcome is known at
  # the next origin
  expect_true(all(r$target_date - r$origin_date == 7))

  expect_equal(r$n_cal, chk$n_cal)
  expect_equal(r$radius_static, chk$radius_static)
  expect_equal(r$alpha_aci, chk$alpha_aci)
  expect_equal(r$radius_aci, chk$radius_aci)
  expect_equal(r$lower_aci, chk$lower_aci)
  expect_equal(r$upper_aci, chk$upper_aci)

  issued <- !is.na(r$radius_aci)
  expect_equal(!r$covered_aci[issued], chk$miss[issued])

  # The level leaves [0.001, 0.5]; at or below zero the interval is
  # the whole range
  expect_lt(min(r$alpha_aci), 0)
  whole <- issued & r$alpha_aci <= 0
  expect_gt(sum(whole), 0)
  expect_true(all(r$radius_aci[whole] == Inf))
  expect_true(all(r$lower_aci[whole] == 0 & r$upper_aci[whole] == 1))
  expect_true(all(r$covered_aci[whole]))

  # Long-run miss frequency of each lineage within the bound of
  # Gibbs and Candes (2021), Proposition 4.1
  alpha <- 0.1
  gamma <- 0.1
  for (lin in unique(r$lineage)) {
    err   <- chk$miss[issued & r$lineage == lin]
    bound <- (max(alpha, 1 - alpha) + gamma) / (gamma * length(err))
    expect_lte(abs(mean(err) - alpha), bound)
    a_t <- r$alpha_aci[issued & r$lineage == lin]
    expect_gte(min(a_t), -gamma)
    expect_lte(max(a_t), 1 + gamma)
    # The levels differ between lineages only through their own misses
    expect_equal(a_t, alpha + gamma * cumsum(c(0, alpha - err))[seq_along(a_t)])
  }
  expect_gt(length(unique(r$alpha_aci[r$origin_date == max(r$origin_date)])),
            1L)
})

test_that("evaluate_prospective calibrates on known outcomes only", {
  lfq <- ep_us_data()
  set.seed(7)
  res <- suppressMessages(evaluate_prospective(
    lfq, horizons = c(7L, 14L), min_cal = 5L, ci_level = 0.95, gamma = 0.05
  ))
  r   <- res$results
  chk <- ep_recompute(res, min_cal = 5L)

  expect_equal(r$n_cal, chk$n_cal)
  expect_equal(r$radius_static, chk$radius_static)
  expect_equal(r$alpha_aci, chk$alpha_aci)
  expect_equal(r$radius_aci, chk$radius_aci)
  expect_equal(r$lower_aci, chk$lower_aci)
  expect_equal(r$upper_aci, chk$upper_aci)

  # One calibration set per origin and horizon
  per_step <- tapply(r$n_cal, list(r$origin_date, r$horizon),
                     function(z) length(unique(z)))
  expect_true(all(per_step == 1L, na.rm = TRUE))

  # Five lineages, weekly origins. At a horizon of 7 days the errors of
  # every earlier origin are known; at 14 days those of the origin
  # just before are not, so the set is one origin (five scores) behind.
  origins <- sort(unique(r$origin_date))
  n_cal   <- function(h, k) unique(r$n_cal[r$horizon == h &
                                             r$origin_date == origins[k]])
  expect_equal(n_cal(7L, 1L), 0L)
  expect_equal(n_cal(7L, 2L), 5L)
  expect_equal(n_cal(7L, 4L), 15L)
  expect_equal(n_cal(14L, 2L), 0L)
  expect_equal(n_cal(14L, 3L), 5L)
  expect_equal(n_cal(14L, 4L), 10L)

  # No interval before there are min_cal scores
  early <- r$n_cal < 5L
  expect_true(all(is.na(r$radius_static[early]) & is.na(r$radius_aci[early])))
  expect_true(all(!is.na(r$radius_static[!early])))

  # The two horizons keep separate ACI levels
  last <- r$origin_date == origins[length(origins) - 2L]
  expect_false(isTRUE(all.equal(r$alpha_aci[last & r$horizon == 7L],
                                r$alpha_aci[last & r$horizon == 14L])))
})

test_that("evaluate_prospective checks gamma and ci_level", {
  lfq <- ep_us_data()
  expect_error(evaluate_prospective(lfq, gamma = 0), "gamma")
  expect_error(evaluate_prospective(lfq, gamma = c(0.05, 0.1)), "gamma")
  expect_error(evaluate_prospective(lfq, ci_level = 1.2), "ci_level")
})

test_that("a horizon is never scored against the origin", {
  lfq <- ep_us_data()

  # Weekly data: no observed date within three days of origin + 3
  # lies after the origin, so there is nothing to score
  expect_error(
    suppressMessages(evaluate_prospective(lfq, horizons = 3L)),
    "No valid forecast-observation pairs"
  )

  set.seed(3)
  res <- suppressMessages(evaluate_prospective(lfq, horizons = c(7L, 14L)))
  r   <- res$results
  expect_gt(nrow(r), 0)
  expect_true(all(r$target_date > r$origin_date))
  expect_true(all(r$target_date - r$origin_date == r$horizon))

  # Four days ahead: the observation seven days after the origin is
  # within the tolerance of three days
  set.seed(3)
  res4 <- suppressMessages(evaluate_prospective(lfq, horizons = 4L))
  r4   <- res4$results
  expect_gt(nrow(r4), 0)
  expect_true(all(r4$horizon == 4L))
  expect_true(all(r4$target_date - r4$origin_date == 7))
})

test_that("dates a day or two off the weekly spacing are evaluated", {
  d     <- lineagefreq::sarscov2_us_2022
  dates <- sort(unique(d$date))
  # Most dates stay, so the usual spacing remains seven days
  shift <- rep(c(0L, 0L, 0L, 1L, 0L, 0L, 0L, 2L),
               length.out = length(dates))
  d$date <- d$date + shift[match(d$date, dates)]
  lfq <- lfq_data(d, lineage = variant, date = date, count = count)

  set.seed(3)
  res <- suppressMessages(evaluate_prospective(lfq, horizons = c(7L, 14L)))
  r   <- res$results
  gap <- as.numeric(r$target_date - r$origin_date)

  expect_true(all(r$target_date > r$origin_date))
  expect_true(all(abs(gap - r$horizon) <= 3))
  # Some targets are off the requested horizon, and none is lost:
  # the steps are those of the unshifted series
  expect_gt(sum(gap != r$horizon), 0)
  set.seed(3)
  ref <- suppressMessages(
    evaluate_prospective(ep_us_data(), horizons = c(7L, 14L))
  )
  expect_equal(nrow(r), nrow(ref$results))
  expect_equal(res$n_origins, ref$n_origins)
  expect_true(all(is.finite(res$summary$coverage)))
})

test_that("evaluate_prospective stops for several rows per date and lineage", {
  one <- as.data.frame(simulate_dynamics(
    n_lineages = 3, advantages = c(A = 1.2, B = 0.8),
    n_timepoints = 16, seed = 1
  ))[, c(".date", ".lineage", ".count")]
  two <- rbind(cbind(one, location = "east"),
               cbind(one, location = "west"))
  x <- lfq_data(two, lineage = .lineage, date = .date, count = .count,
                location = location)
  expect_error(evaluate_prospective(x),
               "one row per date and lineage")
  expect_error(evaluate_prospective(x, engine = "hier_mlr"),
               "locations are not supported")
})

test_that("horizons are positive whole numbers, each used once", {
  lfq <- ep_us_data()
  expect_error(evaluate_prospective(lfq, horizons = 0L), "horizons")
  expect_error(evaluate_prospective(lfq, horizons = c(7, -7)), "horizons")
  expect_error(evaluate_prospective(lfq, horizons = 2.5), "horizons")
  expect_error(evaluate_prospective(lfq, horizons = c(7, NA)), "horizons")
  expect_error(evaluate_prospective(lfq, horizons = "7"), "horizons")
  expect_error(evaluate_prospective(lfq, horizons = integer(0)),
               "horizons")
  # A whole number that no integer holds
  expect_error(evaluate_prospective(lfq, horizons = 1e10),
               "positive whole numbers")
  expect_error(evaluate_prospective(lfq, horizons = c(7, 2^31)),
               "positive whole numbers")

  set.seed(9)
  ref <- suppressMessages(evaluate_prospective(lfq, horizons = c(7L, 14L)))
  set.seed(9)
  dup <- suppressMessages(evaluate_prospective(lfq, horizons = c(14, 7, 7)))
  expect_identical(dup$results, ref$results)
  expect_identical(dup$summary, ref$summary)
})

test_that("empty ACI intervals enter the ACI width and Winkler score", {
  lfq <- ep_us_data()
  set.seed(11)
  res <- suppressMessages(evaluate_prospective(
    lfq, horizons = 7L, ci_level = 0.5, gamma = 1
  ))
  r      <- res$results
  alpha  <- 0.5
  issued <- !is.na(r$lower_static)
  empty  <- issued & is.na(r$lower_aci)

  # A large step size takes the level to 1 or above after covered steps
  expect_gt(sum(empty), 0)
  expect_true(all(r$alpha_aci[empty] >= 1))
  expect_true(all(r$radius_aci[empty] == -Inf))
  expect_false(any(r$covered_aci[empty]))
  expect_true(all(is.na(r$width_aci[empty])))

  # Recomputed over all issued rows, an empty interval taken as the
  # interval of width zero at the prediction
  lo  <- ifelse(empty, r$predicted, r$lower_aci)[issued]
  hi  <- ifelse(empty, r$predicted, r$upper_aci)[issued]
  obs <- r$observed[issued]
  winkler <- mean((hi - lo) +
                    (2 / alpha) * (pmax(0, lo - obs) + pmax(0, obs - hi)))
  aci <- res$summary[res$summary$method == "ACI", ]
  expect_equal(aci$mean_width, mean(hi - lo))
  expect_equal(aci$winkler_score, winkler)
  expect_equal(aci$coverage, mean(r$covered_aci[issued]))

  # Leaving the empty intervals out gives other numbers
  kept <- issued & !empty
  expect_lt(aci$mean_width, mean(r$width_aci[kept]))
  expect_false(isTRUE(all.equal(
    aci$winkler_score,
    mean(r$width_aci[kept] + (2 / alpha) *
           (pmax(0, r$lower_aci[kept] - r$observed[kept]) +
              pmax(0, r$observed[kept] - r$upper_aci[kept])))
  )))
})

test_that("the static radius is an order statistic of the scores", {
  lfq <- ep_us_data()
  set.seed(5)
  res <- suppressMessages(evaluate_prospective(
    lfq, horizons = 7L, min_cal = 5L, ci_level = 0.8
  ))
  r     <- res$results
  score <- abs(r$predicted - r$observed)
  origins <- sort(unique(r$origin_date))

  for (k in c(2L, 3L, 6L, length(origins))) {
    now   <- r$origin_date == origins[k]
    known <- sort(score[r$target_date <= origins[k]])
    n     <- length(known)
    # ceiling(0.8 * (n + 1)) in whole numbers
    rank  <- min(ceiling(4 * (n + 1) / 5), n)
    expect_equal(unique(r$n_cal[now]), n)
    expect_equal(unique(r$radius_static[now]), known[rank])
    # One of the scores, not a value between two of them
    expect_true(unique(r$radius_static[now]) %in% score)
  }
})

test_that("the static radius is recomputed at other calibration sizes", {
  # Three lineages give sizes that are multiples of 3, not of 5. At 24
  # scores and a level of 0.8 the rank (1 - alpha)(n + 1) is the whole
  # number 20.
  sim <- simulate_dynamics(n_lineages = 3,
                           advantages = c("A" = 1.2, "B" = 0.8),
                           n_timepoints = 20, seed = 1)
  set.seed(6)
  res <- suppressMessages(evaluate_prospective(
    sim, horizons = 7L, min_cal = 3L, ci_level = 0.8
  ))
  r   <- res$results
  chk <- ep_recompute(res, min_cal = 3L)

  expect_equal(r$n_cal, chk$n_cal)
  expect_equal(r$radius_static, chk$radius_static)

  at_24 <- r$n_cal == 24L
  expect_gt(sum(at_24), 0)
  score <- abs(r$predicted - r$observed)
  known <- sort(score[r$target_date <= unique(r$origin_date[at_24])])
  expect_length(known, 24L)
  expect_equal(unique(r$radius_static[at_24]), known[20])
})

test_that("a target lies after the origin on dates two days apart", {
  lfq <- ep_moved_data(function(k) 2L * (k - 1L))

  set.seed(2)
  res <- suppressMessages(evaluate_prospective(lfq, horizons = c(1L, 3L)))
  r   <- res$results
  expect_setequal(r$horizon, c(1L, 3L))
  expect_true(all(r$target_date > r$origin_date))
  # The next date, two days ahead: the later date closest to one day
  # ahead, and the earlier of the two closest to three days ahead
  expect_true(all(r$target_date - r$origin_date == 2))
})

test_that("the rows of a horizon do not depend on the other horizons", {
  lfq <- ep_us_data()
  run <- function(horizons) {
    set.seed(8)
    suppressMessages(evaluate_prospective(lfq, horizons = horizons,
                                          min_train = 140L))$results
  }
  alone <- run(4L)
  both  <- run(c(4L, 14L))
  expect_gt(nrow(alone), 0)
  expect_identical(both[both$horizon == 4L, ], alone)

  # The generator has moved on after a call, also when the last origin
  # has no date 14 days ahead to score
  far   <- run(14L)
  after <- .Random.seed
  expect_identical(both[both$horizon == 14L, ], far)
  set.seed(8)
  expect_false(identical(after, .Random.seed))

  # On weekly dates four days ahead is a forecast for the next date,
  # seven days ahead, and so are its rows
  week <- run(7L)
  expect_true(all(week$target_date - week$origin_date == 7))
  week$horizon <- 4L
  expect_identical(week, alone)
})

test_that("the generator moves on when no forecast is made", {
  lfq <- ep_us_data()
  # A fit that draws a random number and fails
  local_mocked_bindings(
    fit_model = function(...) {
      stats::runif(1L)
      stop("no fit")
    }
  )
  set.seed(4)
  before <- .Random.seed
  expect_error(suppressMessages(evaluate_prospective(lfq)),
               "No valid forecast-observation pairs")
  expect_false(identical(before, .Random.seed))
})

test_that("on irregular dates every step with a date in reach is scored", {
  # Dates 0, 1, 0 and 2 days late in turn, and spacings of 9 and 5
  # days in turn: neither series keeps the spacing on which
  # forecast() places its dates
  late <- list(c(0L, 1L, 0L, 2L), c(0L, 2L))
  for (shift in late) {
    lfq <- ep_moved_data(function(k) {
      7L * (k - 1L) + rep(shift, length.out = length(k))
    })
    set.seed(13)
    res <- suppressMessages(evaluate_prospective(lfq, horizons = c(7L, 14L)))
    r   <- res$results

    # As many steps as on the weekly dates: 33 origins with a date in
    # reach of 7 days ahead and 32 with one in reach of 14
    want <- ep_steps(lfq$.date, c(7L, 14L))
    expect_equal(nrow(want), 65L)
    got <- unique(r[, c("origin_date", "horizon", "target_date")])
    expect_equal(got$origin_date, want$origin_date)
    expect_equal(got$horizon, want$horizon)
    expect_equal(got$target_date, want$target_date)
    expect_equal(nrow(r), 5L * nrow(want))
    expect_gt(sum(r$target_date - r$origin_date != r$horizon), 0)
    expect_true(all(is.finite(res$summary$coverage)))
  }
})

test_that("a forecast is scored against an observation of the same day", {
  lfq  <- ep_moved_data(function(k) {
    7L * (k - 1L) + rep(c(0L, 2L), length.out = length(k))
  })
  day0 <- min(lfq$.date)

  # The simulation is replaced by rows that hold, in place of a
  # frequency, the date they are for: days since the first date of the
  # data, divided by 1000
  local_mocked_bindings(
    .forecast_sim = function(object, dates, ...) {
      n    <- length(object$lineages)
      code <- rep(as.numeric(dates - day0) / 1000, each = n)
      tibble::tibble(
        .date    = rep(dates, each = n),
        .lineage = rep(object$lineages, times = length(dates)),
        .median  = code,
        .lower   = code,
        .upper   = code,
        .type    = "forecast"
      )
    }
  )
  res <- suppressMessages(evaluate_prospective(lfq, horizons = c(7L, 14L)))
  r   <- res$results

  expect_equal(nrow(r), 325L)
  expect_equal(day0 + round(1000 * r$predicted), r$target_date)
  expect_equal(r$lower_param, r$predicted)
  expect_equal(r$upper_param, r$predicted)
})
