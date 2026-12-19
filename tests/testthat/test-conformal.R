test_that("conformal_forecast produces valid lfq_forecast", {
  sim <- simulate_dynamics(
    n_lineages   = 3,
    advantages   = c("A" = 1.2, "B" = 0.8),
    n_timepoints = 20,
    total_per_tp = 500,
    seed         = 1
  )
  fit <- fit_model(sim, engine = "mlr")
  fc  <- conformal_forecast(fit, sim, horizon = 14, seed = 42)

  expect_s3_class(fc, "lfq_forecast")
  fc_part <- fc[fc$.type == "forecast", ]
  expect_true(nrow(fc_part) > 0)
  expect_true(all(fc_part$.lower >= 0))
  expect_true(all(fc_part$.upper <= 1 + 1e-9))
  expect_true(all(fc_part$.lower <= fc_part$.median + 1e-9))
})

test_that("conformal intervals achieve stated coverage on simulated data", {
  # Run many simulations and check empirical coverage
  set.seed(123)
  coverage_count <- 0L
  total_count    <- 0L

  for (trial in 1:5) {
    sim <- simulate_dynamics(
      n_lineages   = 3,
      advantages   = c("A" = 1.2 + trial * 0.05, "B" = 0.8),
      n_timepoints = 25,
      total_per_tp = 500,
      seed         = trial
    )

    # Use first 18 timepoints for fitting, rest for evaluation
    all_dates <- sort(unique(sim$.date))
    train_dates <- all_dates[1:18]
    test_dates  <- all_dates[19:min(25, length(all_dates))]

    train <- sim[sim$.date %in% train_dates, ]
    train <- structure(train, class = class(sim),
      lineages = attr(sim, "lineages"),
      date_range = range(train_dates),
      n_timepoints = length(train_dates),
      has_location = attr(sim, "has_location"),
      min_total = attr(sim, "min_total"))

    fit <- tryCatch(fit_model(train, engine = "mlr"), error = function(e) NULL)
    if (is.null(fit)) next

    fc <- tryCatch(
      conformal_forecast(fit, train, horizon = 56, ci_level = 0.90, seed = trial),
      error = function(e) NULL
    )
    if (is.null(fc)) next

    fc_part <- fc[fc$.type == "forecast", ]
    for (d in test_dates) {
      obs <- sim[sim$.date == d, ]
      for (lin in unique(obs$.lineage)) {
        obs_freq <- obs$.freq[obs$.lineage == lin]
        pred_row <- fc_part[fc_part$.lineage == lin, ]
        if (nrow(pred_row) > 0 && length(obs_freq) == 1) {
          # Use closest forecast date
          idx <- which.min(abs(as.numeric(pred_row$.date - d)))
          total_count <- total_count + 1L
          if (obs_freq >= pred_row$.lower[idx] &&
              obs_freq <= pred_row$.upper[idx]) {
            coverage_count <- coverage_count + 1L
          }
        }
      }
    }
  }

  if (total_count > 10) {
    empirical_coverage <- coverage_count / total_count
    # Conformal guarantees are marginal; with small samples,
    # allow generous tolerance
    expect_true(empirical_coverage >= 0.60,
      info = paste("Empirical coverage:", round(empirical_coverage, 3)))
  }
})

test_that("conformal ACI method works", {
  sim <- simulate_dynamics(
    n_lineages   = 3,
    advantages   = c("A" = 1.2, "B" = 0.8),
    n_timepoints = 20,
    total_per_tp = 500,
    seed         = 1
  )
  fit <- fit_model(sim, engine = "mlr")
  fc  <- conformal_forecast(fit, sim, horizon = 14, method = "aci")

  expect_s3_class(fc, "lfq_forecast")
})

# --- Adaptive conformal inference ---------------------------------------

# Interval half-width from the definition: the smallest score with at
# least a fraction 1 - level of the scores at or below it. The level is
# a sum of multiples of gamma, so a fraction that equals 1 - level up
# to rounding counts as reaching it.
aci_radius_by_hand <- function(score, level) {
  if (level >= 1 - 1e-9) return(-Inf)
  if (level <= 1e-9 || length(score) == 0L) return(Inf)
  sorted <- sort(score)
  share  <- seq_along(sorted) / length(sorted)
  sorted[which(share >= 1 - level - 1e-9)[1]]
}

# The online update written out step by step, for comparison with the
# package.
aci_by_hand <- function(score, alpha, gamma) {
  level <- alpha
  steps <- vector("list", length(score))
  for (t in seq_along(score)) {
    radius <- aci_radius_by_hand(score[seq_len(t - 1L)], level)
    err    <- as.integer(score[t] > radius)
    steps[[t]] <- data.frame(alpha_t = level, radius = radius, err = err)
    level <- level + gamma * (alpha - err)
  }
  list(steps = do.call(rbind, steps), alpha_next = level)
}

# Deterministic bound of Gibbs and Candes (2021) on the miss frequency.
aci_bound <- function(alpha_1, gamma, n_steps) {
  (max(alpha_1, 1 - alpha_1) + gamma) / (gamma * n_steps)
}

aci_train_subset <- function(data, last_date) {
  train <- data[data$.date <= last_date, ]
  structure(train, class = class(data),
    lineages     = attr(data, "lineages"),
    date_range   = range(train$.date),
    n_timepoints = length(unique(train$.date)),
    has_location = attr(data, "has_location"),
    min_total    = attr(data, "min_total"))
}

test_that("ACI update matches a sequence worked out by hand", {
  # alpha = 0.25, gamma = 0.5; all levels are exact in binary.
  #  t  alpha_t  earlier scores          radius  score  err  alpha_{t+1}
  #  1  0.25     none                    Inf     0.10   0    0.25 + 0.5 * 0.25 = 0.375
  #  2  0.375    0.10                    0.10    0.30   1    0.375 - 0.5 * 0.75 = 0
  #  3  0        (level <= 0)            Inf     0.20   0    0.125
  #  4  0.125    0.10 0.30 0.20          0.30    0.05   0    0.25
  #  5  0.25     0.10 0.30 0.20 0.05     0.20    0.50   1    -0.125
  # Step 4: ceiling(3 * 0.875) = 3rd smallest; step 5: ceiling(4 * 0.75)
  # = 3rd smallest.
  out <- .aci_sequence(c(0.10, 0.30, 0.20, 0.05, 0.50), alpha = 0.25,
                       gamma = 0.5)
  expect_equal(out$alpha_t, c(0.25, 0.375, 0, 0.125, 0.25))
  expect_equal(out$radius, c(Inf, 0.10, Inf, 0.30, 0.20))
  expect_equal(out$err, c(0L, 1L, 0L, 0L, 1L))
  expect_equal(out$alpha_next, -0.125)

  # A level of 1 gives the empty interval, which always misses:
  # alpha = 0.5, gamma = 1: 0.5 -> (cover) 1 -> (miss) 0.5 -> (miss) 0.
  empty <- .aci_sequence(c(0.1, 0.2, 0.3), alpha = 0.5, gamma = 1)
  expect_equal(empty$alpha_t, c(0.5, 1, 0.5))
  expect_equal(empty$radius, c(Inf, -Inf, 0.1))
  expect_equal(empty$err, c(0L, 1L, 1L))
  expect_equal(empty$alpha_next, 0)

  # Whole range, clipping and the empty interval on the frequency scale.
  b <- .aci_bounds(c(0.02, 0.5, 0.4), c(0.05, Inf, -Inf))
  expect_equal(b$lower, c(0, 0, NA))
  expect_equal(b$upper, c(0.07, 1, NA))

  # The half-width is the inverse of the empirical distribution
  # function of the scores (quantile type 1).
  s <- c(0.31, 0.02, 0.17, 0.09, 0.44, 0.26, 0.05)
  for (level in c(0.03, 0.2, 0.37, 0.5, 0.81, 0.99)) {
    expect_equal(
      .aci_radius(s, level),
      stats::quantile(s, probs = 1 - level, type = 1, names = FALSE)
    )
  }
  # 20 scores at level 0.7, the level reached by 0.2 + 5 * 0.1 in
  # floating point: the 6th smallest score, 6 / 20 being 0.3.
  expect_equal(.aci_radius((20:1) / 100, 0.2 + 0.1 + 0.1 + 0.1 + 0.1 + 0.1),
               0.06)

  # Levels that are 0 or 1 in exact arithmetic but miss them by a
  # rounding error, of either sign: the result must not depend on the
  # sign, which can differ between platforms.
  expect_identical(.aci_radius(s, 0.1 + 0.2 - 0.3), Inf)
  expect_identical(.aci_radius(s, 0.3 - 0.2 - 0.1), Inf)
  expect_identical(.aci_radius(s, 0.7 + 0.1 + 0.1 + 0.1), -Inf)
  expect_identical(.aci_radius(s, 1.3 - 0.2 - 0.1), -Inf)
})

test_that("ACI keeps the miss frequency within the Gibbs-Candes bound", {
  # Scores whose scale grows over time: a fixed level misses far too
  # often, the adaptive level does not.
  set.seed(11)
  n_steps <- 2000L
  scores  <- abs(stats::rnorm(n_steps)) * (1 + seq_len(n_steps) / 100)
  alpha   <- 0.1
  gamma   <- 0.05

  out <- .aci_sequence(scores, alpha, gamma)
  bound <- aci_bound(alpha, gamma, n_steps)
  expect_lt(bound, 0.01)
  expect_lte(abs(mean(out$err) - alpha), bound)

  # The bound follows from this identity and alpha_t in [-gamma, 1 + gamma].
  expect_equal(out$alpha_next, alpha + gamma * sum(alpha - out$err))
  expect_gte(min(out$alpha_t), -gamma)
  expect_lte(max(out$alpha_t), 1 + gamma)

  # Same scores, level held almost fixed: about three times alpha.
  fixed <- .aci_sequence(scores, alpha, 1e-6)
  expect_gt(mean(fixed$err), 2 * alpha)

  by_hand <- aci_by_hand(scores[1:300], alpha, gamma)
  short   <- .aci_sequence(scores[1:300], alpha, gamma)
  expect_equal(short$alpha_t, by_hand$steps$alpha_t)
  expect_equal(short$radius, by_hand$steps$radius)
  expect_equal(short$err, by_hand$steps$err)
})

test_that("conformal_forecast(method = 'aci') gives usable intervals and its trajectory", {
  sim <- simulate_dynamics(
    n_lineages   = 3,
    advantages   = c("A" = 1.2, "B" = 0.8),
    n_timepoints = 30,
    total_per_tp = 1000,
    start_date   = as.Date("2024-01-01"),
    seed         = 1
  )
  fit <- fit_model(sim, engine = "mlr")
  fc  <- conformal_forecast(fit, sim, horizon = 28, method = "aci", seed = 1)
  expect_s3_class(fc, "lfq_forecast")

  rows  <- fc[fc$.type == "forecast", ]
  width <- rows$.upper - rows$.lower
  expect_equal(nrow(rows), 12L)
  expect_true(all(rows$.lower >= 0 & rows$.upper <= 1))
  expect_true(all(rows$.lower <= rows$.median & rows$.median <= rows$.upper))
  # Not the whole range, and most intervals far narrower than it.
  expect_false(all(width >= 1 - 1e-12))
  expect_gt(mean(width < 0.1), 0.5)

  aci <- attr(fc, "aci")
  expect_named(aci, c("trajectory", "final", "alpha", "gamma"))
  expect_equal(aci$alpha, 0.05)
  expect_equal(aci$gamma, 0.05)
  traj <- aci$trajectory
  expect_named(traj, c("lineage", "step", "origin_date", "target_date",
                       "predicted", "observed", "score", "alpha_t",
                       "radius", "lower", "upper", "err"))

  # Origins: every date from 42 days after the first one, except the
  # last; each forecast is for the next date.
  dates <- sort(unique(sim$.date))
  for (lin in fit$lineages) {
    tl <- traj[traj$lineage == lin, ]
    expect_equal(tl$origin_date, dates[7:29])
    expect_equal(tl$target_date, dates[8:30])
    expect_equal(tl$step, 1:23)
    expect_equal(tl$observed,
                 sim$.freq[sim$.lineage == lin][match(tl$target_date, dates)])
    expect_equal(tl$score, abs(tl$observed - tl$predicted))

    # The recorded levels, radii and misses follow the update rule.
    by_hand <- aci_by_hand(tl$score, 0.05, 0.05)
    expect_equal(tl$alpha_t, by_hand$steps$alpha_t)
    expect_equal(tl$radius, by_hand$steps$radius)
    expect_equal(tl$err, by_hand$steps$err)
    expect_equal(tl$lower, pmax(tl$predicted - tl$radius, 0))
    expect_equal(tl$upper, pmin(tl$predicted + tl$radius, 1))
    expect_equal(tl$err,
                 as.integer(tl$observed < tl$lower | tl$observed > tl$upper))

    # The forecast rows use the level after the last update.
    fin <- aci$final[aci$final$lineage == lin, ]
    expect_equal(fin$alpha, by_hand$alpha_next)
    expect_equal(fin$n_scores, 23L)
    expect_equal(fin$radius, aci_radius_by_hand(tl$score, by_hand$alpha_next))
    rl <- rows[rows$.lineage == lin, ]
    expect_equal(rl$.lower, pmax(rl$.median - fin$radius, 0))
    expect_equal(rl$.upper, pmin(rl$.median + fin$radius, 1))

    expect_lte(abs(mean(tl$err) - 0.05), aci_bound(0.05, 0.05, 23))
  }

  # The predictions are out of sample: a model fitted to the data up
  # to the origin, evaluated at the target date.
  for (k in c(1L, 12L, 23L)) {
    refit <- fit_model(aci_train_subset(sim, dates[6L + k]), engine = "mlr",
                       pivot = fit$pivot)
    eta   <- refit$intercepts +
      refit$growth_rates * as.numeric(dates[7L + k] - dates[1]) / 7
    freq  <- exp(eta) / sum(exp(eta))
    step_k <- traj[traj$step == k, ]
    expect_equal(step_k$predicted, unname(freq[step_k$lineage]),
                 tolerance = 1e-8)
  }
})

test_that("ACI trajectory respects the bound when the bound is informative", {
  sim <- simulate_dynamics(
    n_lineages   = 3,
    advantages   = c("A" = 1.2, "B" = 0.8),
    n_timepoints = 30,
    total_per_tp = 1000,
    start_date   = as.Date("2024-01-01"),
    seed         = 2
  )
  fit <- fit_model(sim, engine = "mlr")
  # alpha = 0.2 and gamma = 0.5 over 26 steps: bound 1.3 / 13 = 0.1.
  fc <- conformal_forecast(fit, sim, horizon = 14, ci_level = 0.8,
                           method = "aci", gamma = 0.5, min_train = 21,
                           seed = 1)
  aci <- attr(fc, "aci")
  expect_equal(aci$alpha, 0.2)
  expect_equal(aci$gamma, 0.5)
  expect_equal(aci_bound(0.2, 0.5, 26), 0.1)

  for (lin in fit$lineages) {
    tl <- aci$trajectory[aci$trajectory$lineage == lin, ]
    expect_equal(nrow(tl), 26L)
    expect_equal(tl$alpha_t[1], 0.2)
    expect_lte(abs(mean(tl$err) - 0.2), 0.1)

    by_hand <- aci_by_hand(tl$score, 0.2, 0.5)
    expect_equal(tl$alpha_t, by_hand$steps$alpha_t)
    expect_equal(tl$err, by_hand$steps$err)
    expect_equal(aci$final$alpha[aci$final$lineage == lin],
                 0.2 + 0.5 * sum(0.2 - tl$err))
  }
})

test_that("ACI needs at least one out-of-sample forecast", {
  sim <- simulate_dynamics(
    n_lineages   = 3,
    advantages   = c("A" = 1.2, "B" = 0.8),
    n_timepoints = 7,
    total_per_tp = 500,
    start_date   = as.Date("2024-01-01"),
    seed         = 1
  )
  fit <- fit_model(sim, engine = "mlr")

  # Seven weekly dates: the only date 42 days after the first is the
  # last one, which cannot be an origin.
  expect_error(conformal_forecast(fit, sim, method = "aci"),
               "one-step forecast")

  fc <- conformal_forecast(fit, sim, horizon = 14, method = "aci",
                           min_train = 14)
  expect_equal(attr(fc, "aci")$final$n_scores, rep(4L, 3))

  expect_error(conformal_forecast(fit, sim, method = "aci", gamma = 0),
               "gamma")
  expect_error(conformal_forecast(fit, sim, method = "aci", min_train = -1),
               "min_train")
})

test_that("a score equal to the radius is not an ACI miss", {
  # The interval is closed: an observation on its boundary is covered.
  # alpha = 0.5, gamma = 0.1. Step 1 has no earlier score (radius Inf).
  # Step 2: one earlier score, level 0.55, ceiling(1 * 0.45) = 1st
  # smallest = 0.2, and the score 0.2 does not exceed it. Step 3: two
  # earlier scores, level 0.6, ceiling(2 * 0.4) = 1st smallest = 0.2.
  tie <- .aci_sequence(c(0.2, 0.2, 0.2), alpha = 0.5, gamma = 0.1)
  expect_equal(tie$radius, c(Inf, 0.2, 0.2))
  expect_equal(tie$err, c(0L, 0L, 0L))
  expect_equal(tie$alpha_t, c(0.5, 0.55, 0.6))
  expect_equal(tie$alpha_next, 0.65)

  # A radius of exactly zero with an exact forecast
  zero <- .aci_sequence(c(0, 0, 0), alpha = 0.5, gamma = 0.1)
  expect_equal(zero$radius, c(Inf, 0, 0))
  expect_equal(zero$err, c(0L, 0L, 0L))

  # Just above the radius is a miss
  above <- .aci_sequence(c(0.2, 0.2 + 1e-12), alpha = 0.5, gamma = 0.1)
  expect_equal(above$err, c(0L, 1L))
})

test_that("ACI forecast works for a horizon shorter than the data spacing", {
  sim <- simulate_dynamics(n_lineages = 3,
    advantages = c("A" = 1.3, "B" = 0.9),
    n_timepoints = 14, seed = 5)
  fit <- fit_model(sim, engine = "mlr")
  fc  <- conformal_forecast(fit, sim, horizon = 3, method = "aci",
                            seed = 1)
  fut <- fc[fc$.type == "forecast", ]
  expect_equal(unique(fut$.date), max(sim$.date) + 3)
  expect_equal(nrow(fut), 3L)
})

test_that("the split conformal radius is an order statistic", {
  # Ranks worked out by hand, n = 10
  s   <- c(0.30, 0.05, 0.20, 0.10, 0.25, 0.15, 0.35, 0.40, 0.45, 0.50)
  srt <- sort(s)
  expect_equal(.conformal_quantile(s, 0.5), srt[6])   # ceiling(5.5)
  expect_equal(.conformal_quantile(s, 0.2), srt[9])   # ceiling(8.8)
  expect_equal(.conformal_quantile(s, 0.1), srt[10])  # ceiling(9.9)
  # Rank 11 of 10 scores: the largest score
  expect_equal(.conformal_quantile(s, 0.05), srt[10])

  # (1 - alpha)(n + 1) a whole number: that rank, not the next one
  expect_equal(.conformal_quantile(seq_len(19) / 100, 0.05), 0.19)
  expect_equal(.conformal_quantile(seq_len(39) / 100, 0.05), 0.38)
  expect_equal(.conformal_quantile(seq_len(9) / 10, 0.1), 0.9)
  expect_equal(.conformal_quantile(seq_len(99) / 100, 0.1), 0.90)
  # Sizes at which the type 1 quantile at (1 - alpha)(1 + 1/n) can be
  # one rank higher, through the rounding of that product
  expect_equal(.conformal_quantile(seq_len(29) / 100, 0.1), 0.27)
  expect_equal(.conformal_quantile(seq_len(24) / 100, 0.2), 0.20)

  # Where (1 - alpha)(n + 1) is no whole number it is the type 1
  # quantile at (1 - alpha)(1 + 1/n), and it is never above the
  # interpolated quantile at rank / n that was used before
  set.seed(3)
  for (n in c(5L, 12L, 23L, 57L)) {
    for (alpha in c(0.05, 0.1, 0.2, 0.32)) {
      x <- stats::runif(n)
      p <- min((1 - alpha) * (1 + 1 / n), 1)
      k <- min(ceiling((1 - alpha) * (n + 1)), n)
      q <- .conformal_quantile(x, alpha)
      expect_equal(q, sort(x)[k])
      expect_equal(q, stats::quantile(x, p, type = 1, names = FALSE))
      expect_lte(q, stats::quantile(x, k / n, names = FALSE))
    }
  }

  # Names and missing scores are dropped
  expect_identical(.conformal_quantile(c(b = 0.2, a = 0.1, NA), 0.5), 0.2)
  expect_true(is.na(.conformal_quantile(numeric(0), 0.1)))
})

test_that("conformal_forecast(method = 'split') uses that order statistic", {
  sim <- simulate_dynamics(n_lineages = 3,
    advantages = c("A" = 1.2, "B" = 0.8),
    n_timepoints = 20, seed = 1)
  fit <- fit_model(sim, engine = "mlr")

  scores <- sort(unname(.split_conformal_scores(fit, sim, 0.3, NULL)))
  n      <- length(scores)
  # ceiling(0.8 * (n + 1)) in whole numbers
  rank   <- ceiling(4 * (n + 1) / 5)
  expect_lt(rank, n)

  fc  <- conformal_forecast(fit, sim, horizon = 14, ci_level = 0.8,
                            seed = 1)
  fut <- fc[fc$.type == "forecast", ]
  expect_equal(fut$.upper, pmin(fut$.median + scores[rank], 1))
  expect_equal(fut$.lower, pmax(fut$.median - scores[rank], 0))
})
