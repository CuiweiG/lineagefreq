test_that("forecast returns lfq_forecast with correct structure", {
  sim <- simulate_dynamics(n_lineages = 3,
                           advantages = c("A" = 1.2, "B" = 0.8), seed = 1)
  fit <- fit_model(sim, engine = "mlr")
  fc  <- forecast(fit, horizon = 14)

  expect_s3_class(fc, "lfq_forecast")
  expect_true("forecast" %in% fc$.type)
  expect_true("fitted"   %in% fc$.type)
  expect_true(all(c(".date", ".lineage", ".median", ".lower",
                    ".upper", ".type") %in% names(fc)))
})

test_that("forecast dates extend beyond fitted range", {
  sim <- simulate_dynamics(n_lineages = 2,
                           advantages = c("A" = 1.1),
                           n_timepoints = 10, seed = 1)
  fit <- fit_model(sim, engine = "mlr")
  fc  <- forecast(fit, horizon = 21)

  fc_dates <- unique(fc$.date[fc$.type == "forecast"])
  expect_true(all(fc_dates > max(fit$date_range)))
})

test_that("forecast frequencies are valid probabilities", {
  sim <- simulate_dynamics(n_lineages = 3,
                           advantages = c("A" = 1.3, "B" = 0.8),
                           n_timepoints = 15, seed = 42)
  fit <- fit_model(sim, engine = "mlr")
  fc  <- forecast(fit, horizon = 28, n_sim = 200)

  fc_part <- fc[fc$.type == "forecast", ]
  expect_true(all(fc_part$.median >= 0 & fc_part$.median <= 1))
  expect_true(all(fc_part$.lower  >= 0))
  expect_true(all(fc_part$.upper  <= 1 + 1e-9))
  expect_true(all(fc_part$.lower  <= fc_part$.median + 1e-9))
  expect_true(all(fc_part$.upper  >= fc_part$.median - 1e-9))
})

test_that("forecast CI gets wider with higher ci_level", {
  sim <- simulate_dynamics(n_lineages = 2,
                           advantages = c("A" = 1.2),
                           n_timepoints = 15, seed = 42)
  fit <- fit_model(sim, engine = "mlr")

  fc_95 <- forecast(fit, horizon = 14, ci_level = 0.95, n_sim = 500)
  fc_50 <- forecast(fit, horizon = 14, ci_level = 0.50, n_sim = 500)

  width_95 <- mean(fc_95$.upper[fc_95$.type == "forecast"] -
                     fc_95$.lower[fc_95$.type == "forecast"])
  width_50 <- mean(fc_50$.upper[fc_50$.type == "forecast"] -
                     fc_50$.lower[fc_50$.type == "forecast"])
  expect_gt(width_95, width_50)
})

test_that("forecast print works", {
  sim <- simulate_dynamics(n_lineages = 3,
                           advantages = c("A" = 1.2, "B" = 0.8), seed = 1)
  fit <- fit_model(sim, engine = "mlr")
  fc  <- forecast(fit, horizon = 14)
  expect_no_error(print(fc))
})

test_that("autoplot.lfq_forecast returns ggplot", {
  sim <- simulate_dynamics(n_lineages = 3,
                           advantages = c("A" = 1.2, "B" = 0.8), seed = 1)
  fit <- fit_model(sim, engine = "mlr")
  fc  <- forecast(fit, horizon = 14, n_sim = 200)

  p <- autoplot(fc)
  expect_s3_class(p, "gg")
})

test_that("autoplot.lfq_fit works for all types", {
  sim <- simulate_dynamics(n_lineages = 3,
                           advantages = c("A" = 1.2, "B" = 0.8), seed = 1)
  fit <- fit_model(sim, engine = "mlr")

  expect_s3_class(autoplot(fit, type = "frequency"),  "gg")
  expect_s3_class(autoplot(fit, type = "trajectory"), "gg")
  expect_s3_class(autoplot(fit, type = "residuals"),  "gg")
  expect_s3_class(
    autoplot(fit, type = "advantage", generation_time = 5), "gg"
  )
})

test_that("a horizon shorter than the data spacing gives the requested date", {
  sim <- simulate_dynamics(n_lineages = 3,
    advantages = c("A" = 1.3, "B" = 0.9),
    n_timepoints = 12, seed = 3)
  fit <- fit_model(sim, engine = "mlr")
  expect_equal(unique(diff(sort(unique(sim$.date)))),
               as.difftime(7, units = "days"))
  last <- max(sim$.date)

  for (h in c(1L, 3L, 6L)) {
    fc  <- forecast(fit, horizon = h, n_sim = 200L)
    fut <- fc[fc$.type == "forecast", ]
    expect_equal(unique(fut$.date), last + h, info = paste("horizon", h))
    expect_equal(nrow(fut), 3L)
    expect_equal(sum(fut$.median), 1, tolerance = 0.05)
    expect_true(all(fut$.lower <= fut$.median & fut$.median <= fut$.upper))
  }

  # A horizon of one interval or more keeps the spacing of the data
  fut7  <- forecast(fit, horizon = 7L, n_sim = 200L)
  fut7  <- fut7[fut7$.type == "forecast", ]
  expect_equal(unique(fut7$.date), last + 7)
  fut16 <- forecast(fit, horizon = 16L, n_sim = 200L)
  fut16 <- fut16[fut16$.type == "forecast", ]
  expect_equal(unique(fut16$.date), last + c(7, 14))
})

test_that("a forecast can be made for one date, on the spacing or off it", {
  sim <- simulate_dynamics(n_lineages = 3,
    advantages = c("A" = 1.3, "B" = 0.9),
    n_timepoints = 12, seed = 3)
  fit  <- fit_model(sim, engine = "mlr")
  last <- max(sim$.date)

  # A date that forecast() gives: its rows, from the same random
  # numbers
  for (h in c(3L, 7L, 21L)) {
    set.seed(4)
    fc  <- forecast(fit, horizon = h)
    ref <- fc[fc$.type == "forecast" & fc$.date == last + h, ]
    set.seed(4)
    at  <- .forecast_at(fit, last + h)
    at  <- at[match(ref$.lineage, at$.lineage), ]
    expect_equal(at$.date, ref$.date, info = paste("horizon", h))
    expect_identical(at$.median, ref$.median)
    expect_identical(at$.lower, ref$.lower)
    expect_identical(at$.upper, ref$.upper)
  }

  # A date between two of them: around the frequencies of the model
  # on that day
  set.seed(4)
  off <- .forecast_at(fit, last + 10L)
  off <- off[match(fit$lineages, off$.lineage), ]
  expect_equal(off$.date, rep(last + 10L, 3L))
  t_val   <- as.numeric(last + 10L - min(fit$date_range)) / fit$time_scale
  log_num <- fit$intercepts[fit$lineages] +
    fit$growth_rates[fit$lineages] * t_val
  freq    <- unname(exp(log_num - log_sum_exp(log_num)))
  expect_lt(max(abs(off$.median - freq)), 0.03)
  expect_true(all(off$.lower <= off$.median & off$.median <= off$.upper))

  # forecast() itself keeps to the spacing of the fitted dates
  fc10 <- forecast(fit, horizon = 10L, n_sim = 200L)
  expect_equal(unique(fc10$.date[fc10$.type == "forecast"]), last + 7)
})
