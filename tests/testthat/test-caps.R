# Tests for CAPS (Compositional Adaptive Prediction Sets)

test_that("caps_forecast works on built-in data", {
  dat <- lineagefreq::cdc_ba2_transition
  x   <- lfq_data(dat, lineage = lineage, date = date, count = count)
  fit <- fit_model(x, engine = "mlr")

  caps <- caps_forecast(fit, x, horizons = c(7L, 14L),
                        method = "caps", alpha = 0.05)

  expect_s3_class(caps, "caps_forecast")
  expect_true(nrow(caps$forecasts) > 0)
  expect_true(all(caps$forecasts$caps_lower >= 0))
  expect_true(all(caps$forecasts$caps_upper <= 1))
  expect_true(all(is.finite(caps$R_hat) | is.na(caps$R_hat)))
  expect_true(caps$psi_K > 0)
})

test_that("caps_forecast methods are nested", {
  dat <- lineagefreq::cdc_ba2_transition
  x   <- lfq_data(dat, lineage = lineage, date = date, count = count)
  fit <- fit_model(x, engine = "mlr")

  caps_full     <- caps_forecast(fit, x, horizons = 14L, method = "caps")
  caps_static   <- caps_forecast(fit, x, horizons = 14L, method = "caps_static")
  caps_marginal <- caps_forecast(fit, x, horizons = 14L, method = "caps_marginal")

  expect_true(nrow(caps_full$forecasts) > 0)
  expect_true(nrow(caps_static$forecasts) > 0)
  expect_true(nrow(caps_marginal$forecasts) > 0)

  # caps_marginal should have psi_K = 1 (no correction)
  expect_equal(caps_marginal$psi_K, 1)
})

test_that("variance ratios are computed correctly", {
  dat <- lineagefreq::cdc_ba2_transition
  x   <- lfq_data(dat, lineage = lineage, date = date, count = count)
  bt  <- backtest(x, engines = "mlr", horizons = c(7L, 14L))

  R <- .caps_variance_ratios(bt, c(7L, 14L))
  expect_length(R, 2)
  expect_named(R, c("7", "14"))
  # At least one should be finite
 expect_true(any(is.finite(R)))
})

test_that("dimension correction psi(K) tightens for K > 2", {
  K <- 5
  psi <- (gamma((K - 1) / 2 + 1) / (pi^((K - 1) / 2)))^(1 / (K - 1))
  expect_true(psi > 0)
  expect_true(psi < 1)
})

test_that("evaluate_caps returns correct structure", {
  dat <- lineagefreq::cdc_ba2_transition
  x   <- lfq_data(dat, lineage = lineage, date = date, count = count)
  fit <- fit_model(x, engine = "mlr")
  bt  <- backtest(x, engines = "mlr", horizons = 14L, min_train = 42L)

  caps <- caps_forecast(fit, x, horizons = 14L, method = "caps")
  eval <- evaluate_caps(caps, bt)

  expect_true(nrow(eval) > 0)
  expect_true(all(c("para_cov", "conf_cov", "caps_cov") %in% names(eval)))
  # Coverage values in [0, 1]
  expect_true(all(eval$caps_cov >= 0 & eval$caps_cov <= 1))
})

test_that("CAPS radius widens with horizon when R decreases", {
  dat <- lineagefreq::cdc_ba2_transition
  x   <- lfq_data(dat, lineage = lineage, date = date, count = count)
  fit <- fit_model(x, engine = "mlr")

  caps <- caps_forecast(fit, x, horizons = c(7L, 14L, 28L), method = "caps")

  # Extract radii
  radii <- sapply(caps$params, function(p) p$r_base)
  radii <- radii[is.finite(radii)]

  # With at least 2 valid horizons, check non-decreasing trend
  if (length(radii) >= 2) {
    expect_true(radii[length(radii)] >= radii[1] - 0.01)
  }
})

test_that("CAPS and its split conformal comparison use an order statistic", {
  dat <- lineagefreq::cdc_ba2_transition
  x   <- lfq_data(dat, lineage = lineage, date = date, count = count)
  fit <- fit_model(x, engine = "mlr")
  set.seed(5)
  bt  <- backtest(x, engines = "mlr", horizons = 14L, min_train = 42L)

  # caps_forecast() calibrates on its own backtest; give it this one
  local_mocked_bindings(backtest = function(...) bt)
  caps <- suppressMessages(
    caps_forecast(fit, x, horizons = 14L, alpha = 0.2)
  )

  err <- abs(bt$predicted - bt$observed)[bt$horizon == 14L]
  err <- sort(err)
  n   <- length(err)
  # ceiling(0.8 * (n + 1)) in whole numbers
  rank <- ceiling(4 * (n + 1) / 5)
  expect_lte(rank, n)
  expect_equal(caps$params[["14"]]$n_cal, n)
  expect_equal(caps$params[["14"]]$q_base, err[rank])

  # evaluate_caps(): the first 60% of the origins calibrate
  origins <- sort(unique(bt$origin_date))
  n_first <- floor(0.6 * length(origins))
  cal  <- bt[bt$origin_date %in% origins[seq_len(n_first)], ]
  test <- bt[bt$origin_date %in% origins[-seq_len(n_first)], ]
  cal_err <- sort(abs(cal$predicted - cal$observed))
  n_c     <- length(cal_err)
  q       <- cal_err[min(ceiling(4 * (n_c + 1) / 5), n_c)]
  width   <- mean(pmin(1, test$predicted + q) - pmax(0, test$predicted - q))

  ev <- evaluate_caps(caps, bt)
  expect_equal(ev$conf_width, width)
})
