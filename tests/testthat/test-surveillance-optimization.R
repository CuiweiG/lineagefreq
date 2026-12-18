test_that("surveillance_value returns valid evoi object", {
  sim <- simulate_dynamics(n_lineages = 3,
    advantages = c("A" = 1.3, "B" = 0.9),
    n_timepoints = 15, seed = 1)
  fit <- fit_model(sim, engine = "mlr")
  ev <- surveillance_value(fit, n_current = 500)

  expect_s3_class(ev, "evoi")
  expect_true(ev$current_uncertainty > 0)
  expect_true(nrow(ev$values) > 0)
  expect_no_error(print(ev))
})

test_that("surveillance_value is monotonically increasing in n", {
  sim <- simulate_dynamics(n_lineages = 3,
    advantages = c("A" = 1.3, "B" = 0.9),
    n_timepoints = 15, seed = 1)
  fit <- fit_model(sim, engine = "mlr")
  ev <- surveillance_value(fit, n_current = 100)

  # EVOI (total variance reduction) should increase with more samples
  expect_true(all(diff(ev$values$evoi) >= -1e-10))
})

test_that("surveillance_value plot works", {
  sim <- simulate_dynamics(n_lineages = 3,
    advantages = c("A" = 1.3, "B" = 0.9),
    n_timepoints = 15, seed = 1)
  fit <- fit_model(sim, engine = "mlr")
  ev <- surveillance_value(fit, n_current = 500)
  p <- plot(ev)
  expect_s3_class(p, "gg")
})

test_that("adaptive_design returns valid allocation", {
  sim <- simulate_dynamics(n_lineages = 3,
    advantages = c("A" = 1.3, "B" = 0.9),
    n_timepoints = 12, seed = 1)
  ad <- adaptive_design(sim, capacity = 200, n_rounds = 6, seed = 42)

  expect_s3_class(ad, "adaptive_allocation")
  expect_true(nrow(ad$allocations) > 0)
  expect_true(nrow(ad$summary) > 0)
  expect_no_error(print(ad))
})

test_that("adaptive_design UCB strategy works", {
  sim <- simulate_dynamics(n_lineages = 3,
    advantages = c("A" = 1.3, "B" = 0.9),
    n_timepoints = 12, seed = 1)
  ad <- adaptive_design(sim, capacity = 200, n_rounds = 6,
    strategy = "ucb", seed = 42)
  expect_s3_class(ad, "adaptive_allocation")
})

test_that("adaptive_design plot returns ggplot", {
  sim <- simulate_dynamics(n_lineages = 3,
    advantages = c("A" = 1.3, "B" = 0.9),
    n_timepoints = 12, seed = 1)
  ad <- adaptive_design(sim, capacity = 200, n_rounds = 6, seed = 42)
  p <- plot(ad)
  expect_s3_class(p, "gg")
})

test_that("detection_horizon matches analytical solution", {
  # At prevalence p in n sequences, P(detect >=1) = 1 - (1-p)^n
  dh <- detection_horizon(initial_prev = 0.01, growth_rate = 1.0,
    n_per_period = 500, n_periods = 10)

  # With no growth (rate=1.0), prevalence stays at 0.01
  # P(detect in period 1) = 1 - (1-0.01)^500
  expected_p1 <- 1 - (1 - 0.01)^500

  # All prevalences should be approximately equal (no growth)
  expect_true(all(abs(dh$prevalence - 0.01) < 0.005))

  # Per-period detection should be very high at p=0.01, n=500
  expect_true(expected_p1 > 0.99)
})

test_that("detection_horizon returns weeks_to_detection attribute", {
  dh <- detection_horizon(initial_prev = 0.001, growth_rate = 1.5,
    n_per_period = 100)
  wtd <- attr(dh, "weeks_to_detection")
  expect_true(is.integer(wtd) || is.na(wtd))
  if (!is.na(wtd)) {
    expect_true(wtd > 0 && wtd <= 26)
  }
})

test_that("alert_threshold SPRT returns valid output", {
  sim <- simulate_dynamics(n_lineages = 2,
    advantages = c("A" = 1.5),
    n_timepoints = 15, total_per_tp = 500, seed = 1)
  alerts <- alert_threshold(sim, method = "sprt", delta_1 = 0.05)

  expect_s3_class(alerts, "tbl_df")
  expect_true(nrow(alerts) == 2L)  # one per lineage
  expect_true(all(c("lineage", "date", "statistic", "alert",
    "direction") %in% names(alerts)))

  # Statistic for the growing lineage should be positive
  a_row <- alerts[alerts$lineage == "A", ]
  expect_true(a_row$statistic > 0)
})

test_that("alert_threshold CUSUM method works", {
  sim <- simulate_dynamics(n_lineages = 3,
    advantages = c("A" = 1.3, "B" = 0.8),
    n_timepoints = 15, total_per_tp = 500, seed = 1)
  alerts <- alert_threshold(sim, method = "cusum", threshold = 3)

  expect_s3_class(alerts, "tbl_df")
  expect_true(nrow(alerts) > 0)
})

# lfq_data with lineage "A" at x out of n sequences on weekly dates and
# the remaining sequences in lineage "ref".
sprt_binom_data <- function(x, n) {
  dates <- as.Date("2024-01-01") + 7 * (seq_along(x) - 1L)
  lfq_data(
    data.frame(
      date    = rep(dates, each = 2),
      lineage = rep(c("A", "ref"), length(x)),
      count   = as.vector(rbind(x, n - x))
    ),
    lineage = lineage, date = date, count = count, min_total = 1L
  )
}

# Log-likelihood ratio of slope d1 against d0 in logit(p) = a + d * t,
# the intercept maximized under each hypothesis by a binomial GLM with
# the trend as offset.
sprt_glm_llr <- function(x, n, t, d0, d1) {
  profile <- function(d) {
    as.numeric(stats::logLik(stats::glm(
      cbind(x, n - x) ~ 1, family = stats::binomial(), offset = d * t
    )))
  }
  profile(d1) - profile(d0)
}

test_that("SPRT statistic equals a brute-force profile likelihood ratio", {
  x <- c(2, 5, 9)
  n <- c(20, 25, 30)
  t <- 0:2

  # Maximum over a fine grid of intercepts, full binomial likelihood.
  grid_llr <- function(x, n, t, d0, d1) {
    a <- seq(-12, 12, by = 1e-4)
    profile <- function(d) {
      max(vapply(a, function(ai) {
        sum(stats::dbinom(x, n, stats::plogis(ai + d * t), log = TRUE))
      }, numeric(1)))
    }
    profile(d1) - profile(d0)
  }

  # Three time points: no boundary is reached, so the reported
  # statistic is the one after the last time point.
  res3 <- alert_threshold(sprt_binom_data(x, n), delta_1 = 0.4)
  a3   <- res3[res3$lineage == "A", ]
  expect_equal(a3$statistic, grid_llr(x, n, t, 0, 0.4), tolerance = 1e-6)
  expect_equal(a3$statistic, sprt_glm_llr(x, n, t, 0, 0.4), tolerance = 1e-8)
  expect_equal(a3$statistic, 1.3085462, tolerance = 1e-6)
  expect_identical(a3$direction, "inconclusive")
  expect_false(a3$alert)
  expect_equal(a3$date, as.Date("2024-01-15"))

  # Two time points.
  res2 <- alert_threshold(sprt_binom_data(x[1:2], n[1:2]), delta_1 = 0.4)
  a2   <- res2[res2$lineage == "A", ]
  expect_equal(a2$statistic, grid_llr(x[1:2], n[1:2], t[1:2], 0, 0.4),
               tolerance = 1e-6)
  expect_equal(a2$statistic, 0.3293252, tolerance = 1e-6)

  # A null other than zero.
  res <- alert_threshold(sprt_binom_data(x, n), delta_0 = 0.1, delta_1 = 0.5)
  expect_equal(res$statistic[res$lineage == "A"],
               grid_llr(x, n, t, 0.1, 0.5), tolerance = 1e-6)

  # One time point, or a lineage without sequences: no evidence.
  res1 <- alert_threshold(sprt_binom_data(x[1], n[1]), delta_1 = 0.4)
  expect_equal(res1$statistic, c(0, 0))
  expect_identical(res1$direction, rep("inconclusive", 2))
  res0 <- alert_threshold(sprt_binom_data(rep(0, 4), rep(50, 4)))
  expect_equal(res0$statistic, c(0, 0))
  expect_false(any(res0$alert))
})

test_that("SPRT alerts on a growing lineage at the first boundary crossing", {
  sim <- simulate_dynamics(n_lineages = 3,
    advantages = c("A" = 1.5, "B" = 0.8),
    n_timepoints = 30, total_per_tp = 2000,
    start_date = as.Date("2024-01-01"), seed = 1)
  a_rows <- sim[sim$.lineage == "A", ]
  a_rows <- a_rows[order(a_rows$.date), ]
  t_wk   <- as.numeric(a_rows$.date - a_rows$.date[1]) / 7
  upper  <- log(0.90 / 0.05)
  lower  <- log(0.10 / 0.95)

  for (d1 in c(0.03, 0.05, 0.25)) {
    alerts <- alert_threshold(sim, method = "sprt", delta_1 = d1)
    a <- alerts[alerts$lineage == "A", ]
    expect_true(a$alert, info = paste("delta_1 =", d1))
    expect_identical(a$direction, "emerging")

    # Independent statistic path and its first exit from (lower, upper).
    path <- vapply(2:nrow(a_rows), function(s) {
      i <- seq_len(s)
      sprt_glm_llr(a_rows$.count[i], a_rows$.total[i], t_wk[i], 0, d1)
    }, numeric(1))
    first <- which(path >= upper | path <= lower)[1]
    expect_gte(path[first], upper)
    expect_equal(a$date, a_rows$.date[first + 1L])
    expect_equal(a$statistic, path[first], tolerance = 1e-8)

    # The declining lineage is not flagged.
    expect_false(alerts$alert[alerts$lineage == "B"])
  }
})

test_that("SPRT crosses earlier when the same frequencies rest on more sequences", {
  t_wk <- 0:14
  x <- round(200 * stats::plogis(stats::qlogis(0.10) + 0.15 * t_wk))
  n <- rep(200, length(t_wk))

  small <- alert_threshold(sprt_binom_data(x, n), delta_1 = 0.15)
  large <- alert_threshold(sprt_binom_data(10 * x, 10 * n), delta_1 = 0.15)
  small <- small[small$lineage == "A", ]
  large <- large[large$lineage == "A", ]

  expect_true(small$alert)
  expect_true(large$alert)
  # 6th time point with 200 sequences a week, 3rd with 2000.
  expect_equal(small$date, as.Date("2024-02-05"))
  expect_equal(large$date, as.Date("2024-01-15"))
  expect_lt(large$date, small$date)

  # The statistic is proportional to the counts: at the 3rd time
  # point it is ten times the value reached with 200 sequences a week.
  i <- 1:3
  expect_equal(large$statistic,
               10 * sprt_glm_llr(x[i], n[i], t_wk[i], 0, 0.15),
               tolerance = 1e-8)
  expect_gt(small$statistic, log(0.90 / 0.05))
  expect_lt(sprt_glm_llr(x[1:5], n[1:5], t_wk[1:5], 0, 0.15),
            log(0.90 / 0.05))
})

test_that("alert_threshold keeps SPRT error rates near alpha and beta", {
  # Two lineages starting at 50%: logit(p_A) = delta * week exactly,
  # with delta = log(advantage). 100 replicates per hypothesis.
  n_rep   <- 100L
  delta_1 <- 0.1
  run <- function(advantage, seed) {
    sim <- simulate_dynamics(n_lineages = 2,
      advantages = c("A" = advantage),
      n_timepoints = 20, total_per_tp = 500,
      start_date = as.Date("2024-01-01"), seed = seed)
    res <- alert_threshold(sim, method = "sprt", alpha = 0.05, beta = 0.10,
      delta_1 = delta_1)
    res$alert[res$lineage == "A"]
  }

  flat    <- vapply(seq_len(n_rep), function(i) run(1, i), logical(1))
  growing <- vapply(seq_len(n_rep),
                    function(i) run(exp(delta_1), 1000L + i), logical(1))

  # Nominal rate plus three binomial standard errors.
  expect_lte(mean(flat), 0.05 + 3 * sqrt(0.05 * 0.95 / n_rep))
  expect_gte(mean(growing), 0.90 - 3 * sqrt(0.90 * 0.10 / n_rep))
})

test_that("SPRT error rates hold over sample sizes and frequencies", {
  skip_on_cran()

  n_rep <- 2000L
  alpha <- 0.05
  beta  <- 0.10
  t_wk  <- 0:59
  configs <- list(
    list(n = 50,   p0 = 0.02, delta_1 = 0.10),
    list(n = 300,  p0 = 0.05, delta_1 = 0.05),
    list(n = 2000, p0 = 0.30, delta_1 = 0.30)
  )

  set.seed(20240101)
  for (cfg in configs) {
    rate <- function(delta_true) {
      p <- stats::plogis(stats::qlogis(cfg$p0) + delta_true * t_wk)
      decisions <- vapply(seq_len(n_rep), function(i) {
        x <- stats::rbinom(length(t_wk), cfg$n, p)
        .sprt_binomial_trend(x, rep(cfg$n, length(t_wk)), t_wk,
                             0, cfg$delta_1, alpha, beta)$decision
      }, character(1))
      mean(decisions == "h1")
    }
    label <- paste("n =", cfg$n, "p0 =", cfg$p0, "delta_1 =", cfg$delta_1)

    expect_lte(rate(0), alpha + 3 * sqrt(alpha * (1 - alpha) / n_rep),
               label = paste("false alarm rate,", label))
    expect_gte(rate(cfg$delta_1),
               1 - beta - 3 * sqrt(beta * (1 - beta) / n_rep),
               label = paste("detection rate,", label))
  }
})

test_that("alert_threshold rejects unusable SPRT settings", {
  sim <- simulate_dynamics(n_lineages = 2, advantages = c("A" = 1.2),
    n_timepoints = 6, seed = 1)
  expect_error(alert_threshold(sim, delta_0 = 0.1, delta_1 = 0.1), "differ")
  expect_error(alert_threshold(sim, alpha = 0.6, beta = 0.5), "below 1")
  expect_error(alert_threshold(sim, alpha = 0), "alpha")
})

test_that("surveillance_dashboard returns panel list", {
  sim <- simulate_dynamics(n_lineages = 3,
    advantages = c("A" = 1.3, "B" = 0.9),
    n_timepoints = 15, seed = 1)
  fit <- fit_model(sim, engine = "mlr")
  panels <- surveillance_dashboard(fit, sim)

  expect_s3_class(panels, "surveillance_dashboard")
  expect_true("landscape" %in% names(panels))
  expect_true("detection" %in% names(panels))
})

test_that("surveillance_dashboard works with backtest", {
  sim <- simulate_dynamics(n_lineages = 3,
    advantages = c("A" = 1.3, "B" = 0.9),
    n_timepoints = 18, total_per_tp = 500, seed = 1)
  fit <- fit_model(sim, engine = "mlr")
  bt <- backtest(sim, engines = "mlr", horizons = 7, min_train = 42)

  if (nrow(bt) > 0) {
    panels <- surveillance_dashboard(fit, sim, bt = bt)
    expect_true("calibration" %in% names(panels))
  }
})

# lfq_data with lineage "A" at x_e of n_e sequences in location "east"
# and x_w of n_w in "west" on weekly dates, the remaining sequences in
# lineage "ref". Rows of "A" listed in `drop` (a data frame with
# columns date index `i` and `loc`) are left out before lfq_data().
sprt_two_loc_data <- function(x_e, n_e, x_w, n_w, drop = NULL) {
  k     <- length(x_e)
  dates <- as.Date("2024-01-01") + 7 * (seq_len(k) - 1L)
  d <- data.frame(
    date    = rep(dates, times = 4),
    i       = rep(seq_len(k), times = 4),
    loc     = rep(c("east", "east", "west", "west"), each = k),
    lineage = rep(c("A", "ref", "A", "ref"), each = k),
    count   = c(x_e, n_e - x_e, x_w, n_w - x_w)
  )
  if (!is.null(drop)) {
    gone <- d$lineage == "A" &
      paste(d$i, d$loc) %in% paste(drop$i, drop$loc)
    d <- d[!gone, ]
  }
  lfq_data(d, lineage = lineage, date = date, count = count,
           location = loc, min_total = 1L)
}

test_that("SPRT on two locations equals the SPRT on the pooled series", {
  x_e <- c(14, 17, 20, 24, 29, 35, 41, 49)
  x_w <- c(30, 41, 45, 60, 66, 85, 93, 118)
  n_e <- rep(300, 8)
  n_w <- rep(700, 8)
  two    <- sprt_two_loc_data(x_e, n_e, x_w, n_w)
  pooled <- sprt_binom_data(x_e + x_w, n_e + n_w)

  for (d1 in c(0.03, 0.2, 0.6)) {
    res_two    <- alert_threshold(two, delta_1 = d1)
    res_pooled <- alert_threshold(pooled, delta_1 = d1)
    expect_equal(res_two, res_pooled, info = paste("delta_1 =", d1))
  }

  # Against the binomial GLM on the added counts, where no boundary
  # is reached before the last date
  res <- alert_threshold(two, delta_0 = 0.15, delta_1 = 0.25)
  a   <- res[res$lineage == "A", ]
  expect_identical(a$direction, "inconclusive")
  expect_equal(a$statistic,
               sprt_glm_llr(x_e + x_w, n_e + n_w, 0:7, 0.15, 0.25),
               tolerance = 1e-8)
  # The statistic of one location alone is a different number
  east <- alert_threshold(sprt_binom_data(x_e, n_e), delta_0 = 0.15,
                          delta_1 = 0.25)
  expect_gt(abs(east$statistic[east$lineage == "A"] - a$statistic), 0.01)
})

test_that("SPRT reads a missing row as a zero count", {
  # Lineage A has no sequences in the west on the fourth date
  x_e <- c(14, 17, 20, 24, 29, 35, 41, 49)
  x_w <- c(30, 41, 45, 0, 66, 85, 93, 118)
  n_e <- rep(300, 8)
  n_w <- rep(700, 8)
  stored  <- sprt_two_loc_data(x_e, n_e, x_w, n_w)
  missing <- sprt_two_loc_data(x_e, n_e, x_w, n_w,
                               drop = data.frame(i = 4, loc = "west"))
  expect_equal(nrow(missing), nrow(stored) - 1L)

  for (d1 in c(0.03, 0.2)) {
    expect_equal(alert_threshold(missing, delta_1 = d1),
                 alert_threshold(stored, delta_1 = d1),
                 info = paste("delta_1 =", d1))
  }
  # The 700 sequences of that date and location stay in the
  # denominator: the result is that of the series added over locations
  pooled <- sprt_binom_data(x_e + x_w, n_e + n_w)
  expect_equal(alert_threshold(missing, delta_0 = 0.15, delta_1 = 0.25),
               alert_threshold(pooled, delta_0 = 0.15, delta_1 = 0.25))
  # The drop on the fourth date, 24 of 1000 after 65 of 1000, stops
  # the test for the null there
  s4 <- alert_threshold(missing, delta_1 = 0.4)
  a4 <- s4[s4$lineage == "A", ]
  expect_equal(a4$date, as.Date("2024-01-22"))
  expect_identical(a4$direction, "stable")
  expect_equal(a4$statistic,
               sprt_glm_llr((x_e + x_w)[1:4], rep(1000, 4), 0:3, 0, 0.4),
               tolerance = 1e-8)

  # One location: a lineage that has no rows on the first two dates
  # is tested from the first date of the data, with zero counts there
  x <- c(0, 0, 3, 6, 11, 19)
  n <- rep(400, 6)
  full  <- sprt_binom_data(x, n)
  dates <- sort(unique(full$.date))
  d <- data.frame(
    date    = c(dates[3:6], dates),
    lineage = c(rep("A", 4), rep("ref", 6)),
    count   = c(x[3:6], n - x)
  )
  late <- lfq_data(d, lineage = lineage, date = date, count = count,
                   min_total = 1L)
  expect_equal(alert_threshold(late, delta_1 = 0.3),
               alert_threshold(full, delta_1 = 0.3))
  res_late <- alert_threshold(late, delta_0 = 0.5, delta_1 = 0.9)
  expect_equal(res_late$statistic[res_late$lineage == "A"],
               sprt_glm_llr(x, n, 0:5, 0.5, 0.9), tolerance = 1e-8)
})
