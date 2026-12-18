test_that("growth_advantage returns correct structure", {
  sim <- simulate_dynamics(n_lineages = 3,
                           advantages = c("A" = 1.2, "B" = 0.8), seed = 1)
  fit <- fit_model(sim, engine = "mlr")

  ga <- growth_advantage(fit, type = "growth_rate")
  expect_s3_class(ga, "tbl_df")
  expect_equal(nrow(ga), 3)
  expect_true(all(c("lineage", "estimate", "lower", "upper",
                    "type", "pivot") %in% names(ga)))
})

test_that("pivot lineage gets reference value", {
  sim <- simulate_dynamics(n_lineages = 3,
                           advantages = c("A" = 1.2, "B" = 0.8), seed = 1)
  fit <- fit_model(sim, engine = "mlr")

  ga_gr     <- growth_advantage(fit, type = "growth_rate")
  pivot_row <- ga_gr[ga_gr$lineage == fit$pivot, ]
  expect_equal(unname(pivot_row$estimate), 0)

  ga_rt        <- growth_advantage(fit, type = "relative_Rt",
                                   generation_time = 5)
  pivot_row_rt <- ga_rt[ga_rt$lineage == fit$pivot, ]
  expect_equal(unname(pivot_row_rt$estimate), 1)
})

test_that("relative_Rt requires generation_time", {
  sim <- simulate_dynamics(n_lineages = 2,
                           advantages = c("A" = 1.2), seed = 1)
  fit <- fit_model(sim, engine = "mlr")

  expect_error(
    growth_advantage(fit, type = "relative_Rt"),
    "generation_time"
  )
})

test_that("all four types work without error", {
  sim <- simulate_dynamics(n_lineages = 3,
                           advantages = c("A" = 1.3, "B" = 0.8),
                           n_timepoints = 15, seed = 42)
  fit <- fit_model(sim, engine = "mlr")

  for (tp in c("growth_rate", "relative_Rt",
               "selection_coefficient", "doubling_time")) {
    ga <- growth_advantage(fit, type = tp, generation_time = 5)
    expect_s3_class(ga, "tbl_df")
    expect_equal(nrow(ga), 3)
    expect_true(all(is.finite(ga$estimate) | is.infinite(ga$estimate)))
  }
})

test_that("CI direction is correct for growth_rate", {
  sim <- simulate_dynamics(n_lineages = 3,
                           advantages = c("A" = 1.2, "B" = 0.8),
                           n_timepoints = 20, total_per_tp = 2000,
                           seed = 42)
  fit <- fit_model(sim, engine = "mlr")

  ga        <- growth_advantage(fit, type = "growth_rate")
  non_pivot <- ga[ga$lineage != fit$pivot, ]
  expect_true(all(non_pivot$lower <= non_pivot$estimate))
  expect_true(all(non_pivot$upper >= non_pivot$estimate))
})

# A minimal lfq_fit carrying only what growth_advantage() reads:
# growth rates per 7 days and their standard errors.
fake_growth_fit <- function(delta, se, ci_level = 0.95) {
  nm <- names(delta)
  par_names <- c(paste0("alpha_", nm), paste0("delta_", nm))
  vc <- diag(c(rep(1, length(nm)), se^2), nrow = length(par_names))
  dimnames(vc) <- list(par_names, par_names)
  structure(
    list(
      growth_rates = c(ref = 0, delta),
      pivot        = "ref",
      lineages     = c("ref", nm),
      time_scale   = 7,
      vcov_matrix  = vc,
      ci_level     = ci_level
    ),
    class = "lfq_fit"
  )
}

test_that("doubling time interval is the part of the set holding the estimate", {
  # ci_level chosen so that the normal quantile is 2 and the growth
  # rate intervals are estimate -/+ 2 se:
  #   up    0.01 -/+ 0.04 = [-0.03, 0.05]   spans zero, estimate > 0
  #   down -0.02 -/+ 0.06 = [-0.08, 0.04]   spans zero, estimate < 0
  #   fast  0.20 -/+ 0.10 = [ 0.10, 0.30]   excludes zero
  #   drop -0.30 -/+ 0.10 = [-0.40, -0.20]  excludes zero
  fit <- fake_growth_fit(
    delta    = c(up = 0.01, down = -0.02, fast = 0.2, drop = -0.3),
    se       = c(0.02, 0.03, 0.05, 0.05),
    ci_level = 2 * stats::pnorm(2) - 1
  )
  dt <- growth_advantage(fit, type = "doubling_time")
  row <- function(v) unlist(dt[dt$lineage == v, c("estimate", "lower", "upper")])
  l2 <- log(2)

  # Doubling time in days is 7 * log(2) / growth rate.
  expect_equal(unname(row("up")),   c(700 * l2, 140 * l2, Inf))
  expect_equal(unname(row("down")), c(-350 * l2, -Inf, -87.5 * l2))
  expect_equal(unname(row("fast")), c(35 * l2, 7 * l2 / 0.3, 70 * l2))
  expect_equal(unname(row("drop")), c(-7 * l2 / 0.3, -35 * l2, -17.5 * l2))

  expect_true(all(dt$lower <= dt$estimate & dt$estimate <= dt$upper))
})

test_that("doubling time of a zero growth rate is unbounded above", {
  fit <- fake_growth_fit(delta = c(flat = 0), se = 0.05,
                         ci_level = 2 * stats::pnorm(2) - 1)
  dt <- growth_advantage(fit, type = "doubling_time")
  flat <- dt[dt$lineage == "flat", ]
  expect_equal(unname(flat$estimate), Inf)
  expect_equal(unname(flat$lower), 70 * log(2))
  expect_equal(unname(flat$upper), Inf)
})

test_that("doubling time estimate lies inside its interval on simulated fits", {
  grid <- expand.grid(
    adv  = c(1, 1.01, 0.99, 1.05, 1.4),
    n    = c(200, 2000),
    seed = 1:2
  )
  n_infinite <- 0L
  for (i in seq_len(nrow(grid))) {
    sim <- simulate_dynamics(
      n_lineages   = 3,
      advantages   = c("A" = grid$adv[i], "B" = 1 / grid$adv[i]),
      n_timepoints = 12,
      total_per_tp = grid$n[i],
      start_date   = as.Date("2024-01-01"),
      seed         = grid$seed[i]
    )
    fit <- fit_model(sim, engine = "mlr")
    gr  <- growth_advantage(fit, type = "growth_rate")
    dt  <- growth_advantage(fit, type = "doubling_time")
    expect_identical(dt$lineage, gr$lineage)

    expect_true(all(dt$lower <= dt$estimate & dt$estimate <= dt$upper),
                info = paste("grid row", i))

    # An infinite bound appears exactly when the growth rate interval
    # of a non-pivot lineage contains zero.
    np <- gr$lineage != fit$pivot
    spans_zero <- unname(gr$lower[np] <= 0 & gr$upper[np] >= 0)
    has_inf    <- unname(is.infinite(dt$lower[np]) | is.infinite(dt$upper[np]))
    expect_identical(has_inf, spans_zero, info = paste("grid row", i))
    n_infinite <- n_infinite + sum(spans_zero)
  }
  # The grid has to contain flat lineages for the check to bite.
  expect_gt(n_infinite, 0L)
})

test_that("doubling time interval is the reciprocal one when zero is excluded", {
  sim <- simulate_dynamics(n_lineages = 3,
                           advantages = c("A" = 1.3, "B" = 0.8),
                           n_timepoints = 15, total_per_tp = 2000,
                           start_date = as.Date("2024-01-01"), seed = 42)
  fit <- fit_model(sim, engine = "mlr")
  gr  <- growth_advantage(fit, type = "growth_rate")
  dt  <- growth_advantage(fit, type = "doubling_time")
  np  <- gr$lineage != fit$pivot

  # Both growth rate intervals exclude zero in this fit.
  expect_true(all(gr$lower[np] > 0 | gr$upper[np] < 0))

  expect_equal(unname(dt$estimate[np]), unname(7 * log(2) / gr$estimate[np]))
  expect_equal(unname(dt$lower[np]), unname(7 * log(2) / gr$upper[np]))
  expect_equal(unname(dt$upper[np]), unname(7 * log(2) / gr$lower[np]))
})

test_that("a missing growth rate gives NA for every type", {
  fit <- fake_growth_fit(delta = c(up = 0.2, gone = NA_real_),
                         se = c(0.05, 0.05))
  for (type in c("growth_rate", "doubling_time")) {
    ga   <- growth_advantage(fit, type = type)
    gone <- ga[ga$lineage == "gone", ]
    expect_true(is.na(gone$estimate), info = type)
    expect_true(is.na(gone$lower), info = type)
    expect_true(is.na(gone$upper), info = type)
  }
  # The other rows are computed as before
  dt <- growth_advantage(fit, type = "doubling_time")
  expect_equal(unname(dt$estimate[dt$lineage == "up"]), 35 * log(2))
  expect_equal(unname(dt$estimate[dt$lineage == "ref"]), Inf)
})

test_that("a missing standard error gives NA doubling time bounds", {
  fit <- fake_growth_fit(delta = c(up = 0.2, down = -0.1, flat = 0),
                         se = c(0.05, 0.05, 0.05))
  # Drop the variance entries of the growth rates
  keep <- !grepl("^delta_", colnames(fit$vcov_matrix))
  fit$vcov_matrix <- fit$vcov_matrix[keep, keep]

  dt <- growth_advantage(fit, type = "doubling_time")
  est <- stats::setNames(dt$estimate, dt$lineage)
  expect_equal(unname(est[c("up", "down", "flat")]),
               c(35 * log(2), -70 * log(2), Inf))
  non_pivot <- dt[dt$lineage != "ref", ]
  expect_true(all(is.na(non_pivot$lower[non_pivot$lineage != "flat"])))
  expect_true(all(is.na(non_pivot$upper[non_pivot$lineage != "flat"])))
  expect_true(is.na(non_pivot$lower[non_pivot$lineage == "flat"]))
})
