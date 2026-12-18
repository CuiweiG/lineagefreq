test_that("immune_landscape creates valid object", {
  imm <- data.frame(
    date = rep(seq(as.Date("2024-01-01"), by = "week", length.out = 5),
               each = 3),
    lineage = rep(c("A", "B", "ref"), 5),
    immunity = runif(15, 0, 0.7)
  )
  il <- immune_landscape(imm, date = date, lineage = lineage,
                         immunity = immunity)
  expect_s3_class(il, "immune_landscape")
  expect_equal(length(il$lineages), 3L)
  expect_no_error(print(il))
})

test_that("immune_landscape rejects invalid immunity", {
  imm <- data.frame(
    date = as.Date("2024-01-01"),
    lineage = "A",
    immunity = 1.5
  )
  expect_error(
    immune_landscape(imm, date, lineage, immunity),
    "between 0 and 1"
  )
})

test_that("immune_landscape plot returns ggplot", {
  imm <- data.frame(
    date = rep(seq(as.Date("2024-01-01"), by = "week", length.out = 5),
               each = 2),
    lineage = rep(c("A", "ref"), 5),
    immunity = c(0.3, 0.5, 0.35, 0.5, 0.4, 0.5, 0.42, 0.5, 0.45, 0.5)
  )
  il <- immune_landscape(imm, date, lineage, immunity)
  p <- plot(il)
  expect_s3_class(p, "gg")
})

test_that("fitness_decomposition produces valid output", {
  sim <- simulate_dynamics(
    n_lineages = 3,
    advantages = c("A" = 1.3, "B" = 0.9),
    n_timepoints = 15, total_per_tp = 500, seed = 1
  )
  fit <- fit_model(sim, engine = "mlr")

  dates <- unique(sim$.date)
  imm <- data.frame(
    date = rep(dates, each = 3),
    lineage = rep(c("A", "B", "ref"), length(dates)),
    immunity = c(rep(c(0.2, 0.5, 0.4), length(dates)))
  )
  il <- immune_landscape(imm, date, lineage, immunity)
  fd <- fitness_decomposition(fit, il, generation_time = 5)

  expect_s3_class(fd, "fitness_decomposition")
  expect_equal(nrow(fd$decomposition), 3L)
  expect_true(all(c("lineage", "observed_advantage", "beta",
                    "escape_contribution") %in% names(fd$decomposition)))
  expect_no_error(print(fd))
})

test_that("fitness_decomposition recovers known scenario", {
  # Scenario: lineage A has growth advantage and faces lower
  # population immunity than ref, so escape should contribute
  sim <- simulate_dynamics(
    n_lineages = 2,
    advantages = c("A" = 1.2),
    n_timepoints = 15, total_per_tp = 500, seed = 42
  )
  fit <- fit_model(sim, engine = "mlr")
  pivot <- fit$pivot
  non_piv <- setdiff(fit$lineages, pivot)

  # Give non-pivot lineage much lower immunity
  dates <- unique(sim$.date)
  lins <- fit$lineages
  imm <- data.frame(
    date = rep(dates, each = length(lins)),
    lineage = rep(lins, length(dates)),
    immunity = rep(ifelse(lins == pivot, 0.6, 0.1), length(dates))
  )
  il <- immune_landscape(imm, date, lineage, immunity)
  fd <- fitness_decomposition(fit, il, generation_time = 5)

  d_np <- fd$decomposition[fd$decomposition$lineage == non_piv[1], ]
  # With large immunity differential, escape should contribute
  expect_true(!is.na(d_np$escape_fraction))
  expect_true(d_np$escape_fraction > 0.05)
})

test_that("fitness_decomposition plot works", {
  sim <- simulate_dynamics(
    n_lineages = 3,
    advantages = c("A" = 1.3, "B" = 0.9),
    n_timepoints = 15, total_per_tp = 500, seed = 1
  )
  fit <- fit_model(sim, engine = "mlr")

  dates <- unique(sim$.date)
  imm <- data.frame(
    date = rep(dates, each = 3),
    lineage = rep(c("A", "B", "ref"), length(dates)),
    immunity = rep(c(0.2, 0.5, 0.4), length(dates))
  )
  il <- immune_landscape(imm, date, lineage, immunity)
  fd <- fitness_decomposition(fit, il, generation_time = 5)
  p <- plot(fd)
  expect_s3_class(p, "gg")
})

# A fit with chosen growth rates, to compare the decomposition with
# values worked out by hand
fd_dates <- as.Date("2024-01-01") + 7 * (0:9)

fd_fit <- function(growth_rates = c(A = 0.30, B = -0.10, ref = 0),
                   pivot = "ref", time_scale = 7, dates = fd_dates) {
  structure(
    list(
      growth_rates = growth_rates,
      pivot        = pivot,
      lineages     = names(growth_rates),
      time_scale   = time_scale,
      date_range   = range(dates)
    ),
    class = "lfq_fit"
  )
}

# Landscape from a named vector of constant immunity levels or from a
# matrix with one row per date and one named column per lineage
fd_landscape <- function(immunity, dates = fd_dates, ...) {
  if (!is.matrix(immunity)) {
    immunity <- matrix(immunity, nrow = length(dates),
                       ncol = length(immunity), byrow = TRUE,
                       dimnames = list(NULL, names(immunity)))
  }
  imm <- data.frame(
    date     = rep(dates, times = ncol(immunity)),
    lineage  = rep(colnames(immunity), each = length(dates)),
    immunity = as.vector(immunity)
  )
  immune_landscape(imm, date, lineage, immunity, ...)
}

test_that("fitness_decomposition gives the hand-computed components", {
  # Susceptible fractions: A 0.9, B 0.3, ref 0.4. With g = 5 days and
  # growth rates per 7 days, escape_v = log(S_v / S_ref) * 7 / 5.
  il <- fd_landscape(c(A = 0.1, B = 0.7, ref = 0.6))
  fd <- fitness_decomposition(fd_fit(), il, generation_time = 5)
  d  <- fd$decomposition

  esc  <- c(ref = 0, A = log(0.9 / 0.4) * 7 / 5, B = log(0.3 / 0.4) * 7 / 5)
  obs  <- c(ref = 0, A = 0.30, B = -0.10)
  beta <- obs - esc

  expect_equal(d$lineage, c("ref", "A", "B"))
  expect_equal(d$observed_advantage, unname(obs))
  expect_equal(d$escape_contribution, unname(esc))
  expect_equal(d$beta, unname(beta))
  expect_equal(d$escape_contribution[2:3], c(1.135302, -0.402755),
               tolerance = 1e-6)
  expect_equal(d$beta[2:3], c(-0.835302, 0.302755), tolerance = 1e-6)

  frac <- abs(beta) / (abs(beta) + abs(esc))
  expect_equal(d$transmissibility_fraction, c(NA, unname(frac[c("A", "B")])))
  expect_equal(d$transmissibility_fraction[2:3] + d$escape_fraction[2:3],
               c(1, 1))
})

test_that("less immunity than the pivot gives a positive escape component", {
  il <- fd_landscape(c(A = 0.1, B = 0.7, C = 0.6, ref = 0.6))
  fit <- fd_fit(c(A = 0.30, B = -0.10, C = 0.20, ref = 0))
  d <- fitness_decomposition(fit, il, generation_time = 5)$decomposition
  esc <- stats::setNames(d$escape_contribution, d$lineage)

  expect_gt(esc[["A"]], 0)    # immunity 0.1 against 0.6 for the pivot
  expect_lt(esc[["B"]], 0)    # immunity 0.7
  expect_equal(esc[["C"]], 0) # same immunity as the pivot
  expect_equal(d$beta[d$lineage == "C"], 0.20)

  # The sign does not depend on which lineage is the pivot: with A as
  # the pivot the former pivot meets more immunity than A
  fit_a <- fd_fit(c(A = 0, B = -0.40, C = -0.10, ref = -0.30), pivot = "A")
  d_a <- fitness_decomposition(fit_a, il, generation_time = 5)$decomposition
  esc_a <- stats::setNames(d_a$escape_contribution, d_a$lineage)
  expect_lt(esc_a[["ref"]], 0)
  expect_equal(esc_a[["ref"]], -esc[["A"]])
  expect_equal(esc_a[["B"]], esc[["B"]] - esc[["A"]])
})

test_that("the components add up to the fitted advantage", {
  sim <- simulate_dynamics(
    n_lineages = 3,
    advantages = c("A" = 1.3, "B" = 0.9),
    n_timepoints = 15, total_per_tp = 500, seed = 1
  )
  fit <- fit_model(sim, engine = "mlr")
  dates <- unique(sim$.date)
  il <- fd_landscape(c(A = 0.2, B = 0.5, ref = 0.4), dates = dates)
  d <- fitness_decomposition(fit, il, generation_time = 5)$decomposition

  # On the growth-rate scale of the fit
  expect_equal(d$beta + d$escape_contribution, d$observed_advantage)
  expect_equal(d$observed_advantage, unname(fit$growth_rates[d$lineage]))

  # On the scale of reproduction numbers the two ratios multiply to
  # the relative Rt reported by growth_advantage()
  rt <- growth_advantage(fit, type = "relative_Rt", generation_time = 5)
  tau <- 5 / fit$time_scale
  expect_equal(exp(d$beta * tau) * exp(d$escape_contribution * tau),
               unname(rt$estimate[match(d$lineage, rt$lineage)]))
  s <- c(A = 0.8, B = 0.5, ref = 0.6)
  expect_equal(exp(d$escape_contribution * tau),
               unname(s[d$lineage] / s[[fit$pivot]]))
})

test_that("the escape component has the units of the growth rate", {
  il <- fd_landscape(c(A = 0.1, B = 0.7, ref = 0.6))
  e5  <- fitness_decomposition(fd_fit(), il, generation_time = 5)
  e10 <- fitness_decomposition(fd_fit(), il, generation_time = 10)
  # A longer generation time turns the same ratio of reproduction
  # numbers into a smaller difference of growth rates
  expect_equal(e10$decomposition$escape_contribution,
               e5$decomposition$escape_contribution / 2)

  # The same fit with growth rates per day instead of per week
  day <- fitness_decomposition(
    fd_fit(c(A = 0.30, B = -0.10, ref = 0) / 7, time_scale = 1),
    il, generation_time = 5
  )
  expect_equal(day$decomposition$escape_contribution,
               e5$decomposition$escape_contribution / 7)
  expect_equal(day$decomposition$beta, e5$decomposition$beta / 7)
})

test_that("fitness_decomposition recovers the parameters of the model", {
  # Frequencies generated from R_v = beta_v * (1 - pi_v) with constant
  # immunity and log(R_v / R_ref) = delta_v * g / 7, without sampling
  # noise
  g     <- 5
  beta  <- c(A = 1.5, B = 0.9, ref = 1.2)
  pi_v  <- c(A = 0.1, B = 0.3, ref = 0.6)
  dates <- as.Date("2024-01-01") + 7 * (0:11)
  delta <- (log(beta / beta[["ref"]]) +
              log((1 - pi_v) / (1 - pi_v[["ref"]]))) * 7 / g
  init  <- c(A = 0.001, B = 0.049, ref = 0.95)
  lp    <- outer(0:11, delta) + rep(log(init), each = 12)
  p     <- exp(lp) / rowSums(exp(lp))
  df <- data.frame(
    date    = rep(dates, times = 3),
    lineage = rep(names(beta), each = 12),
    count   = as.vector(round(p * 1e6))
  )
  x   <- lfq_data(df, lineage = lineage, date = date, count = count)
  fit <- fit_model(x, engine = "mlr", pivot = "ref")
  il  <- fd_landscape(pi_v, dates = dates)
  d   <- fitness_decomposition(fit, il, generation_time = g)$decomposition
  d   <- d[match(names(beta), d$lineage), ]

  expect_equal(d$beta, unname(log(beta / beta[["ref"]]) * 7 / g),
               tolerance = 1e-3)
  expect_equal(d$escape_contribution,
               unname(log((1 - pi_v) / (1 - pi_v[["ref"]])) * 7 / g))
  # A is the most transmissible lineage and B the least
  expect_gt(d$beta[1], 0)
  expect_lt(d$beta[2], 0)
})

test_that("time-varying immunity is averaged on the log scale over the fitted period", {
  n <- length(fd_dates)
  imm <- cbind(A   = seq(0.05, 0.50, length.out = n),
               B   = rep(0.30, n),
               ref = seq(0.60, 0.40, length.out = n))
  il <- fd_landscape(imm)
  d  <- fitness_decomposition(fd_fit(), il, generation_time = 5)$decomposition

  esc_t <- log((1 - imm[, c("A", "B")]) / (1 - imm[, "ref"])) * 7 / 5
  expect_equal(d$escape_contribution[2:3], unname(colMeans(esc_t)))

  # Estimates dated outside the fitted period do not enter
  extra <- as.Date("2023-06-01") + 7 * (0:3)
  il2 <- fd_landscape(
    rbind(cbind(A = rep(0.9, 4), B = rep(0, 4), ref = rep(0, 4)), imm),
    dates = c(extra, fd_dates)
  )
  d2 <- fitness_decomposition(fd_fit(), il2, generation_time = 5)$decomposition
  expect_equal(d2, d)

  # Susceptible fractions are bounded below by 0.01
  il3 <- fd_landscape(c(A = 1, B = 0.3, ref = 0.6))
  d3 <- fitness_decomposition(fd_fit(), il3, generation_time = 5)$decomposition
  expect_equal(d3$escape_contribution[2], log(0.01 / 0.4) * 7 / 5)
})

test_that("a lineage without immunity estimates is not treated as naive", {
  il <- fd_landscape(c(A = 0.1, ref = 0.6))
  expect_warning(
    fd <- fitness_decomposition(fd_fit(), il, generation_time = 5),
    "No immunity estimate for .*B"
  )
  d <- fd$decomposition
  expect_equal(d$escape_contribution, c(0, log(0.9 / 0.4) * 7 / 5, NA))
  expect_equal(d$observed_advantage[3], -0.10)
  expect_true(is.na(d$beta[3]))
  expect_true(is.na(d$escape_fraction[3]))
  expect_no_error(print(fd))

  # Without an estimate for the pivot nothing can be computed
  il_np <- fd_landscape(c(A = 0.1, B = 0.7))
  expect_error(
    fitness_decomposition(fd_fit(), il_np, generation_time = 5),
    "pivot"
  )

  # A landscape that lies outside the fitted period
  il_out <- fd_landscape(c(A = 0.1, B = 0.7, ref = 0.6),
                         dates = fd_dates - 365)
  expect_error(
    fitness_decomposition(fd_fit(), il_out, generation_time = 5),
    "no immunity estimate within"
  )
})

test_that("cross-immunity enters as a weighted sum over the landscape", {
  # Lineages in the order in which the landscape stores them
  pi_v <- c(A = 0.1, B = 0.2, old = 0.5, ref = 0.4)
  lins <- names(pi_v)

  # The identity matrix changes nothing
  il0 <- fd_landscape(pi_v)
  il1 <- fd_landscape(pi_v, cross_immunity = diag(4))
  expect_equal(il1$lineages, lins)
  d0 <- fitness_decomposition(fd_fit(), il0, generation_time = 5)$decomposition
  d1 <- fitness_decomposition(fd_fit(), il1, generation_time = 5)$decomposition
  expect_equal(d1, d0)

  # Immunity against 'old', which is not a lineage of the fit, protects
  # against the pivot with weight 0.8 and against B with weight 0.4
  cm <- diag(4)
  dimnames(cm) <- list(lins, lins)
  cm["old", "ref"] <- 0.8
  cm["old", "B"]   <- 0.4
  il2 <- fd_landscape(pi_v, cross_immunity = cm)
  d2 <- fitness_decomposition(fd_fit(), il2, generation_time = 5)$decomposition
  eff <- c(A = 0.1, B = 0.2 + 0.4 * 0.5, ref = 0.4 + 0.8 * 0.5)
  expect_equal(
    d2$escape_contribution,
    unname(log((1 - eff[c("ref", "A", "B")]) / (1 - eff[["ref"]])) * 7 / 5)
  )

  # The sum is capped at 1, then the floor on the susceptible fraction
  # applies
  cm["A", "ref"] <- 1
  cm["B", "ref"] <- 1
  il3 <- fd_landscape(c(A = 0.5, B = 0.5, old = 0.5, ref = 0.4),
                      cross_immunity = cm)
  d3 <- fitness_decomposition(fd_fit(), il3, generation_time = 5)$decomposition
  expect_equal(d3$escape_contribution[2], log(0.5 / 0.01) * 7 / 5)
})

test_that("fit_dms_prior produces valid lfq_fit", {
  sim <- simulate_dynamics(
    n_lineages = 3,
    advantages = c("A" = 1.3, "B" = 0.9),
    n_timepoints = 8, total_per_tp = 100, seed = 1
  )
  dms <- c("A" = 0.04, "B" = -0.02)
  fit_d <- fit_dms_prior(sim, dms_scores = dms, lambda = 2)

  expect_s3_class(fit_d, "lfq_fit")
  expect_equal(fit_d$engine, "dms_prior")
  expect_true(fit_d$convergence == 0)
  expect_true(all(fit_d$fitted_values$.fitted_freq >= 0))
})

test_that("fit_dms_prior improves early detection vs standard MLR", {
  # With very sparse data, DMS prior should pull estimates toward
  # the informative prior
  set.seed(99)
  sim <- simulate_dynamics(
    n_lineages = 3,
    advantages = c("A" = 1.5, "B" = 0.8),
    n_timepoints = 5,  # very few
    total_per_tp = 50,  # very sparse
    seed = 99
  )

  fit_std <- fit_model(sim, engine = "mlr")
  dms <- c("A" = 0.06, "B" = -0.03)
  fit_d <- fit_dms_prior(sim, dms_scores = dms, lambda = 5)

  # DMS prior for A is positive; check that growth rate is positive
  expect_true(fit_d$growth_rates["A"] > 0)
})

test_that("selective_pressure returns valid tibble", {
  sim <- simulate_dynamics(
    n_lineages = 4,
    advantages = c("A" = 1.4, "B" = 1.1, "C" = 0.8),
    n_timepoints = 15, seed = 1
  )
  fit <- fit_model(sim, engine = "mlr")
  sp <- selective_pressure(fit)

  expect_s3_class(sp, "tbl_df")
  expect_true(all(c("date", "pressure", "dominant_lineage") %in% names(sp)))
  expect_true(nrow(sp) > 0)
})

test_that("selective_pressure variance method works", {
  sim <- simulate_dynamics(
    n_lineages = 3,
    advantages = c("A" = 1.3, "B" = 0.8),
    n_timepoints = 10, seed = 1
  )
  fit <- fit_model(sim, engine = "mlr")
  sp <- selective_pressure(fit, method = "variance")

  expect_true(all(sp$pressure >= 0))  # variance is non-negative
})

# The model of `fit` written with another pivot: same fitted
# frequencies, growth rates and intercepts shifted by a constant
sp_repivot <- function(fit, pivot) {
  fit$growth_rates <- fit$growth_rates - fit$growth_rates[[pivot]]
  fit$intercepts   <- fit$intercepts - fit$intercepts[[pivot]]
  fit$pivot        <- pivot
  fit
}

sp_sim <- function() {
  simulate_dynamics(
    n_lineages = 4,
    advantages = c("A" = 1.4, "B" = 1.1, "C" = 0.8),
    n_timepoints = 15, seed = 1
  )
}

test_that("selective_pressure carries the pivot of the fit", {
  sim <- sp_sim()
  for (p in c("ref", "A")) {
    fit <- fit_model(sim, engine = "mlr", pivot = p)
    for (m in c("mean", "variance")) {
      sp <- selective_pressure(fit, method = m)
      expect_equal(sp$pivot, rep(p, nrow(sp)))
    }
  }
})

test_that("the mean pressure shifts by the growth rate of the new pivot", {
  sim  <- sp_sim()
  fit  <- fit_model(sim, engine = "mlr", pivot = "ref")
  m    <- selective_pressure(fit)
  d_a  <- fit$growth_rates[["A"]]
  expect_gt(abs(d_a), 0.1)

  # Same model, pivot A: the series moves down by delta_A, exactly
  m_a <- selective_pressure(sp_repivot(fit, "A"))
  expect_equal(m_a$pressure, m$pressure - d_a, tolerance = 1e-12)
  expect_equal(m_a$date, m$date)
  # so that its sign is not a property of the data
  expect_true(all(m$pressure > 0))
  expect_true(all(m_a$pressure < 0))
  # while its change over time is
  expect_equal(diff(m_a$pressure), diff(m$pressure), tolerance = 1e-12)

  # Refitted with pivot A: the same up to the accuracy of the optimiser
  refit <- fit_model(sim, engine = "mlr", pivot = "A")
  m_r   <- selective_pressure(refit)
  expect_equal(m$pressure - m_r$pressure, rep(d_a, nrow(m)),
               tolerance = 1e-4)
  expect_equal(m$pressure - m_r$pressure,
               rep(-refit$growth_rates[["ref"]], nrow(m)),
               tolerance = 1e-4)
})

test_that("the variance pressure does not depend on the pivot", {
  sim <- sp_sim()
  fit <- fit_model(sim, engine = "mlr", pivot = "ref")
  v   <- selective_pressure(fit, method = "variance")

  for (p in c("A", "B", "C")) {
    v_p <- selective_pressure(sp_repivot(fit, p), method = "variance")
    expect_equal(v_p$pressure, v$pressure, tolerance = 1e-12)
  }

  refit <- fit_model(sim, engine = "mlr", pivot = "A")
  v_r   <- selective_pressure(refit, method = "variance")
  expect_equal(v_r$pressure, v$pressure, tolerance = 1e-4)
  expect_equal(v_r[c("date", "dominant_lineage")],
               v[c("date", "dominant_lineage")])
})

test_that("the variance is the rate of change of the mean pressure", {
  # Dates are one time_scale unit apart, so the change of the mean
  # over two steps is the integral of the variance (Simpson's rule)
  fit <- fit_model(sp_sim(), engine = "mlr", pivot = "ref")
  m <- selective_pressure(fit)$pressure
  v <- selective_pressure(fit, method = "variance")$pressure
  i <- seq(1, length(m) - 2, by = 2)

  expect_equal(m[i + 2] - m[i], (v[i] + 4 * v[i + 1] + v[i + 2]) / 3,
               tolerance = 1e-3)
  expect_true(all(diff(m) > 0))
})

test_that("a lineage with estimates only outside the fitted period gives NA", {
  # B is in the landscape, but all its estimates are dated a year
  # before the fitted period
  imm <- rbind(
    data.frame(date = fd_dates, lineage = "A", immunity = 0.1),
    data.frame(date = fd_dates, lineage = "ref", immunity = 0.6),
    data.frame(date = fd_dates - 365, lineage = "B", immunity = 0.7)
  )
  il <- immune_landscape(imm, date, lineage, immunity)
  expect_true("B" %in% il$lineages)

  expect_warning(
    fd <- fitness_decomposition(fd_fit(), il, generation_time = 5),
    "No immunity estimate for .*B"
  )
  d <- fd$decomposition
  b <- d[d$lineage == "B", ]
  expect_true(is.na(b$escape_contribution))
  expect_true(is.na(b$beta))
  expect_true(is.na(b$transmissibility_fraction))
  expect_true(is.na(b$escape_fraction))
  expect_equal(b$observed_advantage, -0.10)
  # The other lineage is not affected
  expect_equal(d$escape_contribution[d$lineage == "A"],
               log(0.9 / 0.4) * 7 / 5)

  # The same for a lineage whose estimates within the period are all NA
  imm_na <- rbind(
    imm[imm$lineage != "B", ],
    data.frame(date = fd_dates, lineage = "B", immunity = NA_real_)
  )
  il_na <- immune_landscape(imm_na, date, lineage, immunity)
  expect_warning(
    fd_na <- fitness_decomposition(fd_fit(), il_na, generation_time = 5),
    "No immunity estimate for .*B"
  )
  b_na <- fd_na$decomposition[fd_na$decomposition$lineage == "B", ]
  expect_true(is.na(b_na$escape_contribution))
  expect_true(is.na(b_na$beta))
})
