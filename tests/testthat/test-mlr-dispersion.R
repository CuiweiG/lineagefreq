# Quasi-likelihood correction of the MLR engine (ci_method = "quasi").

sim_counts <- function(seed, n_lineages = 3,
                       advantages = c(A = 1.2, B = 0.9),
                       n_timepoints = 12, total = 400,
                       overdispersion = NULL) {
  simulate_dynamics(
    n_lineages = n_lineages, advantages = advantages,
    n_timepoints = n_timepoints, total_per_tp = total,
    start_date = as.Date("2024-01-01"),
    overdispersion = overdispersion, seed = seed
  )
}

# glm() stops at a relative change of 1e-8 in the deviance by default,
# which leaves its estimates a few 1e-6 from the maximum.
tight <- stats::glm.control(epsilon = 1e-14, maxit = 100)

test_that("ci_method is checked", {
  sim <- sim_counts(1)
  expect_error(fit_model(sim, ci_method = "profile"), "ci_method")
  expect_error(fit_model(sim, ci_method = c("wald", "quasi")),
               "ci_method")
  expect_identical(fit_model(sim)$ci_method, "wald")
  expect_identical(fit_model(sim, ci_method = "quasi")$ci_method,
                   "quasi")
})

test_that("the dispersion is the Pearson statistic over its df", {
  sim <- sim_counts(3, overdispersion = 0.01)
  fit <- fit_model(sim, pivot = "ref", ci_method = "quasi")

  # Recomputed from the data and the fitted frequencies alone.
  aug <- as.data.frame(augment(fit))
  dat <- as.data.frame(sim)[, c(".date", ".lineage", ".count")]
  aug <- merge(aug, dat, by = c(".date", ".lineage"))
  n_t <- tapply(aug$.count, aug$.date, sum)[as.character(aug$.date)]
  expected <- as.numeric(n_t) * aug$.fitted_freq
  pearson  <- sum((aug$.count - expected)^2 / expected)
  df_res   <- (12 - 2) * (3 - 1)

  expect_identical(fit$df_residual, as.integer(df_res))
  expect_equal(fit$dispersion, pearson / df_res, tolerance = 1e-10)
  expect_gt(fit$dispersion, 1)
  expect_equal(fit$vcov_scale, fit$dispersion)
})

test_that("'quasi' scales the covariance and changes nothing else", {
  sim   <- sim_counts(3, overdispersion = 0.01)
  wald  <- fit_model(sim, pivot = "ref")
  quasi <- fit_model(sim, pivot = "ref", ci_method = "quasi")

  expect_identical(quasi$growth_rates, wald$growth_rates)
  expect_identical(quasi$intercepts, wald$intercepts)
  expect_identical(quasi$fitted_values, wald$fitted_values)
  expect_identical(quasi$loglik, wald$loglik)
  expect_identical(quasi$aic, wald$aic)
  expect_identical(quasi$bic, wald$bic)

  # The dispersion is reported by both and applied by one.
  expect_identical(wald$dispersion, quasi$dispersion)
  expect_identical(wald$vcov_scale, 1)
  expect_equal(quasi$vcov_matrix, wald$vcov_matrix * quasi$dispersion,
               tolerance = 1e-12)

  # Intervals from the covariance widen by the square root.
  ga_w <- growth_advantage(wald)
  ga_q <- growth_advantage(quasi)
  keep <- ga_w$lineage != "ref"
  expect_equal(ga_q$estimate, ga_w$estimate)
  expect_equal(
    (ga_q$upper - ga_q$lower)[keep],
    (ga_w$upper - ga_w$lower)[keep] * sqrt(quasi$dispersion),
    tolerance = 1e-10
  )
  expect_equal(tidy(quasi)$std.error,
               tidy(wald)$std.error * sqrt(quasi$dispersion),
               tolerance = 1e-10)

  gl <- glance(quasi)
  expect_identical(gl$ci_method, "quasi")
  expect_equal(gl$dispersion, quasi$dispersion)
  expect_identical(gl$df.residual, 20L)
  expect_equal(gl$vcov_scale, quasi$dispersion)
  expect_identical(glance(wald)$vcov_scale, 1)
  expect_output(summary(quasi), "Dispersion: +[0-9.]+ \\(Pearson, 20")
  expect_output(summary(quasi), "covariance multiplied by")
  expect_output(summary(wald), "covariance not scaled")
})

test_that("two lineages: quasi equals glm(family = quasibinomial)", {
  # An overdispersed series, where the correction applies.
  sim <- sim_counts(5, n_lineages = 2, advantages = c(A = 1.25),
                    n_timepoints = 14, total = 300,
                    overdispersion = 0.01)
  fit <- fit_model(sim, pivot = "ref", ci_method = "quasi")
  y   <- fit$.count_mat
  t   <- fit$.t_vec
  g   <- stats::glm(cbind(y[, "A"], y[, "ref"]) ~ t,
                    family = stats::quasibinomial(),
                    control = tight)
  expect_gt(fit$dispersion, 1)
  expect_equal(fit$dispersion, summary(g)$dispersion,
               tolerance = 1e-7)
  expect_identical(fit$df_residual, g$df.residual)
  expect_equal(unname(c(fit$intercepts["A"], fit$growth_rates["A"])),
               unname(stats::coef(g)), tolerance = 1e-7)
  expect_equal(unname(fit$vcov_matrix), unname(stats::vcov(g)),
               tolerance = 1e-6)
  expect_equal(
    unname(sqrt(diag(fit$vcov_matrix))),
    unname(summary(g)$coefficients[, "Std. Error"]),
    tolerance = 1e-6
  )
})

test_that("a dispersion below 1 is reported and not applied", {
  # A multinomial series whose estimate is below 1: glm would narrow
  # the intervals, the engine keeps the Wald covariance.
  sim <- sim_counts(3, n_lineages = 2, advantages = c(A = 1.25),
                    n_timepoints = 14, total = 300)
  fit <- fit_model(sim, pivot = "ref", ci_method = "quasi")
  y   <- fit$.count_mat
  t   <- fit$.t_vec
  gq  <- stats::glm(cbind(y[, "A"], y[, "ref"]) ~ t,
                    family = stats::quasibinomial(),
                    control = tight)
  gb  <- stats::glm(cbind(y[, "A"], y[, "ref"]) ~ t,
                    family = stats::binomial(),
                    control = tight)
  expect_lt(fit$dispersion, 1)
  expect_equal(fit$dispersion, summary(gq)$dispersion,
               tolerance = 1e-7)
  expect_identical(fit$vcov_scale, 1)
  expect_equal(unname(fit$vcov_matrix), unname(stats::vcov(gb)),
               tolerance = 1e-6)
  expect_identical(
    fit$vcov_matrix,
    fit_model(sim, pivot = "ref")$vcov_matrix
  )
})

test_that("no residual degrees of freedom: warning, no scaling", {
  sim <- sim_counts(3, n_timepoints = 2)
  expect_warning(
    fit <- fit_model(sim, pivot = "ref", ci_method = "quasi"),
    "residual degrees of freedom"
  )
  expect_true(is.na(fit$dispersion))
  expect_identical(fit$df_residual, 0L)
  expect_identical(fit$vcov_scale, 1)
  wald <- fit_model(sim, pivot = "ref")
  expect_identical(fit$vcov_matrix, wald$vcov_matrix)
  expect_true(is.na(glance(wald)$dispersion))
})

test_that("small expected counts give a warning with 'quasi' only", {
  x <- lfq_data(sarscov2_us_2022, date = date, lineage = variant,
                count = count)
  expect_no_warning(wald <- fit_model(x))
  expect_warning(
    quasi <- fit_model(x, ci_method = "quasi"),
    "expected counts? below 1"
  )
  expect_identical(quasi$dispersion, wald$dispersion)
  expect_identical(quasi$df_residual, as.integer((40 - 2) * (5 - 1)))
})

test_that("the piantham engine passes ci_method on", {
  sim <- sim_counts(3, overdispersion = 0.01)
  fit <- fit_model(sim, engine = "piantham", pivot = "ref",
                   generation_time = 5, ci_method = "quasi")
  mlr <- fit_model(sim, pivot = "ref", ci_method = "quasi")
  expect_identical(fit$vcov_matrix, mlr$vcov_matrix)
  expect_identical(fit$dispersion, mlr$dispersion)
  expect_gt(fit$vcov_scale, 1)
})

test_that("dispersion and coverage under Dirichlet-multinomial counts", {
  # simulate_dynamics() draws the frequencies of a date from a
  # Dirichlet distribution with concentration a = 1 / overdispersion,
  # so the counts have (n + a) / (1 + a) times the multinomial
  # variance: about 4.01 for n = 400 and a = 1 / 0.0076.
  n       <- 400
  od      <- 0.0076
  phi     <- (n + 1 / od) / (1 + 1 / od)
  truth   <- log(c(A = 1.2, B = 0.9))
  n_rep   <- 150
  z       <- stats::qnorm(0.975)
  phi_hat <- numeric(n_rep)
  cover_q <- cover_w <- matrix(NA, n_rep, 2)

  withr::local_seed(20261218)
  for (r in seq_len(n_rep)) {
    sim <- sim_counts(NULL, total = n, overdispersion = od)
    fit <- .engine_mlr(sim, pivot = "ref", ci_method = "quasi")
    phi_hat[r] <- fit$dispersion
    err  <- abs(fit$growth_rates[names(truth)] - truth)
    se_q <- sqrt(diag(fit$vcov_matrix))[paste0("delta_", names(truth))]
    cover_q[r, ] <- err <= z * se_q
    cover_w[r, ] <- err <= z * se_q / sqrt(fit$vcov_scale)
  }

  # Mean of 150 estimates, each with 20 residual degrees of freedom:
  # its standard error is about 3% of phi.
  expect_equal(mean(phi_hat), phi, tolerance = 0.10)

  # 300 intervals at the 95% level. The quasi intervals are close to
  # nominal; the Wald intervals, half as wide, are far below it.
  expect_gt(mean(cover_q), 0.90)
  expect_lt(mean(cover_q), 0.99)
  expect_lt(mean(cover_w), 0.80)
})

test_that("the dispersion is near 1 for multinomial counts", {
  n_rep   <- 60
  phi_hat <- numeric(n_rep)
  withr::local_seed(20261219)
  for (r in seq_len(n_rep)) {
    fit <- .engine_mlr(sim_counts(NULL), pivot = "ref")
    phi_hat[r] <- fit$dispersion
  }
  # Standard error of the mean about 0.04.
  expect_equal(mean(phi_hat), 1, tolerance = 0.12)
})

test_that("a lineage without sequences adds no degrees of freedom", {
  sim  <- sim_counts(3, overdispersion = 0.01)
  base <- as.data.frame(sim)[, c(".date", ".lineage", ".count")]
  zero <- data.frame(.date = sort(unique(base$.date)), .lineage = "Z",
                     .count = 0L)
  with_zero <- lfq_data(rbind(base, zero), lineage = .lineage,
                        date = .date, count = .count)

  fit <- fit_model(sim, pivot = "ref", ci_method = "quasi")
  # The likelihood has no maximum in the parameters of Z; its tiny
  # expected counts give the warning about small expected counts.
  fit_zero <- suppressWarnings(
    fit_model(with_zero, pivot = "ref", ci_method = "quasi")
  )

  # T = 12 time points, K = 4 lineages, one of them without sequences
  expect_identical(fit_zero$df_residual, as.integer((12 - 2) * (4 - 2)))
  expect_identical(fit_zero$df_residual, fit$df_residual)
  # The fit with Z is the BFGS result, whose parameters are about
  # 1e-5 from the maximum, and the cells of Z add their expected
  # counts, so the two estimates agree to five digits, not more.
  # Counting Z would halve the estimate.
  expect_equal(fit_zero$dispersion, fit$dispersion, tolerance = 1e-4)
  expect_equal(fit_zero$vcov_scale, fit$vcov_scale, tolerance = 1e-4)
})
