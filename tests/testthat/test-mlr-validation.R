# Numerical validation of the MLR engine against nnet::multinom(),
# which fits the same multinomial logit model by maximum likelihood.

# Reference fit on the counts and the time variable of an lfq_fit.
# The pivot is the first column, which nnet uses as the baseline, and
# the time is in the unit of the engine (time_scale days) unless
# time_unit says otherwise. nnet's default iteration limit and
# tolerances stop far from the maximum, so they are raised.
reference_fit <- function(fit, time_unit = 1) {
  lin <- c(fit$pivot, setdiff(fit$lineages, fit$pivot))
  y   <- fit$.count_mat[, lin, drop = FALSE]
  t   <- fit$.t_vec * time_unit
  ref <- nnet::multinom(y ~ t, Hess = TRUE, trace = FALSE,
                        maxit = 5000, reltol = 1e-14, abstol = 1e-12)
  others <- lin[-1L]
  est    <- matrix(stats::coef(ref), nrow = length(others),
                   dimnames = list(others, c("alpha", "delta")))
  se     <- sqrt(diag(stats::vcov(ref)))
  if (length(others) == 1L) {
    # Two categories: one intercept and one slope, in this order.
    names(se) <- paste0(others, ":", c("(Intercept)", "t"))
  }
  list(
    lineages  = lin,
    alpha     = est[, "alpha"],
    delta     = est[, "delta"],
    se_alpha  = unname(se[paste0(others, ":(Intercept)")]),
    se_delta  = unname(se[paste0(others, ":t")]),
    fitted    = matrix(stats::fitted(ref), nrow = nrow(y)),
    loglik    = -ref$deviance / 2,
    converged = ref$convergence == 0
  )
}

fitted_matrix <- function(fit, lin) {
  fv  <- fit$fitted_values
  out <- tapply(fv$.fitted_freq,
                list(as.character(fv$.date), fv$.lineage), sum)
  unname(out[, lin, drop = FALSE])
}

# Tolerances: absolute 1e-6 for coefficients and fitted frequencies,
# relative 1e-6 for standard errors, relative 1e-9 for the
# log-likelihood.
expect_matches_reference <- function(fit, ref) {
  others <- ref$lineages[-1L]
  expect_true(ref$converged)
  expect_false(anyNA(c(ref$se_alpha, ref$se_delta)))
  expect_lt(max(abs(fit$intercepts[others] - ref$alpha)), 1e-6)
  expect_lt(max(abs(fit$growth_rates[others] - ref$delta)), 1e-6)
  se <- sqrt(diag(fit$vcov_matrix))
  expect_lt(
    max(abs(se[paste0("alpha_", others)] / ref$se_alpha - 1)), 1e-6
  )
  expect_lt(
    max(abs(se[paste0("delta_", others)] / ref$se_delta - 1)), 1e-6
  )
  expect_lt(
    max(abs(fitted_matrix(fit, ref$lineages) - ref$fitted)), 1e-6
  )
  expect_lt(abs(fit$loglik / ref$loglik - 1), 1e-9)
  # The engine is at the maximum, so its log-likelihood is not below
  # that of the reference beyond rounding.
  expect_gte(fit$loglik, ref$loglik - 1e-6)
}

bundled_data <- function(name) {
  env <- new.env()
  utils::data(list = name, package = "lineagefreq", envir = env)
  d <- env[[name]]
  if (name == "sarscov2_us_2022") {
    lfq_data(d, date = date, lineage = variant, count = count)
  } else {
    lfq_data(d, date = date, lineage = lineage, count = count)
  }
}

test_that("MLR equals nnet::multinom on the bundled data", {
  skip_if_not_installed("nnet")
  for (name in c("cdc_sarscov2_jn1", "cdc_ba2_transition",
                 "sarscov2_us_2022")) {
    fit <- fit_model(bundled_data(name), engine = "mlr")
    expect_equal(fit$convergence, 0L, info = name)
    expect_true(fit$.optim$newton_converged, info = name)
    expect_matches_reference(fit, reference_fit(fit))
  }
})

test_that("MLR equals nnet::multinom for a chosen pivot", {
  skip_if_not_installed("nnet")
  x   <- bundled_data("cdc_ba2_transition")
  fit <- fit_model(x, engine = "mlr", pivot = "BA.2")
  expect_matches_reference(fit, reference_fit(fit))

  # The model does not depend on the pivot: same likelihood and
  # fitted frequencies, growth rates shifted by a constant.
  other <- fit_model(x, engine = "mlr", pivot = "BA.1")
  expect_equal(other$loglik, fit$loglik, tolerance = 1e-10)
  expect_equal(other$fitted_values$.fitted_freq,
               fit$fitted_values$.fitted_freq, tolerance = 1e-7)
  expect_equal(
    other$growth_rates - other$growth_rates[["BA.2"]],
    fit$growth_rates, tolerance = 1e-7
  )
})

test_that("MLR equals nnet::multinom on simulated counts", {
  skip_if_not_installed("nnet")
  adv <- c(A = 1.3, B = 0.85, C = 1.1)
  sim <- simulate_dynamics(
    n_lineages = 4, advantages = adv, n_timepoints = 16,
    total_per_tp = 800, start_date = as.Date("2024-01-01"),
    seed = 11
  )
  fit <- fit_model(sim, engine = "mlr", pivot = "ref")
  ref <- reference_fit(fit)
  expect_matches_reference(fit, ref)

  # The growth rate is the weekly log advantage of the simulation,
  # and the truth lies inside the 95% intervals of this data set.
  ga <- growth_advantage(fit, type = "growth_rate")
  ga <- ga[match(names(adv), ga$lineage), ]
  expect_true(all(ga$lower < log(adv) & log(adv) < ga$upper))
  expect_lt(max(abs(ga$estimate - log(adv))), 0.02)

  # Time in days in the reference: its slope per day times
  # time_scale is the engine's growth rate. The reference converges
  # less tightly on this scale, hence the wider tolerances.
  ref_days <- reference_fit(fit, time_unit = fit$time_scale)
  expect_lt(
    max(abs(ref_days$delta * fit$time_scale -
              fit$growth_rates[names(ref_days$delta)])),
    1e-5
  )
  expect_lt(
    max(abs(ref_days$alpha - fit$intercepts[names(ref_days$alpha)])),
    1e-4
  )
})

test_that("MLR with two lineages equals nnet::multinom and glm", {
  # glm() stops at a relative change of 1e-8 in the deviance by
  # default, which leaves it a few 1e-6 from the maximum.
  tight <- stats::glm.control(epsilon = 1e-14, maxit = 100)
  skip_if_not_installed("nnet")
  sim <- simulate_dynamics(
    n_lineages = 2, advantages = c(A = 1.25), n_timepoints = 14,
    total_per_tp = 300, start_date = as.Date("2024-01-01"), seed = 5
  )
  fit <- fit_model(sim, engine = "mlr", pivot = "ref")
  expect_matches_reference(fit, reference_fit(fit))

  y <- fit$.count_mat
  t <- fit$.t_vec
  g <- stats::glm(cbind(y[, "A"], y[, "ref"]) ~ t,
                  family = stats::binomial(),
                  control = tight)
  expect_equal(unname(c(fit$intercepts["A"], fit$growth_rates["A"])),
               unname(stats::coef(g)), tolerance = 1e-7)
  expect_equal(unname(fit$vcov_matrix), unname(stats::vcov(g)),
               tolerance = 1e-6)
})

test_that("the MLR score is zero at the estimate", {
  for (name in c("cdc_sarscov2_jn1", "cdc_ba2_transition")) {
    fit  <- fit_model(bundled_data(name), engine = "mlr")
    lin  <- c(fit$pivot, setdiff(fit$lineages, fit$pivot))
    y    <- fit$.count_mat[, lin, drop = FALSE]
    par  <- unname(c(fit$intercepts[lin[-1L]],
                     fit$growth_rates[lin[-1L]]))
    grad <- .mlr_gradient(par, y, fit$.t_vec)
    # The terms of the score are of the size of the counts,
    # thousands per date, so this is zero to about nine digits.
    expect_lt(max(abs(grad)), 1e-5)
  }
})

test_that("the analytic MLR derivatives match finite differences", {
  sim <- simulate_dynamics(
    n_lineages = 3, advantages = c(A = 1.2, B = 0.9),
    n_timepoints = 8, total_per_tp = 200,
    start_date = as.Date("2024-01-01"), seed = 4
  )
  fit <- fit_model(sim, engine = "mlr", pivot = "ref")
  y   <- fit$.count_mat[, c("ref", "A", "B")]
  t   <- fit$.t_vec
  par <- c(0.3, -0.2, 0.1, -0.05)
  h   <- 1e-5
  unit <- function(i) replace(numeric(length(par)), i, h)

  num_grad <- vapply(seq_along(par), function(i) {
    (.mlr_nll(par + unit(i), y, t) - .mlr_nll(par - unit(i), y, t)) /
      (2 * h)
  }, numeric(1))
  expect_equal(.mlr_gradient(par, y, t), num_grad, tolerance = 1e-6)

  num_hess <- vapply(seq_along(par), function(i) {
    (.mlr_gradient(par + unit(i), y, t) -
       .mlr_gradient(par - unit(i), y, t)) / (2 * h)
  }, numeric(length(par)))
  expect_equal(.mlr_hessian(par, y, t), unname(num_hess),
               tolerance = 1e-6)
})

test_that("a likelihood without a maximum keeps the BFGS result", {
  # The first ten weeks of the JN.1 data: three lineages have no
  # sequences yet, so their parameters have no finite estimate.
  d <- lineagefreq::cdc_sarscov2_jn1
  d <- d[d$date <= sort(unique(d$date))[5], ]
  x <- lfq_data(d, date = date, lineage = lineage, count = count)
  expect_gt(sum(tapply(d$count, d$lineage, sum) == 0), 0)
  # The numerical Hessian may be singular here, with a warning.
  fit <- suppressWarnings(fit_model(x, engine = "mlr"))
  expect_false(fit$.optim$newton_converged)
  others <- setdiff(fit$lineages, fit$pivot)
  expect_identical(
    unname(c(fit$intercepts[others], fit$growth_rates[others])),
    fit$.optim$par
  )
  expect_true(all(is.finite(fit$fitted_values$.fitted_freq)))

  full <- fit_model(bundled_data("cdc_sarscov2_jn1"), engine = "mlr")
  expect_true(full$.optim$newton_converged)
})

test_that("convergence is 0 once the Newton steps converge", {
  sim <- simulate_dynamics(
    n_lineages = 3, advantages = c(A = 1.2, B = 0.9),
    n_timepoints = 8, total_per_tp = 200,
    start_date = as.Date("2024-01-01"), seed = 4
  )
  expect_no_warning(fit <- fit_model(sim, engine = "mlr", pivot = "ref"))
  expect_identical(fit$convergence, 0L)
  y <- fit$.count_mat[, c("ref", "A", "B")]
  t <- fit$.t_vec

  # A BFGS stage that stopped at its iteration limit, far from the
  # maximum: the Newton steps still reach it, so the fit has converged
  bfgs <- list(par = c(0.5, -0.5, 0, 0), value = 0, convergence = 1L,
               hessian = diag(4))
  out <- .mlr_refine(bfgs, y, t)
  expect_true(out$newton_converged)
  expect_identical(out$convergence, 0L)
  expect_identical(out$bfgs_convergence, 1L)
  expect_equal(out$par, fit$.optim$par, tolerance = 1e-8)
  expect_equal(out$value, fit$.optim$value, tolerance = 1e-10)
  expect_lt(max(abs(.mlr_gradient(out$par, y, t))), 1e-6)

  # No maximum (a lineage without sequences): the Newton steps do not
  # converge and the result of BFGS, with its code, is kept
  y0    <- cbind(y, Z = 0)
  bfgs0 <- list(par = c(0.5, -0.5, -5, 0, 0, 0), value = 0,
                convergence = 1L, hessian = diag(6))
  out0  <- .mlr_refine(bfgs0, y0, t)
  expect_false(out0$newton_converged)
  expect_identical(out0$convergence, 1L)
  expect_identical(out0$par, bfgs0$par)
  expect_identical(out0$hessian, bfgs0$hessian)

  # The warning is for a fit in which neither stage converged
  local_mocked_bindings(
    .mlr_refine = function(opt, y_mat, t_vec) {
      opt$newton_converged <- FALSE
      opt$bfgs_convergence <- 1L
      opt$convergence      <- 1L
      opt
    }
  )
  expect_warning(
    bad <- fit_model(sim, engine = "mlr", pivot = "ref"),
    "did not converge"
  )
  expect_identical(bad$convergence, 1L)
})
