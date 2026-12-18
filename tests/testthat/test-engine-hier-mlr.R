# Helper: build multi-location lfq_data
make_hier_data <- function(seed1 = 1, seed2 = 2) {
  d1 <- simulate_dynamics(n_lineages = 3,
                          advantages = c("A" = 1.3, "B" = 0.8),
                          n_timepoints = 12, total_per_tp = 500, seed = seed1)
  d1_df <- as.data.frame(d1)
  d1_df$location <- "US"

  d2 <- simulate_dynamics(n_lineages = 3,
                          advantages = c("A" = 1.2, "B" = 0.9),
                          n_timepoints = 12, total_per_tp = 100, seed = seed2)
  d2_df <- as.data.frame(d2)
  d2_df$location <- "UK"

  combined <- rbind(d1_df, d2_df)
  lfq_data(combined, lineage = .lineage, date = .date,
           count = .count, location = location)
}

test_that("hier_mlr requires location column", {
  sim <- simulate_dynamics(n_lineages = 3,
                           advantages = c("A" = 1.2, "B" = 0.8), seed = 1)
  expect_error(fit_model(sim, engine = "hier_mlr"), "location")
})

test_that("hier_mlr returns lfq_fit with correct class", {
  hdata <- make_hier_data()
  fit   <- fit_model(hdata, engine = "hier_mlr")

  expect_s3_class(fit, "lfq_fit")
  expect_s3_class(fit, "lfq_fit_hier_mlr")
  expect_equal(fit$engine, "hier_mlr")
})

test_that("hier_mlr has location-specific info", {
  hdata <- make_hier_data()
  fit   <- fit_model(hdata, engine = "hier_mlr")

  expect_true("locations" %in% names(fit))
  expect_equal(fit$n_locations, 2L)
  expect_true("location_fits" %in% names(fit))
  expect_equal(length(fit$location_fits), 2L)
})

test_that("hier_mlr produces shrinkage estimates", {
  hdata <- make_hier_data()
  fit   <- fit_model(hdata, engine = "hier_mlr")

  # Global growth rates should be numeric and named
  expect_true(is.numeric(fit$growth_rates))
  expect_true(all(c("A", "B", "ref") %in% names(fit$growth_rates)))

  # Shrinkage should exist if we have location fits
  if (!is.null(fit$shrunk_by_loc)) {
    expect_true(length(fit$shrunk_by_loc) > 0)
  }
})

test_that("hier_mlr S3 methods work", {
  hdata <- make_hier_data()
  fit   <- fit_model(hdata, engine = "hier_mlr")

  expect_output(print(fit))
  expect_true(is.numeric(coef(fit)))
  expect_true(is.matrix(vcov(fit)))

  ga <- growth_advantage(fit, type = "growth_rate")
  expect_s3_class(ga, "tbl_df")
  expect_equal(nrow(ga), 3L)
})

# Counts for one location under a model with one growth rate per
# lineage (per week), the same in every location. Locations differ in
# their initial frequencies and number of sequences. Counts are the
# rounded expected values, or multinomial draws if `sample = TRUE`.
hier_counts <- function(delta, init, n, location, n_tp = 12,
                        sample = FALSE) {
  dates <- as.Date("2024-01-01") + 7 * (seq_len(n_tp) - 1)
  lp <- outer(seq_len(n_tp) - 1, delta) + rep(log(init), each = n_tp)
  p  <- exp(lp) / rowSums(exp(lp))
  cnt <- if (sample) {
    t(apply(p, 1, function(pr) stats::rmultinom(1, n, pr)))
  } else {
    round(p * n)
  }
  data.frame(
    date     = rep(dates, times = length(delta)),
    lineage  = rep(names(delta), each = n_tp),
    count    = as.vector(cnt),
    location = location
  )
}

hier_lfq <- function(...) {
  lfq_data(rbind(...), lineage = lineage, date = date, count = count,
           location = location)
}

# B is the most common lineage at the start in the east and A in the
# west; over both locations it is B (1500 of 2500 sequences)
hier_delta <- c(A = 0.30, B = 0, C = -0.10)
hier_east <- function(location = "east", ...) {
  hier_counts(hier_delta, c(A = 0.20, B = 0.70, C = 0.10), 2000,
              location, ...)
}
hier_west <- function(location = "west", ...) {
  hier_counts(hier_delta, c(A = 0.70, B = 0.20, C = 0.10), 500,
              location, ...)
}

test_that("hier_mlr fits every location with the reported pivot", {
  x   <- hier_lfq(hier_east(), hier_west())
  fit <- fit_model(x, engine = "hier_mlr")

  # Left to themselves the two locations choose different pivots
  expect_equal(fit_model(hier_lfq(hier_east()), engine = "mlr")$pivot, "B")
  expect_equal(fit_model(hier_lfq(hier_west()), engine = "mlr")$pivot, "A")

  expect_equal(fit$pivot, "B")
  loc_pivots <- vapply(fit$location_fits, function(f) f$pivot, character(1))
  expect_equal(loc_pivots, c(east = "B", west = "B"))
  expect_equal(fit$growth_rates[["B"]], 0)
  for (f in fit$location_fits) expect_equal(f$growth_rates[["B"]], 0)

  # The pivot is the one the MLR engine chooses for the pooled counts
  pooled <- stats::aggregate(count ~ date + lineage,
                             data = rbind(hier_east(), hier_west()), sum)
  pooled <- lfq_data(pooled, lineage = lineage, date = date, count = count)
  expect_equal(fit$pivot, fit_model(pooled, engine = "mlr")$pivot)

  # A pivot given by the user is passed to every location as well
  fit_a <- fit_model(x, engine = "hier_mlr", pivot = "A")
  expect_equal(fit_a$pivot, "A")
  expect_equal(
    vapply(fit_a$location_fits, function(f) f$pivot, character(1)),
    c(east = "A", west = "A")
  )
})

test_that("hier_mlr recovers an advantage common to all locations", {
  # Expected counts: the pooled estimate is the common growth rate
  fit <- fit_model(hier_lfq(hier_east(), hier_west()), engine = "hier_mlr")
  expect_equal(fit$growth_rates[c("A", "B", "C")],
               c(A = 0.30, B = 0, C = -0.10), tolerance = 0.01)

  # Sampled counts: within four standard errors of the truth
  withr::local_seed(20240101)
  x_s <- hier_lfq(hier_east(sample = TRUE), hier_west(sample = TRUE))
  fit_s <- fit_model(x_s, engine = "hier_mlr")
  expect_equal(fit_s$pivot, "B")
  se <- sqrt(diag(fit_s$vcov_matrix)[c("delta_A", "delta_C")])
  expect_true(all(se > 0 & se < 0.05))
  expect_lt(abs(fit_s$growth_rates[["A"]] - 0.30), 4 * se[["delta_A"]])
  expect_lt(abs(fit_s$growth_rates[["C"]] + 0.10), 4 * se[["delta_C"]])
})

test_that("hier_mlr does not depend on the order of the locations", {
  fit <- fit_model(hier_lfq(hier_east(), hier_west()), engine = "hier_mlr")

  # Same data with the labels exchanged, so that the locations are
  # processed in the opposite order
  fit_x <- fit_model(hier_lfq(hier_east("west"), hier_west("east")),
                     engine = "hier_mlr")
  expect_equal(fit_x$pivot, fit$pivot)
  expect_equal(fit_x$growth_rates, fit$growth_rates, tolerance = 1e-10)
  expect_equal(fit_x$intercepts, fit$intercepts, tolerance = 1e-10)
  expect_equal(fit_x$vcov_matrix, fit$vcov_matrix, tolerance = 1e-10)
  expect_equal(fit_x$fitted_values, fit$fitted_values, tolerance = 1e-10)
  expect_equal(fit_x$location_fits$west$growth_rates,
               fit$location_fits$east$growth_rates)

  # Same data with the rows in reverse order
  df <- rbind(hier_east(), hier_west())
  fit_r <- fit_model(hier_lfq(df[rev(seq_len(nrow(df))), ]),
                     engine = "hier_mlr")
  expect_equal(fit_r$pivot, fit$pivot)
  expect_equal(fit_r$growth_rates, fit$growth_rates, tolerance = 1e-10)
})

test_that("hier_mlr fails if the pivot is absent from a location", {
  west <- hier_west()

  # No rows for B in the west
  x <- hier_lfq(hier_east(), west[west$lineage != "B", ])
  expect_error(fit_model(x, engine = "hier_mlr"),
               "Pivot .*B.* has no sequences in location .*west")
  expect_error(fit_model(x, engine = "hier_mlr", pivot = "B"),
               "Pivot .*B.* has no sequences in location .*west")

  # Rows for B with zero counts only
  west0 <- west
  west0$count[west0$lineage == "B"] <- 0
  expect_error(
    fit_model(hier_lfq(hier_east(), west0), engine = "hier_mlr"),
    "Pivot .*B.* has no sequences in location .*west"
  )

  # A lineage present everywhere can be the pivot of the same data
  fit <- fit_model(x, engine = "hier_mlr", pivot = "A")
  expect_equal(fit$pivot, "A")
  expect_equal(fit$growth_rates[["C"]], -0.40, tolerance = 0.01)

  # A pivot that is not a lineage of the data
  expect_error(fit_model(x, engine = "hier_mlr", pivot = "Z"), "not found")
})

test_that("hier_mlr chooses the pivot within the time window", {
  x <- hier_lfq(hier_east(), hier_west())
  # In the last 42 days A is the most common lineage in both locations
  fit_w <- fit_model(x, engine = "hier_mlr", window = 42)
  expect_equal(fit_w$pivot, "A")
  expect_equal(
    vapply(fit_w$location_fits, function(f) f$pivot, character(1)),
    c(east = "A", west = "A")
  )
  expect_equal(fit_w$growth_rates[c("B", "C")], c(B = -0.30, C = -0.40),
               tolerance = 0.02)
})

test_that("hier_mlr accepts ci_method = 'wald' only", {
  hdata <- make_hier_data()
  expect_error(
    fit_model(hdata, engine = "hier_mlr", ci_method = "quasi"),
    "ci_method.*not supported"
  )
  expect_error(
    fit_model(hdata, engine = "hier_mlr", ci_method = "profile"),
    "ci_method.*not supported"
  )
  fit  <- fit_model(hdata, engine = "hier_mlr")
  wald <- fit_model(hdata, engine = "hier_mlr", ci_method = "wald")
  expect_identical(wald$growth_rates, fit$growth_rates)
  expect_identical(wald$vcov_matrix, fit$vcov_matrix)
})
