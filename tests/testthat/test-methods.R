setup_fit <- function() {
  sim <- simulate_dynamics(
    n_lineages   = 3,
    advantages   = c("A" = 1.2, "B" = 0.8),
    n_timepoints = 12, seed = 7
  )
  fit_model(sim, engine = "mlr")
}

test_that("print.lfq_fit runs without error", {
  fit <- setup_fit()
  expect_output(print(fit), "Lineage frequency model")
})

test_that("summary.lfq_fit runs without error", {
  fit <- setup_fit()
  expect_output(summary(fit), "Model Summary")
})

test_that("coef returns named numeric", {
  fit <- setup_fit()

  gr <- coef(fit)
  expect_type(gr, "double")
  expect_equal(length(gr), 3L)   # 3 lineages
  expect_true(all(names(gr) %in% fit$lineages))

  all_coef <- coef(fit, type = "all")
  expect_equal(length(all_coef), 6L)  # 3 intercepts + 3 growth rates
})

test_that("vcov returns square matrix with correct names", {
  fit <- setup_fit()

  v <- vcov(fit)
  expect_true(is.matrix(v))
  expect_equal(nrow(v), ncol(v))
  expect_true(all(grepl("^(alpha|delta)_", colnames(v))))
})

test_that("logLik returns logLik class", {
  fit <- setup_fit()

  ll <- logLik(fit)
  expect_s3_class(ll, "logLik")
  expect_true(is.numeric(ll))
  expect_equal(attr(ll, "df"), fit$df)
})

test_that("nobs returns integer", {
  fit <- setup_fit()
  expect_true(is.numeric(nobs(fit)))
  expect_gt(nobs(fit), 0)
})

test_that("tidy returns tibble with correct columns", {
  fit <- setup_fit()

  td <- tidy.lfq_fit(fit)
  expect_s3_class(td, "tbl_df")
  expect_true(all(c("lineage", "term", "estimate", "std.error",
                    "conf.low", "conf.high") %in% names(td)))
  # 2 non-pivot lineages x 2 terms = 4 rows
  expect_equal(nrow(td), 4L)
  expect_true(all(is.finite(td$estimate)))
})

test_that("tidy conf.int = FALSE omits intervals", {
  fit <- setup_fit()
  td  <- tidy.lfq_fit(fit, conf.int = FALSE)
  expect_true(all(is.na(td$conf.low)))
  expect_true(all(is.na(td$conf.high)))
})

test_that("glance returns single-row tibble", {
  fit <- setup_fit()

  gl <- glance.lfq_fit(fit)
  expect_s3_class(gl, "tbl_df")
  expect_equal(nrow(gl), 1L)
  expect_true(all(c("engine", "n_lineages", "AIC", "BIC",
                    "logLik", "pivot") %in% names(gl)))
  expect_equal(gl$engine, "mlr")
})

test_that("augment returns residuals tibble", {
  fit <- setup_fit()

  aug <- augment.lfq_fit(fit)
  expect_s3_class(aug, "tbl_df")
  expect_true(all(c(".date", ".lineage", ".fitted_freq",
                    ".observed", ".pearson_resid") %in% names(aug)))
  expect_gt(nrow(aug), 0L)
})

# Evaluates a call in an environment that does not inherit from the
# package namespace, so that a method is found only if it is
# registered for its generic
call_outside <- function(call, ...) {
  eval(call, list(...), globalenv())
}

test_that("tidy, glance and augment dispatch from the generics package", {
  fit <- setup_fit()

  td <- call_outside(quote(generics::tidy(fit)), fit = fit)
  expect_identical(td, tidy.lfq_fit(fit))

  td90 <- call_outside(quote(generics::tidy(fit, conf.level = 0.9)),
                       fit = fit)
  expect_identical(td90, tidy.lfq_fit(fit, conf.level = 0.9))
  expect_true(all(td90$conf.low > td$conf.low))

  gl <- call_outside(quote(generics::glance(fit)), fit = fit)
  expect_identical(gl, glance.lfq_fit(fit))

  aug <- call_outside(quote(generics::augment(fit)), fit = fit)
  expect_identical(aug, augment.lfq_fit(fit))
})

test_that("tidy dispatches for a fitness decomposition", {
  fit <- setup_fit()
  dates <- unique(fit$fitted_values$.date)
  imm <- data.frame(
    date     = rep(dates, each = 3),
    lineage  = rep(c("A", "B", "ref"), length(dates)),
    immunity = rep(c(0.2, 0.5, 0.4), length(dates))
  )
  il <- immune_landscape(imm, date, lineage, immunity)
  fd <- fitness_decomposition(fit, il, generation_time = 5)

  td <- call_outside(quote(generics::tidy(fd)), fd = fd)
  expect_identical(td, fd$decomposition)
  expect_identical(tidy.fitness_decomposition(fd), fd$decomposition)
})

test_that("the generics are re-exported and the method names stay exported", {
  expect_identical(lineagefreq::tidy, generics::tidy)
  expect_identical(lineagefreq::glance, generics::glance)
  expect_identical(lineagefreq::augment, generics::augment)

  exports <- getNamespaceExports("lineagefreq")
  expect_true(all(c("tidy", "glance", "augment", "tidy.lfq_fit",
                    "glance.lfq_fit", "augment.lfq_fit",
                    "tidy.fitness_decomposition") %in% exports))

  # Calling the generic by its bare name, as in the examples
  fit <- setup_fit()
  expect_identical(tidy(fit), tidy.lfq_fit(fit))
  expect_identical(glance(fit), glance.lfq_fit(fit))
  expect_identical(augment(fit), augment.lfq_fit(fit))
})

test_that("broom finds the methods", {
  skip_if_not_installed("broom")
  fit <- setup_fit()

  expect_identical(call_outside(quote(broom::tidy(fit)), fit = fit),
                   tidy.lfq_fit(fit))
  expect_identical(call_outside(quote(broom::glance(fit)), fit = fit),
                   glance.lfq_fit(fit))
  expect_identical(call_outside(quote(broom::augment(fit)), fit = fit),
                   augment.lfq_fit(fit))
})
