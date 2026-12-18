test_that("cdc_sarscov2_jn1 dataset loads correctly", {
  data(cdc_sarscov2_jn1, package = "lineagefreq")

  expect_true(is.data.frame(cdc_sarscov2_jn1))
  expect_true(all(c("date", "lineage", "count") %in%
                    names(cdc_sarscov2_jn1)))
  expect_true(inherits(cdc_sarscov2_jn1$date, "Date"))
  expect_true(is.numeric(cdc_sarscov2_jn1$count))
  expect_true(all(cdc_sarscov2_jn1$count >= 0))
  expect_true("JN.1" %in% cdc_sarscov2_jn1$lineage)
  expect_true("proportion" %in% names(cdc_sarscov2_jn1))
})

test_that("full pipeline runs on CDC data", {
  data(cdc_sarscov2_jn1, package = "lineagefreq")

  vd <- lfq_data(cdc_sarscov2_jn1,
                 date = date, lineage = lineage, count = count)
  expect_s3_class(vd, "lfq_data")

  fit <- fit_model(vd, engine = "mlr", pivot = "XBB.1.5")
  expect_s3_class(fit, "lfq_fit")

  ga <- growth_advantage(fit, type = "relative_Rt",
                         generation_time = 5)
  expect_s3_class(ga, "tbl_df")

  # JN.1 should have relative Rt > 1 (vs XBB.1.5)
  jn1 <- ga[ga$lineage == "JN.1", ]
  if (nrow(jn1) > 0) {
    expect_gt(jn1$estimate[1], 1.0)
  }

  fc <- forecast(fit, horizon = 14, n_sim = 200)
  expect_s3_class(fc, "lfq_forecast")
})

# The properties of the two CDC tables that their help pages state
expect_cdc_table <- function(d, n_dates, spacing, first, last, lineages) {
  dates <- sort(unique(d$date))
  expect_equal(length(dates), n_dates)
  expect_equal(unique(as.numeric(diff(dates))), spacing)
  expect_equal(range(dates), as.Date(c(first, last)))
  # ISO weekday 6 is a Saturday
  expect_equal(unique(format(dates, "%u")), "6")

  expect_setequal(d$lineage, lineages)
  expect_equal(nrow(d), n_dates * length(lineages))

  # Reconstructed counts: 8000 on every date, the rounded share of
  # 8000 except for an adjustment of one count per date
  expect_equal(unique(as.vector(tapply(d$count, d$date, sum))), 8000L)
  expect_true(all(abs(d$count - 8000 * d$proportion) <= 1.5))
  expect_equal(as.vector(tapply(d$proportion, d$date, sum)),
               rep(1, n_dates), tolerance = 1e-5)
}

test_that("cdc_ba2_transition is weekly with 8000 sequences per date", {
  expect_cdc_table(
    cdc_ba2_transition, n_dates = 30, spacing = 7,
    first = "2021-12-04", last = "2022-06-25",
    lineages = c("BA.1", "BA.2", "BA.2.12.1", "BA.4/5", "Other")
  )
})

test_that("cdc_sarscov2_jn1 is biweekly with 8000 sequences per date", {
  expect_cdc_table(
    cdc_sarscov2_jn1, n_dates = 19, spacing = 14,
    first = "2023-10-14", last = "2024-06-22",
    lineages = c("JN.1", "XBB.1.5", "HV.1", "HK.3", "BA.2.86", "KP.2",
                 "KP.3", "JN.1.11.1", "Other")
  )
})
