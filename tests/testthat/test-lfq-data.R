test_that("lfq_data constructs correctly from minimal input", {
  d <- data.frame(
    date    = rep(as.Date("2024-01-01") + c(0, 7, 14), each = 2),
    lineage = rep(c("A", "B"), 3),
    count   = c(80, 20, 60, 40, 40, 60)
  )
  x <- lfq_data(d, lineage = lineage, date = date, count = count)

  expect_s3_class(x, "lfq_data")
  expect_equal(nrow(x), 6)
  expect_equal(attr(x, "lineages"), c("A", "B"))
  expect_equal(attr(x, "n_timepoints"), 3L)
  expect_true(all(c(".lineage", ".date", ".count", ".total",
                    ".freq", ".reliable") %in% names(x)))
})

test_that("lfq_data computes frequencies correctly", {
  d <- data.frame(
    date    = rep(as.Date("2024-01-01"), 3),
    lineage = c("A", "B", "C"),
    count   = c(50, 30, 20)
  )
  x <- lfq_data(d, lineage = lineage, date = date, count = count)

  expect_equal(x$.total, rep(100L, 3))
  expect_equal(x$.freq,  c(0.5, 0.3, 0.2))
})

test_that("lfq_data parses character dates", {
  d <- data.frame(
    date    = rep("2024-01-15", 2),
    lineage = c("X", "Y"),
    count   = c(10, 90)
  )
  x <- lfq_data(d, lineage = lineage, date = date, count = count)

  expect_s3_class(x$.date, "Date")
  expect_equal(x$.date[1], as.Date("2024-01-15"))
})

test_that("lfq_data rejects non-existent columns", {
  d <- data.frame(date = Sys.Date(), v = "A", n = 5)
  expect_error(
    lfq_data(d, lineage = missing_col, date = date, count = n)
  )
})

test_that("lfq_data rejects negative counts", {
  d <- data.frame(
    date = Sys.Date(), lineage = "A", count = -5
  )
  expect_error(
    lfq_data(d, lineage = lineage, date = date, count = count),
    "negative"
  )
})

test_that("lfq_data replaces NA counts with 0 and warns", {
  d <- data.frame(
    date    = rep(Sys.Date(), 2),
    lineage = c("A", "B"),
    count   = c(10, NA)
  )
  expect_warning(
    x <- lfq_data(d, lineage = lineage, date = date, count = count),
    "NA"
  )
  expect_equal(x$.count[x$.lineage == "B"], 0L)
})

test_that("lfq_data aggregates duplicates with warning", {
  d <- data.frame(
    date    = rep(Sys.Date(), 4),
    lineage = c("A", "A", "B", "B"),
    count   = c(10, 5, 20, 30)
  )
  expect_warning(
    x <- lfq_data(d, lineage = lineage, date = date, count = count),
    "duplicate"
  )
  expect_equal(nrow(x), 2)
  expect_equal(x$.count[x$.lineage == "A"], 15L)
})

test_that("duplicates are summed and the total column survives", {
  d <- data.frame(
    date    = as.Date("2024-01-01") + c(0, 0, 7, 7, 7),
    lineage = c("A", "B", "A", "B", "B"),
    n       = c(10, 20, 12, 9, 9),
    tot     = 30
  )
  expect_warning(
    x <- lfq_data(d, lineage = lineage, date = date, count = n,
                  total = tot),
    "2 duplicate rows"
  )
  expect_equal(nrow(x), 4L)
  expect_equal(x$.lineage, c("A", "B", "A", "B"))
  expect_equal(x$.count, c(10L, 20L, 12L, 18L))
  # The total is taken as given, not added up over the duplicates
  expect_equal(x$.total, rep(30L, 4))
  expect_equal(x$tot, rep(30, 4))
  expect_equal(x$.freq, c(10, 20, 12, 18) / 30)
})

test_that("a total larger than the sum of the counts is kept", {
  d <- data.frame(
    date    = as.Date("2024-01-01") + c(0, 0, 0),
    lineage = c("A", "B", "B"),
    n       = c(10, 5, 5),
    tot     = 50
  )
  x <- suppressWarnings(
    lfq_data(d, lineage = lineage, date = date, count = n, total = tot)
  )
  expect_equal(x$.total, c(50L, 50L))
  expect_equal(x$.freq, c(0.2, 0.2))
})

test_that("aggregating duplicates keeps columns with one value per set", {
  d <- data.frame(
    date    = as.Date("2024-01-01") + c(0, 0, 7, 7, 7),
    lineage = c("A", "B", "A", "B", "B"),
    n       = c(10, 20, 12, 9, 9),
    region  = "X",
    week    = c(1, 1, 2, 2, 2),
    lab     = c("a", "b", "c", "d", "e")
  )
  # region and week have one value within the duplicated B rows and
  # are kept; lab differs between them, is dropped and is named
  w <- tryCatch(
    lfq_data(d, lineage = lineage, date = date, count = n),
    warning = function(w) w
  )
  expect_s3_class(w, "warning")
  expect_match(conditionMessage(w), "2 duplicate rows")
  expect_match(conditionMessage(w), "lab")
  expect_no_match(conditionMessage(w), "region")
  expect_no_match(conditionMessage(w), "week")

  x <- suppressWarnings(
    lfq_data(d, lineage = lineage, date = date, count = n)
  )
  expect_equal(x$.count, c(10L, 20L, 12L, 18L))
  expect_equal(x$region, rep("X", 4))
  expect_equal(x$week, c(1, 1, 2, 2))
  expect_false("lab" %in% names(x))

  # Without duplicates every column is kept, in the same positions
  y <- lfq_data(d[-5, ], lineage = lineage, date = date, count = n)
  expect_equal(y$lab, c("a", "b", "c", "d"))
  expect_equal(setdiff(names(x), names(y)), character(0))
  expect_equal(names(x), setdiff(names(y), "lab"))
})

test_that("duplicates are defined within a location", {
  d <- data.frame(
    date    = as.Date("2024-01-01"),
    lineage = c("A", "B", "A", "B", "B"),
    n       = c(10, 20, 12, 9, 9),
    loc     = c("N", "N", "S", "S", "S"),
    tot     = c(30, 30, 40, 40, 40)
  )
  x <- suppressWarnings(
    lfq_data(d, lineage = lineage, date = date, count = n,
             total = tot, location = loc)
  )
  expect_equal(nrow(x), 4L)
  expect_equal(x$.location, c("N", "N", "S", "S"))
  expect_equal(x$.count, c(10L, 20L, 12L, 18L))
  expect_equal(x$.total, c(30L, 30L, 40L, 40L))
})

test_that("a total that differs within a date is an error naming the date", {
  d <- data.frame(
    date    = as.Date("2024-01-01") + c(0, 0, 7, 7),
    lineage = c("A", "B", "A", "B"),
    n       = c(10, 20, 12, 9),
    tot     = c(30, 30, 30, 40)
  )
  expect_error(
    lfq_data(d, lineage = lineage, date = date, count = n, total = tot),
    "one value per time point.*2024-01-08"
  )
  err <- tryCatch(
    lfq_data(d, lineage = lineage, date = date, count = n, total = tot),
    error = function(e) conditionMessage(e)
  )
  expect_no_match(err, "2024-01-01")

  # The same totals are consistent when the rows are two locations
  d$loc <- c("N", "N", "N", "S")
  x <- lfq_data(d, lineage = lineage, date = date, count = n,
                total = tot, location = loc)
  expect_equal(x$.total[x$.location == "S"], 40L)

  # With duplicated rows the check comes before the aggregation
  d2 <- data.frame(
    date    = as.Date("2024-01-01"),
    lineage = c("A", "A", "B"),
    n       = c(10, 5, 20),
    tot     = c(30, 20, 30)
  )
  expect_error(
    lfq_data(d2, lineage = lineage, date = date, count = n, total = tot),
    "one value per time point.*2024-01-01"
  )
})

test_that("a total smaller than a lineage count is an error", {
  d <- data.frame(
    date    = as.Date("2024-01-01") + c(0, 0, 7, 7),
    lineage = c("A", "B", "A", "B"),
    n       = c(1, 20, 12, 9),
    tot     = c(15, 15, 30, 30)
  )
  expect_error(
    lfq_data(d, lineage = lineage, date = date, count = n, total = tot),
    "smaller than the sum.*2024-01-01"
  )

  # The count is compared after duplicates are added up
  d2 <- data.frame(
    date    = as.Date("2024-01-01"),
    lineage = c("A", "A", "B"),
    n       = c(10, 10, 1),
    tot     = 15
  )
  expect_error(
    suppressWarnings(
      lfq_data(d2, lineage = lineage, date = date, count = n, total = tot)
    ),
    "smaller than the sum.*2024-01-01"
  )
})

test_that("a total smaller than the sum over lineages is an error", {
  # No single count exceeds the total of 25, their sum of 30 does
  d <- data.frame(
    date    = as.Date("2024-01-01") + c(0, 0, 7, 7),
    lineage = c("A", "B", "A", "B"),
    n       = c(10, 20, 12, 9),
    tot     = c(25, 25, 30, 30)
  )
  expect_error(
    lfq_data(d, lineage = lineage, date = date, count = n, total = tot),
    "smaller than the sum.*2024-01-01.*total 25, sum of counts 30"
  )

  # A total equal to the sum passes, and frequencies add up to 1
  d$tot <- c(30, 30, 21, 21)
  x <- lfq_data(d, lineage = lineage, date = date, count = n, total = tot)
  expect_equal(tapply(x$.freq, x$.date, sum), c(1, 1),
               ignore_attr = TRUE)
  expect_true(all(x$.freq <= 1))
})

test_that("the bundled data sets with a total column pass the checks", {
  x <- lfq_data(sarscov2_us_2022, lineage = variant, date = date,
                count = count, total = total)
  expect_true(all(x$.freq <= 1))
  y <- lfq_data(influenza_h3n2, lineage = clade, date = date,
                count = count, total = total)
  expect_true(all(y$.freq <= 1))
})

test_that("lfq_data flags low-count time points", {
  d <- data.frame(
    date    = rep(as.Date("2024-01-01") + c(0, 7), each = 2),
    lineage = rep(c("A", "B"), 2),
    count   = c(3, 2, 100, 50)
  )
  x <- lfq_data(d, lineage = lineage, date = date, count = count,
                min_total = 10)

  expect_false(x$.reliable[1])
  expect_true(x$.reliable[3])
})

test_that("is_lfq_data returns correct values", {
  d <- data.frame(
    date = Sys.Date(), lineage = "A", count = 10
  )
  x <- lfq_data(d, lineage = lineage, date = date, count = count)

  expect_true(is_lfq_data(x))
  expect_false(is_lfq_data(d))
  expect_false(is_lfq_data(42))
})

test_that("print.lfq_data runs without error", {
  d <- data.frame(
    date    = rep(Sys.Date(), 2),
    lineage = c("A", "B"),
    count   = c(50, 50)
  )
  x <- lfq_data(d, lineage = lineage, date = date, count = count)
  expect_output(print(x))
})

test_that("a missing total is an error naming the date", {
  d <- data.frame(
    date    = as.Date("2024-01-01") + c(0, 0, 7, 7),
    lineage = c("A", "B", "A", "B"),
    n       = c(10, 20, 12, 9),
    tot     = c(30, 30, NA, NA)
  )
  expect_error(
    lfq_data(d, lineage = lineage, date = date, count = n, total = tot),
    "must not have missing values.*2024-01-08"
  )
  err <- tryCatch(
    lfq_data(d, lineage = lineage, date = date, count = n, total = tot),
    error = function(e) conditionMessage(e)
  )
  expect_no_match(err, "2024-01-01")
  expect_no_match(err, "TRUE/FALSE")

  # One missing value among the rows of a date is enough
  d$tot <- c(30, 30, 30, NA)
  expect_error(
    lfq_data(d, lineage = lineage, date = date, count = n, total = tot),
    "must not have missing values.*2024-01-08"
  )

  # With locations the label names the location
  d$tot <- c(30, 30, NA, 40)
  d$loc <- c("N", "N", "N", "S")
  expect_error(
    lfq_data(d, lineage = lineage, date = date, count = n, total = tot,
             location = loc),
    "must not have missing values.*2024-01-08 \\(N\\)"
  )

  # Without the total column the same counts are accepted
  x <- lfq_data(d, lineage = lineage, date = date, count = n)
  expect_equal(x$.total, c(30L, 30L, 21L, 21L))
})
