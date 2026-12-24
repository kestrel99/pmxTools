test_that("cut_quantile works with single variable", {
  dat <- data.frame(
    ID = 1:100,
    AGE = rnorm(100, 50, 10),
    stringsAsFactors = FALSE
  )

  result <- cut_quantile(dat, "AGE", n_groups = 4)

  expect_true("AGEQ4Q" %in% names(result))
  expect_true("AGEQ4C" %in% names(result))
  expect_equal(nrow(result), 100)
  expect_false(any(is.na(result$AGEQ4Q)))
})

test_that("cut_quantile works with multiple cuts", {
  dat <- data.frame(
    ID = 1:100,
    AGE = rnorm(100, 50, 10),
    stringsAsFactors = FALSE
  )

  result <- cut_quantile(dat, "AGE", n_groups = c(4, 3))

  expect_true("AGEQ4Q" %in% names(result))
  expect_true("AGET3Q" %in% names(result))
  expect_true("AGEQ4C" %in% names(result))
  expect_true("AGET3C" %in% names(result))
})

test_that("cut_quantile works with multiple variables", {
  dat <- data.frame(
    ID = 1:100,
    AGE = rnorm(100, 50, 10),
    WT = rnorm(100, 70, 10),
    stringsAsFactors = FALSE
  )

  result <- cut_quantile(dat, c("AGE", "WT"), n_groups = 4)

  expect_true("AGEQ4Q" %in% names(result))
  expect_true("WTQ4Q" %in% names(result))
})

test_that("cut_quantile handles missing codes", {
  dat <- data.frame(
    ID = 1:10,
    VAL = c(1:5, -99, -999, 8:10),
    stringsAsFactors = FALSE
  )

  result <- cut_quantile(dat, "VAL", n_groups = 4, missing_codes = c(-99, -999))

  expect_equal(sum(is.na(result$VALQ4Q)), 2)
  # Missing values are not BLQ
  expect_equal(is.na(result$VALQ4C), is.na(result$VALQ4Q))
  expect_equal(is.na(result$VALQ4CC), is.na(result$VALQ4Q))
  expect_false("BLQ" %in% result$VALQ4C)
})

test_that("cut_quantile skips zero-range bins with warning", {
  dat <- data.frame(
    ID = 1:10,
    VAL = c(rep(5, 5), 10, 15, 20, 25, 30),
    stringsAsFactors = FALSE
  )

  expect_warning(
    result <- cut_quantile(dat, "VAL", n_groups = 4),
    "Zero-range bins"
  )
  # Should skip the cut due to zero-range bins
  # The original column should still be there but no binning columns added
  expect_false("VALQ4Q" %in% names(result))
})

test_that("cut_quantile handles verbose output", {
  dat <- data.frame(
    ID = 1:100,
    AGE = rnorm(100, 50, 10),
    stringsAsFactors = FALSE
  )

  result <- cut_quantile(dat, "AGE", n_groups = 4, verbose = TRUE)

  expect_type(result, "list")
  expect_true("data" %in% names(result))
  expect_true("summary" %in% names(result))
})

test_that("cut_quantile with id uses subject-level data", {
  dat <- data.frame(
    ID = c(1, 1, 2, 2, 3, 3),
    SUBJID = c(1, 1, 2, 2, 3, 3),
    AGE = c(50, 50, 60, 60, 70, 70),
    stringsAsFactors = FALSE
  )

  result <- cut_quantile(dat, "AGE", n_groups = 4, id = "SUBJID")

  expect_equal(nrow(result), 6)
  expect_true("AGEQ4Q" %in% names(result))
})

test_that("cut_quantile stops with conflicting values", {
  dat <- data.frame(
    ID = c(1, 1, 2, 2),
    SUBJID = c(1, 1, 2, 2),
    AGE = c(50, 55, 60, 60),
    stringsAsFactors = FALSE
  )

  expect_error(
    cut_quantile(dat, "AGE", n_groups = 4, id = "SUBJID"),
    "conflicting values"
  )
})

test_that("cut_quantile handles named list input", {
  dat <- data.frame(
    ID = 1:100,
    AGE = rnorm(100, 50, 10),
    WT = rnorm(100, 70, 10),
    stringsAsFactors = FALSE
  )

  result <- cut_quantile(dat, list(AGE = c(4, 3), WT = 4))

  expect_true("AGEQ4Q" %in% names(result))
  expect_true("AGET3Q" %in% names(result))
  expect_true("WTQ4Q" %in% names(result))
})

test_that("cut_quantile verbose summary has one row per applied cut", {
  dat <- data.frame(
    ID = 1:100,
    AGE = seq(20, 80, length.out = 100),
    stringsAsFactors = FALSE
  )

  result <- suppressMessages(
    cut_quantile(dat, list(AGE = c(4, 3)), verbose = TRUE)
  )

  expect_equal(nrow(result$summary), 2)
  expect_equal(result$summary$n_groups, c(4L, 3L))
})

test_that("cut_quantile character labels are prefix and bin number", {
  dat <- data.frame(
    ID = 1:10,
    VAL = c(0, 1:9),
    stringsAsFactors = FALSE
  )

  result <- cut_quantile(dat, "VAL", n_groups = c(4, 3))

  expect_setequal(result$VALQ4C, c("BLQ", "Q1", "Q2", "Q3", "Q4"))
  expect_setequal(result$VALT3C, c("BLQ", "T1", "T2", "T3"))
})

test_that("cut_quantile adds an interval factor column with units", {
  dat <- data.frame(
    ID = 1:10,
    VAL = c(0, 1:9),
    stringsAsFactors = FALSE
  )

  result <- cut_quantile(dat, "VAL", n_groups = 4, unit = "mg/L")

  expect_s3_class(result$VALQ4CC, "factor")
  expect_equal(
    levels(result$VALQ4CC),
    c("BLQ", "[1,3) mg/L", "[3,5) mg/L", "[5,7) mg/L", "[7,9] mg/L")
  )
  expect_equal(as.character(result$VALQ4CC[1:2]), c("BLQ", "[1,3) mg/L"))
})

test_that("cut_quantile with id maps the interval column to all records", {
  dat <- data.frame(
    SUBJID = rep(1:8, each = 2),
    AGE = rep(seq(20, 90, by = 10), each = 2),
    stringsAsFactors = FALSE
  )

  result <- cut_quantile(dat, "AGE", n_groups = 4, id = "SUBJID")

  expect_true("AGEQ4CC" %in% names(result))
  expect_false(anyNA(result$AGEQ4CC))
})

test_that("cut_quantile verbose output does not warn", {
  dat <- data.frame(
    ID = 1:100,
    AGE = seq(20, 80, length.out = 100),
    stringsAsFactors = FALSE
  )

  expect_no_condition(
    suppressMessages(cut_quantile(dat, "AGE", n_groups = 4, verbose = TRUE)),
    class = "lifecycle_warning_deprecated"
  )
})

test_that("cut_quantile tells BLQ and missing values apart", {
  dat <- data.frame(CONC = c(0, NA, -99, 1:6))

  result <- suppressMessages(cut_quantile(dat, "CONC", n_groups = 2, verbose = TRUE))

  expect_equal(result$data$CONCH2C, c("BLQ", NA, NA, "H1", "H1", "H1", "H2", "H2", "H2"))
  expect_equal(as.character(result$data$CONCH2CC[1:4]), c("BLQ", NA, NA, "[1,3.5)"))
  expect_equal(result$summary$bins[[1]]$n, c(3, 3, 1))
})

test_that("cut_quantile matches a named n_groups list to variables by name", {
  dat <- data.frame(AGE = 21:60, WT = 41:80)

  result <- cut_quantile(dat, c("AGE", "WT"), n_groups = list(WT = 3, AGE = c(4, 2)))

  expect_setequal(
    grep("C$", names(result), value = TRUE),
    c("AGEQ4C", "AGEQ4CC", "AGEH2C", "AGEH2CC", "WTT3C", "WTT3CC")
  )
  expect_error(cut_quantile(dat, c("AGE", "WT"), n_groups = list(WT = 3, HT = 4)), "must match")
})

test_that("cut_quantile with id uses a subject's value when some records lack it", {
  dat <- data.frame(
    ID = rep(1:6, each = 2),
    AGE = c(-99, 20, 30, 30, NA, 40, 50, NA, 60, 60, -99, NA)
  )

  result <- cut_quantile(dat, "AGE", n_groups = 2, id = "ID")

  expect_equal(result$AGEH2C, c(rep(c("H1", "H1", "H2", "H2", "H2"), each = 2), NA, NA))
  expect_equal(result$AGE, dat$AGE)

  dat$AGE[1] <- 21
  expect_error(cut_quantile(dat, "AGE", n_groups = 2, id = "ID"), "conflicting values")
})

test_that("cut_quantile() accepts 2 to 5 groups only", {
  dat <- data.frame(A = 1:60)
  for (n in 2:5) expect_equal(nlevels(cut_quantile(dat, "A", n_groups = n)[[2]]), n)
  for (n in list(1, 6, NA, c(4, 6))) expect_error(cut_quantile(dat, "A", n_groups = n), "must be 2, 3, 4 or 5")
})

test_that("cut_quantile() replaces the columns of an earlier call when `id` is used", {
  dat <- data.frame(ID = 1:8, A = 1:8)
  once <- cut_quantile(dat, "A", id = "ID")
  expect_equal(cut_quantile(once, "A", id = "ID"), once)
})

test_that("missing codes listed for one variable do not apply to others", {
  dat <- data.frame(A = c(99, 1:8), B = c(99, 1:8), C = c(-99, 1:8))
  result <- cut_quantile(dat, c("A", "B", "C"), n_groups = 2, missing_codes = list(A = 99))
  expect_equal(result$AH2C[1], NA_character_)
  expect_equal(result$BH2C[1], "H2")
  expect_equal(result$CH2C[1], NA_character_)
})

test_that("named units and missing codes apply only to the variables they name", {
  dat <- data.frame(A = c(-99, 1:8), B = c(-99, 1:8))
  labels <- function(...) {
    out <- cut_quantile(dat, c("A", "B"), n_groups = 2, ...)
    list(A = levels(out$AH2CC)[2], B = levels(out$BH2CC)[2])
  }
  plain <- labels()
  for (unit in list(c(A = "kg"), c(A = "kg", C = "m"), list(A = "kg"))) {
    expect_equal(labels(unit = unit), list(A = paste(plain$A, "kg"), B = plain$B))
  }
  expect_equal(labels(unit = "kg"), lapply(plain, paste, "kg"))

  # NULL for a variable means it has no missing codes, not the default ones
  out <- cut_quantile(dat, c("A", "B"), n_groups = 2, missing_codes = list(A = NULL))
  expect_equal(is.na(out$AH2CC[1]), FALSE)
  expect_equal(is.na(out$BH2CC[1]), TRUE)
})
