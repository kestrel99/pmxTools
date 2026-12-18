test_that("dgr_table works with new API (named vector)", {
  dat <- data.frame(
    ID = 1:10,
    AGE = c(45, 52, 38, 61, 29, 55, 43, 67, 33, 48),
    SEX = c("M", "F", "M", "M", "F", "F", "M", "F", "M", "F"),
    stringsAsFactors = FALSE
  )

  result <- dgr_table(dat, c(AGE = "Age", SEX = "Sex"))

  expect_s3_class(result, "data.frame")
  expect_equal(ncol(result), 2)
  expect_equal(result$Variable[1], "N")
  expect_equal(result$Total[1], "10")
  expect_true("Age" %in% result$Variable)
  expect_true("- F" %in% result$Variable)
  expect_true("- M" %in% result$Variable)
})

test_that("dgr_table works with backward compatible API", {
  dat <- data.frame(
    ID = 1:10,
    AGE = c(45, 52, 38, 61, 29, 55, 43, 67, 33, 48),
    SEX = c("M", "F", "M", "M", "F", "F", "M", "F", "M", "F"),
    stringsAsFactors = FALSE
  )

  expect_warning(
    result <- dgr_table(dat, c("AGE", "SEX"), c("Age", "Sex")),
    "deprecated"
  )

  expect_s3_class(result, "data.frame")
  expect_equal(ncol(result), 2)
  expect_equal(result$Variable[1], "N")
})

test_that("dgr_table works with grouping", {
  dat <- data.frame(
    ID = 1:10,
    AGE = c(45, 52, 38, 61, 29, 55, 43, 67, 33, 48),
    SEX = c("M", "F", "M", "M", "F", "F", "M", "F", "M", "F"),
    stringsAsFactors = FALSE
  )

  result <- dgr_table(dat, c(AGE = "Age", SEX = "Sex"), by = "SEX")

  expect_equal(ncol(result), 4)
  expect_true("F" %in% names(result))
  expect_true("M" %in% names(result))
  expect_true("Total" %in% names(result))
  expect_equal(result$Variable[1], "N")
})

test_that("dgr_table handles continuous variables correctly", {
  dat <- data.frame(
    ID = 1:10,
    AGE = c(45, 52, 38, 61, 29, 55, 43, 67, 33, 48),
    stringsAsFactors = FALSE
  )

  result <- dgr_table(dat, c(AGE = "Age"))

  age_row <- result$Total[result$Variable == "Age"]
  expect_true(grepl("[", age_row, fixed = TRUE))
  expect_true(grepl("(", age_row, fixed = TRUE))
})

test_that("dgr_table handles categorical variables correctly", {
  dat <- data.frame(
    ID = 1:10,
    SEX = c("M", "F", "M", "M", "F", "F", "M", "F", "M", "F"),
    stringsAsFactors = FALSE
  )

  result <- dgr_table(dat, c(SEX = "Sex"))

  expect_true("- M" %in% result$Variable)
  expect_true("- F" %in% result$Variable)
  expect_true(grepl("50%", result$Total[result$Variable == "- M"]))
  expect_true(grepl("50%", result$Total[result$Variable == "- F"]))
})

test_that("dgr_table handles navars with numeric missing codes", {
  dat <- data.frame(
    ID = 1:5,
    AGE = c(-99, 52, 38, -999, 48),
    stringsAsFactors = FALSE
  )

  result <- dgr_table(dat, c(AGE = "Age"))

  expect_true("Missing" %in% result$Variable)
  expect_true(grepl("40%", result$Total[result$Variable == "Missing"]))
})

test_that("dgr_table handles explicit numeric navars", {
  dat <- data.frame(
    ID = 1:5,
    AGE = c(-99, 52, 38, -999, 48),
    stringsAsFactors = FALSE
  )

  result <- dgr_table(dat, c(AGE = "Age"), navars = c(-99, -999))

  expect_true("Missing" %in% result$Variable)
  expect_true(grepl("40%", result$Total[result$Variable == "Missing"]))
})

test_that("dgr_table handles grouped navars correctly", {
  dat <- data.frame(
    ID = 1:5,
    AGE = c(-99, 52, 38, -999, 48),
    SEX = c("M", "F", "M", "F", "M"),
    stringsAsFactors = FALSE
  )

  result <- dgr_table(dat, c(AGE = "Age"), by = "SEX", navars = c(-99, -999))

  expect_true("Missing" %in% result$Variable)
})

test_that("dgr_table uses arithmetic mean when mtype = mean", {
  dat <- data.frame(
    ID = 1:20,
    AGE = 1:20,
    stringsAsFactors = FALSE
  )

  result_geom <- dgr_table(dat, c(AGE = "Age"), mtype = "geomean")
  result_arith <- dgr_table(dat, c(AGE = "Age"), mtype = "mean")

  age_row_geom <- result_geom$Total[result_geom$Variable == "Age"]
  age_row_arith <- result_arith$Total[result_arith$Variable == "Age"]

  expect_false(identical(age_row_geom, age_row_arith))
})

test_that("dgr_table respects cutoff parameter", {
  dat <- data.frame(
    ID = 1:20,
    SMALL = rep(1:2, each = 10),
    LARGE = 1:20,
    stringsAsFactors = FALSE
  )

  result <- dgr_table(dat, c(SMALL = "Small", LARGE = "Large"), cutoff = 3)

  small_row <- result$Total[result$Variable == "Small"]
  large_row <- result$Total[result$Variable == "Large"]

  expect_false(grepl("[", small_row, fixed = TRUE))
  expect_true(grepl("[", large_row, fixed = TRUE))
})

test_that("dgr_table respects sig parameter", {
  dat <- data.frame(
    ID = 1:10,
    VAL = c(1.11111, 2.22222, 3.33333, 4.44444, 5.55555, 6.66666, 7.77777, 8.88888, 9.99999, 10.10101),
    stringsAsFactors = FALSE
  )

  result_3 <- dgr_table(dat, c(VAL = "Val"), sig = 3)
  result_5 <- dgr_table(dat, c(VAL = "Val"), sig = 5)

  val_row_3 <- result_3$Total[result_3$Variable == "Val"]
  val_row_5 <- result_5$Total[result_5$Variable == "Val"]

  expect_true(nchar(val_row_3) < nchar(val_row_5))
})

test_that("dgr_table handles single row data", {
  dat <- data.frame(
    ID = 1,
    AGE = 45,
    SEX = "M",
    stringsAsFactors = FALSE
  )

  result <- dgr_table(dat, c(AGE = "Age", SEX = "Sex"))

  expect_equal(result$Total[1], "1")
  expect_true("Age" %in% result$Variable)
  expect_true("- M" %in% result$Variable)
})

test_that("dgr_table handles all same values", {
  dat <- data.frame(
    ID = 1:5,
    VAL = rep(100, 5),
    stringsAsFactors = FALSE
  )

  result <- dgr_table(dat, c(VAL = "Value"))

  expect_true("Value" %in% result$Variable)
  expect_true("- 100" %in% result$Variable)
  expect_true(grepl("100", result$Total[result$Variable == "- 100"]))
})

test_that("dgr_table handles grouped continuous variable", {
  dat <- data.frame(
    ID = 1:10,
    AGE = c(45, 52, 38, 61, 29, 55, 43, 67, 33, 48),
    SEX = c("M", "F", "M", "M", "F", "F", "M", "F", "M", "F"),
    stringsAsFactors = FALSE
  )

  result <- dgr_table(dat, c(AGE = "Age"), by = "SEX")

  expect_equal(ncol(result), 4)
  age_row <- result$Total[result$Variable == "Age"]
  expect_true(grepl("[", age_row, fixed = TRUE))
  expect_true(grepl("(", age_row, fixed = TRUE))
})

test_that("dgr_table handles grouped categorical variable", {
  dat <- data.frame(
    ID = 1:10,
    SEX = c("M", "F", "M", "M", "F", "F", "M", "F", "M", "F"),
    GRP = rep(c("A", "B"), each = 5),
    stringsAsFactors = FALSE
  )

  result <- dgr_table(dat, c(SEX = "Sex"), by = "GRP")

  expect_equal(ncol(result), 4)
  expect_true("A" %in% names(result))
  expect_true("B" %in% names(result))
})

test_that("dgr_table handles empty groups", {
  dat <- data.frame(
    ID = 1:5,
    VAL = c(10, 20, 30, 40, 50),
    GRP = c("A", "A", "B", "B", "B"),
    stringsAsFactors = FALSE
  )

  result <- dgr_table(dat, c(VAL = "Value"), by = "GRP")

  expect_equal(ncol(result), 4)
  expect_true("A" %in% names(result))
  expect_true("B" %in% names(result))
})

test_that("dgr_table groups by a factor, keeping its level order", {
  dat <- data.frame(
    ID = 1:9,
    WT = c(60, 72, 85, 55, 90, 77, 68, 81, 74),
    SEX = c("M", "F", "M", "M", "F", "F", "M", "F", "M"),
    DOSE = factor(rep(c("Low", "Mid", "High"), each = 3),
                  levels = c("Low", "Mid", "High"))
  )

  result <- dgr_table(dat, c(WT = "Weight", SEX = "Sex"), by = "DOSE", cutoff = 3)

  expect_equal(names(result), c("Variable", "Low", "Mid", "High", "Total"))
  expect_equal(unlist(result[1, -1]), c(Low = "3", Mid = "3", High = "3", Total = "9"))
  expect_false(anyNA(as.matrix(result)))
  wt <- result[result$Variable == "Weight", ]
  expect_true(startsWith(wt$Low, "72 "))
  expect_true(startsWith(wt$High, "74 "))
})

test_that("dgr_table groups by a numeric column, in numeric order", {
  dat <- data.frame(
    ID = 1:6,
    WT = c(60, 72, 85, 55, 90, 77),
    DOSE = c(100, 25, 100, 25, 300, 300)
  )

  result <- dgr_table(dat, c(WT = "Weight"), by = "DOSE", cutoff = 3)

  expect_equal(names(result), c("Variable", "25", "100", "300", "Total"))
  expect_equal(unlist(result[1, -1]), c(`25` = "2", `100` = "2", `300` = "2", Total = "6"))
  expect_false(anyNA(as.matrix(result)))
})

test_that("dgr_table treats navars as missing within groups", {
  dat <- data.frame(
    ID = 1:6,
    WT = c(60, 72, -99, 55, 90, 77),
    GRP = c("A", "A", "A", "B", "B", "B")
  )

  result <- dgr_table(dat, c(WT = "Weight"), by = "GRP", cutoff = 3)
  wt <- result[result$Variable == "Weight", ]

  expect_true(grepl("[60 ; 72] {1}", wt$A, fixed = TRUE))
  expect_true(grepl("{1}", wt$Total, fixed = TRUE))
})

test_that("dgr_table reports missing grouping values as a Missing column", {
  dat <- data.frame(
    ID = 1:5,
    SEX = c("M", "F", "M", "F", "M"),
    GRP = c("A", "A", NA, "B", "B")
  )

  result <- dgr_table(dat, c(SEX = "Sex"), by = "GRP")

  expect_equal(names(result), c("Variable", "A", "B", "Missing", "Total"))
  expect_equal(result$Missing[1], "1")
})

test_that("dgr_table backward compatible API summarizes the right columns", {
  dat <- data.frame(
    ID = 1:4,
    SEX = c("M", "F", "M", "M")
  )

  expect_warning(result <- dgr_table(dat, "SEX", "Sex"), "deprecated")
  expect_true("Sex" %in% result$Variable)
  expect_true(grepl("75%", result$Total[result$Variable == "- M"]))
})

test_that("dgr_table stops on unknown columns", {
  dat <- data.frame(ID = 1:3, AGE = c(30, 40, 50))
  expect_error(dgr_table(dat, c(WEIGHT = "Weight")), "not found")
  expect_error(dgr_table(dat, c(AGE = "Age"), by = "ARM"), "not found")
})

test_that("dgr_table() counts missing categorical values within groups", {
  dat <- data.frame(
    ID = 1:8,
    ARM = rep(c("A", "B"), each = 4),
    SEX = c("M", "F", NA, "-99", "M", "M", "F", NA)
  )

  result <- dgr_table(dat, c(SEX = "Sex"), by = "ARM")
  missing <- result[result$Variable == "Missing", ]

  expect_equal(missing$A, "2 (50%)")
  expect_equal(missing$B, "1 (25%)")
  expect_equal(missing$Total, "3 (37.5%)")
  # The ungrouped table agrees with the Total column
  expect_equal(result$Total, dgr_table(dat, c(SEX = "Sex"))$Total)
})

test_that("dgr_table() uses the labels in a named 'fields' when 'names' is also given", {
  dat <- data.frame(ID = 1:4, AGE = c(30, 40, 50, 60), SEX = c("M", "F", "M", "M"))
  expected <- dgr_table(dat, c(AGE = "Age (y)", SEX = "Sex"), cutoff = 3)

  for (names in list(c("A", "S"), "A", character(0))) {
    expect_warning(result <- dgr_table(dat, c(AGE = "Age (y)", SEX = "Sex"), names, cutoff = 3),
                   "ignoring 'names'")
    expect_equal(result, expected)
  }
})

test_that("dgr_table() uses an unnamed element of 'fields' as both column and label", {
  dat <- data.frame(ID = 1:4, AGE = c(30, 40, 50, 60), SEX = c("M", "F", "M", "M"))

  result <- dgr_table(dat, c(AGE = "Age", "SEX"), cutoff = 3)

  expect_equal(result, dgr_table(dat, c(AGE = "Age", SEX = "SEX"), cutoff = 3))
})

test_that("dgr_table() labels a variable by its column name when its label is missing", {
  dat <- data.frame(ID = 1:4, AGE = c(30, 40, 50, 60), SEX = c("M", "F", "M", "M"))

  expect_warning(legacy <- dgr_table(dat, c("AGE", "SEX"), c("Age", NA), cutoff = 3), "deprecated")
  expect_equal(legacy$Variable[c(2, 3)], c("Age", "SEX"))
  expect_equal(dgr_table(dat, c(AGE = "", SEX = "Sex"), cutoff = 3)$Variable[2], "AGE")
})

test_that("dgr_table() backward compatible API gives the same table as the named form", {
  dat <- data.frame(
    ID = 1:8, AGE = c(30, 40, 50, 60, 70, -99, 45, 55), SEX = c("M", "F", "M", "M", NA, "F", "F", "M"),
    ARM = rep(c("A", "B"), 4)
  )

  expect_warning(legacy <- dgr_table(dat, c("AGE", "SEX"), c("Age", "Sex"), 3, 2, "ARM"), "deprecated")
  expect_equal(legacy, dgr_table(dat, c(AGE = "Age", SEX = "Sex"), cutoff = 3, sig = 2, by = "ARM"))
})

test_that("dgr_table() takes the geometric mean of positive values only", {
  dat <- data.frame(ID = 1:6, CONC = c(0, -1, 2, 8, 4, 16), ARM = c("A", "A", "B", "B", "B", "B"))

  result <- dgr_table(dat, c(CONC = "Conc"), by = "ARM", cutoff = 3)
  conc <- result[result$Variable == "Conc", ]

  # Median and range are of all values
  expect_equal(conc$Total, "3 (5.66)\n[-1 ; 16]")
  expect_equal(conc$A, "-0.5 (NA)\n[-1 ; 0]")
  expect_equal(conc$B, "6 (5.66)\n[2 ; 16]")
})

