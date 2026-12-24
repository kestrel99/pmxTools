library(testthat)
library(pmxTools)

### AUC

test_that("AUC", {
  d <- expand.grid(ID = 1:5, TIME=seq(0,24,by=0.5))
  d <- d[order(d$ID, d$TIME),]
  d$DV <- c(calc_sd_1cmt_linear_bolus(t=seq(0,24,by=0.5), CL=6, V=25, dose=600),
            calc_sd_1cmt_linear_bolus(t=seq(0,24,by=0.5), CL=5.2, V=26, dose=600),
            calc_sd_1cmt_linear_bolus(t=seq(0,24,by=0.5), CL=3, V=27, dose=600),
            calc_sd_1cmt_linear_bolus(t=seq(0,24,by=0.5), CL=4.2, V=30, dose=600),
            calc_sd_1cmt_linear_bolus(t=seq(0,24,by=0.5), CL=9, V=20, dose=600))
  a <- get_auc(d)
  a$AUC <- signif(a$AUC,5)

  expect_equal(a, data.frame(ID=1:5, AUC=c(99.804, 114.530, 186.150, 137.950,  66.946)))
})

test_that("get_auc() keeps subjects apart when their first time is repeated", {
  # A dose record and a predose sample, both at time 0
  d <- data.frame(ID = rep(1:2, each = 3), TIME = c(0, 0, 10, 0, 0, 10), DV = c(0, 10, 10, 0, 20, 20))

  expect_equal(get_auc(d), data.frame(ID = 1:2, AUC = c(100, 200)))
})

test_that("get_auc() uses the last of several records at one time to start the next interval", {
  d <- data.frame(ID = 1, TIME = c(0, 5, 5, 10), DV = c(10, 10, 20, 20))

  expect_equal(get_auc(d)$AUC, 5 * 10 + 5 * 20)
})

test_that("count_na", {
  expect_equal(
    count_na(c(0,5,7,NA,3,3,NA)),
    2,
    info="The function returns the expected answer"
  )
  expect_warning(out <- count_na(c(0,5,7,NA,3,3,NA,NaN,Inf,NaN)), "2 NaN values included in the NA count.")
  expect_equal(out, 4)
  
})

test_that("table_rtf", {
  expect_snapshot(table_rtf(iris))
  
})

test_that("table_rtf() writes tibbles as it does data frames", {
  dat <- data.frame(Variable = c("a", "b"), n = c(1, 2))
  expect_equal(capture.output(table_rtf(tibble::as_tibble(dat))), capture.output(table_rtf(dat)))
})

test_that("get_auc() gives NA for a subject with a single record", {
  d <- data.frame(ID = c("b", "a", "a"), TIME = c(0, 0, 2), DV = c(5, 1, 3))
  expect_equal(get_auc(d), data.frame(ID = c("a", "b"), AUC = c(4, NA)))
  expect_equal(get_auc(d[1, ]), data.frame(ID = "b", AUC = NA_real_))
})

test_that("table_rtf() writes only the header of a table with no rows", {
  rows <- function(dat) sum(grepl("\\row }", capture.output(table_rtf(dat)), fixed = TRUE))
  expect_equal(rows(iris[0, ]), 1)
  expect_equal(rows(iris[1:2, ]), 3)
})

test_that("table_rtf() keeps line breaks within a cell", {
  expect_true("52 (48)\\line [29 ; 67]\\cell " %in% capture.output(table_rtf(data.frame(a = "52 (48)\n[29 ; 67]"))))
})

test_that("table_rtf() restores the output connection after an error", {
  file <- withr::local_tempfile()
  sinks <- sink.number()
  expect_error(table_rtf(data.frame(a = 1), outFile = file, digits = "x"))
  expect_equal(sink.number(), sinks)
  table_rtf(data.frame(a = 1), outFile = file)
  expect_equal(readLines(file), capture.output(table_rtf(data.frame(a = 1))))
})

test_that("fmt_signif() marks only missing values, whatever the number of digits", {
  expect_equal(fmt_signif(c(NA, 2), digits = 11), c("-", "2.0000000000"))
  expect_equal(fmt_signif(-1e9, digits = 3), "-1000000000")
  expect_equal(fmt_signif(c(36.44, 0, NA)), c("36.4", "0.00", "-"))
})

test_that("plot_cor_triangle() needs only column names", {
  R <- matrix(c(1, 0.5, 0.2, 0.5, 1, 0.3, 0.2, 0.3, 1), 3, dimnames = list(NULL, c("WT", "AGE", "HT")))
  named <- R
  rownames(named) <- colnames(R)
  expect_equal(plot_cor_triangle(R)$data, plot_cor_triangle(named)$data)
  expect_equal(plot_cor_triangle(R)$data$r, c(0.5, 0.2, 0.3))
})
