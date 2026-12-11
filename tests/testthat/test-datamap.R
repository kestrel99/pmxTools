test_that("datamap converts times from input_unit to time_unit", {
  hours <- data.frame(ID = 1, TIME = c(0, 24, 72), TYPE = c(1, 0, 0))
  days <- transform(hours, TIME = TIME / 24)

  plotted <- function(...) {
    built <- ggplot2::ggplot_build(datamap(..., show_lines = FALSE))
    sort(unlist(lapply(built$data, function(d) as.numeric(d$y))))
  }

  # Input in hours is the default
  expect_equal(plotted(hours), c(0, 1, 3))
  expect_equal(plotted(hours, time_unit = "h"), c(0, 24, 72))

  # Input in days
  expect_equal(plotted(days, input_unit = "d"), c(0, 1, 3))
  expect_equal(plotted(days, input_unit = "d", time_unit = "h"), c(0, 24, 72))

  expect_error(datamap(hours, input_unit = "days"), "should be one of")
})

test_that("datamap() facets by group", {
  dat <- data.frame(
    ID = rep(1:4, each = 3), TIME = rep(c(0, 24, 48), 4), TYPE = rep(c(1, 0, 0), 4),
    ARM = rep(c("x", "y"), each = 6)
  )
  built <- ggplot2::ggplot_build(datamap(dat, group = "ARM"))

  expect_equal(as.character(built$layout$layout$GROUP), c("x", "y"))
  # Every record is plotted once as a point
  points <- Filter(function(d) "shape" %in% names(d), built$data)
  expect_equal(sum(vapply(points, nrow, 1L)), nrow(dat))
})
