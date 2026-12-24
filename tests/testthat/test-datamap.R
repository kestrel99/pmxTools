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

test_that("datamap() stops for an unknown time_unit", {
  dat <- data.frame(ID = 1, TIME = c(0, 24), TYPE = c(1, 0))
  for (unit in list("hours", NA, NULL, c("d", "h"))) {
    expect_error(datamap(dat, time_unit = unit), "`time_unit` must be")
  }
})

test_that("datamap() draws lines for every event type that asks for them", {
  dat <- data.frame(ID = 1, TIME = c(0, 24, 48, 72, 96), TYPE = c(1, 0, 0, 2, 2))
  events <- list(
    dose = list(value = 1, line = FALSE), pk = list(value = 0, line = TRUE), pd = list(value = 2, line = TRUE)
  )
  lines_drawn <- function(...) {
    layers <- datamap(dat, events = events, ...)$layers
    sum(vapply(layers, function(l) inherits(l$geom, "GeomLine"), NA))
  }
  expect_equal(lines_drawn(), 2)
  expect_equal(lines_drawn(show_lines = FALSE), 0)
})
