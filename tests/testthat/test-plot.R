library(vdiffr)

set.seed(740727)

df <- data.frame(wt = c(rnorm(1000, mean=70, sd=15), rnorm(1000,mean=85, sd=20)), 
                 Group=rep(c("Group 1","Group 2"), each=1000))

# SVG snapshots record text metrics from the system "sans" font, which resolves
# differently on macOS (Helvetica) and Windows (Arial) than on the Linux machine
# the snapshots are generated on. Compare figures on Linux only.
test_that("plot_dist", {
  skip_on_os(c("mac", "windows"))
  expect_doppelganger("Single distplot", plot_dist(df[df$Group=="Group 1",], yvar="wt", ylb="Weight (kg)"))
  expect_doppelganger("Conditioned distplot", plot_dist(df, yvar="wt", xvar="Group", ylb="Weight (kg)"))
})

test_that("plot_nmprogress", {
  skip_on_os(c("mac", "windows"))
  expect_doppelganger("Est", plot_nmprogress(fileName = "testData/runR001", fileExt = ".res", metric = "est"))
  expect_doppelganger("Perc", plot_nmprogress(fileName = "testData/runR001", fileExt = ".res"))
})
test_that("plot_dist() does not move points along the y-axis", {
  pdf(NULL)
  withr::defer(dev.off())
  dat <- data.frame(score = rep(1:5, 20))

  built <- ggplot2::ggplot_build(plot_dist(dat, yvar = "score"))
  jittered <- built$data[[which(vapply(built$plot$layers, function(l) inherits(l$position, "PositionJitter"), NA))]]

  expect_equal(as.numeric(jittered$y), dat$score)
})

test_that("plot_dist() shows one distribution per group when the groups are numbers", {
  withr::local_pdf(NULL)
  dat <- data.frame(value = c(1:10, 11:20, 21:30) / 10, dose = rep(c(10, 20, 100), each = 10))

  built <- ggplot2::ggplot_build(plot_dist(dat, yvar = "value", xvar = "dose"))

  boxes <- Filter(function(d) "middle" %in% names(d), built$data)[[1]]
  expect_equal(boxes$middle, c(0.55, 1.55, 2.55))
  expect_equal(built$layout$panel_params[[1]]$x$get_labels(), c("10", "20", "100"))
})

test_that("plot_nmprogress() marks zero change, for percentages only", {
  hline <- function(...) {
    p <- plot_nmprogress(fileName = "testData/runR001", fileExt = ".res", ...)
    Filter(function(l) inherits(l$geom, "GeomHline"), p$layers)
  }
  expect_equal(hline(idlineCol = "blue")[[1]]$aes_params$colour, "blue")
  expect_length(hline(metric = "est"), 0)
})

test_that("plot_nmprogress() stops for input it cannot plot", {
  expect_error(plot_nmprogress("testData/runR001", metric = "percent"), "valid metric")
  dir <- withr::local_tempdir()
  expect_error(plot_nmprogress(file.path(dir, "run1")), "Could not find the raw results file")
  ext <- readLines("testData/runR001.ext")
  writeLines(c(ext, sub("TABLE NO.     1", "TABLE NO.     2", ext, fixed = TRUE)), file.path(dir, "run1.ext"))
  expect_error(plot_nmprogress(file.path(dir, "run1")), "More than one estimation step")
})
