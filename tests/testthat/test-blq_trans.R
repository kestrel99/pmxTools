test_that("estimate_lloq works", {
  expect_equal(estimate_lloq(2), 2)
  expect_equal(estimate_lloq(c(NA, 2)), 2)
  expect_equal(estimate_lloq(c(NA, -1, 2)), 2)
  expect_warning(out <- estimate_lloq(c(NA, -1)),
      regexp="No samples above the lloq, using 1",
      fixed=TRUE
    )
  expect_equal(out, 1)
})

test_that("blq_trans forward and inverse", {
  expect_equal(
    ftrans_blq_linear(lloq=1, multiplier=0.5)(c(0, 2)),
    c(0.5, 2)
  )
  expect_equal(
    ftrans_blq_linear(lloq=2, multiplier=0.5)(c(0, 2)),
    c(1, 2)
  )
  expect_equal(
    ftrans_blq_linear(lloq=3, multiplier=0.8)(c(0, 2)),
    c(2.4, 2.4)
  )

  expect_equal(
    ftrans_blq_log(lloq=1, multiplier=0.5, base=10)(c(0, 2)),
    log10(c(0.5, 2))
  )
  expect_equal(
    ftrans_blq_log(lloq=2, multiplier=0.5)(c(0, 2)),
    log10(c(1, 2))
  )
  expect_equal(
    ftrans_blq_log(lloq=3, multiplier=0.8)(c(0, 2)),
    log10(c(2.4, 2.4))
  )
  expect_equal(
    ftrans_blq_log(lloq=3, multiplier=0.8, base=2)(c(0, 2)),
    log(c(2.4, 2.4), base=2)
  )
  
  expect_equal(
    itrans_blq_linear(0.1)(c(0, 2)),
    c(0.1, 2)
  )
  expect_equal(
    itrans_blq_log(0.1, base=10)(c(-10, 0, 2)),
    c(0.1, 1, 100)
  )
})

test_that("blq breaks", {
  expect_equal(
    breaks_blq_general(lloq=3, breakfun=scales::breaks_extended)(NA_real_, n=5),
    scales::breaks_extended(n=5)(NA_real_),
    info="NA falls back to the normal method (whatever that may be)"
  )
  expect_equal(
    breaks_blq_general(lloq=3, breakfun=scales::breaks_extended)(c(1, NA), n=5),
    3,
    info="All BLQ or NA returns just the lloq"
  )
  expect_equal(
    breaks_blq_general(lloq=3, breakfun=scales::breaks_extended)(c(1:3, 3.0001), n=5),
    scales::breaks_extended(n=5)(c(3, 3.0001)),
    info="If data are only slightly above the LLOQ, then the scales are made from the LLOQ to the top of the data."
  )
  expect_equal(
    breaks_blq_general(lloq=3, breakfun=scales::breaks_extended)(1:100, n=5),
    c(3, 25, 50, 75, 100)
  )
  expect_equal(
    breaks_blq_general(lloq=3, breakfun=scales::breaks_log, trans=log)(1:100, n=5),
    c(3, 10, 30, 100, 300),
    info="The scale is created only on data above the LLOQ (note that the result is different with just scales::breaks_log()(1:100)."
  )
  expect_equal(
    breaks_blq_general(lloq=9, breakfun=scales::breaks_log, trans=log)(1:100, n=5),
    c(9, 30, 100, 300),
    info="Values that are too close together are dropped"
  )
  expect_equal(
    breaks_blq_general(lloq=9, breakfun=scales::breaks_log, trans=log)(c(1, 90:100), n=5),
    c(9, 30, 100, 300),
    info="A single value BLQ will trigger the lloq to be in the scale"
  )
  expect_equal(
    breaks_blq_general(lloq=9, breakfun=scales::breaks_log, trans=log)(90:100, n=5),
    scales::breaks_log(n=5)(90:100),
    info="No data BLQ means that the lloq will not be on the scale"
  )
})

test_that("label_blq works", {
  expect_equal(
    label_blq(lloq=2)(1:3),
    c("<2", "<2", "3"),
    info="lloq_text is imputed as the <LLOQ"
  )
  expect_equal(
    label_blq(lloq=2, lloq_text="BLQ")(1:3),
    c("BLQ", "BLQ", "3"),
    info="lloq_text is imputed as the <LLOQ"
  )
  expect_equal(
    label_blq(lloq=2, lloq_text="BLQ")(2*(1+sqrt(.Machine$double.eps)/2)),
    "BLQ",
    info="lloq_text is used, even if very nearly LLOQ (to allow for machine precision differences)"
  )
})

# The y-axis breaks and labels that ggplot2 draws (those outside the range are NA)
drawn_y_axis <- function(y, transform) {
  p <- ggplot2::ggplot(data.frame(x = seq_along(y), y = y), ggplot2::aes(x, y)) +
    ggplot2::geom_point() +
    ggplot2::scale_y_continuous(transform = transform)
  axis <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y
  drawn <- !is.na(axis$get_breaks())
  list(breaks = axis$get_breaks()[drawn], labels = axis$get_labels()[drawn])
}

test_that("an axis with only BLQ values has a break where they are drawn", {
  skip_if_not_installed("ggplot2", "3.5.0")
  expect_equal(
    drawn_y_axis(c(0, 0, 0), blq_trans(lloq = 1)),
    list(breaks = 0.5, labels = "<1")
  )
  expect_equal(
    drawn_y_axis(c(0, NA, 0.2), blq_trans(lloq = 2, multiplier = 0.8, lloq_text = "BLQ")),
    list(breaks = 1.6, labels = "BLQ")
  )
  expect_equal(
    drawn_y_axis(c(0, 0, 0), blq_log_trans(lloq = 1)),
    list(breaks = log10(0.5), labels = "<1")
  )
  expect_equal(
    drawn_y_axis(c(0, 0, 0), blq_log_trans(lloq = 3, base = 2)),
    list(breaks = log2(1.5), labels = "<3")
  )
})

test_that("breaks_blq_general uses the multiplier only when all values are BLQ", {
  linear <- function(...) breaks_blq_general(lloq = 3, breakfun = scales::breaks_extended, ...)
  expect_equal(linear()(c(1, NA)), 3)
  expect_equal(linear(multiplier = 0.5)(c(1, NA)), 1.5)
  # ggplot2 gives the LLOQ itself as the limits of all-BLQ data
  expect_equal(linear(multiplier = 0.5)(c(3, 3)), 1.5)
  expect_equal(linear(multiplier = 0.5)(1:100), linear()(1:100))
  expect_equal(linear(multiplier = 0.5)(NA_real_), linear()(NA_real_))
})

test_that("breaks_blq_general handles a single break and an LLOQ that is a break", {
  fixed <- function(breaks) function(n, ...) function(x, n) breaks
  expect_equal(breaks_blq_general(lloq = 1, breakfun = fixed(10))(c(0, 10)), c(1, 10))
  expect_equal(breaks_blq_general(lloq = 1, breakfun = fixed(1))(c(0, 10)), 1)
  expect_equal(breaks_blq_general(lloq = 1, breakfun = fixed(c(1, 1.2, 10)), trans = log)(c(0, 10)), c(1, 1.2, 10))
})

test_that("blq_log_trans uses its base for the name and breaks", {
  expect_equal(blq_log_trans(lloq = 1)$name, "blq-log10-1")
  expect_equal(blq_log_trans(lloq = 1, base = 2)$name, "blq-log2-1")
  expect_equal(blq_log_trans(lloq = 1, base = 2)$breaks(c(0, 16)), c(1, 2, 4, 8, 16))
  expect_equal(
    blq_log_trans(lloq = 1)$breaks(c(0, 1000)),
    blq_log_trans(lloq = 1, base = 10)$breaks(c(0, 1000))
  )
  expect_equal(itrans_blq_log(lloq = 0.1)(c(-10, 0, 2)), c(0.1, 1, 100))
})

test_that("values at the LLOQ, exactly or within rounding error, keep the tick at the LLOQ", {
  skip_if_not_installed("ggplot2", "3.5.0")
  for (y in list(c(3, 3), c(3, 3 * (1 + 1e-9)))) {
    axis <- drawn_y_axis(y, blq_trans(lloq = 3))
    expect_equal(axis$breaks[1], 3)
    expect_equal(axis$labels[1], "<3")
  }
  axis <- drawn_y_axis(c(1, 5, 50), blq_log_trans(lloq = 3))
  expect_equal(axis$labels, c("<3", "10", "30"))
})
