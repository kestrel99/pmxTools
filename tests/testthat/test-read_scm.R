# A forward-only PsN SCM log with one step and two candidate relationships
local_scm_dir <- function(env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  writeLines(c(
    "Model directory C:/scm/m1",
    "MODEL            TEST     BASE OFV     NEW OFV    TEST OFV (DROP)    GOAL     dDF    SIGNIFICANT PVAL",
    "CLWT-2           PVAL    1000.000   990.000            10.000  >   3.841    1  YES!  0.001565",
    "CLAGE-2          PVAL    1000.000   999.000             1.000  >   3.841    1        0.317311"
  ), file.path(dir, "scmlog.txt"))
  writeLines("", file.path(dir, "short_scmlog.txt"))
  dir
}

test_that("read_scm() parses a forward-only log", {
  res <- read_scm(local_scm_dir())

  expect_named(res, c("forward", "forwardSummary", "forwardP"))
  expect_equal(res$forward$Model, c("CLWT-2", "CLAGE-2"))
  expect_equal(res$forward$Drop, c(10, 1))
  expect_equal(res$forward$Significant, c("1", "0"))
  expect_equal(res$forwardSummary$BestModel, "CLWT-2")
  expect_equal(res$forwardP, signif(1 - stats::pchisq(3.841, df = 1), 2))
})

test_that("read_scm() ignores same-named objects in the global environment", {
  assign("scmb", data.frame(junk = 1), envir = globalenv())
  withr::defer(rm("scmb", envir = globalenv()))

  res <- read_scm(local_scm_dir())

  expect_null(res$backward)
  expect_named(res, c("forward", "forwardSummary", "forwardP"))
})

test_that("plot_scm() output does not depend on same-named global objects", {
  skip_if_not_installed("DiagrammeR")
  dir <- withr::local_tempdir()
  writeLines(c(
    "Model directory C:/scm/m1",
    "MODEL            TEST     BASE OFV     NEW OFV    TEST OFV (DROP)    GOAL     dDF    SIGNIFICANT PVAL",
    "CLWT-2           PVAL    1000.000   990.000            10.000  >   3.841    1  YES!  0.001565",
    "CLAGE-2          PVAL    1000.000   999.000             1.000  >   3.841    1        0.317311",
    "Model directory C:/scm/m2",
    "MODEL            TEST     BASE OFV     NEW OFV    TEST OFV (DROP)    GOAL     dDF    SIGNIFICANT PVAL",
    "CLAGE-2          PVAL     990.000   985.000             5.000  >   3.841    1  YES!  0.025347"
  ), file.path(dir, "scmlog.txt"))
  writeLines("", file.path(dir, "short_scmlog.txt"))

  clean <- plot_scm(dir)
  assign("scm_bwd", "junk", envir = globalenv())
  withr::defer(rm("scm_bwd", envir = globalenv()))
  polluted <- plot_scm(dir)

  expect_s3_class(clean, "grViz")
  expect_equal(polluted$x$diagram, clean$x$diagram)
})

test_that("read_scm() records each step's model directory, whatever the path style", {
  dir <- withr::local_tempdir()
  writeLines(c(
    "Model directory /home/user/scm_run/m1",
    "MODEL            TEST     BASE OFV     NEW OFV    TEST OFV (DROP)    GOAL     dDF    SIGNIFICANT PVAL",
    "CLWT-2           PVAL    1000.000   990.000            10.000  >   3.841    1  YES!  0.001565",
    "Model directory d:\\scm_run\\m2",
    "MODEL            TEST     BASE OFV     NEW OFV    TEST OFV (DROP)    GOAL     dDF    SIGNIFICANT PVAL",
    "CLAGE-2          PVAL     990.000   985.000             5.000  >   3.841    1  YES!  0.025347"
  ), file.path(dir, "scmlog.txt"))
  writeLines("", file.path(dir, "short_scmlog.txt"))

  res <- read_scm(dir)

  expect_equal(res$forward$Dir, c("/home/user/scm_run/m1", "d:\\scm_run\\m2"))
  expect_equal(as.character(res$forward$Step), c("1", "2"))
})

test_that("plot_scm() draws an SCM that stopped after one forward step", {
  skip_if_not_installed("DiagrammeR")

  res <- plot_scm(local_scm_dir())

  expect_s3_class(res, "grViz")
  expect_match(res$x$diagram, "CLWT-2")
  expect_match(res$x$diagram, "CLAGE-2")
})

# A forward/backward log in the format written by PsN. Backward: VRACE is
# eliminated first (larger P-value, despite the larger OFV increase, as it has
# 2 df), then CLAGE. CLWT is kept.
scm_row <- function(model, base, new, goal, ddf, pval, sig = FALSE) {
  failed <- is.na(new)
  paste0(
    sprintf("%-16s", model), " PVAL ", sprintf("%12.5f", base), " ",
    if (failed) "    FAILED" else sprintf("%12.5f", new),
    if (failed) paste0(strrep(" ", 17), "FAILED") else sprintf("%21.5f", base - new),
    "  >", sprintf("%10.5f", goal), sprintf("%5d", ddf),
    sprintf("%14s", if (sig) "YES!  " else ""), pval
  )
}

local_full_scm_dir <- function(env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  header <- paste0("MODEL            TEST    BASE OFV     NEW OFV         TEST OFV (DROP)    GOAL     dDF    SIGNIFICANT PVAL")
  writeLines(c(
    "Model directory /scm/m1", "", header,
    scm_row("CLAGE-2", 1000, 980, 3.8415, 1L, "0.000008", TRUE),
    scm_row("CLWT-2", 1000, 960, 3.8415, 1L, "2.54e-10", TRUE),
    scm_row("VRACE-2", 1000, 992, 5.9915, 2L, "0.018316", TRUE),
    "", "Parameter-covariate relation chosen in this forward step: CL-WT-2",
    "CRITERION              PVAL < 0.05", "--------------------", "",
    "Model directory /scm/m2", "", header,
    scm_row("CLAGE-2", 960, 955, 3.8415, 1L, "0.025347", TRUE),
    scm_row("VRACE-2", 960, 953, 5.9915, 2L, "0.030197", TRUE),
    "", "Parameter-covariate relation chosen in this forward step: CL-AGE-2",
    "CRITERION              PVAL < 0.05", "--------------------", "",
    "Model directory /scm/m3", "", header,
    scm_row("VRACE-2", 955, 948, 5.9915, 2L, "0.030197", TRUE),
    "", "Parameter-covariate relation chosen in this forward step: V-RACE-2",
    "CRITERION              PVAL < 0.05", "--------------------", "",
    "Forward search done. Starting backward search inside forward top level directory",
    "Model directory /scm/b1", "", sub("SIGNIF", "INSIGNIF", header),
    scm_row("CLAGE-1", 948, 953, -6.6349, -1L, "0.025347", TRUE),
    scm_row("CLWT-1", 948, 988, -6.6349, -1L, "2.54e-10"),
    scm_row("VRACE-1", 948, 955, -9.2103, -2L, "0.030197", TRUE),
    "", "Parameter-covariate relation chosen in this backward step: V-RACE-1",
    "CRITERION              PVAL > 0.01", "--------------------", "",
    "Model directory /scm/b2", "", sub("SIGNIF", "INSIGNIF", header),
    scm_row("CLAGE-1", 955, 960, -6.6349, -1L, "0.025347", TRUE),
    scm_row("CLWT-1", 955, 995, -6.6349, -1L, "2.54e-10"),
    "", "Parameter-covariate relation chosen in this backward step: CL-AGE-1",
    "CRITERION              PVAL > 0.01", "--------------------", "",
    "Model directory /scm/b3", "", sub("SIGNIF", "INSIGNIF", header),
    scm_row("CLWT-1", 960, 1000, -6.6349, -1L, "2.54e-10"),
    ""
  ), file.path(dir, "scmlog.txt"))
  writeLines("", file.path(dir, "short_scmlog.txt"))
  dir
}

test_that("read_scm() summarizes the relationships eliminated in the backward search", {
  res <- read_scm(local_full_scm_dir())

  # Nothing was eliminated at the third step
  expect_equal(res$backwardSummary$BestModel, c("VRACE-1", "CLAGE-1"))
  expect_equal(res$backwardSummary$NewOFV, c(955, 960))
  expect_equal(res$forwardSummary$BestModel, c("CLWT-2", "CLAGE-2", "VRACE-2"))
})

test_that("read_scm() finds one P-value criterion for relationships with different df", {
  res <- read_scm(local_full_scm_dir())

  expect_equal(res$forwardP, 0.05)
  expect_equal(res$backwardP, 0.01)
})

test_that("read_scm() handles a backward search that eliminates nothing", {
  dir <- local_full_scm_dir()
  log <- readLines(file.path(dir, "scmlog.txt"))
  start <- grep("Model directory /scm/b1", log)
  writeLines(c(log[1:start], grep("^CLWT-1.* 948.0", log, value = TRUE)), file.path(dir, "scmlog.txt"))

  res <- read_scm(dir)
  expect_equal(nrow(res$backwardSummary), 0)
  expect_named(res$backwardSummary, c("BestModel", "BaseOFV", "NewOFV", "dOFV", "DF"))
  skip_if_not_installed("DiagrammeR")
  expect_s3_class(plot_scm(dir), "grViz")
})

test_that("scm_eliminated() ignores failed models and breaks ties by OFV", {
  steps <- data.frame(
    Step = 1, Model = c("failed", "kept", "worse", "best"), Insignificant = c("0", "0", "1", "1"),
    PVal = c(999, 0.001, 0.03, 0.03), Drop = c(NA, -11, -7, -5)
  )
  expect_equal(scm_eliminated(steps)$Model, "best")
})

test_that("plot_scm() shows every model of each backward step", {
  skip_if_not_installed("DiagrammeR")
  diagram <- plot_scm(local_full_scm_dir())$x$diagram

  id <- function(model) {
    nodes <- strsplit(diagram, '(?=  "[0-9]+" \\[label)', perl = TRUE)[[1]]
    node <- grep(paste0("- Model: ", model, "\n"), nodes, value = TRUE, fixed = TRUE)
    expect_length(node, 1)
    node
  }
  num <- function(model) sub('^[^0-9]*"?([0-9]+)".*', "\\1", id(model))
  expect_edge <- function(from, to) {
    expect_match(diagram, sprintf('"%s"->"%s"', num(from), num(to)), fixed = TRUE)
  }

  # All models of a step hang off the one eliminated at the previous step
  for (to in c("CLAGE-1_B1", "CLWT-1_B1", "VRACE-1_B1")) expect_edge("VRACE-2_F3", to)
  for (to in c("CLAGE-1_B2", "CLWT-1_B2")) expect_edge("VRACE-1_B1", to)
  expect_edge("CLAGE-1_B2", "CLWT-1_B3")

  # The final model is the last elimination, and labels match their models
  expect_match(id("CLAGE-1_B2"), "- Final: 1", fixed = TRUE)
  expect_match(id("CLAGE-1_B2"), "Drop CLAGE-1", fixed = TRUE)
  expect_equal(lengths(regmatches(diagram, gregexpr("- Final: 1", diagram, fixed = TRUE))), 1)
})

test_that("plot_scm() shows models that failed to run", {
  skip_if_not_installed("DiagrammeR")
  dir <- local_full_scm_dir()
  log <- readLines(file.path(dir, "scmlog.txt"))
  log[grep("^VRACE-2 .*1000.0", log)] <- scm_row("VRACE-2", 1000, NA, 5.9915, 2L, "999")
  log[grep("^CLWT-1 .* 955.0", log)] <- scm_row("CLWT-1", 955, NA, -6.6349, -1L, "999")
  writeLines(log, file.path(dir, "scmlog.txt"))

  diagram <- suppressWarnings(plot_scm(dir))$x$diagram
  expect_match(diagram, "Add VRACE-2\nFAILED", fixed = TRUE)
  expect_match(diagram, "Drop CLWT-1\nFAILED", fixed = TRUE)
})

# Edit the log of a local_full_scm_dir()
edit_scm_log <- function(dir, edit) {
  path <- file.path(dir, "scmlog.txt")
  writeLines(edit(readLines(path)), path)
  dir
}

# As local_full_scm_dir(), but VRACE is not significant at the third forward step
local_unselected_scm_dir <- function(env = parent.frame()) {
  edit_scm_log(local_full_scm_dir(env), function(log) {
    log[grep("^VRACE-2 .* 955.0", log)] <- scm_row("VRACE-2", 955, 950, 5.9915, 2L, "0.082085")
    log
  })
}

test_that("read_scm() leaves steps that selected nothing out of forwardSummary", {
  res <- read_scm(local_unselected_scm_dir())

  expect_equal(res$forwardSummary$BestModel, c("CLWT-2", "CLAGE-2"))
  expect_equal(res$forwardSummary$dOFV, c(-40, -5))
  # ... but not out of the list of models tested
  expect_equal(sum(res$forward$Step == 3), 1)
})

test_that("read_scm() and plot_scm() handle a forward search that selects nothing", {
  dir <- local_scm_dir()
  edit_scm_log(dir, function(log) sub("^CLWT-2.*", scm_row("CLWT-2", 1000, 998, 3.8415, 1L, "0.157299"), log))

  res <- read_scm(dir)
  expect_equal(nrow(res$forwardSummary), 0)
  expect_named(res$forwardSummary, c("BestModel", "BaseOFV", "NewOFV", "dOFV", "DF"))

  skip_if_not_installed("DiagrammeR")
  expect_no_warning(plot_scm(dir))
  # Relations included from the start can still be eliminated
  edit_scm_log(dir, function(log) c(
    log, "Forward search done.", "Model directory /scm/b1",
    scm_row("VAGE-1", 1000, 1001, -6.6349, -1L, "0.317311", TRUE)
  ))
  expect_match(plot_scm(dir)$x$diagram, "Drop VAGE-1", fixed = TRUE)
})

test_that("scm_selected() takes the smallest significant P-value, then the best OFV", {
  steps <- data.frame(
    Step = c(1, 1, 1, 2, 2, 3), Model = c("a", "b", "c", "lower OFV", "lower P", "none"),
    Significant = c("1", "1", "0", "1", "1", "0"),
    PVal = c(0, 0, 0.2, 0.0302, 0.0253, 0.3), Drop = c(40, 50, 1, 7, 5, 1)
  )
  expect_equal(scm_selected(steps)$Model, c("b", "lower P"))
})

test_that("read_scm() counts relations accepted in cross-validation as selected", {
  dir <- local_scm_dir()
  edit_scm_log(dir, function(log) sub("YES! ", "XV-ok", log))
  expect_equal(read_scm(dir)$forwardSummary$BestModel, "CLWT-2")
})

test_that("plot_scm() starts the backward search from the last model selected", {
  skip_if_not_installed("DiagrammeR")
  # VRACE had the lowest OFV at step 2, but CLAGE was selected on P-value
  diagram <- plot_scm(local_unselected_scm_dir())$x$diagram

  nodes <- strsplit(diagram, '(?=  "[0-9]+" \\[label)', perl = TRUE)[[1]]
  full <- grep("- FullFwd: 1", nodes, value = TRUE, fixed = TRUE)
  expect_length(full, 1)
  expect_match(full, "- Model: CLAGE-2_F2", fixed = TRUE)
})

test_that("read_scm() numbers the backward steps from 1", {
  res <- read_scm(local_full_scm_dir())
  expect_equal(as.character(res$backward$Step), c("1", "1", "1", "2", "2", "3"))
})
