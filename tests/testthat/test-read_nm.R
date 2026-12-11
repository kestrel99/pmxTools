# Copy the NONMEM XML fixture with its lines transformed by `edit`
local_nm_xml <- function(edit = identity, env = parent.frame()) {
  path <- withr::local_tempfile(fileext = ".xml", .local_envir = env)
  writeLines(edit(readLines(test_path("testData", "runR001.xml"))), path)
  path
}

test_that("read_nm() accepts valid XML regardless of trailing whitespace or line endings", {
  expected <- read_nm(test_path("testData", "runR001.xml"), quiet = TRUE)

  expect_equal(read_nm(local_nm_xml(function(x) c(x, "", "   ")), quiet = TRUE), expected)
  lf <- local_nm_xml()
  writeBin(charToRaw(paste0(paste(readLines(lf), collapse = "\n"), "\n")), lf)
  expect_equal(read_nm(lf, quiet = TRUE), expected)
})

test_that("read_nm() warns and returns NULL for files that are not valid NONMEM XML", {
  expect_warning(res <- read_nm(local_nm_xml(function(x) c("  ", x)), quiet = TRUE), "Invalid XML")
  expect_null(res)

  truncated <- local_nm_xml(function(x) x[seq_len(length(x) - 5)])
  expect_warning(res <- read_nm(truncated, quiet = TRUE), "Invalid XML")
  expect_null(res)

  empty <- withr::local_tempfile(fileext = ".xml")
  file.create(empty)
  expect_warning(res <- read_nm(empty, quiet = TRUE), "Invalid XML")
  expect_null(res)

  other_root <- withr::local_tempfile(fileext = ".xml")
  writeLines(c('<?xml version="1.0"?>', "<results><a>1</a></results>"), other_root)
  expect_warning(res <- read_nm(other_root, quiet = TRUE), "nm:output")
  expect_null(res)
})

test_that("read_nm() reads files whose control stream has non-ASCII or control characters", {
  path <- test_path("testData", "runR001.xml")
  expected <- read_nm(path, quiet = TRUE)
  bytes <- readBin(path, "raw", file.size(path))
  at <- regexpr("BOLUS_1CPT_VCL", rawToChar(bytes), fixed = TRUE)
  with_bytes <- function(inserted) {
    file <- withr::local_tempfile(fileext = ".xml")
    writeBin(append(bytes, as.raw(inserted), after = at - 1), file)
    expect_no_warning(res <- read_nm(file, quiet = TRUE))
    # Nothing else is affected
    expect_equal(res[names(res) != "control_stream"], expected[names(expected) != "control_stream"], ignore_attr = TRUE)
    res$control_stream[[1]]
  }

  expect_match(with_bytes(c(0xc2, 0xb5)), "\u00b5BOLUS_1CPT_VCL", fixed = TRUE)  # UTF-8
  expect_match(with_bytes(0xb5), "\u00b5BOLUS_1CPT_VCL", fixed = TRUE)           # Latin-1
  for (control in c(0x00, 0x01, 0x1a)) {
    expect_equal(with_bytes(control), expected$control_stream[[1]])
  }
})

test_that("read_nm() reads compressed files", {
  path <- test_path("testData", "runR001.xml")
  gz <- withr::local_tempfile(fileext = ".xml.gz")
  con <- gzfile(gz, "wb")
  writeBin(readBin(path, "raw", file.size(path)), con)
  close(con)
  expect_equal(read_nm(gz, quiet = TRUE), read_nm(path, quiet = TRUE))
})

test_that("read_nm() says what is wrong with files it cannot read, and does not keep them open", {
  truncated <- local_nm_xml(function(x) x[seq_len(length(x) - 5)])
  before <- nrow(showConnections())
  expect_warning(read_nm(truncated, quiet = TRUE), "may be incomplete.*read_nmext\\(\\)")
  expect_equal(nrow(showConnections()), before)

  not_xml <- withr::local_tempfile(fileext = ".lst")
  writeLines("Run Start Time", not_xml)
  expect_warning(read_nm(not_xml, quiet = TRUE), "needs the run's .xml file")
})

test_that("read_nm() finds a run's XML file", {
  dir <- withr::local_tempdir()
  file.copy(test_path("testData", "runR001.xml"), file.path(dir, "run1.xml"))
  expected <- read_nm(file.path(dir, "run1.xml"), quiet = TRUE)

  # Beside a folder of the same name
  dir.create(file.path(dir, "run1"))
  expect_equal(read_nm("run1", directory = dir, quiet = TRUE), expected)

  # From the name of another file of the run, whether or not that exists
  expect_equal(read_nm("run1.mod", directory = dir, quiet = TRUE), expected)
  writeLines("Run Start Time", file.path(dir, "run1.lst"))
  expect_equal(read_nm(file.path(dir, "run1.lst"), quiet = TRUE), expected)

  # A run number is not taken for an extension
  expect_warning(res <- read_nm("run1.5", directory = dir, quiet = TRUE), "Could not find file")
  expect_null(res)
})

test_that("read_nm() warns when there is more than one $PROBLEM", {
  two_problems <- local_nm_xml(function(x) {
    start <- grep("<nm:problem ", x)
    end <- grep("</nm:problem>", x)
    append(x, x[start:end], after = end)
  })
  expect_warning(res <- read_nm(two_problems, quiet = TRUE), "2 \\$PROBLEMs")
  expect_equal(get_theta(res), get_theta(read_nm(test_path("testData", "runR001.xml"), quiet = TRUE)))
})

test_that("the get_*() functions explain why they have nothing to report", {
  run <- read_nm(test_path("testData", "runR001.xml"), quiet = TRUE)
  step <- which(names(run$nonmem$problem) == "estimation")
  no_est <- run
  no_est$nonmem$problem <- no_est$nonmem$problem[-step]

  for (get in list(get_theta, get_omega, get_sigma, get_shrinkage, get_probinfo, get_est_table)) {
    expect_error(get(NULL), "`x` is NULL")
    expect_error(get("run1.xml"), "not a NONMEM output object")
    expect_error(get(list(a = 1)), "not a NONMEM output object")
    expect_error(get(no_est), "no results from an estimation step")
  }
  for (get in list(get_theta, get_omega, get_sigma, get_shrinkage, get_probinfo)) {
    for (bad in list(0, 2, 99, 1.5, NA, "1", 1:2)) {
      expect_error(get(run, est.step = bad), "`est.step` must be 1: the NONMEM run has 1 estimation step.", fixed = TRUE)
    }
    expect_equal(get(run, est.step = 1), get(run))
  }

  no_theta <- run
  no_theta$nonmem$problem[[step]]$theta <- NULL
  expect_error(get_theta(no_theta), "no THETA estimates")
})

test_that("the get_*() functions report the estimation step asked for", {
  run <- read_nm(test_path("testData", "runR001.xml"), quiet = TRUE)
  step <- which(names(run$nonmem$problem) == "estimation")
  second <- run$nonmem$problem[step]
  second[[1]]$theta[[1]][[1]] <- "9.5"
  run$nonmem$problem <- append(run$nonmem$problem, second, after = step)

  expect_equal(get_theta(run)[["THETA1"]], 9.5)
  expect_equal(get_theta(run, est.step = 2)[["THETA1"]], 9.5)
  expect_equal(get_theta(run, est.step = 1)[["THETA1"]], 3.98013)
  expect_error(get_theta(run, est.step = 3), "a whole number from 1 to 2: the NONMEM run has 2 estimation steps.", fixed = TRUE)
})
