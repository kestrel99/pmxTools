library(testthat)

test_that("read_nm", {
  expect_snapshot(read_nm("testData/runR001.xml"))

})

test_that("rnm", {
  expect_snapshot(rnm(index = "001", prefix="runR", pathNM = "testData", ext=".res", extmod = ".ctl"))
  
})

test_that("read_nmcov", {
  expect_snapshot(read_nmcov("testData/runR001.cov"))
  
})

test_that("read_nmext", {
  expect_snapshot(read_nmext("testData/runR001.ext"))
  
})


nm1 <- read_nm("testData/runR001.xml", quiet = T)

test_that("get_theta", {
  expect_equal(
    get_theta(nm1),
    c(THETA1=3.980130, THETA2=68.219400, THETA3=0.199472),
    info="The function returns the expected answer"
  )
  expect_equal(
    get_theta(nm1, output="se"),
    c(THETA1=0.09897590, THETA2=1.92949000, THETA3=0.00280475),
    info="The function returns the expected answer"
  )
  expect_equal(
    get_theta(nm1, output="rse"),
    c(THETA1=2.48675, THETA2=2.82836, THETA3=1.40609),
    info="The function returns the expected answer"
  )
  expect_equal(
    get_theta(nm1, output="95ci", sigdig = 3),
    c(THETA1="3.79-4.17", THETA2="64.4-72.0", THETA3="0.194-0.205"),
    info="The function returns the expected answer"
  )
  expect_equal(
    get_theta(nm1, output="all", sigdig = 4),
    list(
      Theta = c(THETA1=3.9800, THETA2=68.2200, THETA3=0.1995),
      ThetaSE = c(THETA1=0.098980, THETA2=1.929000, THETA3=0.002805),
      ThetaRSE = c(THETA1=2.487, THETA2=2.828, THETA3=1.406),
      Theta95CI = c(THETA1="3.786-4.174", THETA2="64.44-72.00", THETA3="0.1940-0.2050")
    ),
    info="The function returns the expected answer"
  )
})

test_that("get_theta() reports no uncertainty for fixed THETAs", {
  fixed <- nm1
  step <- which(names(fixed$nonmem$problem) == "estimation")
  fixed$nonmem$problem[[step]]$thetase[[2]] <- list("1.000000000000000E+10")

  expect_equal(is.na(get_theta(fixed, "se")), c(THETA1 = FALSE, THETA2 = TRUE, THETA3 = FALSE))
  expect_equal(is.na(get_theta(fixed, "rse")), c(THETA1 = FALSE, THETA2 = TRUE, THETA3 = FALSE))
  expect_equal(is.na(get_theta(fixed, "95ci")), c(THETA1 = FALSE, THETA2 = TRUE, THETA3 = FALSE))
  all <- get_theta(fixed, "all")
  expect_equal(all$ThetaSE[["THETA2"]], NA_real_)
  expect_equal(all$ThetaRSE[["THETA2"]], NA_real_)
  expect_equal(all$Theta95CI[["THETA2"]], NA_character_)
  expect_equal(all$Theta, get_theta(nm1))
  expect_true(is.na(get_est_table(fixed)$CI95[2]))
})

test_that("get_omega", {
  expect_equal(
    get_omega(nm1),
    matrix(data=c(0.0715555,0.0000000,0.0000000,0.0921585), nrow = 2, ncol = 2,
           dimnames = list(c("OMEGA1","OMEGA2"), c("OMEGA1","OMEGA2"))),
    info="The function returns the expected answer"
  )
  expect_equal(
    get_omega(nm1, output="se"),
    matrix(data=c(0.00912817,NA,NA,0.0122009), nrow = 2, ncol = 2,
           dimnames = list(c("OMEGA1","OMEGA2"), c("OMEGA1","OMEGA2"))),
    info="The function returns the expected answer"
  )
  expect_equal(
    get_omega(nm1, output="rse"),
    matrix(data=c(12.7568,NA,NA,13.239), nrow = 2, ncol = 2,
           dimnames = list(c("OMEGA1","OMEGA2"), c("OMEGA1","OMEGA2"))),
    info="The function returns the expected answer"
  )
  expect_equal(
    get_omega(nm1, output="cor"),
    matrix(data=c(0.267499,0,0,0.303576), nrow = 2, ncol = 2,
           dimnames = list(c("OMEGA1","OMEGA2"), c("OMEGA1","OMEGA2"))),
    info="The function returns the expected answer"
  )
  expect_equal(
    get_omega(nm1, output="cse"),
    matrix(data=c(0.0170621,NA,NA,0.0200952), nrow = 2, ncol = 2,
           dimnames = list(c("OMEGA1","OMEGA2"), c("OMEGA1","OMEGA2"))),
    info="The function returns the expected answer"
  )
  expect_equal(
    get_omega(nm1, output="95ci", sigdig = 3),
    matrix(data=c("0.0537-0.0894",NA,NA,"0.0682-0.116"), nrow = 2, ncol = 2,
           dimnames = list(c("OMEGA1","OMEGA2"), c("OMEGA1","OMEGA2"))),
    info="The function returns the expected answer"
  )
  expect_equal(
    get_omega(nm1, output="all", sigdig = 4),
    list(
      Omega = matrix(data=c(0.07156,0.0000000,0.0000000,0.09216), nrow = 2, ncol = 2,
                     dimnames = list(c("OMEGA1","OMEGA2"), c("OMEGA1","OMEGA2"))),
      OmegaSE = matrix(data=c(0.009128,NA,NA,0.0122), nrow = 2, ncol = 2,
                       dimnames = list(c("OMEGA1","OMEGA2"), c("OMEGA1","OMEGA2"))),
      OmegaRSE = matrix(data=c(12.76,NA,NA,13.24), nrow = 2, ncol = 2,
                        dimnames = list(c("OMEGA1","OMEGA2"), c("OMEGA1","OMEGA2"))),
      Omega95CI = matrix(data=c("0.05366-0.08945",NA,NA,"0.06824-0.1161"), nrow = 2, ncol = 2,
                         dimnames = list(c("OMEGA1","OMEGA2"), c("OMEGA1","OMEGA2"))),
      OmegaCorrelation = matrix(data=c(0.2675,0,0,0.3036), nrow = 2, ncol = 2,
                       dimnames = list(c("OMEGA1","OMEGA2"), c("OMEGA1","OMEGA2"))),
      OmegaCorrelationSE = matrix(data=c(0.01706,NA,NA,0.0201), nrow = 2, ncol = 2,
                        dimnames = list(c("OMEGA1","OMEGA2"), c("OMEGA1","OMEGA2")))
    ),
    info="The function returns the expected answer"
  )
})

test_that("get_shrinkage", {
  expect_equal(
    get_shrinkage(nm1),
    c(ETA1=1.37, ETA2=1.46),
    info="The function returns the expected answer"
  )
  expect_equal(
    get_shrinkage(nm1,output = "epsilon"),
    c(EPS1=5.22),
    info="The function returns the expected answer"
  )
  expect_equal(
    get_shrinkage(nm1,output = "all"),
    list(
      etasd = c(ETA1=1.37, ETA2=1.46),
      etavr = c(ETA1=2.73, ETA2=2.90),
      epsilonsd = c(EPS1=5.22),
      epsilonvr = c(EPS1=10.2)
    ),
    info="The function returns the expected answer"
  )
  expect_equal(
    get_shrinkage(nm1, type = "vr", sigdig = 4),
    c(ETA1=2.725, ETA2=2.902),
    info="The function returns the expected answer"
  )
  expect_equal(
    get_shrinkage(nm1,output = "epsilon", type = "vr", sigdig = 4),
    c(EPS1=10.17),
    info="The function returns the expected answer"
  )

})

test_that("get_est_table", {
  expect_snapshot(
    get_est_table(nm1, thetaLabels = c("CL","V","KA"), omegaLabels = c("CL","V"), sigmaLabels = "Residual"),
  )
})

test_that("get_theta(), get_omega() and get_sigma() work without a covariance step", {
  no_cov <- nm1
  step <- which(names(no_cov$nonmem$problem) == "estimation")
  no_cov$nonmem$problem[[step]][c("thetase", "omegase", "sigmase", "omegacse", "sigmacse")] <- NULL
  getters <- list(get_theta, get_omega, get_sigma)

  for (get in getters) {
    # Estimates need no standard errors
    expect_no_warning(est <- get(no_cov))
    expect_equal(est, get(nm1))

    for (output in c("se", "rse", "95ci")) {
      expect_warning(res <- get(no_cov, output), "No standard errors")
      expect_true(all(is.na(res)), info = output)
      expect_equal(attributes(res), attributes(get(nm1, output)), info = output)
    }

    expect_warning(all <- get(no_cov, "all"), "No standard errors")
    full <- get(nm1, "all")
    expect_named(all, names(full))
    uncertain <- grepl("SE$|95CI$", names(all))
    expect_equal(all[!uncertain], full[!uncertain])
    expect_true(all(is.na(unlist(all[uncertain]))))
  }
  for (get in getters[-1]) {
    expect_no_warning(cor <- get(no_cov, "cor"))
    expect_equal(cor, get(nm1, "cor"))
    expect_warning(cse <- get(no_cov, "cse"), "No standard errors")
    expect_true(all(is.na(cse)))
  }
})

test_that("get_est_table() works without a covariance step", {
  no_cov <- nm1
  step <- which(names(no_cov$nonmem$problem) == "estimation")
  no_cov$nonmem$problem[[step]][c("thetase", "omegase", "sigmase", "omegacse", "sigmacse")] <- NULL

  expect_warning(tab <- get_est_table(no_cov), "No standard errors found")

  full <- get_est_table(nm1)
  expect_equal(tab[c("Parameter", "Estimate", "Shrinkage")], full[c("Parameter", "Estimate", "Shrinkage")])
  expect_true(all(is.na(tab$RSE)))
  expect_true(all(is.na(tab$CI95)))
  expect_no_warning(get_est_table(nm1))
})

test_that("get_probinfo", {
  expect_snapshot(
    get_probinfo(nm1),
  )
})

test_that("sample_uncertainty", {
  # `sample_uncert()` draws via `MASS::mvrnorm()`, which eigendecomposes the
  # covariance matrix. THETA4 and OMEGA(2,1) are fixed, so that matrix is
  # singular and the eigenvectors spanning its null space are LAPACK-dependent:
  # the individual draws differ between Linux, macOS and Windows for the same
  # seed. Pin down the distribution being sampled from instead of the draws.
  mu <- c(3.98013, 68.2194, 0.199472, 1, 0.0715555, 0, 0.0921585)
  sigma <- sqrt(diag(read_nmcov("testData/runR001.cov", quiet = TRUE)))
  n <- 5000
  samp <- sample_uncert("testData/runR001.xml", n = n, seed = 740727)

  expect_named(samp, c("THETA1", "THETA2", "THETA3", "SIGMA(1,1)", "OMEGA(1,1)", "OMEGA(2,1)", "OMEGA(2,2)"))
  expect_equal(nrow(samp), n)
  # Zero variance in the covariance matrix, so every draw is the estimate. The
  # eigendecomposition leaves rounding noise around 1e-10 on macOS, so compare
  # with a tolerance rather than requiring a single unique value.
  expect_equal(samp$`SIGMA(1,1)`, rep(mu[4], n), tolerance = 1e-6)
  expect_equal(samp$`OMEGA(2,1)`, rep(mu[6], n), tolerance = 1e-6)
  # Ratios rather than raw values so that the tolerance applies per parameter
  # rather than being swamped by V2, which is three orders of magnitude larger.
  varies <- sigma > 0
  expect_equal(
    unname(colMeans(samp)[varies] / mu[varies]),
    rep(1, sum(varies)),
    tolerance = 0.02
  )
  expect_equal(
    unname(apply(samp, 2, stats::sd)[varies] / sigma[varies]),
    rep(1, sum(varies)),
    tolerance = 0.05
  )
})

test_that("sample_omega", {
  expect_snapshot(sample_omega("testData/runR001.xml", n=50, seed=740727))
})

test_that("sample_sigma", {
  expect_snapshot(sample_sigma("testData/runR001.xml", n=50, seed=740727))
})


test_that("rnm() leaves same-named objects in the global environment alone", {
  for (nm in c("THETA", "ETAD", "EPSD")) assign(nm, paste("user", nm), envir = globalenv())
  withr::defer(rm(list = c("THETA", "ETAD", "EPSD"), envir = globalenv()))

  res <- rnm(index = "001", prefix = "runR", pathNM = test_path("testData"), ext = ".res", extmod = ".ctl")

  expect_equal(get("THETA", envir = globalenv()), "user THETA")
  expect_equal(get("ETAD", envir = globalenv()), "user ETAD")
  expect_equal(get("EPSD", envir = globalenv()), "user EPSD")
  expect_s3_class(res$Theta, "data.frame")
})

test_that("sample_uncert() matches estimates to the covariance matrix by parameter name", {
  dir <- withr::local_tempdir()
  file.copy(test_path("testData", "runR001.xml"), file.path(dir, "run1.xml"))
  # Swap THETA1 and THETA2 in both dimensions of the covariance matrix
  cov <- read_nmcov(test_path("testData", "runR001.cov"), quiet = TRUE)
  perm <- c(2, 1, 3:7)
  cov <- cov[perm, perm]
  body <- vapply(seq_len(nrow(cov)), function(i) {
    paste(c(sprintf("%-12s", rownames(cov)[i]), sprintf("%12.5E", cov[i, ])), collapse = " ")
  }, character(1))
  writeLines(c("TABLE NO.     1: First Order", paste(c(" NAME       ", sprintf("%12s", colnames(cov))), collapse = " "), body),
             file.path(dir, "run1.cov"))

  samp <- suppressMessages(sample_uncert(file.path(dir, "run1.xml"), n = 2000, seed = 1))

  expect_equal(names(samp)[1:2], c("THETA2", "THETA1"))
  expect_equal(mean(samp$THETA1), 3.98013, tolerance = 0.01)
  expect_equal(mean(samp$THETA2), 68.2194, tolerance = 0.01)
})

test_that("sample_uncert() returns one row for a single draw", {
  samp <- suppressMessages(sample_uncert(test_path("testData", "runR001.xml"), n = 1, seed = 1))
  expect_equal(dim(samp), c(1, 7))
  expect_equal(names(samp)[1], "THETA1")
})

test_that("rnm() works without the shrinkage file, control stream or covariance step", {
  dir <- withr::local_tempdir()
  run <- function() rnm("001", prefix = "runR", pathNM = dir, ext = ".res", extmod = ".ctl")
  file.copy(Sys.glob("testData/runR001.*"), dir)
  full <- run()

  file.remove(file.path(dir, "runR001.ctl"))
  expect_warning(no_ctl <- run(), "Could not find the control stream")
  expect_equal(no_ctl$Theta$Parameter, c("THETA1", "THETA2", "THETA3"))
  expect_equal(no_ctl$Theta$Estimate, full$Theta$Estimate)
  file.copy("testData/runR001.ctl", dir)

  file.remove(file.path(dir, "runR001.shk"))
  expect_warning(no_shk <- run(), "Could not find the shrinkage file")
  expect_equal(dim(no_shk$Eta), dim(full$Eta))
  expect_equal(no_shk$Eta$SE, full$Eta$SE)
  expect_true(all(is.na(no_shk$Eta$Shrinkage)))
  expect_true(all(is.na(no_shk$Epsilon$Shrinkage)))

  file.remove(file.path(dir, c("runR001.cov", "runR001.cor")))
  ext <- file.path(dir, "runR001.ext")
  writeLines(grep("^ *-100000000[1-9]", readLines(ext), value = TRUE, invert = TRUE), ext)
  no_cov <- suppressWarnings(run())
  expect_equal(no_cov$Theta$Estimate, full$Theta$Estimate)
  expect_true(all(is.na(no_cov$Theta$SE)))
})

test_that("get_est_table() uses sigdig", {
  tab <- get_est_table(nm1, sigdig = 5)

  expect_equal(tab$Estimate[1:3], as.numeric(get_theta(nm1, sigdig = 5)))
  expect_equal(tab$RSE[1:3], as.numeric(get_theta(nm1, "rse", sigdig = 5)))
  expect_equal(tab$CI95[1:3], unname(get_theta(nm1, "95ci", sigdig = 5)))
  expect_equal(tab$Shrinkage[4], as.character(get_shrinkage(nm1, sigdig = 5)[[1]]))
})

test_that("get_probinfo() counts OMEGAs and SIGMAs and reports run times", {
  info <- get_probinfo(nm1)
  expect_equal(info$prob_info$nOMEGA, 2)
  expect_equal(info$prob_info$nSIGMA, 1)
  expect_equal(info$prob_times$startTime, unlist(nm1$start_datetime))
  # From 17:29:28.815 to 17:29:31.574
  expect_equal(info$prob_times$elapsedTime, 2.759)
  expect_equal(info$prob_times$cpuTime, 7.266)

  # A run past midnight
  late <- nm1
  late$start_datetime <- list("2021-02-04T23:59:50.000")
  late$stop_datetime <- list("2021-02-05T00:00:15.500")
  expect_equal(get_probinfo(late)$prob_times$elapsedTime, 25.5)
})

test_that("sample_omega() and sample_sigma() return one row when n = 1", {
  for (sampler in list(sample_omega, sample_sigma)) {
    one <- suppressMessages(sampler("testData/runR001.xml", n = 1, seed = 1))
    many <- suppressMessages(sampler("testData/runR001.xml", n = 3, seed = 1))
    expect_equal(nrow(one), 1)
    expect_named(one, names(many))
  }
})

test_that("the OFV of SAEM and Bayes runs is read", {
  dir <- withr::local_tempdir()
  file.copy(Sys.glob("testData/runR001.*"), dir)
  ext <- file.path(dir, "runR001.ext")
  original <- readLines(ext)

  for (column in c("SAEMOBJ", "MCMCOBJ")) {
    writeLines(sub(" OBJ *$", paste0(" ", column), original), ext)
    expect_equal(read_nmext("runR001", ".res", directory = dir, quiet = TRUE)$OFV, -4126.11481640313)
    expect_equal(rnm("001", prefix = "runR", pathNM = dir, ext = ".res", extmod = ".ctl")$OFV, -4126.11481640313)
  }
})

test_that("rnm() gives each EPS its own shrinkage", {
  dir <- withr::local_tempdir()
  file.copy(file.path("testData", paste0("runR001.", c("res", "ctl", "ext", "shk"))), dir)
  # Add SIGMA(2,1) and SIGMA(2,2) to the run
  ext <- file.path(dir, "runR001.ext")
  lines <- readLines(ext)
  header <- grepl("ITERATION +THETA1", lines)
  lines[header] <- sub("SIGMA(1,1)", "SIGMA(1,1) SIGMA(2,1) SIGMA(2,2)", lines[header], fixed = TRUE)
  values <- grepl("^ +-?[0-9]", lines)
  lines[values] <- sub("^( *(\\S+ +){5})", "\\1 0.0 0.5 ", lines[values])
  writeLines(lines, ext)
  shk <- file.path(dir, "runR001.shk")
  original <- sub("5.22027E+00  0.00000E+00", "5.22027E+00  7.50000E+00", readLines(shk), fixed = TRUE)
  writeLines(original, shk)
  run <- function() suppressWarnings(rnm("001", prefix = "runR", pathNM = dir, ext = ".res", extmod = ".ctl"))

  res <- run()
  expect_equal(res$Epsilon$Estimate, c(1, 0.5))
  expect_equal(res$Epsilon$Shrinkage, c(5.22027, 7.5))
  expect_named(res$EpsString[5], "100*sqrt(Sigma)")
  expect_equal(res$EpsString$Shrinkage, c("5.2%", "7.5%"))
  expect_equal(res$Eta$Shrinkage, c(1.37216, 1.46175))

  # An EPS without a value does not take another's place
  writeLines(sub("5.22027E+00", "0.00000E+00", original, fixed = TRUE), shk)
  expect_equal(run()$Epsilon$Shrinkage, c(NA, 7.5))

  # A mixture model has a shrinkage for each subpopulation
  pop2 <- sub("^( +[0-9]+ +)1 ", "\\12 ", original[-(1:2)])
  pop2 <- sub("5.22027E+00", "6.00000E+00", pop2, fixed = TRUE)
  writeLines(c(original, pop2), shk)
  mix <- run()
  expect_equal(unname(as.list(mix$Epsilon[6:7])), list(c(5.22027, 7.5), c(6, 7.5)))
  expect_named(mix$EpsString[6:7], c("Shrink Pop1", "Shrink Pop2"))
  expect_named(mix$EtaString[6:7], c("Shrink Pop1", "Shrink Pop2"))
})

test_that("read_nm_all(quiet = TRUE) prints no messages", {
  dir <- withr::local_tempdir()
  file.copy(Sys.glob("testData/runR001.*"), dir)
  writeLines(c("TABLE NO.  1", " ID TIME DV", " 1 0 0", " 1 1 5"), file.path(dir, "sdtab001"))

  expect_no_message(
    res <- suppressWarnings(read_nm_all("001", run_prefix = "runR", directory = dir, quiet = TRUE, fileExt = ".res"))
  )
  expect_equal(res$tables$DV, c(0, 5))
})

test_that("confidence intervals are NA for fixed OMEGAs and SIGMAs, whatever the separator", {
  for (sep in c("-", ", ")) {
    expect_identical(get_sigma(nm1, "95ci", sep = sep)[1, 1], NA_character_)
    expect_identical(get_sigma(nm1, "all", sep = sep)$Sigma95CI[1, 1], NA_character_)
    omega <- get_omega(nm1, "95ci", sep = sep, sigdig = 3)
    expect_identical(omega[1, 2], NA_character_)
    expect_identical(omega[1, 1], paste("0.0537", "0.0894", sep = sep))
    expect_identical(get_omega(nm1, "all", sep = sep)$Omega95CI[2, 1], NA_character_)
  }
  # A single OMEGA or SIGMA without <row> elements
  step <- which(names(nm1$nonmem$problem) == "estimation")
  scalar <- nm1
  scalar$nonmem$problem[[step]][c("omega", "sigma")] <- list(list("0.5"), list("0.5"))
  scalar$nonmem$problem[[step]][c("omegase", "omegac", "omegacse", "sigmase", "sigmac", "sigmacse")] <- rep(list(list("1.0E+10")), 6)
  expect_identical(get_omega(scalar, "95ci")[1, 1], NA_character_)
  expect_identical(get_sigma(scalar, "95ci")[1, 1], NA_character_)
  expect_identical(get_omega(scalar, "all")$Omega95CI, NA_character_)
  expect_identical(get_sigma(scalar, "all")$Sigma95CI, NA_character_)
})

test_that("get_probinfo() uses absolute eigenvalues and allows a missing covariance option", {
  step <- which(names(nm1$nonmem$problem) == "estimation")
  run <- nm1
  run$nonmem$problem[[step]]$eigenvalues <- list("-2", "0.001", "10")
  expect_equal(get_probinfo(run)$est_info$condition_number, 10000)
  run$nonmem$problem[[step]]$eigenvalues <- list("-2", "0", "10")
  expect_equal(get_probinfo(run)$est_info$condition_number, Inf)
  attr(run$nonmem$problem$problem_options, "cov_omitted") <- NULL
  expect_identical(get_probinfo(run)$prob_info$COV_STEP_OMITTED, NA)
})

test_that("get_shrinkage() works without residual shrinkage and checks its type", {
  step <- which(names(nm1$nonmem$problem) == "estimation")
  run <- nm1
  run$nonmem$problem[[step]][c("epsshrink", "epsshrinksd", "epsshrinkvr")] <- NULL
  expect_equal(get_shrinkage(run), get_shrinkage(nm1))
  expect_length(get_shrinkage(run, "epsilon"), 0)
  expect_error(get_shrinkage(nm1, type = "var"), "valid type")
})

test_that("rnm() labels a fixed THETA, and reads control streams with verbatim code", {
  dir <- withr::local_tempdir()
  src <- list.files("testData", pattern = "^runR001", full.names = TRUE)
  file.copy(src, file.path(dir, sub("runR001", "run1", basename(src))))
  file.copy(file.path(dir, "run1.res"), file.path(dir, "run1.lst"))
  ext <- readLines(file.path(dir, "run1.ext"))
  se <- grep("^\\s*-1000000001", ext)
  ext[se] <- sub("^(\\s*-1000000001\\s+)\\S+", "\\11.00000E+10", ext[se])
  writeLines(ext, file.path(dir, "run1.ext"))
  # An unmatched quote starts each line of verbatim code
  writeLines(c("$PK", "\" FIRST", "$THETA 1 FIX ; CL", "$THETA 2 ; V", "$THETA 3 ; KA"), file.path(dir, "run1.mod"))
  tab <- suppressWarnings(rnm(1, pathNM = dir))$ThetaString
  expect_equal(tab$Parameter, c("CL", "V", "KA"))
  expect_equal(tab$SE, c("(Fixed)", "1.93", "0.00280"))
  expect_equal(trimws(tab$CV), c("", "2.8%", "1.4%"))
  expect_equal(tab$P[1], "")
})
