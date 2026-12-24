library(testthat)
library(pmxTools)

### 1-compartment

test_that("1-compartment linear, IV bolus, single-dose", {
  t <- calc_sd_1cmt_linear_bolus(t=seq(0, 24, by=3), CL=6, V=25, dose=600)
  expect_equal(signif(t, 4), c(24.0, 11.68, 5.686, 2.768, 1.347, 0.6558, 0.3192, 0.1554, 0.07563))
})

test_that("1-compartment linear, infusion, single-dose", {
  t <- calc_sd_1cmt_linear_infusion(t=seq(0, 24, by=3), CL=6, V=25, dose=600, tinf=1)
  expect_equal(signif(t, 4), c(0, 13.2, 6.427, 3.128, 1.523, 0.7412, 0.3608, 0.1756, 0.08547))
})

test_that("1-compartment linear, zero-order oral, single-dose", {
  t <- calc_sd_1cmt_linear_oral_0(t=seq(0, 24, by=3), CL=6, V=25, dur=1.5, dose=600)
  expect_equal(signif(t, 4), c(0, 14.06, 6.845, 3.332, 1.622, 0.7893, 0.3842, 0.187, 0.09103))
})

test_that("1-compartment linear, zero-order oral with lag time, single-dose", {
  t <- calc_sd_1cmt_linear_oral_0_lag(t=seq(0, 24, by=3), CL=6, V=25, dur=1.5, dose=600, tlag = 0.8)
  expect_equal(signif(t, 4), c(0, 17.0400, 8.2930, 4.0370, 1.9650, 0.9564, 0.4655, 0.2266, 0.1103))
})

test_that("1-compartment linear, first-order oral, single-dose", {
  t <- calc_sd_1cmt_linear_oral_1(t=seq(0, 24, by=3), CL=6, V=25, ka=1.1, dose=600)
  expect_equal(signif(t, 4), c(0, 13.81, 7.231, 3.53900, 1.723, 0.8388, 0.4083, 0.1987, 0.09673))
})

test_that("1-compartment linear, first-order oral with lag time, single-dose", {
  t <- calc_sd_1cmt_linear_oral_1_lag(t=seq(0, 24, by=3), CL=6, V=25, ka=1.1, dose=600, tlag=2)
  expect_equal(signif(t, 4), c(0, 13.93, 11.38, 5.707, 2.784, 1.356, 0.6598, 0.3212, 0.1563))
})

test_that("1-compartment linear, IV bolus, steady-state", {
  t <- calc_ss_1cmt_linear_bolus(tad=seq(0, 24, by=3), CL=6, V=25, dose=600, tau=24)
  expect_equal(signif(t, 4), c(24.08, 11.72, 5.704, 2.777, 1.351, 0.6578, 0.3202, 0.1559, 0.07587))
})

test_that("1-compartment linear, infusion, steady-state", {
  t <- calc_ss_1cmt_linear_infusion(tad=seq(0, 24, by=3), CL=2, V=25, dose=600, tinf=1, tau=24)
  expect_equal(signif(t, 4), c(4.292, 23.03, 18.12, 14.25, 11.21, 8.819, 6.937, 5.457, 4.292))
})

test_that("1-compartment linear, zero-order oral, steady-state", {
  t <- calc_ss_1cmt_linear_oral_0(tad=seq(0, 24, by=3), CL=2, V=25, dose=600, dur=1, tau=24)
  expect_equal(signif(t, 4), c(4.292, 23.03, 18.12, 14.25, 11.21, 8.819, 6.937, 5.457, 4.292))
})

test_that("1-compartment linear, zero-order oral with lag time, steady-state", {
  t <- calc_ss_1cmt_linear_oral_0_lag(tad=seq(0, 24, by=3), CL=2, V=25, dose=600, dur=1, tau=24, tlag=0.8)
  expect_equal(signif(t, 4), c(4.576, 24.550, 19.310, 15.190, 11.950, 9.401, 7.395, 5.817, 4.576))
})

test_that("1-compartment linear, first-order oral, steady-state", {
  t <- calc_ss_1cmt_linear_oral_1(tad=seq(0, 24, by=3), CL=2, V=25, dose=600, ka=0.25, tau=24)
  expect_equal(signif(t, 4), c(5.976, 15.82, 17.7, 16.4, 14.07, 11.62, 9.406, 7.522, 5.976))
})

test_that("1-compartment linear, first-order oral with lag time, steady-state", {
  t <- calc_ss_1cmt_linear_oral_1_lag(tad=seq(0, 24, by=3), CL=2, V=25, dose=600, ka=0.25, tlag=0.75, tau=24)
  expect_equal(signif(t, 4), c(6.332, 14.38, 17.65, 16.88, 14.69, 12.22, 9.931, 7.961, 6.332))
})

### 2-compartment

test_that("2-compartment linear, IV bolus, single-dose", {
  t <- calc_sd_2cmt_linear_bolus(t=seq(0, 24, by=3), CL = 7.5, V1 = 20, V2 = 30, Q = 0.5, dose = 10)
  expect_equal(signif(t, 4), c(0.5, 0.151000, 0.046220, 0.014710, 0.005216, 0.002329, 0.001427, 0.001123, 0.001000))
})

test_that("2-compartment linear, infusion, single-dose", {
  t <- calc_sd_2cmt_linear_infusion(t=seq(0, 24, by=3), CL = 7.5, V1 = 20, V2 = 30, Q = 0.5, dose = 10, tinf = 1)
  expect_equal(signif(t, 4), c(0, 0.1855, 0.05658, 0.01783, 0.006158, 0.002617, 0.001519, 0.001156, 0.001015))
})

test_that("2-compartment linear, zero-order oral, single-dose", {
  t <- calc_sd_2cmt_linear_oral_0(t=seq(0, 24, by=3), CL = 7.5, V1 = 20, V2 = 30, Q = 0.5, dose = 10, dur = 0.75)
  expect_equal(signif(t, 4), c(0.000000, 0.176000, 0.053720, 0.016970, 0.005898, 0.002538, 0.001494, 0.001147, 0.001011))
})

test_that("2-compartment linear, zero-order oral with lag time, single-dose", {
  t <- calc_sd_2cmt_linear_oral_0_lag(t=seq(0, 24, by=3), CL = 7.5, V1 = 20, V2 = 30, Q = 0.5, dose = 10, dur = 0.75, tlag = 1.2)
  expect_equal(signif(t, 4), c(0.000000, 0.284000, 0.086150, 0.026720, 0.008842, 0.003436, 0.001778, 0.001246, 0.001053))
})

test_that("2-compartment linear, first-order oral, single-dose", {
  t <- calc_sd_2cmt_linear_oral_1(t=seq(0, 24, by=3), CL = 7.5, V1 = 20, V2 = 30, Q = 0.5, dose = 10, ka = 1.5)
  expect_equal(signif(t, 4), c(0.000000, 0.198100, 0.062550, 0.019650, 0.006707, 0.002784, 0.001571, 0.001174, 0.001022))
})

test_that("2-compartment linear, first-order oral with lag time, single-dose", {
  t <- calc_sd_2cmt_linear_oral_1_lag(t=seq(0, 24, by=3), CL = 7.5, V1 = 20, V2 = 30, Q = 0.5, dose = 10, ka = 1.5, tlag = 1.2)
  expect_equal(signif(t, 4), c(0.000000, 0.286200, 0.100100, 0.031050, 0.010150, 0.003831, 0.001900, 0.001286, 0.001068))
})


test_that("2-compartment linear, IV bolus, steady-state", {
  t <- calc_ss_2cmt_linear_bolus(tad=seq(0, 24, by=3), CL = 7.5, V1 = 20, V2 = 30, Q = 0.5, dose = 10, tau = 12)
  expect_equal(signif(t, 4), c(0.510900, 0.158800, 0.052810, 0.020770, 0.010920, 0.007751, 0.006595, 0.006053, 0.005704))
})

test_that("2-compartment linear, infusion, steady-state", {
  t <- calc_ss_2cmt_linear_infusion(tad = seq(0, 24, by=3), CL = 7.5, V1 = 20, V2 = 30, Q = 0.5, dose = 10, tinf = 1, tau = 12)
  expect_equal(signif(t, 4), c(0.01191, 0.1936, 0.0633, 0.02395, 0.01191, 0.008084, 0.006728, 0.006125, 0.005756))
})

test_that("2-compartment linear, zero-order oral, steady-state", {
  t <- calc_ss_2cmt_linear_oral_0(tad=seq(0, 24, by=3), CL = 7.5, V1 = 20, V2 = 30, Q = 0.5, dose = 10, dur = 0.75, tau=6)
  expect_equal(signif(t, 4), c(0.07205, 0.20710, 0.07205, 0.03107, 0.01833, 0.01410, 0.01244, 0.01156, 0.01094))
})

test_that("2-compartment linear, zero-order oral with lag time, steady-state", {
  t <- calc_ss_2cmt_linear_oral_0_lag(tad=seq(0, 24, by=3), CL = 7.5, V1 = 20, V2 = 30, Q = 0.5, dose = 10, dur = 0.75, tlag = 1.2, tau = 6)
  expect_equal(signif(t, 4), c(0.10790, 0.32600, 0.10790, 0.04202, 0.02179, 0.01530, 0.01295, 0.01186, 0.01117))
})

test_that("2-compartment linear, first-order oral, steady-state", {
  t <- calc_ss_2cmt_linear_oral_1(tad=seq(0, 24, by=3), CL = 7.5, V1 = 20, V2 = 30, Q = 0.5, dose = 10, ka = 1.5, tau=6)
  expect_equal(signif(t, 4), c(0.08183, 0.23220, 0.08183, 0.03407, 0.01928, 0.01442, 0.01257, 0.01164, 0.01100))
})

test_that("2-compartment linear, first-order oral with lag time, steady-state", {
  t <- calc_ss_2cmt_linear_oral_1_lag(tad=seq(0, 24, by=3), CL = 7.5, V1 = 20, V2 = 30, Q = 0.5, dose = 10, ka = 1.5, tlag = 1.2, tau=6)
  expect_equal(signif(t, 4), c(0.12340, 0.33300, 0.12340, 0.04684, 0.02328, 0.01579, 0.01314, 0.01196, 0.01124))
})


### 3-compartment

test_that("3-compartment linear, IV bolus, single-dose", {
  t <- calc_sd_3cmt_linear_bolus(t=seq(0, 24, by=3), CL = 87.6, V1 = 20.1, V2 = 186, V3=749, Q2 = 111, Q3 = 53.4, dose = 280)
  expect_equal(signif(t, 4), c(13.93, 0.14400, 0.07859, 0.05187, 0.03945, 0.03250, 0.02782, 0.02421, 0.02122))
})

test_that("3-compartment linear, infusion, single-dose", {
  t <- calc_sd_3cmt_linear_infusion(t=seq(0, 24, by=3), CL = 87.6, V1 = 20.1, V2 = 186, V3=749, Q2 = 111, Q3 = 53.4, dose = 280, tinf = 1)
  expect_equal(signif(t, 4), c(0, 0.16290, 0.08594, 0.05502, 0.04103, 0.03347, 0.02851, 0.02476, 0.02168))
})

test_that("3-compartment linear, zero-order oral, single-dose", {
  t <- calc_sd_3cmt_linear_oral_0(t=seq(0, 24, by=3), CL = 87.6, V1 = 20.1, V2 = 186, V3=749, Q2 = 111, Q3 = 53.4, dose = 280, dur = 0.75)
  expect_equal(signif(t, 4), c(0.000000, 0.15780, 0.08396, 0.05418, 0.04062, 0.03322, 0.02834, 0.02462, 0.02157))
})

test_that("3-compartment linear, zero-order oral with lag time, single-dose", {
  t <- calc_sd_3cmt_linear_oral_0_lag(t=seq(0, 24, by=3), CL = 87.6, V1 = 20.1, V2 = 186, V3=749, Q2 = 111, Q3 = 53.4, dose = 280, dur = 0.75, tlag = 1.2)
  expect_equal(signif(t, 4), c(0.000000, 0.21390, 0.10550, 0.06318, 0.04495, 0.03575, 0.03010, 0.02601, 0.02273))
})

test_that("3-compartment linear, first-order oral, single-dose", {
  expect_no_warning(t <- calc_sd_3cmt_linear_oral_1(t=seq(0, 24, by=3), CL = 87.6, V1 = 20.1, V2 = 186, V3=749, Q2 = 111, Q3 = 53.4, dose = 280, ka = 1.5))
  expect_equal(signif(t, 4), c(0.000000, 0.18840, 0.08987, 0.05655, 0.04174, 0.03386, 0.02878, 0.02497, 0.02185))
})

test_that("3-compartment linear, first-order oral with lag time, single-dose", {
  expect_no_warning(t <- calc_sd_3cmt_linear_oral_1_lag(t=seq(0, 24, by=3), CL = 87.6, V1 = 20.1, V2 = 186, V3=749, Q2 = 111, Q3 = 53.4, dose = 280, ka = 1.5, tlag = 1.2))
  expect_equal(signif(t, 4), c(0.000000, 0.33090, 0.11500, 0.06653, 0.04644, 0.03653, 0.03060, 0.02639, 0.02303))
})

test_that("3-compartment linear, IV bolus, steady-state", {
  t <- calc_ss_3cmt_linear_bolus(tad=seq(0, 24, by=3), CL = 87.6, V1 = 20.1, V2 = 186, V3=749, Q2 = 111, Q3 = 53.4, dose = 280, tau=12)
  expect_equal(signif(t, 4), c(14.02000, 0.22330, 0.14750, 0.11230, 0.09257, 0.07924, 0.06896, 0.06044, 0.05312))
})

test_that("3-compartment linear, infusion, steady-state", {
  t <- calc_ss_3cmt_linear_infusion(tad=seq(0, 24, by=3), CL = 87.6, V1 = 20.1, V2 = 186, V3=749, Q2 = 111, Q3 = 53.4, dose = 280, tinf = 1, tau=12)
  expect_equal(signif(t, 4), c(0.09530, 0.24410, 0.15650, 0.11680, 0.09530, 0.08121, 0.07054, 0.06177, 0.05427))
})

test_that("3-compartment linear, zero-order oral, steady-state", {
  t <- calc_ss_3cmt_linear_oral_0(tad=seq(0, 24, by=3), CL = 87.6, V1 = 20.1, V2 = 186, V3=749, Q2 = 111, Q3 = 53.4, dose = 280, dur = 0.75, tau=12)
  expect_equal(signif(t, 4), c(0.09459, 0.23850, 0.15410, 0.11560, 0.09459, 0.08071, 0.07014, 0.06143, 0.05398))
})

test_that("3-compartment linear, zero-order oral with lag time, steady-state", {
  t <- calc_ss_3cmt_linear_oral_0_lag(tad=seq(0, 24, by=3), CL = 87.6, V1 = 20.1, V2 = 186, V3=749, Q2 = 111, Q3 = 53.4, dose = 280, dur = 0.75, tlag = 1.2, tau=12)
  expect_equal(signif(t, 4), c(0.10180, 0.29960, 0.17960, 0.12790, 0.10180, 0.08573, 0.07409, 0.06474, 0.05683))
})

test_that("3-compartment linear, first-order oral, steady-state", {
  expect_no_warning(t <- calc_ss_3cmt_linear_oral_1(tad=seq(0, 24, by=3), CL = 87.6, V1 = 20.1, V2 = 186, V3=749, Q2 = 111, Q3 = 53.4, dose = 280, ka = 1.5, tau=12))
  expect_equal(signif(t, 4), c(0.09642, 0.27040, 0.16100, 0.11880, 0.09642, 0.08196, 0.07112, 0.06225, 0.05468))
})

test_that("3-compartment linear, first-order oral with lag time, steady-state", {
  expect_no_warning(t <- calc_ss_3cmt_linear_oral_1_lag(tad=seq(0, 24, by=3), CL = 87.6, V1 = 20.1, V2 = 186, V3=749, Q2 = 111, Q3 = 53.4, dose = 280, ka = 1.5, tlag = 1.2, tau=12))
  expect_equal(signif(t, 4), c(0.10400, 0.41810, 0.19010, 0.13210, 0.10400, 0.08716, 0.07516, 0.06561, 0.05757))
})

### PK curves


test_that("PK curves", {

  expect_snapshot(pk_curve(t=seq(0,72,by=0.1), model="1cmt_bolus", ii=12, addl=5,
                        params=list(CL=2.5, V=25)))
  expect_snapshot(pk_curve(t=seq(0,72,by=0.1), model="1cmt_oral", ii=12, addl=5,
                        params=list(CL=2.5, V=25, ka=1)))
  expect_snapshot(pk_curve(t=seq(0,72,by=0.1), model="1cmt_infusion", ii=12, addl=5,
                        params=list(CL=2.5, V=25, tinf=3)))
  expect_snapshot(pk_curve(t=seq(0,72,by=0.1), model="2cmt_bolus", ii=24, addl=5,
                        params=list(CL=2.5, V1=25, V2=50, Q=5)))
  expect_snapshot(pk_curve(t=seq(0,72,by=0.1), model="2cmt_oral", ii=24, addl=5,
                        params=list(CL=2.5, V1=25, V2=50, Q=5, ka=1)))
  expect_snapshot(pk_curve(t=seq(0,72,by=0.1), model="2cmt_infusion", ii=24, addl=5,
                        params=list(CL=2.5, V1=25, V2=50, Q=5, tinf=3)))
  expect_snapshot(pk_curve(t=seq(0,72,by=0.1), model="3cmt_bolus", ii=24, addl=5,
                        params=list(CL=0.25, V1=25, V2=50, V3=100, Q2=1, Q3=0.1)))
  expect_snapshot(pk_curve(t=seq(0,72,by=0.1), model="3cmt_oral", ii=24, addl=5,
                        params=list(CL=0.25, V1=25, V2=50, V3=100, Q2=1, Q3=0.1, ka=1)))
  expect_snapshot(pk_curve(t=seq(0,72,by=0.1), model="3cmt_infusion", ii=24, addl=5,
                        params=list(CL=0.25, V1=25, V2=50, V3=100, Q2=1, Q3=0.1, tinf=3)))
})

test_that("calc_derived_xxx works with vector inputs (#29)", {
  mydata <-
    data.frame(
      CL = c(0.25, 0.5),
      Vcentral = c(1, 1),
      Vperiph1 = c(0.25, 0.25),
      Vperiph2 = c(0.25, 0.25),
      Qcp1 = c(0.25, 0.25),
      Qcp2 = c(0.25, 0.25),
      Ka = c(1, 1)
    )

  expect_type(
    calc_derived_1cpt(
      CL=mydata$CL, V1=mydata$Vcentral,
      ka=mydata$Ka,
      sigdig=Inf
    ),
    "list"
  )
  expect_type(
    calc_derived_2cpt(
      CL=mydata$CL, V1=mydata$Vcentral,
      V2=mydata$Vperiph1, Q2=mydata$Qcp1,
      ka=mydata$Ka,
      sigdig=Inf
    ),
    "list"
  )
  expect_type(
    calc_derived_3cpt(
      CL=mydata$CL, V1=mydata$Vcentral,
      V2=mydata$Vperiph1, Q2=mydata$Qcp1,
      V3=mydata$Vperiph2, Q3=mydata$Qcp2,
      ka=mydata$Ka,
      sigdig=Inf
    ),
    "list"
  )
})

### Review fixes: vectorised NCA, grids, dispatch and domain validation

test_that("calc_derived_*() computes dose-dependent outputs per parameter set", {
  vec <- suppressMessages(calc_derived_1cpt(CL = c(1, 2), V = c(10, 20), dose = c(100, 100)))
  expect_equal(vec$AUCinf, c(100, 50))
  expect_equal(vec$Cmax, c(10, 5))
  expect_length(vec$Tmax, 2)

  args <- list(CL = c(1, 2, 3), V1 = 10, V2 = 20, Q = 2, ka = c(1, 0.5, 2), dose = 100, tau = 12)
  vec <- suppressMessages(do.call(calc_derived_2cpt, args))
  for (i in 1:3) {
    one <- suppressMessages(calc_derived_2cpt(CL = args$CL[i], V1 = 10, V2 = 20, Q = 2, ka = args$ka[i],
                                              dose = 100, tau = 12))
    for (f in setdiff(names(one), "step")) expect_equal(vec[[f]][i], one[[f]], info = paste(f, i))
  }
  expect_equal(vec$step, 0.1)

  vec3 <- suppressMessages(calc_derived_3cpt(CL = c(1, 2), V1 = 10, V2 = 20, V3 = 30, Q2 = 2, Q3 = 1,
                                             tinf = 1, dose = c(100, 200), tau = 24))
  expect_true(all(lengths(vec3[setdiff(names(vec3), "step")]) == 2))
})

test_that("calc_derived_*() reports messages once and checks vector lengths", {
  msgs <- testthat::capture_messages(calc_derived_1cpt(CL = c(1, 2, 3), V = 10, dose = 100))
  expect_equal(sum(grepl("dose present", msgs)), 1)
  expect_error(calc_derived_1cpt(CL = c(1, 2), V = c(10, 20, 30)), "length 1 or 3")
  expect_error(calc_derived_1cpt(CL = c(1, 2), V = c(10, 20, 30), dose = 1), "length 1 or 3")
  expect_equal(
    suppressMessages(calc_derived_1cpt(CL = c(1, 2), V = 10, dose = 100, type = "Cmax")),
    c(10, 10)
  )
})

test_that("steady-state AUCtau integrates over the whole interval when step does not divide tau", {
  res <- suppressMessages(calc_derived_1cpt(CL = 2, V = 25, dose = 600, tau = 24.05, step = 0.1))
  # At steady state the AUC over one interval equals the single-dose AUCinf
  expect_equal(res$AUCtau, 600 / 2, tolerance = 1e-8)
})

test_that("generic calc_sd_*cmt()/calc_ss_*cmt() dispatch on the regimen parameters", {
  t <- c(0, 0.5, 2, 10)
  p1 <- list(CL = 2, V = 25)
  p2 <- list(CL = 2, V1 = 25, V2 = 50, Q = 5)
  p3 <- list(CL = 2, V1 = 25, V2 = 50, V3 = 100, Q2 = 1, Q3 = 0.5)
  regimens <- list(bolus = list(), infusion = list(tinf = 1), oral_0 = list(dur = 1),
                   oral_0_lag = list(dur = 1, tlag = 0.25), oral_1 = list(ka = 1),
                   oral_1_lag = list(ka = 1, tlag = 0.25))
  for (n in 1:3) {
    p <- list(p1, p2, p3)[[n]]
    for (r in names(regimens)) {
      sd_args <- c(list(t = t, dose = 100), p, regimens[[r]])
      ss_args <- c(list(tad = t, tau = 12, dose = 100), p, regimens[[r]])
      expect_equal(
        do.call(get(sprintf("calc_sd_%dcmt", n)), sd_args),
        do.call(get(sprintf("calc_sd_%dcmt_linear_%s", n, r)), sd_args),
        info = paste(n, r, "sd")
      )
      expect_equal(
        do.call(get(sprintf("calc_ss_%dcmt", n)), ss_args),
        do.call(get(sprintf("calc_ss_%dcmt_linear_%s", n, r)), ss_args),
        info = paste(n, r, "ss")
      )
    }
  }
  expect_error(calc_sd_1cmt(t = 1, dose = 1, CL = 1, V = 1, tinf = 1, ka = 1), "tinf")
  expect_error(calc_sd_1cmt(t = 1, dose = 1, CL = 1, V = 1, dur = 1, ka = 1), "dur")
  expect_error(calc_ss_2cmt(tad = 1, tau = 12, dose = 1, CL = 1, V1 = 1, V2 = 1, Q = 1, tlag = 1), "tlag")
})

test_that("PK calculations reject inputs outside their domain", {
  expect_error(calc_derived_1cpt(CL = 0, V = 25), "CL")
  expect_error(calc_derived_1cpt(CL = 2, V = -25), "V1")
  expect_error(calc_derived_2cpt(CL = 2, V1 = 25, V2 = 50, Q = NA), "Q2")
  expect_error(calc_derived_3cpt(CL = 2, V1 = 25, V2 = 50, V3 = 0, Q2 = 1, Q3 = 1), "V3")
  expect_error(calc_derived_1cpt(CL = 2, V = 25, tau = 0), "tau")
  expect_error(calc_derived_1cpt(CL = 2, V = 25, ka = 1, tlag = -1), "tlag")
  expect_error(calc_sd_1cmt_linear_bolus(t = c(-1, 0), CL = 2, V = 25, dose = 100), "`t`")
  expect_error(calc_ss_1cmt_linear_bolus(tad = -1, tau = 12, CL = 2, V = 25, dose = 100), "`tad`")
  expect_error(calc_sd_1cmt_linear_infusion(t = 1, CL = 2, V = 25, dose = 100, tinf = 0), "tinf")
  expect_error(calc_ss_2cmt_linear_infusion(tad = 1, tau = 4, CL = 2, V1 = 25, V2 = 50, Q = 5,
                                            dose = 100, tinf = 6), "overlapping")
  expect_error(calc_ss_3cmt_linear_oral_0(tad = 1, tau = 4, CL = 2, V1 = 25, V2 = 50, V3 = 100, Q2 = 1,
                                          Q3 = 0.5, dose = 100, dur = 6), "overlapping")
  expect_no_error(calc_ss_1cmt_linear_infusion(tad = 1, tau = 4, CL = 2, V = 25, dose = 100, tinf = 4))
})

test_that("first-order absorption errors when ka coincides with a disposition rate", {
  expect_error(calc_sd_1cmt_linear_oral_1(t = 1, CL = 2, V = 20, ka = 0.1, dose = 100), "alpha")
  d <- calc_derived_2cpt(CL = 2, V1 = 25, V2 = 50, Q = 5, sigdig = Inf)
  # ka < k10 here, so the flip-flop warning is expected alongside the error
  expect_error(
    suppressWarnings(
      calc_ss_2cmt_linear_oral_1_lag(tad = 1, tau = 12, CL = 2, V1 = 25, V2 = 50, Q = 5, ka = d$beta,
                                     tlag = 0.5, dose = 100)
    ),
    "beta"
  )
  # Nearby (but distinct) rates are still evaluated
  expect_true(is.finite(calc_sd_1cmt_linear_oral_1(t = 1, CL = 2, V = 20, ka = 0.1 * (1 + 1e-6), dose = 100)))
})

test_that("3-compartment solution is stable when it degenerates to two compartments", {
  t <- c(0.5, 2, 10, 48)
  c2 <- calc_sd_2cmt_linear_bolus(t = t, dose = 100, CL = 2, V1 = 10, V2 = 40, Q = 6)
  c3 <- calc_sd_3cmt_linear_bolus(t = t, dose = 100, CL = 2, V1 = 10, V2 = 20, V3 = 20, Q2 = 3, Q3 = 3)
  expect_equal(c3, c2)
  c3_near <- calc_sd_3cmt_linear_bolus(t = t, dose = 100, CL = 2, V1 = 10, V2 = 20, V3 = 20 * (1 + 1e-10),
                                       Q2 = 3, Q3 = 3)
  expect_equal(c3_near, c2)
})

test_that("calc_derived_*() return one or several outputs selected by `type`", {
  expect_equal(calc_derived_1cpt(CL = 2, V = 20, type = "k10"), 0.1)
  expect_equal(
    calc_derived_2cpt(CL = 2, V1 = 20, V2 = 40, Q = 4, type = c("k10", "Vss")),
    list(k10 = 0.1, Vss = 60)
  )
  vec <- suppressMessages(calc_derived_3cpt(CL = c(1, 2), V1 = 10, V2 = 20, V3 = 30, Q2 = 2, Q3 = 1,
                                            dose = 100, type = c("Cmax", "AUCinf")))
  expect_equal(names(vec), c("Cmax", "AUCinf"))
  expect_equal(vec$AUCinf, c(100, 50))
  expect_error(calc_derived_1cpt(CL = 2, V = 20, type = c("k10", "nonsense")), "nonsense")
  # Outputs that need a dose are not available without one
  expect_error(calc_derived_1cpt(CL = 2, V = 20, type = "Cmax"), "Cmax")
})

test_that("steady-state lag models equal the sum of past doses for any lag and duration", {
  pars <- list(list(CL = 1, V = 10), list(CL = 2, V1 = 25, V2 = 50, Q = 5),
               list(CL = 2, V1 = 25, V2 = 50, V3 = 100, Q2 = 1, Q3 = 0.5))
  tau <- 12
  tad <- c(0, 0.3, 9.99, 10, 11.9, 12, 30)
  for (n in 1:3) {
    for (case in list(list(reg = "oral_1_lag", ka = 1, tlag = 25), list(reg = "oral_1_lag", ka = 1, tlag = 0.5),
                      list(reg = "oral_0_lag", dur = 4, tlag = 10), list(reg = "oral_0_lag", dur = 12, tlag = 13))) {
      args <- c(pars[[n]], dose = 100, case[setdiff(names(case), "reg")])
      sd_fun <- get(sprintf("calc_sd_%dcmt_linear_%s", n, case$reg))
      ss_fun <- get(sprintf("calc_ss_%dcmt_linear_%s", n, case$reg))
      superposed <- sapply(tad, function(x) sum(do.call(sd_fun, c(list(t = x + tau * (0:3000)), args))))
      expect_equal(do.call(ss_fun, c(list(tad = tad, tau = tau), args)), superposed,
                   info = paste(n, case$reg, case$tlag))
    }
  }
  expect_equal(calc_ss_1cmt(tad = 0, tau = 12, dose = 100, CL = 1, V = 10, ka = 1, tlag = 25), 5.292512,
               tolerance = 1e-6)
})

test_that("Cmax and Tmax are found when the peak lies beyond the default search window", {
  for (n in 1:3) {
    pars <- list(list(CL = 1, V = 10), list(CL = 1, V1 = 10, V2 = 20, Q = 2),
                 list(CL = 1, V1 = 10, V2 = 20, V3 = 30, Q2 = 2, Q3 = 1))[[n]]
    fun <- get(sprintf("calc_derived_%dcpt", n))
    res <- suppressMessages(do.call(fun, c(pars, list(ka = 1, tlag = 30, dose = 100))))
    unlagged <- suppressMessages(do.call(fun, c(pars, list(ka = 1, dose = 100))))
    expect_equal(res$Tmax, unlagged$Tmax + 30, tolerance = 1e-8, info = n)
    expect_equal(res$Cmax, unlagged$Cmax, tolerance = 1e-8, info = n)
  }
  # Slow absorption (flip-flop) puts the peak beyond the first guess of 1/ka
  slow <- suppressWarnings(suppressMessages(calc_derived_1cpt(CL = 1, V = 10, ka = 0.01, dose = 100)))
  tmax <- log(0.01 / 0.1) / (0.01 - 0.1)
  expect_equal(slow$Tmax, tmax, tolerance = 1e-3)
})

test_that("Cmax and Tmax are found at an end of infusion or absorption that falls between grid steps", {
  # The peak is at the end of the infusion, 0.05, off the default 0.1 grid
  inf <- suppressMessages(calc_derived_1cpt(CL = 100, V = 1, dose = 1, tinf = 0.05))
  expect_equal(inf$Tmax, 0.05)
  expect_equal(inf$Cmax, calc_sd_1cmt_linear_infusion(t = 0.05, dose = 1, CL = 100, V = 1, tinf = 0.05))

  zo <- suppressMessages(calc_derived_2cpt(CL = 1, V1 = 10, V2 = 20, Q = 2, dur = 2.05, tlag = 0.33, dose = 100))
  expect_equal(zo$Tmax, 2.38)
})

test_that("a zero dose gives Cmax = 0 without searching for a peak", {
  expect_no_warning(res <- suppressMessages(calc_derived_1cpt(CL = 1, V = 10, ka = 1, dose = 0)))
  expect_equal(c(res$Cmax, res$Tmax), c(0, 0))
})

test_that("Cmaxss is found at break points of the steady-state profile that fall between grid steps", {
  inf <- suppressMessages(calc_derived_1cpt(CL = 100, V = 1, dose = 1, tinf = 0.05, tau = 1))
  expect_equal(inf$Cmaxss, calc_ss_1cmt_linear_infusion(tad = 0.05, tau = 1, dose = 1, CL = 100, V = 1, tinf = 0.05))

  # With a lag longer than tau, absorption ends at (tlag + dur) %% tau = 3.38 h after the dose
  zo <- suppressMessages(calc_derived_1cpt(CL = 1, V = 10, dose = 100, dur = 2.05, tlag = 13.33, tau = 12))
  expect_equal(zo$Cmaxss, calc_ss_1cmt_linear_oral_0_lag(tad = 3.38, tau = 12, dose = 100, CL = 1, V = 10,
                                                          dur = 2.05, tlag = 13.33))
})

test_that("AUCtau (dose/CL) is the area under the steady-state curve for every regimen", {
  # Mass balance: at steady state, the amount eliminated over a dosing interval
  # equals the dose.  Check that against the package's own steady-state curves,
  # integrated piecewise between the points where they have kinks.
  pars <- list(list(CL = 1, V = 10), list(CL = 1, V1 = 10, V2 = 20, Q = 2),
               list(CL = 1, V1 = 10, V2 = 20, V3 = 30, Q2 = 2, Q3 = 1))
  regimens <- list(list(), list(tinf = 0.05), list(ka = 0.7), list(ka = 0.7, tlag = 13.3),
                   list(dur = 2.05), list(dur = 2.05, tlag = 13.3))
  tau <- 12
  for (n in 1:3) {
    derived <- get(sprintf("calc_derived_%dcpt", n))
    ss <- get(sprintf("calc_ss_%dcmt", n))
    for (reg in regimens) {
      args <- c(pars[[n]], reg, list(dose = 100, tau = tau))
      res <- suppressWarnings(suppressMessages(do.call(derived, args)))
      kinks <- c(reg$tinf, c(reg$tlag, sum(reg$tlag, reg$dur)) %% tau)
      bounds <- sort(unique(c(0, kinks, tau)))
      curve <- function(t) suppressWarnings(do.call(ss, c(list(tad = t), args)))
      auc <- sum(mapply(function(from, to) stats::integrate(curve, from, to, rel.tol = 1e-10)$value,
                        bounds[-length(bounds)], bounds[-1]))
      expect_equal(res$AUCtau, auc, tolerance = 1e-7, info = paste(n, names(reg)))
      expect_equal(res$AUCtau, 100, info = paste(n, names(reg)))
    }
  }
})

test_that("AUCtau is right for profiles that decay much faster than tau", {
  # Adaptive integration returned 0 (CL = 20000) or failed as divergent (CL = 3000)
  for (CL in c(100, 3000, 20000)) {
    res <- suppressMessages(calc_derived_1cpt(CL = CL, V = 1, dose = 1, tau = 24))
    expect_equal(res$AUCtau, 1 / CL, info = CL)
  }
  res <- suppressMessages(calc_derived_1cpt(CL = 100, V = 1, dose = 1, tinf = 0.05, tau = 1))
  expect_equal(res$AUCtau, 1 / 100)
})

test_that("calc_derived_*() warns once when absorption is slower than the terminal phase", {
  pars <- list(CL = 29.4, V1 = 23.4, V2 = 114, V3 = 4614, Q2 = 270, Q3 = 73, dose = 1000, tau = 24, tlag = 30)
  w <- capture_warnings(suppressMessages(do.call(calc_derived_3cpt, c(pars, ka = 0.004))))
  expect_length(w, 1)
  expect_match(w, "^Flip-flop")
  # ka is below k10 (1.26) but above gamma (0.0045), so the terminal half-life is that of disposition
  expect_no_warning(suppressMessages(do.call(calc_derived_3cpt, c(pars, ka = 1))))

  two <- list(CL = 10, V1 = 10, V2 = 100, Q = 10) # k10 = 1, beta = 0.049
  expect_no_warning(do.call(calc_derived_2cpt, c(two, ka = 0.5)))
  expect_warning(do.call(calc_derived_2cpt, c(two, ka = 0.04)), "Flip-flop")
  expect_warning(calc_derived_1cpt(CL = 1, V = 10, ka = 0.09), "Flip-flop")

  # One warning for several parameter sets, whichever of them it applies to
  w <- capture_warnings(suppressMessages(calc_derived_1cpt(CL = c(1, 5, 5), V = 10, ka = 0.4, dose = 1)))
  expect_length(w, 1)
  w <- capture_warnings(suppressMessages(calc_derived_1cpt(CL = 1:3, V = 10, ka = 1, dur = 1, dose = 1)))
  expect_length(w, 1)
  expect_match(w, "^Only one of")
})

test_that("concentrations are matched element by element when times and parameters are vectors", {
  disposition <- list(
    "1cmt" = list(CL = c(2, 4, 6, 8), V = c(10, 20, 30, 40)),
    "2cmt" = list(CL = c(2, 4, 6, 8), V1 = c(10, 20, 30, 40), V2 = 30, Q = c(1, 2, 3, 4)),
    "3cmt" = list(CL = c(2, 4, 6, 8), V1 = c(10, 20, 30, 40), V2 = 30, V3 = 100, Q2 = c(1, 2, 3, 4), Q3 = 0.5)
  )
  input <- list(
    infusion = list(tinf = c(2, 3, 4, 5)),
    oral_0 = list(dur = c(2, 3, 4, 5)),
    oral_0_lag = list(dur = c(2, 3, 4, 5), tlag = c(0.5, 1, 0.25, 0.75))
  )
  # Times during and after the input, in every position
  times <- list(c(1, 8, 2, 9), c(8, 1, 9, 2), 2.5)

  for (cmt in names(disposition)) {
    for (regimen in names(input)) {
      for (time in times) {
        pars <- c(disposition[[cmt]], input[[regimen]], list(dose = c(100, 200, 300, 400)))
        regimens <- list(sd = c(pars, list(t = time)), ss = c(pars, list(tad = time, tau = 12)))
        for (type in names(regimens)) {
          name <- paste("calc", type, cmt, "linear", regimen, sep = "_")
          fun <- get(name, mode = "function")
          args <- regimens[[type]]
          one_by_one <- do.call(mapply, c(list(FUN = fun), args))
          expect_no_warning(together <- do.call(fun, args))
          expect_equal(together, one_by_one, info = name)
        }
      }
    }
  }
})

# Central concentration after a dose of 1, from the matrix exponential of the
# compartment equations (scaling and squaring of the Taylor series), which
# shares nothing with the closed-form solutions in the package.
expm_series <- function(M) {
  squarings <- max(0, ceiling(log2(max(rowSums(abs(M))))) + 4)
  M <- M / 2^squarings
  out <- term <- diag(nrow(M))
  for (i in 1:20) {
    term <- term %*% M / i
    out <- out + term
  }
  for (i in seq_len(squarings)) out <- out %*% out
  out
}

# States: depot, central, peripheral 1, peripheral 2, and the constant input rate
rate_matrix <- function(p, ka = 0, input = Inf) {
  A <- matrix(0, 5, 5)
  A[1, 1] <- -ka
  A[2, 1] <- ka
  A[2, 2] <- -(p$CL + p$Q2 + p$Q3) / p$V1
  A[3, 2] <- p$Q2 / p$V1
  A[2, 3] <- p$Q2 / p$V2
  A[3, 3] <- -p$Q2 / p$V2
  A[4, 2] <- p$Q3 / p$V1
  A[2, 4] <- p$Q3 / p$V3
  A[4, 4] <- -p$Q3 / p$V3
  A[2, 5] <- 1 / input
  A
}

reference_conc <- function(times, p, start, ka = 0, input = Inf, tau = NULL) {
  on <- rate_matrix(p, ka, input)
  off <- rate_matrix(p, ka)
  after <- function(t, x) {
    if (is.infinite(input)) return(expm_series(off * t) %*% x)
    x[5] <- 1
    x <- expm_series(on * min(t, input)) %*% x
    if (t > input) expm_series(off * (t - input)) %*% x else x
  }
  if (!is.null(tau)) {
    # The amounts left before each dose are those one interval reproduces.
    # States that the model does not use are left out, as they never empty.
    used <- which(diag(off) != 0)
    left <- expm_series(off * tau)[used, used, drop = FALSE]
    start[used] <- start[used] + solve(diag(length(used)) - left, after(tau, start)[used])
  }
  vapply(times, function(t) after(t, start)[2] / p$V1, numeric(1))
}

test_that("every concentration function agrees with the matrix exponential of its compartment equations", {
  models <- list(
    list(CL = 5, V1 = 20),
    list(CL = 5, V1 = 20, V2 = 40, Q2 = 8),
    list(CL = 5, V1 = 20, V2 = 40, V3 = 150, Q2 = 8, Q3 = 3)
  )
  unused <- list(V2 = 1, V3 = 1, Q2 = 0, Q3 = 0)
  regimens <- list(bolus = list(), infusion = list(tinf = 1.5), oral_0 = list(dur = 2.5), oral_1 = list(ka = 1.1),
                   oral_0_lag = list(dur = 2.5, tlag = 0.7), oral_1_lag = list(ka = 1.1, tlag = 0.7))
  tau <- 12
  times <- c(0, 0.3, 0.7, 1.5, 2.5, 3.2, 6, 11.9)
  for (n in 1:3) {
    full <- utils::modifyList(unused, models[[n]])
    for (r in names(regimens)) {
      reg <- regimens[[r]]
      lag <- if (is.null(reg$tlag)) 0 else reg$tlag
      start <- if (is.null(reg$ka)) c(0, 1, 0, 0, 0) else c(1, 0, 0, 0, 0)
      input <- c(reg$tinf, reg$dur, Inf)[1]
      if (is.finite(input)) start[2] <- 0
      ka <- if (is.null(reg$ka)) 0 else reg$ka
      args <- c(models[[n]], reg, dose = 100)

      sd <- do.call(paste0("calc_sd_", n, "cmt_linear_", r), c(list(t = times), args))
      ref <- 100 * reference_conc(pmax(times - lag, 0), full, start, ka, input)
      if (lag > 0) ref[times < lag] <- 0
      expect_equal(sd, ref, tolerance = 1e-10, info = paste(n, r, "single dose"))

      ss <- do.call(paste0("calc_ss_", n, "cmt_linear_", r), c(list(tad = times, tau = tau), args))
      ref <- 100 * reference_conc((times - lag) %% tau, full, start, ka, input, tau)
      expect_equal(ss, ref, tolerance = 1e-10, info = paste(n, r, "steady state"))
    }
  }
})

test_that("steady-state zero-order input is finite when a disposition phase is very fast", {
  # exp(rate * input) overflows for these. During input the concentration is
  # that of a constant infusion, dose / input / CL, which it reaches at once.
  pars <- list(tad = c(0, 1, 12), tau = 24, dose = 100, CL = 50, V = 1)
  expect_equal(do.call(calc_ss_1cmt_linear_infusion, c(pars, tinf = 20)), c(0, 0.1, 0.1))
  expect_equal(do.call(calc_ss_1cmt_linear_oral_0, c(pars, dur = 20)), c(0, 0.1, 0.1))
  expect_equal(do.call(calc_ss_1cmt_linear_oral_0_lag, c(pars, dur = 20, tlag = 6)), c(0.1, 0.1, 0.1))

  # A fast alpha phase, against single doses superposed until they add nothing
  two <- list(dose = 100, tinf = 20, CL = 5, V1 = 1, V2 = 20, Q2 = 50)
  three <- c(two, V3 = 50, Q3 = 1)
  tad <- c(0, 1, 12, 20, 23)
  for (n in 2:3) {
    pars <- list(two, three)[[n - 1]]
    sd <- get(sprintf("calc_sd_%dcmt_linear_infusion", n))
    ss <- get(sprintf("calc_ss_%dcmt_linear_infusion", n))
    superposed <- vapply(tad, function(x) sum(do.call(sd, c(list(t = x + 24 * (0:200)), pars))), numeric(1))
    expect_equal(do.call(ss, c(list(tad = tad, tau = 24), pars)), superposed, info = n)
  }
})

test_that("disposition rate constants satisfy their defining equations for extreme parameters", {
  for (V2 in c(1e2, 1e8, 1e12)) {
    d <- calc_derived_2cpt(CL = 5, V1 = 1, V2 = V2, Q = 50, sigdig = Inf)
    expect_equal(d$alpha * d$beta, d$k10 * d$k21, tolerance = 1e-14, info = V2)
    expect_equal(d$alpha + d$beta, d$k10 + d$k12 + d$k21, tolerance = 1e-14, info = V2)
  }
  for (V3 in c(4614, 1e7, 1e10)) {
    d <- calc_derived_3cpt(CL = 29.4, V1 = 23.4, V2 = 114, V3 = V3, Q2 = 270, Q3 = 73, sigdig = Inf)
    expect_equal(d$alpha * d$beta * d$gamma, d$k10 * d$k21 * d$k31, tolerance = 1e-14, info = V3)
    expect_equal(d$alpha + d$beta + d$gamma, d$k10 + d$k12 + d$k21 + d$k13 + d$k31, tolerance = 1e-14, info = V3)
    expect_equal(d$alpha * (d$beta + d$gamma) + d$beta * d$gamma,
                 d$k10 * (d$k21 + d$k31) + d$k21 * (d$k13 + d$k31) + d$k12 * d$k31, tolerance = 1e-12, info = V3)
    expect_equal(d$trueA / d$alpha + d$trueB / d$beta + d$trueC / d$gamma, 1 / 29.4, tolerance = 1e-9, info = V3)
  }
})

test_that("calc_derived_3cpt() works when the peripheral compartments exchange at the same rate", {
  # The model is then a 2-compartment one with the peripheral compartments pooled
  for (Q in c(1, 1e-3, 1e-6)) {
    three <- calc_derived_3cpt(CL = 5, V1 = 10, V2 = 20, V3 = 20, Q2 = Q, Q3 = Q, sigdig = Inf)
    two <- calc_derived_2cpt(CL = 5, V1 = 10, V2 = 40, Q = 2 * Q, sigdig = Inf)
    expect_equal(c(three$alpha, three$gamma), c(two$alpha, two$beta), tolerance = 1e-12, info = Q)
    expect_equal(three$beta, Q / 20, tolerance = 1e-8, info = Q)
    expect_equal(three$fracB, 0, info = Q)
  }
  # alpha = beta, where no closed form with (alpha - beta) as a divisor exists
  t <- c(0, 1, 5, 20)
  expect_equal(calc_sd_3cmt_linear_bolus(t, dose = 1, CL = 1, V1 = 10, V2 = 1e-9, V3 = 1e-9, Q2 = 1e-10, Q3 = 1e-10),
               exp(-0.1 * t) / 10, tolerance = 1e-6)
})

test_that("Cmax, Tmax and Cmaxss do not depend on the search grid", {
  for (pars in list(c(ka = 100, k = 5), c(ka = 60, k = 1), c(ka = 1.1, k = 0.24))) {
    ka <- pars[["ka"]]
    k <- pars[["k"]]
    d <- suppressMessages(calc_derived_1cpt(CL = k, V = 1, ka = ka, dose = 1, tau = 6))
    tmax <- log(ka / k) / (ka - k)
    expect_equal(d$Tmax, tmax, tolerance = 1e-6)
    expect_equal(d$Cmax, exp(-k * tmax), tolerance = 1e-12)
    tmax_ss <- log(ka * -expm1(-k * 6) / (k * -expm1(-ka * 6))) / (ka - k)
    expect_equal(d$Cmaxss, exp(-k * tmax_ss) / -expm1(-k * 6), tolerance = 1e-12)
    # With the peak just before the next dose, at the end of the interval
    lagged <- suppressMessages(calc_derived_1cpt(CL = k, V = 1, ka = ka, dose = 1, tau = 6, tlag = 5.99 - tmax_ss))
    expect_equal(lagged$Cmaxss, d$Cmaxss, tolerance = 1e-12)
  }
})

test_that("calc_derived_*() warns when the inputs describe no single dosing regimen", {
  pars <- list(list(CL = 1, V = 10), list(CL = 1, V1 = 10, V2 = 20, Q = 2),
               list(CL = 1, V1 = 10, V2 = 20, V3 = 30, Q2 = 2, Q3 = 1))
  for (n in 1:3) {
    fun <- get(sprintf("calc_derived_%dcpt", n))
    run <- function(...) suppressMessages(do.call(fun, c(pars[[n]], list(dose = 100, ...))))
    expect_warning(res <- run(ka = 1, dur = 2), "Only one of `ka`, `dur` and `tinf` can be given, not `ka` and `dur`", fixed = TRUE)
    expect_null(res$Cmax)
    expect_equal(res$AUCinf, 100)
    expect_warning(run(tinf = 1, tlag = 2), "`tlag` needs `ka` or `dur`", fixed = TRUE)
    expect_no_warning(run(dur = 1, tlag = 2))
  }
})

test_that("steady state with a lag that is a multiple of tau starts at the dose", {
  # 3.6 - 3 * 1.2 is not zero in floating point
  lagged <- list(tau = 1.2, dose = 100, CL = 1, V = 10, tlag = 3.6)
  expect_equal(do.call(calc_ss_1cmt_linear_oral_1_lag, c(lagged, tad = 0, ka = 1)),
               calc_ss_1cmt_linear_oral_1(tad = 0, tau = 1.2, dose = 100, CL = 1, V = 10, ka = 1))
  expect_equal(do.call(calc_ss_1cmt_linear_oral_0_lag, c(lagged, tad = 0, dur = 0.5)),
               calc_ss_1cmt_linear_oral_0(tad = 0, tau = 1.2, dose = 100, CL = 1, V = 10, dur = 0.5))
  for (tau in c(0.1, 0.7, 1.2, 11.9)) for (n in 1:20) {
    expect_no_error(calc_ss_1cmt_linear_oral_1_lag(tad = 0, tau = tau, dose = 1, CL = 1, V = 10, ka = 1, tlag = n * tau))
  }
})

test_that("concentrations are precise when elimination is negligible", {
  # With almost no elimination, an infusion gives dose / V, and steady state dose / (CL * tau)
  expect_equal(calc_sd_1cmt_linear_infusion(t = 1, dose = 100, tinf = 1, CL = 1e-15, V = 10), 10)
  expect_equal(calc_sd_1cmt_linear_oral_0(t = 1, dose = 100, dur = 1, CL = 1e-15, V = 10), 10)
  expect_equal(calc_sd_1cmt_linear_oral_0_lag(t = 2, dose = 100, dur = 1, tlag = 1, CL = 1e-15, V = 10), 10)
  expect_equal(calc_ss_1cmt_linear_bolus(tad = 1, tau = 1, dose = 100, CL = 1e-15, V = 10), 1e17)
  expect_equal(calc_ss_1cmt_linear_infusion(tad = 1, tau = 1, dose = 100, tinf = 1, CL = 1e-15, V = 10), 1e17)
  expect_equal(calc_ss_1cmt_linear_oral_1(tad = 1, tau = 1, dose = 100, ka = 2, CL = 1e-15, V = 10), 1e17)
})
