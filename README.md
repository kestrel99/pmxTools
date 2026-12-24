# pmxTools

Pharmacometric tools for modeling and simulation.

<!-- badges: start -->
[![R-CMD-check](https://github.com/kestrel99/pmxTools/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/kestrel99/pmxTools/actions/workflows/R-CMD-check.yaml)
[![contributions welcome](https://img.shields.io/badge/contributions-welcome-brightgreen.svg?style=flat)](https://github.com/kestrel99/pmxTools/issues)
[![CRAN version](https://www.r-pkg.org/badges/version/pmxTools?color=green)](https://cran.r-project.org/package=pmxTools)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/pmxTools?color=blue)](https://cran.r-project.org/package=pmxTools)
[![Codecov test coverage](https://codecov.io/gh/kestrel99/pmxTools/graph/badge.svg)](https://app.codecov.io/gh/kestrel99/pmxTools)
<!-- badges: end -->

Developed by **Justin Wilkins**, **Bill Denney** and **Rik Schoemaker**, with contributions from a host of others.

## What it does

* **PK concentrations and derived parameters**: closed-form solutions for 1-, 2- and 3-compartment linear models, with bolus, infusion, and zero- or first-order absorption, with or without a lag time, after a single dose and at steady state (`calc_sd_1cmt()`, `calc_ss_1cmt()` and relatives, `calc_derived()`, `pk_curve()`). The equations are those of [Bertrand and Mentré (2008)](https://web.archive.org/web/20231002021707/https://www.facm.ucl.ac.be/cooperation/Vietnam/WBI-Vietnam-October-2011/Modelling/Monolix32_PKPD_library.pdf).
* **NONMEM output**: read runs (`read_nm()`, `read_nm_all()`, `read_nmtables()`), extract and tabulate estimates (`get_theta()`, `get_omega()`, `get_sigma()`, `get_est_table()`), and simulate from them (`sample_omega()`, `sample_sigma()`, `sample_uncert()`).
* **Perl-speaks-NONMEM (PsN)**: read and draw stepwise covariate modeling results (`read_scm()`, `plot_scm()`).
* **Data summaries and plots**: demographic tables (`dgr_table()`), data maps (`datamap()`), distributions (`plot_dist()`), quantile bins (`cut_quantile()`), mixed-type correlations (`het_cor()`), and ggplot2 axes for data below the limit of quantification (`blq_trans()`, `blq_log_trans()`).
* **Pediatric covariates**: simulate body weight and height from NHANES (`sample_nhanes()`).

See the [package website](https://kestrel99.github.io/pmxTools/) for the function reference and articles.

## Installation

Install the released version from CRAN:

```r
install.packages("pmxTools")
```

or the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("kestrel99/pmxTools")
```

## Example

```r
library(pmxTools)

# Concentrations after a single oral dose, one-compartment model
calc_sd_1cmt_linear_oral_1(t = c(0, 1, 2, 4, 8), dose = 600, CL = 6, V = 25, ka = 1.1)

# The same drug given daily for a week
curve <- pk_curve(t = seq(0, 168, by = 1), model = "1cmt_oral",
                  params = list(CL = 6, V = 25, ka = 1.1), dose = 600, ii = 24, addl = 6)
plot(curve, type = "l")
```
