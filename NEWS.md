# pmxTools (development version)

* `dgr_table()` fixes for the deprecated `names` argument and `fields`:
  * If `fields` is named, its labels are used and `names` is ignored, as the warning says. Previously the labels came from `names`, so they were repeated or dropped when the lengths differed, and `names = character(0)` gave a table with no variables.
  * An element of `fields` without a name is used as both column and label. Previously it stopped with `Column(s) not found in 'dat':`.
  * A variable with a missing label is labelled by its column name, rather than `NA`.

* `dgr_table()` takes the geometric mean of the positive values only, as before 1.6. Since then, any zero or negative value made it `NA`.

* `blq_trans()` and `blq_log_trans()` label the axis when every value is below the LLOQ. The only break was at the LLOQ, outside the range drawn, so the axis had no tick. `breaks_blq_general()` gains a `multiplier` argument for this.

* `blq_log_trans()` uses `base` for the axis breaks and the name of the transformation, which were always those of base 10. `itrans_blq_log()` has the default `base = 10`, like `ftrans_blq_log()`.

* `breaks_blq_general()` no longer stops with an error when there is only one break, or lists the LLOQ twice when it is already a break.

* `get_auc()` returns `NA` for a subject with a single record. Such subjects were left out of the result, and it stopped with an error if there were no others.

* `table_rtf()` keeps line breaks within a cell, as in the output of `dgr_table()`, writes only the header for a table with no rows, and no longer leaves output diverted to `outFile` after an error.

* `cut_quantile()` stops unless the number of groups is 2 to 5, as documented; more groups gave columns named `NA`. With `id`, columns from an earlier call are replaced, rather than duplicated with the suffixes `.x` and `.y`. If `missing_codes` is a list, a variable not in it uses the default codes, rather than those of the first variable listed.

* `datamap()` draws lines for every event type with `line = TRUE`, not only the first, and stops if `time_unit` is not `"d"` or `"h"`. Any other value was taken as days, including `"hours"`.

* `plot_nmprogress()` draws the line at zero change that `idlineCol` describes, no longer needs the NONMEM output file itself (only the `.ext` file), and stops if `metric` is not `"est"` or `"perc"`.

* Fixes to the calculated concentrations and derived pharmacokinetic parameters, which are now tested against an independent numerical solution of the compartment equations:
  * The steady-state infusion and zero-order absorption functions (`calc_ss_*_infusion()`, `calc_ss_*_oral_0()` and `calc_ss_*_oral_0_lag()`) no longer return `NaN` when a disposition phase is very fast compared with the input.
  * The steady-state functions with a lag time no longer stop with an error about `tad` when `tlag` is a multiple of `tau` that is subject to rounding, such as `tlag = 3.6` with `tau = 1.2`.
  * Concentrations are precise when a rate constant is close to zero.
  * `calc_derived_3cpt()`, and the 3-compartment functions that use it, no longer return `NaN` when both peripheral compartments exchange at the same, slow rate, and keep their precision when rate constants are nearly equal, or differ by up to about ten orders of magnitude. `calc_derived_2cpt()` likewise keeps the precision of `beta` when it is very small.
  * `Cmax`, `Tmax` and `Cmaxss` are located precisely, rather than at the nearest multiple of `step`, which understated `Cmax` when absorption was fast compared with `step`.
  * The flip-flop kinetics warning for 2- and 3-compartment models is given when `ka` is lower than the terminal rate constant (`beta` or `gamma`). It was given when `ka` was lower than `k10`, which does not affect the terminal half-life.
  * `calc_derived_*()` warns when `ka`, `dur`, `tinf` and `tlag` are combined in a way that describes no single dosing regimen. `Cmax` and the steady-state parameters were left out without explanation.
  * With vectors of parameters, every parameter returned has one value per parameter set, as documented, also without `dose`.

* `rnm()` shows a fixed THETA as `(Fixed)`, without a confidence interval or P-value. It was given a standard error of 0 and `P < 0.00001`. The names of THETAs are also found when the control stream contains verbatim code.

* `get_omega()`, `get_sigma()` and `get_est_table()` give `NA` as the confidence interval of a fixed parameter in every case. `get_sigma()` gave `"---"`, as did `get_omega()` with another `sep`.

* `get_probinfo()` calculates the condition number from the absolute eigenvalues, which matters when one is negative, and no longer stops when the run does not say whether the covariance step was omitted.

* `get_shrinkage()` no longer stops when a run has no residual error shrinkage, and gives a clear error for an invalid `type`.

* `read_scm()` numbers the steps of the backward search from 1, rather than 2.

* `read_nm_multi_table()` returns every table when several have the same heading, rather than only the last. It and `read_nmtables()` keep rows whose first value is `NaN` or `Inf`.

* `cut_quantile()` applies a named `unit` only to the variables it names. A single named unit was applied to all variables, and with several the others were labelled `NA`.

* `fmt_signif()` gives `"-"` for missing values also when `digits` is more than 10, and no longer for -1000000000.

* `plot_dist()` uses the `he_point_*` arguments for every `he_slab_type`, not only `"pdf"`, and `na.rm` also for the jittered points.

* `plot_cor_triangle()` works for a matrix with column names only, as documented; the plot was empty.

* `polyserial()`, `het_cor()` and `sample_nhanes()` give clear errors for infinite values and empty selections.

# pmxTools 1.8.0

* `datamap()` gains an `input_unit` argument (`"h"` or `"d"`) giving the unit of the time column. Times were previously assumed to be in hours, so times recorded in days were wrongly divided by 24 on the default day axis. The default, `"h"`, keeps the existing behavior.

* `get_est_table()` now works for runs without a covariance step, giving `NA` for `RSE` and `CI95` with a warning. Previously it stopped with an error.

* `get_theta()`, `get_omega()` and `get_sigma()` likewise return `NA`, with a warning, for outputs that depend on standard errors when a run had no covariance step, rather than stopping with an error.

* `calc_derived_2cpt()` (and `calc_derived()` for 2-compartment models) can calculate NCA parameters when intercompartmental clearance is given as `Q2`. Previously only `Q` worked.

* `read_nm()` reads files whose control stream contains non-ASCII characters (such as `µ` in a comment) or control characters. Previously it returned `NULL` with a warning. Files it cannot read should also no longer stay locked on Windows (#25).

* `read_nm()` finds a run's XML file when a folder has the same name as the run, and when given the name of another of the run's files, such as `"run1.lst"`. `read_nmext()` and `read_nmcov()` also no longer mistake a folder for a file.

* `read_nm()` gives a clearer warning when a file is incomplete (#25), and warns when a run has more than one `$PROBLEM`, as the `get_*()` functions report only the first.

* `get_theta()`, `get_omega()`, `get_sigma()`, `get_shrinkage()`, `get_probinfo()` and `get_est_table()` give a clear error when `read_nm()` could not read the file, when the run has no estimation results, or when `est.step` does not exist.

* `datamap()` no longer stops with an error when `group` is used.

* `rnm()` no longer stops with an error when the shrinkage (`.shk`) file or control stream is missing. Shrinkages are then `NA`, and THETAs are named `THETA1`, `THETA2`, ...

* `gcv()` returns `NA` when there are missing values and `na.rm = FALSE`, rather than stopping with an error.

* `cut_quantile()` with `id` no longer treats missing codes as conflicting with a subject's value, and bins a subject by that value even when it is missing from the subject's first record.

* DiagrammeR, which `plot_scm()` needs, is now listed in `Suggests`.

* The infusion and zero-order absorption `calc_sd_*()` and `calc_ss_*()` functions return correct concentrations when both times and parameters are vectors. Previously, values during the infusion or absorption could be calculated with the wrong parameters, with only a recycling warning. (`calc_ss_2cmt_linear_infusion()` was already correct.)

* `get_probinfo()` reports the run's start time, rather than repeating its stop time. `elapsedTime` is now the time between the two; it was previously CPU time, which is now in a new column, `cpuTime`. The function also counts OMEGAs and SIGMAs whether they are diagonal or in blocks.

* `get_est_table()` no longer ignores `sigdig`.

* `sample_omega()` and `sample_sigma()` return a data frame with one row when `n = 1`, rather than one column.

* `read_nmext()` and `rnm()` read the objective function value of SAEM and Bayes runs.

* `rnm()` reports epsilon shrinkage correctly for models with more than one EPS, or with subpopulations. The SIGMA column of `EpsString` is now named `100*sqrt(Sigma)` rather than `100*sqrt(Omega)`.

* `plot_dist()` draws one distribution per group when `xvar` is numeric.

* `table_rtf()` writes tibbles correctly, including the output of `dgr_table()`.

* `read_nm_all(quiet = TRUE)` no longer prints messages about table files.

* `dgr_table()` counts missing values of categorical variables when `by` is used. Previously the `Missing` row always showed `0 (0%)`.

* `cut_quantile()` leaves missing values (`NA` or `missing_codes`) as `NA` in its character and interval columns, and out of the BLQ count in the verbose summary. They were previously labelled as BLQ.

* `cut_quantile()` matches a named `n_groups` list to variables by name, as documented, rather than by position.

* `get_auc()` gives correct results when a subject has several records at the same time. If this was the subject's first time (e.g. a dose and a predose sample), data from the next subject was included in the AUC.

* `read_scm()` lists the relationships PsN eliminated at each backward step in `backwardSummary`; it previously listed the most significant relationship at each step instead. Likewise, `forwardSummary` no longer lists the best relationship of a forward step that selected none (usually the last). Steps that select or eliminate nothing have no row. `forwardP` and `backwardP` account for the degrees of freedom of each relationship, and no longer contain extra, incorrect values when these differ.

* `plot_scm()` draws every model tested in each backward step, connected to the model eliminated at the step before. From the second step on, only one model was drawn, sometimes labelled with the wrong relationship. The full forward and final models are now always the last ones selected and eliminated. Models that failed to run are shown as such, where they previously caused an error.

* `get_theta()` returns `NA` for the standard error, relative standard error and confidence interval of fixed `THETA`s, which NONMEM reports as 1E+10.

* `plot_dist()` no longer jitters points vertically, which misplaced values of discrete or rounded variables.

# pmxTools 1.7.1

* `dgr_table()` works with factor and numeric `by` columns. Factor groups appear in level order and numeric groups in numeric order. Previously a factor `by` gave empty cells or the error "the condition has length > 1", and a numeric `by` failed when combining the group and total rows. Missing `by` values form a `Missing` column. Within groups, continuous summaries treat `navars` codes as missing, as the `Total` column already did. The deprecated `names` argument maps columns to labels correctly again; it had swapped them. Unknown column names in `fields` or `by` now give an error.

# pmxTools 1.7

* Added `sample_nhanes()`, which simulates virtual pediatric populations (ages 2-17) with realistic body weight and/or height by MEC-weighted resampling of children from four NHANES releases (2013-2023), bundled as `nhanes_peds`. Resampling keeps each child's weight and height together; `method = "smooth"` adds correlated kernel noise for continuous values. `compare_nhanes()` and `plot_nhanes()` check the simulated population against the reference. A new vignette, `vignette("nhanes", package = "pmxTools")`, walks through them.

* Added `het_cor()`, which computes a correlation matrix for mixed continuous and ordinal variables (Pearson, polyserial or polychoric for each pair) and can draw it with `plot_cor_triangle()`. The pairwise estimators are available as `polychoric()` and `polyserial()`.

## Breaking changes

* `patchwork` has moved from `Depends` to `Suggests`, so `library(pmxTools)` no longer attaches it. Call `library(patchwork)` to combine plots with `+`, `/` and `plot_layout()`.

* The PK calculation functions now stop with an error for inputs outside their domain instead of returning `NaN`, `Inf` or wrong values: missing or infinite values; non-positive clearances, volumes, `ka`, `dur`, `tinf`, `tau` or `step`; negative `tlag`, `dose` or times; a `ka` equal to a disposition rate constant (where the closed-form solution is singular); and, for the steady-state functions, an infusion or zero-order absorption (`tinf`, `dur`) longer than `tau`, which the steady-state solutions do not cover.

* `calc_derived()` and the `calc_derived_*()` functions now stop when vector inputs have different lengths (other than 1) rather than recycling them.

* `read_nmcov()` now labels the rows and columns of the variance-covariance matrix with the parameter names from the `.cov` file (`THETA1`, `SIGMA(1,1)`, `OMEGA(2,1)`, ...). Rows were previously numbered and column names were altered (`SIGMA.1.1.`). As a result, the columns of `sample_uncert()` output are named after the parameters instead of `V1`, `V2`, ...

* `pk_curve()` requires a single value for each parameter in `params`, since every dose uses the same parameter set. Vectors previously mixed parameter sets across doses.

## Bug fixes

* `pk_curve()` now superposes additional doses by the time elapsed since each dose, so irregular time grids, grids not starting at zero and `addl` doses beyond the observed window give correct concentrations. A dose scheduled at an observation time is counted there even when rounding makes the computed dose time slightly later (e.g. `3 * 0.1 > 0.3`). Previously doses were added by shifting rows, which was only correct for regular grids aligned with `ii`.

* `pk_curve(ss = TRUE)` now gives a steady-state curve (steady state reached before the dose at time 0, as for `SS=1` in NONMEM, followed by any `addl` doses and then washout). The argument was previously ignored. `pk_curve()` also validates `model`, `t`, `dose`, `ii`, `addl` and `ss`.

* `calc_derived()` and the `calc_derived_*()` functions calculate `Cmax`, `Tmax`, `Cmaxss`, `AUCtau` and their dose-normalized forms separately for each parameter set when given vector inputs, returning one value per set. Previously one value was returned from the pooled profiles.

* `AUCtau` is now calculated as `dose / CL`, which is exact at steady state for the package's linear models, so it no longer depends on `step`. The trapezoidal rule on the `step` grid could underestimate it substantially (by 30% for a 0.05 h infusion with the default `step`, and almost entirely for profiles that decay much faster than `step`), and omitted the end of the interval when `step` did not divide `tau`. `PKNCA` is therefore no longer a dependency.

* `calc_derived()` and the `calc_derived_*()` functions give the flip-flop kinetics warning once per call rather than once for each internal concentration calculation.

* `Cmax` and `Tmax` from `calc_derived()` and the `calc_derived_*()` functions are now found when the peak comes late, e.g. after a long `tlag`. The search window now allows for `tlag` and is extended until it contains the peak; previously it could end before absorption started and report `Cmax = 0`. The search also checks the end of an infusion or of zero-order absorption, so a peak there is found exactly rather than at the nearest `step`; the steady-state grid used for `Cmaxss` includes the same points within the dosing interval. A zero dose gives `Cmax = 0` and `Tmax = 0` directly.

* The steady-state lag-time functions (`calc_ss_*cmt_linear_oral_1_lag()` and `calc_ss_*cmt_linear_oral_0_lag()`) are now correct when `tlag` exceeds the time after dose by more than one dosing interval, and when zero-order absorption runs past the end of the interval. Both previously gave wrong, sometimes negative, concentrations.

* `sample_uncert()` matches the parameter estimates to the covariance matrix by name rather than by position, and returns a one-row data frame when `n = 1`.

* `calc_sd_1cmt()`, `calc_sd_2cmt()`, `calc_sd_3cmt()`, `calc_ss_1cmt()`, `calc_ss_2cmt()` and `calc_ss_3cmt()` are now implemented. They choose the regimen-specific function from the parameters given (`tinf`, `dur`, `ka`, `tlag`); previously they stopped with "Not yet implemented".

* `read_nmtables()` joins each per-subject (`FIRSTONLY`) table onto the per-record tables by `ID`, whatever the order of its rows and however many table files there are, keeping all per-record rows in their original order. It warns about subjects missing from a `FIRSTONLY` table and stops if there is no shared `ID` column. Per-record tables are combined row by row only after checking that their shared columns agree, and those columns are kept once. `ID` must match exactly; other shared columns such as `TIME` must agree to the precision of the less precise table, so tables written with different `$TABLE` formats can be combined as long as that precision still tells every record apart. Previously tables could be combined in the wrong row order without warning. Where the shared columns cannot tell records apart (e.g. a dose and an observation at the same `ID` and `TIME`), rows are still combined in file order, as NONMEM writes them; `?read_nmtables` describes this.

* `read_nmtables()` reads tables with exactly three columns and NSIM > 1 output correctly; both previously lost the header row. `read_nmtables()` and `read_nm_multi_table()` no longer turn a one-row table into a one-column table.

* `read_nm()` now parses the XML document instead of requiring its last line to be `</nm:output>`, so files with trailing blank lines are read. Unparseable files still give a warning and `NULL`.

* `read_scm()` and `plot_scm()` no longer pick up objects with the same names from the global environment, and `rnm()` no longer deletes `THETA`, `ETAD` or `EPSD` objects from the global environment.

* `read_scm()` records the model directory of each step for any path style; previously only Windows paths with an upper-case drive letter were recognized and others were `NA`.

* `plot_scm()` now draws SCMs that stopped after a single forward step.

* `calc_derived()` and the `calc_derived_*()` functions now accept several output names in `type`, as documented, returning a list of those outputs.

* `read_nmtables(quiet = TRUE)` no longer reports table files that were not found.

* `ggplot2` is now imported selectively instead of in full.

# pmxTools 1.6

* Added `cut_quantile()`, which creates quantile-based bins for one or more continuous variables, with per-variable control over the number of groups.

* Added `datamap()`, which plots individual dosing and observation records over time.

* `dgr_table()` now takes `fields` as a named character vector mapping column names to display labels. The separate `names` argument is deprecated, but unnamed `fields` with `names` continues to work.

* Added dependencies `purrr` and `tidyr`.

* Fixed `read_nm()`, which passed the file extension to `xml2::read_xml()` as an encoding rather than appending it to the file name, and read the unresolved file name instead of the one located on disk. The `directory` argument and file names given without the `.xml` extension were therefore ignored, and macOS reported an `Unsupported encoding: .xml` warning (#36).

* Removed the blanket `stats` and `utils` imports, which caused a `replacing previous import 'stats::filter' by 'dplyr::filter'` warning when the package was loaded (#36).

* `calc_derived()` and the `calc_derived_*()` functions now return `AUCtau` and `AUCtau_dose_normalized` as plain numbers.  PKNCA 0.12.1.9000 attaches a `method` attribute to the AUC it returns, which propagated into the derived-parameter list and broke comparisons against plain numeric values (#37).

* Test snapshots are now committed, the CI workflows have been refreshed, and the documentation has been regenerated with roxygen2 8.1.0 (#36).

* `calc_derived()` and the `calc_derived_*()` functions now work with vector inputs (#29).

# pmxTools 1.5

* `plot_dist` has been rewritten to adapt to `ggplot2` 4.0.0 changes, and to make it more intuitive to interpret

* Dependency `gghalves` has been removed

* Many fixes and updates to documentation

# pmxTools 1.4

* `dgr_table()` now provides geometric means by default

* `gm()` now provides options to strip `NA` values (`na.rm`) and non-positive values (`neg.rm`) before computation.

# pmxTools 1.3

* Added NCA parameter estimation to `calc_derived_1cpt()`, `calc_derived_2cpt()` and `calc_derived_3cpt()`, if dose and other required information (e.g. `tinf`, `dur`, `tau`) is provided.

* Added a warning about flip-flop kinetics and their potential effects on derived half-lives to `calc_derived_1cpt()`, `calc_derived_2cpt()`, and `calc_derived_3cpt()`.

* Added `blq_trans()` and `blq_log_trans()` for assistance with visualization of measurements below a limit of quantification.

* Added a test for valid XML to `read_nm()`.

* Small fixes and enhancements to `read_nmtable_single()` and `read_nm_multi_table()` to ensure that stray text is properly handled while reading in NONMEM output files.

* `count_na()` now throws a warning if `NaN` values are included in the `NA` count, and indicates how many of them there are.

* Changed the significant digits functionality for 95% confidence intervals for `get_theta()`, `get_omega()` and `get_sigma()`, and all functions that apply these.

* Replaced `gridExtra` with `patchwork`.

* Numerous small fixes.

* Removed some unnecessary dependencies.

* Added many new unit tests, increasing test coverage considerably.

# pmxTools 1.2.4

* Fixed some minor documentation issues. Thanks to Julien Grassot for spotting these.

# pmxTools 1.2.3

* Fixed another error in `sample_uncert()` which was still crashing the function.

* Added helper functions `count_na()`, `dgr_table()`, `gcv()`, `fmt_signif()`.

* Added distribution plotting function `plot_dist()`. 

# pmxTools 1.2.2

* Fixed an error in `sample_uncert()` which was crashing the function.

# pmxTools 1.2.1

* Added vignette describing PK curves.

* Fixed a systematic error in `calc_sd_1cmt_linear_oral_0_lag()`, `calc_ss_1cmt_linear_oral_0_lag()`, `calc_sd_2cmt_linear_oral_0_lag()` which resulted in incorrect curves being plotted.

# pmxTools 1.2

* Rewrote `plot_scm` function to produce tree diagrams via `DiagrammeR`.

* Fixed a rare bug in `get_auc` in which measurements from different individuals could be erroneously mixed.

* Amended (or added) `read_nm()`, `read_nm_all()`, `read_nmext()`, `read_nmcov()`, `read_nmtables()` functions to allow reading of multiple NONMEM estimation steps.

* Clarified documentation for `calc_derived()`.

* Now using `xml2` to read NONMEM-generated XML files.

* Fixed partial argument match warnings encountered during tests.

* Add function for calculting geometric CV.
