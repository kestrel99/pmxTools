# Changelog

## pmxTools (development version)

- [`dgr_table()`](https://kestrel99.github.io/pmxTools/reference/dgr_table.md)
  fixes for the deprecated `names` argument and `fields`:
  - If `fields` is named, its labels are used and `names` is ignored, as
    the warning says. Previously the labels came from `names`, so they
    were repeated or dropped when the lengths differed, and
    `names = character(0)` gave a table with no variables.
  - An element of `fields` without a name is used as both column and
    label. Previously it stopped with `Column(s) not found in 'dat':`.
  - A variable with a missing label is labelled by its column name,
    rather than `NA`.
- [`dgr_table()`](https://kestrel99.github.io/pmxTools/reference/dgr_table.md)
  takes the geometric mean of the positive values only, as before 1.6.
  Since then, any zero or negative value made it `NA`.

## pmxTools 1.8.0

- [`datamap()`](https://kestrel99.github.io/pmxTools/reference/datamap.md)
  gains an `input_unit` argument (`"h"` or `"d"`) giving the unit of the
  time column. Times were previously assumed to be in hours, so times
  recorded in days were wrongly divided by 24 on the default day axis.
  The default, `"h"`, keeps the existing behavior.

- [`get_est_table()`](https://kestrel99.github.io/pmxTools/reference/get_est_table.md)
  now works for runs without a covariance step, giving `NA` for `RSE`
  and `CI95` with a warning. Previously it stopped with an error.

- [`get_theta()`](https://kestrel99.github.io/pmxTools/reference/get_theta.md),
  [`get_omega()`](https://kestrel99.github.io/pmxTools/reference/get_omega.md)
  and
  [`get_sigma()`](https://kestrel99.github.io/pmxTools/reference/get_sigma.md)
  likewise return `NA`, with a warning, for outputs that depend on
  standard errors when a run had no covariance step, rather than
  stopping with an error.

- [`calc_derived_2cpt()`](https://kestrel99.github.io/pmxTools/reference/calc_derived.md)
  (and
  [`calc_derived()`](https://kestrel99.github.io/pmxTools/reference/calc_derived.md)
  for 2-compartment models) can calculate NCA parameters when
  intercompartmental clearance is given as `Q2`. Previously only `Q`
  worked.

- [`read_nm()`](https://kestrel99.github.io/pmxTools/reference/read_nm.md)
  reads files whose control stream contains non-ASCII characters (such
  as `µ` in a comment) or control characters. Previously it returned
  `NULL` with a warning. Files it cannot read should also no longer stay
  locked on Windows
  ([\#25](https://github.com/kestrel99/pmxTools/issues/25)).

- [`read_nm()`](https://kestrel99.github.io/pmxTools/reference/read_nm.md)
  finds a run’s XML file when a folder has the same name as the run, and
  when given the name of another of the run’s files, such as
  `"run1.lst"`.
  [`read_nmext()`](https://kestrel99.github.io/pmxTools/reference/read_nmext.md)
  and
  [`read_nmcov()`](https://kestrel99.github.io/pmxTools/reference/read_nmcov.md)
  also no longer mistake a folder for a file.

- [`read_nm()`](https://kestrel99.github.io/pmxTools/reference/read_nm.md)
  gives a clearer warning when a file is incomplete
  ([\#25](https://github.com/kestrel99/pmxTools/issues/25)), and warns
  when a run has more than one `$PROBLEM`, as the `get_*()` functions
  report only the first.

- [`get_theta()`](https://kestrel99.github.io/pmxTools/reference/get_theta.md),
  [`get_omega()`](https://kestrel99.github.io/pmxTools/reference/get_omega.md),
  [`get_sigma()`](https://kestrel99.github.io/pmxTools/reference/get_sigma.md),
  [`get_shrinkage()`](https://kestrel99.github.io/pmxTools/reference/get_shrinkage.md),
  [`get_probinfo()`](https://kestrel99.github.io/pmxTools/reference/get_probinfo.md)
  and
  [`get_est_table()`](https://kestrel99.github.io/pmxTools/reference/get_est_table.md)
  give a clear error when
  [`read_nm()`](https://kestrel99.github.io/pmxTools/reference/read_nm.md)
  could not read the file, when the run has no estimation results, or
  when `est.step` does not exist.

- [`datamap()`](https://kestrel99.github.io/pmxTools/reference/datamap.md)
  no longer stops with an error when `group` is used.

- [`rnm()`](https://kestrel99.github.io/pmxTools/reference/rnm.md) no
  longer stops with an error when the shrinkage (`.shk`) file or control
  stream is missing. Shrinkages are then `NA`, and THETAs are named
  `THETA1`, `THETA2`, …

- [`gcv()`](https://kestrel99.github.io/pmxTools/reference/gcv.md)
  returns `NA` when there are missing values and `na.rm = FALSE`, rather
  than stopping with an error.

- [`cut_quantile()`](https://kestrel99.github.io/pmxTools/reference/cut_quantile.md)
  with `id` no longer treats missing codes as conflicting with a
  subject’s value, and bins a subject by that value even when it is
  missing from the subject’s first record.

- DiagrammeR, which
  [`plot_scm()`](https://kestrel99.github.io/pmxTools/reference/plot_scm.md)
  needs, is now listed in `Suggests`.

- The infusion and zero-order absorption `calc_sd_*()` and `calc_ss_*()`
  functions return correct concentrations when both times and parameters
  are vectors. Previously, values during the infusion or absorption
  could be calculated with the wrong parameters, with only a recycling
  warning.
  ([`calc_ss_2cmt_linear_infusion()`](https://kestrel99.github.io/pmxTools/reference/calc_ss_2cmt.md)
  was already correct.)

- [`get_probinfo()`](https://kestrel99.github.io/pmxTools/reference/get_probinfo.md)
  reports the run’s start time, rather than repeating its stop time.
  `elapsedTime` is now the time between the two; it was previously CPU
  time, which is now in a new column, `cpuTime`. The function also
  counts OMEGAs and SIGMAs whether they are diagonal or in blocks.

- [`get_est_table()`](https://kestrel99.github.io/pmxTools/reference/get_est_table.md)
  no longer ignores `sigdig`.

- [`sample_omega()`](https://kestrel99.github.io/pmxTools/reference/sample_omega.md)
  and
  [`sample_sigma()`](https://kestrel99.github.io/pmxTools/reference/sample_sigma.md)
  return a data frame with one row when `n = 1`, rather than one column.

- [`read_nmext()`](https://kestrel99.github.io/pmxTools/reference/read_nmext.md)
  and [`rnm()`](https://kestrel99.github.io/pmxTools/reference/rnm.md)
  read the objective function value of SAEM and Bayes runs.

- [`rnm()`](https://kestrel99.github.io/pmxTools/reference/rnm.md)
  reports epsilon shrinkage correctly for models with more than one EPS,
  or with subpopulations. The SIGMA column of `EpsString` is now named
  `100*sqrt(Sigma)` rather than `100*sqrt(Omega)`.

- [`plot_dist()`](https://kestrel99.github.io/pmxTools/reference/plot_dist.md)
  draws one distribution per group when `xvar` is numeric.

- [`table_rtf()`](https://kestrel99.github.io/pmxTools/reference/table_rtf.md)
  writes tibbles correctly, including the output of
  [`dgr_table()`](https://kestrel99.github.io/pmxTools/reference/dgr_table.md).

- `read_nm_all(quiet = TRUE)` no longer prints messages about table
  files.

- [`dgr_table()`](https://kestrel99.github.io/pmxTools/reference/dgr_table.md)
  counts missing values of categorical variables when `by` is used.
  Previously the `Missing` row always showed `0 (0%)`.

- [`cut_quantile()`](https://kestrel99.github.io/pmxTools/reference/cut_quantile.md)
  leaves missing values (`NA` or `missing_codes`) as `NA` in its
  character and interval columns, and out of the BLQ count in the
  verbose summary. They were previously labelled as BLQ.

- [`cut_quantile()`](https://kestrel99.github.io/pmxTools/reference/cut_quantile.md)
  matches a named `n_groups` list to variables by name, as documented,
  rather than by position.

- [`get_auc()`](https://kestrel99.github.io/pmxTools/reference/get_auc.md)
  gives correct results when a subject has several records at the same
  time. If this was the subject’s first time (e.g. a dose and a predose
  sample), data from the next subject was included in the AUC.

- [`read_scm()`](https://kestrel99.github.io/pmxTools/reference/read_scm.md)
  lists the relationships PsN eliminated at each backward step in
  `backwardSummary`; it previously listed the most significant
  relationship at each step instead. Likewise, `forwardSummary` no
  longer lists the best relationship of a forward step that selected
  none (usually the last). Steps that select or eliminate nothing have
  no row. `forwardP` and `backwardP` account for the degrees of freedom
  of each relationship, and no longer contain extra, incorrect values
  when these differ.

- [`plot_scm()`](https://kestrel99.github.io/pmxTools/reference/plot_scm.md)
  draws every model tested in each backward step, connected to the model
  eliminated at the step before. From the second step on, only one model
  was drawn, sometimes labelled with the wrong relationship. The full
  forward and final models are now always the last ones selected and
  eliminated. Models that failed to run are shown as such, where they
  previously caused an error.

- [`get_theta()`](https://kestrel99.github.io/pmxTools/reference/get_theta.md)
  returns `NA` for the standard error, relative standard error and
  confidence interval of fixed `THETA`s, which NONMEM reports as 1E+10.

- [`plot_dist()`](https://kestrel99.github.io/pmxTools/reference/plot_dist.md)
  no longer jitters points vertically, which misplaced values of
  discrete or rounded variables.

## pmxTools 1.7.1

CRAN release: 2026-12-05

- [`dgr_table()`](https://kestrel99.github.io/pmxTools/reference/dgr_table.md)
  works with factor and numeric `by` columns. Factor groups appear in
  level order and numeric groups in numeric order. Previously a factor
  `by` gave empty cells or the error “the condition has length \> 1”,
  and a numeric `by` failed when combining the group and total rows.
  Missing `by` values form a `Missing` column. Within groups, continuous
  summaries treat `navars` codes as missing, as the `Total` column
  already did. The deprecated `names` argument maps columns to labels
  correctly again; it had swapped them. Unknown column names in `fields`
  or `by` now give an error.

## pmxTools 1.7

CRAN release: 2026-11-27

- Added
  [`sample_nhanes()`](https://kestrel99.github.io/pmxTools/reference/sample_nhanes.md),
  which simulates virtual pediatric populations (ages 2-17) with
  realistic body weight and/or height by MEC-weighted resampling of
  children from four NHANES releases (2013-2023), bundled as
  `nhanes_peds`. Resampling keeps each child’s weight and height
  together; `method = "smooth"` adds correlated kernel noise for
  continuous values.
  [`compare_nhanes()`](https://kestrel99.github.io/pmxTools/reference/compare_nhanes.md)
  and
  [`plot_nhanes()`](https://kestrel99.github.io/pmxTools/reference/plot_nhanes.md)
  check the simulated population against the reference. A new vignette,
  [`vignette("nhanes", package = "pmxTools")`](https://kestrel99.github.io/pmxTools/articles/nhanes.md),
  walks through them.

- Added
  [`het_cor()`](https://kestrel99.github.io/pmxTools/reference/het_cor.md),
  which computes a correlation matrix for mixed continuous and ordinal
  variables (Pearson, polyserial or polychoric for each pair) and can
  draw it with
  [`plot_cor_triangle()`](https://kestrel99.github.io/pmxTools/reference/plot_cor_triangle.md).
  The pairwise estimators are available as
  [`polychoric()`](https://kestrel99.github.io/pmxTools/reference/polychoric.md)
  and
  [`polyserial()`](https://kestrel99.github.io/pmxTools/reference/polyserial.md).

### Breaking changes

- `patchwork` has moved from `Depends` to `Suggests`, so
  [`library(pmxTools)`](https://github.com/kestrel99/pmxTools) no longer
  attaches it. Call
  [`library(patchwork)`](https://patchwork.data-imaginist.com) to
  combine plots with `+`, `/` and
  [`plot_layout()`](https://patchwork.data-imaginist.com/reference/plot_layout.html).

- The PK calculation functions now stop with an error for inputs outside
  their domain instead of returning `NaN`, `Inf` or wrong values:
  missing or infinite values; non-positive clearances, volumes, `ka`,
  `dur`, `tinf`, `tau` or `step`; negative `tlag`, `dose` or times; a
  `ka` equal to a disposition rate constant (where the closed-form
  solution is singular); and, for the steady-state functions, an
  infusion or zero-order absorption (`tinf`, `dur`) longer than `tau`,
  which the steady-state solutions do not cover.

- [`calc_derived()`](https://kestrel99.github.io/pmxTools/reference/calc_derived.md)
  and the `calc_derived_*()` functions now stop when vector inputs have
  different lengths (other than 1) rather than recycling them.

- [`read_nmcov()`](https://kestrel99.github.io/pmxTools/reference/read_nmcov.md)
  now labels the rows and columns of the variance-covariance matrix with
  the parameter names from the `.cov` file (`THETA1`, `SIGMA(1,1)`,
  `OMEGA(2,1)`, …). Rows were previously numbered and column names were
  altered (`SIGMA.1.1.`). As a result, the columns of
  [`sample_uncert()`](https://kestrel99.github.io/pmxTools/reference/sample_uncert.md)
  output are named after the parameters instead of `V1`, `V2`, …

- [`pk_curve()`](https://kestrel99.github.io/pmxTools/reference/pk_curve.md)
  requires a single value for each parameter in `params`, since every
  dose uses the same parameter set. Vectors previously mixed parameter
  sets across doses.

### Bug fixes

- [`pk_curve()`](https://kestrel99.github.io/pmxTools/reference/pk_curve.md)
  now superposes additional doses by the time elapsed since each dose,
  so irregular time grids, grids not starting at zero and `addl` doses
  beyond the observed window give correct concentrations. A dose
  scheduled at an observation time is counted there even when rounding
  makes the computed dose time slightly later (e.g. `3 * 0.1 > 0.3`).
  Previously doses were added by shifting rows, which was only correct
  for regular grids aligned with `ii`.

- `pk_curve(ss = TRUE)` now gives a steady-state curve (steady state
  reached before the dose at time 0, as for `SS=1` in NONMEM, followed
  by any `addl` doses and then washout). The argument was previously
  ignored.
  [`pk_curve()`](https://kestrel99.github.io/pmxTools/reference/pk_curve.md)
  also validates `model`, `t`, `dose`, `ii`, `addl` and `ss`.

- [`calc_derived()`](https://kestrel99.github.io/pmxTools/reference/calc_derived.md)
  and the `calc_derived_*()` functions calculate `Cmax`, `Tmax`,
  `Cmaxss`, `AUCtau` and their dose-normalized forms separately for each
  parameter set when given vector inputs, returning one value per set.
  Previously one value was returned from the pooled profiles.

- `AUCtau` is now calculated as `dose / CL`, which is exact at steady
  state for the package’s linear models, so it no longer depends on
  `step`. The trapezoidal rule on the `step` grid could underestimate it
  substantially (by 30% for a 0.05 h infusion with the default `step`,
  and almost entirely for profiles that decay much faster than `step`),
  and omitted the end of the interval when `step` did not divide `tau`.
  `PKNCA` is therefore no longer a dependency.

- [`calc_derived()`](https://kestrel99.github.io/pmxTools/reference/calc_derived.md)
  and the `calc_derived_*()` functions give the flip-flop kinetics
  warning once per call rather than once for each internal concentration
  calculation.

- `Cmax` and `Tmax` from
  [`calc_derived()`](https://kestrel99.github.io/pmxTools/reference/calc_derived.md)
  and the `calc_derived_*()` functions are now found when the peak comes
  late, e.g. after a long `tlag`. The search window now allows for
  `tlag` and is extended until it contains the peak; previously it could
  end before absorption started and report `Cmax = 0`. The search also
  checks the end of an infusion or of zero-order absorption, so a peak
  there is found exactly rather than at the nearest `step`; the
  steady-state grid used for `Cmaxss` includes the same points within
  the dosing interval. A zero dose gives `Cmax = 0` and `Tmax = 0`
  directly.

- The steady-state lag-time functions
  (`calc_ss_*cmt_linear_oral_1_lag()` and
  `calc_ss_*cmt_linear_oral_0_lag()`) are now correct when `tlag`
  exceeds the time after dose by more than one dosing interval, and when
  zero-order absorption runs past the end of the interval. Both
  previously gave wrong, sometimes negative, concentrations.

- [`sample_uncert()`](https://kestrel99.github.io/pmxTools/reference/sample_uncert.md)
  matches the parameter estimates to the covariance matrix by name
  rather than by position, and returns a one-row data frame when
  `n = 1`.

- [`calc_sd_1cmt()`](https://kestrel99.github.io/pmxTools/reference/calc_sd_1cmt.md),
  [`calc_sd_2cmt()`](https://kestrel99.github.io/pmxTools/reference/calc_sd_2cmt.md),
  [`calc_sd_3cmt()`](https://kestrel99.github.io/pmxTools/reference/calc_sd_3cmt.md),
  [`calc_ss_1cmt()`](https://kestrel99.github.io/pmxTools/reference/calc_ss_1cmt.md),
  [`calc_ss_2cmt()`](https://kestrel99.github.io/pmxTools/reference/calc_ss_2cmt.md)
  and
  [`calc_ss_3cmt()`](https://kestrel99.github.io/pmxTools/reference/calc_ss_3cmt.md)
  are now implemented. They choose the regimen-specific function from
  the parameters given (`tinf`, `dur`, `ka`, `tlag`); previously they
  stopped with “Not yet implemented”.

- [`read_nmtables()`](https://kestrel99.github.io/pmxTools/reference/read_nmtables.md)
  joins each per-subject (`FIRSTONLY`) table onto the per-record tables
  by `ID`, whatever the order of its rows and however many table files
  there are, keeping all per-record rows in their original order. It
  warns about subjects missing from a `FIRSTONLY` table and stops if
  there is no shared `ID` column. Per-record tables are combined row by
  row only after checking that their shared columns agree, and those
  columns are kept once. `ID` must match exactly; other shared columns
  such as `TIME` must agree to the precision of the less precise table,
  so tables written with different `$TABLE` formats can be combined as
  long as that precision still tells every record apart. Previously
  tables could be combined in the wrong row order without warning. Where
  the shared columns cannot tell records apart (e.g. a dose and an
  observation at the same `ID` and `TIME`), rows are still combined in
  file order, as NONMEM writes them;
  [`?read_nmtables`](https://kestrel99.github.io/pmxTools/reference/read_nmtables.md)
  describes this.

- [`read_nmtables()`](https://kestrel99.github.io/pmxTools/reference/read_nmtables.md)
  reads tables with exactly three columns and NSIM \> 1 output
  correctly; both previously lost the header row.
  [`read_nmtables()`](https://kestrel99.github.io/pmxTools/reference/read_nmtables.md)
  and
  [`read_nm_multi_table()`](https://kestrel99.github.io/pmxTools/reference/read_nm_multi_table.md)
  no longer turn a one-row table into a one-column table.

- [`read_nm()`](https://kestrel99.github.io/pmxTools/reference/read_nm.md)
  now parses the XML document instead of requiring its last line to be
  `</nm:output>`, so files with trailing blank lines are read.
  Unparseable files still give a warning and `NULL`.

- [`read_scm()`](https://kestrel99.github.io/pmxTools/reference/read_scm.md)
  and
  [`plot_scm()`](https://kestrel99.github.io/pmxTools/reference/plot_scm.md)
  no longer pick up objects with the same names from the global
  environment, and
  [`rnm()`](https://kestrel99.github.io/pmxTools/reference/rnm.md) no
  longer deletes `THETA`, `ETAD` or `EPSD` objects from the global
  environment.

- [`read_scm()`](https://kestrel99.github.io/pmxTools/reference/read_scm.md)
  records the model directory of each step for any path style;
  previously only Windows paths with an upper-case drive letter were
  recognized and others were `NA`.

- [`plot_scm()`](https://kestrel99.github.io/pmxTools/reference/plot_scm.md)
  now draws SCMs that stopped after a single forward step.

- [`calc_derived()`](https://kestrel99.github.io/pmxTools/reference/calc_derived.md)
  and the `calc_derived_*()` functions now accept several output names
  in `type`, as documented, returning a list of those outputs.

- `read_nmtables(quiet = TRUE)` no longer reports table files that were
  not found.

- `ggplot2` is now imported selectively instead of in full.

## pmxTools 1.6

CRAN release: 2026-10-07

- Added
  [`cut_quantile()`](https://kestrel99.github.io/pmxTools/reference/cut_quantile.md),
  which creates quantile-based bins for one or more continuous
  variables, with per-variable control over the number of groups.

- Added
  [`datamap()`](https://kestrel99.github.io/pmxTools/reference/datamap.md),
  which plots individual dosing and observation records over time.

- [`dgr_table()`](https://kestrel99.github.io/pmxTools/reference/dgr_table.md)
  now takes `fields` as a named character vector mapping column names to
  display labels. The separate `names` argument is deprecated, but
  unnamed `fields` with `names` continues to work.

- Added dependencies `purrr` and `tidyr`.

- Fixed
  [`read_nm()`](https://kestrel99.github.io/pmxTools/reference/read_nm.md),
  which passed the file extension to
  [`xml2::read_xml()`](http://xml2.r-lib.org/reference/read_xml.md) as
  an encoding rather than appending it to the file name, and read the
  unresolved file name instead of the one located on disk. The
  `directory` argument and file names given without the `.xml` extension
  were therefore ignored, and macOS reported an
  `Unsupported encoding: .xml` warning
  ([\#36](https://github.com/kestrel99/pmxTools/issues/36)).

- Removed the blanket `stats` and `utils` imports, which caused a
  `replacing previous import 'stats::filter' by 'dplyr::filter'` warning
  when the package was loaded
  ([\#36](https://github.com/kestrel99/pmxTools/issues/36)).

- [`calc_derived()`](https://kestrel99.github.io/pmxTools/reference/calc_derived.md)
  and the `calc_derived_*()` functions now return `AUCtau` and
  `AUCtau_dose_normalized` as plain numbers. PKNCA 0.12.1.9000 attaches
  a `method` attribute to the AUC it returns, which propagated into the
  derived-parameter list and broke comparisons against plain numeric
  values ([\#37](https://github.com/kestrel99/pmxTools/issues/37)).

- Test snapshots are now committed, the CI workflows have been
  refreshed, and the documentation has been regenerated with roxygen2
  8.1.0 ([\#36](https://github.com/kestrel99/pmxTools/issues/36)).

- [`calc_derived()`](https://kestrel99.github.io/pmxTools/reference/calc_derived.md)
  and the `calc_derived_*()` functions now work with vector inputs
  ([\#29](https://github.com/kestrel99/pmxTools/issues/29)).

## pmxTools 1.5

CRAN release: 2025-08-25

- `plot_dist` has been rewritten to adapt to `ggplot2` 4.0.0 changes,
  and to make it more intuitive to interpret

- Dependency `gghalves` has been removed

- Many fixes and updates to documentation

## pmxTools 1.4

- [`dgr_table()`](https://kestrel99.github.io/pmxTools/reference/dgr_table.md)
  now provides geometric means by default

- [`gm()`](https://kestrel99.github.io/pmxTools/reference/gm.md) now
  provides options to strip `NA` values (`na.rm`) and non-positive
  values (`neg.rm`) before computation.

## pmxTools 1.3

CRAN release: 2023-02-21

- Added NCA parameter estimation to
  [`calc_derived_1cpt()`](https://kestrel99.github.io/pmxTools/reference/calc_derived.md),
  [`calc_derived_2cpt()`](https://kestrel99.github.io/pmxTools/reference/calc_derived.md)
  and
  [`calc_derived_3cpt()`](https://kestrel99.github.io/pmxTools/reference/calc_derived.md),
  if dose and other required information (e.g. `tinf`, `dur`, `tau`) is
  provided.

- Added a warning about flip-flop kinetics and their potential effects
  on derived half-lives to
  [`calc_derived_1cpt()`](https://kestrel99.github.io/pmxTools/reference/calc_derived.md),
  [`calc_derived_2cpt()`](https://kestrel99.github.io/pmxTools/reference/calc_derived.md),
  and
  [`calc_derived_3cpt()`](https://kestrel99.github.io/pmxTools/reference/calc_derived.md).

- Added
  [`blq_trans()`](https://kestrel99.github.io/pmxTools/reference/blq_trans.md)
  and
  [`blq_log_trans()`](https://kestrel99.github.io/pmxTools/reference/blq_trans.md)
  for assistance with visualization of measurements below a limit of
  quantification.

- Added a test for valid XML to
  [`read_nm()`](https://kestrel99.github.io/pmxTools/reference/read_nm.md).

- Small fixes and enhancements to `read_nmtable_single()` and
  [`read_nm_multi_table()`](https://kestrel99.github.io/pmxTools/reference/read_nm_multi_table.md)
  to ensure that stray text is properly handled while reading in NONMEM
  output files.

- [`count_na()`](https://kestrel99.github.io/pmxTools/reference/count_na.md)
  now throws a warning if `NaN` values are included in the `NA` count,
  and indicates how many of them there are.

- Changed the significant digits functionality for 95% confidence
  intervals for
  [`get_theta()`](https://kestrel99.github.io/pmxTools/reference/get_theta.md),
  [`get_omega()`](https://kestrel99.github.io/pmxTools/reference/get_omega.md)
  and
  [`get_sigma()`](https://kestrel99.github.io/pmxTools/reference/get_sigma.md),
  and all functions that apply these.

- Replaced `gridExtra` with `patchwork`.

- Numerous small fixes.

- Removed some unnecessary dependencies.

- Added many new unit tests, increasing test coverage considerably.

## pmxTools 1.2.4

- Fixed some minor documentation issues. Thanks to Julien Grassot for
  spotting these.

## pmxTools 1.2.3

CRAN release: 2022-04-06

- Fixed another error in
  [`sample_uncert()`](https://kestrel99.github.io/pmxTools/reference/sample_uncert.md)
  which was still crashing the function.

- Added helper functions
  [`count_na()`](https://kestrel99.github.io/pmxTools/reference/count_na.md),
  [`dgr_table()`](https://kestrel99.github.io/pmxTools/reference/dgr_table.md),
  [`gcv()`](https://kestrel99.github.io/pmxTools/reference/gcv.md),
  [`fmt_signif()`](https://kestrel99.github.io/pmxTools/reference/fmt_signif.md).

- Added distribution plotting function
  [`plot_dist()`](https://kestrel99.github.io/pmxTools/reference/plot_dist.md).

## pmxTools 1.2.2

- Fixed an error in
  [`sample_uncert()`](https://kestrel99.github.io/pmxTools/reference/sample_uncert.md)
  which was crashing the function.

## pmxTools 1.2.1

CRAN release: 2020-08-26

- Added vignette describing PK curves.

- Fixed a systematic error in
  [`calc_sd_1cmt_linear_oral_0_lag()`](https://kestrel99.github.io/pmxTools/reference/calc_sd_1cmt.md),
  [`calc_ss_1cmt_linear_oral_0_lag()`](https://kestrel99.github.io/pmxTools/reference/calc_ss_1cmt.md),
  [`calc_sd_2cmt_linear_oral_0_lag()`](https://kestrel99.github.io/pmxTools/reference/calc_sd_2cmt.md)
  which resulted in incorrect curves being plotted.

## pmxTools 1.2

- Rewrote `plot_scm` function to produce tree diagrams via `DiagrammeR`.

- Fixed a rare bug in `get_auc` in which measurements from different
  individuals could be erroneously mixed.

- Amended (or added)
  [`read_nm()`](https://kestrel99.github.io/pmxTools/reference/read_nm.md),
  [`read_nm_all()`](https://kestrel99.github.io/pmxTools/reference/read_nm_all.md),
  [`read_nmext()`](https://kestrel99.github.io/pmxTools/reference/read_nmext.md),
  [`read_nmcov()`](https://kestrel99.github.io/pmxTools/reference/read_nmcov.md),
  [`read_nmtables()`](https://kestrel99.github.io/pmxTools/reference/read_nmtables.md)
  functions to allow reading of multiple NONMEM estimation steps.

- Clarified documentation for
  [`calc_derived()`](https://kestrel99.github.io/pmxTools/reference/calc_derived.md).

- Now using `xml2` to read NONMEM-generated XML files.

- Fixed partial argument match warnings encountered during tests.

- Add function for calculting geometric CV.
