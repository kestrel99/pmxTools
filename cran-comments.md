## Submission

This is an update from pmxTools 1.6 to 1.7. It adds `sample_nhanes()` (with
the bundled `nhanes_peds` data, derived from public-domain NHANES releases),
`het_cor()`, `polychoric()` and `polyserial()`, and fixes a number of
correctness problems in the PK calculation functions and NONMEM readers. Some
fixes change behaviour (e.g. invalid PK inputs now give errors, and
`patchwork` has moved from Depends to Suggests); these are listed under
"Breaking changes" in NEWS.md. `PKNCA` is no longer a dependency.

## R CMD check results

0 errors | 0 warnings | 0 notes

## Test environments

* local Windows 11, R 4.6.1

## Reverse dependencies

We checked all 3 reverse dependencies (PKNCA, mrgsolve and rxode2; all list
pmxTools in Suggests) against pmxTools 1.7 and found no new problems:

* PKNCA 0.12.1 and mrgsolve 2.0.1 do not call pmxTools functions (PKNCA's
  training vignette only checks that it is installed).
* rxode2 5.1.9: its tests that compare against pmxTools' closed-form
  solutions (test-solComp.R, run with NOT_CRAN=true) all pass (6661
  expectations), as they do with pmxTools 1.6.
