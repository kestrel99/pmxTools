## Submission

This is a patch release, from pmxTools 1.7 to 1.7.1. It fixes `dgr_table()`, which failed when the grouping column (`by`) was a factor or numeric. The only code change is in `dgr_table()` and its tests. Full details are in NEWS.md.

## R CMD check results

0 errors | 0 warnings | 0 notes

The local check could not build the PDF manual or validate the HTML manual, because LaTeX and HTML Tidy are not installed on the test machine. The Rd files are unchanged since 1.7.

## Test environments

* local macOS (aarch64-apple-darwin23), R 4.6

## Reverse dependencies

There are 3 reverse dependencies: PKNCA, mrgsolve and rxode2. All of them list pmxTools in Suggests, and none of them calls `dgr_table()`, the only function that changed.
