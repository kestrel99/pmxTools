# Read NONMEM 7.2+ output into a list of lists.

Read NONMEM 7.2+ output into a list of lists.

## Usage

``` r
read_nm(fileName, directory = NULL, quiet = FALSE, ...)
```

## Arguments

- fileName:

  A NONMEM XML output file (e.g. "run315.xml"). The extension can be
  left out, and if another of the run's files is given (e.g.
  "run315.lst"), the XML file beside it is read.

- directory:

  The directory to look for files within. If NULL, uses the current
  directory.

- quiet:

  Flag for displaying intermediate output.

- ...:

  Passed to each of the read functions (ignored in the functions).

## Value

A list of lists corresponding to a NONMEM output object, or `NULL`, with
a warning, if the file is missing or is not valid XML.

## Details

NONMEM copies the control stream into its XML output, which it labels as
ASCII. Files containing other characters (e.g. in comments) are read as
UTF-8 if they are valid UTF-8, and as Latin-1 otherwise. Control
characters, which are not allowed in XML, are dropped.

A file from a run that is still in progress, or was interrupted, is
usually incomplete and cannot be read.
[`read_nmext`](https://kestrel99.github.io/pmxTools/reference/read_nmext.md)
and
[`read_nmcov`](https://kestrel99.github.io/pmxTools/reference/read_nmcov.md)
may be able to read the run's estimates and covariance matrix from its
other output files.

If the run has more than one `$PROBLEM`, the `get_*()` functions report
the first only, and `read_nm` gives a warning.

## See also

NONMEM (<https://www.iconplc.com/solutions/technologies/nonmem>)

Other NONMEM reading:
[`plot_scm()`](https://kestrel99.github.io/pmxTools/reference/plot_scm.md),
[`read_nm_all()`](https://kestrel99.github.io/pmxTools/reference/read_nm_all.md),
[`read_nm_multi_table()`](https://kestrel99.github.io/pmxTools/reference/read_nm_multi_table.md),
[`read_nmcov()`](https://kestrel99.github.io/pmxTools/reference/read_nmcov.md),
[`read_nmext()`](https://kestrel99.github.io/pmxTools/reference/read_nmext.md),
[`read_nmtables()`](https://kestrel99.github.io/pmxTools/reference/read_nmtables.md),
[`read_scm()`](https://kestrel99.github.io/pmxTools/reference/read_scm.md)

## Author

Justin Wilkins, <justin.wilkins@occams.com>

## Examples

``` r
if (FALSE) { # \dontrun{
nmOutput <- read_nm("run315.xml")
} # }
```
