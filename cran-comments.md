## Submission

This is an update of lineagefreq from 0.2.0 to 0.6.0. Versions 0.3.0
to 0.5.1 were not released on CRAN, so their changes are part of this
update. NEWS.md lists them.

The suggested package cmdstanr is not on CRAN; it is available from the
repository given in Additional_repositories. The checks below ran
without CmdStan.

## Test environments

* local Windows 11, R 4.5.3
* local Windows 11, R 4.6.1
* win-builder, R-devel (2026-12-17 r91109 ucrt)

## R CMD check results

`R CMD check --as-cran` with the PDF manual:

* R 4.5.3: 0 errors | 0 warnings | 0 notes
* R 4.6.1: 0 errors | 0 warnings | 1 note. V8 is not installed in that
  library, so the math rendering of the HTML manual was not checked.
* win-builder, R-devel: 0 errors | 0 warnings | 0 notes

## Reverse dependencies

There are no reverse dependencies on CRAN.
