## Test environments

* local: Windows 11, R 4.6.2
* R-hub: macOS, Linux (Ubuntu), Windows (R-release)
* win-builder: R-devel

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new release.

## Resubmission

This is a resubmission of version 0.1.2, now numbered 0.2.0. Thank you for
the review. In response:

* The description no longer starts with "Functions for".
* References in the description now give authors, year, and title in quotes,
  followed by `<doi:...>` or `<https:...>`.
* `standard_score.Rd` now has a `\value` section. We also expanded the
  `\value` sections of other functions to say what the output means.
* We could not find a call to `installed.packages()` in the package.
  `composite_iq_shiny()` checks for the packages it needs with
  `requireNamespace()`, and calls `utils::install.packages()` only in an
  interactive session, after the user agrees.

Since the first submission we also made argument names consistent across
functions (old names still work, with a deprecation warning), added input
checks and print methods, and expanded the tests. See `NEWS.md`.
