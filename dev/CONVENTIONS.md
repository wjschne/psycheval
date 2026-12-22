# psycheval Conventions

The rules psycheval follows, so that new functions look and behave like the
existing ones. Each rule has an ID (e.g., ARG-4) that commits, NEWS
entries, and reviews can refer to.

**Keeping this document current**

* A change that sets or changes a convention updates this file in the same
  commit.
* *Checked* rules are enforced by `tests/testthat/test-conventions.R`
  (added 2026-12-05). Prefer adding a check over adding prose. Checked:
  ARG-1 (main input first, no default), ARG-2 (`mu_x = mu`, `sigma = 15`),
  ARG-3 and ARG-4 (retired names only as deprecated arguments; `rxx`,
  `ci_level` defaults), ARG-5 (`sigma` is never a matrix), ARG-6 (`w` and
  `refw = 500`), ARG-7 (`rxx`, `ryy`, and `ci_level` reject 95), ARG-9
  (deprecated arguments last and documented), ARG-10 (`digits` only as a
  deprecated argument), RET-3 (`print()` methods have `format()` methods),
  DOC-2 (title, `@return`, `@examples`, every argument documented), DOC-3
  (no `\dontrun{}`), TEST-1, TEST-2, CODE-3, and CODE-6. A known departure
  is exempted by name in the test, with a pointer to its row in the table
  below.
* Before each CRAN release, review this file against the code (see
  `dev/priorities.md`).
* Known departures from a rule are listed under [Open
  inconsistencies](#open-inconsistencies) until they are fixed or accepted
  as exceptions. Rules marked *Undecided* wait on a row in that table.

## New-function checklist

For a new exported function:

- [ ] Arguments follow [ARG](#arguments): main input first, shared names and defaults for population parameters, reliability, and confidence level
- [ ] Inputs whose invalid values would give a silently wrong answer are checked, with an error message that follows [CODE-5](#code)
- [ ] Return value follows [RET](#return-values); a new class gets `format()` and `print()` methods
- [ ] Documentation follows [DOC](#documentation): title, statistical assumptions, ranges and units in `@param`, structure in `@return`, `@references` for published formulas, `@export`, runnable `@examples`
- [ ] Tests in `tests/testthat/` ([TEST](#tests)), including a hand-checked numeric result
- [ ] Listed in the right section of the `_pkgdown.yml` reference index (`pkgdown::check_pkgdown()` reports topics that are missing)
- [ ] NEWS.md entry under the development version ([NEWS](#news))
- [ ] `devtools::document()` run, so `NAMESPACE` and `man/` are current
- [ ] If the function belongs in the README, add it to `README.Rmd` and re-knit ([DOC-5](#documentation))

## Arguments

* **ARG-1.** The main input comes first. Observed scores are named `x` (and
  `y` for a second score). Other main inputs keep their own names: `w` for W
  scores, `logit` for logits, `age` for `estimated_stability()`, `.data` for the
  `standard_score()` constructor.
  The main input has no default. Decided 2026-12-03 (the `w = 500` default
  of `w2p()` was deprecated). The exception is the `standard_score()`
  constructor, which S7 generates with a default for `.data`. *Checked.*
* **ARG-2.** Population parameters are `mu` (mean) and `sigma` (standard
  deviation), defaulting to the standard score metric (`mu = 100`,
  `sigma = 15`) when a default makes sense. Parameters for a specific
  variable add a suffix: `mu_x`, `sigma_x`, `mu_y`, `sigma_y`; for a
  composite, `mu_composite` and `sigma_composite`; for the target metric of a
  conversion, `mu_new` and `sigma_new`. When a function has both, the
  specific arguments default to the shared ones (`mu_x = mu`), as in
  `difference_score()`. `sigma` is always a standard deviation, never a
  matrix (see ARG-5).
* **ARG-3.** Reliability coefficients are proportions between 0 and 1, named
  `rxx` (and `ryy` for a second score). The correlation between two scores
  is `rxy`. Decided 2026-12-03 (`r_xx`, `r_yy`, and `r_xy` were deprecated).
  Reliabilities in returned values follow the same pattern (`rdd` for a
  difference score; it was `r_dd` before 0.2.0).
  A reliability has no default when it drives the function's main result
  (`difference_score()`, `multivariate_ci()`,
  `p_true_score_less_than_threshold()`). When it affects only secondary
  results, such as the confidence interval properties of a `standard_score`,
  it defaults to `.90` (`x2standard()`, `standard_score()`). Decided
  2026-12-03.
* **ARG-4.** Confidence levels are proportions between 0 and 1 (`.95`, never
  `95`), named `ci_level`, and confidence intervals are two-sided. Decided
  2026-12-03 (`ci` was deprecated as an argument; `ci` remains the
  `standard_score` property that holds the formatted interval).
* **ARG-5.** A covariance matrix is `cov_matrix`, and a correlation matrix is
  `R` (as in `composite_score()`). Covariance matrices computed inside a
  function or returned by it use a `cov_` prefix (`cov_conditional`,
  `cov_composite`). Decided 2026-12-03 (`sigma` in `multivariate_ci()` and
  `conditional_covariance()` and `Sigma` in `composite_covariance()` were
  deprecated).
* **ARG-6.** W-score functions take the reference ability as `refw`
  (default 500) and use the W scale, on which a 20-point difference
  corresponds to odds of 9 to 1 (`20 / log(9)` W units per logit). Code uses
  the internal constant `w_units_per_logit` for this value; the only literal
  copy is the default of `scale` in `rpi()`, kept so its usage line is
  readable, and a test checks that the two match. Functions
  that allow other scales take a `scale` argument in ability units per logit
  (as in `rpi()`) and keep the names `w` and `refw`. Decided 2026-12-05
  (`x` and `mu` in `rpi()` were deprecated).
* **ARG-7.** Probabilities, proportions, and criteria are between 0 and 1.
  Exported functions check the range of every reliability, correlation,
  confidence level, and criterion, and that standard deviations and scales
  are positive, using the internal helpers in `R/checks.R`
  (`check_between()`, `check_positive()`, `check_tails()`). The helpers work
  on vectors, let missing values through, follow CODE-5, and report the
  error as coming from the exported function. Reliabilities and confidence
  levels are exclusive of 0 and 1, except where the `standard_score`
  validator allows a reliability of 1 (`x2standard()`, `standard_score()`).
  Decided 2026-12-05. *Checked* for `rxx`, `ryy`, and `ci_level`.
* **ARG-8.** Functions that match variables across inputs do so by name:
  `x` and the row and column names of the matrix must agree
  (`conditional_covariance()`), or names are taken from `x` by default
  (`v_names = names(x)` in `multivariate_ci()`).
* **ARG-9.** Renaming an exported argument keeps the old name working, with a
  deprecation warning, for at least one release, and gets a NEWS entry. Add
  the old name at the end of the signature with a default of
  `deprecated()`, document it with `` `r lifecycle::badge("deprecated")` ``,
  and, when `lifecycle::is_present()`, call `lifecycle::deprecate_warn()` and
  copy its value to the new argument. Test each deprecated argument
  separately with `lifecycle::expect_deprecated()` (TEST-5).
* **ARG-10.** Rounding for display is set with `accuracy`, as in
  `scales::number()` (`1` for whole numbers, `.01` for two decimals), never
  with `digits`. Decided 2026-12-03 (`digits` in `x2standard()` was
  deprecated).

## Return values

* **RET-1.** Functions that compute one value per score are vectorized over
  `x` and return a numeric vector of the same length.
* **RET-2.** Functions that compute several related statistics for one case
  return a named list that includes the inputs, so the result can be
  reported on its own (`difference_score()`, `conditional_covariance()`).
  Inputs are stored under the same names as the arguments (`rxx`,
  `ci_level`, `cov_matrix`). The list has an S3 class named after the
  function, with `format()` and `print()` methods that show a short summary
  (RET-3).
  Functions that compute the same statistics for several variables return a
  data frame with one row per variable (`multivariate_ci()`). Supporting
  results that do not fit the table go in attributes
  (`attr(d, "conditional_covariance")`).
* **RET-3.** Classed results: a lightweight result that only needs special
  printing is an S3 class on top of a base type, with its settings in
  attributes (`rpi`), or an S3 class on a named list (`difference_score`,
  `conditional_covariance`; RET-2). A score object with computed properties
  is an S7 class ([S7](#s7-classes)). A new class gets `format()` and
  `print()` methods.
* **RET-4.** `print()` methods return `x` invisibly.
* **RET-5.** Probabilities are returned as proportions, not percentages.
  Formatted strings that show a proportion drop the leading zero
  (`".84"`), as in the `percentile` property of `standard_score`.

## S7 classes

* **S7-1.** S7 classes are created with `S7::new_class()` and
  `package = "psycheval"`, and have a `validator` that checks ranges
  (reliability between 0 and 1, positive `sigma`, confidence level between 0
  and 1). Validator messages follow the exception in CODE-5.
* **S7-2.** Methods for base generics such as `print` are registered inside
  `local({ S7::method(print, cls) <- ... })`. At top level, `method<-`
  assigns an object named `print` into the package namespace, which breaks
  S3 dispatch for other classes (it broke `print.rpi` until 0.1.2).
* **S7-3.** `.onLoad()` in `R/zzz.R` calls `S7::methods_register()`. Keep it.
* **S7-4.** Property getters call functions with `pkg::fun()` (for example,
  `stats::pnorm()`). `R CMD check` does not look inside getters for
  undeclared or unqualified functions, so it will not catch a mistake there
  (an undeclared `stringr` call slipped through before 0.1.2).

## Documentation

* **DOC-1.** All user-facing functions use roxygen2 with Markdown
  (`Roxygen: list(markdown = TRUE)`). Edit the roxygen comments, then run
  `devtools::document()`. Never edit `NAMESPACE` or `man/` by hand.
* **DOC-2.** Each function has a title in sentence case, a description that
  states the statistical assumptions (for example, multivariate normality and
  uncorrelated measurement errors), `@param` entries that give ranges and
  units, a `@return` that describes the structure (list elements and data
  frame columns in an `\itemize{}`), `@export` (or `@keywords internal`), and
  `@examples`.
* **DOC-3.** Examples run with base R and Imports only. Packages in Suggests
  are used only behind `if (requireNamespace(...))`. Examples that need an
  interactive session or the internet go inside `if (interactive())`, not
  `\dontrun{}`.
* **DOC-4.** A function based on a published formula or table cites it with
  `@references`, using `\doi{}` for the DOI.
* **DOC-5.** `README.Rmd` is the source of the README. Edit it, then re-knit
  with `devtools::build_readme()`. The pre-commit hook refuses commits when
  `README.md` is older than `README.Rmd`; do not bypass it with
  `--no-verify`.
* **DOC-6.** Function names, package names, and arguments are in backticks in
  prose. Package and software names in DESCRIPTION are in single quotes, and
  URLs are in angle brackets (CRAN rules). References in the DESCRIPTION
  description read: authors (year) "Title" `<doi:...>` or `<https:...>`,
  with no space after `doi:`. The description does not start with
  "Functions for".
* **DOC-7.** New words that the spell checker flags go in `inst/WORDLIST`.

## Tests

* **TEST-1.** Tests use testthat edition 3 and live in `tests/testthat/`,
  one file per topic (for example, `test-standard-score.R`,
  `test-w-scores.R`).
* **TEST-2.** Every exported function has at least one test, with no
  exemptions. A function that launches an app, prompts the user, or installs
  packages is tested with those side effects mocked by
  `testthat::local_mocked_bindings()` (`test-shiny-app.R`). Base functions
  such as `interactive()` cannot be mocked directly, so the code calls an
  internal wrapper (`is_interactive()`) that can be. Decided 2026-12-05.
* **TEST-3.** Numeric results are checked against values worked out by hand
  or from a published source, with a comment that shows the calculation or
  cites the source.
* **TEST-4.** Each input check has an `expect_error()` test that matches its
  message.
* **TEST-5.** A bug fix gets a test that fails without the fix. A deprecated
  argument gets a test that it still works and warns.
* **TEST-6.** Packages in Suggests are used in tests only behind
  `testthat::skip_if_not_installed()`.

## Code

* **CODE-1.** Follow the surrounding style: two-space indentation, `<-` for
  assignment, `snake_case` names, one argument per line when a signature
  wraps.
* **CODE-2.** Call functions from Imports and base packages other than
  `base` with `pkg::fun()` (`stats::qnorm()`, `utils::askYesNo()`,
  `scales::number()`). S7 is the exception: it is imported whole with
  `@import S7`.
* **CODE-3.** New dependencies need a reason. Prefer base R. Imports are
  `lifecycle`, `stats`, `utils`, `scales`, and `S7`. Packages needed only by
  `composite_iq_shiny()` are checked at run time with `requireNamespace()`
  and installed only after the user agrees. Only `shiny` is listed in
  Suggests.
* **CODE-4.** The native pipe (`|>`) and `\(x)` are allowed: the package
  requires R >= 4.1.
* **CODE-5.** Error messages are full sentences that end with a period and
  name the argument (`"rxx must be between 0 and 1, exclusive."`). Use
  `call. = FALSE` when the call would not help the user.
  Exception: S7 validator messages are fragments with no period and name the
  property (`"@rxx must be a single value between 0 and 1"`), because S7
  prints them as bullets under its own heading (S7-1).
* **CODE-6.** Exported functions live in `R/main.R`. Input-check helpers
  are in `R/checks.R`, package-level documentation and imports are in
  `R/psycheval-package.R`, and `.onLoad()` is in `R/zzz.R`.
* **CODE-7.** Do not commit generated or scratch files (`.Rhistory`,
  `.Rproj.user`, `mytable.R`, `docs/` output that pkgdown rebuilds in CI).
  Development notes live in `dev/`, which is in `.Rbuildignore`.

## NEWS

* **NEWS-1.** Every user-visible change gets a bullet under
  `# psycheval (development version)` in `NEWS.md`: new functions, changed
  output, changed defaults, renamed arguments, and bug fixes. Internal-only
  changes may share a single "Internal changes only." bullet.
* **NEWS-2.** Bullets are short, name the function, and say what changed for
  the user. Credit outside reporters with a link to the issue.
* **NEWS-3.** At release, the development heading becomes
  `# psycheval X.Y.Z` and a new development heading is added after
  `usethis::use_dev_version()`.

## Open inconsistencies

Departures found in existing code (reviewed 2026-12-03). Decide each one (fix
it, or accept it and rewrite the rule), then delete the row. Renaming
exported arguments follows ARG-9.

| # | Rule | Where | Departure |
|---|------|-------|-----------|

None at the moment (the last row, a test for `composite_iq_shiny()`, was
resolved 2026-12-05).
