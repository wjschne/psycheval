# psycheval Development Priorities

Working checklist for psycheval development. Check items off (`- [x]`) as they are finished, and add new items under the right section. Keep finished items in place until the next release, then move them to the **Done** section (and to NEWS.md).

Last reviewed: 2026-12-03

## Waiting on CRAN (0.1.2 submitted 2026-11-27, changes requested; resubmitting as 0.2.0)

- [x] Make the changes CRAN asked for in its first review (done 2026-12-22: description wording and references, `\value` for `standard_score()`; `installed.packages()` was never used, which `cran-comments.md` explains)
- [x] Settle the version number for the resubmission (decided 2026-12-22: 0.2.0, the version the deprecation warnings name)
- [ ] Resubmit: rerun win-builder and R-hub, then `devtools::submit_cran()`
- [ ] If CRAN asks for changes: fix them, keep the version at 0.2.0 unless CRAN asks otherwise, rerun the release checklist below, and resubmit
- [ ] After acceptance, recreate the GitHub release with `usethis::use_github_release()` while `HEAD` is still the accepted commit (the first release and its `v0.1.2` tag were deleted on 2026-11-27 because they were made before acceptance). If commits have landed since, create the release by hand and point the tag at the accepted commit.
- [ ] After acceptance, `usethis::use_dev_version()` (0.2.0.9000) and add a `# psycheval (development version)` heading to NEWS.md
- [ ] After acceptance, change the README install instructions to `install.packages("psycheval")` (keep the r-universe line for the development version), then re-knit
- [x] Commit the pending `.Rbuildignore` change (`^CRAN-SUBMISSION$` and `^dev$`) (done 2026-12-03)

## Before the next CRAN release

- [ ] Review `dev/CONVENTIONS.md` against the code, and decide or fix its open inconsistencies (every release). The table was started 2026-12-03 and none of its rows have been decided yet.
- [ ] Add a NEWS.md entry for every user-visible change (check `git log` since the last release)
- [ ] `devtools::document()`, then `devtools::check()` with no errors, warnings, or notes
- [x] `devtools::spell_check()` (create `inst/WORDLIST` and add legitimate words) (done 2026-12-05: no typos; `inst/WORDLIST` created and `Language: en-US` added to DESCRIPTION; rerun before release)
- [x] `urlchecker::url_check()` (done 2026-12-05: all 8 URLs correct; rerun before release)
- [ ] Re-knit the README (`README.Rmd` to `README.md`; the pre-commit hook blocks commits when `README.md` is older) and rebuild the pkgdown site
- [ ] Update `cran-comments.md` and the version in `DESCRIPTION`
- [ ] `devtools::check_win_devel()` and `rhub::rhub_check()` (Mac, Linux, Windows)
- [ ] If the defaults in `estimated_stability()` change, check them against Table 3 of Breit et al. (2024) (verified 2026-11-27)

## Package quality

- [x] Decide argument names for reliability, confidence level, and covariance matrices (rows 1–3; done 2026-12-03: `rxx`/`ryy`/`rxy`, `ci_level`, `cov_matrix`, with the old names deprecated in 0.2.0)
- [x] Decide default reliabilities (row 5; done 2026-12-03: no default where reliability drives the main result, .90 elsewhere; `difference_score()` warns when `rxx` or `ryy` is omitted)
- [x] Decide the rounding argument (row 4; done 2026-12-03: `accuracy`, with `digits` deprecated in `x2standard()`)
- [x] Require the main input of `w2p()` (row 6; done 2026-12-03: omitting `w` warns and uses 500)
- [x] Define the W scale constant once (row 7; done 2026-12-03: internal `w_units_per_logit`)
- [x] Make range-check error messages match CODE-5 (row 8; done 2026-12-05: "... between 0 and 1, exclusive." in `rpi()` and `p_true_score_less_than_threshold()`)
- [x] Finish CODE-5 (row 11; done 2026-12-05: S7 validator messages are an exception, and the `conditional_covariance()` variable-list error ends with a period)
- [x] Rename the `r_dd` output of `difference_score()` to `rdd` (row 10; done 2026-12-05, a breaking change listed in NEWS.md with the other output renames)
- [x] Give the lists returned by `difference_score()` and `conditional_covariance()` S3 classes with `format()` and `print()` methods (row 9; done 2026-12-05). The "Open inconsistencies" table is now empty.
- [ ] After 0.2.0 is on CRAN: remove the deprecated arguments, the .90 fallback for omitted `rxx`/`ryy` in `difference_score()`, and the 500 fallback for omitted `w` in `w2p()`, no earlier than the release after it.
- [x] Add tests for the exported functions that have none (TEST-2): `composite_covariance()`, `multivariate_ci()`, `w2p()`, `logit2w()`, `w2logit()`, `estimated_stability()` (done 2026-12-03, with hand-checked values per TEST-3; also added hand-checked tests for `difference_score()`, `p_true_score_less_than_threshold()`, and `rpi()`)
- [x] Split `tests/testthat/test-main.R` into one file per topic (TEST-1) (done 2026-12-03)
- [x] Add a `tests/testthat/test-conventions.R` that checks the rules that can be checked automatically (done 2026-12-05; the checked rules are listed at the top of `dev/CONVENTIONS.md`, and it found the two new rows in the open inconsistencies table and a missing `@return` for `standard_score()`, now added)
- [x] Rename the arguments of `rpi()` to `w` and `refw` (row 1; done 2026-12-05, with `x` and `mu` deprecated)
- [x] Decide the remaining open inconsistency found by `test-conventions.R` (row 2; done 2026-12-05: `composite_iq_shiny()` is tested with the install prompt and `shiny::runGitHub()` mocked, TEST-2 has no exemptions, and the "Open inconsistencies" table is empty)
- [x] Check inputs in every exported function (ARG-7; done 2026-12-05: helpers in `R/checks.R`, an `expect_error()` test for each check, and a conventions test that `rxx`, `ryy`, and `ci_level` reject 95)
- [x] Group the reference index in `_pkgdown.yml` (done 2026-12-05: standard scores, composites, difference scores, conditional distributions, W scores, stability, package)

## Backlog

Ideas, in no particular order. Move an item up when it has an owner and a date.

- [ ] A vignette that works through a full score report (standard scores, composites, differences, multivariate CIs)
- [ ] Cross-references from each help page to the relevant chapter of *Individual Psychometrics*

## Done

Move finished items here at each release, and copy them to NEWS.md.

- [x] First CRAN submission: bug fixes, documentation review, `standard_score` S7 class, `estimated_stability()`, `composite_iq_shiny()` (0.1.2, submitted 2026-11-27)
