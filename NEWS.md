# psycheval (development version)

* Argument names are now consistent across functions (see `dev/CONVENTIONS.md`, ARG-3 to ARG-5). The old names still work but give a deprecation warning:
  * `multivariate_ci()`: `r_xx` is now `rxx`, `sigma` is now `cov_matrix`, and `ci` is now `ci_level`.
  * `difference_score()`: `r_xx`, `r_yy`, and `r_xy` are now `rxx`, `ryy`, and `rxy`, and `ci` is now `ci_level`.
  * `conditional_covariance()`: `sigma` is now `cov_matrix`.
  * `composite_covariance()`: `Sigma` is now `cov_matrix`.
  * `rpi()`: `x` is now `w` and `mu` is now `refw`, matching `w2p()`, `logit2w()`, and `w2logit()`.
  * `x2standard()`: `digits` is now `accuracy` (as in `scales::number()` and the `accuracy` property of `standard_score`), so `digits = 2` becomes `accuracy = .01`. Code that passed `digits` by position (the sixth argument) now sets `accuracy` instead and should be changed.
* Breaking change: some output names changed to match the new argument names. `multivariate_ci()` returns a `rxx` column (was `r_xx`); `difference_score()` returns `rxx`, `ryy`, `rxy`, `ci_level`, and `rdd` (were `r_xx`, `r_yy`, `r_xy`, `ci`, and `r_dd`); `conditional_covariance()` returns `cov_conditional` and `cov_matrix` (were `sigma_conditional` and `sigma`). The `sigma_conditional` column of `descriptives_conditional` (a standard deviation) is unchanged.
* Error messages in `conditional_covariance()` now refer to `cov_matrix`.
* `difference_score()` no longer has default reliabilities, because every result depends on them. Calls that omit `rxx` or `ryy` still use .90 but give a deprecation warning.
* `x2standard()` now defaults to `rxx = .90` (was .95), matching `standard_score()`. This changes the estimated true scores and confidence intervals of results that relied on the default; the converted scores are unchanged.
* `w2p()` no longer has a default for `w`, matching `logit2w()` and `w2logit()`. Calls that omit it still use 500 but give a deprecation warning.
* `difference_score()` and `conditional_covariance()` now return classed lists (`difference_score` and `conditional_covariance`) that print as short summaries. The elements are unchanged and still available with `$`; use `unclass()` to see the full list.
* Exported functions now check their inputs and give a clear error instead of a silently wrong result: reliabilities, correlations, and confidence levels must be between 0 and 1 (so `rxx = 95` or `ci_level = 95` is an error), standard deviations and `scale` must be positive, and `tails` must be 1 or 2. This affects `difference_score()`, `multivariate_ci()`, `x2standard()`, `composite_score()`, `composite_covariance()`, `p_true_score_less_than_threshold()`, and `rpi()`.
* The range-check errors in `rpi()` and `p_true_score_less_than_threshold()` now use the same wording ("... must be between 0 and 1, exclusive.").
* Internal changes only: `composite_iq_shiny()` now has tests, which mock the install prompt and the app launch.

# psycheval 0.1.2

* Initial CRAN submission.
* Added `standard_score()` S7 class, `estimated_stability()`, and `composite_iq_shiny()`.
* `x2standard()` now returns a `standard_score` object and keeps the `rxx` and `ci_level` of a `standard_score` input.
* `rpi()` objects now print correctly, and interpretations show probabilities to two decimals.
* `conditional_covariance()` now treats predictors with missing values as outcomes.
* `difference_score()` prevalence is now centered on `mu_x - mu_y`, and its confidence interval is always two-sided.
