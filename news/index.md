# Changelog

## psycheval 0.2.0

- First version on CRAN.
- Argument names are now consistent across functions. The old names
  still work but give a deprecation warning:
  - [`multivariate_ci()`](https://wjschne.github.io/psycheval/reference/multivariate_ci.md):
    `r_xx` is now `rxx`, `sigma` is now `cov_matrix`, and `ci` is now
    `ci_level`.
  - [`difference_score()`](https://wjschne.github.io/psycheval/reference/difference_score.md):
    `r_xx`, `r_yy`, and `r_xy` are now `rxx`, `ryy`, and `rxy`, and `ci`
    is now `ci_level`.
  - [`conditional_covariance()`](https://wjschne.github.io/psycheval/reference/conditional_covariance.md):
    `sigma` is now `cov_matrix`.
  - [`composite_covariance()`](https://wjschne.github.io/psycheval/reference/composite_covariance.md):
    `Sigma` is now `cov_matrix`.
  - [`rpi()`](https://wjschne.github.io/psycheval/reference/rpi.md): `x`
    is now `w` and `mu` is now `refw`, matching
    [`w2p()`](https://wjschne.github.io/psycheval/reference/w2p.md),
    [`logit2w()`](https://wjschne.github.io/psycheval/reference/logit2w.md),
    and
    [`w2logit()`](https://wjschne.github.io/psycheval/reference/w2logit.md).
  - [`x2standard()`](https://wjschne.github.io/psycheval/reference/x2standard.md):
    `digits` is now `accuracy` (as in
    [`scales::number()`](https://scales.r-lib.org/reference/number.html)
    and the `accuracy` property of `standard_score`), so `digits = 2`
    becomes `accuracy = .01`. Code that passed `digits` by position (the
    sixth argument) now sets `accuracy` instead and should be changed.
- Breaking change: some output names changed to match the new argument
  names.
  [`multivariate_ci()`](https://wjschne.github.io/psycheval/reference/multivariate_ci.md)
  returns a `rxx` column (was `r_xx`);
  [`difference_score()`](https://wjschne.github.io/psycheval/reference/difference_score.md)
  returns `rxx`, `ryy`, `rxy`, `ci_level`, and `rdd` (were `r_xx`,
  `r_yy`, `r_xy`, `ci`, and `r_dd`);
  [`conditional_covariance()`](https://wjschne.github.io/psycheval/reference/conditional_covariance.md)
  returns `cov_conditional` and `cov_matrix` (were `sigma_conditional`
  and `sigma`). The `sigma_conditional` column of
  `descriptives_conditional` (a standard deviation) is unchanged.
- Error messages in
  [`conditional_covariance()`](https://wjschne.github.io/psycheval/reference/conditional_covariance.md)
  now refer to `cov_matrix`.
- [`difference_score()`](https://wjschne.github.io/psycheval/reference/difference_score.md)
  no longer has default reliabilities, because every result depends on
  them. Calls that omit `rxx` or `ryy` still use .90 but give a
  deprecation warning.
- [`x2standard()`](https://wjschne.github.io/psycheval/reference/x2standard.md)
  now defaults to `rxx = .90` (was .95), matching
  [`standard_score()`](https://wjschne.github.io/psycheval/reference/standard_score.md).
  This changes the estimated true scores and confidence intervals of
  results that relied on the default; the converted scores are
  unchanged.
- [`w2p()`](https://wjschne.github.io/psycheval/reference/w2p.md) no
  longer has a default for `w`, matching
  [`logit2w()`](https://wjschne.github.io/psycheval/reference/logit2w.md)
  and
  [`w2logit()`](https://wjschne.github.io/psycheval/reference/w2logit.md).
  Calls that omit it still use 500 but give a deprecation warning.
- [`difference_score()`](https://wjschne.github.io/psycheval/reference/difference_score.md)
  and
  [`conditional_covariance()`](https://wjschne.github.io/psycheval/reference/conditional_covariance.md)
  now return classed lists (`difference_score` and
  `conditional_covariance`) that print as short summaries. The elements
  are unchanged and still available with `$`; use
  [`unclass()`](https://rdrr.io/r/base/class.html) to see the full list.
- Exported functions now check their inputs and give a clear error
  instead of a silently wrong result: reliabilities, correlations, and
  confidence levels must be between 0 and 1 (so `rxx = 95` or
  `ci_level = 95` is an error), standard deviations and `scale` must be
  positive, and `tails` must be 1 or 2. This affects
  [`difference_score()`](https://wjschne.github.io/psycheval/reference/difference_score.md),
  [`multivariate_ci()`](https://wjschne.github.io/psycheval/reference/multivariate_ci.md),
  [`x2standard()`](https://wjschne.github.io/psycheval/reference/x2standard.md),
  [`composite_score()`](https://wjschne.github.io/psycheval/reference/composite_score.md),
  [`composite_covariance()`](https://wjschne.github.io/psycheval/reference/composite_covariance.md),
  [`p_true_score_less_than_threshold()`](https://wjschne.github.io/psycheval/reference/p_true_score_less_than_threshold.md),
  and [`rpi()`](https://wjschne.github.io/psycheval/reference/rpi.md).
- The range-check errors in
  [`rpi()`](https://wjschne.github.io/psycheval/reference/rpi.md) and
  [`p_true_score_less_than_threshold()`](https://wjschne.github.io/psycheval/reference/p_true_score_less_than_threshold.md)
  now use the same wording (“… must be between 0 and 1, exclusive.”).
- Internal changes only:
  [`composite_iq_shiny()`](https://wjschne.github.io/psycheval/reference/composite_iq_shiny.md)
  now has tests, which mock the install prompt and the app launch.

## psycheval 0.1.2

- First version submitted to CRAN (not released there).
- Added
  [`standard_score()`](https://wjschne.github.io/psycheval/reference/standard_score.md)
  S7 class,
  [`estimated_stability()`](https://wjschne.github.io/psycheval/reference/estimated_stability.md),
  and
  [`composite_iq_shiny()`](https://wjschne.github.io/psycheval/reference/composite_iq_shiny.md).
- [`x2standard()`](https://wjschne.github.io/psycheval/reference/x2standard.md)
  now returns a `standard_score` object and keeps the `rxx` and
  `ci_level` of a `standard_score` input.
- [`rpi()`](https://wjschne.github.io/psycheval/reference/rpi.md)
  objects now print correctly, and interpretations show probabilities to
  two decimals.
- [`conditional_covariance()`](https://wjschne.github.io/psycheval/reference/conditional_covariance.md)
  now treats predictors with missing values as outcomes.
- [`difference_score()`](https://wjschne.github.io/psycheval/reference/difference_score.md)
  prevalence is now centered on `mu_x - mu_y`, and its confidence
  interval is always two-sided.
