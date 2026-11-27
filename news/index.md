# Changelog

## psycheval 0.1.2

- Initial CRAN submission.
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
