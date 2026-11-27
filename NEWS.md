# psycheval 0.1.2

* Initial CRAN submission.
* Added `standard_score()` S7 class, `estimated_stability()`, and `composite_iq_shiny()`.
* `x2standard()` now returns a `standard_score` object and keeps the `rxx` and `ci_level` of a `standard_score` input.
* `rpi()` objects now print correctly, and interpretations show probabilities to two decimals.
* `conditional_covariance()` now treats predictors with missing values as outcomes.
* `difference_score()` prevalence is now centered on `mu_x - mu_y`, and its confidence interval is always two-sided.
