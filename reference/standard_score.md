# Create standard scores

An S7 class for observed standard scores. Computed properties give the
estimated true score, standard errors, confidence intervals around the
estimated true score, and percentile ranks.

## Usage

``` r
standard_score(
  .data = numeric(0),
  mu = 100L,
  sigma = 15,
  rxx = 0.9,
  ci_level = 0.95,
  accuracy = 1
)
```

## Arguments

- .data:

  observed score(s)

- mu:

  population mean

- sigma:

  population standard deviation

- rxx:

  reliability coefficient (between 0 and 1)

- ci_level:

  confidence level (between 0 and 1, exclusive)

- accuracy:

  rounding accuracy used when formatting `ci`

## Value

A `standard_score` object: a numeric vector of observed scores with the
properties listed under Slots (read them with `@`).

## Slots

- `estimated_true_score`:

  estimated true score (regressed toward the mean by `rxx`)

- `estimated_true_score_rescaled`:

  estimated true score rescaled to the observed score metric (regressed
  toward the mean by `sqrt(rxx)`)

- `standard_error_of_measurement`:

  standard error of measurement

- `standard_error_of_estimation`:

  standard error of estimation

- `margin_of_error`:

  margin of error

- `z`:

  z-score associated with `ci_level`

- `ci_lower_bound`:

  lower bound of CI

- `ci_upper_bound`:

  upper bound of CI

- `ci`:

  CI as a formatted range (character)

- `percentile`:

  percentile rank expressed as a proportion and formatted as character
  without a leading zero (e.g., `".98"`). Extreme values are shown with
  one significant digit (e.g., `".001"` or `".999"`).

## Examples

``` r
x <- standard_score(140, rxx = .97)
x
#> [1] 140
x@ci
#> [1] "134–144"
x@percentile
#> [1] ".996"
x@estimated_true_score
#> [1] 138.8
```
