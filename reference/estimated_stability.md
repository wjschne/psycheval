# Estimated stability coefficient for IQ

Uses the best-fitting model of general ability from Table 3 of Breit et
al. (2024). Age is centered at 20 years and the retest interval is
centered at 5 years.

## Usage

``` r
estimated_stability(
  age,
  interval,
  different_battery_family = FALSE,
  b0 = 0.716,
  b1 = 0.003,
  b2 = -0.258,
  b3 = 0,
  b4 = -0.095,
  b5 = -0.138,
  b6 = -0.104
)
```

## Arguments

- age:

  age (in years) at initial testing

- interval:

  years between tests

- different_battery_family:

  logical. `TRUE` if the two tests are from different battery families
  (e.g., WAIS and Stanford-Binet). Defaults to `FALSE`, meaning either
  the same test or a test from the same battery family (e.g., WISC and
  WAIS).

- b0:

  Horizontal asymptote

- b1:

  Age scaling factor

- b2:

  Age growth rate

- b3:

  Interval-age interaction

- b4:

  Interval scaling factor

- b5:

  Interval growth rate

- b6:

  Different battery family effect

## Value

A numeric vector of estimated test-retest (stability) correlations

## References

Breit, M., Scherrer, V., Tucker-Drob, E. M., & Preckel, F. (2024). The
stability of cognitive abilities: A meta-analytic review of longitudinal
studies. *Psychological Bulletin*.
[doi:10.1037/bul0000425](https://doi.org/10.1037/bul0000425)

## Examples

``` r
estimated_stability(
  age = 12,
  interval = 6,
  different_battery_family = TRUE
)
#> [1] 0.6711221
```
