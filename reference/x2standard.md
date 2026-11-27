# Convert x to a standard score

Linearly rescales scores to a new mean and standard deviation and
returns them as a
[standard_score](https://wjschne.github.io/psycheval/reference/standard_score.md)
object.

## Usage

``` r
x2standard(
  x,
  mu_x = NULL,
  sigma_x = NULL,
  mu_new = 100,
  sigma_new = 15,
  digits = ifelse(sigma_new == 1, 2, 0),
  rxx = 0.95,
  ci_level = 0.95
)
```

## Arguments

- x:

  a numeric vector or a
  [standard_score](https://wjschne.github.io/psycheval/reference/standard_score.md)
  object

- mu_x:

  mean of current scores. If `NULL`, the sample mean of `x` is used (or
  the `mu` property if `x` is a
  [standard_score](https://wjschne.github.io/psycheval/reference/standard_score.md)).

- sigma_x:

  standard deviation of current scores. If `NULL`, the sample standard
  deviation of `x` is used (or the `sigma` property if `x` is a
  [standard_score](https://wjschne.github.io/psycheval/reference/standard_score.md)).

- mu_new:

  mean of new scores

- sigma_new:

  standard deviation of new scores

- digits:

  number of decimal digits used when displaying confidence intervals
  (defaults to 2 for z-scores and 0 otherwise)

- rxx:

  reliability coefficient. If `x` is a
  [standard_score](https://wjschne.github.io/psycheval/reference/standard_score.md)
  and `rxx` is not supplied, the `rxx` property of `x` is used.

- ci_level:

  confidence level (between 0 and 1). If `x` is a
  [standard_score](https://wjschne.github.io/psycheval/reference/standard_score.md)
  and `ci_level` is not supplied, the `ci_level` property of `x` is
  used.

## Value

a
[standard_score](https://wjschne.github.io/psycheval/reference/standard_score.md)
object

## Examples

``` r
x2standard(13, mu_x = 10, sigma_x = 3)
#> [1] 115
```
