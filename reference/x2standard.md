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
  accuracy = ifelse(sigma_new == 1, 0.01, 1),
  rxx = 0.9,
  ci_level = 0.95,
  digits = deprecated()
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

- accuracy:

  rounding accuracy used when formatting the confidence interval (the
  `ci` property), as in
  [`scales::number()`](https://scales.r-lib.org/reference/number.html):
  `1` rounds to whole numbers, `.01` to two decimals. Defaults to `.01`
  for z-scores (`sigma_new = 1`) and `1` otherwise.

- rxx:

  reliability coefficient (default .90). It affects only the estimated
  true score and confidence interval properties of the result. If `x` is
  a
  [standard_score](https://wjschne.github.io/psycheval/reference/standard_score.md)
  and `rxx` is not supplied, the `rxx` property of `x` is used.

- ci_level:

  confidence level (between 0 and 1). If `x` is a
  [standard_score](https://wjschne.github.io/psycheval/reference/standard_score.md)
  and `ci_level` is not supplied, the `ci_level` property of `x` is
  used.

- digits:

  **\[deprecated\]** Use `accuracy` instead (`digits = 2` is
  `accuracy = .01`).

## Value

A
[standard_score](https://wjschne.github.io/psycheval/reference/standard_score.md)
object: a numeric vector of the scores rescaled to the new metric, with
properties such as the confidence interval (`ci`), estimated true score,
and percentile rank (read them with `@`)

## Examples

``` r
x2standard(13, mu_x = 10, sigma_x = 3)
#> [1] 115
```
