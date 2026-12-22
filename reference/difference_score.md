# Difference score statistics

Computes the reliability of the difference between two scores, a
confidence interval for the true difference, the statistical
significance of the observed difference, and the prevalence of a
difference at least as large in the population. Assumes bivariate
normality and uncorrelated measurement errors.

## Usage

``` r
difference_score(
  x,
  y,
  rxx,
  ryy,
  rxy = 0,
  mu = 100,
  sigma = 15,
  ci_level = 0.95,
  mu_x = mu,
  mu_y = mu,
  sigma_x = sigma,
  sigma_y = sigma,
  tails = 2,
  r_xx = deprecated(),
  r_yy = deprecated(),
  r_xy = deprecated(),
  ci = deprecated()
)
```

## Arguments

- x:

  first score

- y:

  second score

- rxx:

  reliability of x (required; see Details)

- ryy:

  reliability of y (required; see Details)

- rxy:

  correlation between x and y

- mu:

  population mean of both x and y

- sigma:

  population standard deviation of both x and y

- ci_level:

  confidence level (between 0 and 1) of the confidence interval of the
  true difference score. The interval is always two-sided.

- mu_x:

  population mean of x (defaults to mu)

- mu_y:

  population mean of y (defaults to mu)

- sigma_x:

  population standard deviation of x (defaults to sigma)

- sigma_y:

  population standard deviation of y (defaults to sigma)

- tails:

  number of tails (1 or 2) for the significance and prevalence of the
  difference score

- r_xx, r_yy, r_xy, ci:

  **\[deprecated\]** Use `rxx`, `ryy`, `rxy`, and `ci_level` instead.

## Value

A list of class `difference_score` (it prints as a short summary; use
`$` or [`unclass()`](https://rdrr.io/r/base/class.html) to get the
elements) with the following elements:

- `d` - Observed difference (`x - y`)

- `d_ci_lb`, `d_ci_ub` - Lower and upper bounds of the confidence
  interval around the estimated true difference

- `d_sig` - p-value of the observed difference under the null hypothesis
  that the true scores of x and y are equal

- `d_prevalence` - Proportion of the population with a difference at
  least as extreme as `d` (relative to the expected difference,
  `mu_x - mu_y`)

- `sd_d` - Population standard deviation of observed differences

- `rdd` - Reliability of the difference score

- `x`, `y`, `rxx`, `ryy`, `rxy`, `mu_x`, `mu_y`, `sigma_x`, `sigma_y`,
  `tails`, `ci_level` - The input values

## Details

`rxx` and `ryy` have no default, because every result depends on them.
Until psycheval 0.2.0 they defaulted to .90; calls that omit them still
use .90 but give a deprecation warning, and will be an error in a later
release.

## Examples

``` r
difference_score(
  x = 120,
  y = 110,
  rxx = .95,
  ryy = .92,
  rxy = .65,
  mu = 100,
  sigma = 15
)
#> Difference score (x - y)
#>   x = 120, y = 110, d = 10
#>   Reliability of the difference (rdd): .81
#>   95% CI of the true difference: -1 to 18
#>   p (two-tailed): .064
#>   Prevalence (two-tailed): .426
```
