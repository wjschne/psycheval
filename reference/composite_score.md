# Compute composite score

Computes a standardized weighted composite of subtest scores, rescaled
to the composite's metric.

## Usage

``` r
composite_score(
  x,
  R,
  mu_x = 100,
  sigma_x = 15,
  mu_composite = 100,
  sigma_composite = 15,
  w = NULL
)
```

## Arguments

- x:

  Vector of subtest scores

- R:

  Subtest score correlation matrix

- mu_x:

  Vector of subtest means (or a single mean for all subtests)

- sigma_x:

  Vector of subtest standard deviations (or a single standard deviation
  for all subtests)

- mu_composite:

  Composite mean

- sigma_composite:

  Composite standard deviation

- w:

  Vector of weights (defaults to equal weights)

## Value

A single number: the composite score, on a scale with mean
`mu_composite` and standard deviation `sigma_composite`

## Examples

``` r
# Subtest scores
x <- c(12, 14)
R <- matrix(c(1, .6, .6, 1), nrow = 2)
composite_score(
  x = x,
  R = R,
  mu_x = 10,
  sigma_x = 3
)
#> [1] 116.7705
```
