# Generate multivariate confidence intervals for a set of scores

Computes confidence intervals for true scores using each observed score
alone (univariate) and using all observed scores simultaneously
(multivariate). Assumes multivariate normality and uncorrelated
measurement errors.

## Usage

``` r
multivariate_ci(
  x,
  rxx,
  mu,
  cov_matrix,
  ci_level = 0.95,
  v_names = names(x),
  r_xx = deprecated(),
  sigma = deprecated(),
  ci = deprecated()
)
```

## Arguments

- x:

  a vector of observed scores

- rxx:

  a vector of reliability coefficients

- mu:

  a vector of population means

- cov_matrix:

  a covariance matrix of the observed scores

- ci_level:

  confidence level (between 0 and 1)

- v_names:

  a vector of variable names

- r_xx, sigma, ci:

  **\[deprecated\]** Use `rxx`, `cov_matrix`, and `ci_level` instead.

## Value

A data frame with the following columns:

- `variable` - Variable names

- `x` - Variable scores

- `rxx` - Reliability coefficients

- `mu_univariate` - Expected true score estimated from the corresponding
  observed score

- `see_univariate` - Standard error of the estimate computed from the
  corresponding reliability coefficient

- `mu_multivariate` - Expected true score estimated from all observed
  scores

- `see_multivariate` - Standard error of the estimate computed from the
  conditional covariance of the true scores given all observed scores

- `upper_univariate` - upper bound of univariate confidence interval

- `lower_univariate` - lower bound of univariate confidence interval

- `upper_multivariate` - upper bound of multivariate confidence interval

- `lower_multivariate` - lower bound of multivariate confidence interval

The conditional covariance matrix of the true scores is attached as the
attribute `"conditional_covariance"`.

## Examples

``` r
# Observed Scores
x <- c(
  vci = 130,
  vsi = 130,
  fri = 70,
  wmi = 130,
  psi = 130
)

# Reliability Coefficients
rxx <- c(
  vci = .92,
  vsi = .92,
  fri = .93,
  wmi = .92,
  psi = .88
)

# Correlation matrix
R <- matrix(
  c(
    1.00, 0.59, 0.59, 0.53, 0.30,
    0.59, 1.00, 0.62, 0.50, 0.36,
    0.59, 0.62, 1.00, 0.53, 0.31,
    0.53, 0.50, 0.53, 1.00, 0.36,
    0.30, 0.36, 0.31, 0.36, 1.00
  ),
  nrow = 5,
  dimnames = list(names(x), names(x))
)

# Covariance matrix
cov_matrix <- R * 15^2

# Population means
mu <- rep(100, 5)

mci <- multivariate_ci(
  x = x,
  rxx = rxx,
  mu = mu,
  cov_matrix = cov_matrix
)

mci
#>     variable   x  rxx mu_univariate see_univariate mu_multivariate
#> vci      vci 130 0.92         127.6       4.069398       126.69804
#> vsi      vsi 130 0.92         127.6       4.069398       126.11601
#> fri      fri  70 0.93          72.1       3.827205        77.64056
#> wmi      wmi 130 0.92         127.6       4.069398       127.29155
#> psi      psi 130 0.88         126.4       4.874423       127.38539
#>     see_multivariate upper_univariate lower_univariate upper_multivariate
#> vci         3.911922        135.57587        119.62413          134.36526
#> vsi         3.896561        135.57587        119.62413          133.75313
#> fri         3.685405         79.60118         64.59882           84.86382
#> wmi         3.953840        135.57587        119.62413          135.04093
#> psi         4.803025        135.95369        116.84631          136.79915
#>     lower_multivariate
#> vci           119.0308
#> vsi           118.4789
#> fri            70.4173
#> wmi           119.5422
#> psi           117.9716

# Conditional covariance of true score estimates
attr(mci, "conditional_covariance")
#>            vci        vsi        fri        wmi        psi
#> vci 15.3031321  0.7940793  0.6610628  0.6064452  0.1059996
#> vsi  0.7940793 15.1831840  0.8677571  0.3369836  0.5206229
#> fri  0.6610628  0.8677571 13.5822068  0.5011386  0.1153453
#> wmi  0.6064452  0.3369836  0.5011386 15.6328484  0.5570710
#> psi  0.1059996  0.5206229  0.1153453  0.5570710 23.0690477
```
