# Conditional means and covariances

Computes the means and covariance matrix of outcome variables
conditioned on observed values of predictor variables, assuming
multivariate normality. Variables in `cov_matrix` that are not named in
`x` are treated as outcomes. Predictors in `x` with missing values
(`NA`) are treated as unobserved and become outcomes.

## Usage

``` r
conditional_covariance(x, cov_matrix, mu = 0, sigma = deprecated())
```

## Arguments

- x:

  named numeric vector of predictor scores

- cov_matrix:

  named covariance matrix of predictor and outcome variables

- mu:

  a single numeric mean for all variables or a named vector of means of
  predictor and outcome variables

- sigma:

  **\[deprecated\]** Use `cov_matrix` instead.

## Value

A list of class `conditional_covariance` (it prints as a short summary;
use `$` or [`unclass()`](https://rdrr.io/r/base/class.html) to get the
elements) with the conditional means and covariance matrix:

- `mu_conditional` - The means of the outcome variables conditioned on
  the values of the predictors in `x`.

- `cov_conditional` - The covariance matrix of the outcome variables
  conditioned on the values of the predictors in `x`.

- `descriptives_conditional` - A data frame of means and standard
  deviations of the outcome variables conditioned on the values of the
  predictors in `x`.

- `x` - The predictor scores from the `x` argument

- `cov_matrix` - The unconditional covariance matrix from the
  `cov_matrix` argument

- `mu` - A named vector of unconditional means

- `beta` - Regression coefficients for finding `mu_conditional`

## Examples

``` r
# Named vector of predictor scores
x <- c(A = 1)

# Named vector of unconditional means
mu <- c(A = 0, B = 0, C = 0)

# Unconditional covariance matrix with row and column names
cov_matrix <- matrix(
  c(
    1, .5, .5,
    .5, 1, .5,
    .5, .5, 1
  ),
  nrow = 3,
  ncol = 3,
  dimnames = list(
    names(mu),
    names(mu)
  )
)

# Conditional means and covariance matrix
conditional_covariance(x = x, cov_matrix = cov_matrix, mu = mu)
#> Conditional distribution given A = 1
#> 
#> Conditional means and standard deviations:
#>  construct mu_conditional sigma_conditional
#>          B            0.5             0.866
#>          C            0.5             0.866
#> 
#> Conditional covariance matrix:
#>      B    C
#> B 0.75 0.25
#> C 0.25 0.75
```
