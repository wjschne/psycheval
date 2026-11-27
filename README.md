
<!-- README.md is generated from README.Rmd. Please edit that file -->

# psycheval

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

The psycheval package is a set of functions that can be useful in
psychological evaluations. It accompanies the [*Individual
Psychometrics*](https://individual-psychometrics.rbind.io/) online
textbook.

## Installation

You can install the development version of psycheval like so:

``` r
install.packages("psycheval", repos = c('https://wjschne.r-universe.dev', 'https://cloud.r-project.org'))
```

# Standard Scores

Standard scores have a known mean and a known standard deviation. By
default standard scores have a mean of 100 and a standard deviation of
15, but other metrics are possible

| Metric         | Mean | SD  |
|:---------------|:----:|:---:|
| *z*-score      |  0   |  1  |
| Stanine        |  5   |  2  |
| Sten           | 5.5  |  2  |
| Scaled Score   |  10  |  3  |
| T-Score        |  50  | 10  |
| Standard Score | 100  | 15  |

# Convert a variable to standard scores

Suppose you have a scaled score of 13 (*μ* = 10, *σ* = 3) that you want
to convert to a standard score (*μ* = 100, *σ* = 15).

``` r
library(psycheval)
x2standard(13, mu_x = 10, sigma_x = 3)
#> [1] 115
```

To convert a scaled score (*μ* = 10, *σ* = 3) to a z-score (*μ* = 0, *σ*
= 1):

``` r
x2standard(13,
  mu_x = 10, sigma_x = 3,
  mu_new = 0, sigma_new = 1
)
#> [1] 1
```

To convert a scaled score (*μ* = 10, *σ* = 3) to a T-score (*μ* = 50,
*σ* = 10):

``` r
x2standard(13,
  mu_x = 10, sigma_x = 3,
  mu_new = 50, sigma_new = 10
)
#> [1] 60
```

# Covariance of weighted sums

Let’s create a covariance matrix of 5 variables that all correlate at
.60.

``` r
# Create covariance matrix
Sigma <- matrix(0.6, nrow = 5, ncol = 5)
diag(Sigma) <- 1
Sigma
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]  1.0  0.6  0.6  0.6  0.6
#> [2,]  0.6  1.0  0.6  0.6  0.6
#> [3,]  0.6  0.6  1.0  0.6  0.6
#> [4,]  0.6  0.6  0.6  1.0  0.6
#> [5,]  0.6  0.6  0.6  0.6  1.0
```

Suppose we want to create a sum of the first 2 variables and a sum of
the remaining three variables. What would the covariance matrix of the
summary variables be?

First we create a weight matrix `w` with 5 rows and 2 columns consisting
entirely of zeros. The first column represents the weight for the first
variable. We put ones in the first two rows of the first column and ones
in rows 3–5 in the second column.

``` r
# Create weight matrix
w <- matrix(0, nrow = 5, ncol = 2)
w[1:2, 1] <- 1
w[3:5, 2] <- 1
w
#>      [,1] [,2]
#> [1,]    1    0
#> [2,]    1    0
#> [3,]    0    1
#> [4,]    0    1
#> [5,]    0    1
```

# Composite covariance

The covariance matrix of the sums is:

``` r
# covariance matrix of weighted sums
composite_covariance(Sigma, w)
#>      [,1] [,2]
#> [1,]  3.2  3.6
#> [2,]  3.6  6.6
```

To include the original variables in the covariance matrix, append an
identity matrix to `w`:

``` r
# A 5 by 5 idendity matrix
I <- diag(5)
I
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]    1    0    0    0    0
#> [2,]    0    1    0    0    0
#> [3,]    0    0    1    0    0
#> [4,]    0    0    0    1    0
#> [5,]    0    0    0    0    1

# Prepend the identity matrix to the w matrix
w_expanded <- cbind(diag(5), w)
w_expanded
#>      [,1] [,2] [,3] [,4] [,5] [,6] [,7]
#> [1,]    1    0    0    0    0    1    0
#> [2,]    0    1    0    0    0    1    0
#> [3,]    0    0    1    0    0    0    1
#> [4,]    0    0    0    1    0    0    1
#> [5,]    0    0    0    0    1    0    1

# Covariance matrix of original variables and the summary variables
BigSigma <- composite_covariance(Sigma, w_expanded)
BigSigma
#>      [,1] [,2] [,3] [,4] [,5] [,6] [,7]
#> [1,]  1.0  0.6  0.6  0.6  0.6  1.6  1.8
#> [2,]  0.6  1.0  0.6  0.6  0.6  1.6  1.8
#> [3,]  0.6  0.6  1.0  0.6  0.6  1.2  2.2
#> [4,]  0.6  0.6  0.6  1.0  0.6  1.2  2.2
#> [5,]  0.6  0.6  0.6  0.6  1.0  1.2  2.2
#> [6,]  1.6  1.6  1.2  1.2  1.2  3.2  3.6
#> [7,]  1.8  1.8  2.2  2.2  2.2  3.6  6.6

# Convert to correlations with the cov2cor function
composite_covariance(Sigma, w_expanded, correlation = T)
#>        [,1]   [,2]   [,3]   [,4]   [,5]   [,6]   [,7]
#> [1,] 1.0000 0.6000 0.6000 0.6000 0.6000 0.8944 0.7006
#> [2,] 0.6000 1.0000 0.6000 0.6000 0.6000 0.8944 0.7006
#> [3,] 0.6000 0.6000 1.0000 0.6000 0.6000 0.6708 0.8563
#> [4,] 0.6000 0.6000 0.6000 1.0000 0.6000 0.6708 0.8563
#> [5,] 0.6000 0.6000 0.6000 0.6000 1.0000 0.6708 0.8563
#> [6,] 0.8944 0.8944 0.6708 0.6708 0.6708 1.0000 0.7833
#> [7,] 0.7006 0.7006 0.8563 0.8563 0.8563 0.7833 1.0000
```

# Compute a composite score

Suppose we have two subtest scores *A* = 12 and *B* = 14. Both scores
are on the scaled score metric (*μ* = 10, *σ* = 3). We want to create a
composite score on the standard score metric (*μ* = 100, *σ* = 15).

The subtests *A* and *B* correlated at *ρ* = .6.

``` r
# Subtest scores
x <- c(12, 14)

# Subtest correlation
rho <- 0.6

# Subtest correlation matrix
R <- matrix(c(1, rho, rho, 1), ncol = 2)

# Compute composite score
composite_score(
  x = x,
  R = R,
  mu_x = 10,
  sigma_x = 3,
  mu_composite = 100,
  sigma_composite = 15
)
#> [1] 116.8
```

# Compute a multivariate confidence interval conditioned on a set of observed scores

In classical test theory, confidence intervals are computed from an
observed score and a classical test theory reliability coefficient. The
confidence interval based on the standard error of estimation is
equivalent to a Bayesian credible interval. This idea can be extended
such that the confidence intervals are computed from a set of correlated
observed scores. Thus, a score

``` r
library(readr)
library(ggplot2)
library(dplyr)
#> 
#> Attaching package: 'dplyr'
#> The following objects are masked from 'package:stats':
#> 
#>     filter, lag
#> The following objects are masked from 'package:base':
#> 
#>     intersect, setdiff, setequal, union

# Observed scores
x_wisc <- c(
  VCI = 130,
  VSI = 120,
  FRI = 123,
  WMI = 116,
  PSI = 85
)

# Reliability coefficients
rxx_wisc <- c(
  VCI = .92,
  VSI = .92,
  FRI = .93,
  WMI = .92,
  PSI = .88
)

# Correlation matrix
R_wisc <- ("
  index VCI     VSI     FRI     WMI     PSI
  VCI   1.00    0.59    0.59    0.53    0.30
  VSI   0.59    1.00    0.62    0.50    0.36
  FRI   0.59    0.62    1.00    0.53    0.31
  WMI   0.53    0.50    0.53    1.00    0.36
  PSI   0.30    0.36    0.31    0.36    1.00") |>
  read_tsv(col_types = cols(
    .default = col_double(),
    index = col_character()
  )) |>
  tibble::column_to_rownames("index") |>
  as.matrix()
#> Warning: The `file` argument of `read_tsv()` should use `I()` for literal data as of
#> readr 2.2.0.
#>   
#>   # Bad (for example):
#>   read_csv("x,y\n1,2")
#>   
#>   # Good:
#>   read_csv(I("x,y\n1,2"))
#> This warning is displayed once per session.
#> Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
#> generated.
R_wisc
#>      VCI  VSI  FRI  WMI  PSI
#> VCI 1.00 0.59 0.59 0.53 0.30
#> VSI 0.59 1.00 0.62 0.50 0.36
#> FRI 0.59 0.62 1.00 0.53 0.31
#> WMI 0.53 0.50 0.53 1.00 0.36
#> PSI 0.30 0.36 0.31 0.36 1.00

d_ci <- multivariate_ci(
  x = x_wisc,
  r_xx = rxx_wisc,
  mu = rep(100, 5),
  sigma = R_wisc * 225
)

d_ci
#>     variable   x r_xx mu_univariate see_univariate mu_multivariate
#> VCI      VCI 130 0.92         127.6          4.069           127.8
#> VSI      VSI 120 0.92         118.4          4.069           119.5
#> FRI      FRI 123 0.93         121.4          3.827           122.3
#> WMI      WMI 116 0.92         114.7          4.069           115.7
#> PSI      PSI  85 0.88          86.8          4.874            88.6
#>     see_multivariate upper_univariate lower_univariate upper_multivariate
#> VCI            3.912           135.58           119.62             135.50
#> VSI            3.897           126.38           110.42             127.11
#> FRI            3.685           128.89           113.89             129.50
#> WMI            3.954           122.70           106.74             123.45
#> PSI            4.803            96.35            77.25              98.02
#>     lower_multivariate
#> VCI             120.17
#> VSI             111.83
#> FRI             115.06
#> WMI             107.95
#> PSI              79.19
```

Compare the multivariate CI to the univariate CI:

<div class="figure">

<img src="man/figures/README-fig-multivariateci-1.png" alt="Comparing Univariate and Multivariate Confidence Intervals" width="100%" />
<p class="caption">

Multivariate Confidence Intervals
</p>

</div>

# Relative Proficiency Index

When a typical same-age peer with an ability of W = 500 has a .90
probability of answering a question correctly, what is the probability
that a person with ability of W = 520 will answer the question
correctly?

``` r
rpi(x = 520, mu = 500)
#> [1] 0.9878
#> attr(,"class")
#> [1] "rpi"     "numeric"
#> attr(,"criterion")
#> [1] 0.9
#> attr(,"reverse")
#> [1] FALSE
#> attr(,"interpretation")
#> [1] FALSE
#> attr(,"scale")
#> [1] 9.102
```

Flipping the previous question, when a person with ability of W = 520
has a .90 probability of answering a question correctly, what is the
probability that a typical same-age peer with an ability of W = 500 will
answer the question correctly?

``` r
rpi(x = 520, mu = 500, reverse = TRUE)
#> [1] 0.5
#> attr(,"class")
#> [1] "rpi"     "numeric"
#> attr(,"criterion")
#> [1] 0.9
#> attr(,"reverse")
#> [1] TRUE
#> attr(,"interpretation")
#> [1] FALSE
#> attr(,"scale")
#> [1] 9.102
```

Criteria other than .9 proficiency are also possible. For example, when
a typical same-age peer with an ability of W = 500 has a .25 probability
of answering a question correctly, what is the probability that a person
with ability of W = 520 will answer the question correctly?

``` r
rpi(x = 520, mu = 500, criterion = .25)
#> [1] 0.75
#> attr(,"class")
#> [1] "rpi"     "numeric"
#> attr(,"criterion")
#> [1] 0.25
#> attr(,"reverse")
#> [1] FALSE
#> attr(,"interpretation")
#> [1] FALSE
#> attr(,"scale")
#> [1] 9.102
```
