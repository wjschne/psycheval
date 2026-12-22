# Convert logits to W scores

Convert logits to W scores

## Usage

``` r
logit2w(logit, refw = 500)
```

## Arguments

- logit:

  numeric vector of logits

- refw:

  numeric vector of reference W scores

## Value

A numeric vector of W scores, one for each value of `logit`. A logit of
0 corresponds to a W score of `refw`.

## Examples

``` r
logit2w(2)
#> [1] 518.2048
```
