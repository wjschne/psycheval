# Convert W scores to logits

Convert W scores to logits

## Usage

``` r
w2logit(w, refw = 500)
```

## Arguments

- w:

  numeric vector of W scores

- refw:

  numeric vector of reference W scores

## Value

A numeric vector of logits, one for each value of `w`. Positive values
mean that `w` is above `refw`.

## Examples

``` r
w2logit(540)
#> [1] 4.394449
```
