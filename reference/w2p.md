# Convert W scores to probabilities

Computes the probability that a person with ability `w` correctly
answers an item with difficulty `refw` under the Rasch model scaled in W
units (a 20-point W difference corresponds to odds of 9 to 1).

## Usage

``` r
w2p(w = 500, refw = 500)
```

## Arguments

- w:

  person ability in W-score units

- refw:

  item difficulty in W-score units

## Value

numeric vector of probabilities

## Examples

``` r
w2p(w = 520, refw = 500)
#> [1] 0.9
```
