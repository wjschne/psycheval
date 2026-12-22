# Convert W scores to probabilities

Computes the probability that a person with ability `w` correctly
answers an item with difficulty `refw` under the Rasch model scaled in W
units (a 20-point W difference corresponds to odds of 9 to 1).

## Usage

``` r
w2p(w, refw = 500)
```

## Arguments

- w:

  person ability in W-score units (required; until psycheval 0.2.0 it
  defaulted to 500, and omitting it still uses 500 with a deprecation
  warning)

- refw:

  item difficulty in W-score units

## Value

A numeric vector of probabilities (between 0 and 1) that a person with
ability `w` answers an item of difficulty `refw` correctly

## Examples

``` r
w2p(w = 520, refw = 500)
#> [1] 0.9
```
