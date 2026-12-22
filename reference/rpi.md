# Convert ability (in W scores by default) to relative proficiency index

Convert ability (in W scores by default) to relative proficiency index

## Usage

``` r
rpi(
  w,
  refw = 500,
  scale = 20/log(9),
  criterion = 0.9,
  reverse = FALSE,
  interpretation = FALSE,
  x = deprecated(),
  mu = deprecated()
)
```

## Arguments

- w:

  numeric vector of ability scores (W scores unless `scale` is changed)

- refw:

  numeric vector of ability scores of the reference group

- scale:

  numeric vector of scaling factors (the number of ability units per
  logit). The default value (`20 / log(9)`) assumes that `w` and `refw`
  are W scores.

- criterion:

  numeric proficiency criterion (between 0 and 1, exclusive)

- reverse:

  logical. If `TRUE`, the criterion refers to the proficiency of the
  person instead of the proficiency of the peer group. In other words,
  the roles of `w` and `refw` are reversed.

- interpretation:

  If `TRUE`, the print method provides an interpretation of the relative
  proficiency.

- x, mu:

  **\[deprecated\]** Use `w` and `refw` instead.

## Value

A numeric vector of probabilities with class `rpi` and attributes
`criterion`, `reverse`, `interpretation`, and `scale`

## Examples

``` r
# What is the probability a person with a W score of 540 can pass
# an item that a person with a 500 W score can pass with a
# probability of .90?
rpi(w = 540, refw = 500, criterion = .9)
#> [1] 0.9986301
# Same as above but with an interpretive statement
rpi(w = 540, refw = 500, criterion = .9, interpretation = TRUE)
#> When a same-age peer of average ability has a 0.90 probability of answering an item correctly, this person has a 1.00 probability of answering it correctly.
# When a person with a W score of 540 has a .9 probability of
# passing an item, what is the probability that a person with a W
# score of 500 will pass it?
rpi(w = 540, refw = 500, criterion = .9, reverse = TRUE, interpretation = TRUE)
#> When this person has a 0.90 probability of answering an item correctly, a same-age peer of average ability has a 0.10 probability of answering it correctly.
```
