# Package index

## Standard scores

Rescale observed scores and compute their true-score properties.

- [`standard_score()`](https://wjschne.github.io/psycheval/reference/standard_score.md)
  : Create standard scores
- [`x2standard()`](https://wjschne.github.io/psycheval/reference/x2standard.md)
  : Convert x to a standard score
- [`p_true_score_less_than_threshold()`](https://wjschne.github.io/psycheval/reference/p_true_score_less_than_threshold.md)
  : Given an observed score, what is the probability the true score is
  below a threshold?

## Composites

Combine subtest scores into composite scores.

- [`composite_score()`](https://wjschne.github.io/psycheval/reference/composite_score.md)
  : Compute composite score
- [`composite_covariance()`](https://wjschne.github.io/psycheval/reference/composite_covariance.md)
  : Computes covariances of composite scores given a covariance matrix
  and a weight matrix
- [`composite_iq_shiny()`](https://wjschne.github.io/psycheval/reference/composite_iq_shiny.md)
  : Run the Composite IQ shiny app

## Difference scores

Reliability, significance, and prevalence of differences between two
scores.

- [`difference_score()`](https://wjschne.github.io/psycheval/reference/difference_score.md)
  : Difference score statistics

## Conditional distributions

Means, covariances, and confidence intervals conditioned on observed
scores.

- [`conditional_covariance()`](https://wjschne.github.io/psycheval/reference/conditional_covariance.md)
  : Conditional means and covariances
- [`multivariate_ci()`](https://wjschne.github.io/psycheval/reference/multivariate_ci.md)
  : Generate multivariate confidence intervals for a set of scores

## W scores

Convert W scores to probabilities, logits, and relative proficiency
indexes.

- [`w2p()`](https://wjschne.github.io/psycheval/reference/w2p.md) :
  Convert W scores to probabilities
- [`w2logit()`](https://wjschne.github.io/psycheval/reference/w2logit.md)
  : Convert W scores to logits
- [`logit2w()`](https://wjschne.github.io/psycheval/reference/logit2w.md)
  : Convert logits to W scores
- [`rpi()`](https://wjschne.github.io/psycheval/reference/rpi.md) :
  Convert ability (in W scores by default) to relative proficiency index

## Stability

Expected test-retest stability of IQ scores.

- [`estimated_stability()`](https://wjschne.github.io/psycheval/reference/estimated_stability.md)
  : Estimated stability coefficient for IQ

## Package

- [`psycheval`](https://wjschne.github.io/psycheval/reference/psycheval-package.md)
  [`psycheval-package`](https://wjschne.github.io/psycheval/reference/psycheval-package.md)
  : psycheval: Psychometric Tools for Individual Psychological
  Evaluations
