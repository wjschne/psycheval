test_that("p_true_score_less_than_threshold", {
  expect_error(
    p_true_score_less_than_threshold(0, 1, 0),
    "rxx must be between 0 and 1, exclusive.",
    fixed = TRUE
  )
  expect_length(
    p_true_score_less_than_threshold(c(1, 0), 1, .9, mu = 0, sigma = 1),
    2
  )
  # observed score at the mean: the estimated true score is the mean
  expect_equal(p_true_score_less_than_threshold(100, 100, .9), .5)
  # estimated true score = .95 * (65 - 100) + 100 = 66.75
  # SEE = 15 * sqrt(.95 * .05)
  expect_equal(
    p_true_score_less_than_threshold(65, 70, .95),
    stats::pnorm((70 - 66.75) / (15 * sqrt(.95 * .05)))
  )
})

test_that("p_true_score_less_than_threshold checks sigma (ARG-7, TEST-4)", {
  expect_error(p_true_score_less_than_threshold(100, 70, .9, sigma = 0), "sigma must be positive.", fixed = TRUE)
})
