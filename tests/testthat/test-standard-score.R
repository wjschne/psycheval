test_that("x2standard rescales scores", {
  # z = 1 on a mean-100, SD-15 metric is 115
  expect_equal(c(x2standard(x = 1, mu_x = 0, sigma_x = 1)), 115)
  # scaled score 13 (mean 10, SD 3) is z = 1, so T = 60
  expect_equal(
    c(x2standard(13, mu_x = 10, sigma_x = 3, mu_new = 50, sigma_new = 10)),
    60
  )
})

test_that("x2standard keeps reliability of standard_score input", {
  y <- x2standard(standard_score(12, mu = 10, sigma = 3, rxx = .7))
  expect_equal(y@rxx, .7)
  expect_equal(c(y), 110)
})

test_that("standard_score validates and computes properties", {
  x <- standard_score(115, rxx = .91)
  # estimated true score = .91 * (115 - 100) + 100
  expect_equal(x@estimated_true_score, 113.65)
  # SEE = sigma * sqrt(rxx * (1 - rxx))
  expect_equal(x@standard_error_of_estimation, 15 * sqrt(.91 * .09))
  expect_equal(standard_score(100)@percentile, ".5")
  expect_error(standard_score(100, rxx = 2), "rxx")
  expect_output(print(x), "115")
})

test_that("x2standard defaults to a reliability of .90", {
  y <- x2standard(13, mu_x = 10, sigma_x = 3)
  expect_equal(y@rxx, .90)
  # estimated true score = .90 * (115 - 100) + 100
  expect_equal(y@estimated_true_score, 113.5)
})

test_that("x2standard formats the CI with accuracy", {
  # z-scores default to two decimals, other metrics to whole numbers
  expect_equal(x2standard(1, mu_x = 0, sigma_x = 1, sigma_new = 1, mu_new = 0)@accuracy, .01)
  expect_equal(x2standard(13, mu_x = 10, sigma_x = 3)@accuracy, 1)
  y <- x2standard(13, mu_x = 10, sigma_x = 3, accuracy = .1)
  expect_equal(y@accuracy, .1)
  expect_match(y@ci, "^[0-9]+\\.[0-9]–[0-9]+\\.[0-9]$")
})

test_that("x2standard still accepts digits with a warning (ARG-9)", {
  lifecycle::expect_deprecated(
    old <- x2standard(13, mu_x = 10, sigma_x = 3, digits = 1)
  )
  expect_equal(old, x2standard(13, mu_x = 10, sigma_x = 3, accuracy = .1))
})

test_that("x2standard checks its inputs (ARG-7, TEST-4)", {
  expect_error(x2standard(13, mu_x = 10, sigma_x = -3), "sigma_x must be positive.", fixed = TRUE)
  expect_error(x2standard(13, mu_x = 10, sigma_x = 3, sigma_new = 0), "sigma_new must be positive.", fixed = TRUE)
  expect_error(x2standard(13, mu_x = 10, sigma_x = 3, rxx = 95), "rxx must be between 0 and 1, inclusive.", fixed = TRUE)
  expect_error(x2standard(13, mu_x = 10, sigma_x = 3, ci_level = 95), "ci_level must be between 0 and 1, exclusive.", fixed = TRUE)
  # A reliability of 1 is allowed, as in standard_score()
  expect_equal(x2standard(13, mu_x = 10, sigma_x = 3, rxx = 1)@rxx, 1)
})
