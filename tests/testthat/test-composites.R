test_that("composite_score", {
  x <- c(1, 1)
  R <- diag(2)
  # two uncorrelated z = 1 scores: sum 2, SD of sum sqrt(2), composite z = sqrt(2)
  composite <- composite_score(
    x = x, R = R, mu_x = 0, sigma_x = 1,
    mu_composite = 0, sigma_composite = 1
  )
  expect_equal(composite, sqrt(2))
  # weights whose squares sum to 1, so the composite is the weighted sum
  composite2 <- composite_score(
    x = x, R = R, mu_x = 0, sigma_x = 1,
    mu_composite = 0, sigma_composite = 1,
    w = c(sqrt(3) / 2, .5)
  )
  expect_equal(composite2, sqrt(3) / 2 + .5)
  expect_error(composite_score(x, c(1, 0, 0, 1)), "R must be a square matrix")
  expect_error(composite_score(x, R, sigma_x = c(1, 1, 1)), "x and sigma_x")
})

test_that("composite_covariance", {
  v_names <- c(paste0("A_", 1:3), paste0("B_", 1:3))
  cov_matrix <- matrix(0.6, nrow = 6, ncol = 6, dimnames = list(v_names, v_names))
  diag(cov_matrix) <- 1
  w <- matrix(0, nrow = 6, ncol = 2, dimnames = list(v_names, c("A", "B")))
  w[1:3, "A"] <- 1
  w[4:6, "B"] <- 1
  # variance of a sum of 3: 3 variances + 6 covariances = 3 + 6 * .6 = 6.6
  # covariance of the two sums: 9 cross covariances = 9 * .6 = 5.4
  expected <- matrix(
    c(6.6, 5.4, 5.4, 6.6),
    nrow = 2,
    dimnames = list(c("A", "B"), c("A", "B"))
  )
  expect_equal(composite_covariance(cov_matrix, w), expected)
  expect_equal(
    composite_covariance(cov_matrix, w, correlation = TRUE)["A", "B"],
    5.4 / 6.6
  )
})

test_that("composite_covariance still accepts Sigma with a warning (ARG-9)", {
  cov_matrix <- diag(2)
  w <- matrix(1, 2, 1)
  lifecycle::expect_deprecated(old <- composite_covariance(Sigma = cov_matrix, w = w))
  expect_equal(old, composite_covariance(cov_matrix, w))
})

test_that("composite functions check their inputs (ARG-7, TEST-4)", {
  R <- matrix(c(1, .6, .6, 1), nrow = 2)
  expect_error(composite_score(c(12, 14), R, sigma_x = 0), "sigma_x must be positive.", fixed = TRUE)
  expect_error(composite_score(c(12, 14), R, sigma_composite = -15), "sigma_composite must be positive.", fixed = TRUE)
  expect_error(composite_covariance(c(1, 2), w = c(1, 1)), "cov_matrix must be a square matrix.", fixed = TRUE)
  expect_error(composite_covariance(R, w = c(1, 1, 1)), "w must have one weight for each row of cov_matrix.", fixed = TRUE)
})
