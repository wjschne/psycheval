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
  Sigma <- matrix(0.6, nrow = 6, ncol = 6, dimnames = list(v_names, v_names))
  diag(Sigma) <- 1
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
  expect_equal(composite_covariance(Sigma, w), expected)
  expect_equal(
    composite_covariance(Sigma, w, correlation = TRUE)["A", "B"],
    5.4 / 6.6
  )
})
