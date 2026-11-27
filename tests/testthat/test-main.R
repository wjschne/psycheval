library(psycheval)
library(testthat)

test_that("x2standard", {
  expect_equal(c(x2standard(x = 1, mu_x = 0, sigma_x = 1)), 115)
})

test_that("conditional_covariance", {
  v_names <- c("x1", "x2", "y1", "y2")
  s <- diag(4)
  dimnames(s) <- list(v_names, v_names)
  x <- c(x1 = 1, x2 = 2)
  s_nocolnames <- `colnames<-`(s, NULL)
  s_norownames <- `rownames<-`(s, NULL)
  x_nonames <- `names<-`(x, NULL)
  x_all <- c(x1 = 1, x2 = 2, y1 = 0, y2 = 3)
  x_wrongvariable <- c(x, d1 = 8)
  s_not_square <- rbind(s, s)
  s_not_symmetric <- s
  s_not_symmetric[1, 2] <- .5

  s_singular <- s
  s_singular[1, 2] <- 1
  s_singular[2, 1] <- 1

  expect_error(conditional_covariance(x, c(1, 2)), "sigma must be a matrix.")
  expect_error(conditional_covariance(x_nonames, s), "x must be a named vector.")
  expect_error(conditional_covariance(x, s_nocolnames), "sigma must have column names.")
  expect_error(conditional_covariance(x, s_norownames), "sigma must have row names.")
  expect_error(conditional_covariance(x, s_not_square), "sigma must be a symmetric square matrix.")
  expect_error(conditional_covariance(x, s_not_symmetric), "sigma must be a symmetric square matrix.")

  expect_error(conditional_covariance(x_all, s), "There are no variables in sigma that are not in x.")
  expect_error(conditional_covariance(x_wrongvariable, s), "The following variables in x are not in sigma: d1")
  expect_error(conditional_covariance(x, s, mu = c(1, 2)), "mu and the columns of sigma are of different length.")
  expect_error(conditional_covariance(x, s, mu = c(x1 = 1, x3 = 2)), "The names in mu and the column names of sigma are not the same.")
  expect_error(conditional_covariance(x, s_singular), "The covariance matrix of the predictor variables is not positive definite.")
})

test_that("composite score", {
  x <- c(1, 1)
  R <- diag(2)
  composite <- composite_score(
    x = x, R = R, mu_x = 0, sigma_x = 1,
    mu_composite = 0, sigma_composite = 1
  )
  expect_equal(composite, sqrt(2))
  composite2 <- composite_score(
    x = x, R = R, mu_x = 0, sigma_x = 1,
    mu_composite = 0, sigma_composite = 1,
    w = c(sqrt(3) / 2, .5)
  )
  expect_equal(composite2, sqrt(3) / 2 + .5)
  expect_error(composite_score(x, c(1, 0, 0, 1)), "R must be a square matrix")
  expect_error(composite_score(x, R, sigma_x = c(1, 1, 1)), "x and sigma_x")
})

test_that("p_true_score_less_than_threshold", {
  expect_error(p_true_score_less_than_threshold(0, 1, 0), regexp = "rxx must be between 0 and 1, exclusively.")
  expect_length(p_true_score_less_than_threshold(c(1, 0), 1, .9, mu = 0, sigma = 1), 2)
})


test_that("conditional_covariance handles missing predictors", {
  s <- matrix(.5, 3, 3, dimnames = list(c("A", "B", "C"), c("A", "B", "C")))
  diag(s) <- 1
  expected <- conditional_covariance(c(A = 1), s)
  observed <- conditional_covariance(c(B = NA, A = 1), s)
  expect_equal(observed$mu_conditional, expected$mu_conditional)
  expect_equal(observed$sigma_conditional, expected$sigma_conditional)
  one_y <- conditional_covariance(c(A = 1, B = 1), s)
  expect_equal(dimnames(one_y$sigma_conditional), list("C", "C"))
})

test_that("rpi prints and formats correctly", {
  expect_equal(c(unclass(rpi(500, 500, criterion = .9))), .9)
  expect_output(print(rpi(540, 500)), "0.998")
  expect_output(
    print(rpi(500, 500, interpretation = TRUE)),
    "has a 0.90 probability of answering an item correctly, this person has a 0.90"
  )
  expect_length(rpi(c(540, 520), 500, criterion = c(.9, .8)), 2)
})

test_that("difference_score prevalence is centered on expected difference", {
  ds <- difference_score(110, 100, mu_x = 110, mu_y = 100)
  expect_equal(ds$d_prevalence, 1)
})

test_that("standard_score validates and computes properties", {
  x <- standard_score(115, rxx = .91)
  expect_equal(x@estimated_true_score, 113.65)
  expect_equal(x@standard_error_of_estimation, 15 * sqrt(.91 * .09))
  expect_equal(standard_score(100)@percentile, ".5")
  expect_error(standard_score(100, rxx = 2), "rxx")
  expect_output(print(x), "115")
})

test_that("x2standard keeps reliability of standard_score input", {
  y <- x2standard(standard_score(12, mu = 10, sigma = 3, rxx = .7))
  expect_equal(y@rxx, .7)
  expect_equal(c(y), 110)
})
