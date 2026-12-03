test_that("conditional_covariance checks its inputs", {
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

test_that("multivariate_ci equals the univariate CI for uncorrelated scores", {
  x <- c(a = 130, b = 85)
  r_xx <- c(a = .9, b = .8)
  sigma <- diag(c(15, 15)^2)
  dimnames(sigma) <- list(names(x), names(x))
  d <- multivariate_ci(x, r_xx = r_xx, mu = c(100, 100), sigma = sigma)
  # estimated true score: rxx * (x - mu) + mu
  expect_equal(d$mu_univariate, c(127, 88), ignore_attr = TRUE)
  # SEE = sigma * sqrt(rxx * (1 - rxx)): 15 * .3 = 4.5 and 15 * .4 = 6
  expect_equal(d$see_univariate, c(4.5, 6), ignore_attr = TRUE)
  expect_equal(d$mu_multivariate, d$mu_univariate, ignore_attr = TRUE)
  expect_equal(d$see_multivariate, d$see_univariate, ignore_attr = TRUE)
  expect_equal(
    d$upper_univariate,
    c(127, 88) + stats::qnorm(.975) * c(4.5, 6),
    ignore_attr = TRUE
  )
  expect_equal(d$variable, c("a", "b"))
})

test_that("multivariate_ci matches a hand calculation for correlated scores", {
  # Two scores with SD 1, r = .5, reliability .8, both observed at z = 1.
  # Sigma_T = [.8 .5; .5 .8]; Sigma_T %*% solve(Sigma) = [.55 .1; .1 .55] / .75
  # Conditional mean = (.55 + .1) / .75 = 13 / 15
  # Conditional covariance = Sigma_T - [.49 .355; .355 .49] / .75
  #   = [11/75 2/75; 2/75 11/75]
  sigma <- matrix(c(1, .5, .5, 1), 2, dimnames = list(c("a", "b"), c("a", "b")))
  d <- multivariate_ci(
    x = c(a = 1, b = 1),
    r_xx = c(.8, .8),
    mu = c(0, 0),
    sigma = sigma
  )
  expect_equal(d$mu_multivariate, c(13 / 15, 13 / 15), ignore_attr = TRUE)
  expect_equal(d$see_multivariate, sqrt(c(11 / 75, 11 / 75)), ignore_attr = TRUE)
  expect_equal(
    attr(d, "conditional_covariance"),
    matrix(c(11, 2, 2, 11) / 75, 2),
    ignore_attr = TRUE
  )
})
