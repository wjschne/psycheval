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

  expect_error(conditional_covariance(x, c(1, 2)), "cov_matrix must be a matrix.")
  expect_error(conditional_covariance(x_nonames, s), "x must be a named vector.")
  expect_error(conditional_covariance(x, s_nocolnames), "cov_matrix must have column names.")
  expect_error(conditional_covariance(x, s_norownames), "cov_matrix must have row names.")
  expect_error(conditional_covariance(x, s_not_square), "cov_matrix must be a symmetric square matrix.")
  expect_error(conditional_covariance(x, s_not_symmetric), "cov_matrix must be a symmetric square matrix.")

  expect_error(conditional_covariance(x_all, s), "There are no variables in cov_matrix that are not in x.")
  expect_error(
    conditional_covariance(x_wrongvariable, s),
    "The following variables in x are not in cov_matrix: d1.",
    fixed = TRUE
  )
  expect_error(conditional_covariance(x, s, mu = c(1, 2)), "mu and the columns of cov_matrix are of different length.")
  expect_error(conditional_covariance(x, s, mu = c(x1 = 1, x3 = 2)), "The names in mu and the column names of cov_matrix are not the same.")
  expect_error(conditional_covariance(x, s_singular), "The covariance matrix of the predictor variables is not positive definite.")
})

test_that("conditional_covariance handles missing predictors", {
  s <- matrix(.5, 3, 3, dimnames = list(c("A", "B", "C"), c("A", "B", "C")))
  diag(s) <- 1
  expected <- conditional_covariance(c(A = 1), s)
  observed <- conditional_covariance(c(B = NA, A = 1), s)
  expect_equal(observed$mu_conditional, expected$mu_conditional)
  expect_equal(observed$cov_conditional, expected$cov_conditional)
  one_y <- conditional_covariance(c(A = 1, B = 1), s)
  expect_equal(dimnames(one_y$cov_conditional), list("C", "C"))
})

test_that("multivariate_ci equals the univariate CI for uncorrelated scores", {
  x <- c(a = 130, b = 85)
  rxx <- c(a = .9, b = .8)
  cov_matrix <- diag(c(15, 15)^2)
  dimnames(cov_matrix) <- list(names(x), names(x))
  d <- multivariate_ci(x, rxx = rxx, mu = c(100, 100), cov_matrix = cov_matrix)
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
  cov_matrix <- matrix(c(1, .5, .5, 1), 2, dimnames = list(c("a", "b"), c("a", "b")))
  d <- multivariate_ci(
    x = c(a = 1, b = 1),
    rxx = c(.8, .8),
    mu = c(0, 0),
    cov_matrix = cov_matrix
  )
  expect_equal(d$mu_multivariate, c(13 / 15, 13 / 15), ignore_attr = TRUE)
  expect_equal(d$see_multivariate, sqrt(c(11 / 75, 11 / 75)), ignore_attr = TRUE)
  expect_equal(
    attr(d, "conditional_covariance"),
    matrix(c(11, 2, 2, 11) / 75, 2),
    ignore_attr = TRUE
  )
})

test_that("deprecated arguments still work with a warning (ARG-9)", {
  cov_matrix <- matrix(c(1, .5, .5, 1), 2, dimnames = list(c("a", "b"), c("a", "b")))
  x <- c(a = 1, b = 1)
  rxx <- c(.8, .8)
  expected <- multivariate_ci(x, rxx, mu = c(0, 0), cov_matrix = cov_matrix, ci_level = .9)
  lifecycle::expect_deprecated(
    old <- multivariate_ci(x, r_xx = rxx, mu = c(0, 0), cov_matrix = cov_matrix, ci_level = .9)
  )
  expect_equal(old, expected)
  lifecycle::expect_deprecated(
    old <- multivariate_ci(x, rxx, mu = c(0, 0), sigma = cov_matrix, ci_level = .9)
  )
  expect_equal(old, expected)
  lifecycle::expect_deprecated(
    old <- multivariate_ci(x, rxx, mu = c(0, 0), cov_matrix = cov_matrix, ci = .9)
  )
  expect_equal(old, expected)
  lifecycle::expect_deprecated(
    old_cc <- conditional_covariance(c(a = 1), sigma = cov_matrix)
  )
  expect_equal(old_cc, conditional_covariance(c(a = 1), cov_matrix))
})

test_that("conditional_covariance results print as a summary (RET-3)", {
  mu <- c(A = 0, B = 0, C = 0)
  s <- matrix(.5, 3, 3, dimnames = list(names(mu), names(mu)))
  diag(s) <- 1
  cc <- conditional_covariance(c(A = 1), s, mu)
  expect_s3_class(cc, "conditional_covariance")
  expect_type(cc, "list")
  out <- format(cc)
  expect_equal(out[1], "Conditional distribution given A = 1")
  expect_true("Conditional covariance matrix:" %in% out)
  # Conditional SD = sqrt(1 - .5^2) = .866
  expect_output(v <- withVisible(print(cc)), "0.866", fixed = TRUE)
  expect_false(v$visible)
})

test_that("multivariate_ci checks its inputs (ARG-7, TEST-4)", {
  x <- c(a = 110, b = 90)
  cov_matrix <- matrix(c(225, 0, 0, 225), 2, dimnames = list(names(x), names(x)))
  ok <- \(...) multivariate_ci(x, mu = c(100, 100), cov_matrix = cov_matrix, ...)
  expect_error(ok(rxx = c(90, 80)), "rxx must be between 0 and 1, exclusive.", fixed = TRUE)
  expect_error(ok(rxx = .9, ci_level = 95), "ci_level must be between 0 and 1, exclusive.", fixed = TRUE)
  expect_error(ok(rxx = c(.9, .8, .7)), "rxx must be a single value or have one value for each element of x.", fixed = TRUE)
  expect_error(
    multivariate_ci(x, rxx = .9, mu = 100, cov_matrix = matrix(225)),
    "cov_matrix must be a square matrix with one row for each element of x.",
    fixed = TRUE
  )
})
