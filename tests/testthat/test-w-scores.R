test_that("w2p uses odds of 9 to 1 per 20 W units", {
  expect_equal(w2p(500, 500), .5)
  expect_equal(w2p(520, 500), .9)
  expect_equal(w2p(480, 500), .1)
})

test_that("w2p warns when w is omitted and uses 500 (ARG-1)", {
  lifecycle::expect_deprecated(p <- w2p())
  expect_equal(p, .5)
  lifecycle::expect_deprecated(p <- w2p(refw = 480))
  expect_equal(p, .9)
})

test_that("logit2w and w2logit are inverses", {
  expect_equal(logit2w(log(9)), 520)
  expect_equal(w2logit(520), log(9))
  expect_equal(logit2w(0, refw = 450), 450)
  w <- c(430, 500, 547)
  expect_equal(logit2w(w2logit(w, refw = 480), refw = 480), w)
})

test_that("rpi matches hand calculations", {
  expect_equal(as.vector(rpi(500, 500, criterion = .9)), .9)
  # logistic(logit(.9) + log(9)) = 81 / 82
  expect_equal(as.vector(rpi(520, 500)), 81 / 82)
  # logistic(logit(.9) - log(9)) = .5
  expect_equal(as.vector(rpi(520, 500, reverse = TRUE)), .5)
  # logistic(logit(.25) + log(9)) = logistic(log(3)) = .75
  expect_equal(as.vector(rpi(520, 500, criterion = .25)), .75)
  expect_length(rpi(c(540, 520), 500, criterion = c(.9, .8)), 2)
  expect_error(
    rpi(500, criterion = 1),
    "criterion must be between 0 and 1, exclusive.",
    fixed = TRUE
  )
})

test_that("rpi prints and formats correctly", {
  expect_output(print(rpi(540, 500)), "0.998")
  expect_output(
    print(rpi(500, 500, interpretation = TRUE)),
    "has a 0.90 probability of answering an item correctly, this person has a 0.90"
  )
})

test_that("the W scale is defined consistently (ARG-6)", {
  expect_equal(psycheval:::w_units_per_logit, 20 / log(9))
  expect_equal(eval(formals(rpi)$scale), psycheval:::w_units_per_logit)
})

test_that("rpi still accepts x and mu with a warning (ARG-9)", {
  expected <- rpi(w = 520, refw = 480, criterion = .8)
  lifecycle::expect_deprecated(old <- rpi(x = 520, refw = 480, criterion = .8))
  expect_equal(old, expected)
  lifecycle::expect_deprecated(old <- rpi(520, mu = 480, criterion = .8))
  expect_equal(old, expected)
})

test_that("rpi checks scale (ARG-7, TEST-4)", {
  expect_error(rpi(520, scale = 0), "scale must be positive.", fixed = TRUE)
})
