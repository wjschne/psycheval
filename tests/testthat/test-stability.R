test_that("estimated_stability matches the model at the centering values", {
  # At age 20 and a 5-year interval both exponentials are exp(0) = 1:
  # .716 - .003 * 1 - (-.095) * 1 = .808
  expect_equal(estimated_stability(age = 20, interval = 5), .808)
  # a different battery family subtracts .104
  expect_equal(
    estimated_stability(age = 20, interval = 5, different_battery_family = TRUE),
    .808 - .104
  )
})

test_that("estimated_stability is vectorized and has the expected direction", {
  expect_length(estimated_stability(age = c(5, 10, 20), interval = 5), 3)
  # stability rises with age at first testing
  expect_lt(estimated_stability(5, 5), estimated_stability(20, 5))
  # stability falls as the retest interval grows
  expect_gt(estimated_stability(20, 1), estimated_stability(20, 10))
})
