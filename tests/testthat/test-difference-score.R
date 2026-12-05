test_that("difference_score matches a hand calculation", {
  ds <- difference_score(x = 120, y = 110, rxx = .9, ryy = .9, rxy = .5)
  # var(d) = 225 + 225 - 2 * .5 * 225 = 225, so sd_d = 15
  expect_equal(ds$sd_d, 15)
  # true difference variance = .9 * 225 * 2 - 225 = 180, so rdd = .8
  expect_equal(ds$rdd, .8)
  # estimated true difference = .8 * 10 = 8; SEE = 15 * sqrt(.8 * .2) = 6
  expect_equal(ds$d_ci_lb, 8 - stats::qnorm(.975) * 6)
  expect_equal(ds$d_ci_ub, 8 + stats::qnorm(.975) * 6)
  # SD of differences when true scores are equal = sqrt(2 * 225 * .1)
  expect_equal(ds$d_sig, 2 * stats::pnorm(-10 / sqrt(45)))
  expect_equal(ds$d_prevalence, 2 * stats::pnorm(-10 / 15))
})

test_that("difference_score prevalence is centered on the expected difference", {
  ds <- difference_score(110, 100, rxx = .9, ryy = .9, mu_x = 110, mu_y = 100)
  expect_equal(ds$d_prevalence, 1)
})

test_that("difference_score still accepts old argument names with a warning (ARG-9)", {
  expected <- difference_score(120, 110, rxx = .9, ryy = .8, rxy = .5, ci_level = .9)
  expect_equal(expected$ci_level, .9)
  expect_equal(expected$rxx, .9)
  lifecycle::expect_deprecated(
    old <- difference_score(120, 110, r_xx = .9, ryy = .8, rxy = .5, ci_level = .9)
  )
  expect_equal(old, expected)
  lifecycle::expect_deprecated(
    old <- difference_score(120, 110, rxx = .9, r_yy = .8, rxy = .5, ci_level = .9)
  )
  expect_equal(old, expected)
  lifecycle::expect_deprecated(
    old <- difference_score(120, 110, rxx = .9, ryy = .8, r_xy = .5, ci_level = .9)
  )
  expect_equal(old, expected)
  lifecycle::expect_deprecated(
    old <- difference_score(120, 110, rxx = .9, ryy = .8, rxy = .5, ci = .9)
  )
  expect_equal(old, expected)
})

test_that("difference_score warns when rxx or ryy is omitted and uses .90", {
  expected <- difference_score(120, 110, rxx = .9, ryy = .9)
  lifecycle::expect_deprecated(old <- difference_score(120, 110))
  expect_equal(old, expected)
  lifecycle::expect_deprecated(old <- difference_score(120, 110, rxx = .9))
  expect_equal(old, expected)
  lifecycle::expect_deprecated(old <- difference_score(120, 110, ryy = .9))
  expect_equal(old, expected)
})

test_that("difference_score results print as a summary (RET-3)", {
  ds <- difference_score(x = 120, y = 110, rxx = .9, ryy = .9, rxy = .5)
  expect_s3_class(ds, "difference_score")
  expect_type(ds, "list")
  # rdd = .8; CI = 8 +/- 1.96 * 6 = -3.8 to 19.8 (whole numbers when sd_d = 15)
  # p = 2 * pnorm(-10 / sqrt(45)) = .136; prevalence = 2 * pnorm(-10 / 15) = .505
  out <- format(ds)
  expect_true("  Reliability of the difference (rdd): .80" %in% out)
  expect_true("  95% CI of the true difference: -4 to 20" %in% out)
  expect_true("  p (two-tailed): .136" %in% out)
  expect_true("  Prevalence (two-tailed): .505" %in% out)
  expect_output(v <- withVisible(print(ds)), "Difference score (x - y)", fixed = TRUE)
  expect_false(v$visible)
  # Several cases print as a table
  ds2 <- difference_score(c(120, 95), c(110, 100), rxx = .9, ryy = .9)
  expect_output(print(ds2), "95% CI")
  expect_length(format(ds2), 4)
})

test_that("difference_score checks its inputs (ARG-7, TEST-4)", {
  ok <- \(...) difference_score(120, 110, rxx = .9, ryy = .9, ...)
  expect_error(difference_score(120, 110, rxx = 95, ryy = .9), "rxx must be between 0 and 1, exclusive.", fixed = TRUE)
  expect_error(difference_score(120, 110, rxx = .9, ryy = 0), "ryy must be between 0 and 1, exclusive.", fixed = TRUE)
  expect_error(ok(rxy = 1), "rxy must be between -1 and 1, exclusive.", fixed = TRUE)
  expect_error(ok(ci_level = 95), "ci_level must be between 0 and 1, exclusive.", fixed = TRUE)
  expect_error(ok(sigma_x = 0), "sigma_x must be positive.", fixed = TRUE)
  expect_error(ok(sigma_y = -15), "sigma_y must be positive.", fixed = TRUE)
  expect_error(ok(tails = 3), "tails must be 1 or 2.", fixed = TRUE)
  # The error names the exported function, not the helper
  expect_error(ok(tails = 3), class = "simpleError")
  expect_identical(
    conditionCall(tryCatch(ok(tails = 3), error = identity))[[1]],
    quote(difference_score)
  )
  # Missing values propagate
  expect_true(is.na(difference_score(120, 110, rxx = NA, ryy = .9)$rdd))
})
