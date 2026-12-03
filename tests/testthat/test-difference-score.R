test_that("difference_score matches a hand calculation", {
  ds <- difference_score(x = 120, y = 110, r_xx = .9, r_yy = .9, r_xy = .5)
  # var(d) = 225 + 225 - 2 * .5 * 225 = 225, so sd_d = 15
  expect_equal(ds$sd_d, 15)
  # true difference variance = .9 * 225 * 2 - 225 = 180, so r_dd = .8
  expect_equal(ds$r_dd, .8)
  # estimated true difference = .8 * 10 = 8; SEE = 15 * sqrt(.8 * .2) = 6
  expect_equal(ds$d_ci_lb, 8 - stats::qnorm(.975) * 6)
  expect_equal(ds$d_ci_ub, 8 + stats::qnorm(.975) * 6)
  # SD of differences when true scores are equal = sqrt(2 * 225 * .1)
  expect_equal(ds$d_sig, 2 * stats::pnorm(-10 / sqrt(45)))
  expect_equal(ds$d_prevalence, 2 * stats::pnorm(-10 / 15))
})

test_that("difference_score prevalence is centered on the expected difference", {
  ds <- difference_score(110, 100, mu_x = 110, mu_y = 100)
  expect_equal(ds$d_prevalence, 1)
})
