# composite_iq_shiny() never launches the app here: missing_packages(),
# is_interactive(), the install prompt, and shiny::runGitHub() are mocked.

test_that("missing_packages() returns only the packages that are not installed", {
  expect_equal(missing_packages(c("stats", "notapackage.psycheval")), "notapackage.psycheval")
  expect_equal(missing_packages("stats"), character())
})

test_that("composite_iq_shiny() names the missing packages when not interactive", {
  local_mocked_bindings(
    missing_packages = function(pkgs) c("pkgA", "pkgB"),
    is_interactive = function() FALSE
  )
  expect_error(
    composite_iq_shiny(),
    "The following packages are needed to run this app: pkgA, pkgB. Please install them and try again.",
    fixed = TRUE
  )
})

test_that("composite_iq_shiny() installs nothing when the user declines", {
  local_mocked_bindings(
    missing_packages = function(pkgs) "pkgA",
    is_interactive = function() TRUE
  )
  local_mocked_bindings(
    askYesNo = function(msg, ...) FALSE,
    install.packages = function(...) stop("install.packages() was called"),
    .package = "utils"
  )
  expect_message(
    expect_invisible(out <- composite_iq_shiny()),
    "Action cancelled."
  )
  expect_null(out)
})

test_that("composite_iq_shiny() installs the missing packages, then runs the app", {
  skip_if_not_installed("shiny")
  installed <- NULL
  prompt <- NULL
  launched <- FALSE
  local_mocked_bindings(
    missing_packages = function(pkgs) c("pkgA", "pkgB"),
    is_interactive = function() TRUE
  )
  local_mocked_bindings(
    askYesNo = function(msg, ...) {
      prompt <<- msg
      TRUE
    },
    install.packages = function(pkgs, ...) installed <<- pkgs,
    .package = "utils"
  )
  local_mocked_bindings(
    runGitHub = function(...) launched <<- TRUE,
    .package = "shiny"
  )
  composite_iq_shiny()
  expect_equal(
    prompt,
    "The following packages are needed to run this app: pkgA, pkgB. Install them now?"
  )
  expect_equal(installed, c("pkgA", "pkgB"))
  expect_true(launched)
})

test_that("composite_iq_shiny() runs the app from GitHub when every package is installed", {
  skip_if_not_installed("shiny")
  args <- NULL
  local_mocked_bindings(missing_packages = function(pkgs) character())
  local_mocked_bindings(
    runGitHub = function(...) args <<- list(...),
    .package = "shiny"
  )
  composite_iq_shiny(launch.browser = FALSE)
  expect_equal(
    args,
    list(repo = "compositeiq", username = "wjschne", launch.browser = FALSE)
  )
})
