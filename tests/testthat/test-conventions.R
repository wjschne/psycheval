# Checks of the rules in dev/CONVENTIONS.md that can be tested automatically.
# The rules checked here are listed at the top of that file. Known departures
# are exempted by name below; each one points to a row of the "Open
# inconsistencies" table, and the exemption goes when the row is resolved.

# Setup ------------------------------------------------------------------

ns <- asNamespace("psycheval")
exported <- sort(getNamespaceExports("psycheval"))
exported_functions <- Filter(\(f) is.function(get(f, envir = ns)), exported)
fmls <- lapply(
  stats::setNames(exported_functions, exported_functions),
  \(f) formals(get(f, envir = ns))
)

# Default of an argument as text ("" when it has none)
default_text <- function(f, arg) {
  paste(deparse(fmls[[f]][[arg]]), collapse = "")
}
has_default <- function(f, arg) nzchar(default_text(f, arg))
is_deprecated_arg <- function(f, arg) default_text(f, arg) == "deprecated()"
current_args <- function(f) {
  Filter(\(a) !is_deprecated_arg(f, a), names(fmls[[f]]))
}

# Help pages: from the source package when the tests run from it
# (devtools::test()), otherwise from the installed package (R CMD check)
pkg_root <- testthat::test_path("..", "..")
rd_db <- if (dir.exists(file.path(pkg_root, "man"))) {
  tools::Rd_db(dir = pkg_root)
} else {
  tools::Rd_db("psycheval")
}
rd_tags <- function(rd) vapply(rd, \(x) attr(x, "Rd_tag"), character(1))
rd_aliases <- function(rd) {
  trimws(unlist(rd[rd_tags(rd) == "\\alias"]))
}
rd_for <- function(f) {
  hits <- Filter(\(rd) f %in% rd_aliases(rd), rd_db)
  if (length(hits) == 0) NULL else hits[[1]]
}
# Named vector of argument descriptions, one element per argument name
rd_arguments <- function(rd) {
  args <- rd[rd_tags(rd) == "\\arguments"]
  if (length(args) == 0) return(character())
  items <- Filter(\(x) identical(attr(x, "Rd_tag"), "\\item"), args[[1]])
  out <- character()
  for (item in items) {
    item_names <- trimws(strsplit(paste(unlist(item[[1]]), collapse = ""), ",")[[1]])
    text <- paste(unlist(item[[2]]), collapse = "")
    out[item_names] <- text
  }
  out
}

# Arguments --------------------------------------------------------------

test_that("the main input comes first and has no default (ARG-1)", {
  exempt <- c(
    # The S7-generated constructor gives .data a default
    "standard_score",
    # Launches an app and has no main input
    "composite_iq_shiny"
  )
  for (f in setdiff(exported_functions, exempt)) {
    first <- names(fmls[[f]])[1]
    expect_false(has_default(f, first), label = paste0(f, "(", first, ") has a default"))
  }
})

test_that("shared population parameters follow ARG-2", {
  for (f in exported_functions) {
    args <- current_args(f)
    for (suffix in c("x", "y")) {
      for (p in c("mu", "sigma")) {
        specific <- paste0(p, "_", suffix)
        if (all(c(p, specific) %in% args)) {
          expect_equal(default_text(f, specific), p, label = paste0(f, "(", specific, ")"))
        }
      }
    }
    if ("sigma" %in% args && has_default(f, "sigma")) {
      expect_equal(default_text(f, "sigma"), "15", label = paste0(f, "(sigma)"))
    }
  }
})

test_that("retired argument names survive only as deprecated arguments (ARG-3, ARG-4, ARG-5, ARG-10)", {
  retired <- c("r_xx", "r_yy", "r_xy", "ci", "Sigma", "digits")
  for (f in exported_functions) {
    for (a in intersect(retired, names(fmls[[f]]))) {
      expect_true(is_deprecated_arg(f, a), label = paste0(f, "(", a, ") is deprecated"))
    }
    # sigma is a standard deviation, never a covariance matrix (ARG-2, ARG-5)
    if ("cov_matrix" %in% names(fmls[[f]]) && "sigma" %in% names(fmls[[f]])) {
      expect_true(is_deprecated_arg(f, "sigma"), label = paste0(f, "(sigma) is deprecated"))
    }
  }
})

test_that("reliability and confidence-level defaults are consistent (ARG-3, ARG-4)", {
  for (f in exported_functions) {
    args <- current_args(f)
    if ("rxx" %in% args && has_default(f, "rxx")) {
      expect_equal(default_text(f, "rxx"), "0.9", label = paste0(f, "(rxx)"))
    }
    if ("ci_level" %in% args) {
      expect_equal(default_text(f, "ci_level"), "0.95", label = paste0(f, "(ci_level)"))
    }
  }
  # Reliability drives the main result of these, so it has no default
  for (f in c("difference_score", "multivariate_ci", "p_true_score_less_than_threshold")) {
    expect_false(has_default(f, "rxx"), label = paste0(f, "(rxx) has a default"))
  }
  expect_false(has_default("difference_score", "ryy"), label = "difference_score(ryy) has a default")
})

test_that("W-score functions take w and refw = 500 (ARG-1, ARG-6)", {
  w_functions <- c("w2p", "logit2w", "w2logit", "rpi")
  for (f in w_functions) {
    expect_equal(default_text(f, "refw"), "500", label = paste0(f, "(refw)"))
  }
  # W scores are the main input w (ARG-1); logit2w() takes logits
  for (f in c("w2p", "w2logit", "rpi")) {
    expect_equal(names(fmls[[f]])[1], "w", label = paste0("first argument of ", f, "()"))
  }
})

test_that("deprecated arguments come last and are documented (ARG-9)", {
  for (f in exported_functions) {
    args <- names(fmls[[f]])
    deprecated_args <- Filter(\(a) is_deprecated_arg(f, a), args)
    if (length(deprecated_args) == 0) next
    # Every deprecated argument comes after every current one
    expect_true(
      min(match(deprecated_args, args)) > max(match(current_args(f), args)),
      label = paste0("deprecated arguments of ", f, "() come last")
    )
    documented <- rd_arguments(rd_for(f))
    for (a in deprecated_args) {
      expect_true(
        a %in% names(documented) && grepl("deprecated", documented[[a]], ignore.case = TRUE),
        label = paste0(f, "(", a, ") is documented as deprecated")
      )
    }
  }
})

# Return values ----------------------------------------------------------

test_that("S3 classes with a print() method also have a format() method (RET-3)", {
  s3 <- getNamespaceInfo("psycheval", "S3methods")
  printed <- s3[s3[, 1] == "print", 2]
  formatted <- s3[s3[, 1] == "format", 2]
  expect_true(length(printed) > 0)
  for (cls in printed) {
    expect_true(cls %in% formatted, label = paste0("format.", cls, "() exists"))
  }
})

# Documentation ----------------------------------------------------------

test_that("every exported function has a help page with title, value, and examples (DOC-2, DOC-3)", {
  for (f in exported_functions) {
    rd <- rd_for(f)
    expect_false(is.null(rd), label = paste0(f, "() has a help page"))
    if (is.null(rd)) next
    tags <- rd_tags(rd)
    expect_true("\\title" %in% tags, label = paste0(f, "() has a title"))
    expect_true("\\value" %in% tags, label = paste0(f, "() documents its return value"))
    expect_true("\\examples" %in% tags, label = paste0(f, "() has examples"))
    examples_tags <- unlist(lapply(rd[tags == "\\examples"], rd_tags))
    expect_false("\\dontrun" %in% examples_tags, label = paste0(f, "() examples use \\dontrun"))
    # Every current argument is documented
    documented <- names(rd_arguments(rd))
    for (a in names(fmls[[f]])) {
      expect_true(a %in% documented, label = paste0(f, "(", a, ") is documented"))
    }
  }
})

# Tests ------------------------------------------------------------------

test_that("tests use testthat edition 3, one file per topic (TEST-1)", {
  expect_equal(utils::packageDescription("psycheval")[["Config/testthat/edition"]], "3")
  files <- list.files(testthat::test_path(), pattern = "\\.R$")
  helpers <- grepl("^(helper|setup)", files)
  expect_true(all(grepl("^test-[a-z0-9-]+\\.R$", files[!helpers])))
})

test_that("every exported function has a test (TEST-2)", {
  files <- list.files(testthat::test_path(), pattern = "^test-.*\\.R$", full.names = TRUE)
  files <- files[basename(files) != "test-conventions.R"]
  code <- paste(unlist(lapply(files, readLines, warn = FALSE)), collapse = "\n")
  for (f in exported_functions) {
    expect_true(
      grepl(paste0("\\b", f, "\\("), code),
      label = paste0(f, "() is called in a test file")
    )
  }
})

# Code -------------------------------------------------------------------

test_that("dependencies are the ones listed in CODE-3", {
  deps <- function(field) {
    x <- utils::packageDescription("psycheval")[[field]]
    x <- trimws(strsplit(x, ",")[[1]])
    sort(sub("\\s*\\(.*\\)$", "", x[nzchar(x)]))
  }
  expect_equal(deps("Imports"), sort(c("lifecycle", "stats", "utils", "scales", "S7")))
  expect_equal(setdiff(deps("Suggests"), "testthat"), "shiny")
})

test_that("exported functions live in R/main.R (CODE-6)", {
  files <- vapply(
    exported_functions,
    \(f) {
      src <- utils::getSrcFilename(get(f, envir = ns))
      if (length(src) == 0) NA_character_ else src
    },
    character(1)
  )
  # Source references are not kept in every test run (R CMD check drops them)
  skip_if(all(is.na(files)), "No source references")
  expect_equal(unname(files[!is.na(files)]), rep("main.R", sum(!is.na(files))))
})

test_that("proportions are range-checked: rxx, ryy, and ci_level reject 95 (ARG-7)", {
  # A valid call for every exported function that has one of these arguments
  valid_calls <- list(
    x2standard = list(x = 13, mu_x = 10, sigma_x = 3),
    standard_score = list(115),
    multivariate_ci = list(
      x = c(a = 110), rxx = .9, mu = 100,
      cov_matrix = matrix(225, dimnames = list("a", "a"))
    ),
    difference_score = list(x = 120, y = 110, rxx = .9, ryy = .9),
    p_true_score_less_than_threshold = list(x = 100, threshold = 70, rxx = .9)
  )
  checked <- c("rxx", "ryy", "ci_level")
  has_checked_arg <- Filter(
    \(f) any(checked %in% current_args(f)),
    exported_functions
  )
  expect_setequal(names(valid_calls), has_checked_arg)
  for (f in names(valid_calls)) {
    fn <- get(f, envir = ns)
    expect_no_error(do.call(fn, valid_calls[[f]]))
    for (a in intersect(checked, current_args(f))) {
      bad <- valid_calls[[f]]
      bad[[a]] <- 95
      expect_error(do.call(fn, bad), regexp = a, label = paste0(f, "(", a, " = 95)"))
    }
  }
})
