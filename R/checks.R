# Input checks (ARG-7, CODE-5)
#
# Each check reports the error as coming from the exported function that
# called it, so the user sees `Error in difference_score(...)` rather than the
# name of the helper. Missing values pass the checks and propagate to the
# result, as in base R arithmetic.

check_between <- function(
  x,
  arg,
  lower = 0,
  upper = 1,
  inclusive = FALSE,
  call = sys.call(-1)
) {
  outside <- if (inclusive) x < lower | x > upper else x <= lower | x >= upper
  if (!(is.numeric(x) || all(is.na(x))) || any(outside, na.rm = TRUE)) {
    stop(simpleError(
      paste0(
        arg, " must be between ", lower, " and ", upper,
        if (inclusive) ", inclusive." else ", exclusive."
      ),
      call
    ))
  }
  invisible(x)
}

check_positive <- function(x, arg, call = sys.call(-1)) {
  if (!(is.numeric(x) || all(is.na(x))) || any(x <= 0, na.rm = TRUE)) {
    stop(simpleError(paste0(arg, " must be positive."), call))
  }
  invisible(x)
}

check_tails <- function(x, arg = "tails", call = sys.call(-1)) {
  if (!is.numeric(x) || !all(x %in% c(1, 2))) {
    stop(simpleError(paste0(arg, " must be 1 or 2."), call))
  }
  invisible(x)
}
