#' Convert x to a standard score
#'
#' Linearly rescales scores to a new mean and standard deviation and returns
#' them as a [standard_score] object.
#'
#' @param x a numeric vector or a [standard_score] object
#' @param mu_x mean of current scores. If `NULL`, the sample mean of `x` is
#'   used (or the `mu` property if `x` is a [standard_score]).
#' @param sigma_x standard deviation of current scores. If `NULL`, the sample
#'   standard deviation of `x` is used (or the `sigma` property if `x` is a
#'   [standard_score]).
#' @param mu_new mean of new scores
#' @param sigma_new standard deviation of new scores
#' @param accuracy rounding accuracy used when formatting the confidence
#'   interval (the `ci` property), as in [scales::number()]: `1` rounds to
#'   whole numbers, `.01` to two decimals. Defaults to `.01` for z-scores
#'   (`sigma_new = 1`) and `1` otherwise.
#' @param rxx reliability coefficient (default .90). It affects only the
#'   estimated true score and confidence interval properties of the result.
#'   If `x` is a [standard_score] and `rxx` is not supplied, the `rxx`
#'   property of `x` is used.
#' @param ci_level confidence level (between 0 and 1). If `x` is a
#'   [standard_score] and `ci_level` is not supplied, the `ci_level` property
#'   of `x` is used.
#' @param digits `r lifecycle::badge("deprecated")` Use `accuracy` instead
#'   (`digits = 2` is `accuracy = .01`).
#'
#' @return A [standard_score] object: a numeric vector of the scores rescaled
#'   to the new metric, with properties such as the confidence interval
#'   (`ci`), estimated true score, and percentile rank (read them with `@`)
#' @export
#' @examples
#' x2standard(13, mu_x = 10, sigma_x = 3)
#'
x2standard <- function(
  x,
  mu_x = NULL,
  sigma_x = NULL,
  mu_new = 100,
  sigma_new = 15,
  accuracy = ifelse(sigma_new == 1, .01, 1),
  rxx = .90,
  ci_level = .95,
  digits = deprecated()
) {
  if (lifecycle::is_present(digits)) {
    lifecycle::deprecate_warn(
      "0.2.0",
      "x2standard(digits)",
      "x2standard(accuracy)"
    )
    accuracy <- 10^(-digits)
  }

  if (S7::S7_inherits(x, standard_score)) {
    if (is.null(mu_x)) mu_x <- x@mu
    if (is.null(sigma_x)) sigma_x <- x@sigma
    if (missing(rxx) || is.null(rxx)) rxx <- x@rxx
    if (missing(ci_level) || is.null(ci_level)) ci_level <- x@ci_level
    x <- c(x)
  } else {
    if (is.null(mu_x)) {
      mu_x <- mean(x, na.rm = TRUE)
    }
    if (is.null(sigma_x)) {
      sigma_x <- stats::sd(x, na.rm = TRUE)
    }
    if (is.null(rxx)) {
      rxx <- .90
    }
    if (is.null(ci_level)) {
      ci_level <- .95
    }
  }

  check_positive(sigma_x, "sigma_x")
  # Same ranges as the standard_score validator, checked here so the error
  # names x2standard()
  check_between(rxx, "rxx", inclusive = TRUE)
  check_between(ci_level, "ci_level")

  if (is.null(mu_new)) {
    mu_new <- 100
  }
  if (is.null(sigma_new)) {
    sigma_new <- 15
  }

  if (is.null(accuracy)) {
    accuracy <- ifelse(sigma_new == 1, .01, 1)
  }
  check_positive(sigma_new, "sigma_new")

  standard_score(
    sigma_new * (x - mu_x) / sigma_x + mu_new,
    mu = mu_new,
    sigma = sigma_new,
    rxx = rxx,
    ci_level = ci_level,
    accuracy = accuracy
  )
}

#' Computes covariances of composite scores given a covariance matrix and a weight matrix
#'
#' @export
#' @param cov_matrix Covariance matrix
#' @param w Weight matrix. Must have the same number of rows as `cov_matrix`
#' @param correlation If `TRUE`, return correlations instead of covariances
#' @param Sigma `r lifecycle::badge("deprecated")` Use `cov_matrix` instead.
#' @return A covariance (or correlation) matrix of the weighted composites,
#'   with one row and column per column of `w`
#' @examples
#' # Create variable names
#' v_names <- c(paste0("A_", 1:3), paste0("B_", 1:3))
#' v_composites <- c("A", "B")
#'
#' # Create covariance matrix
#' cov_matrix <- matrix(0.6, nrow = 6, ncol = 6, dimnames = list(v_names, v_names))
#' diag(cov_matrix) <- 1
#'
#' # Create weight matrix
#' w <- matrix(0, nrow = 6, ncol = 2, dimnames = list(v_names, v_composites))
#' w[v_names[1:3], "A"] <- 1
#' w[v_names[4:6], "B"] <- 1
#' w
#' # covariance matrix of weighted sums
#' composite_covariance(cov_matrix, w)
composite_covariance <- function(
  cov_matrix,
  w,
  correlation = FALSE,
  Sigma = deprecated()
) {
  if (lifecycle::is_present(Sigma)) {
    lifecycle::deprecate_warn(
      "0.2.0",
      "composite_covariance(Sigma)",
      "composite_covariance(cov_matrix)"
    )
    cov_matrix <- Sigma
  }
  if (!is.matrix(cov_matrix) || nrow(cov_matrix) != ncol(cov_matrix)) {
    stop("cov_matrix must be a square matrix.")
  }
  if (NROW(w) != nrow(cov_matrix)) {
    stop("w must have one weight for each row of cov_matrix.")
  }
  cov_composite <- t(w) %*% cov_matrix %*% w
  if (correlation) stats::cov2cor(cov_composite) else cov_composite
}

#' Generate multivariate confidence intervals for a set of scores
#'
#' Computes confidence intervals for true scores using each observed score
#' alone (univariate) and using all observed scores simultaneously
#' (multivariate). Assumes multivariate normality and uncorrelated
#' measurement errors.
#'
#' @param x a vector of observed scores
#' @param rxx a vector of reliability coefficients
#' @param mu a vector of population means
#' @param cov_matrix a covariance matrix of the observed scores
#' @param ci_level confidence level (between 0 and 1)
#' @param v_names a vector of variable names
#' @param r_xx,sigma,ci `r lifecycle::badge("deprecated")` Use `rxx`,
#'   `cov_matrix`, and `ci_level` instead.
#'
#' @return A data frame with the following columns:
#' \itemize{
#'   \item `variable` - Variable names
#'   \item `x` - Variable scores
#'   \item `rxx` - Reliability coefficients
#'   \item `mu_univariate` - Expected true score estimated from the corresponding observed score
#'   \item `see_univariate` - Standard error of the estimate computed from the corresponding reliability coefficient
#'   \item `mu_multivariate` - Expected true score estimated from all observed scores
#'   \item `see_multivariate` - Standard error of the estimate computed from the conditional covariance of the true scores given all observed scores
#'   \item `upper_univariate` - upper bound of univariate confidence interval
#'   \item `lower_univariate` - lower bound of univariate confidence interval
#'   \item `upper_multivariate` - upper bound of multivariate confidence interval
#'   \item `lower_multivariate` - lower bound of multivariate confidence interval
#' }
#'
#' The conditional covariance matrix of the true scores is attached as the
#' attribute `"conditional_covariance"`.
#'
#' @export
#' @examples
#' # Observed Scores
#' x <- c(
#'   vci = 130,
#'   vsi = 130,
#'   fri = 70,
#'   wmi = 130,
#'   psi = 130
#' )
#'
#' # Reliability Coefficients
#' rxx <- c(
#'   vci = .92,
#'   vsi = .92,
#'   fri = .93,
#'   wmi = .92,
#'   psi = .88
#' )
#'
#' # Correlation matrix
#' R <- matrix(
#'   c(
#'     1.00, 0.59, 0.59, 0.53, 0.30,
#'     0.59, 1.00, 0.62, 0.50, 0.36,
#'     0.59, 0.62, 1.00, 0.53, 0.31,
#'     0.53, 0.50, 0.53, 1.00, 0.36,
#'     0.30, 0.36, 0.31, 0.36, 1.00
#'   ),
#'   nrow = 5,
#'   dimnames = list(names(x), names(x))
#' )
#'
#' # Covariance matrix
#' cov_matrix <- R * 15^2
#'
#' # Population means
#' mu <- rep(100, 5)
#'
#' mci <- multivariate_ci(
#'   x = x,
#'   rxx = rxx,
#'   mu = mu,
#'   cov_matrix = cov_matrix
#' )
#'
#' mci
#'
#' # Conditional covariance of true score estimates
#' attr(mci, "conditional_covariance")
#'
multivariate_ci <- function(
  x,
  rxx,
  mu,
  cov_matrix,
  ci_level = .95,
  v_names = names(x),
  r_xx = deprecated(),
  sigma = deprecated(),
  ci = deprecated()
) {
  if (lifecycle::is_present(r_xx)) {
    lifecycle::deprecate_warn(
      "0.2.0",
      "multivariate_ci(r_xx)",
      "multivariate_ci(rxx)"
    )
    rxx <- r_xx
  }
  if (lifecycle::is_present(sigma)) {
    lifecycle::deprecate_warn(
      "0.2.0",
      "multivariate_ci(sigma)",
      "multivariate_ci(cov_matrix)"
    )
    cov_matrix <- sigma
  }
  if (lifecycle::is_present(ci)) {
    lifecycle::deprecate_warn(
      "0.2.0",
      "multivariate_ci(ci)",
      "multivariate_ci(ci_level)"
    )
    ci_level <- ci
  }
  check_between(rxx, "rxx")
  check_between(ci_level, "ci_level")
  if (!(length(rxx) %in% c(1, length(x)))) {
    stop("rxx must be a single value or have one value for each element of x.")
  }
  if (!is.matrix(cov_matrix) || nrow(cov_matrix) != ncol(cov_matrix) ||
      nrow(cov_matrix) != length(x)) {
    stop("cov_matrix must be a square matrix with one row for each element of x.")
  }

  cov_true <- `diag<-`(cov_matrix, rxx * diag(cov_matrix))
  mu_univariate <- rxx * (x - mu) + mu

  lower_p <- (1 - ci_level) / 2
  upper_p <- 1 - lower_p

  mu_conditional <- (mu + cov_true %*% solve(cov_matrix) %*% (x - mu))[, 1]
  cov_conditional <-
    cov_true - cov_true %*% solve(cov_matrix) %*% t(cov_true)
  see_univariate <- sqrt(diag(cov_matrix) * (rxx - rxx^2))
  see_multivariate <- sqrt(diag(cov_conditional))

  d <- data.frame(
    variable = v_names,
    x = x,
    rxx = rxx,
    mu_univariate = mu_univariate,
    see_univariate = see_univariate,
    mu_multivariate = mu_conditional,
    see_multivariate = see_multivariate,
    upper_univariate = stats::qnorm(upper_p, mu_univariate, see_univariate),
    lower_univariate = stats::qnorm(lower_p, mu_univariate, see_univariate),
    upper_multivariate = stats::qnorm(
      upper_p,
      mu_conditional,
      see_multivariate
    ),
    lower_multivariate = stats::qnorm(lower_p, mu_conditional, see_multivariate)
  )

  attr(d, "conditional_covariance") <- cov_conditional

  return(d)
}

# W units per logit: on the W scale, a 20-point difference corresponds to
# odds of 9 to 1 (ARG-6). The default of `scale` in rpi() repeats this value
# so its usage line stays readable; a test checks that they match.
w_units_per_logit <- 20 / log(9)

#' Convert W scores to probabilities
#'
#' Computes the probability that a person with ability `w` correctly answers an
#' item with difficulty `refw` under the Rasch model scaled in W units (a
#' 20-point W difference corresponds to odds of 9 to 1).
#'
#' @param w person ability in W-score units (required; until psycheval 0.2.0
#'   it defaulted to 500, and omitting it still uses 500 with a deprecation
#'   warning)
#' @param refw item difficulty in W-score units
#'
#' @return A numeric vector of probabilities (between 0 and 1) that a person
#'   with ability `w` answers an item of difficulty `refw` correctly
#' @export
#'
#' @examples
#' w2p(w = 520, refw = 500)
w2p <- function(w, refw = 500) {
  if (missing(w)) {
    lifecycle::deprecate_warn(
      "0.2.0",
      I("Calling `w2p()` without `w`"),
      details = "The default of 500 is used for now; supply `w` explicitly."
    )
    w <- 500
  }
  (1 + exp(-(w - refw) / w_units_per_logit))^-1
}

#' Convert logits to W scores
#'
#' @param logit numeric vector of logits
#' @param refw numeric vector of reference W scores
#'
#' @return A numeric vector of W scores, one for each value of `logit`. A
#'   logit of 0 corresponds to a W score of `refw`.
#' @export
#'
#' @examples
#' logit2w(2)
#'
logit2w <- function(logit, refw = 500) {
  logit * w_units_per_logit + refw
}

#' Convert W scores to logits
#'
#' @param w numeric vector of W scores
#' @param refw numeric vector of reference W scores
#'
#' @return A numeric vector of logits, one for each value of `w`. Positive
#'   values mean that `w` is above `refw`.
#' @export
#'
#' @examples
#' w2logit(540)
w2logit <- function(w, refw = 500) {
  (w - refw) / w_units_per_logit
}

#' Convert ability (in W scores by default) to relative proficiency index
#'
#' @param w numeric vector of ability scores (W scores unless `scale` is
#'   changed)
#' @param refw numeric vector of ability scores of the reference group
#' @param scale numeric vector of scaling factors (the number of ability units
#'   per logit). The default value (`20 / log(9)`) assumes that `w` and `refw`
#'   are W scores.
#' @param criterion numeric proficiency criterion (between 0 and 1, exclusive)
#' @param reverse logical. If `TRUE`, the criterion refers to the
#' proficiency of the person instead of the proficiency of the peer
#' group. In other words, the roles of `w` and `refw` are reversed.
#' @param interpretation If `TRUE`, the print method provides an
#'   interpretation of the relative proficiency.
#' @param x,mu `r lifecycle::badge("deprecated")` Use `w` and `refw` instead.
#'
#' @return A numeric vector of probabilities with class `rpi` and attributes
#'   `criterion`, `reverse`, `interpretation`, and `scale`
#' @export
#'
#' @examples
#' # What is the probability a person with a W score of 540 can pass
#' # an item that a person with a 500 W score can pass with a
#' # probability of .90?
#' rpi(w = 540, refw = 500, criterion = .9)
#' # Same as above but with an interpretive statement
#' rpi(w = 540, refw = 500, criterion = .9, interpretation = TRUE)
#' # When a person with a W score of 540 has a .9 probability of
#' # passing an item, what is the probability that a person with a W
#' # score of 500 will pass it?
#' rpi(w = 540, refw = 500, criterion = .9, reverse = TRUE, interpretation = TRUE)
rpi <- function(
  w,
  refw = 500,
  scale = 20 / log(9),
  criterion = .9,
  reverse = FALSE,
  interpretation = FALSE,
  x = deprecated(),
  mu = deprecated()
) {
  if (lifecycle::is_present(x)) {
    lifecycle::deprecate_warn("0.2.0", "rpi(x)", "rpi(w)")
    w <- x
  }
  if (lifecycle::is_present(mu)) {
    lifecycle::deprecate_warn("0.2.0", "rpi(mu)", "rpi(refw)")
    refw <- mu
  }
  check_between(criterion, "criterion")
  check_positive(scale, "scale")
  if (reverse) {
    r <- (1 + exp(log((1 - criterion) / criterion) + (w - refw) / scale))^-1
  } else {
    r <- (1 + exp(-(log(criterion / (1 - criterion)) + (w - refw) / scale)))^-1
  }

  class(r) <- c("rpi", class(r))
  attr(r, "criterion") <- criterion
  attr(r, "reverse") <- reverse
  attr(r, "interpretation") <- interpretation
  attr(r, "scale") <- scale
  r
}

#' Format rpi class
#'
#' @param x object with class rpi
#' @param ... additional parameters
#'
#' @return text
#' @noRd
#' @keywords internal
#' @export
format.rpi <- function(x, ...) {
  if (attr(x, "interpretation")) {
    if (attr(x, "reverse")) {
      paste0(
        "When this person has a ",
        scales::number(attr(x, "criterion"), accuracy = .01),
        " probability of answering an item correctly, a same-age peer of average ability has a ",
        scales::number(unclass(x), accuracy = .01),
        " probability of answering it correctly."
      )
    } else {
      paste0(
        "When a same-age peer of average ability has a ",
        scales::number(attr(x, "criterion"), accuracy = .01),
        " probability of answering an item correctly, this person has a ",
        scales::number(unclass(x), accuracy = .01),
        " probability of answering it correctly."
      )
    }
  } else {
    format(as.vector(x), ...)
  }
}

#' Print object of class rpi
#'
#' @param x object of class rpi
#' @param ...  additional parameters
#'
#' @return `x`, invisibly
#' @noRd
#' @keywords internal
#' @export
print.rpi <- function(x, ...) {
  if (attr(x, "interpretation")) {
    cat(format(x, ...), sep = "\n")
  } else {
    print(as.vector(x), ...)
  }
  invisible(x)
}

#' Conditional means and covariances
#'
#' Computes the means and covariance matrix of outcome variables conditioned on
#' observed values of predictor variables, assuming multivariate normality.
#' Variables in `cov_matrix` that are not named in `x` are treated as outcomes.
#' Predictors in `x` with missing values (`NA`) are treated as unobserved and
#' become outcomes.
#'
#' @param x named numeric vector of predictor scores
#' @param cov_matrix named covariance matrix of predictor and outcome variables
#' @param mu a single numeric mean for all variables or a named vector of means of predictor and outcome variables
#' @param sigma `r lifecycle::badge("deprecated")` Use `cov_matrix` instead.
#'
#' @return A list of class `conditional_covariance` (it prints as a short
#'   summary; use `$` or `unclass()` to get the elements) with the conditional
#'   means and covariance matrix:
#' \itemize{
#'   \item `mu_conditional` - The means of the outcome variables conditioned on the values of the predictors in `x`.
#'   \item `cov_conditional` - The covariance matrix of the outcome variables conditioned on the values of the predictors in `x`.
#'   \item `descriptives_conditional` - A data frame of means and standard deviations of the outcome variables conditioned on the values of the predictors in `x`.
#'   \item `x` - The predictor scores from the `x` argument
#'   \item `cov_matrix` - The unconditional covariance matrix from the `cov_matrix` argument
#'   \item `mu` - A named vector of unconditional means
#'   \item `beta` - Regression coefficients for finding `mu_conditional`
#' }
#' @export
#'
#' @examples
#' # Named vector of predictor scores
#' x <- c(A = 1)
#'
#' # Named vector of unconditional means
#' mu <- c(A = 0, B = 0, C = 0)
#'
#' # Unconditional covariance matrix with row and column names
#' cov_matrix <- matrix(
#'   c(
#'     1, .5, .5,
#'     .5, 1, .5,
#'     .5, .5, 1
#'   ),
#'   nrow = 3,
#'   ncol = 3,
#'   dimnames = list(
#'     names(mu),
#'     names(mu)
#'   )
#' )
#'
#' # Conditional means and covariance matrix
#' conditional_covariance(x = x, cov_matrix = cov_matrix, mu = mu)
#'
conditional_covariance <- function(
  x,
  cov_matrix,
  mu = 0,
  sigma = deprecated()
) {
  if (lifecycle::is_present(sigma)) {
    lifecycle::deprecate_warn(
      "0.2.0",
      "conditional_covariance(sigma)",
      "conditional_covariance(cov_matrix)"
    )
    cov_matrix <- sigma
  }
  if (!is.matrix(cov_matrix)) {
    stop("cov_matrix must be a matrix.")
  }
  if (is.null(names(x))) {
    stop("x must be a named vector.")
  }
  if (is.null(colnames(cov_matrix))) {
    stop("cov_matrix must have column names.")
  }
  if (is.null(rownames(cov_matrix))) {
    stop("cov_matrix must have row names.")
  }
  if (!all(rownames(cov_matrix) == colnames(cov_matrix))) {
    stop("The row and column names for cov_matrix must be identical.")
  }
  if (!isSymmetric(cov_matrix)) {
    stop("cov_matrix must be a symmetric square matrix.")
  }

  v_names <- colnames(cov_matrix)

  if (length(setdiff(names(x), v_names)) > 0) {
    stop(paste0(
      "The following variables in x are not in cov_matrix: ",
      paste(setdiff(names(x), v_names), collapse = ", "),
      "."
    ))
  }

  x <- x[!is.na(x)]
  x_names <- names(x)
  y_names <- setdiff(v_names, x_names)

  if (!length(y_names)) {
    stop("There are no variables in cov_matrix that are not in x.")
  }
  if (!length(x_names)) {
    stop("x has no non-missing values.")
  }

  if (length(mu) == 1) {
    mu <- rep(mu, length(v_names))
    names(mu) <- v_names
  } else if (is.null(names(mu))) {
    if (ncol(cov_matrix) != length(mu)) {
      stop("mu and the columns of cov_matrix are of different length.")
    }
    names(mu) <- v_names
  } else if (!setequal(v_names, names(mu))) {
    stop("The names in mu and the column names of cov_matrix are not the same.")
  }

  cov_x <- cov_matrix[x_names, x_names, drop = FALSE]
  if (!all(eigen(cov_x, symmetric = TRUE, only.values = TRUE)$values > 0)) {
    stop(
      "The covariance matrix of the predictor variables is not positive definite."
    )
  }
  invcov_x <- solve(cov_x)

  mu_y <- mu[y_names]
  mu_x <- mu[x_names]
  cov_y <- cov_matrix[y_names, y_names, drop = FALSE]
  cov_xy <- cov_matrix[x_names, y_names, drop = FALSE]
  cov_yx <- cov_matrix[y_names, x_names, drop = FALSE]
  beta <- cov_yx %*% invcov_x
  mu_y.x <- mu_y + (beta %*% (x - mu_x))[, 1, drop = TRUE]

  cov_y.x <- cov_y - beta %*% cov_xy

  l <- list(
    mu_conditional = mu_y.x,
    cov_conditional = cov_y.x,
    descriptives_conditional = data.frame(
      construct = names(mu_y.x),
      mu_conditional = mu_y.x,
      sigma_conditional = sqrt(diag(cov_y.x, names = TRUE))
    ),
    x = x,
    cov_matrix = cov_matrix,
    mu = mu,
    beta = beta
  )
  class(l) <- "conditional_covariance"
  l
}

#' Format a conditional_covariance object
#'
#' @param x object of class conditional_covariance
#' @param digits number of significant digits
#' @param ... additional parameters (ignored)
#'
#' @return character vector, one element per line
#' @noRd
#' @keywords internal
#' @export
format.conditional_covariance <- function(x, digits = 3, ...) {
  predictors <- x$x[!is.na(x$x)]
  descriptives <- x$descriptives_conditional
  rownames(descriptives) <- NULL
  c(
    paste0(
      "Conditional distribution given ",
      paste0(names(predictors), " = ", format(predictors, digits = digits, trim = TRUE),
             collapse = ", ")
    ),
    "",
    "Conditional means and standard deviations:",
    utils::capture.output(print(descriptives, digits = digits, row.names = FALSE)),
    "",
    "Conditional covariance matrix:",
    utils::capture.output(print(x$cov_conditional, digits = digits))
  )
}

#' Print a conditional_covariance object
#'
#' @param x object of class conditional_covariance
#' @param ... additional parameters passed to format()
#'
#' @return `x`, invisibly
#' @noRd
#' @keywords internal
#' @export
print.conditional_covariance <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Difference score statistics
#'
#' Computes the reliability of the difference between two scores, a confidence
#' interval for the true difference, the statistical significance of the
#' observed difference, and the prevalence of a difference at least as large in
#' the population. Assumes bivariate normality and uncorrelated measurement
#' errors.
#'
#' @param x first score
#' @param y second score
#' @param rxx reliability of x (required; see Details)
#' @param ryy reliability of y (required; see Details)
#' @param rxy correlation between x and y
#' @param mu population mean of both x and y
#' @param sigma population standard deviation of both x and y
#' @param ci_level confidence level (between 0 and 1) of the confidence interval of
#'   the true difference score. The interval is always two-sided.
#' @param tails number of tails (1 or 2) for the significance and prevalence
#'   of the difference score
#' @param mu_x population mean of x (defaults to mu)
#' @param mu_y population mean of y (defaults to mu)
#' @param sigma_x population standard deviation of x (defaults to sigma)
#' @param sigma_y population standard deviation of y (defaults to sigma)
#' @param r_xx,r_yy,r_xy,ci `r lifecycle::badge("deprecated")` Use `rxx`,
#'   `ryy`, `rxy`, and `ci_level` instead.
#' @details
#' `rxx` and `ryy` have no default, because every result depends on them.
#' Until psycheval 0.2.0 they defaulted to .90; calls that omit them still
#' use .90 but give a deprecation warning, and will be an error in a later
#' release.
#' @return A list of class `difference_score` (it prints as a short summary;
#'   use `$` or `unclass()` to get the elements) with the following elements:
#' \itemize{
#'   \item `d` - Observed difference (`x - y`)
#'   \item `d_ci_lb`, `d_ci_ub` - Lower and upper bounds of the confidence
#'     interval around the estimated true difference
#'   \item `d_sig` - p-value of the observed difference under the null
#'     hypothesis that the true scores of x and y are equal
#'   \item `d_prevalence` - Proportion of the population with a difference
#'     at least as extreme as `d` (relative to the expected difference,
#'     `mu_x - mu_y`)
#'   \item `sd_d` - Population standard deviation of observed differences
#'   \item `rdd` - Reliability of the difference score
#'   \item `x`, `y`, `rxx`, `ryy`, `rxy`, `mu_x`, `mu_y`, `sigma_x`,
#'     `sigma_y`, `tails`, `ci_level` - The input values
#' }
#' @export
#'
#' @examples
#' difference_score(
#'   x = 120,
#'   y = 110,
#'   rxx = .95,
#'   ryy = .92,
#'   rxy = .65,
#'   mu = 100,
#'   sigma = 15
#' )
difference_score <- function(
  x,
  y,
  rxx,
  ryy,
  rxy = 0,
  mu = 100,
  sigma = 15,
  ci_level = .95,
  mu_x = mu,
  mu_y = mu,
  sigma_x = sigma,
  sigma_y = sigma,
  tails = 2,
  r_xx = deprecated(),
  r_yy = deprecated(),
  r_xy = deprecated(),
  ci = deprecated()
) {
  # Checked before the deprecated arguments are copied into rxx and ryy
  rxx_omitted <- missing(rxx) && !lifecycle::is_present(r_xx)
  ryy_omitted <- missing(ryy) && !lifecycle::is_present(r_yy)

  if (lifecycle::is_present(r_xx)) {
    lifecycle::deprecate_warn(
      "0.2.0",
      "difference_score(r_xx)",
      "difference_score(rxx)"
    )
    rxx <- r_xx
  }
  if (lifecycle::is_present(r_yy)) {
    lifecycle::deprecate_warn(
      "0.2.0",
      "difference_score(r_yy)",
      "difference_score(ryy)"
    )
    ryy <- r_yy
  }
  if (rxx_omitted || ryy_omitted) {
    lifecycle::deprecate_warn(
      "0.2.0",
      I("Calling `difference_score()` without `rxx` and `ryy`"),
      details = "The default reliability of .90 is used for now; supply both reliabilities explicitly."
    )
    if (rxx_omitted) rxx <- .90
    if (ryy_omitted) ryy <- .90
  }
  if (lifecycle::is_present(r_xy)) {
    lifecycle::deprecate_warn(
      "0.2.0",
      "difference_score(r_xy)",
      "difference_score(rxy)"
    )
    rxy <- r_xy
  }
  if (lifecycle::is_present(ci)) {
    lifecycle::deprecate_warn(
      "0.2.0",
      "difference_score(ci)",
      "difference_score(ci_level)"
    )
    ci_level <- ci
  }
  check_between(rxx, "rxx")
  check_between(ryy, "ryy")
  check_between(rxy, "rxy", lower = -1)
  check_between(ci_level, "ci_level")
  check_positive(sigma_x, "sigma_x")
  check_positive(sigma_y, "sigma_y")
  check_tails(tails)
  # Difference score
  d <- x - y
  # variance of difference score
  var_d <- sigma_x^2 + sigma_y^2 - 2 * rxy * sigma_x * sigma_y
  # sd of difference score
  sd_d <- sqrt(var_d)
  # variance of true difference score
  var_d_true <- rxx *
    sigma_x^2 +
    ryy * sigma_y^2 -
    2 * rxy * sigma_x * sigma_y

  # reliability of difference score
  rdd <- var_d_true / var_d

  # z-score for confidence interval
  z <- stats::qnorm(1 - (1 - ci_level) / 2)

  # estimated true difference score
  d_true <- rdd * (d - (mu_x - mu_y)) + (mu_x - mu_y)
  # lower bound of confidence interval
  d_ci_lb <- d_true - z * sd_d * sqrt(rdd * (1 - rdd))
  # upper bound of confidence interval
  d_ci_ub <- d_true + z * sd_d * sqrt(rdd * (1 - rdd))

  # standard deviation of difference scores if true scores are equal
  sd_d_if_true_scores_equal <- sqrt(
    (sigma_x^2) * (1 - rxx) + (sigma_y^2) * (1 - ryy)
  )

  # significance-value of difference score
  d_sig <- tails * stats::pnorm(-1 * abs(d) / sd_d_if_true_scores_equal)

  # Prevalence of difference score
  d_prevalence <- tails *
    stats::pnorm(-1 * abs(d - (mu_x - mu_y)) / sd_d)

  l <- list(
    d = d,
    d_ci_lb = d_ci_lb,
    d_ci_ub = d_ci_ub,
    d_sig = d_sig,
    d_prevalence = d_prevalence,
    sd_d = sd_d,
    rdd = rdd,
    x = x,
    y = y,
    rxx = rxx,
    ryy = ryy,
    rxy = rxy,
    mu_x = mu_x,
    mu_y = mu_y,
    sigma_x = sigma_x,
    sigma_y = sigma_y,
    tails = tails,
    ci_level = ci_level
  )
  class(l) <- "difference_score"
  l
}

#' Format a difference_score object
#'
#' @param x object of class difference_score
#' @param ... additional parameters (ignored)
#'
#' @return character vector, one element per line
#' @noRd
#' @keywords internal
#' @export
format.difference_score <- function(x, ...) {
  # Round scores to about two significant digits of the SD of differences
  accuracy <- 10^(floor(log10(min(x$sd_d))) - 1)
  num <- function(v) scales::number(v, accuracy = accuracy)
  # Proportions without a leading zero (RET-5)
  prop <- function(v) {
    sub("^(<?)0\\.", "\\1.", scales::pvalue(v, accuracy = .001))
  }
  tails <- ifelse(x$tails == 1, "one-tailed", "two-tailed")
  df <- data.frame(
    x = num(x$x),
    y = num(x$y),
    d = num(x$d),
    rdd = sub("^0\\.", ".", scales::number(x$rdd, accuracy = .01)),
    ci = paste0(num(x$d_ci_lb), " to ", num(x$d_ci_ub)),
    p = prop(x$d_sig),
    prevalence = prop(x$d_prevalence)
  )
  if (nrow(df) == 1) {
    c(
      "Difference score (x - y)",
      paste0("  x = ", df$x, ", y = ", df$y, ", d = ", df$d),
      paste0("  Reliability of the difference (rdd): ", df$rdd),
      paste0(
        "  ", scales::percent(x$ci_level, accuracy = 1),
        " CI of the true difference: ", df$ci
      ),
      paste0("  p (", tails, "): ", df$p),
      paste0("  Prevalence (", tails, "): ", df$prevalence)
    )
  } else {
    names(df)[names(df) == "ci"] <- paste0(
      scales::percent(x$ci_level[1], accuracy = 1), " CI"
    )
    c(
      "Difference scores (x - y)",
      utils::capture.output(print(df, row.names = FALSE))
    )
  }
}

#' Print a difference_score object
#'
#' @param x object of class difference_score
#' @param ... additional parameters passed to format()
#'
#' @return `x`, invisibly
#' @noRd
#' @keywords internal
#' @export
print.difference_score <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Compute composite score
#'
#' Computes a standardized weighted composite of subtest scores, rescaled to
#' the composite's metric.
#'
#' @param x Vector of subtest scores
#' @param R Subtest score correlation matrix
#' @param mu_x Vector of subtest means (or a single mean for all subtests)
#' @param sigma_x Vector of subtest standard deviations (or a single standard
#'   deviation for all subtests)
#' @param mu_composite Composite mean
#' @param sigma_composite Composite standard deviation
#' @param w Vector of weights (defaults to equal weights)
#'
#' @return A single number: the composite score, on a scale with mean
#'   `mu_composite` and standard deviation `sigma_composite`
#' @export
#'
#' @examples
#' # Subtest scores
#' x <- c(12, 14)
#' R <- matrix(c(1, .6, .6, 1), nrow = 2)
#' composite_score(
#'   x = x,
#'   R = R,
#'   mu_x = 10,
#'   sigma_x = 3
#' )
composite_score <- function(
  x,
  R,
  mu_x = 100,
  sigma_x = 15,
  mu_composite = 100,
  sigma_composite = 15,
  w = NULL
) {
  k <- length(x)
  if (length(mu_x) == 1) {
    mu_x <- rep(mu_x, k)
  }
  if (length(mu_x) != length(x)) {
    stop("x and mu_x must be the same length.")
  }
  if (length(sigma_x) == 1) {
    sigma_x <- rep(sigma_x, k)
  }
  if (length(sigma_x) != length(x)) {
    stop("x and sigma_x must be the same length.")
  }
  if (!is.matrix(R) || nrow(R) != k || ncol(R) != k) {
    stop("R must be a square matrix with the same size as x.")
  }
  if (length(mu_composite) != 1) {
    stop("mu_composite must be a vector of length 1.")
  }
  if (length(sigma_composite) != 1) {
    stop("sigma_composite must be a vector of length 1.")
  }
  check_positive(sigma_x, "sigma_x")
  check_positive(sigma_composite, "sigma_composite")
  if (is.null(w)) {
    w <- rep(1, length(x))
  }
  if (length(w) != length(x)) {
    stop("w must be the same length as x.")
  }

  sigma_composite *
    (sum(w * (x - mu_x)) /
      sqrt(sum(diag(sigma_x * w) %*% R %*% diag(sigma_x * w)))) +
    mu_composite
}

#' Given an observed score, what is the probability the true score is below a threshold?
#'
#' Assumes bivariate normality of true and observed scores.
#'
#' @param x observed score
#' @param threshold threshold score
#' @param rxx reliability coefficient (must be between 0 and 1, exclusive)
#' @param mu population mean (default = 100)
#' @param sigma population standard deviation (default = 15)
#'
#' @return A numeric vector of probabilities (between 0 and 1) that the true
#'   score is less than `threshold`, given the observed score `x`
#' @export
#'
#' @examples
#' # What is the probability that a true score is 70 or less when
#' # the observed score is 65, the reliability coefficient is .95,
#' # the population mean is 100, and the population standard
#' # deviation is 15?
#' p_true_score_less_than_threshold(
#'   x = 65,
#'   threshold = 70,
#'   rxx = .95,
#'   mu = 100,
#'   sigma = 15
#' )
p_true_score_less_than_threshold <- function(
  x,
  threshold,
  rxx,
  mu = 100,
  sigma = 15
) {
  check_between(rxx, "rxx")
  check_positive(sigma, "sigma")
  # Standard error of the estimate in the prediction of T
  see <- sigma * sqrt(rxx - rxx^2)
  # Expected value of true score
  T_hat <- rxx * (x - mu) + mu
  # probability true score is less than threshold
  stats::pnorm((threshold - T_hat) / see)
}

# standard scores ----
#' Create standard scores
#'
#' An S7 class for observed standard scores. Computed properties give the
#' estimated true score, standard errors, confidence intervals around the
#' estimated true score, and percentile ranks.
#'
#' @param .data observed score(s)
#' @param mu population mean
#' @param sigma population standard deviation
#' @param rxx reliability coefficient (between 0 and 1)
#' @param ci_level confidence level (between 0 and 1, exclusive)
#' @param accuracy rounding accuracy used when formatting `ci`
#' @slot estimated_true_score estimated true score
#'   (regressed toward the mean by `rxx`)
#' @slot estimated_true_score_rescaled estimated true score rescaled to the
#'   observed score metric (regressed toward the mean by `sqrt(rxx)`)
#' @slot standard_error_of_measurement standard error of measurement
#' @slot standard_error_of_estimation standard error of estimation
#' @slot margin_of_error margin of error
#' @slot z z-score associated with `ci_level`
#' @slot ci_lower_bound lower bound of CI
#' @slot ci_upper_bound upper bound of CI
#' @slot ci CI as a formatted range (character)
#' @slot percentile percentile rank expressed as a proportion and formatted
#'   as character without a leading zero (e.g., `".98"`). Extreme values are
#'   shown with one significant digit (e.g., `".001"` or `".999"`).
#' @return A `standard_score` object: a numeric vector of observed scores
#'   with the properties listed under Slots (read them with `@`).
#' @export
#' @examples
#' x <- standard_score(140, rxx = .97)
#' x
#' x@ci
#' x@percentile
#' x@estimated_true_score
standard_score <- S7::new_class(
  parent = class_double,
  name = "standard_score",
  package = "psycheval",
  validator = function(self) {
    if (length(self@rxx) != 1 || is.na(self@rxx) || self@rxx < 0 || self@rxx > 1) {
      "@rxx must be a single value between 0 and 1"
    } else if (length(self@sigma) != 1 || is.na(self@sigma) || self@sigma <= 0) {
      "@sigma must be a single positive value"
    } else if (length(self@ci_level) != 1 || is.na(self@ci_level) ||
               self@ci_level <= 0 || self@ci_level >= 1) {
      "@ci_level must be a single value between 0 and 1, exclusive"
    }
  },
  properties = list(
    mu = new_property(class = class_numeric, default = 100L),
    sigma = new_property(class = class_numeric, default = 15),
    rxx = new_property(class = class_numeric, default = .9),
    ci_level = new_property(class = class_numeric, default = .95),
    estimated_true_score = new_property(getter = function(self) {
      (c(self) - self@mu) * self@rxx + self@mu
    }),
    estimated_true_score_rescaled = new_property(getter = function(self) {
      (c(self) - self@mu) * sqrt(self@rxx) + self@mu
    }),
    standard_error_of_measurement = new_property(getter = function(self) {
      self@sigma * sqrt(1 - self@rxx)
    }),
    standard_error_of_estimation = new_property(getter = function(self) {
      self@standard_error_of_measurement * sqrt(self@rxx)
    }),
    z = new_property(getter = function(self) {
      stats::qnorm(.5 + self@ci_level / 2)
    }),
    margin_of_error = new_property(getter = function(self) {
      self@z * self@standard_error_of_estimation
    }),
    ci_lower_bound = new_property(getter = function(self) {
      self@estimated_true_score - self@margin_of_error
    }),
    accuracy = new_property(class_double, default = 1),
    ci_upper_bound = new_property(getter = function(self) {
      self@estimated_true_score + self@margin_of_error
    }),
    ci = new_property(getter = function(self) {
      paste0(
        scales::number(self@ci_lower_bound, accuracy = self@accuracy),
        "\u2013",
        scales::number(self@ci_upper_bound, accuracy = self@accuracy)
      )
    }),
    percentile = new_property(getter = function(self) {
      p <- stats::pnorm(c(self), self@mu, self@sigma)
      p1 <- round(p, 2)
      lower_limit <- 0.95 * 10^(-2)
      upper_limit <- 1 - lower_limit
      p1[p > upper_limit & p <= 1] <- 1 -
        signif(
          1 -
            p[
              p > upper_limit &
                p <= 1
            ],
          1
        )
      p1[p < lower_limit & p >= 0] <- signif(
        p[
          p < lower_limit &
            p >= 0
        ],
        1
      )
      sub("^0", "", as.character(p1))
    })
  )
)

# Wrapped in local() so that `method<-` does not assign an object named
# `print` into the package namespace (which would break S3 dispatch for
# print.rpi).
local({
  S7::method(print, standard_score) <- function(x, ...) {
    print(c(x), ...)
    invisible(x)
  }
})

#' Estimated stability coefficient for IQ
#'
#' Uses the best-fitting model of general ability from Table 3 of Breit et al.
#' (2024). Age is centered at 20 years and the retest interval is centered at
#' 5 years.
#'
#' @references Breit, M., Scherrer, V., Tucker-Drob, E. M., & Preckel, F.
#'   (2024). The stability of cognitive abilities: A meta-analytic review of
#'   longitudinal studies. *Psychological Bulletin*.
#'   \doi{10.1037/bul0000425}
#'
#' @param age age (in years) at initial testing
#' @param interval years between tests
#' @param different_battery_family logical. `TRUE` if the two tests are from
#'   different battery families (e.g., WAIS and Stanford-Binet). Defaults to
#'   `FALSE`, meaning either the same test or a test from the same battery
#'   family (e.g., WISC and WAIS).
#' @param b0 Horizontal asymptote
#' @param b1 Age scaling factor
#' @param b2 Age growth rate
#' @param b3 Interval-age interaction
#' @param b4 Interval scaling factor
#' @param b5 Interval growth rate
#' @param b6 Different battery family effect
#'
#' @returns A numeric vector of estimated test-retest (stability) correlations
#' @export
#'
#' @examples
#' estimated_stability(
#'   age = 12,
#'   interval = 6,
#'   different_battery_family = TRUE
#' )
estimated_stability <- function(
  age,
  interval,
  different_battery_family = FALSE,
  b0 = .716,
  b1 = .003,
  b2 = -.258,
  b3 = 0,
  b4 = -.095,
  b5 = -.138,
  b6 = -.104
) {
  age <- age - 20
  interval <- interval - 5
  different_battery_family <- 1 * different_battery_family
  b0 -
    b1 * exp(b2 * age + b3 * age * interval) -
    b4 * exp(b5 * interval) +
    b6 * different_battery_family
}


#' Run the Composite IQ shiny app
#'
#' Downloads and runs the Composite IQ shiny app from GitHub
#' (<https://github.com/wjschne/compositeiq>) via [shiny::runGitHub()]. An
#' internet connection is required.
#'
#' The app needs the following packages: `shiny`, `bsicons`, `reactable`,
#' `shinyjs`, `dplyr`, `stringr`, `tibble`, `readr`, `bslib`, `scales`,
#' `brand.yml`, `lubridate`, `htmltools`, `purrr`, `shinyvalidate`, `tidyr`,
#' `fresh`, `unusualprofile`, `ggplot2`, `ggtext`, `distributional`,
#' `ggdist`, `writexl`, `readxl`, `ggnormalviolin`, and `ragg`.
#' If any are missing, the user is asked for permission before they are
#' installed.
#'
#' @param launch.browser run shiny app in default browser
#' @returns Called for its side effect of running the shiny app. Returns
#'   `NULL` invisibly if the required packages are not available.
#' @export
#'
#' @examples
#' if (interactive()) {
#'   composite_iq_shiny()
#' }
composite_iq_shiny <- function(launch.browser = TRUE) {
  pkgs <- c(
    "shiny",
    "bsicons",
    "reactable",
    "shinyjs",
    "dplyr",
    "stringr",
    "tibble",
    "readr",
    "bslib",
    "scales",
    "brand.yml",
    "lubridate",
    "htmltools",
    "purrr",
    "shinyvalidate",
    "tidyr",
    "fresh",
    "unusualprofile",
    "ggplot2",
    "ggtext",
    "distributional",
    "ggdist",
    "writexl",
    "readxl",
    "ggnormalviolin",
    "ragg"
  )
  need <- missing_packages(pkgs)

  if (length(need) > 0) {
    msg <- paste0(
      "The following packages are needed to run this app: ",
      paste(need, collapse = ", "),
      "."
    )
    if (!is_interactive()) {
      stop(msg, " Please install them and try again.", call. = FALSE)
    }
    response <- utils::askYesNo(paste0(msg, " Install them now?"))
    if (!isTRUE(response)) {
      message("Action cancelled.")
      return(invisible(NULL))
    }
    utils::install.packages(need)
  }

  shiny::runGitHub(
    repo = "compositeiq",
    username = "wjschne",
    launch.browser = launch.browser
  )
}

# Packages in `pkgs` that are not installed. Internal, so tests can mock it
# instead of depending on which packages the test machine has.
missing_packages <- function(pkgs) {
  installed <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
  unname(pkgs[!installed])
}

# interactive(), wrapped so tests can mock it: devtools::test() run from the
# console is interactive, and would otherwise stop at the install prompt.
is_interactive <- function() interactive()
