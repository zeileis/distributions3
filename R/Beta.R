#' Create a Beta distribution
#'
#'
#' @param alpha The alpha parameter. `alpha` can be any value in `[0, Inf]`. Defaults to `1`.
#' @param beta The beta parameter. `beta` can be any value in `[0, Inf]`. Defaults to `1`.
#'
#' @return A `beta` object.
#' @export
#'
#' @family continuous distributions
#'
#' @examples
#'
#' set.seed(27)
#'
#' X <- Beta(1, 2)
#' X
#'
#' random(X, 10)
#'
#' pdf(X, 0.7)
#' log_pdf(X, 0.7)
#'
#' cdf(X, 0.7)
#' quantile(X, 0.7)
#'
#' mean(X)
#' variance(X)
#' skewness(X)
#' kurtosis(X)
#'
#' cdf(X, quantile(X, 0.7))
#' quantile(X, cdf(X, 0.7))
Beta <- function(alpha = 1, beta = 1) {
  if (!is.numeric(alpha)) alpha <- as.numeric(alpha)
  if (!is.numeric(beta))  beta  <- as.numeric(beta)
  stopifnot(
    "parameter lengths do not match (only scalars are allowed to be recycled)" =
      length(alpha) == length(beta) | length(alpha) == 1 | length(beta) == 1,
    "parameter 'alpha' must be in [0, Inf]" = all(alpha >= 0, na.rm = TRUE),
    "parameter 'beta' must be in [0, Inf]" = all(beta  >= 0, na.rm = TRUE)
  )

  d <- data.frame(alpha = alpha, beta = beta)
  class(d) <- c("Beta", "distribution")
  d
}

#' @importFrom rlang check_dots_used
#' @export
mean.Beta <- function(x, ...) {
  check_dots_used()
  if (!length(x)) return(numeric())
  rval <- x$alpha / (x$alpha + x$beta)
  setNames(rval, names(x))
}

#' @export
variance.Beta <- function(x, ...) {
  a <- x$alpha
  b <- x$beta
  rval <- (a * b) / ((a + b)^2 * (a + b + 1))
  setNames(rval, names(x))
}

#' @export
skewness.Beta <- function(x, ...) {
  a <- x$alpha
  b <- x$beta
  rval <- 2 * (b - a) * sqrt(a + b + 1) / ((a + b + 2) * sqrt(a * b))
  setNames(rval, names(x))
}

#' @export
kurtosis.Beta <- function(x, ...) {
  a <- x$alpha
  b <- x$beta
  num <- 6 * ((a - b)^2 * (a + b + 1) - (a * b) * (a + b + 2))
  denom <- a * b * (a + b + 2) * (a + b + 3)
  rval <- num / denom
  setNames(rval, names(x))
}

#' Draw a random sample from a Beta distribution
#'
#' @inherit Beta examples
#'
#' @param x A `Beta` object created by a call to [Beta()].
#' @param n The number of samples to draw. Defaults to `1L`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param ... Unused. Unevaluated arguments will generate a warning to
#'   catch mispellings or other possible errors.
#'
#' @return Values in `[0, 1]`. In case of a single distribution object or `n = 1`, either a numeric
#'   vector of length `n` (if `drop = TRUE`, default) or a `matrix` with `n` columns
#'   (if `drop = FALSE`).
#' @export
#'
random.Beta <- function(x, n = 1L, drop = TRUE, ...) {
  n <- make_positive_integer(n)
  if (n == 0L) {
    return(numeric(0L))
  }
  FUN <- function(at, d) rbeta(n = at, shape1 = d$alpha, shape2 = d$beta)
  apply_dpqr(d = x, FUN = FUN, at = n, type = "random", drop = drop)
}

#' Evaluate the probability mass function of a Beta distribution
#'
#' @inherit Beta examples
#'
#' @param d A `Beta` object created by a call to [Beta()].
#' @param x A vector of elements whose probabilities you would like to
#'   determine given the distribution `d`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{d} be evaluated
#'   at all elements of \code{x} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{d} and \code{x} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to \code{\link[stats]{dbeta}}.
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `probs` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(x)` columns (if `drop = FALSE`). In case of a vectorized distribution
#'   object, a matrix with `length(x)` columns containing all possible combinations.
#' @export
#'
pdf.Beta <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) dbeta(x = at, shape1 = d$alpha, shape2 = d$beta, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "density", drop = drop, elementwise = elementwise)
}

#' @rdname pdf.Beta
#' @export
#'
log_pdf.Beta <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) dbeta(x = at, shape1 = d$alpha, shape2 = d$beta, log = TRUE)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "logLik", drop = drop, elementwise = elementwise)
}

#' Evaluate the cumulative distribution function of a Beta distribution
#'
#' @inherit Beta examples
#'
#' @param d A `Beta` object created by a call to [Beta()].
#' @param x A vector of elements whose cumulative probabilities you would
#'   like to determine given the distribution `d`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{d} be evaluated
#'   at all elements of \code{x} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{d} and \code{x} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to \code{\link[stats]{pbeta}}.
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `probs` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(x)` columns (if `drop = FALSE`). In case of a vectorized distribution
#'   object, a matrix with `length(x)` columns containing all possible combinations.
#' @export
#'
cdf.Beta <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) pbeta(q = at, shape1 = d$alpha, shape2 = d$beta, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "probability", drop = drop, elementwise = elementwise)
}

#' Determine quantiles of a Beta distribution
#'
#' `quantile()` is the inverse of `cdf()`.
#'
#' @inherit Beta examples
#' @inheritParams random.Beta
#'
#' @param probs A vector of probabilities.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{x} be evaluated
#'   at all elements of \code{probs} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{x} and \code{probs} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to \code{\link[stats]{qbeta}}.
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `probs` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(probs)` columns (if `drop = FALSE`). In case of a vectorized
#'   distribution object, a matrix with `length(probs)` columns containing all
#'   possible combinations.
#'
#' @importFrom rlang check_dots_used
#' @export
quantile.Beta <- function(x, probs, drop = TRUE, elementwise = NULL, ...) {
  check_dots_used()
  if (!length(x)) return(numeric())
  FUN <- function(at, d) qbeta(at, shape1 = d$alpha, shape2 = d$beta, ...)
  apply_dpqr(d = x, FUN = FUN, at = probs, type = "quantile", drop = drop, elementwise = elementwise)
}


#' Return the support of the Beta distribution
#'
#' @param d An `Beta` object created by a call to [Beta()].
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param ... Currently not used.
#'
#' @return A vector of length 2 with the minimum and maximum value of the support.
#'
#' @export
support.Beta <- function(d, drop = TRUE, ...) {
  min <- rep(0, length(d))
  max <- rep(1, length(d))
  make_support(min, max, d, drop = drop)
}

#' @exportS3Method
is_discrete.Beta <- function(d, ...) {
  setNames(rep.int(FALSE, length(d)), names(d))
}

#' @exportS3Method
is_continuous.Beta <- function(d, ...) {
  setNames(rep.int(TRUE, length(d)), names(d))
}

#' @rdname crps.distribution
#' @importFrom rlang check_dots_used
#' @exportS3Method scoringRules::crps Beta
crps.Beta <- function(y, x, drop = TRUE, elementwise = NULL, ...) {
  check_dots_used()
  if (!requireNamespace("scoringRules", quietly = TRUE)) NextMethod() ## nocov
  FUN <- function(at, d) scoringRules::crps_beta(y = at, shape1 = d$alpha, shape2 = d$beta)
  apply_dpqr(d = y, FUN = FUN, at = x, type = "crps", drop = drop, elementwise = elementwise)
}


# ---------------------------------------------------------------------------
# Beta: methods for score/hessian
# ---------------------------------------------------------------------------

# log f(x) = (alpha - 1) log(x) + (beta - 1) log(1 - x) - log B(alpha, beta)
#
# score:   d/d alpha = log(x)     - digamma(alpha) + digamma(alpha + beta)
#          d/d beta  = log(1 - x) - digamma(beta)  + digamma(alpha + beta)
# hessian: alpha       = trigamma(alpha + beta) - trigamma(alpha)
#          beta        = trigamma(alpha + beta) - trigamma(beta)
#          alpha:beta  = trigamma(alpha + beta)
#
# The Hessian does not depend on x, hence the observed and the expected
# Hessian are identical (for x in the support).

#' @rdname score-hessian
#' @name score-hessian
#' @usage NULL
#' @exportS3Method
score.Beta <- function(d, x, which = NULL, drop = TRUE, ...) {
  ## Calculating scores via the deriv2 method
  deriv2(d, x, which, order = 1L, drop = drop, ...)
}

#' @rdname score-hessian
#' @name score-hessian
#' @usage NULL
#' @exportS3Method
hessian.Beta <- function(d, x, which = NULL, drop = TRUE, expected = FALSE, ...) {
  stopifnot("argument 'expected' must be TRUE or FALSE" = isTRUE(expected) || isFALSE(expected))
  if (expected && (missing(x) || is.null(x))) x <- 0 # dummy

  ## Calculating Hessian via the deriv2 method
  deriv2(d, x, which = which, order = 2L, drop = drop, expected = expected, ...)
}

#' @exportS3Method
deriv2.Beta <- function(d, x, which = NULL, order = 1:2, drop = TRUE, expected = FALSE, cores = 1L, ...) {
  ## If order == 2 and expected == TRUE we allow x to be NULL or missing
  order <- unique(as.integer(order))
  if (identical(order, 2L) && isTRUE(expected) && (missing(x) || is.null(x))) x <- 0 # dummy

  n        <- max_length(d, x)
  expected <- as.logical(expected)[1L]

  stopifnot(
    "argument 'order' must evaluate to 1, 2, or 1:2" = length(order) > 0 && all(order %in% 1:2),
    "argument 'expected' must be TRUE or FALSE"      = isTRUE(expected) || isFALSE(expected)
  )

  ## Which derivatives to calculate, and the named lists to be filled
  deriv2 <- prep_deriv2_object(d = d, n = n, which = which, order = order)

  ## Recycle to length n; NaN for degenerate parameters (and NA stays NA),
  ## computed on the valid subset only to avoid warnings from digamma/trigamma
  x            <- rep_len(as.double(x), n)
  na           <- is.na(d$alpha) | is.na(d$beta)
  ok           <- !na & d$alpha > 0 & d$beta > 0 & is.finite(d$alpha) & is.finite(d$beta)
  ab           <- d$alpha + d$beta

  ## Replacing invalid parameters with missing values
  d$alpha[!ok] <- d$beta[!ok] <- ab[!ok] <- NaN
  d$alpha[na]  <- d$beta[na]  <- ab[na]  <- NA_real_

  fn <- function(FUN, z) { rval <- z; rval[ok] <- FUN(z[ok]); rval }

  ## Calculating scores if requested
  if (!is.null(deriv2$score)) {
    dg_ab <- fn(digamma, ab)
    ## 0 outside the support, x = NA stays NA
    out <- !is.na(x) & (x < 0 | x > 1)
    if (!is.null(deriv2$score$alpha)) {
      deriv2$score$alpha           <- log(pmax(x, 0)) - fn(digamma, d$alpha) + dg_ab
      deriv2$score$alpha[out & ok] <- 0
    }
    if (!is.null(deriv2$score$beta)) {
      deriv2$score$beta           <- log1p(-pmin(x, 1)) - fn(digamma, d$beta) + dg_ab
      deriv2$score$beta[out & ok] <- 0
    }
  }

  ## Calculating Hessian if requested (observed = expected inside the support)
  if (!is.null(deriv2$hessian)) {
    trigamma_ab <- fn(trigamma, ab)
    if (!expected) {
      ## Observed: NA for x = NA, 0 outside the support
      trigamma_ab <- trigamma_ab + 0 * x
      zero  <- !is.na(x) & (x < 0 | x > 1) & ok
    } else {
      zero  <- rep_len(FALSE, n)
    }
    if (!is.null(deriv2$hessian$alpha)) {
      deriv2$hessian$alpha       <- trigamma_ab - fn(trigamma, d$alpha)
      deriv2$hessian$alpha[zero] <- 0
    }
    if (!is.null(deriv2$hessian$beta)) {
      deriv2$hessian$beta       <- trigamma_ab - fn(trigamma, d$beta)
      deriv2$hessian$beta[zero] <- 0
    }
    if (!is.null(deriv2$hessian[["alpha:beta"]])) {
      deriv2$hessian[["alpha:beta"]]       <- trigamma_ab
      deriv2$hessian[["alpha:beta"]][zero] <- 0
    }
  }

  ## return score or hessian or list of both
  rval <- list()
  rval$score   <- prep_deriv2_return(deriv2$score,   deriv2$which$score,   drop = drop, distribution_names = names(d))
  rval$hessian <- prep_deriv2_return(deriv2$hessian, deriv2$which$hessian, drop = drop, distribution_names = names(d))

  if (length(rval) == 1L) rval <- rval[[1L]]
  return(rval)
}
