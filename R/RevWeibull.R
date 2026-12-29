#' Create a reversed Weibull distribution
#'
#' The reversed (or negated) Weibull distribution is a special case of the
#' `[GEV()]` distribution, obtained when the GEV shape parameter \eqn{\xi}
#' is negative.  It may be referred to as a type III extreme value
#' distribution.
#'
#' @param location The location (maximum) parameter \eqn{m}.
#'   `location` can be any real number.  Defaults to `0`.
#' @param scale The scale parameter \eqn{s}.
#'   `scale` can be any positive number.  Defaults to `1`.
#' @param shape The shape parameter \eqn{\alpha}.
#'   `shape` can be any positive number.  Defaults to `1`.
#'
#' @return A `RevWeibull` object.
#' @export
#'
#' @family continuous distributions
#'
#' @details
#'
#'   We recommend reading this documentation on
#'   <https://zeileis.github.io/distributions3/>, where the math
#'   will render with additional detail and much greater clarity.
#'
#'   In the following, let \eqn{X} be a reversed Weibull random variable with
#'   location parameter  `location` = \eqn{m}, scale parameter `scale` =
#'   \eqn{s}, and shape parameter `shape` = \eqn{\alpha}.
#'   An RevWeibull(\eqn{m, s, \alpha}) distribution is equivalent to a
#'   `\link{GEV}`(\eqn{m - s, s / \alpha, -1 / \alpha}) distribution.
#'
#'   If \eqn{X} has an RevWeibull(\eqn{m, \lambda, k}) distribution then
#'   \eqn{m - X} has a `\link{Weibull}`(\eqn{k, \lambda}) distribution,
#'   that is, a Weibull distribution with shape parameter \eqn{k} and scale
#'   parameter \eqn{\lambda}.
#'
#'   **Support**: \eqn{(-\infty, m)}.
#'
#'   **Mean**: \eqn{m + s\Gamma(1 + 1/\alpha)}.
#'
#'   **Median**: \eqn{m + s(\ln 2)^{1/\alpha}}{m + s(\ln 2)^(1/\alpha)}.
#'
#'   **Variance**:
#'   \eqn{s^2 [\Gamma(1 + 2 / \alpha) - \Gamma(1 + 1 / \alpha)^2]}.
#'
#'   **Probability density function (p.d.f)**:
#'
#'   \deqn{f(x) = \alpha s ^ {-1} [-(x - m) / s] ^ {\alpha - 1}%
#'         \exp\{-[-(x - m) / s] ^ {\alpha} \}}{%
#'        f(x) = (\alpha / s) [-(x - m) / s] ^ (\alpha - 1)%
#'         exp{-[-(x - m) / s] ^ \alpha}}
#'   for \eqn{x < m}.  The p.d.f. is 0 for \eqn{x \geq m}{x >= m}.
#'
#'   **Cumulative distribution function (c.d.f)**:
#'
#'   \deqn{F(x) = \exp\{-[-(x - m) / s] ^ {\alpha} \}}{%
#'        F(x) = exp{-[-(x - m) / s] ^ \alpha}}
#'   for \eqn{x < m}.  The c.d.f. is 1 for \eqn{x \geq m}{x >= m}.
#'
#' @examples
#'
#' set.seed(27)
#'
#' X <- RevWeibull(1, 2)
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
#' cdf(X, quantile(X, 0.7))
#' quantile(X, cdf(X, 0.7))
RevWeibull <- function(location = 0, scale = 1, shape = 1) {
  if (!is.numeric(location)) location <- as.numeric(location)
  if (!is.numeric(scale))    scale    <- as.numeric(scale)
  if (!is.numeric(shape))    shape    <- as.numeric(shape)

  stopifnot(
    "parameter lengths do not match (only scalars are allowed to be recycled)" =
      length(location) == length(scale) & length(location) == length(shape) |
        sum(c(length(location) == 1, length(scale) == 1, length(shape) == 1)) >= 2 |
        length(location) == length(scale) & length(shape) == 1 |
        length(location) == length(shape) & length(scale) == 1 |
        length(scale) == length(shape) & length(location) == 1,
    "parameter 'scale' must be in (0, Inf]" = all(scale > 0, na.rm = TRUE),
    "parameter 'shape' must be in (0, Inf]" = all(shape > 0, na.rm = TRUE)
  )

  d <- data.frame(location = location, scale = scale, shape = shape)
  class(d) <- c("RevWeibull", "distribution")
  d
}

#' @importFrom rlang check_dots_used
#' @export
mean.RevWeibull <- function(x, ...) {
  check_dots_used()
  if (!length(x)) return(numeric())
  rval <- x$location - x$scale * gamma(1 + 1 / x$shape)
  setNames(rval, names(x))
}

#' @export
variance.RevWeibull <- function(x, ...) {
  rval <- x$scale^2 * (gamma(1 + 2 / x$shape) - gamma(1 + 1 / x$shape)^2)
  setNames(rval, names(x))
}

#' @export
skewness.RevWeibull <- function(x, ...) {
  g1 <- gamma(1 + 1 / x$shape)
  g2 <- gamma(1 + 2 / x$shape)
  g3 <- gamma(1 + 3 / x$shape)
  v  <- g2 - g1^2
  setNames(-(g3 - 3 * g1 * g2 + 2 * g1^3) / v^(3 / 2), names(x))
}

#' @export
kurtosis.RevWeibull <- function(x, ...) {
  g1 <- gamma(1 + 1 / x$shape)
  g2 <- gamma(1 + 2 / x$shape)
  g3 <- gamma(1 + 3 / x$shape)
  g4 <- gamma(1 + 4 / x$shape)
  v <- g2 - g1^2
  mu4 <- g4 - 4 * g1 * g3 + 6 * g1^2 * g2 - 3 * g1^4
  setNames(mu4 / v^2 - 3, names(x))
}

#' Draw a random sample from an RevWeibull distribution
#'
#' @inherit RevWeibull examples
#'
#' @param x A `RevWeibull` object created by a call to [RevWeibull()].
#' @param n The number of samples to draw. Defaults to `1L`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param ... Unused. Unevaluated arguments will generate a warning to
#'   catch mispellings or other possible errors.
#'
#' @return In case of a single distribution object or `n = 1`, either a numeric
#'   vector of length `n` (if `drop = TRUE`, default) or a `matrix` with `n` columns
#'   (if `drop = FALSE`).
#' @export
#'
random.RevWeibull <- function(x, n = 1L, drop = TRUE, ...) {
  n <- make_positive_integer(n)
  if (n == 0L) {
    return(numeric(0L))
  }

  # Convert to the GEV parameterisation
  FUN <- function(at, d) {
    loc <- d$location - d$scale
    scale <- d$scale / d$shape
    shape <- -1 / d$shape
    revdbayes::rgev(n = at, loc = loc, scale = scale, shape = shape)
  }
  apply_dpqr(d = x, FUN = FUN, at = n, type = "random", drop = drop)
}

#' Evaluate the probability mass function of an RevWeibull distribution
#'
#' @inherit RevWeibull examples
#'
#' @param d A `RevWeibull` object created by a call to [RevWeibull()].
#' @param x A vector of elements whose probabilities you would like to
#'   determine given the distribution `d`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{d} be evaluated
#'   at all elements of \code{x} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{d} and \code{x} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to \code{\link[revdbayes]{dgev}}.
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `probs` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(x)` columns (if `drop = FALSE`). In case of a vectorized distribution
#'   object, a matrix with `length(x)` columns containing all possible combinations.
#' @export
#'
pdf.RevWeibull <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  # Convert to the GEV parameterisation
  FUN <- function(at, d) {
    loc <- d$location - d$scale
    scale <- d$scale / d$shape
    shape <- -1 / d$shape
    revdbayes::dgev(x = at, loc = loc, scale = scale, shape = shape, ...)
  }
  apply_dpqr(d = d, FUN = FUN, at = x, type = "density", drop = drop, elementwise = elementwise)
}

#' @rdname pdf.RevWeibull
#' @export
#'
log_pdf.RevWeibull <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  # Convert to the GEV parameterisation
  FUN <- function(at, d) {
    loc <- d$location - d$scale
    scale <- d$scale / d$shape
    shape <- -1 / d$shape
    revdbayes::dgev(x = at, loc = loc, scale = scale, shape = shape, log = TRUE)
  }
  apply_dpqr(d = d, FUN = FUN, at = x, type = "logLik", drop = drop, elementwise = elementwise)
}

#' Evaluate the cumulative distribution function of an RevWeibull distribution
#'
#' @inherit RevWeibull examples
#'
#' @param d A `RevWeibull` object created by a call to [RevWeibull()].
#' @param x A vector of elements whose cumulative probabilities you would
#'   like to determine given the distribution `d`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{d} be evaluated
#'   at all elements of \code{x} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{d} and \code{x} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to \code{\link[revdbayes]{pgev}}.
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `probs` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(x)` columns (if `drop = FALSE`). In case of a vectorized distribution
#'   object, a matrix with `length(x)` columns containing all possible combinations.
#' @export
#'
cdf.RevWeibull <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  # Convert to the GEV parameterisation
  FUN <- function(at, d) {
    loc <- d$location - d$scale
    scale <- d$scale / d$shape
    shape <- -1 / d$shape
    revdbayes::pgev(q = at, loc = loc, scale = scale, shape = shape, ...)
  }
  apply_dpqr(d = d, FUN = FUN, at = x, type = "probability", drop = drop, elementwise = elementwise)
}

#' Determine quantiles of a RevWeibull distribution
#'
#' `quantile()` is the inverse of `cdf()`.
#'
#' @inherit RevWeibull examples
#' @inheritParams random.RevWeibull
#'
#' @param probs A vector of probabilities.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{x} be evaluated
#'   at all elements of \code{probs} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{x} and \code{probs} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to \code{\link[revdbayes]{qgev}}.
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
quantile.RevWeibull <- function(x, probs, drop = TRUE, elementwise = NULL, ...) {
  check_dots_used()
  if (!length(x)) return(numeric())
  # Convert to the GEV parameterisation
  FUN <- function(at, d) {
    loc <- d$location - d$scale
    scale <- d$scale / d$shape
    shape <- -1 / d$shape
    revdbayes::qgev(p = at, loc = loc, scale = scale, shape = shape, ...)
  }
  apply_dpqr(d = x, FUN = FUN, at = probs, type = "quantile", drop = drop, elementwise = elementwise)
}

#' Return the support of the RevWeibull distribution
#'
#' @param d An `RevWeibull` object created by a call to [RevWeibull()].
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param ... Currently not used.
#'
#' @return A vector of length 2 with the minimum and maximum value of the support.
#'
#' @export
support.RevWeibull <- function(d, drop = TRUE, ...) {
  min <- rep(-Inf, length(d))
  max <- d$location
  make_support(min, max, d, drop = drop)
}

#' @exportS3Method
is_discrete.RevWeibull <- function(d, ...) {
  setNames(rep.int(FALSE, length(d)), names(d))
}

#' @exportS3Method
is_continuous.RevWeibull <- function(d, ...) {
  setNames(rep.int(TRUE, length(d)), names(d))
}

# ---------------------------------------------------------------------------
# RevWeibull: methods for score/hessian (documented on ?score-hessian for now)
# ---------------------------------------------------------------------------
#
# With m = location, lambda = scale, k = shape, y = (m - x) / lambda,
# w = log(y) and t = y^k (t ~ Exp(1) if X ~ RevWeibull), the log-density on
# the support (y > 0) is
#
#   log f(x) = log(k) - log(lambda) + (k - 1) * w - t.
#
# Score:
#
#   location = (k - 1 - k * t) / (lambda * y)
#   scale    = k * (t - 1) / lambda
#   shape    = 1 / k + w * (1 - t)
#
# Observed Hessian:
#
#   location       = (1 - k) * (1 + k * t) / (lambda * y)^2
#   scale          = k * (1 - t - k * t) / lambda^2
#   shape          = -1 / k^2 - w^2 * t
#   location:scale = k^2 * t / (lambda^2 * y)
#   location:shape = (1 - t - k * t * w) / (lambda * y)
#   scale:shape    = (t - 1 + k * t * w) / lambda
#
# Expected Hessian (from E[t^b] = Gamma(1 + b), E[t log(t)] = digamma(2),
# E[t log(t)^2] = digamma(2)^2 + trigamma(2); a = 1 - 1 / k, gamma = Euler's
# constant):
#
#   location       = -(k - 1)^2 * Gamma(1 - 2 / k) / lambda^2      (k > 2)
#   scale          = -k^2 / lambda^2
#   shape          = -((1 - gamma)^2 + pi^2 / 6) / k^2
#   location:scale = k^2 * Gamma(2 - 1 / k) / lambda^2             (k > 1/2)
#   location:shape = Gamma(a) * (1 - a * (1 + digamma(1 + a))) / lambda   (k > 1)
#   scale:shape    = (1 - gamma) / lambda
#
# Outside the given ranges of k the expectation diverges and the limit is
# returned: location is +Inf for k < 1, 0 for k = 1 (the observed value is
# identically 0) and -Inf for 1 < k <= 2; location:scale is +Inf for
# k <= 1/2 and location:shape is +Inf for k <= 1.

#' @rdname score-hessian
#' @name score-hessian
#' @usage NULL
#' @exportS3Method
score.RevWeibull <- function(d, x, which = NULL, drop = TRUE, ...) {
  ## Calculating scores via the deriv2 method
  deriv2(d, x, which, order = 1L, drop = drop, ...)
}

#' @rdname score-hessian
#' @name score-hessian
#' @usage NULL
#' @exportS3Method
hessian.RevWeibull <- function(d, x, which = NULL, drop = TRUE, expected = FALSE, ...) {
  stopifnot("argument 'expected' must be TRUE or FALSE" = isTRUE(expected) || isFALSE(expected))
  if (expected && (missing(x) || is.null(x))) x <- 0 # dummy

  ## Calculating Hessian via the deriv2 method
  deriv2(d, x, which = which, order = 2L, drop = drop, expected = expected, ...)
}

## Expected Hessian at scale = 1 for the requested elements 'which'
## (names as used by prep_deriv2_object(), e.g. "location", "location:scale")
revweibull_expected_hessian <- function(k, which) {
  eg <- -digamma(1)

  ## Evaluate FUN(k) where k > kmin, else the (signed) limit; avoids
  ## warnings from gamma() at its poles; NA stays NA
  fill <- function(FUN, kmin, limit) {
    rval <- rep_len(NA_real_, length(k))
    ok   <- which(k > kmin)
    rval[ok] <- FUN(k[ok])
    rval[which(k <= kmin)] <- limit(k[which(k <= kmin)])
    rval
  }

  lapply(setNames(which, which), function(par) switch(par,
    "location"       = fill(function(k) -(k - 1)^2 * gamma(1 - 2 / k), 2,
                            function(k) ifelse(k == 1, 0, ifelse(k < 1, Inf, -Inf))),
    "scale"          = -k^2,
    "shape"          = -((1 - eg)^2 + pi^2 / 6) / k^2,
    "location:scale" = fill(function(k) k^2 * gamma(2 - 1 / k), 0.5, function(k) Inf + 0 * k),
    "location:shape" = fill(function(k) {
                              a <- 1 - 1 / k
                              gamma(a) * (1 - a * (1 + digamma(1 + a)))
                            }, 1, function(k) Inf + 0 * k),
    "scale:shape" = (1 - eg) + 0 * k))
}

## Score and observed Hessian at the upper end point x = location (y = 0), as
## the limits for y -> 0+ (k = shape, lambda = scale) The direct formulas give
## 0 / 0 or 0 * Inf there.
## For k = 1 the density is finite at the end point and the location
## derivatives are the one-sided derivatives from inside the support (location
## score -1 / lambda, location:location 0, location:scale 1 / lambda^2).
revweibull_endpoint <- function(par, scale, lambda, hessian = FALSE) {
  if (!hessian) {
    switch(par,
      "location" = ifelse(scale < 1, -Inf, ifelse(scale == 1, -1 / lambda, Inf)),
      "scale"    = -scale / lambda,
      "shape"    = -Inf + 0 * scale)
  } else {
    switch(par,
      "location"       = ifelse(scale < 1, Inf, ifelse(scale == 1, 0, -Inf)),
      "scale"          = scale / lambda^2,
      "shape"          = -1 / scale^2,
      "location:scale" = ifelse(scale < 1, Inf, ifelse(scale == 1, 1 / lambda^2, 0)),
      "location:shape" = Inf + 0 * scale,
      "scale:shape"    = -1 / lambda)
  }
}

#' @exportS3Method
deriv2.RevWeibull <- function(d, x, which = NULL, order = 1:2, drop = TRUE, expected = FALSE, cores = 1L, ...) {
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
  obs    <- !is.null(deriv2$hessian) && !expected # observed Hessian required?

  ## Quantities depending on x, shared by score and observed Hessian
  if (!is.null(deriv2$score) || obs) {
    y   <- rep_len((d$location - as.double(x)) / d$scale, n)
    ## Above the support: dummy y = 1 (avoids warnings), result set to 0 below
    out <- which(y < 0)
    y[out] <- 1
    w   <- log(y)
    t   <- y^d$shape
    ## Upper end point x = location: limits, see revweibull_endpoint()
    end <- which(y == 0)
  }

  ## Calculating scores if requested
  for (par in names(deriv2$score)) {
    rval <- switch(par,
      "location" = (d$shape - 1 - d$shape * t) / (d$scale * y),
      "scale"    = d$shape * (t - 1) / d$scale,
      "shape"    = 1 / d$shape + w * (1 - t))
    rval[out] <- 0
    if (length(end)) rval[end] <- revweibull_endpoint(par, d$shape[end], d$lambda[end])
    deriv2$score[[par]] <- rval
  }

  ## Calculating Hessian if requested
  if (obs) {
    for (par in names(deriv2$hessian)) {
      rval <- switch(par,
        "location"       = (1 - d$shape) * (1 + d$shape * t) / (d$scale * y)^2,
        "scale"          = d$shape * (1 - t - d$shape * t) / d$scale^2,
        "shape"          = -1 / d$shape^2 - w^2 * t,
        "location:scale" = d$shape^2 * t / (d$scale^2 * y),
        "location:shape" = (1 - t - d$shape * t * w) / (d$scale * y),
        "scale:shape"    = (t - 1 + d$shape * t * w) / d$scale)
      rval[out] <- 0
      if (length(end)) rval[end] <- revweibull_endpoint(par, d$shape[end], d$lambda[end], hessian = TRUE)
      deriv2$hessian[[par]] <- rval
    }
  } else if (!is.null(deriv2$hessian)) {
    ## Expected Hessian (at scale = 1), scaled, recycled to length n
    eh <- revweibull_expected_hessian(d$shape, names(deriv2$hessian))
    for (par in names(eh)) {
      scale <- switch(par, "shape" = 1, "location:shape" = , "scale:shape" = d$scale, d$scale^2)
      deriv2$hessian[[par]] <- rep_len(eh[[par]] / scale, n)
    }
  }

  ## return score or hessian or list of both
  rval <- list()
  rval$score   <- prep_deriv2_return(deriv2$score,   deriv2$which$score,   drop = drop, distribution_names = names(d))
  rval$hessian <- prep_deriv2_return(deriv2$hessian, deriv2$which$hessian, drop = drop, distribution_names = names(d))

  if (length(rval) == 1L) rval <- rval[[1L]]
  return(rval)
}
