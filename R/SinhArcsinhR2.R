#' Create a Sinh-Arcsinh distribution (SHASHo2 parameterization)
#'
#' The sinh-arcsinh distribution of Jones and Pewsey (2009) in the
#' \code{SHASHo2} parameterization of \pkg{gamlss.dist}. It is the same
#' distribution as [SinhArcsinhR()] (\code{SHASHo}), with the scale
#' `sigma * tau` here corresponding to `sigma` there. Here `sigma` is
#' (approximately) the scale of the center of the distribution, whatever
#' `tau` is, so `sigma` and `tau` are much less correlated than in
#' [SinhArcsinhR()], which is useful in regression models. Using `nu = 0` and
#' `tau = 1` results in a normal distribution with mean `mu` and standard
#' deviation `sigma`.
#'
#' @param mu The location parameter, written \eqn{\mu} in textbooks.
#'   Can be any real number. Defaults to `0`.
#' @param sigma The scale parameter, written \eqn{\sigma} in textbooks.
#'   Can be any positive number. Defaults to `1`.
#' @param nu The skewness parameter \eqn{\nu}. Can be any real number;
#'   `nu > 0` gives a right-skewed and `nu < 0` a left-skewed distribution.
#'   Defaults to `0` (symmetric).
#' @param tau The tail weight parameter \eqn{\tau}. Can be any positive number;
#'   `tau < 1` gives heavier and `tau > 1` lighter tails than the normal
#'   distribution. Defaults to `1`.
#'
#' @return A `SinhArcsinhR2` object.
#'
#' @references Jones MC, Pewsey A (2009). \dQuote{Sinh-Arcsinh Distributions.}
#'   \emph{Biometrika}, \bold{96}(4), 761--780.
#'   \doi{10.1093/biomet/asp053}
#'
#' @details
#'
#'   We recommend reading this documentation on
#'   <https://zeileis.github.io/distributions3/>, where the math
#'   will render with additional detail and much greater clarity.
#'
#'   In the following, let \eqn{X} be a sinh-arcsinh random variable with
#'   location `mu` = \eqn{\mu}, scale `sigma` = \eqn{\sigma}, skewness
#'   `nu` = \eqn{\nu}, and tail weight `tau` = \eqn{\tau}. Then
#'   \eqn{X = \mu + \sigma \tau \sinh((\operatorname{asinh}(Z) + \nu)/\tau)}{X = mu + sigma * tau * sinh((asinh(Z) + nu) / tau)}
#'   with \eqn{Z} standard normal.
#'
#'   This is the \code{SHASHo2} distribution of \pkg{gamlss.dist} with the
#'   same parameter names. All methods reparameterize internally to
#'   `SinhArcsinhR(mu, sigma * tau, nu, tau)` (\code{SHASHo}, the original
#'   parameterization of Jones and Pewsey, 2009, with
#'   \eqn{\epsilon = \nu}{epsilon = nu} and \eqn{\delta = \tau}{delta = tau}).
#'   It is a different distribution from [SinhArcsinh()]
#'   (\code{SHASH} in \pkg{gamlss.dist}, Jones 2005).
#'
#'   **Support**: \eqn{R}, the set of all real numbers
#'
#'   **Probability density function (p.d.f)**:
#'
#'   \deqn{
#'     f(x) = \frac{\cosh(a)}{\sigma \sqrt{1 + z^2}} \, \phi(\sinh(a))
#'   }{
#'     f(x) = cosh(a) / (sigma * sqrt(1 + z^2)) * phi(sinh(a))
#'   }
#'
#'   where \eqn{z = (x - \mu)/(\sigma \tau)}{z = (x - mu) / (sigma * tau)},
#'   \eqn{a = \tau \operatorname{asinh}(z) - \nu}{a = tau * asinh(z) - nu}, and
#'   \eqn{\phi} is the standard normal p.d.f.
#'
#'   **Cumulative distribution function (c.d.f)**: \eqn{F(x) = \Phi(\sinh(a))}{F(x) = Phi(sinh(a))}
#'
#'   **Quantile function**:
#'
#'   \deqn{
#'     Q(p) = \mu + \sigma \tau \sinh\left(\frac{\operatorname{asinh}(\Phi^{-1}(p)) + \nu}{\tau}\right)
#'   }{
#'     Q(p) = mu + sigma * tau * sinh((asinh(Phi^-1(p)) + nu) / tau)
#'   }
#'
#'   **Moments**: as for [SinhArcsinhR()], with \eqn{S = (X - \mu)/(\sigma \tau)}{S = (X - mu) / (sigma * tau)}.
#'
#'   **Score and Hessian**: analytic, see [SinhArcsinhR()]. Here the
#'   \eqn{\tau}{tau} score is computed in a form without cancellation near
#'   \eqn{x = \mu}{x = mu}.
#'
#' @examples
#'
#' X <- SinhArcsinhR2(mu = 2, sigma = 1, nu = 0.5, tau = 0.7)
#' X
#' mean(X)
#' variance(X)
#' pdf(X, 3)
#' cdf(X, 3)
#' quantile(X, 0.7)
#'
#' ## Same law as SinhArcsinhR() with scale sigma * tau
#' Y <- SinhArcsinhR(mu = 2, sigma = 1 * 0.7, nu = 0.5, tau = 0.7)
#' all.equal(pdf(X, 3), pdf(Y, 3))
#'
#' score(X, 3)
#' hessian(X, 3)
#'
#' @family continuous distributions
#' @export
SinhArcsinhR2 <- function(mu = 0, sigma = 1, nu = 0, tau = 1) {
  if (!is.numeric(mu))    mu    <- as.numeric(mu)
  if (!is.numeric(sigma)) sigma <- as.numeric(sigma)
  if (!is.numeric(nu))    nu    <- as.numeric(nu)
  if (!is.numeric(tau))   tau   <- as.numeric(tau)

  n <- c(mu = length(mu), sigma = length(sigma), nu = length(nu), tau = length(tau))
  stopifnot(
    "parameter lengths do not match (only scalars are allowed to be recycled)" =
      all(n == n[[1L]]) || all(n == max(n) | n == 1L),
    "parameter 'sigma' must be in (0, Inf)" = all(sigma > 0, na.rm = TRUE),
    "parameter 'tau' must be in (0, Inf)"   = all(tau > 0, na.rm = TRUE)
  )

  d <- data.frame(mu = mu, sigma = sigma, nu = nu, tau = tau)
  class(d) <- c("SinhArcsinhR2", "distribution")
  d
}


#' @importFrom rlang check_dots_used
#' @export
mean.SinhArcsinhR2 <- function(x, ...) {
  check_dots_used()
  rval <- sinharcsinhr_moments(x$mu, x$sigma * x$tau, x$nu, x$tau, type = "mean")
  setNames(rval, names(x))
}

#' @export
variance.SinhArcsinhR2 <- function(x, ...) {
  rval <- sinharcsinhr_moments(x$mu, x$sigma * x$tau, x$nu, x$tau, type = "variance")
  setNames(rval, names(x))
}

#' @export
skewness.SinhArcsinhR2 <- function(x, ...) {
  rval <- sinharcsinhr_moments(x$mu, x$sigma * x$tau, x$nu, x$tau, type = "skewness")
  setNames(rval, names(x))
}

#' @export
kurtosis.SinhArcsinhR2 <- function(x, ...) {
  rval <- sinharcsinhr_moments(x$mu, x$sigma * x$tau, x$nu, x$tau, type = "kurtosis")
  setNames(rval, names(x))
}


#' Draw a random sample from a sinh-arcsinh distribution (SHASHo2 parameterization)
#'
#' @inherit SinhArcsinhR2 examples
#'
#' @param x A `SinhArcsinhR2` object created by a call to [SinhArcsinhR2()].
#' @param n The number of samples to draw. Defaults to `1L`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param cores `NULL` (default, one thread) or a positive integer, the number
#'   of OpenMP threads used by the C code (see [dsinharcsinhr()]).
#' @param ... Unused. Unevaluated arguments will generate a warning to
#'   catch mispellings or other possible errors.
#'
#' @return In case of a single distribution object or `n = 1`, either a numeric
#'   vector of length `n` (if `drop = TRUE`, default) or a `matrix` with `n` columns
#'   (if `drop = FALSE`).
#'
#' @export
random.SinhArcsinhR2 <- function(x, n = 1L, drop = TRUE, cores = NULL, ...) {
  n <- make_positive_integer(n)
  if (n == 0L) return(numeric(0L))
  FUN <- function(at, d) rsinharcsinhr(n = at, mu = d$mu, sigma = d$sigma * d$tau, nu = d$nu, tau = d$tau, cores = cores)
  apply_dpqr(d = x, FUN = FUN, at = n, type = "random", drop = drop)
}


#' Evaluate the probability density function of a sinh-arcsinh distribution (SHASHo2 parameterization)
#'
#' @inherit SinhArcsinhR2 examples
#'
#' @param d A `SinhArcsinhR2` object created by a call to [SinhArcsinhR2()].
#' @param x A vector of elements whose probabilities you would like to
#'   determine given the distribution `d`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{d} be evaluated
#'   at all elements of \code{x} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{d} and \code{x} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param cores `NULL` (default, one thread) or a positive integer, the number
#'   of OpenMP threads used by the C code (see [dsinharcsinhr()]).
#' @param ... Arguments to be passed to [dsinharcsinhr()].
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `x` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(x)` columns (if `drop = FALSE`).
#'
#' @export
pdf.SinhArcsinhR2 <- function(d, x, drop = TRUE, elementwise = NULL, cores = NULL, ...) {
  FUN <- function(at, d) dsinharcsinhr(x = at, mu = d$mu, sigma = d$sigma * d$tau, nu = d$nu, tau = d$tau, cores = cores, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "density", drop = drop, elementwise = elementwise)
}

#' @rdname pdf.SinhArcsinhR2
#' @export
log_pdf.SinhArcsinhR2 <- function(d, x, drop = TRUE, elementwise = NULL, cores = NULL, ...) {
  FUN <- function(at, d) dsinharcsinhr(x = at, mu = d$mu, sigma = d$sigma * d$tau, nu = d$nu, tau = d$tau, log = TRUE, cores = cores)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "logLik", drop = drop, elementwise = elementwise)
}


#' Evaluate the cumulative distribution function of a sinh-arcsinh distribution (SHASHo2 parameterization)
#'
#' @inherit SinhArcsinhR2 examples
#'
#' @param d A `SinhArcsinhR2` object created by a call to [SinhArcsinhR2()].
#' @param x A vector of elements whose cumulative probabilities you would
#'   like to determine given the distribution `d`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{d} be evaluated
#'   at all elements of \code{x} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{d} and \code{x} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param cores `NULL` (default, one thread) or a positive integer, the number
#'   of OpenMP threads used by the C code (see [dsinharcsinhr()]).
#' @param ... Arguments to be passed to [psinharcsinhr()], e.g.,
#'   `lower.tail` or `log.p`.
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `x` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(x)` columns (if `drop = FALSE`).
#'
#' @export
cdf.SinhArcsinhR2 <- function(d, x, drop = TRUE, elementwise = NULL, cores = NULL, ...) {
  FUN <- function(at, d) psinharcsinhr(q = at, mu = d$mu, sigma = d$sigma * d$tau, nu = d$nu, tau = d$tau, cores = cores, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "probability", drop = drop, elementwise = elementwise)
}


#' Determine quantiles of a sinh-arcsinh distribution (SHASHo2 parameterization)
#'
#' `quantile()` is the inverse of `cdf()`.
#'
#' @inherit SinhArcsinhR2 examples
#' @inheritParams random.SinhArcsinhR2
#'
#' @param probs A vector of probabilities.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{x} be evaluated
#'   at all elements of \code{probs} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{x} and \code{probs} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to [qsinharcsinhr()], e.g.,
#'   `lower.tail` or `log.p`.
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `probs` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(probs)` columns (if `drop = FALSE`).
#'
#' @export
quantile.SinhArcsinhR2 <- function(x, probs, drop = TRUE, elementwise = NULL, cores = NULL, ...) {
  check_dots_used()
  if (!length(x)) return(numeric())
  FUN <- function(at, d) qsinharcsinhr(p = at, mu = d$mu, sigma = d$sigma * d$tau, nu = d$nu, tau = d$tau, cores = cores, ...)
  apply_dpqr(d = x, FUN = FUN, at = probs, type = "quantile", drop = drop, elementwise = elementwise)
}


#' Return the support of the sinh-arcsinh distribution (SHASHo2 parameterization)
#'
#' @param d A `SinhArcsinhR2` object created by a call to [SinhArcsinhR2()].
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param ... Currently not used.
#'
#' @return A vector of length 2 with the minimum and maximum value of the support.
#'
#' @export
support.SinhArcsinhR2 <- function(d, drop = TRUE, ...) {
  rlang::check_dots_used()
  min <- rep(-Inf, length(d))
  max <- rep(Inf, length(d))
  make_support(min, max, d, drop = drop)
}

#' @exportS3Method
is_discrete.SinhArcsinhR2 <- function(d, ...) {
  rlang::check_dots_used()
  setNames(rep.int(FALSE, length(d)), names(d))
}

#' @exportS3Method
is_continuous.SinhArcsinhR2 <- function(d, ...) {
  rlang::check_dots_used()
  setNames(rep.int(TRUE, length(d)), names(d))
}


# ---------------------------------------------------------------------------
# Score and hessian (C code, src/deriv_SinhArcsinhR.c, same kernel as
# SinhArcsinhR plus the chain rule for the scale sigma * tau)
# ---------------------------------------------------------------------------

#' @rdname score-hessian
#' @name score-hessian
#' @usage NULL
#' @exportS3Method
score.SinhArcsinhR2 <- function(d, x, which = NULL, drop = TRUE, ...) {
  deriv2(d, x, which, order = 1L, drop = drop, ...)
}

#' @rdname score-hessian
#' @name score-hessian
#' @usage NULL
#' @exportS3Method
hessian.SinhArcsinhR2 <- function(d, x, which = NULL, drop = TRUE, expected = FALSE, ...) {
  stopifnot("argument 'expected' must be TRUE or FALSE" = isTRUE(expected) || isFALSE(expected))
  if (expected && (missing(x) || is.null(x))) x <- 0 # dummy, not used
  deriv2(d, x, which = which, order = 2L, drop = drop, expected = expected, ...)
}
