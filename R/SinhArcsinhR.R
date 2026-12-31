#' Create a Sinh-Arcsinh distribution (SHASHo parameterization)
#'
#' The sinh-arcsinh distribution of Jones and Pewsey (2009) is a four-parameter
#' distribution on the real line that generalizes the normal distribution by
#' a location `mu`, a scale `sigma`, a skewness parameter `nu`, and a tail
#' weight parameter `tau`. Using `nu = 0` and `tau = 1` results in a normal
#' distribution with mean `mu` and standard deviation `sigma`.
#' `SinhArcsinhR()` uses the original parameterization of Jones and Pewsey
#' (2009), \code{SHASHo} in \pkg{gamlss.dist}. [SinhArcsinhR2()]
#' (\code{SHASHo2}) is the same distribution with the scale divided by
#' `tau`, which makes `sigma` and `tau` much less correlated and is
#' usually the better choice in regression models.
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
#' @return A `SinhArcsinhR` object.
#'
#' @references Jones MC, Pewsey A (2009). \dQuote{Sinh-Arcsinh Distributions.}
#'   \emph{Biometrika}, \bold{96}(4), 761--780.
#'   \doi{10.1093/biomet/asp053}
#'
#'   Rigby RA, Stasinopoulos DM, Heller GZ, De Bastiani F (2019).
#'   \emph{Distributions for Modeling Location, Scale, and Shape: Using GAMLSS in R.}
#'   Chapman and Hall/CRC. \doi{10.1201/9780429298547}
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
#'   \eqn{X = \mu + \sigma \sinh((\operatorname{asinh}(Z) + \nu)/\tau)}{X = mu + sigma * sinh((asinh(Z) + nu) / tau)}
#'   with \eqn{Z} standard normal. In the notation of Jones and Pewsey (2009),
#'   \eqn{\epsilon = \nu}{epsilon = nu} and \eqn{\delta = \tau}{delta = tau}.
#'
#'   This is the \code{SHASHo} distribution of \pkg{gamlss.dist} with the
#'   same parameter names. It is the same law as
#'   `SinhArcsinhR2(mu, sigma / tau, nu, tau)` (\code{SHASHo2} in
#'   \pkg{gamlss.dist}). Note that `sigma` and `tau` are strongly correlated
#'   here (the center of the distribution has scale about
#'   \eqn{\sigma/\tau}{sigma/tau}); for regression models,
#'   [SinhArcsinhR2()] is usually the better choice.
#'   It is a different distribution from [SinhArcsinh()]
#'   (\code{SHASH} in \pkg{gamlss.dist}, Jones 2005), which controls the
#'   two tails separately.
#'
#'   **Support**: \eqn{R}, the set of all real numbers
#'
#'   **Probability density function (p.d.f)**:
#'
#'   \deqn{
#'     f(x) = \frac{\tau \cosh(a)}{\sigma \sqrt{1 + z^2}} \, \phi(\sinh(a))
#'   }{
#'     f(x) = tau * cosh(a) / (sigma * sqrt(1 + z^2)) * phi(sinh(a))
#'   }
#'
#'   where \eqn{z = (x - \mu)/\sigma}{z = (x - mu) / sigma},
#'   \eqn{a = \tau \operatorname{asinh}(z) - \nu}{a = tau * asinh(z) - nu}, and
#'   \eqn{\phi} is the standard normal p.d.f.
#'
#'   **Cumulative distribution function (c.d.f)**:
#'
#'   \deqn{
#'     F(x) = \Phi(\sinh(a))
#'   }{
#'     F(x) = Phi(sinh(a))
#'   }
#'
#'   **Quantile function**:
#'
#'   \deqn{
#'     Q(p) = \mu + \sigma \sinh\left(\frac{\operatorname{asinh}(\Phi^{-1}(p)) + \nu}{\tau}\right)
#'   }{
#'     Q(p) = mu + sigma * sinh((asinh(Phi^-1(p)) + nu) / tau)
#'   }
#'
#'   **Moments**: With \eqn{S = (X - \mu)/\sigma}{S = (X - mu) / sigma} and
#'   \eqn{P_q = e^{1/4} (8 \pi)^{-1/2} \{K_{(q+1)/2}(1/4) + K_{(q-1)/2}(1/4)\}}{P_q = exp(1/4) / sqrt(8 pi) * (K_((q+1)/2)(1/4) + K_((q-1)/2)(1/4))},
#'   where \eqn{K} is the modified Bessel function of the second kind,
#'   the raw moments of \eqn{S} are (Jones and Pewsey 2009)
#'
#'   \deqn{E(S) = \sinh(\nu/\tau) P_{1/\tau}}{E(S) = sinh(nu/tau) P_(1/tau)}
#'   \deqn{E(S^2) = \{\cosh(2\nu/\tau) P_{2/\tau} - 1\}/2}{E(S^2) = (cosh(2 nu/tau) P_(2/tau) - 1) / 2}
#'   \deqn{E(S^3) = \{\sinh(3\nu/\tau) P_{3/\tau} - 3 \sinh(\nu/\tau) P_{1/\tau}\}/4}{E(S^3) = (sinh(3 nu/tau) P_(3/tau) - 3 sinh(nu/tau) P_(1/tau)) / 4}
#'   \deqn{E(S^4) = \{\cosh(4\nu/\tau) P_{4/\tau} - 4 \cosh(2\nu/\tau) P_{2/\tau} + 3\}/8}{E(S^4) = (cosh(4 nu/tau) P_(4/tau) - 4 cosh(2 nu/tau) P_(2/tau) + 3) / 8}
#'
#'   from which mean, variance, skewness, and (excess) kurtosis follow. All
#'   moments exist for every \eqn{\tau > 0}, but they grow extremely fast as
#'   \eqn{\tau \to 0}{tau -> 0}: below \eqn{\tau \approx 0.015}{tau = 0.015}
#'   the kurtosis, and below \eqn{\tau \approx 0.01}{tau = 0.01} also the
#'   skewness, exceed the double range (`NaN`), and the variance becomes `Inf`.
#'
#'   **Score and Hessian**: `score()` and `hessian()` are analytic. The
#'   expected Hessian (`hessian(..., expected = TRUE)`) is computed by
#'   numerical integration over \eqn{\operatorname{asinh}(Z)}{asinh(Z)}, which
#'   is accurate to about 1e-10.
#'
#' @examples
#'
#' ## SinhArcsinhR() by default uses nu = 0, tau = 1 which
#' ## results in the standard normal distribution
#' X <- SinhArcsinhR()
#' X
#' pdf(X, -1:1)
#' dnorm(-1:1)
#'
#' ## Skewed and heavy-tailed distributions
#' X <- SinhArcsinhR(mu = 2, sigma = 1, nu = c(0, 0.5, 0), tau = c(1, 1, 0.5))
#' curve(pdf(X[1], x), xlim = c(-4, 8), ylim = c(0, 0.45), main = "Density function")
#' curve(pdf(X[2], x), col = 2, add = TRUE)
#' curve(pdf(X[3], x), col = 4, add = TRUE)
#'
#' ## Moments
#' mean(X)
#' variance(X)
#' skewness(X)
#' kurtosis(X)
#'
#' ## Drawing random values
#' set.seed(6020)
#' random(X, 5)
#'
#' ## The cdf() and quantile() functions are inverses
#' cdf(X, quantile(X, 0.7))
#' quantile(X, cdf(X, 3))
#'
#' ## Same law as SinhArcsinhR2() with scale sigma / tau
#' Y <- SinhArcsinhR2(mu = 2, sigma = 1 / X$tau, nu = X$nu, tau = X$tau)
#' all.equal(pdf(X, 3), pdf(Y, 3))
#'
#' ## Score and Hessian
#' score(X, 3)
#' hessian(X, 3)
#' hessian(X, expected = TRUE)
#'
#' @family continuous distributions
#' @export
SinhArcsinhR <- function(mu = 0, sigma = 1, nu = 0, tau = 1) {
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
  class(d) <- c("SinhArcsinhR", "distribution")
  d
}


# --------------------------------------------------------------------------
# Moments (shared with SinhArcsinhR2, which uses scale = sigma * tau)
# --------------------------------------------------------------------------

## P_q of Jones and Pewsey (2009, eq. 6), Bessel function term of the moments
sinharcsinhr_P <- function(q) {
  exp(0.25) / sqrt(8 * pi) * (besselK(0.25, (q + 1) / 2) + besselK(0.25, (q - 1) / 2))
}

## Raw moments E(S^k), k = 1, ..., 4, of S = sinh((asinh(Z) + nu) / tau);
## returns a matrix with one row per element of nu/tau
sinharcsinhr_raw_moments <- function(nu, tau) {
  n <- max(length(nu), length(tau))
  nu  <- rep_len(nu, n)
  tau <- rep_len(tau, n)
  e   <- nu / tau
  P1  <- sinharcsinhr_P(1 / tau)
  P2  <- sinharcsinhr_P(2 / tau)
  P3  <- sinharcsinhr_P(3 / tau)
  P4  <- sinharcsinhr_P(4 / tau)
  ## sinh(0) * Inf would give NaN for symmetric distributions
  s1  <- ifelse(e == 0, 0, sinh(e) * P1)
  s3  <- ifelse(e == 0, 0, (sinh(3 * e) * P3 - 3 * sinh(e) * P1) / 4)
  cbind(
    m1 = s1,
    m2 = (cosh(2 * e) * P2 - 1) / 2,
    m3 = s3,
    m4 = (cosh(4 * e) * P4 - 4 * cosh(2 * e) * P2 + 3) / 8
  )
}

## Mean, variance, skewness, excess kurtosis of X = mu + scale * S
sinharcsinhr_moments <- function(mu, scale, nu, tau, type = c("mean", "variance", "skewness", "kurtosis")) {
  type <- match.arg(type)
  if (!length(mu)) return(numeric())
  m <- sinharcsinhr_raw_moments(nu, tau)
  v <- m[, "m2"] - m[, "m1"]^2
  ## overflow for tau below ~0.01 (Inf - Inf); the variance is then Inf
  v[is.infinite(m[, "m2"])] <- Inf
  switch(type,
    "mean"     = mu + scale * m[, "m1"],
    "variance" = scale^2 * v,
    "skewness" = (m[, "m3"] - 3 * m[, "m1"] * m[, "m2"] + 2 * m[, "m1"]^3) / v^1.5,
    "kurtosis" = (m[, "m4"] - 4 * m[, "m1"] * m[, "m3"] + 6 * m[, "m1"]^2 * m[, "m2"] - 3 * m[, "m1"]^4) / v^2 - 3
  )
}


#' @importFrom rlang check_dots_used
#' @export
mean.SinhArcsinhR <- function(x, ...) {
  check_dots_used()
  rval <- sinharcsinhr_moments(x$mu, x$sigma, x$nu, x$tau, type = "mean")
  setNames(rval, names(x))
}

#' @export
variance.SinhArcsinhR <- function(x, ...) {
  rval <- sinharcsinhr_moments(x$mu, x$sigma, x$nu, x$tau, type = "variance")
  setNames(rval, names(x))
}

#' @export
skewness.SinhArcsinhR <- function(x, ...) {
  rval <- sinharcsinhr_moments(x$mu, x$sigma, x$nu, x$tau, type = "skewness")
  setNames(rval, names(x))
}

#' @export
kurtosis.SinhArcsinhR <- function(x, ...) {
  rval <- sinharcsinhr_moments(x$mu, x$sigma, x$nu, x$tau, type = "kurtosis")
  setNames(rval, names(x))
}


#' Draw a random sample from a sinh-arcsinh distribution (SHASHo parameterization)
#'
#' @inherit SinhArcsinhR examples
#'
#' @param x A `SinhArcsinhR` object created by a call to [SinhArcsinhR()].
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
random.SinhArcsinhR <- function(x, n = 1L, drop = TRUE, cores = NULL, ...) {
  n <- make_positive_integer(n)
  if (n == 0L) return(numeric(0L))
  FUN <- function(at, d) rsinharcsinhr(n = at, mu = d$mu, sigma = d$sigma, nu = d$nu, tau = d$tau, cores = cores)
  apply_dpqr(d = x, FUN = FUN, at = n, type = "random", drop = drop)
}


#' Evaluate the probability density function of a sinh-arcsinh distribution (SHASHo parameterization)
#'
#' @inherit SinhArcsinhR examples
#'
#' @param d A `SinhArcsinhR` object created by a call to [SinhArcsinhR()].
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
pdf.SinhArcsinhR <- function(d, x, drop = TRUE, elementwise = NULL, cores = NULL, ...) {
  FUN <- function(at, d) dsinharcsinhr(x = at, mu = d$mu, sigma = d$sigma, nu = d$nu, tau = d$tau, cores = cores, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "density", drop = drop, elementwise = elementwise)
}

#' @rdname pdf.SinhArcsinhR
#' @export
log_pdf.SinhArcsinhR <- function(d, x, drop = TRUE, elementwise = NULL, cores = NULL, ...) {
  FUN <- function(at, d) dsinharcsinhr(x = at, mu = d$mu, sigma = d$sigma, nu = d$nu, tau = d$tau, log = TRUE, cores = cores)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "logLik", drop = drop, elementwise = elementwise)
}


#' Evaluate the cumulative distribution function of a sinh-arcsinh distribution (SHASHo parameterization)
#'
#' @inherit SinhArcsinhR examples
#'
#' @param d A `SinhArcsinhR` object created by a call to [SinhArcsinhR()].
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
cdf.SinhArcsinhR <- function(d, x, drop = TRUE, elementwise = NULL, cores = NULL, ...) {
  FUN <- function(at, d) psinharcsinhr(q = at, mu = d$mu, sigma = d$sigma, nu = d$nu, tau = d$tau, cores = cores, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "probability", drop = drop, elementwise = elementwise)
}


#' Determine quantiles of a sinh-arcsinh distribution (SHASHo parameterization)
#'
#' `quantile()` is the inverse of `cdf()`.
#'
#' @inherit SinhArcsinhR examples
#' @inheritParams random.SinhArcsinhR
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
quantile.SinhArcsinhR <- function(x, probs, drop = TRUE, elementwise = NULL, cores = NULL, ...) {
  check_dots_used()
  if (!length(x)) return(numeric())
  FUN <- function(at, d) qsinharcsinhr(p = at, mu = d$mu, sigma = d$sigma, nu = d$nu, tau = d$tau, cores = cores, ...)
  apply_dpqr(d = x, FUN = FUN, at = probs, type = "quantile", drop = drop, elementwise = elementwise)
}


#' Return the support of the sinh-arcsinh distribution (SHASHo parameterization)
#'
#' @param d A `SinhArcsinhR` object created by a call to [SinhArcsinhR()].
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param ... Currently not used.
#'
#' @return A vector of length 2 with the minimum and maximum value of the support.
#'
#' @export
support.SinhArcsinhR <- function(d, drop = TRUE, ...) {
  rlang::check_dots_used()
  min <- rep(-Inf, length(d))
  max <- rep(Inf, length(d))
  make_support(min, max, d, drop = drop)
}

#' @exportS3Method
is_discrete.SinhArcsinhR <- function(d, ...) {
  rlang::check_dots_used()
  setNames(rep.int(FALSE, length(d)), names(d))
}

#' @exportS3Method
is_continuous.SinhArcsinhR <- function(d, ...) {
  rlang::check_dots_used()
  setNames(rep.int(TRUE, length(d)), names(d))
}


# --------------------------------------------------------------------------
# d/p/q/r functions (SHASHo parameterization)
# --------------------------------------------------------------------------

#' The sinh-arcsinh distribution (SHASHo parameterization)
#'
#' Density, distribution function, quantile function, and random
#' generation for the sinh-arcsinh distribution of Jones and Pewsey (2009)
#' in the \code{SHASHo} parameterization of \pkg{gamlss.dist}, with location
#' `mu`, scale `sigma`, skewness `nu`, and tail weight `tau`.
#' See [SinhArcsinhR()] for details.
#'
#' All functions follow the usual conventions of d/p/q/r functions in base R.
#' In particular, all arguments are recycled, and `rsinharcsinhr()` recycles
#' the parameters to length `n` (as [rnorm()]). The computations are done in C
#' (closed forms, no numerical inversion), optionally in parallel (`cores`).
#'
#' @param x,q vector of quantiles.
#' @param p vector of probabilities.
#' @param n number of random values to return.
#' @param mu vector of locations (real).
#' @param sigma vector of scale parameters (positive).
#' @param nu vector of skewness parameters (real).
#' @param tau vector of tail weight parameters (positive).
#' @param log,log.p logical indicating whether probabilities p are given as log(p).
#' @param lower.tail logical indicating whether probabilities are \eqn{P[X \le x]}
#'   (lower tail) or \eqn{P[X > x]} (upper tail).
#' @param cores `NULL` (default, one thread) or a positive integer, the number
#'   of OpenMP threads used by the C code. Multiple threads only pay off for
#'   long vectors (about 1e5 elements or more).
#'
#' @return `dsinharcsinhr()` gives the density, `psinharcsinhr()` the
#'   distribution function, `qsinharcsinhr()` the quantile function, and
#'   `rsinharcsinhr()` random numbers. Invalid parameters (`sigma <= 0`,
#'   `tau <= 0`) give `NaN` with a warning.
#'
#' @keywords distribution
#'
#' @examples
#' ## nu = 0, tau = 1 is the normal distribution
#' x <- seq(-4, 4, by = 0.5)
#' all.equal(dsinharcsinhr(x), dnorm(x))
#'
#' ## the quantile function is the inverse of the distribution function
#' psinharcsinhr(qsinharcsinhr(0.7, 1, 2, 0.5, 0.7), 1, 2, 0.5, 0.7)
#' qsinharcsinhr(psinharcsinhr(3, 1, 2, 0.5, 0.7), 1, 2, 0.5, 0.7)
#'
#' set.seed(0)
#' y <- rsinharcsinhr(500, mu = 5, sigma = 1, nu = 0.5, tau = 0.7)
#' hist(y, breaks = 50, freq = FALSE)
#' curve(dsinharcsinhr(x, mu = 5, sigma = 1, nu = 0.5, tau = 0.7), add = TRUE, col = 2)
#'
#' @rdname dsinharcsinhr
#' @export
dsinharcsinhr <- function(x, mu = 0, sigma = 1, nu = 0, tau = 1, log = FALSE, cores = NULL) {
  cores <- if (is.null(cores)) 1L else as.integer(cores)[1L]
  .Call("c_dsinharcsinhr", as.double(x), as.double(mu), as.double(sigma), as.double(nu), as.double(tau),
        as.logical(log)[1L], cores, PACKAGE = "distributions3")
}

#' @rdname dsinharcsinhr
#' @export
psinharcsinhr <- function(q, mu = 0, sigma = 1, nu = 0, tau = 1, lower.tail = TRUE, log.p = FALSE, cores = NULL) {
  cores <- if (is.null(cores)) 1L else as.integer(cores)[1L]
  .Call("c_psinharcsinhr", as.double(q), as.double(mu), as.double(sigma), as.double(nu), as.double(tau),
        as.logical(lower.tail)[1L], as.logical(log.p)[1L], cores, PACKAGE = "distributions3")
}

#' @rdname dsinharcsinhr
#' @export
qsinharcsinhr <- function(p, mu = 0, sigma = 1, nu = 0, tau = 1, lower.tail = TRUE, log.p = FALSE, cores = NULL) {
  cores <- if (is.null(cores)) 1L else as.integer(cores)[1L]
  .Call("c_qsinharcsinhr", as.double(p), as.double(mu), as.double(sigma), as.double(nu), as.double(tau),
        as.logical(lower.tail)[1L], as.logical(log.p)[1L], cores, PACKAGE = "distributions3")
}

#' @rdname dsinharcsinhr
#' @export
rsinharcsinhr <- function(n, mu = 0, sigma = 1, nu = 0, tau = 1, cores = NULL) {
  if (length(n) > 1L) n <- length(n)
  qsinharcsinhr(runif(n), mu = rep_len(mu, n), sigma = rep_len(sigma, n),
                nu = rep_len(nu, n), tau = rep_len(tau, n), cores = cores)
}


# ---------------------------------------------------------------------------
# Score and hessian (C code, src/deriv_SinhArcsinhR.c)
# ---------------------------------------------------------------------------

#' @rdname score-hessian
#' @name score-hessian
#' @usage NULL
#' @exportS3Method
score.SinhArcsinhR <- function(d, x, which = NULL, drop = TRUE, ...) {
  deriv2(d, x, which, order = 1L, drop = drop, ...)
}

#' @rdname score-hessian
#' @name score-hessian
#' @usage NULL
#' @exportS3Method
hessian.SinhArcsinhR <- function(d, x, which = NULL, drop = TRUE, expected = FALSE, ...) {
  stopifnot("argument 'expected' must be TRUE or FALSE" = isTRUE(expected) || isFALSE(expected))
  if (expected && (missing(x) || is.null(x))) x <- 0 # dummy, not used
  deriv2(d, x, which = which, order = 2L, drop = drop, expected = expected, ...)
}


