#' Create a zero-adjusted negative binomial distribution
#'
#' Zero-adjusted (or zero-altered) negative binomial distributions are hurdle
#' models for counts with overdispersion and excess (or too few) zeros: a point
#' mass at zero combined with a zero-truncated negative binomial distribution
#' for the positive counts. The parametrization follows `ZANBI` in
#' \pkg{gamlss.dist}.
#'
#' @param nu Probability of a zero, can be any value in `[0, 1]`.
#' @param mu Mean of the underlying (untruncated) negative binomial
#'   distribution. Can be any positive number.
#' @param sigma Dispersion parameter of the negative binomial distribution,
#'   the reciprocal of its size (`size = 1 / sigma`). Can be any positive number.
#'
#' @return A `ZANegativeBinomial` object.
#' @export
#'
#' @family discrete distributions
#'
#' @details
#'
#'   We recommend reading this documentation on
#'   <https://zeileis.github.io/distributions3/>, where the math
#'   will render with additional detail.
#'
#'   In the following, let \eqn{X} be a zero-adjusted negative binomial random
#'   variable with parameters `mu` = \eqn{\mu}, `sigma` = \eqn{\sigma}, and
#'   `nu` = \eqn{\nu}. Let \eqn{f(k)} be the p.m.f. of the negative binomial
#'   distribution with mean \eqn{\mu} and variance \eqn{\mu + \sigma \mu^2}
#'   (\code{dnbinom(k, mu = mu, size = 1/sigma)}), so that
#'   \eqn{f(0) = (1 + \mu \sigma)^{-1/\sigma}}.
#'
#'   **Relation to other distributions**: this is the
#'   \code{\link{HurdleNegativeBinomial}} distribution with
#'   `pi` = \eqn{1 - \nu} and `theta` = \eqn{1 / \sigma}, and
#'   `ZANBI(mu, sigma, nu)` in \pkg{gamlss.dist}. For \eqn{\nu = 0} it is the
#'   \code{\link{ZTNegativeBinomial}} distribution.
#'
#'   **Support**: \eqn{\{0, 1, 2, 3, ...\}}{{0, 1, 2, 3, ...}}
#'
#'   **Mean**:
#'   \deqn{
#'     m = c \mu, \qquad c = \frac{1 - \nu}{1 - f(0)}
#'   }{
#'     m = c \mu, c = (1 - \nu)/(1 - f(0))
#'   }
#'
#'   **Variance**: \eqn{c (\mu + (1 + \sigma) \mu^2) - m^2}.
#'
#'   Skewness and excess kurtosis follow from the central moments of the
#'   negative binomial distribution, since \eqn{E[g(X)] = c (E[g(Y)] - f(0)
#'   g(0)) + \nu g(0)} for a negative binomial variable \eqn{Y}.
#'
#'   **Probability mass function (p.m.f.)**: \eqn{P(X = 0) = \nu} and for \eqn{k > 0}
#'
#'   \deqn{
#'     P(X = k) = (1 - \nu) \frac{f(k)}{1 - f(0)}
#'   }{
#'     P(X = k) = (1 - \nu) f(k)/(1 - f(0))
#'   }
#'
#'   **Cumulative distribution function (c.d.f.)**: \eqn{P(X \le 0) = \nu} and for \eqn{k > 0}
#'
#'   \deqn{
#'     P(X > k) = (1 - \nu) \frac{1 - F(k)}{1 - f(0)}
#'   }{
#'     P(X > k) = (1 - \nu) (1 - F(k))/(1 - f(0))
#'   }
#'
#'   where \eqn{F(k)} is the c.d.f. of the negative binomial distribution.
#'
#'   **Moment generating function (m.g.f.)**: omitted.
#'
#'   **Score and Hessian**: `score()` and `hessian()` (observed and expected)
#'   are analytic, computed in C. The derivatives with respect to `sigma` are
#'   written as finite sums instead of digamma/trigamma differences, which
#'   cancel badly for small `sigma` (close to the Poisson limit). The expected
#'   Hessian for `sigma` sums over the support.
#'
#' @references
#'
#'   Rigby RA, Stasinopoulos DM, Heller GZ, De Bastiani F (2019).
#'   *Distributions for Modeling Location, Scale, and Shape: Using GAMLSS in R*.
#'   Chapman and Hall/CRC. \doi{10.1201/9780429298547}
#'
#' @examples
#' ## set up a zero-adjusted negative binomial distribution
#' X <- ZANegativeBinomial(nu = 0.3, mu = 2.5, sigma = 0.5)
#' X
#'
#' ## standard functions
#' pdf(X, 0:8)
#' cdf(X, 0:8)
#' quantile(X, seq(0, 1, by = 0.25))
#'
#' ## cdf() and quantile() are inverses for each other
#' quantile(X, cdf(X, 3))
#'
#' ## moments
#' mean(X)
#' variance(X)
#'
#' ## density visualization
#' plot(0:8, pdf(X, 0:8), type = "h", lwd = 2)
#'
#' ## corresponding sample with histogram of empirical frequencies
#' set.seed(0)
#' x <- random(X, 500)
#' hist(x, breaks = -1:max(x) + 0.5)
#'
#' ## score and Hessian
#' score(X, 0:3)
#' hessian(X, 0:3)
#' hessian(X, expected = TRUE)
ZANegativeBinomial <- function(nu = numeric(), mu = numeric(), sigma = numeric()) {
  if (!is.numeric(nu))    nu    <- as.numeric(nu)
  if (!is.numeric(mu))    mu    <- as.numeric(mu)
  if (!is.numeric(sigma)) sigma <- as.numeric(sigma)

  n <- c(mu = length(mu), sigma = length(sigma), nu = length(nu))
  stopifnot(
    "parameter lengths do not match (only scalars are allowed to be recycled)" =
      all(n == n[[1L]]) || all(n == max(n) | n == 1L),
    "parameter 'nu' must be in [0, 1]"      = all(nu >= 0 & nu <= 1, na.rm = TRUE),
    "parameter 'mu' must be in (0, Inf)"    = all(mu > 0 & mu < Inf, na.rm = TRUE),
    "parameter 'sigma' must be in (0, Inf)" = all(sigma > 0 & sigma < Inf, na.rm = TRUE)
  )

  d <- data.frame(nu = nu, mu = mu, sigma = sigma)
  class(d) <- c("ZANegativeBinomial", "distribution")
  return(d)
}

## Moments about the NB mean mu: A_k = E[(X - mu)^k] for k = 1, ..., 4, using
## E[g(X)] = c (E[g(Y)] - f0 g(0)) + nu g(0) with the central moments of the
## negative binomial Y (no cancellation from raw moments for large mu).
zanegbin_moments <- function(x) {
  f0 <- exp(-log1p(x$mu * x$sigma) / x$sigma)
  q0 <- -expm1(-log1p(x$mu * x$sigma) / x$sigma)
  cc <- (1 - x$nu) / q0
  ## negative binomial central moments
  k2 <- x$mu * (1 + x$sigma * x$mu)
  M  <- list(0, k2, k2 * (1 + 2 * x$sigma * x$mu), k2 * (1 + 6 * x$sigma * x$mu * (1 + x$sigma * x$mu)) + 3 * k2^2)
  A  <- lapply(1:4, function(k) cc * (M[[k]] - f0 * (-x$mu)^k) + x$nu * (-x$mu)^k)
  ## shift to the mean m = x$mu + A1
  d  <- A[[1L]]
  list(mean = x$mu + d,
       m2   = A[[2L]] - d^2,
       m3   = A[[3L]] - 3 * d * A[[2L]] + 2 * d^3,
       m4   = A[[4L]] - 4 * d * A[[3L]] + 6 * d^2 * A[[2L]] - 3 * d^4)
}

#' @importFrom rlang check_dots_used
#' @export
mean.ZANegativeBinomial <- function(x, ...) {
  check_dots_used()
  if (!length(x)) return(numeric())
  q0 <- -expm1(-log1p(x$mu * x$sigma) / x$sigma)
  setNames(x$mu * (1 - x$nu) / q0, names(x))
}

#' @export
variance.ZANegativeBinomial <- function(x, ...) {
  if (!length(x)) return(numeric())
  setNames(zanegbin_moments(x)$m2, names(x))
}

#' @export
skewness.ZANegativeBinomial <- function(x, ...) {
  if (!length(x)) return(numeric())
  m <- zanegbin_moments(x)
  setNames(m$m3 / m$m2^1.5, names(x))
}

#' @export
kurtosis.ZANegativeBinomial <- function(x, ...) {
  if (!length(x)) return(numeric())
  m <- zanegbin_moments(x)
  setNames(m$m4 / m$m2^2 - 3, names(x))
}

#' Draw a random sample from a zero-adjusted negative binomial distribution
#'
#' @inherit ZANegativeBinomial examples
#'
#' @param x A `ZANegativeBinomial` object created by a call to [ZANegativeBinomial()].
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
random.ZANegativeBinomial <- function(x, n = 1L, drop = TRUE, ...) {
  n <- make_positive_integer(n)
  if (n == 0L) return(numeric(0L))
  FUN <- function(at, d) rzanegbin(n = at, mu = d$mu, sigma = d$sigma, nu = d$nu)
  apply_dpqr(d = x, FUN = FUN, at = n, type = "random", drop = drop)
}

#' Evaluate the probability mass function of a zero-adjusted negative binomial distribution
#'
#' @inherit ZANegativeBinomial examples
#'
#' @param d A `ZANegativeBinomial` object created by a call to [ZANegativeBinomial()].
#' @param x A vector of elements whose probabilities you would like to
#'   determine given the distribution `d`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{d} be evaluated
#'   at all elements of \code{x} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{d} and \code{x} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to \code{\link{dzanegbin}}.
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `probs` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(x)` columns (if `drop = FALSE`). In case of a vectorized distribution
#'   object, a matrix with `length(x)` columns containing all possible combinations.
#' @export
#'
pdf.ZANegativeBinomial <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) dzanegbin(x = at, mu = d$mu, sigma = d$sigma, nu = d$nu, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "density", drop = drop, elementwise = elementwise)
}

#' @rdname pdf.ZANegativeBinomial
#' @export
#'
log_pdf.ZANegativeBinomial <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) dzanegbin(x = at, mu = d$mu, sigma = d$sigma, nu = d$nu, log = TRUE)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "logLik", drop = drop, elementwise = elementwise)
}

#' Evaluate the cumulative distribution function of a zero-adjusted negative binomial distribution
#'
#' @inherit ZANegativeBinomial examples
#'
#' @param d A `ZANegativeBinomial` object created by a call to [ZANegativeBinomial()].
#' @param x A vector of elements whose cumulative probabilities you would
#'   like to determine given the distribution `d`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{d} be evaluated
#'   at all elements of \code{x} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{d} and \code{x} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to \code{\link{pzanegbin}}.
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `probs` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(x)` columns (if `drop = FALSE`). In case of a vectorized distribution
#'   object, a matrix with `length(x)` columns containing all possible combinations.
#' @export
#'
cdf.ZANegativeBinomial <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) pzanegbin(q = at, mu = d$mu, sigma = d$sigma, nu = d$nu, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "probability", drop = drop, elementwise = elementwise)
}

#' Determine quantiles of a zero-adjusted negative binomial distribution
#'
#' `quantile()` is the inverse of `cdf()`.
#'
#' @inherit ZANegativeBinomial examples
#' @inheritParams random.ZANegativeBinomial
#'
#' @param probs A vector of probabilities.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{x} be evaluated
#'   at all elements of \code{probs} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{x} and \code{probs} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to \code{\link{qzanegbin}}.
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
quantile.ZANegativeBinomial <- function(x, probs, drop = TRUE, elementwise = NULL, ...) {
  check_dots_used()
  if (!length(x)) return(numeric())
  FUN <- function(at, d) qzanegbin(p = at, mu = d$mu, sigma = d$sigma, nu = d$nu, ...)
  apply_dpqr(d = x, FUN = FUN, at = probs, type = "quantile", drop = drop, elementwise = elementwise)
}

#' Return the support of the zero-adjusted negative binomial distribution
#'
#' @param d An `ZANegativeBinomial` object created by a call to [ZANegativeBinomial()].
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param ... Currently not used.
#'
#' @return A vector of length 2 with the minimum and maximum value of the support.
#'
#' @export
support.ZANegativeBinomial <- function(d, drop = TRUE, ...) {
  min <- rep(0, length(d))
  max <- rep(Inf, length(d))
  make_support(min, max, d, drop = drop)
}

#' @exportS3Method
is_discrete.ZANegativeBinomial <- function(d, ...) {
  setNames(rep.int(TRUE, length(d)), names(d))
}

#' @exportS3Method
is_continuous.ZANegativeBinomial <- function(d, ...) {
  setNames(rep.int(FALSE, length(d)), names(d))
}

## FIXME: currently no fit_mle.ZANegativeBinomial and suff_stat.ZANegativeBinomial

# ---------------------------------------------------------------------------
# ZANegativeBinomial: score/hessian via deriv2 (src/deriv_ZANegativeBinomial.c)
# ---------------------------------------------------------------------------

#' @rdname score-hessian
#' @name score-hessian
#' @usage NULL
#' @exportS3Method
score.ZANegativeBinomial <- function(d, x, which = NULL, drop = TRUE, ...) {
  ## Calculating scores via the deriv2 method
  deriv2(d, x, which, order = 1L, drop = drop, ...)
}

#' @rdname score-hessian
#' @name score-hessian
#' @usage NULL
#' @exportS3Method
hessian.ZANegativeBinomial <- function(d, x, which = NULL, drop = TRUE, expected = FALSE, ...) {
  stopifnot("argument 'expected' must be TRUE or FALSE" = isTRUE(expected) || isFALSE(expected))
  if (expected && (missing(x) || is.null(x))) x <- 0 # dummy

  ## Calculating Hessian via the deriv2 method
  deriv2(d, x, which = which, order = 2L, drop = drop, expected = expected, ...)
}


# --------------------------------------------------------------------------
# d/p/q/r functions
# --------------------------------------------------------------------------

#' The zero-adjusted negative binomial distribution
#'
#' Probability mass function, distribution function, quantile function, and
#' random generation for the zero-adjusted (hurdle) negative binomial
#' distribution with parameters `mu`, `sigma`, and `nu`, parametrized as
#' `ZANBI` in \pkg{gamlss.dist}.
#'
#' All functions follow the usual conventions of d/p/q/r functions in base R
#' and are implemented in C. The parameters are recycled to a common length;
#' `rzanegbin()` recycles them to length `n`, as [rnorm()] does.
#'
#' Upper tails (`lower.tail = FALSE`) are computed directly, so they keep
#' full relative accuracy far in the tail, and `log.p = TRUE` is handled on
#' the log scale. `qzanegbin()` returns the smallest integer `y` with
#' `pzanegbin(y) >= p` (or `pzanegbin(y, lower.tail = FALSE) <= p`), so that
#' `qzanegbin(pzanegbin(y)) == y` holds exactly. `rzanegbin()` uses inversion.
#'
#' @param x vector of (non-negative integer) quantiles.
#' @param q vector of quantiles.
#' @param p vector of probabilities.
#' @param n number of random values to return.
#' @param mu vector of (positive) means of the underlying negative binomial
#'   distribution.
#' @param sigma vector of (positive) dispersion parameters, `size = 1 / sigma`.
#' @param nu vector of zero probabilities in `[0, 1]`.
#' @param log,log.p logical indicating whether probabilities p are given as log(p).
#' @param lower.tail logical indicating whether probabilities are \eqn{P[X \le x]}
#'   (lower tail) or \eqn{P[X > x]} (upper tail).
#'
#' @seealso \code{\link{ZANegativeBinomial}}, \code{\link{dnbinom}},
#'   \code{\link{dhnbinom}}
#'
#' @keywords distribution
#'
#' @examples
#' ## theoretical probabilities for a zero-adjusted negative binomial distribution
#' x <- 0:8
#' p <- dzanegbin(x, mu = 2.5, sigma = 0.5, nu = 0.3)
#' plot(x, p, type = "h", lwd = 2)
#'
#' ## corresponding empirical frequencies from a simulated sample
#' set.seed(0)
#' y <- rzanegbin(500, mu = 2.5, sigma = 0.5, nu = 0.3)
#' hist(y, breaks = -1:max(y) + 0.5)
#'
#' ## the same as a hurdle negative binomial distribution
#' all.equal(p, dhnbinom(x, pi = 0.7, mu = 2.5, theta = 2))
#'
#' @rdname zanegbin
#' @useDynLib distributions3, .registration = TRUE
#' @export
dzanegbin <- function(x, mu, sigma, nu, log = FALSE) {
  a <- zanegbin_recycle(x, mu, sigma, nu)
  .Call("c_dzanegbin", a$y, a$mu, a$sigma, a$nu, as.logical(log)[1L],
        PACKAGE = "distributions3")
}

#' @rdname zanegbin
#' @export
pzanegbin <- function(q, mu, sigma, nu, lower.tail = TRUE, log.p = FALSE) {
  a <- zanegbin_recycle(q, mu, sigma, nu)
  .Call("c_pzanegbin", a$y, a$mu, a$sigma, a$nu, as.logical(lower.tail)[1L], as.logical(log.p)[1L],
        PACKAGE = "distributions3")
}

#' @rdname zanegbin
#' @export
qzanegbin <- function(p, mu, sigma, nu, lower.tail = TRUE, log.p = FALSE) {
  a <- zanegbin_recycle(p, mu, sigma, nu)
  rval <- .Call("c_qzanegbin", a$y, a$mu, a$sigma, a$nu, as.logical(lower.tail)[1L], as.logical(log.p)[1L],
                PACKAGE = "distributions3")
  if (any(is.nan(rval) & !is.na(a$y) & !is.na(a$mu) & !is.na(a$sigma) & !is.na(a$nu))) warning("NaNs produced")
  rval
}

#' @rdname zanegbin
#' @importFrom stats runif
#' @export
rzanegbin <- function(n, mu, sigma, nu) {
  u <- runif(n) # also validates n, and length(n) > 1 means length(n) draws
  qzanegbin(u,
            mu    = rep_len(mu, length(u)),
            sigma = rep_len(sigma, length(u)),
            nu    = rep_len(nu, length(u)))
}

## Recycle the arguments to a common length (0 if any is empty), as doubles
zanegbin_recycle <- function(y, mu, sigma, nu) {
  len <- c(length(y), length(mu), length(sigma), length(nu))
  n   <- if (any(len == 0L)) 0L else max(len)
  list(y     = rep_len(as.double(y), n),
       mu    = rep_len(as.double(mu), n),
       sigma = rep_len(as.double(sigma), n),
       nu = rep_len(as.double(nu), n))
}
