#' Create a Tweedie distribution
#'
#' Exponential dispersion model with variance function \eqn{V(\mu) = \mu^p}.
#' The Tweedie family contains the Normal (`power = 0`), Poisson (`power = 1`,
#' scaled), Gamma (`power = 2`), and inverse Gaussian (`power = 3`) distributions
#' as special cases, a compound Poisson-Gamma distribution with a point mass at
#' zero for \eqn{1 < p < 2}, and positive stable based distributions for
#' \eqn{p > 2}.
#'
#' @param mu The mean, written \eqn{\mu} in textbooks. Must be positive, except
#'   for `power = 0` where it can be any real number. Defaults to empty.
#' @param phi The dispersion parameter, written \eqn{\phi} in textbooks. Must be
#'   positive. Defaults to empty.
#' @param power The power index, written \eqn{p} in textbooks. Must be `0` or at
#'   least `1`, since no Tweedie distribution exists for \eqn{0 < p < 1}.
#'   Defaults to empty.
#'
#' @return A `Tweedie` object.
#'
#' @references
#'   Jorgensen B (1997). *The Theory of Dispersion Models*. Chapman & Hall.
#'
#'   Dunn PK, Smyth GK (2005). Series Evaluation of Tweedie Exponential
#'   Dispersion Model Densities. *Statistics and Computing*, **15**, 267--280.
#'   \doi{10.1007/s11222-005-4070-y}
#'
#'   Zolotarev VM (1986). *One-Dimensional Stable Distributions*. American
#'   Mathematical Society.
#'
#' @details
#'
#'   We recommend reading this documentation on
#'   <https://zeileis.github.io/distributions3/>, where the math
#'   will render with additional detail and much greater clarity.
#'
#'   In the following, let \eqn{Y} be a Tweedie random variable with mean
#'   \eqn{\mu}, dispersion \eqn{\phi}, and power index \eqn{p}. The log-density
#'   has the exponential dispersion form
#'   \eqn{\log f(y) = (y \theta - \kappa) / \phi + \log a(y, \phi)} with
#'   \eqn{\theta = \mu^{1-p} / (1-p)} and \eqn{\kappa = \mu^{2-p} / (2-p)}
#'   (logarithms for \eqn{p = 1, 2}).
#'
#'   **Support**: \eqn{R} for \eqn{p = 0}, \eqn{\phi \mathbb{N}_0} for
#'   \eqn{p = 1}, \eqn{[0, \infty)} for \eqn{1 < p < 2}, and
#'   \eqn{(0, \infty)} for \eqn{p \ge 2}.
#'
#'   **Mean**: \eqn{\mu}
#'
#'   **Variance**: \eqn{\phi \mu^p}
#'
#'   **Skewness**: \eqn{p \sqrt{\phi} \mu^{p/2 - 1}}
#'
#'   **Excess kurtosis**: \eqn{p (2p - 1) \phi \mu^{p - 2}}
#'
#'   **Special cases**:
#'   - \eqn{p = 0}: Normal with mean \eqn{\mu} and variance \eqn{\phi}.
#'   - \eqn{p = 1}: Scaled Poisson; \eqn{Y / \phi} is Poisson with mean \eqn{\mu / \phi}.
#'     The density is evaluated on the lattice \eqn{y \in \phi \mathbb{N}_0};
#'     elsewhere it is 0 (with a warning).
#'   - \eqn{p = 2}: Gamma with shape \eqn{1 / \phi} and mean \eqn{\mu}.
#'   - \eqn{p = 3}: Inverse Gaussian with mean \eqn{\mu} and shape \eqn{1 / \phi}.
#'
#'   **Compound Poisson-Gamma** (\eqn{1 < p < 2}): \eqn{N \sim Poisson(\lambda)}
#'   and, given \eqn{N = n}, \eqn{Y \sim Gamma(n \alpha, \tau)} with
#'   \eqn{\lambda = \mu^{2-p} / (\phi (2-p))}, \eqn{\alpha = (2-p) / (p-1)},
#'   and \eqn{\tau = \phi (p-1) \mu^{p-1}}. There is a point mass
#'   \eqn{\exp(-\lambda)} at zero. For \eqn{y > 0} the density is the series
#'   \eqn{\sum_{n \ge 1} P(N = n) g_n(y)} with positive terms; it is summed
#'   around its largest term, which for large \eqn{y} is far from \eqn{\lambda}.
#'
#'   **Tilted positive stable** (\eqn{p > 2}): \eqn{Y} is an exponentially
#'   tilted positive stable variable with index \eqn{a = (p-2) / (p-1)},
#'   \deqn{f(y) = \exp(c - y / \tau) f_a(y / b) / b,}
#'   where \eqn{c = \mu^{2-p} / (\phi (p-2))},
#'   \eqn{\tau = \phi (p-1) \mu^{p-1}}, \eqn{b = \tau c^{1/a}}, and
#'   \eqn{f_a} is the density of the positive stable law with Laplace transform
#'   \eqn{\exp(-s^a)}. \eqn{f_a} is evaluated with Zolotarev's integral
#'   representation, a finite integral over \eqn{(0, \pi)} with a positive
#'   integrand. The distribution function integrates the density, and random
#'   numbers use Kanter's representation of \eqn{f_a} with rejection.
#'
#'   Close to \eqn{p = 2} both the series (\eqn{p < 2}) and the stable
#'   representation (\eqn{p > 2}) involve large terms that cancel, so the
#'   accuracy decreases as \eqn{|p - 2|} goes to zero (\eqn{p = 2} itself is
#'   evaluated in closed form).
#'
#'   **Score and Hessian**: derivatives with respect to \eqn{\mu} and
#'   \eqn{\phi} are analytic (the \eqn{\phi} derivatives of \eqn{\log a} follow
#'   from the series or the stable representation). Derivatives with respect to
#'   the power index are numerical (finite differences of the log-density),
#'   except for the \eqn{\mu}:\eqn{p} cross-derivative. They are not available
#'   (`NaN`) for \eqn{p = 0} and \eqn{p = 1}; for \eqn{p = 1} the
#'   \eqn{\phi} derivatives are not available either, because the support
#'   depends on \eqn{\phi}.
#'
#' @examples
#'
#' set.seed(27)
#'
#' X <- TweedieX(mu = 2, phi = 1, power = 1.5)
#' X
#'
#' random(X, 10)
#'
#' pdf(X, 0)
#' pdf(X, 2)
#' log_pdf(X, 2)
#'
#' cdf(X, 4)
#' quantile(X, 0.7)
#' mean(X)
#' variance(X)
#'
#' ## Special cases
#'
#' ## power = 0
#' ## TweedieX -> Normal(mu, sqrt(phi))
#' X0 <- TweedieX(mu = 3.5, phi = 1.5, power = 0)
#' N0 <- Normal(mu = 3.5, sigma = sqrt(1.5))
#'
#' plot(X0, plot = "b", main = paste(format(X0), format(N0), sep = "\nvs. "))
#' x <- seq(par()$usr[1], par()$usr[2], length.out = 101)
#' lines(x, pdf(N0, x), col = 2, lwd = 2, lty = 2)
#'
#' ## power = 1, phi = 1
#' ## TweedieX -> Poisson(mu)
#' X1 <- TweedieX(mu = 3.5, phi = 1, power = 1)
#' P1 <- Poisson(lambda = 3.5)
#'
#' plot(X1, plot = "b", main = paste(format(X1), format(P1), sep = "\nvs. "))
#' points(0:11, pdf(P1, 0:11), col = 2, cex = 1.5, lwd = 2)
#'
#' ## power = 2
#' ## TweedieX -> Gamma(1 / phi, 1 / (mu * phi))
#' X2 <- TweedieX(mu = 1.5, phi = 0.5, power = 2)
#' G2 <- Gamma(shape = 1 / 0.5, rate = 1 / (1.5 * 0.5))
#'
#' plot(X2, plot = "b", main = paste(format(X2), format(G2), sep = "\nvs. "))
#' x <- seq(0, 7, length.out = 101)
#' lines(x, pdf(G2, x), col = 2, lwd = 2, lty = 2)
#'
#' ## With 1 < power < 2 TweedieX results in a compound Poisson-Gamma
#' ## distribution, power > 2 leads to a tilted positive stable distribution
#' ## with the special case power = 3 (inverse Gaussian)
#' X <- TweedieX(mu = 1.5, phi = 0.5, power = c(1.01, 1.5, 2.1, 3, 3.5))
#' plot(X, col = hcl.colors(5, "Dark 2"), dodge = 0)
#'
#' @family continuous distributions
#' @export
TweedieX <- function(mu = numeric(), phi = numeric(), power = numeric()) {
  if (!is.numeric(mu))    mu    <- as.numeric(mu)
  if (!is.numeric(phi))   phi   <- as.numeric(phi)
  if (!is.numeric(power)) power <- as.numeric(power)

  n <- c(mu = length(mu), phi = length(phi), power = length(power))
  stopifnot(
    "parameter lengths do not match (only scalars are allowed to be recycled)" =
      all(n == max(n) | n == 1L),
    ## comparisons with Inf (not is.finite()) so that NA parameters pass through
    "parameter 'phi' must be in (0, Inf]" = all(phi > 0 & phi < Inf, na.rm = TRUE),
    "parameter 'power' must be 0 or in [1, Inf]" = all(power == 0 | (power >= 1 & power < Inf), na.rm = TRUE),
    "parameter 'mu' must be in (0, Inf] if 'power >= 1', or any real number if 'power == 0'" =
      all((mu > 0 | power == 0) & abs(mu) < Inf, na.rm = TRUE)
  )

  d <- data.frame(mu = mu, phi = phi, power = power)
  class(d) <- c("TweedieX", "distribution")
  d
}

#' @importFrom rlang check_dots_used
#' @export
mean.TweedieX <- function(x, ...) {
  check_dots_used()
  if (!length(x)) return(numeric())
  setNames(x$mu, names(x))
}

#' @export
variance.TweedieX <- function(x, ...) {
  rval <- x$phi * x$mu^x$power
  setNames(rval, names(x))
}

#' @export
skewness.TweedieX <- function(x, ...) {
  rval <- x$power * sqrt(x$phi) * x$mu^(x$power / 2 - 1)
  rval[!is.na(x$power) & x$power == 0] <- 0 # Normal: avoids 0 * Inf for mu = 0
  setNames(rval, names(x))
}

#' @export
kurtosis.TweedieX <- function(x, ...) {
  rval <- x$power * (2 * x$power - 1) * x$phi * x$mu^(x$power - 2)
  rval[!is.na(x$power) & x$power == 0] <- 0 # Normal: avoids 0 * Inf for mu = 0
  setNames(rval, names(x))
}

#' Draw a random sample from a Tweedie distribution
#'
#' @inherit TweedieX examples
#'
#' @param x A `TweedieX` object created by a call to [TweedieX()].
#' @param n The number of samples to draw. Defaults to `1L`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param ... Unused. Unevaluated arguments will generate a warning to
#'   catch mispellings or other possible errors.
#'
#' @family TweedieX distribution
#'
#' @return In case of a single distribution object or `n = 1`, either a numeric
#'   vector of length `n` (if `drop = TRUE`, default) or a `matrix` with `n` columns
#'   (if `drop = FALSE`).
#' @export
#'
random.TweedieX <- function(x, n = 1L, drop = TRUE, ...) {
  n <- make_positive_integer(n)
  if (n == 0L) return(numeric(0L))
  FUN <- function(at, d) rtweediex(at, mu = d$mu, phi = d$phi, power = d$power)
  apply_dpqr(d = x, FUN = FUN, at = n, type = "random", drop = drop)
}

#' Evaluate the probability density function of a Tweedie distribution
#'
#' For \eqn{1 < p < 2} the value at zero is the point mass \eqn{P(Y = 0)},
#' elsewhere the density of the continuous part. For \eqn{p = 1} the
#' probability mass function on the lattice \eqn{\phi \mathbb{N}_0} is
#' returned.
#'
#' @inherit TweedieX examples
#'
#' @param d A `TweedieX` object created by a call to [TweedieX()].
#' @param x A vector of elements whose densities you would like to determine
#'   given the distribution `d`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{d} be evaluated
#'   at all elements of \code{x} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{d} and \code{x} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to [dtweediex()] (`log`).
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @family TweedieX distribution
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `x` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(x)` columns (if `drop = FALSE`). In case of a vectorized distribution
#'   object, a matrix with `length(x)` columns containing all possible combinations.
#' @export
#'
pdf.TweedieX <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) dtweediex(at, mu = d$mu, phi = d$phi, power = d$power, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "density", drop = drop, elementwise = elementwise)
}

#' @rdname pdf.TweedieX
#' @export
log_pdf.TweedieX <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) dtweediex(at, mu = d$mu, phi = d$phi, power = d$power, log = TRUE)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "logLik", drop = drop, elementwise = elementwise)
}

#' Evaluate the cumulative distribution function of a Tweedie distribution
#'
#' @inherit TweedieX examples
#'
#' @param d A `TweedieX` object created by a call to [TweedieX()].
#' @param x A vector of elements whose cumulative probabilities you would
#'   like to determine given the distribution `d`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{d} be evaluated
#'   at all elements of \code{x} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{d} and \code{x} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to [ptweediex()] (`lower.tail`, `log.p`).
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @family TweedieX distribution
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `x` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(x)` columns (if `drop = FALSE`). In case of a vectorized distribution
#'   object, a matrix with `length(x)` columns containing all possible combinations.
#' @export
#'
cdf.TweedieX <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) ptweediex(at, mu = d$mu, phi = d$phi, power = d$power, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "probability", drop = drop, elementwise = elementwise)
}

#' Determine quantiles of a Tweedie distribution
#'
#' @inherit TweedieX examples
#' @inheritParams random.TweedieX
#'
#' @param probs A vector of probabilities.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{x} be evaluated
#'   at all elements of \code{probs} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{x} and \code{probs} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to [qtweediex()] (`lower.tail`, `log.p`).
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @family TweedieX distribution
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `probs` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(probs)` columns (if `drop = FALSE`). In case of a vectorized
#'   distribution object, a matrix with `length(probs)` columns containing all
#'   possible combinations.
#' @export
#'
quantile.TweedieX <- function(x, probs, drop = TRUE, elementwise = NULL, ...) {
  check_dots_used()
  if (!length(x)) return(numeric())
  FUN <- function(at, d) qtweediex(at, mu = d$mu, phi = d$phi, power = d$power, ...)
  apply_dpqr(d = x, FUN = FUN, at = probs, type = "quantile", drop = drop, elementwise = elementwise)
}

#' Return the support of the Tweedie distribution
#'
#' @param d A `TweedieX` object created by a call to [TweedieX()].
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param ... Currently not used.
#'
#' @return A vector of length 2 with the minimum and maximum value of the support.
#'
#' @export
support.TweedieX <- function(d, drop = TRUE, ...) {
  min <- ifelse(d$power == 0, -Inf, 0)
  max <- rep(Inf, length(d))
  make_support(min, max, d, drop = drop)
}

#' @exportS3Method
is_discrete.TweedieX <- function(d, ...) {
  setNames(d$power == 1, names(d))
}

#' @exportS3Method
is_continuous.TweedieX <- function(d, ...) {
  setNames(d$power == 0 | d$power >= 2, names(d))
}


# ---------------------------------------------------------------------------
# Tweedie: methods for score/hessian (documented on ?score-hessian for now)
# ---------------------------------------------------------------------------

#' @rdname score-hessian
#' @name score-hessian
#' @usage NULL
#' @exportS3Method
score.TweedieX <- function(d, x, which = NULL, drop = TRUE, ...) {
  deriv2(d, x, which, order = 1L, drop = drop, ...)
}

#' @rdname score-hessian
#' @name score-hessian
#' @usage NULL
#' @exportS3Method
hessian.TweedieX <- function(d, x, which = NULL, drop = TRUE, expected = FALSE, ...) {
  stopifnot("argument 'expected' must be TRUE or FALSE" = isTRUE(expected) || isFALSE(expected))
  if (expected && (missing(x) || is.null(x))) x <- 0 # dummy
  deriv2(d, x, which = which, order = 2L, drop = drop, expected = expected, ...)
}

#' @exportS3Method
deriv2.TweedieX <- function(d, x, which = NULL, order = 1:2, drop = TRUE, expected = FALSE, cores = 1L, ...) {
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
  x      <- rep_len(as.double(x), n)
  par    <- lapply(unclass(d)[c("mu", "phi", "power")], function(v) rep_len(as.double(v), n))

  ## Analytic mu and phi derivatives (C); the C code fills the list elements
  ## in place and ignores elements involving 'power'
  hess_c <- if (!expected) deriv2$hessian else NULL
  if (!is.null(deriv2$score) || !is.null(hess_c)) {
    .Call("c_deriv_TweedieX", x, par, deriv2$score, hess_c, FALSE, 1L, PACKAGE = "distributions3")
  }

  ## Derivatives with respect to the power index (observed)
  if (!is.null(deriv2$score$power)) {
    deriv2$score$power <- tweedie_dpower(x, par, what = "score")
  }
  if (!expected && !is.null(deriv2$hessian)) {
    H <- deriv2$hessian
    if (!is.null(H[["mu:power"]]))  H[["mu:power"]]  <- tweedie_dpower(x, par, what = "mu:power")
    if (!is.null(H[["phi:power"]])) H[["phi:power"]] <- tweedie_dpower(x, par, what = "phi:power")
    if (!is.null(H[["power"]]))     H[["power"]]     <- tweedie_dpower(x, par, what = "power:power")
    deriv2$hessian <- H
  }

  ## Expected Hessian
  if (expected && !is.null(deriv2$hessian)) {
    deriv2$hessian <- tweedie_expected_hessian(d, deriv2$hessian, n)
  }

  ## return score or hessian or list of both
  rval <- list()
  rval$score   <- prep_deriv2_return(deriv2$score,   deriv2$which$score,   drop = drop, distribution_names = names(d))
  rval$hessian <- prep_deriv2_return(deriv2$hessian, deriv2$which$hessian, drop = drop, distribution_names = names(d))
  if (length(rval) == 1L) rval <- rval[[1L]]
  return(rval)
}

## Derivatives involving the power index p (observed, vectorized). 'par' is a
## list of mu, phi, power recycled to length(x). Finite differences in p:
## 5-point stencils of the log-density (score) or of the analytic phi score
## (phi:p), a 7-point stencil of the log-density (p:p); mu:p is analytic.
## NaN for p = 0 and p = 1, 0 outside the support, NA for NA input.
tweedie_dpower <- function(x, par, what = c("score", "mu:power", "phi:power", "power:power")) {
  what <- match.arg(what)
  mu <- par$mu; phi <- par$phi; p <- par$power
  na  <- is.na(x) | is.na(mu) | is.na(phi) | is.na(p)
  ok  <- !na & p > 1 & phi > 0 & mu > 0 & is.finite(x)
  out <- !na & is.finite(x) & (x < 0 | (x == 0 & p >= 2))   # outside the support

  rval <- rep(NaN, length(x))
  rval[na]  <- NA_real_
  rval[out] <- 0
  i <- which(ok & !out)
  if (!length(i)) return(rval)
  x <- x[i]; mu <- mu[i]; phi <- phi[i]; p <- p[i]

  if (what == "mu:power") {
    rval[i] <- -(x - mu) * log(mu) * mu^(-p) / phi
    return(rval)
  }

  ## Step sizes; the log-density varies on a scale proportional to p - 1 as
  ## p approaches 1, so the step shrinks with p - 1 (and with 2 - p for x = 0,
  ## where the point mass exists only for 1 < p < 2). The stencils (up to 3 h
  ## away from p) stay inside the valid range.
  h <- if (what == "power:power") 5e-3 else 1e-3
  h <- pmin(h, (p - 1) / 40)
  h <- ifelse(x == 0, pmin(h, (2 - p) / 40), h)

  f <- if (what == "phi:power") {
    function(pp) {
      s <- list(phi = numeric(length(x)))
      .Call("c_deriv_TweedieX", x, list(mu = mu, phi = phi, power = pp), s, NULL, FALSE, 1L, PACKAGE = "distributions3")
      s$phi
    }
  } else {
    function(pp) dtweediex(x, mu, phi, pp, log = TRUE)
  }

  rval[i] <- if (what == "power:power") {
    (2 * f(p + 3 * h) - 27 * f(p + 2 * h) + 270 * f(p + h) - 490 * f(p) +
       270 * f(p - h) - 27 * f(p - 2 * h) + 2 * f(p - 3 * h)) / (180 * h^2)
  } else {
    (f(p - 2 * h) - 8 * f(p - h) + 8 * f(p + h) - f(p + 2 * h)) / (12 * h)
  }
  rval
}

## Expected Hessian: mu:mu = -1 / (phi mu^p), mu:phi = mu:power = 0 in closed
## form; the other elements by numerical integration of the observed Hessian
## over the distribution (including the point mass at zero for 1 < p < 2).
tweedie_expected_hessian <- function(d, H, n) {
  k  <- length(d)
  nm <- names(H)
  res <- setNames(lapply(nm, function(i) rep(NA_real_, k)), nm)

  for (j in seq_len(k)) {
    mu <- d$mu[j]; phi <- d$phi[j]; p <- d$power[j]
    if (anyNA(c(mu, phi, p))) next
    if (!(phi > 0 && (p == 0 || (p >= 1 && mu > 0)))) {
      for (e in nm) res[[e]][j] <- NaN
      next
    }
    if ("mu" %in% nm)       res[["mu"]][j]       <- if (p == 0) -1 / phi else -1 / (phi * mu^p)
    if ("mu:phi" %in% nm)   res[["mu:phi"]][j]   <- 0
    if ("mu:power" %in% nm) res[["mu:power"]][j] <- if (p %in% c(0, 1)) NaN else 0

    num <- intersect(nm, c("phi", "phi:power", "power"))
    if (!length(num)) next
    if (p == 1) { for (e in num) res[[e]][j] <- NaN; next }

    dj <- d[j]
    for (e in num) {
      if (p == 0 && e != "phi") { res[[e]][j] <- NaN; next }
      ## integrand: observed hessian element times density
      hj <- function(y) as.vector(deriv2.TweedieX(dj, y, which = e, order = 2L, drop = TRUE))
      fn <- function(y) {
        w <- pdf(dj, y)
        r <- hj(y) * w
        r[w == 0] <- 0  # density underflows (huge |y|): no contribution
        r
      }
      ## (0, mu) on the log scale, y = exp(u), with the Jacobian combined on
      ## the log scale: the density can have an integrable singularity at 0+
      ## (y^(alpha - 1) for 1 < p < 2) which overflows for tiny y
      v <- if (p == 0) {
        stats::integrate(fn, -Inf, mu, rel.tol = 1e-8, subdivisions = 1000L)$value
      } else {
        fu <- function(u) {
          y <- exp(u)
          w <- exp(log_pdf(dj, y) + u)
          r <- hj(y) * w
          r[w == 0] <- 0  # density (times Jacobian) underflows: no contribution
          r[y == 0] <- 0  # exp(u) underflows to 0: measure zero (density may be Inf there)
          r
        }
        stats::integrate(fu, -Inf, log(mu), rel.tol = 1e-8, subdivisions = 1000L)$value
      }
      v <- v + stats::integrate(fn, mu, Inf, rel.tol = 1e-8, subdivisions = 1000L)$value
      ## point mass at zero
      if (p > 1 && p < 2) {
        v <- v + pdf(dj, 0) * as.vector(deriv2.TweedieX(dj, 0, which = e, order = 2L, drop = TRUE))
      }
      res[[e]][j] <- v
    }
  }

  ## length(d) == 1 with longer (dummy) x: recycle as hessian.distribution()
  if (k == 1L && n > 1L) res <- lapply(res, rep_len, n)
  res
}


# ---------------------------------------------------------------------------
# Tweedie density, distribution, quantile, and random functions.
#
# The exported functions follow the base R conventions for the d/p/q/r
# functions: 'x' (density), 'q' (cdf), 'p' (quantile probabilities), and 'n'
# (random draws). The power index is called 'power', so 'p' is free for the
# quantile probabilities. The numerics are in src/c_TweedieX.c.
# ---------------------------------------------------------------------------

#' The Tweedie distribution: density, distribution, quantile and random functions
#'
#' Density, distribution function, quantile function and random generation for
#' the Tweedie distribution with mean `mu`, dispersion `phi`, and power index
#' `power`. See [TweedieX()] for the parametrization and the methods.
#' The `tweediex` names avoid masking the functions of the \pkg{tweedie}
#' package.
#'
#' @param x,q Vector of quantiles (`x` for the density, `q` for the cdf).
#' @param p Vector of probabilities.
#' @param n Number of observations. If `length(n) > 1`, the length is taken to be
#'   the number required.
#' @param mu,phi,power Vectors of mean, dispersion, and power index. Recycled to a
#'   common length (for `rtweediex()` to length `n`, as in [rnorm()]).
#' @param log,log.p logical. If `TRUE`, densities or probabilities are given as
#'   logarithms.
#' @param lower.tail logical. If `TRUE` (default), probabilities are
#'   \eqn{P(Y \le q)}, otherwise \eqn{P(Y > q)}.
#'
#' @return A numeric vector. Invalid parameters give `NaN`.
#' @name dtweediex
#' @examples
#' dtweediex(c(0, 1, 2), mu = 2, phi = 1, power = 1.5)
#' ptweediex(2, mu = 2, phi = 1, power = 1.5)
#' qtweediex(0.5, mu = 2, phi = 1, power = 1.5)
#' rtweediex(3, mu = 2, phi = 1, power = 2.5)
NULL

#' @rdname dtweediex
#' @export
dtweediex <- function(x, mu, phi, power, log = FALSE) {
  a <- tweedie_recycle(x, mu, phi, power)
  .Call("c_dtweediex", a$y, a$mu, a$phi, a$power, as.logical(log)[1L], PACKAGE = "distributions3")
}

#' @rdname dtweediex
#' @export
ptweediex <- function(q, mu, phi, power, lower.tail = TRUE, log.p = FALSE) {
  a <- tweedie_recycle(q, mu, phi, power)
  .Call("c_ptweediex", a$y, a$mu, a$phi, a$power, as.logical(lower.tail)[1L], as.logical(log.p)[1L],
        PACKAGE = "distributions3")
}

#' @rdname dtweediex
#' @export
qtweediex <- function(p, mu, phi, power, lower.tail = TRUE, log.p = FALSE) {
  a <- tweedie_recycle(p, mu, phi, power)
  rval <- .Call("c_qtweediex", a$y, a$mu, a$phi, a$power, as.logical(lower.tail)[1L], as.logical(log.p)[1L],
                PACKAGE = "distributions3")
  if (any(is.nan(rval) & !is.nan(a$y) & !is.na(a$y))) warning("NaNs produced")
  rval
}

#' @rdname dtweediex
#' @export
rtweediex <- function(n, mu, phi, power) {
  if (length(n) > 1L) n <- length(n)
  n <- suppressWarnings(as.integer(n))
  if (length(n) != 1L || is.na(n) || n < 0L) stop("invalid arguments")
  .Call("c_rtweediex", rep_len(as.double(mu), n), rep_len(as.double(phi), n),
        rep_len(as.double(power), n), PACKAGE = "distributions3")
}

## Recycle the arguments to a common length (0 if any is empty), as doubles
tweedie_recycle <- function(y, mu, phi, power) {
  len <- c(length(y), length(mu), length(phi), length(power))
  n   <- if (any(len == 0L)) 0L else max(len)
  list(y = rep_len(as.double(y), n), mu = rep_len(as.double(mu), n),
       phi = rep_len(as.double(phi), n), power = rep_len(as.double(power), n))
}
