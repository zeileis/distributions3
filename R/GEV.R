#' Create a Generalized Extreme Value (GEV) distribution
#'
#' The GEV distribution arises from the Extremal Types Theorem, which is rather
#' like the central limit theorem (see [Normal()]) but it relates to
#' the *maximum* of \eqn{n} i.i.d. random variables rather than to the sum.
#' If, after a suitable linear rescaling, the distribution of this maximum
#' tends to a non-degenerate limit as \eqn{n} tends to infinity then this limit
#' must be a GEV distribution. The requirement that the variables are independent
#' can be relaxed substantially. Therefore, the GEV distribution is often used
#' to model the maximum of a large number of random variables.
#'
#' @param mu The location parameter, written \eqn{\mu} in textbooks.
#'   `mu` can be any real number.  Defaults to `0`.
#' @param sigma The scale parameter, written \eqn{\sigma} in textbooks.
#'   `sigma` can be any positive number.  Defaults to `1`.
#' @param xi The shape parameter, written \eqn{\xi} in textbooks.
#'   `xi` can be any real number.  Defaults to `0`, which corresponds to a
#'   Gumbel distribution.
#'
#' @return A `GEV` object.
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
#'   In the following, let \eqn{X} be a GEV random variable with location
#'   parameter  `mu` = \eqn{\mu}, scale parameter `sigma` = \eqn{\sigma} and
#'   shape parameter `xi` = \eqn{\xi}.
#'
#'   **Support**:
#'   \eqn{(-\infty, \mu - \sigma / \xi)} for \eqn{\xi < 0};
#'   \eqn{(\mu - \sigma / \xi, \infty)} for \eqn{\xi > 0};
#'   and \eqn{R}, the set of all real numbers, for \eqn{\xi = 0}.
#'
#'   **Mean**: \eqn{\mu + \sigma[\Gamma(1 - \xi) - 1]/\xi} for
#'   \eqn{\xi < 1, \xi \neq 0}{\xi < 1, \xi != 0};
#'   \eqn{\mu + \sigma\gamma} for \eqn{\xi = 0}, where \eqn{\gamma}
#'   is Euler's constant, approximately equal to 0.57722; undefined otherwise.
#'
#'   **Median**: \eqn{\mu + \sigma[(\ln 2) ^ {-\xi} - 1]/\xi}{%
#'   \mu + \sigma[(ln 2)^(-\xi) - 1] / \xi} for \eqn{\xi \neq 0}{\xi != 0};
#'   \eqn{\mu - \sigma\ln(\ln 2)}{\mu - \sigma ln(ln 2)} for \eqn{\xi = 0}.
#'
#'   **Variance**:
#'   \eqn{\sigma^2 [\Gamma(1 - 2 \xi) - \Gamma(1 - \xi)^2] / \xi^2}
#'   for \eqn{\xi < 1 / 2, \xi \neq 0}{\xi < 1 / 2, \xi != 0};
#'   \eqn{\sigma^2 \pi^2 / 6} for \eqn{\xi = 0}; undefined otherwise.
#'
#'   **Probability density function (p.d.f)**:
#'
#'   If \eqn{\xi \neq 0}{\xi is not equal to 0} then
#'   \deqn{f(x) = \sigma ^ {-1} [1 + \xi (x - \mu) / \sigma] ^ {-(1 + 1/\xi)}%
#'          \exp\{-[1 + \xi (x - \mu) / \sigma] ^ {-1/\xi} \}}{%
#'        f(x) = (1 / \sigma) [1 + \xi (x - \mu) / \sigma] ^ {-(1 + 1/\xi)}%
#'          exp{ -[1 + \xi (x - \mu) / \sigma] ^ (-1/\xi)}}
#'   for \eqn{1 + \xi (x - \mu) / \sigma > 0}.  The p.d.f. is 0 outside the
#'   support.
#'
#'   In the \eqn{\xi = 0} (Gumbel) special case
#'   \deqn{f(x) = \sigma ^ {-1} \exp[-(x - \mu) / \sigma]%
#'         \exp\{-\exp[-(x - \mu) / \sigma] \}}{%
#'        f(x) = (1 / \sigma) exp[-(x - \mu) / \sigma]%
#'         exp{-exp[-(x - \mu) / \sigma]}}
#'   for \eqn{x} in \eqn{R}, the set of all real numbers.
#'
#'   **Cumulative distribution function (c.d.f)**:
#'
#'   If \eqn{\xi \neq 0}{\xi is not equal to 0} then
#'   \deqn{F(x) = \exp\{-[1 + \xi (x - \mu) / \sigma] ^ {-1/\xi} \}}{%
#'        F(x) = exp{ -[1 + \xi (x - \mu) / \sigma] ^ (-1/\xi)} }
#'   for \eqn{1 + \xi (x - \mu) / \sigma > 0}.  The c.d.f. is 0 below the
#'   support and 1 above the support.
#'
#'   In the \eqn{\xi = 0} (Gumbel) special case
#'   \deqn{F(x) = \exp\{-\exp[-(x - \mu) / \sigma] \}}{%
#'         F(x) = exp{ - exp[-(x - \mu) / \sigma]} }
#'   for \eqn{x} in \eqn{R}, the set of all real numbers.
#'
#' @examples
#'
#' set.seed(27)
#'
#' X <- GEV(1, 2, 0.1)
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
GEV <- function(mu = 0, sigma = 1, xi = 0) {
  if (!is.numeric(mu)) mu <- as.numeric(mu)
  if (!is.numeric(sigma)) sigma <- as.numeric(sigma)
  if (!is.numeric(xi)) xi <- as.numeric(xi)
  if (any(sigma <= 0, na.rm = TRUE)) {
    stop("sigma must be positive")
  }

  stopifnot(
    "parameter lengths do not match (only scalars are allowed to be recycled)" =
      length(mu) == length(sigma) & length(mu) == length(xi) |
        sum(c(length(mu) == 1, length(sigma) == 1, length(xi) == 1)) >= 2 |
        length(mu) == length(sigma) & length(xi) == 1 |
        length(mu) == length(xi) & length(sigma) == 1 |
        length(sigma) == length(xi) & length(mu) == 1
  )

  d <- data.frame(mu = mu, sigma = sigma, xi = xi)
  class(d) <- c("GEV", "distribution")
  d
}

#' @importFrom rlang check_dots_used
#' @export
mean.GEV <- function(x, ...) {
  check_dots_used()
  if (!length(x)) return(numeric())
  euler <- -digamma(1)
  rval <- ifelse(x$xi == 0,
    x$mu + x$sigma * euler,
    ifelse(x$xi < 1,
      x$mu + x$sigma * (gamma(1 - x$xi) - 1) / x$xi,
      Inf
    )
  )
  setNames(rval, names(x))
}

#' @export
variance.GEV <- function(x, ...) {
  g <- function(d, k) gamma(1 - k * d$xi)
  rval <- ifelse(x$xi == 0,
    x$sigma^2 * pi^2 / 6,
    ifelse(x$xi < 1 / 2,
      x$sigma^2 * (g(x, 2) - g(x, 1)^2) / x$xi^2,
      Inf
    )
  )
  setNames(rval, names(x))
}

#' @export
skewness.GEV <- function(x, ...) {
  g <- function(d, k) gamma(1 - k * d$xi)
  rval <- ifelse(x$xi == 0,
    # no useful zeta fn without adding a dependency
    {
      zeta3 <- 1.202056903159594014596
      12 * sqrt(6) * zeta3 / pi^3
    },
    ifelse(x$xi < 1 / 3,
      {
        s <- sign(x$xi)
        g1 <- g(x, 1)
        g2 <- g(x, 2)
        g3 <- g(x, 3)
        s * (g3 - 3 * g1 * g2 + 2 * g1^3) / (g2 - g1^2)^(3 / 2)
      },
      Inf
    )
  )
  setNames(rval, names(x))
}

#' @export
kurtosis.GEV <- function(x, ...) {
  g <- function(d, k) gamma(1 - k * d$xi)
  rval <- ifelse(x$xi == 0,
    12 / 5,
    ifelse(x$xi < 1 / 3,
      {
        g1 <- g(x, 1)
        g2 <- g(x, 2)
        g3 <- g(x, 3)
        g4 <- g(x, 4)
        (g4 - 4 * g3 * g1 - 3 * g2^2 + 12 * g2 * g1^2 - 6 * g1^4) / (g2 - g1^2)^2
      },
      Inf
    )
  )
  setNames(rval, names(x))
}

#' Draw a random sample from a GEV distribution
#'
#' @inherit GEV examples
#'
#' @param x A `GEV` object created by a call to [GEV()].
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
random.GEV <- function(x, n = 1L, drop = TRUE, ...) {
  n <- make_positive_integer(n)
  if (n == 0L) {
    return(numeric(0L))
  }
  FUN <- function(at, d) revdbayes::rgev(n = at, loc = d$mu, scale = d$sigma, shape = d$xi)
  apply_dpqr(d = x, FUN = FUN, at = n, type = "random", drop = drop)
}

#' Evaluate the probability mass function of a GEV distribution
#'
#' @inherit GEV examples
#'
#' @param d A `GEV` object created by a call to [GEV()].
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
pdf.GEV <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) revdbayes::dgev(x = at, loc = d$mu, scale = d$sigma, shape = d$xi, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "density", drop = drop, elementwise = elementwise)
}

#' @rdname pdf.GEV
#' @export
#'
log_pdf.GEV <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) revdbayes::dgev(x = at, loc = d$mu, scale = d$sigma, shape = d$xi, log = TRUE)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "logLik", drop = drop, elementwise = elementwise)
}

#' Evaluate the cumulative distribution function of a GEV distribution
#'
#' @inherit GEV examples
#'
#' @param d A `GEV` object created by a call to [GEV()].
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
cdf.GEV <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) revdbayes::pgev(q = at, loc = d$mu, scale = d$sigma, shape = d$xi, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "probability", drop = drop, elementwise = elementwise)
}

#' Determine quantiles of a GEV distribution
#'
#' `quantile()` is the inverse of `cdf()`.
#'
#' @inherit GEV examples
#' @inheritParams random.GEV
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
quantile.GEV <- function(x, probs, drop = TRUE, elementwise = NULL, ...) {
  check_dots_used()
  if (!length(x)) return(numeric())
  FUN <- function(at, d) revdbayes::qgev(p = at, loc = d$mu, scale = d$sigma, shape = d$xi, ...)
  apply_dpqr(d = x, FUN = FUN, at = probs, type = "quantile", drop = drop, elementwise = elementwise)
}

#' Return the support of a GEV distribution
#'
#' @param d An `GEV` object created by a call to [GEV()].
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param ... Currently not used.
#'
#' @return In case of a single distribution object, a numeric vector of length 2
#' with the minimum and maximum value of the support (if `drop = TRUE`, default)
#' or a `matrix` with 2 columns. In case of a vectorized distribution object, a
#' matrix with 2 columns containing all minima and maxima.
#'
#' @export
support.GEV <- function(d, drop = TRUE, ...) {
  min <- rep(-Inf, length(d))
  idx <- which(d$xi > 0)
  min[idx] <- d$mu[idx] - d$sigma[idx] / d$xi[idx]
  max <- rep(Inf, length(d))
  idx <- which(d$xi < 0)
  max[idx] <- d$mu[idx] - d$sigma[idx] / d$xi[idx]
  make_support(min, max, d, drop = drop)
}

#' @exportS3Method
is_discrete.GEV <- function(d, ...) {
  setNames(rep.int(FALSE, length(d)), names(d))
}

#' @exportS3Method
is_continuous.GEV <- function(d, ...) {
  setNames(rep.int(TRUE, length(d)), names(d))
}

#' @rdname crps.distribution
#' @importFrom rlang check_dots_used
#' @exportS3Method scoringRules::crps GEV
crps.GEV <- function(y, x, drop = TRUE, elementwise = NULL, ...) {
  check_dots_used()
  if (!requireNamespace("scoringRules", quietly = TRUE)) NextMethod() ## nocov
  FUN <- function(at, d) scoringRules::crps_gev(y = at, location = d$mu, scale = d$sigma, shape = d$xi)
  apply_dpqr(d = y, FUN = FUN, at = x, type = "crps", drop = drop, elementwise = elementwise)
}

# ---------------------------------------------------------------------------
# GEV: methods for score/hessian (documented on ?score-hessian for now)
# ---------------------------------------------------------------------------

#
# With z = (x - mu) / sigma, s = 1 + xi * z, u = xi * z, L = log(s) and
# t = s^(-1 / xi) (t = exp(-z) for xi = 0; t ~ Exp(1) if X ~ GEV), the
# log-density on the support (s > 0) is
#
#   log f(x) = -log(sigma) + g(z, xi),   g(z, xi) = -(1 + 1 / xi) * L - t.
#
# Partial derivatives of g:
#
#   g_z     = (t - 1 - xi) / s
#   g_xi    = (1 - t) * A - z / s
#   g_zz    = (1 + xi) * (xi - t) / s^2
#   g_zxi   = (t * A - 1) / s - (t - 1 - xi) * z / s^2
#   g_xixi  = -t * A^2 + (1 - t) * dA + z^2 / s^2
#
# with A = L / xi^2 - z / (xi * s) = z^2 * a(u) and dA = dA / dxi = z^3 * da(u).
# Score and Hessian follow from the chain rule with dz/dmu = -1 / sigma and
# dz/dsigma = -z / sigma. a(u) and da(u) cancel badly for small |u| and are
# evaluated by their Taylor series there:
#
#   a(u)  = sum_k (-1)^k       (k + 1)         / (k + 2) u^k
#   da(u) = sum_k (-1)^(k + 1) (k + 1) (k + 2) / (k + 3) u^k
#
# (16 terms for |u| < 0.1; max. relative error 2e-14 against mpmath).
#
# The expected Hessian (Prescott and Walden, 1980) exists for xi > -1/2. With
# p = (1 + xi)^2 Gamma(1 + 2 xi), G = Gamma(2 + xi), gamma = Euler's constant,
# and q = G (digamma(1 + xi) + (1 + xi) / xi), at sigma = 1:
#
#   mu       = -p
#   sigma    = -(1 - 2 G + p) / xi^2
#   xi       = -(pi^2 / 6 + (1 - gamma + 1 / xi)^2 - 2 q / xi + p / xi^2) / xi^2
#   mu:sigma = (p - G) / xi
#   mu:xi    = (q - p / xi) / xi
#   sigma:xi = (1 - gamma + (1 - G) / xi - q + p / xi) / xi^2
#
# The terms involving mu/sigma are divided by sigma^2 and sigma, respectively.
# All but mu cancel badly for small |xi| and are evaluated by their Taylor
# series for |xi| < 0.15 (26 terms; coefficients computed by a Cauchy contour
# integral at 80 digits, checked against sympy; max. relative error 1e-12
# against mpmath). For xi <= -1/2 the expected Hessian is infinite and NaN is
# returned.

## Horner scheme for the polynomial sum_j coef[j] x^(j - 1)
gev_horner <- function(x, coef) {
  rval <- coef[length(coef)] + 0 * x
  for (j in rev(seq_len(length(coef) - 1L))) rval <- rval * x + coef[j]
  rval
}

## Replace 'direct' by the Taylor series where |u| < tol
gev_series <- function(u, direct, coef, tol) {
  idx <- which(abs(u) < tol)
  if (length(idx)) direct[idx] <- gev_horner(u[idx], coef)
  direct
}

## Series coefficients of a(u) and da(u) (see above)
gev_coef_a  <- local({ k <- 0:15; (-1)^k * (k + 1) / (k + 2) })
gev_coef_da <- local({ k <- 0:15; (-1)^(k + 1) * (k + 1) * (k + 2) / (k + 3) })

gev_a  <- function(u) gev_series(u, (log1p(u) - u / (1 + u)) / u^2, gev_coef_a, tol = 0.1)
gev_da <- function(u) gev_series(u, (2 * (u / (1 + u) - log1p(u)) + (u / (1 + u))^2) / u^3, gev_coef_da, tol = 0.1)

## Taylor coefficients (in xi, at xi = 0) of the expected Hessian at sigma = 1
gev_ehess_coef <- list(
  "sigma" = c(
    -1.8236806608528795, 0.66496981432054814, -4.9957101318610846, 7.2678420707094409,
    -16.399200223874523, 31.783275578366219, -64.09594240429881, 127.95720799443247,
    -256.01623460522165, 511.99390320013646, -1024.0021643824662, 2047.9994054774529,
    -4096.0002894781792, 8192.0000018887258, -16384.000064747499, 32768.000029763331,
    -65536.000025396643, 131072.0000165212, -262144.00001160562, 524288.00000784139,
    -1048576.0000053241, 2097152.0000035879, -4194304.0000024131, 8388608.0000016186,
    -16777216.000001084, 33554432.000000723
  ),
  "xi" = c(
    -2.4236060551770287, 5.4502140978602176, -14.301895501588152, 29.779348399063753,
    -62.075981241605099, 125.94865214444874, -254.01021544863897, 509.99055195330442,
    -1022.0002128989637, 2045.9983116672615, -4093.9996802359515, 8189.9996667122359,
    -16381.999881815022, 32765.999930646176, -65533.999972013982, 131069.99998791929,
    -262141.9999963498, 524285.99999973626, -1048574.0000010331, 2097150.0000013229,
    -4194302.000001221, 8388606.0000009928, -16777214.000000756, 33554430.000000555,
    -67108862.000000395, 134217726.00000028
  ),
  "mu:sigma" = c(
    0.42278433509846713, 2.2355209912793192, -0.58339289507346181, 5.0699591426145991,
    -7.2681090527781862, 16.410354269592656, -31.786128224187376, 64.098046337639516,
    -127.95812756827129, 256.01672499367248, -511.99414414157229, 1024.0022860562726,
    -2047.9994662703441, 4096.0003199317362, -8192.0000171236607, 16384.000072369279,
    -32768.000033575438, 65536.000027303133, -131072.00001747461, 262144.0000120824,
    -524288.00000807981, 1048576.0000054433, -2097152.0000036475, 4194304.0000024429,
    -8388608.0000016335, 16777216.000001092
  ),
  "mu:xi" = c(
    -0.41184033042643969, 0.2509079879131878, -3.7839071042725707, 6.3592950663535746,
    -15.361701908449469, 30.784164634536143, -63.088065756292657, 126.95384964327943,
    -255.01371541538114, 510.99246851815627, -1023.0013103145214, 2046.9989193652486,
    -4095.0000153106225, 8190.9998495354166, -16382.99998090304, 32766.99998401686,
    -65535.000000611806, 131071.00000317364, -262143.00000445446, 524287.00000402721,
    -1048575.0000032978, 2097151.000002515, -4194303.0000018468, 8388607.0000013206,
    -16777215.000000928, 33554431.000000644
  ),
  "sigma:xi" = c(
    -0.33248490716027407, 3.7096580935190566, -6.3590280842848292, 15.350547862731338,
    -30.781311988714986, 63.085961822951958, -126.9529300694406, 255.01322502693031,
    -510.99222757672044, 1023.0011886407149, -2046.9988585723572, 4094.9999848570651,
    -8190.9998343004809, 16382.999973281261, -32766.999980204753, 65534.999998705316,
    -131071.00000222026, 262143.00000397771, -524287.00000378885, 1048575.0000031786,
    -2097151.0000024554, 4194303.000001817, -8388607.0000013057, 16777215.00000092,
    -33554431.000000641, 67108863.00000044
  )
)

## Expected Hessian at sigma = 1 for the requested elements 'which'
## (names as used by prep_deriv2_object(), e.g. "mu", "mu:sigma")
gev_expected_hessian <- function(xi, which) {
  ## Not defined for xi <= -1/2 (NA avoids warnings from gamma())
  xd <- xi
  xd[which(!(xi > -0.5))] <- NA_real_
  p  <- (1 + xd)^2 * gamma(1 + 2 * xd)
  G  <- gamma(2 + xd)
  q  <- G * (digamma(1 + xd) + (1 + xd) / xd)
  eg <- -digamma(1)

  rval <- lapply(setNames(which, which), function(par) {
    direct <- switch(par,
      "mu"       = -p,
      "sigma"    = -(1 - 2 * G + p) / xd^2,
      "xi"       = -(pi^2 / 6 + (1 - eg + 1 / xd)^2 - 2 * q / xd + p / xd^2) / xd^2,
      "mu:sigma" = (p - G) / xd,
      "mu:xi"    = (q - p / xd) / xd,
      "sigma:xi" = (1 - eg + (1 - G) / xd - q + p / xd) / xd^2)
    if (par != "mu") direct <- gev_series(xd, direct, gev_ehess_coef[[par]], tol = 0.15)
    direct[which(!(xi > -0.5) & !is.na(xi))] <- NaN
    direct
  })
  return(rval)
}

#' @rdname score-hessian
#' @name score-hessian
#' @usage NULL
#' @exportS3Method
score.GEV <- function(d, x, which = NULL, drop = TRUE, ...) {
  ## Calculating scores via the deriv2 method
  deriv2(d, x, which, order = 1L, drop = drop, ...)
}

#' @rdname score-hessian
#' @name score-hessian
#' @usage NULL
#' @exportS3Method
hessian.GEV <- function(d, x, which = NULL, drop = TRUE, expected = FALSE, ...) {
  stopifnot("argument 'expected' must be TRUE or FALSE" = isTRUE(expected) || isFALSE(expected))
  if (expected && (missing(x) || is.null(x))) x <- 0 # dummy

  ## Calculating Hessian via the deriv2 method
  deriv2(d, x, which = which, order = 2L, drop = drop, expected = expected, ...)
}

## Score and Hessian of the GEV distribution in plain R (see the formulas
## above). Same interface and return structure as deriv2.distribution
## (see prep_deriv2_object() and prep_deriv2_return()).
##
## Conventions (as in the C deriv code):
## - NA in 'x' (observed case) or in a parameter gives NA.
## - 'x' outside the support (1 + xi * z <= 0) gives 0, as the log-density
##   is constant (-Inf) there.
## - For expected = TRUE the Hessian does not depend on 'x'; NaN for xi <= -1/2.
#' @exportS3Method
deriv2.GEV <- function(d, x, which = NULL, order = 1:2, drop = TRUE, expected = FALSE, cores = 1L, ...) {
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
    z   <- rep_len((as.double(x) - d$mu) / d$sigma, n)
    ## Outside the support: dummy z = 0 (avoids warnings), result set to 0 below
    out <- which(1 + d$xi * z <= 0)
    z[out] <- 0
    u   <- d$xi * z
    s   <- 1 + u
    r   <- log1p(u) / u # L / u, i.e. -log(t) = z * r
    r[which(u == 0)] <- 1
    t   <- exp(-z * r)
    gz  <- (t - 1 - d$xi) / s
    ## Only needed for derivatives with respect to xi
    if (any(grepl("xi", c(names(deriv2$score), if (obs) names(deriv2$hessian)))))
      A <- z^2 * gev_a(u)
  }

  ## Calculating scores if requested
  for (par in names(deriv2$score)) {
    rval <- switch(par,
      "mu"    = -gz / d$sigma,
      "sigma" = -(1 + z * gz) / d$sigma,
      "xi"    = (1 - t) * A - z / s)
    rval[out] <- 0
    deriv2$score[[par]] <- rval
  }

  ## Calculating Hessian if requested
  if (obs) {
    gzz <- (1 + d$xi) * (d$xi - t) / s^2
    if (any(grepl("xi", names(deriv2$hessian))))
      gzxi <- (t * A - 1) / s - (t - 1 - d$xi) * z / s^2
    for (par in names(deriv2$hessian)) {
      rval <- switch(par,
        "mu"       = gzz / d$sigma^2,
        "sigma"    = (1 + z^2 * gzz + 2 * z * gz) / d$sigma^2,
        "xi"       = -t * A^2 + (1 - t) * z^3 * gev_da(u) + z^2 / s^2,
        "mu:sigma" = (z * gzz + gz) / d$sigma^2,
        "mu:xi"    = -gzxi / d$sigma,
        "sigma:xi" = -z * gzxi / d$sigma)
      rval[out] <- 0
      deriv2$hessian[[par]] <- rval
    }
  } else if (!is.null(deriv2$hessian)) {
    ## Expected Hessian (at sigma = 1), scaled by sigma, recycled to length n
    eh <- gev_expected_hessian(d$xi, names(deriv2$hessian))
    for (par in names(eh)) {
      scale <- switch(par, "xi" = 1, "mu:xi" = , "sigma:xi" = d$sigma, d$sigma^2)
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
