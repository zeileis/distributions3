#' Create an F distribution
#'
#' @param df1 Numerator degrees of freedom. Can be any positive number.
#' @param df2 Denominator degrees of freedom. Can be any positive number.
#' @param lambda Non-centrality parameter. Can be any positive number.
#'   Defaults to `0`.
#'
#' @return A `FisherF` object.
#' @export
#'
#' @family continuous distributions
#'
#' @details
#'
#'   We recommend reading this documentation on
#'   <https://zeileis.github.io/distributions3/>, where the math
#'   will render with additional detail.
#'
#'   In the following, let \eqn{X} be a (non-central) F random variable with
#'   `df1` = \eqn{d_1}, `df2` = \eqn{d_2}, and non-centrality
#'   `lambda` = \eqn{\lambda}, i.e.,
#'   \eqn{X = (A / d_1) / (B / d_2)} with independent
#'   \eqn{A \sim \chi^2_{d_1}(\lambda)} and \eqn{B \sim \chi^2_{d_2}}.
#'   `lambda = 0` gives the central F distribution.
#'
#'   **Support**: \eqn{R^+}, the set of positive real numbers.
#'
#'   **Mean**:
#'   \deqn{
#'     \frac{d_2 (d_1 + \lambda)}{d_1 (d_2 - 2)}
#'   }{
#'     d_2 (d_1 + \lambda) / (d_1 (d_2 - 2))
#'   }
#'   for \eqn{d_2 > 2}, else `NaN`.
#'
#'   **Variance**:
#'   \deqn{
#'     2 \left(\frac{d_2}{d_1}\right)^2
#'     \frac{(d_1 + \lambda)^2 + (d_1 + 2 \lambda)(d_2 - 2)}{(d_2 - 2)^2 (d_2 - 4)}
#'   }{
#'     2 (d_2 / d_1)^2 ((d_1 + \lambda)^2 + (d_1 + 2 \lambda)(d_2 - 2)) / ((d_2 - 2)^2 (d_2 - 4))
#'   }
#'   for \eqn{d_2 > 4}, else `NaN`.
#'
#'   **Skewness and (excess) kurtosis**: With \eqn{a_r = d_1 + r \lambda}
#'   and \eqn{g = d_2 - 2}, let
#'   \eqn{P = a_1^2 + a_2 g},
#'   \eqn{Q = 2 a_1^3 + 3 a_1 a_2 g + a_3 g^2}, and
#'   \eqn{R = 12 a_1^4 + (a_1^4 + 24 a_1^2 a_2) g + (2 a_1^2 a_2 + 16 a_1 a_3) g^2 + (a_2^2 + 4 a_4) g^3}.
#'   Then the variance above equals \eqn{2 d_2^2 P / (d_1^2 g^2 (d_2 - 4))} and
#'   \deqn{
#'     \mathrm{skewness} = \frac{\sqrt{8 (d_2 - 4)} \, Q}{(d_2 - 6) P^{3/2}}, \qquad
#'     \mathrm{kurtosis} = \frac{3 (d_2 - 4) R}{(d_2 - 6)(d_2 - 8) P^2} - 3
#'   }{
#'     skewness = sqrt(8 (d_2 - 4)) Q / ((d_2 - 6) P^(3/2)),
#'     kurtosis = 3 (d_2 - 4) R / ((d_2 - 6)(d_2 - 8) P^2) - 3
#'   }
#'   for \eqn{d_2 > 6} and \eqn{d_2 > 8}, respectively, else `NaN`.
#'   For `df2 = Inf` the moments of the limit \eqn{A / d_1} are returned.
#'
#' @examples
#'
#' set.seed(27)
#'
#' X <- FisherF(5, 10, 0.2)
#' X
#'
#' random(X, 10)
#'
#' pdf(X, 2)
#' log_pdf(X, 2)
#'
#' cdf(X, 4)
#' quantile(X, 0.7)
#'
#' cdf(X, quantile(X, 0.7))
#' quantile(X, cdf(X, 7))
FisherF <- function(df1 = numeric(), df2 = numeric(), lambda = 0) {
  if (!is.numeric(df1))    df1    <- as.numeric(df1)
  if (!is.numeric(df2))    df2    <- as.numeric(df2)
  if (!is.numeric(lambda)) lambda <- as.numeric(lambda)
  if (length(df1) == 0L && length(df2) == 0L) lambda <- numeric()

  n <- c(df1 = length(df1), df2 = length(df2), lambda = length(lambda))
  stopifnot(
    "parameter lengths do not match (only scalars are allowed to be recycled)" =
      all(n == max(n) | n == 1L),
    "parameter 'df1' must be in (0, Inf]" = all(df1 > 0, na.rm = TRUE),
    "parameter 'df2' must be in (0, Inf]" = all(df2 > 0, na.rm = TRUE),
    "parameter 'lambda' must be in [0, Inf)" = all(lambda >= 0, na.rm = TRUE)
  )

  d <- data.frame(df1 = df1, df2 = df2, lambda = lambda)
  class(d) <- c("FisherF", "distribution")
  d
}

## Moments of the (non-central) F distribution. Shorthands: a, b, c, e are
## df1 + r * lambda (r = 1, ..., 4), the factors in the cumulants
## 2^(r - 1) (r - 1)! (df1 + r lambda) of the non-central chi-squared
## numerator; g = df2 - 2. The k-th moment exists only for df2 > 2k.
## df2 = Inf gives the limit chisq(df1, lambda) / df1.

#' @importFrom rlang check_dots_used
#' @export
mean.FisherF <- function(x, ...) {
  check_dots_used()
  if (!length(x)) return(numeric())
  a    <- x$df1 + x$lambda
  rval <- ifelse(x$df2 > 2, ifelse(is.infinite(x$df2), a / x$df1, x$df2 * a / (x$df1 * (x$df2 - 2))), NaN)
  setNames(rval, names(x))
}

#' @export
variance.FisherF <- function(x, ...) {
  a  <- x$df1 + x$lambda
  b  <- x$df1 + 2 * x$lambda
  g  <- x$df2 - 2
  P  <- a^2 + b * g
  rval <- ifelse(x$df2 > 4, ifelse(is.infinite(x$df2), 2 * b / x$df1^2, 2 * x$df2^2 * P / (x$df1^2 * g^2 * (x$df2 - 4))), NaN)
  setNames(rval, names(x))
}

#' @export
skewness.FisherF <- function(x, ...) {
  a  <- x$df1 + x$lambda
  b  <- x$df1 + 2 * x$lambda
  c  <- x$df1 + 3 * x$lambda
  g  <- x$df2 - 2
  P  <- a^2 + b * g
  Q  <- 2 * a^3 + 3 * a * b * g + c * g^2
  rval <- suppressWarnings(ifelse(x$df2 > 6, ifelse(is.infinite(x$df2), 8 * c / (2 * b)^1.5, sqrt(8 * (x$df2 - 4)) * Q / ((x$df2 - 6) * P^1.5)), NaN))
  setNames(rval, names(x))
}

#' @export
kurtosis.FisherF <- function(x, ...) {
  a  <- x$df1 + x$lambda
  b  <- x$df1 + 2 * x$lambda
  c  <- x$df1 + 3 * x$lambda
  e  <- x$df1 + 4 * x$lambda
  g  <- x$df2 - 2
  P  <- a^2 + b * g
  R  <- 12 * a^4 + (a^4 + 24 * a^2 * b) * g + (2 * a^2 * b + 16 * a * c) * g^2 + (b^2 + 4 * e) * g^3
  rval <- ifelse(x$df2 > 8, ifelse(is.infinite(x$df2), 12 * e / b^2, 3 * (x$df2 - 4) * R / ((x$df2 - 6) * (x$df2 - 8) * P^2) - 3), NaN)
  setNames(rval, names(x))
}

#' Draw a random sample from an F distribution
#'
#' @inherit FisherF examples
#'
#' @param x A `FisherF` object created by a call to [FisherF()].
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
random.FisherF <- function(x, n = 1L, drop = TRUE, ...) {
  n <- make_positive_integer(n)
  if (n == 0L) {
    return(numeric(0L))
  }
  FUN <- function(at, d) rf(n = at, df1 = d$df1, df2 = d$df2, ncp = d$lambda)
  apply_dpqr(d = x, FUN = FUN, at = n, type = "random", drop = drop)
}

#' Evaluate the probability mass function of an F distribution
#'
#' @inherit FisherF examples
#'
#' @param d A `FisherF` object created by a call to [FisherF()].
#' @param x A vector of elements whose probabilities you would like to
#'   determine given the distribution `d`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{d} be evaluated
#'   at all elements of \code{x} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{d} and \code{x} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to \code{\link[stats]{df}}.
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `probs` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(x)` columns (if `drop = FALSE`). In case of a vectorized distribution
#'   object, a matrix with `length(x)` columns containing all possible combinations.
#' @export
#'
pdf.FisherF <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) df(x = at, df1 = d$df1, df2 = d$df2, ncp = d$lambda, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "density", drop = drop, elementwise = elementwise)
}

#' @rdname pdf.FisherF
#' @export
#'
log_pdf.FisherF <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) df(x = at, df1 = d$df1, df2 = d$df2, ncp = d$lambda, log = TRUE)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "logLik", drop = drop, elementwise = elementwise)
}

#' Evaluate the cumulative distribution function of an F distribution
#'
#' @inherit FisherF examples
#'
#' @param d A `FisherF` object created by a call to [FisherF()].
#' @param x A vector of elements whose cumulative probabilities you would
#'   like to determine given the distribution `d`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{d} be evaluated
#'   at all elements of \code{x} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{d} and \code{x} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to \code{\link[stats]{pf}}.
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `probs` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(x)` columns (if `drop = FALSE`). In case of a vectorized distribution
#'   object, a matrix with `length(x)` columns containing all possible combinations.
#' @export
#'
cdf.FisherF <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) pf(q = at, df1 = d$df1, df2 = d$df2, ncp = d$lambda, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "probability", drop = drop, elementwise = elementwise)
}

#' Determine quantiles of an F distribution
#'
#' `quantile()` is the inverse of `cdf()`.
#'
#' @inherit FisherF examples
#' @inheritParams random.FisherF
#'
#' @param probs A vector of probabilities.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{x} be evaluated
#'   at all elements of \code{probs} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{x} and \code{probs} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to \code{\link[stats]{qf}}.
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
quantile.FisherF <- function(x, probs, drop = TRUE, elementwise = NULL, ...) {
  check_dots_used()
  if (!length(x)) return(numeric())
  FUN <- function(at, d) qf(at, df1 = d$df1, df2 = d$df2, ncp = d$lambda, ...)
  apply_dpqr(d = x, FUN = FUN, at = probs, type = "quantile", drop = drop, elementwise = elementwise)
}

#' Return the support of the FisherF distribution
#'
#' @param d An `FisherF` object created by a call to [FisherF()].
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param ... Currently not used.
#'
#' @return A vector of length 2 with the minimum and maximum value of the support.
#'
#' @export
support.FisherF <- function(d, drop = TRUE, ...) {
  min <- rep(0, length(d))
  max <- rep(Inf, length(d))
  make_support(min, max, d, drop = drop)
}

#' @exportS3Method
is_discrete.FisherF <- function(d, ...) {
  setNames(rep.int(FALSE, length(d)), names(d))
}

#' @exportS3Method
is_continuous.FisherF <- function(d, ...) {
  setNames(rep.int(TRUE, length(d)), names(d))
}
