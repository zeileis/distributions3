#' Create a Tukey distribution
#'
#' Tukey's studentized range distribution, used for Tukey's
#' honestly significant differences test in ANOVA.
#'
#' @param nmeans Sample size for each range.
#' @param df Degrees of freedom.
#' @param nranges Number of groups being compared.
#'
#' @return A `Tukey` object.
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
#'   **Support**: \eqn{R^+}, the set of positive real numbers.
#'
#'   Other properties of Tukey's Studentized Range Distribution
#'   are omitted, largely because the distribution is not fun
#'   to work with.
#'
#' @examples
#'
#' set.seed(27)
#'
#' X <- Tukey(4L, 16L, 2L)
#' X
#'
#' cdf(X, 4)
#' quantile(X, 0.7)
Tukey <- function(nmeans = numeric(), df = numeric(), nranges = numeric()) {
  if (!is.numeric(nmeans))  nmeans  <- as.numeric(nmeans)
  if (!is.numeric(df))      df      <- as.numeric(df)
  if (!is.numeric(nranges)) nranges <- as.numeric(nranges)

  ## Bounds as in stats::ptukey(), which returns NaN outside of them
  n <- c(nmeans = length(nmeans), df = length(df), nranges = length(nranges))
  stopifnot(
    "parameter lengths do not match (only scalars are allowed to be recycled)" =
      all(n == max(n) | n == 1L),
    "parameter 'nmeans' must be in [2, Inf)" = all(nmeans >= 2, na.rm = TRUE),
    "parameter 'df' must be in [2, Inf]" = all(df >= 2, na.rm = TRUE),
    "parameter 'nranges' must be in [1, Inf)" = all(nranges >= 1, na.rm = TRUE)
  )

  d <- data.frame(nmeans = nmeans, df = df, nranges = nranges)
  class(d) <- c("Tukey", "distribution")
  d
}

#' Draw a random sample from a Tukey distribution
#'
#' @inherit Tukey examples
#'
#' @param x A `Tukey` object created by a call to [Tukey()].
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
random.Tukey <- function(x, n = 1L, drop = TRUE, ...) {
  n <- make_positive_integer(n)
  if (n == 0L) return(numeric(0L))
  rtukey <- function(n, nmeans, df, nranges = 1) qtukey(runif(n), nmeans = nmeans, df = df, nranges = nranges)
  FUN <- function(at, d) rtukey(n = at, nmeans = d$nmeans, df = d$df, nranges = d$nranges)
  apply_dpqr(d = x, FUN = FUN, at = n, type = "random", drop = drop)
}


#' Evaluate the probability density function of a Tukey distribution
#'
#' Base R has no density for the studentized range distribution, so it is
#' computed numerically by differentiating the representation used by
#' \code{\link[stats]{ptukey}} (see Details).
#'
#' @inherit Tukey examples
#'
#' @param d A `Tukey` object created by a call to [Tukey()].
#' @param x A vector of elements whose densities you would like to
#'   determine given the distribution `d`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{d} be evaluated
#'   at all elements of \code{x} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{d} and \code{x} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Currently only `log` (logical, default `FALSE`) for `pdf()`.
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @details
#'   Let \eqn{k} = `nmeans`, \eqn{\nu} = `df`, and \eqn{r} = `nranges`. The
#'   range \eqn{W} of \eqn{k} independent standard normal variables has density
#'   \deqn{
#'     g(w) = \frac{k (k - 1)}{2 \pi} e^{-w^2 / 4}
#'       \int_{-\infty}^{\infty} e^{-t^2}
#'       [\Phi(t + w/2) - \Phi(t - w/2)]^{k - 2} \, dt
#'   }{
#'     g(w) = k (k - 1) / (2 pi) exp(-w^2 / 4) int exp(-t^2) [Phi(t + w/2) - Phi(t - w/2)]^(k - 2) dt
#'   }
#'   and distribution function \eqn{G(w)} = `ptukey(w, k, Inf)`. The density of
#'   the (maximum over \eqn{r} groups of the) studentized range is
#'   \deqn{
#'     f(q) = \int_0^\infty r \, G(q s)^{r - 1} g(q s) \, s \, h(s) \, ds,
#'   }{
#'     f(q) = int_0^Inf r G(q s)^(r - 1) g(q s) s h(s) ds,
#'   }
#'   where \eqn{h} is the density of \eqn{s = \sqrt{\chi^2_\nu / \nu}}{s = sqrt(chisq_nu / nu)};
#'   for \eqn{\nu = \infty} it is \eqn{r G(q)^{r - 1} g(q)}. The inner
#'   integral uses the trapezoidal rule on \eqn{t \in [-6, 6]}{t in [-6, 6]}
#'   (exponentially accurate for this integrand), the outer one
#'   \code{\link[stats]{integrate}} with relative tolerance `1e-10`. For
#'   `nmeans = 2` (where \eqn{q / \sqrt{2}}{q / sqrt(2)} is the absolute value of
#'   a \eqn{t_\nu} variable) the result agrees with the closed form to about
#'   `1e-13`. Note that \code{\link[stats]{ptukey}} itself is less accurate for
#'   small `df` (absolute errors up to about `1e-3` for `df = 2`). Each
#'   evaluation takes a few milliseconds.
#'
#' @family Tukey distribution
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `x` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(x)` columns (if `drop = FALSE`). In case of a vectorized distribution
#'   object, a matrix with `length(x)` columns containing all possible combinations.
#' @export
pdf.Tukey <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) dtukey(x = at, nmeans = d$nmeans, df = d$df, nranges = d$nranges, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "density", drop = drop, elementwise = elementwise)
}

#' @rdname pdf.Tukey
#' @export
log_pdf.Tukey <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) dtukey(x = at, nmeans = d$nmeans, df = d$df, nranges = d$nranges, log = TRUE)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "logLik", drop = drop, elementwise = elementwise)
}

#' Evaluate the cumulative distribution function of a Tukey distribution
#'
#' @inherit Tukey examples
#'
#' @param d A `Tukey` distribution created by a call to [Tukey()].
#' @param x A vector of elements whose cumulative probabilities you would
#'   like to determine given the distribution `d`.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{d} be evaluated
#'   at all elements of \code{x} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{d} and \code{x} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to \code{\link[stats]{ptukey}}.
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @family Tukey distribution
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `probs` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(x)` columns (if `drop = FALSE`). In case of a vectorized distribution
#'   object, a matrix with `length(x)` columns containing all possible combinations.
#' @export
cdf.Tukey <- function(d, x, drop = TRUE, elementwise = NULL, ...) {
  FUN <- function(at, d) ptukey(q = at, nmeans = d$nmeans, df = d$df, nranges = d$nranges, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "probability", drop = drop, elementwise = elementwise)
}

#' Determine quantiles of a Tukey distribution
#'
#' @inherit Tukey examples
#' @inheritParams cdf.Tukey
#'
#' @param probs A vector of probabilities.
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param elementwise logical. Should each distribution in \code{x} be evaluated
#'   at all elements of \code{probs} (\code{elementwise = FALSE}, yielding a matrix)?
#'   Or, if \code{x} and \code{probs} have the same length, should the evaluation be
#'   done element by element (\code{elementwise = TRUE}, yielding a vector)? The
#'   default of \code{NULL} means that \code{elementwise = TRUE} is used if the
#'   lengths match and otherwise \code{elementwise = FALSE} is used.
#' @param ... Arguments to be passed to \code{\link[stats]{qtukey}}.
#'   Unevaluated arguments will generate a warning to catch mispellings or other
#'   possible errors.
#'
#' @return In case of a single distribution object, either a numeric
#'   vector of length `probs` (if `drop = TRUE`, default) or a `matrix` with
#'   `length(probs)` columns (if `drop = FALSE`). In case of a vectorized
#'   distribution object, a matrix with `length(probs)` columns containing all
#'   possible combinations.
#'
#' @family Tukey distribution
#'
#' @importFrom rlang check_dots_used
#' @export
quantile.Tukey <- function(x, probs, drop = TRUE, elementwise = NULL, ...) {
  check_dots_used()
  if (!length(x)) return(numeric())
  FUN <- function(at, d) qtukey(p = at, nmeans = d$nmeans, df = d$df, nranges = d$nranges, ...)
  apply_dpqr(d = x, FUN = FUN, at = probs, type = "quantile", drop = drop, elementwise = elementwise)
}


#' Return the support of the Tukey distribution
#'
#' @param d An `Tukey` object created by a call to [Tukey()].
#' @param drop logical. Should the result be simplified to a vector if possible?
#' @param ... Currently not used.
#'
#' @return A vector of length 2 with the minimum and maximum value of the support.
#'
#' @export
support.Tukey <- function(d, drop = TRUE, ...) {
  min <- rep(0, length(d))
  max <- rep(Inf, length(d))
  make_support(min, max, d, drop = drop)
}

#' @exportS3Method
is_discrete.Tukey <- function(d, ...) {
  setNames(rep.int(FALSE, length(d)), names(d))
}

#' @exportS3Method
is_continuous.Tukey <- function(d, ...) {
  setNames(rep.int(TRUE, length(d)), names(d))
}

## Density of the studentized range distribution (internal, not exported;
## see the Details in ?pdf.Tukey). Vectorised over all arguments.
dtukey <- function(x, nmeans, df, nranges = 1, log = FALSE) {
  d <- mapply(dtukey1, x, nmeans, df, nranges, USE.NAMES = FALSE)
  if (!length(d)) d <- numeric()
  if (log) log(d) else d
}

## Scalar kernel of dtukey()
dtukey1 <- function(x, nmeans, df, nranges) {
  if (anyNA(c(x, nmeans, df, nranges))) return(NA_real_)
  if (x < 0 || is.infinite(x)) return(0)

  ## Density of the range of k standard normals, vectorised over w >= 0.
  ## Uses phi(x) phi(x + w) = exp(-w^2 / 4) exp(-t^2) / (2 pi) with
  ## t = x + w / 2; the trapezoidal rule on [-6, 6] is exponentially accurate
  ## for exp(-t^2) times a smooth function.
  tukey_range_pdf <- function(w, k) {
    h     <- 0.05
    t     <- seq(-6, 6, by = h)
    D     <- pnorm(outer(w / 2, t, "+")) - pnorm(outer(-w / 2, t, "+"))
    inner <- as.vector(D^(k - 2) %*% (h * exp(-t^2)))
    k * (k - 1) / (2 * pi) * exp(-w^2 / 4) * inner
  }

  ## Density of the maximum of 'nranges' ranges of 'nmeans' standard normals
  fW <- function(w) {
    rval <- nranges * tukey_range_pdf(w, nmeans)
    if (nranges != 1) rval <- rval * ptukey(w, nmeans, Inf, 1)^(nranges - 1)
    rval
  }
  if (is.infinite(df)) return(fW(x))

  ## Integrate over s = sqrt(chisq_df / df); split at the approximate mode
  ## s^2 = df / (df + x^2 / 2) of the integrand. abs.tol = 0 for relative
  ## accuracy in the tails.
  f  <- function(s) 2 * df * s^2 * dchisq(df * s^2, df) * fW(x * s)
  sm <- sqrt(df / (df + x^2 / 2))
  integrate(f, 0, sm, rel.tol = 1e-8, abs.tol = 0, subdivisions = 500L)$value +
    integrate(f, sm, Inf, rel.tol = 1e-8, abs.tol = 0, subdivisions = 500L)$value
}
