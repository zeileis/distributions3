# -------------------------------------------------------
# Checking Beta distribution
# -------------------------------------------------------

if (interactive()) { library("distributions3"); library("testthat") }

## distribution object and 'x' used for testing.
## Length of 'dd' and 'xx' must be identical and > 1L
dd <- Beta(c(0.5, 5, 1, 2, 2), c(0.5, 1, 3, 2, 5))
xx <- c(0.1, 0.3, 0.6, 0.2, 0.9)     # values for testing d/p, ....
pp <- c(0.25, 0.1, 0.5, 0.75, 0.99)  # probabilities for testing quantile method
stopifnot(length(dd) == length(xx), length(dd) == length(pp), is.null(names(dd)))

## Default arguments
test_that("testing that constructor function has correct arguments and defaults", {
  expect_identical(formals(Beta), as.pairlist(alist(alpha = 1, beta = 1)))
})

## Sufficient statistics
test_that("suff_stat.Beta is not yet implemented", {
  expect_error(suff_stat(Beta()), regexp = "no applicable method")
})

## Fitting
test_that("fit_mle.Beta is not yet implemented", {
  expect_error(fit_mle(Beta()), regexp = "no applicable method")
})

## Testing correctness of dpq methods
test_that("pdf.Beta/log_pdf.Beta returns correct values", {
  expect_equal(pdf(dd, xx),             dbeta(xx, dd$alpha, dd$beta),
        info = "pdf.Beta not equal to dbeta()")
  expect_equal(pdf(dd, xx, log = TRUE), dbeta(xx, dd$alpha, dd$beta, log = TRUE),
        info = "logarithm of pdf.Beta not equal to dbeta(..., log = TRUE)")
  expect_equal(log_pdf(dd, xx),         dbeta(xx, dd$alpha, dd$beta, log = TRUE),
        info = "log_pdf.Beta not equal to dbeta(..., log = TRUE)")
})

test_that("cdf.Beta returns correct values", {
  expect_equal(cdf(dd, xx),             pbeta(xx, dd$alpha, dd$beta),
        info = "cdf.Beta not equal to pbeta()")
  expect_equal(cdf(dd, xx, log = TRUE), pbeta(xx, dd$alpha, dd$beta, log = TRUE),
        info = "logarithm of cdf.Beta not equal to pbeta(..., log = TRUE)")
})

test_that("quantile.Beta returns correct values", {
  expect_equal(quantile(dd, pp),        qbeta(pp, dd$alpha, dd$beta),
        info = "quantile.Beta not equal to qbeta()")
})
test_that("quantile.Beta throws warning if p is out of range", {
  expect_warning(quantile(dd, -1e-10))
  expect_warning(quantile(dd, 1 + 1e-10))
})

## Testing correctness of moments
test_that("moments for Beta distribution return correct values", {
    expect_equal(mean(dd), dd$alpha / (dd$alpha + dd$beta),
        info = "mean.Beta incorrect")
    expect_equal(variance(dd),
        (dd$alpha * dd$beta) / ((dd$alpha + dd$beta)^2 * (dd$alpha + dd$beta + 1)),
        info = "variance.Beta incorrect")
    expect_equal(skewness(dd),
        2 * (dd$beta - dd$alpha) * sqrt(dd$alpha + dd$beta + 1) / ((dd$alpha + dd$beta + 2) * sqrt(dd$alpha * dd$beta)),
        info = "skewness.Beta incorrect")
    expect_equal(kurtosis(dd),
        (6 * ((dd$alpha - dd$beta)^2 * (dd$alpha + dd$beta + 1) - (dd$alpha * dd$beta) * (dd$alpha + dd$beta + 2))) /
        (dd$alpha * dd$beta * (dd$alpha + dd$beta + 2) * (dd$alpha + dd$beta + 3)),
        info = "kurtosis.Beta incorrect")
})

## Testing correctness of score
test_that("score for Beta distribution return correct values", {
    expect_equal(score(dd, xx, which = "alpha"),
        log(xx) - digamma(dd$alpha) + digamma(dd$alpha + dd$beta),
        info = "score for \"alpha\" returns incorrect values")
    expect_equal(score(dd, xx, which = "beta"),
        log1p(-xx) - digamma(dd$beta) + digamma(dd$alpha + dd$beta),
        info = "score for \"beta\" returns incorrect values")
})

## Testing correctness of hessian
test_that("observed hessian for Beta distribution return correct values", {
    expect_equal(hessian(dd, xx, which = "alpha", expected = FALSE),
        trigamma(dd$alpha + dd$beta) - trigamma(dd$alpha),
        info = "hessian for \"alpha\" returns incorrect values")
    expect_equal(hessian(dd, xx, which = "beta", expected = FALSE),
        trigamma(dd$alpha + dd$beta) - trigamma(dd$beta),
        info = "hessian for \"beta\" returns incorrect values")

    # Cross derivative
    expect_equal(hessian(dd, xx, which = "alpha:beta", expected = FALSE),
        trigamma(dd$alpha + dd$beta),
        info = "hessian for \"alpha:beta\" returns incorrect values")
    expect_equal(hessian(dd, xx, which = "beta:alpha", expected = FALSE),
        trigamma(dd$alpha + dd$beta),
        info = "hessian for \"beta:alpha\" returns incorrect values")
})

test_that("expected hessian for Beta distribution return correct values", {
    expect_equal(hessian(dd, xx, which = "alpha", expected = TRUE),
        trigamma(dd$alpha + dd$beta) - trigamma(dd$alpha),
        info = "hessian for \"alpha\" returns incorrect values")
    expect_equal(hessian(dd, xx, which = "beta", expected = TRUE),
        trigamma(dd$alpha + dd$beta) - trigamma(dd$beta),
        info = "hessian for \"beta\" returns incorrect values")

    # Cross derivative
    expect_equal(hessian(dd, xx, which = "beta:alpha", expected = TRUE),
        trigamma(dd$alpha + dd$beta),
        info = "hessian for \"beta:alpha\" returns incorrect values")
    expect_equal(hessian(dd, xx, which = "alpha:beta", expected = TRUE),
        trigamma(dd$alpha + dd$beta),
        info = "hessian for \"alpha:beta\" returns incorrect values")
})

test_that("deriv2 returns list of score and hessian matrices", {
    expect_silent(tmp <- distributions3:::deriv2(dd, xx))
    expect_identical(tmp$score, score(dd, xx))
    expect_identical(tmp$hessian, hessian(dd, xx))
})

