# -------------------------------------------------------
# Checking Exponential distribution
# -------------------------------------------------------

if (interactive()) { library("distributions3"); library("testthat") }

## distribution object and 'x' used for testing.
## Length of 'dd' and 'xx' must be identical and > 1L
dd <- Exponential(c(1, 0.2, 3))
xx <- 1:3                        # values for testing d/p, ....
pp <- c(0.25, 0.5, 0.75)         # probabilities for testing quantile method
stopifnot(length(dd) == length(xx), length(dd) == length(pp), is.null(names(dd)))

## Default arguments
test_that("testing that constructor function has correct arguments and defaults", {
  expect_identical(formals(Exponential), as.pairlist(alist(rate = 1)))
})

## Sufficient statistics
test_that("suff_stat.Exponential works correctly", {
  ss <- list(sum = sum(1:3), samples = 3)
  expect_equal(suff_stat(Exponential(), 1:3), ss)

  expect_error(suff_stat(Exponential(), "abc"))
  expect_error(suff_stat(Exponential(), -1))
})

## Fitting
test_that("fit_mle.Exponential works correctly", {
  expect_equal(fit_mle(Exponential(), c(1, 2, 6)), Exponential(1 / 3))
})

## Testing correctness of dpq methods
test_that("pdf.Exponential/log_pdf.Exponential returns correct values", {
  expect_equal(pdf(dd, xx),             dexp(xx, dd$rate),
        info = "pdf.Exponential not equal to dexp()")
  expect_equal(pdf(dd, xx, log = TRUE), dexp(xx, dd$rate, log = TRUE),
        info = "logarithm of pdf.Exponential not equal to dexp(..., log = TRUE)")
  expect_equal(log_pdf(dd, xx),         dexp(xx, dd$rate, log = TRUE),
        info = "log_pdf.Exponential not equal to dexp(..., log = TRUE)")
})

test_that("cdf.Exponential returns correct values", {
  expect_equal(cdf(dd, xx),             pexp(xx, dd$rate),
        info = "cdf.Exponential not equal to pexp()")
  expect_equal(cdf(dd, xx, log = TRUE), pexp(xx, dd$rate, log = TRUE),
        info = "logarithm of cdf.Exponential not equal to pexp(..., log = TRUE)")
})

test_that("quantile.Exponential returns correct values", {
  expect_equal(quantile(dd, pp),        qexp(pp, dd$rate),
        info = "quantile.Exponential not equal to qexp()")
})


## Testing correctness of moments
test_that("moments for Exponential distribution return correct values", {
    expect_equal(mean(dd), 1 / dd$rate,
        info = "mean.Exponential incorrect")
    expect_equal(variance(dd), 1 / dd$rate^2,
        info = "variance.Exponential incorrect")
    expect_equal(skewness(dd), rep(2, length(dd)),
        info = "skewness.Exponential incorrect")
    expect_equal(kurtosis(dd), rep(6, length(dd)),
        info = "kurtosis.Exponential incorrect")
})

## Testing correctness of score
test_that("score for Exponential distribution return correct values", {
    expect_equal(score(dd, xx, which = "rate"),
        1 / dd$rate - xx,
        info = "score for \"rate\" returns incorrect values")
})

## Testing correctness of hessian
test_that("observed hessian for Exponential distribution return correct values", {
    expect_equal(hessian(dd, xx, which = "rate", expected = FALSE),
        -1 / dd$rate^2,
        info = "hessian for \"rate\" returns incorrect values")
})

test_that("expected hessian for Exponential distribution return correct values", {
    expect_equal(hessian(dd, xx, which = "rate", expected = TRUE),
        -1 / dd$rate^2,
        info = "hessian for \"rate\" returns incorrect values")
})

