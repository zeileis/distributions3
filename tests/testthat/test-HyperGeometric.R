# -------------------------------------------------------
# Checking HyperGeometric distribution
# -------------------------------------------------------

if (interactive()) { library("distributions3"); library("testthat") }

## Setting up distribution object and 'x' used for testing.
## Length of 'dd' and 'xx' must be identical and > 1L
dd       <- HyperGeometric(m = c(10, 5, 20, 3), n = c(7, 10, 5, 8), k = c(8, 4, 6, 5))
xx       <- c(6, 2, 4, 3)
pp       <- c(0.25, 0.5, 0.65, 0.75)  # probabilities for testing quantile method
stopifnot(length(dd) == length(xx), length(dd) == length(pp), is.null(names(dd)))

## Default arguments
test_that("testing that constructor function has correct arguments and defaults", {
  expect_identical(formals(HyperGeometric),
    as.pairlist(alist(m = numeric(), n = numeric(), k = numeric())))
})

## Sufficient statistics
test_that("suff_stat.HyperGeometric works correctly", {
  expect_error(suff_stat(dd, c(0, 0, 0)), regexp = "no applicable method")
})

## Fitting
test_that("fit_mle.HyperGeometric works correctly", {
  expect_error(fit_mle(dd, c(0, 0, 0)), regexp = "no applicable method")
})

## - lower: max(0, k - n)
## - upper: min(m, k)


## Support
test_that("support.HyperGeometric resturns correct results", {
    mat <- cbind(min = pmax(0, dd$k - dd$n), max = pmin(dd$m, dd$k))
    expect_identical(support(dd), mat)
})

## Testing correctness of dpq methods
test_that("pdf.HyperGeometric/log_pdf.HyperGeometric returns correct values", {
  expect_equal(pdf(dd, xx),             dhyper(xx, m = dd$m, n = dd$n, k = dd$k),
        info = "pdf.HyperGeometric returns the same as dhyper()")
  expect_equal(pdf(dd, xx, log = TRUE), dhyper(xx, m = dd$m, n = dd$n, k = dd$k, log = TRUE),
        info = "logarithm of pdf.HyperGeometric returns the same as dhyper(..., log = TRUE)")
  expect_equal(log_pdf(dd, xx),         dhyper(xx, m = dd$m, n = dd$n, k = dd$k, log = TRUE),
        info = "log_pdf.HyperGeometric returns the same as dhyper(..., log = TRUE)")
})

test_that("cdf.HyperGeometric returns correct values", {
  expect_equal(cdf(dd, xx),             phyper(xx, m = dd$m, n = dd$n, k = dd$k),
        info = "cdf.HyperGeometric returns the same as phyper()")
  expect_equal(cdf(dd, xx, log = TRUE), phyper(xx, m = dd$m, n = dd$n, k = dd$k, log = TRUE),
        info = "logarithm of cdf.HyperGeometric returns the same as phyper(..., log = TRUE)")
})

test_that("quantile.HyperGeometric returns correct values", {
  expect_equal(quantile(dd, pp),        qhyper(pp, m = dd$m, n = dd$n, k = dd$k),
        info = "quantile.HyperGeometric returns the same as qhyper()")
})
## This is how revdbayes handles p out of range
test_that("quantile.HyperGeometric currently throws a warning if p is out of range", {
  expect_warning(quantile(dd, -1e-10))
  expect_warning(quantile(dd, 1 + 1e-10))
})


## Testing correctness of moments
test_that("moments for HyperGeometric distribution return correct values", {
    expect_equal(mean(dd),
        dd$k * dd$m / (dd$m + dd$n),
        info = "mean.HyperGeometric incorrect")
    expect_equal(variance(dd),
        (dd$k * dd$m * ((dd$n + dd$m) - dd$m) * ((dd$n + dd$m) - dd$k)) / ((dd$n + dd$m)^2 * ((dd$n + dd$m) - 1)),
        info = "variance.HyperGeometric incorrect")

    fn <- function(d) {
      a <- ((d$n + d$m) - 2 * d$m) * ((d$n + d$m) - 1)^0.5 * ((d$n + d$m) - 2 * d$k)
      b <- (d$k * d$m * ((d$n + d$m) - d$m) * ((d$n + d$m) - d$k))^0.5 * ((d$n + d$m) - 2)
      a / b
    }
    expect_equal(skewness(dd), fn(dd),
        info = "skewness.HyperGeometric incorrect")

    fn <- function(d) {
      1 / (d$k * d$m * ((d$n + d$m) - d$m) * ((d$n + d$m) - d$k) * ((d$n + d$m) - 2) * ((d$n + d$m) - 3)) *
        ( ((d$n + d$m) - 1) * (d$n + d$m)^2 * ((d$n + d$m) * ((d$n + d$m) + 1) -
          6 * d$m * ((d$n + d$m) - d$m) - 6 * d$k * ((d$n + d$m) - d$k)) +
          6 * d$k * d$m * ((d$n + d$m) - d$m) * ((d$n + d$m) - d$k) * (5 * (d$n + d$m) - 6) )
    }
    expect_equal(kurtosis(dd), fn(dd),
        info = "kurtosis.HyperGeometric incorrect")
})


## Score and hessian not yet implemented

