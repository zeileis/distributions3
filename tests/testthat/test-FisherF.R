# -------------------------------------------------------
# Checking FisherF distribution
# -------------------------------------------------------

if (interactive()) { library("distributions3"); library("testthat") }

## distribution object and 'x' used for testing.
## Length of 'dd' and 'xx' must be identical and > 1L
dd <- FisherF(c(2, 5, 10, 3), c(15, 20, 30, 50), c(0, 1, 2.5, 0))
xx <- 1:4                        # values for testing d/p, ....
pp <- c(0.25, 0.5, 0.75, 0.9)    # probabilities for testing quantile method
stopifnot(length(dd) == length(xx), length(dd) == length(pp), is.null(names(dd)))

## Default arguments
test_that("testing that constructor function has correct arguments and defaults", {
  expect_identical(formals(FisherF),
                   as.pairlist(alist(df1 = numeric(), df2 = numeric(), lambda = 0)))
})

## Sufficient statistics
test_that("suff_stat.FisherF works correctly", {
  expect_error(suff_stat(dd, c(0, 0, 0)), regexp = "no applicable method")
})

## Fitting
test_that("fit_mle.FisherF works correctly", {
  expect_error(fit_mle(dd, c(0, 0, 0)), regexp = "no applicable method")
})

## Testing correctness of dpq methods
test_that("pdf.FisherF/log_pdf.FisherF returns correct values", {
  expect_equal(pdf(dd, xx),             df(xx, dd$df1, dd$df2, ncp = dd$lambda),
        info = "pdf.FisherF not equal to df()")
  expect_equal(pdf(dd, xx, log = TRUE), df(xx, dd$df1, dd$df2, ncp = dd$lambda, log = TRUE),
        info = "logarithm of pdf.FisherF not equal to df(..., log = TRUE)")
  expect_equal(log_pdf(dd, xx),         df(xx, dd$df1, dd$df2, ncp = dd$lambda, log = TRUE),
        info = "log_pdf.FisherF not equal to df(..., log = TRUE)")
})

test_that("cdf.FisherF returns correct values", {
  expect_equal(cdf(dd, xx),             pf(xx, dd$df1, dd$df2, ncp = dd$lambda),
        info = "cdf.FisherF not equal to pf()")
  expect_equal(cdf(dd, xx, log = TRUE), pf(xx, dd$df1, dd$df2, ncp = dd$lambda, log = TRUE),
        info = "logarithm of cdf.FisherF not equal to pf(..., log = TRUE)")
})

test_that("quantile.FisherF returns correct values", {
  expect_equal(quantile(dd, pp),        qf(pp, dd$df1, dd$df2, ncp = dd$lambda),
        info = "quantile.FisherF not equal to qf()")
})
test_that("quantile.FisherF throws warning if p is out of range", {
  expect_warning(quantile(dd, -1e-10))
  expect_warning(quantile(dd, 1 + 1e-10))
})


## Numeric solution of moments not tested

## Score and hessian not yet implemented, thus not tested (TODO)


