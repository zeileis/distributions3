# -------------------------------------------------------
# Checking Tukey distribution
# -------------------------------------------------------

if (interactive()) { library("distributions3"); library("testthat") }

## distribution object and 'x' used for testing.
## Length of 'dd' and 'xx' must be identical and > 1L
dd <- Tukey(c(2, 3, 2), c(5, 10, 20), 1:3)
xx <- 1:3                        # values for testing d/p, ....
pp <- c(0.25, 0.5, 0.75)         # probabilities for testing quantile method
stopifnot(length(dd) == length(xx), length(dd) == length(pp), is.null(names(dd)))

## Default arguments
test_that("testing that constructor function has correct arguments and defaults", {
  expect_identical(formals(Tukey),
    as.pairlist(alist(nmeans = numeric(), df = numeric(), nranges = numeric())))
})

## Sufficient statistics
test_that("suff_stat.Tukey works correctly", {
  expect_error(suff_stat(dd, c(1:3)), regexp = "no applicable method")
})

## Fitting
test_that("fit_mle.Tukey works correctly", {
  expect_error(fit_mle(dd, c(1:3)), regexp = "no applicable method")
})

## Testing correctness of dpq methods
test_that("pdf.Tukey/log_pdf.Tukey returns correct values", {
  expect_equal(pdf(dd, xx),
        distributions3:::dtukey(xx, nmeans = dd$nmeans, df = dd$df, nranges = dd$nranges),
        info = "pdf.Tukey not equal to dnorm()")
  expect_equal(pdf(dd, xx, log = TRUE),
        distributions3:::dtukey(xx, nmeans = dd$nmeans, df = dd$df, nranges = dd$nranges, log = TRUE),
        info = "logarithm of pdf.Tukey not equal to distributions3:::dtukey(..., log = TRUE)")
  expect_equal(log_pdf(dd, xx),
        distributions3:::dtukey(xx, nmeans = dd$nmeans, df = dd$df, nranges = dd$nranges, log = TRUE),
        info = "log_pdf.Tukey not equal to distributions3:::dtukey(..., log = TRUE)")
})

test_that("cdf.Tukey returns correct values", {
  expect_equal(cdf(dd, xx),
        ptukey(q = xx, nmeans = dd$nmeans, df = dd$df, nranges = dd$nranges),
        info = "cdf.Tukey not equal to stats::ptukey()")
  expect_equal(cdf(dd, xx, log = TRUE),
        ptukey(q = xx, nmeans = dd$nmeans, df = dd$df, nranges = dd$nranges, log = TRUE),
        info = "logarithm of cdf.Tukey not equal to stats::ptukey(..., log = TRUE)")
})

test_that("quantile.Tukey returns correct values", {
  expect_equal(quantile(dd, pp),
        qtukey(p = pp, nmeans = dd$nmeans, df = dd$df, nranges = dd$nranges),
        info = "quantile.Tukey not equal to stats::qtukey()")
})
test_that("quantile.Tukey throws warning if p is out of range", {
  expect_warning(quantile(dd, -1e-10))
  expect_warning(quantile(dd, 1 + 1e-10))
})



## Moments not yet implemented

## Score and hessian not yet implemented


