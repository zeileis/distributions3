# -------------------------------------------------------
# Checking GEV distribution
# -------------------------------------------------------

if (interactive()) { library("distributions3"); library("testthat") }

## distribution object and 'x' used for testing.
## Length of 'dd' and 'xx' must be identical and > 1L
dd <- GEV(c(3, -2, 3), c(2, 0.5, 3.5), c(0.1, 0.3, 0.2))
xx <- 1:3                        # values for testing d/p, ....
pp <- c(0.25, 0.5, 0.75)         # probabilities for testing quantile method
stopifnot(length(dd) == length(xx), length(dd) == length(pp), is.null(names(dd)))

## Default arguments
test_that("testing that constructor function has correct arguments and defaults", {
  expect_identical(formals(GEV), as.pairlist(alist(mu = 0, sigma = 1, xi = 0)))
})

## Sufficient statistics
test_that("suff_stat.GEV is not yet implemented", {
  expect_error(suff_stat(GEV(), c(0, 0)), regexp = "no applicable method")
})

## Fitting
test_that("fit_mle.GEV is not yet implemented", {
  expect_error(fit_mle(GEV(), c(0, 0)), regexp = "no applicable method")
})

## Testing support
test_that("support.GEV works as expected", {
    mat <- cbind(min = rep(-Inf, length(dd)), max = rep(Inf, length(dd)))
    mat[dd$xi > 0, 1] <- dd$mu[dd$xi > 0] - dd$sigma[dd$xi > 0] / dd$xi[dd$xi > 0]
    mat[dd$xi < 0, 2] <- dd$mu[dd$xi < 0] - dd$sigma[dd$xi < 0] / dd$xi[dd$xi < 0]
    expect_equal(support(dd), mat)
})

## Testing correctness of dpq methods
test_that("pdf.GEV/log_pdf.GEV returns correct values", {
  skip_if_not_installed("revdbayes")
  expect_equal(pdf(dd, xx),
        revdbayes::dgev(x = xx, loc = dd$mu, scale = dd$sigma, shape = dd$xi),
        info = "pdf.GEV works as expected")
  expect_equal(pdf(dd, xx, log = TRUE),
        revdbayes::dgev(x = xx, loc = dd$mu, scale = dd$sigma, shape = dd$xi, log = TRUE),
        info = "logarithm of pdf.GEV works as expected")
  expect_equal(log_pdf(dd, xx),
        revdbayes::dgev(x = xx, loc = dd$mu, scale = dd$sigma, shape = dd$xi, log = TRUE),
        info = "log_pdf.GEV works as expected")
})

test_that("cdf.GEV returns correct values", {
  skip_if_not_installed("revdbayes")
  expect_equal(cdf(dd, xx),
        revdbayes::pgev(q = xx, loc = dd$mu, scale = dd$sigma, shape = dd$xi),
        info = "cdf.GEV works as expected")
  expect_equal(cdf(dd, xx, log = TRUE),
        revdbayes::pgev(q = xx, loc = dd$mu, scale = dd$sigma, shape = dd$xi, log = TRUE),
        info = "logarithm of cdf.GEV works as expected")
})

test_that("quantile.GEV returns correct values", {
  skip_if_not_installed("revdbayes")
  expect_equal(quantile(dd, pp),
        revdbayes::qgev(p = pp, loc = dd$mu, scale = dd$sigma, shape = dd$xi),
        info = "quantile.GEV works as expected")
})
## This is how revdbayes handles p out of range
test_that("quantile.GEV currently throws an error if p is out of range", {
  skip_if_not_installed("revdbayes")
  expect_error(quantile(dd, -1e-10))
  expect_error(quantile(dd, 1 + 1e-10))
})

test_that("kurtosis.GEV is infinite without a finite fourth moment", {
  expect_equal(kurtosis(GEV(0, 1, 0.3)), Inf)
  expect_true(is.finite(kurtosis(GEV(0, 1, 0.24))))
})
