# -------------------------------------------------------
# Checking Frechet distribution
# -------------------------------------------------------

if (interactive()) { library("distributions3"); library("testthat") }

## distribution object and 'x' used for testing.
## Length of 'dd' and 'xx' must be identical and > 1L
dd <- Frechet(c(0, -2, 0.5, 1.5), c(1, 2, 0.5, 1), c(5, 6, 8, 5))
xx <- 0:3                        # values for testing d/p, ....
pp <- c(0.25, 0.3, 0.5, 0.75)    # probabilities for testing quantile method
stopifnot(length(dd) == length(xx), length(dd) == length(pp), is.null(names(dd)))

## Default arguments
test_that("testing that constructor function has correct arguments and defaults", {
  expect_identical(formals(Frechet),
        as.pairlist(alist(location = 0, scale = 1, shape = 1)))
})

## Sufficient statistics
test_that("suff_stat.Frechet works correctly", {
  expect_error(suff_stat(dd, c(0, 0, 0)), regexp = "no applicable method")
})

## Fitting
test_that("fit_mle.Frechet works correctly", {
  expect_error(fit_mle(dd, c(0, 0, 0)), regexp = "no applicable method")
})

## Support
test_that("support.RevWeibull resturns correct results", {
    mat <- cbind(min = dd$location, max = rep(Inf, length(dd)))
    expect_identical(support(dd), mat)
})

## Testing correctness of dpq methods
test_that("pdf.Frechet/log_pdf.Frechet returns correct values", {
  skip_if_not_installed("revdbayes")
  expect_equal(pdf(dd, xx),
        revdbayes::dgev(xx, dd$location + dd$scale, dd$scale / dd$shape, 1 / dd$shape),
        info = "pdf.Frechet not equal to revdbayes::dgev()")
  expect_equal(pdf(dd, xx, log = TRUE),
        revdbayes::dgev(xx, dd$location + dd$scale, dd$scale / dd$shape, 1 / dd$shape, log = TRUE),
        info = "logarithm of pdf.Frechet not equal to revdbayes::dgev(..., log = TRUE)")
  expect_equal(log_pdf(dd, xx),
        revdbayes::dgev(xx, dd$location + dd$scale, dd$scale / dd$shape, 1 / dd$shape, log = TRUE),
        info = "log_pdf.Frechet not equal to revdbayes::dgev(..., log = TRUE)")
})

test_that("cdf.Frechet returns correct values", {
  skip_if_not_installed("revdbayes")
  expect_equal(cdf(dd, xx),
        revdbayes::pgev(xx, dd$location + dd$scale, dd$scale / dd$shape, 1 / dd$shape),
        info = "cdf.Frechet not equal to revdbayes::pgev()")
  expect_equal(cdf(dd, xx, log = TRUE),
        revdbayes::pgev(xx, dd$location + dd$scale, dd$scale / dd$shape, 1 / dd$shape, log = TRUE),
        info = "logarithm of cdf.Frechet not equal to revdbayes::pgev(..., log = TRUE)")
})

test_that("quantile.Frechet returns correct values", {
  skip_if_not_installed("revdbayes")
  expect_equal(quantile(dd, pp),
        revdbayes::qgev(pp, dd$location + dd$scale, dd$scale / dd$shape, 1 / dd$shape),
        info = "quantile.Frechet not equal to revdbayes::qgev()")
})
## This is how revdbayes handles p out of range
test_that("quantile.Frechet throws warning if p is out of range", {
  skip_if_not_installed("revdbayes")
  expect_error(quantile(dd, -1e-10))
  expect_error(quantile(dd, 1 + 1e-10))
})


## Testing correctness of moments
test_that("moments for Frechet distribution return correct values", {
    expect_equal(mean(dd),
        ifelse(dd$shape > 1, dd$location + dd$scale * gamma(1 - 1 / dd$shape), Inf),
        info = "mean.Frechet incorrect")
    expect_equal(variance(dd),
        ifelse(dd$shape > 2, dd$scale^2 * (gamma(1 - 2 / dd$shape) - gamma(1 - 1 / dd$shape)^2), Inf),
        info = "variance.Frechet incorrect")

    fn <- function(d) {
      ifelse(d$shape > 3, {
        g1 <- gamma(1 - 1 / d$shape)
        g2 <- gamma(1 - 2 / d$shape)
        g3 <- gamma(1 - 3 / d$shape)
        a <- g3 - 3 * g2 * g1 + 2 * g1^3
        b <- (g2 - g1^2)^1.5
        a / b}, Inf)
    }
    expect_equal(skewness(dd), fn(dd),
        info = "skewness.Frechet incorrect")

    fn <- function(d) {
      ifelse(d$shape > 4, {
        g1 <- gamma(1 - 1 / d$shape)
        g2 <- gamma(1 - 2 / d$shape)
        g3 <- gamma(1 - 3 / d$shape)
        g4 <- gamma(1 - 4 / d$shape)
        a <- g4 - 4 * g3 * g1 + 3 * g2^2
        b <- (g2 - g1^2)^2
        a / b - 6}, Inf)
    }
    expect_equal(kurtosis(dd), fn(dd),
        info = "kurtosis.Frechet incorrect")
})


## Score and hessian not yet implemented
