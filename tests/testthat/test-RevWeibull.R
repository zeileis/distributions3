# -------------------------------------------------------
# Checking RevWeibull distribution
# -------------------------------------------------------

if (interactive()) { library("distributions3"); library("testthat") }

## Setting up distribution object and 'x' used for testing.
## Length of 'dd' and 'xx' must be identical and > 1L

# GEV parameter values
mu    <- c(0, -5,  3)
sigma <- c(1,  2,  3)
xi    <- c(-0.1, -0.05, -0.2)
gev   <- GEV(mu, sigma, xi)

# Equivalent reversed Weibull parameter values
shape    <- -1 / xi
scale    <- shape * sigma
location <- mu + scale
dd       <- RevWeibull(location, scale, shape)
xx       <- c(2, -3, 7)
pp       <- c(0.25, 0.5, 0.75)  # probabilities for testing quantile method
stopifnot(length(dd) == length(xx), length(dd) == length(pp), is.null(names(dd)))

## Default arguments
test_that("testing that constructor function has correct arguments and defaults", {
  expect_identical(formals(RevWeibull), as.pairlist(alist(location = 0, scale = 1, shape = 1)))
})

## Sufficient statistics
test_that("suff_stat.RevWeibull works correctly", {
  expect_error(suff_stat(RevWeibull(), c(0, 0, 0)), regexp = "no applicable method")
})

## Fitting
test_that("fit_mle.RevWeibull works correctly", {
  expect_error(fit_mle(RevWeibull(), c(0, 0, 0)), regexp = "no applicable method")
})

## Support
test_that("support.RevWeibull resturns correct results", {
    mat <- cbind(min = rep(-Inf, length(dd)), max = dd$location)
    expect_identical(support(dd), mat)
})

## Testing correctness of dpq methods
test_that("pdf.RevWeibull/log_pdf.RevWeibull returns correct values", {
  skip_if_not_installed("revdbayes")
  fn <- function(x, d) {
      revdbayes::dgev(x     = x,
                      loc   = d$location - d$scale,
                      scale = d$scale / d$shape,
                      shape = -1 / d$shape)
  }
  expect_equal(pdf(dd, xx),             fn(xx, dd),
        info = "pdf.RevWeibull works as expected")
  expect_equal(pdf(dd, xx, log = TRUE), log(fn(xx, dd)),
        info = "logarithm of pdf.RevWeibull works as expected")
  expect_equal(log_pdf(dd, xx),         log(fn(xx, dd)),
        info = "log_pdf.RevWeibull works as expected")
})

test_that("cdf.RevWeibull returns correct values", {
  skip_if_not_installed("revdbayes")
  fn <- function(x, d) {
      revdbayes::pgev(q     = x,
                      loc   = d$location - d$scale,
                      scale = d$scale / d$shape,
                      shape = -1 / d$shape)
  }
  expect_equal(cdf(dd, xx),             fn(xx, dd),
        info = "cdf.RevWeibull works as expected")
  expect_equal(cdf(dd, xx, log = TRUE), log(fn(xx, dd)),
        info = "logarithm of cdf.RevWeibull works as expected")
})

test_that("quantile.RevWeibull returns correct values", {
  skip_if_not_installed("revdbayes")
  fn <- function(p, d) {
      revdbayes::qgev(p     = p,
                      loc   = d$location - d$scale,
                      scale = d$scale / d$shape,
                      shape = -1 / d$shape)
  }
  expect_equal(quantile(dd, pp),        fn(pp, dd),
        info = "quantile.RevWeibull works as expected")
})
## This is how revdbayes handles p out of range
test_that("quantile.RevWeibull currently throws an error if p is out of range", {
  skip_if_not_installed("revdbayes")
  expect_error(quantile(dd, -1e-10))
  expect_error(quantile(dd, 1 + 1e-10))
})


## Testing correctness of moments
test_that("moments for RevWeibull distribution return correct values", {
    expect_equal(mean(dd),
        dd$location - dd$scale * gamma( 1 + 1 / dd$shape),
        info = "mean.RevWeibull incorrect")
    expect_equal(variance(dd),
        dd$scale^2 * (gamma(1 + 2 / dd$shape) - gamma(1 + 1 / dd$shape)^2),
        info = "variance.RevWeibull incorrect")

    fn <- function(d) {
        g1 <- gamma(1 + 1 / d$shape)
        g2 <- gamma(1 + 2 / d$shape)
        g3 <- gamma(1 + 3 / d$shape)
        v  <- g2 - g1^2
        -(g3 - 3 * g1 * g2 + 2 * g1^3) / v^(3 / 2)
    }
    expect_equal(skewness(dd), fn(dd),
        info = "skewness.RevWeibull incorrect")

    fn <- function(d) {
        g1 <- gamma(1 + 1 / d$shape)
        g2 <- gamma(1 + 2 / d$shape)
        g3 <- gamma(1 + 3 / d$shape)
        g4 <- gamma(1 + 4 / d$shape)
        v <- g2 - g1^2
        (g4 - 4 * g1 * g3 + 6 * g1^2 * g2 - 3 * g1^4) / v^2 - 3
    }
    expect_equal(kurtosis(dd), fn(dd),
        info = "kurtosis.RevWeibull incorrect")
})

## Testing correctness of score
test_that("score for RevWeibull distribution return correct values", {
    y <- (dd$location - xx) / dd$scale
    expect_equal(score(dd, xx, which = "location"),
        (dd$shape - 1 - dd$shape * y^dd$shape) / (dd$scale * y),
        info = "score for \"location\" returns incorrect values")
    expect_equal(score(dd, xx, which = "scale"),
        dd$shape * (y^dd$shape - 1) / dd$scale,
        info = "score for \"scale\" returns incorrect values")
    expect_equal(score(dd, xx, which = "shape"),
        1 / dd$shape + log(y) * (1 - y^dd$shape),
        info = "score for \"shape\" returns incorrect values")
})

## Testing correctness of hessian
test_that("observed hessian for RevWeibull distribution return correct values", {
    y <- (dd$location - xx) / dd$scale
    expect_equal(hessian(dd, xx, which = "location", expected = FALSE),
        (1 - dd$shape) * (1 + dd$shape * y^dd$shape) / (dd$scale * y)^2,
        info = "hessian for \"location\" returns incorrect values")
    expect_equal(hessian(dd, xx, which = "scale", expected = FALSE),
        dd$shape * (1 - y^dd$shape - dd$shape * y^dd$shape) / dd$scale^2,
        info = "hessian for \"scale\" returns incorrect values")
    expect_equal(hessian(dd, xx, which = "shape", expected = FALSE),
        -1 / dd$shape^2 - log(y)^2 * y^dd$shape,
        info = "hessian for \"shape\" returns incorrect values")

    # Cross derivatives
    expect_equal(hessian(dd, xx, which = "location:scale", expected = FALSE),
        dd$shape^2 * y^dd$shape / (dd$scale^2 * y),
        info = "hessian for \"location:scale\" returns incorrect values")
    expect_equal(hessian(dd, xx, which = "scale:location", expected = FALSE),
        dd$shape^2 * y^dd$shape / (dd$scale^2 * y),
        info = "hessian for \"scale:location\" returns incorrect values")

    expect_equal(hessian(dd, xx, which = "location:shape", expected = FALSE),
        (1 - y^dd$shape - dd$shape * y^dd$shape * log(y)) / (dd$scale * y),
        info = "hessian for \"location:shape\" returns incorrect values")
    expect_equal(hessian(dd, xx, which = "shape:location", expected = FALSE),
        (1 - y^dd$shape - dd$shape * y^dd$shape * log(y)) / (dd$scale * y),
        info = "hessian for \"shape:location\" returns incorrect values")

    expect_equal(hessian(dd, xx, which = "scale:shape", expected = FALSE),
        (y^dd$shape - 1 + dd$shape * y^dd$shape * log(y)) / dd$scale,
        info = "hessian for \"scale:shape\" returns incorrect values")
    expect_equal(hessian(dd, xx, which = "shape:scale", expected = FALSE),
        (y^dd$shape - 1 + dd$shape * y^dd$shape * log(y)) / dd$scale,
        info = "hessian for \"shape:scale\" returns incorrect values")
})


## Expected hessian not tested


## ------------------------------------------------------------------
## GEV vs. RevWeibull
## ------------------------------------------------------------------

test_that("pdf of RevWeibull and GEV are equal given equivalent parameters", {
    expect_equal(pdf(gev, xx), pdf(dd, xx))
    expect_equal(pdf(gev, xx, log = TRUE), pdf(dd, xx, log = TRUE))
    expect_equal(log_pdf(gev, xx), log_pdf(dd, xx))
})
test_that("cdf of RevWeibull and GEV are equal given equivalent parameters", {
    expect_equal(cdf(gev, xx), cdf(dd, xx))
    expect_equal(cdf(gev, xx, log = TRUE), cdf(dd, xx, log = TRUE))
})
test_that("quantile of RevWeibull and GEV are equal given equivalent parameters", {
    expect_equal(quantile(gev, pp), quantile(dd, pp))
})
test_that("moments of RevWeibull and GEV are equal given equivalent parameters", {
    expect_equal(mean(gev), mean(dd))
    expect_equal(variance(gev), variance(dd))
    expect_equal(skewness(gev), skewness(dd))
    expect_equal(kurtosis(gev), kurtosis(dd))
})


