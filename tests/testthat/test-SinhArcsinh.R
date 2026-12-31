# -------------------------------------------------------
# Checking SinhArcsinh, SinhArcsinhR, SinhArcsinhR2
#
# These distributions are re-implementations of the
# gamlss.dist families SHASH, SHASHo, SHASHo2 (with
# full second derivatives).
#
# SinhArcsinh:        gamlss.dist::SHASH
# SinhArcsinhR:       gamlss.dist::SHASHo
# SinhArcsinhR2:      gamlss.dist::SHASHo2
#
# SinhArcsinh is it's own distribution/family, while
# SinhArcsinhR2 is a reparametrized version of
# SinhArcsinhR using sigma = sigma * tau
# -------------------------------------------------------

if (interactive()) { library("distributions3"); library("testthat") }


## Using the same parameters for all three distributions for testing,
## though they do result in different distributions obviously.
mu    <- c(0, -1, 2, 0.5)
sigma <- c(1, 0.5, 2, 1.5)
nu    <- c(1, 0.5, 2, 1.2)
tau   <- c(1, 0.8, 1.5, 2)

xx <- 1:4                        # values for testing d/p, ....
pp <- c(0.25, 0.5, 0.579, 0.75)  # probabilities for testing quantile method

n <- sapply(list(mu, sigma, nu, tau, xx, pp), length)
stopifnot(all(n == n[1]))


# -------------------------------------------------------
# Basic tests for SinhArcsinh
# -------------------------------------------------------

## Setting up the object
dd <- SinhArcsinh(mu = mu, sigma = sigma, nu = nu, tau = tau)

## Default arguments
test_that("testing that SinhArcsinh constructor function has correct arguments and defaults", {
  expect_identical(formals(SinhArcsinh), as.pairlist(alist(mu = 0, sigma = 1, nu = 1, tau = 1)))
})

## Sufficient statistics
test_that("suff_stat.SinhArcsinh works correctly", {
  expect_error(suff_stat(dd, c(0, 0, 0, 0)), regexp = "no applicable method")
})

## Fitting
test_that("fit_mle.SinhArcsinh works correctly", {
  expect_error(fit_mle(dd, c(0, 0, 0, 0)), regexp = "no applicable method")
})

test_that("quantile.SinhArcsinh throws warning if p is out of range", {
  expect_warning(quantile(dd, -1e-10))
  expect_warning(quantile(dd, 1 + 1e-10))
})

## Not testing numeric correctness of moments, score, and hessian

rm(dd)


# -------------------------------------------------------
# Basic tests for SinhArcsinhR
# -------------------------------------------------------

## Setting up the object
dd <- SinhArcsinhR(mu = mu, sigma = sigma, nu = nu, tau = tau)

## Default arguments
test_that("testing that SinhArcsinhR constructor function has correct arguments and defaults", {
  expect_identical(formals(SinhArcsinhR), as.pairlist(alist(mu = 0, sigma = 1, nu = 0, tau = 1)))
})

## Sufficient statistics
test_that("suff_stat.SinhArcsinhR works correctly", {
  expect_error(suff_stat(dd, c(0, 0, 0, 0)), regexp = "no applicable method")
})

## Fitting
test_that("fit_mle.SinhArcsinhR works correctly", {
  expect_error(fit_mle(dd, c(0, 0, 0, 0)), regexp = "no applicable method")
})

test_that("quantile.SinhArcsinhR throws warning if p is out of range", {
  expect_warning(quantile(dd, -1e-10))
  expect_warning(quantile(dd, 1 + 1e-10))
})

## Not testing numeric correctness of moments, score, and hessian

rm(dd)


# -------------------------------------------------------
# Basic tests for SinhArcsinhR2
# -------------------------------------------------------

## Setting up the object
dd <- SinhArcsinhR2(mu = mu, sigma = sigma, nu = nu, tau = tau)

## Default arguments
test_that("testing that SinhArcsinhR2 constructor function has correct arguments and defaults", {
  expect_identical(formals(SinhArcsinhR2), as.pairlist(alist(mu = 0, sigma = 1, nu = 0, tau = 1)))
})

## Sufficient statistics
test_that("suff_stat.SinhArcsinhR2 works correctly", {
  expect_error(suff_stat(dd, c(0, 0, 0, 0)), regexp = "no applicable method")
})

## Fitting
test_that("fit_mle.SinhArcsinhR2 works correctly", {
  expect_error(fit_mle(dd, c(0, 0, 0, 0)), regexp = "no applicable method")
})

test_that("quantile.SinhArcsinhR2 throws warning if p is out of range", {
  expect_warning(quantile(dd, -1e-10))
  expect_warning(quantile(dd, 1 + 1e-10))
})

## Not testing numeric correctness of moments, score, and hessian

rm(dd)


# -------------------------------------------------------
# Test that SinhArcsinhR and SinhArcsinhR2 are
# identical if reparametrized.
# -------------------------------------------------------

test_that("SinhArcsinhR and SinhArcsinhR2 (reparametrized) are identical", {
    d  <- SinhArcsinhR(mu = mu, sigma = sigma, nu = nu, tau = tau)
    d2 <- SinhArcsinhR2(mu = mu, sigma = sigma / tau, nu = nu, tau = tau)

    # Comparing density function
    expect_identical(pdf(d,  xx, elementwise = FALSE),
                     pdf(d2, xx, elementwise = FALSE),
                     info = "pdf expected to be identical")
    expect_identical(pdf(d,  xx, elementwise = FALSE, log = TRUE),
                     pdf(d2, xx, elementwise = FALSE, log = TRUE),
                     info = "pdf(..., log = TRUE) expected to be identical")
    expect_identical(log_pdf(d,  xx, elementwise = FALSE),
                     log_pdf(d2, xx, elementwise = FALSE),
                     info = "log_pdf expected to be identical")

    # Comparing distribution function
    expect_identical(cdf(d,  xx, elementwise = FALSE),
                     cdf(d2, xx, elementwise = FALSE),
                     info = "cdf expected to be identical")
    expect_identical(cdf(d,  xx, elementwise = FALSE, log.p = TRUE),
                     cdf(d2, xx, elementwise = FALSE, log.p = TRUE),
                     info = "cdf(log.p = TRUE) expected to be identical")

    # Comparing quantile function
    expect_identical(quantile(d,  pp, elementwise = FALSE),
                     quantile(d2, pp, elementwise = FALSE),
                     info = "quantile expected to be identical")

    # Comparing moments
    expect_identical(mean(d), mean(d2), info = "expected same mean")
    expect_identical(variance(d), variance(d2), info = "expected same variance")
    expect_identical(skewness(d), skewness(d2), info = "expected same skewness")
    expect_identical(kurtosis(d), kurtosis(d2), info = "expected same kurtosis")

    # Comparing score. Score for mu and nu are expected to be identical
    s  <- score(d,  1.234)
    s2 <- score(d2, 1.234)
    expect_identical(s[, c("mu", "nu")],
                     s2[, c("mu", "nu")],
                     info = "expected score for mu and nu to be identical")

    # Similar for hessian, derivatives only including mu/nu expected to be identical
    h  <- hessian(d, 1.234)
    h2 <- hessian(d2, 1.234)
    expect_identical(h[, c("mu", "nu", "mu:nu", "nu:mu")],
                     h2[, c("mu", "nu", "mu:nu", "nu:mu")],
                     info = "expected hessian mu, nu, mu:nu, nu:mu to be identical")
})









