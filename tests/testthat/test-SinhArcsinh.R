





# -------------------------------------------------------
# Checking SinhArcsinh distribution
# -------------------------------------------------------

if (interactive()) { library("distributions3"); library("testthat") }

## distribution object and 'x' used for testing.
## Length of 'dd' and 'xx' must be identical and > 1L
dd <- SinhArcsinh(mu = c(0, -1, 2, 0.5), sigma = c(1, 0.5, 2, 1.5), nu = c(1, 0.5, 2, 1.2), tau = c(1, 0.8, 1.5, 2))
xx <- 1:4                        # values for testing d/p, ....
pp <- c(0.25, 0.5, 0.579, 0.75)         # probabilities for testing quantile method
stopifnot(length(dd) == length(xx), length(dd) == length(pp), is.null(names(dd)))

## Default arguments
test_that("testing that constructor function has correct arguments and defaults", {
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

