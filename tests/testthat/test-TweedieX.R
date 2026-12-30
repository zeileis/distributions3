# -------------------------------------------------------
# Checking Normal distribution
# -------------------------------------------------------

if (interactive()) { library("distributions3"); library("testthat") }

## The TweedieX distribution reduces to:
## - Normal(mu = mu, sigma = sqrt(phi)) when power = 0
## - Poisson(lambda = mu) when power = 1 and phi = 1
## - Gamma(shape = 1 / phi, rate = 1 / (phi * mu)) when power = 2

## power = 0
mu0  <- c(0.0, -3.0, 1.5, 5.0)
phi0 <- c(1.0,  0.5, 0.5, 0.3)
d0   <- TweedieX(mu = mu0, phi = phi0, power = 0)
x0   <- Normal(mu = mu0, sigma = sqrt(phi0))
xx0  <- seq(-3, 3, length.out = 4)

## power = 1
mu1  <- c(0.5, 3.0, 1.5, 5.0)
d1   <- TweedieX(mu = mu1, phi = 1, power = 1)
x1   <- Poisson(lambda = mu1)
xx1  <- 0:8

## power = 2
mu2  <- c(0.5, 3.0, 1.5, 5.0)
phi2 <- c(1.0, 0.5, 0.5, 0.3)
d2   <- TweedieX(mu = mu2, phi = phi2, power = 2)
x2   <- Gamma(shape = 1 / phi2, rate = 1 / (phi2 * mu2))
xx2  <- c(0.5, 2, 5.6, 8)

## probabilities for testing quantile method
pp <- c(0.25, 0.5, 0.75)

## Default arguments
test_that("testing that constructor function has correct arguments and defaults", {
  expect_identical(formals(TweedieX),
    as.pairlist(alist(mu = numeric(), phi = numeric(), power = numeric())))
})

## Sufficient statistics
test_that("suff_stat.TweedieX is missing", {
  expect_error(suff_stat(d0, c(0, 0, 0)), regexp = "no applicable method")
})

## Fitting
test_that("fit_mle.TweedieX is missing", {
  expect_error(fit_mle(d0, c(0, 0, 0)), regexp = "no applicable method")
})


## power = 0: Comparing TweedieX (d0) against Normal distribution (x0)
test_that("TweedieX with power = 0 is equal to Normal(mu, sqrt(phi))", {
    ## pdf
    expect_silent(x <- pdf(d0, xx0))
    expect_equal(x, pdf(x0, xx0))

    expect_silent(x <- pdf(d0, xx0, log = TRUE))
    expect_equal(x, pdf(x0, xx0, log = TRUE))

    ## cdf
    expect_silent(x <- cdf(d0, xx0))
    expect_equal(x, cdf(x0, xx0))

    ## Quantile function
    expect_silent(x <- quantile(d0, pp))
    expect_equal(x, quantile(x0, pp))

    ## Moments
    expect_silent(x <- mean(d0))
    expect_equal(x, mean(x0))
    expect_silent(x <- variance(d0))
    expect_equal(x, variance(x0))
    expect_silent(x <- skewness(d0))
    expect_equal(x, skewness(x0))
    expect_silent(x <- kurtosis(d0))
    expect_equal(x, kurtosis(x0))
})


## power = 1: Comparing TweedieX (d1) against Poisson distribution (x1)
test_that("TweedieX with power = 1, phi = 1 is equal to Poisson(mu)", {
    ## pdf
    expect_silent(x <- pdf(d1, xx1))
    expect_equal(x, pdf(x1, xx1))

    expect_silent(x <- pdf(d1, xx1, log = TRUE))
    expect_equal(x, pdf(x1, xx1, log = TRUE))

    ## cdf
    expect_silent(x <- cdf(d1, xx1))
    expect_equal(x, cdf(x1, xx1))

    ## Quantile function
    expect_silent(x <- quantile(d1, pp))
    expect_equal(x, quantile(x1, pp))

    ## Moments
    expect_silent(x <- mean(d1))
    expect_equal(x, mean(x1))
    expect_silent(x <- variance(d1))
    expect_equal(x, variance(x1))
    expect_silent(x <- skewness(d1))
    expect_equal(x, skewness(x1))
    expect_silent(x <- kurtosis(d1))
    expect_equal(x, kurtosis(x1))
})


## power = 2: Comparing TweedieX (d2) against Gamma distribution (x2)
test_that("TweedieX with power = 2 is equal to Gamma(1/phi, 1/(mu * phi))", {
    ## pdf
    expect_silent(x <- pdf(d2, xx2))
    expect_equal(x, pdf(x2, xx2))

    expect_silent(x <- pdf(d2, xx2, log = TRUE))
    expect_equal(x, pdf(x2, xx2, log = TRUE))

    ## cdf
    expect_silent(x <- cdf(d2, xx2))
    expect_equal(x, cdf(x2, xx2))

    ## Quantile function
    expect_silent(x <- quantile(d2, pp))
    expect_equal(x, quantile(x2, pp))

    ## Moments
    expect_silent(x <- mean(d2))
    expect_equal(x, mean(x2))
    expect_silent(x <- variance(d2))
    expect_equal(x, variance(x2))
    expect_silent(x <- skewness(d2))
    expect_equal(x, skewness(x2))
    expect_silent(x <- kurtosis(d2))
    expect_equal(x, kurtosis(x2))
})




## power > 2: the density uses the Feller (Dunn-Smyth) series where it is
## certified and Zolotarev's integral otherwise; references are the series
## summed with mpmath (100 digits). The points cover both sides of the switch
## (x^(-a) <= 3.5 for the series, see tw_stable_logd_series()).
test_that("TweedieX density for power > 2 (series and integral paths)", {
    ref <- rbind(
      c(3.2,  0.05, -5.2971164514156211),   # integral
      c(3.2,  0.1,  -1.2153694859182863),
      c(3.2,  0.15, -0.32391716061549193),  # around the switch
      c(3.2,  0.3,  -0.048858613417992106),
      c(3.2,  2,    -2.1981705238457355),   # series
      c(3.2,  30,   -7.9948575214394231),
      c(6,    0.2,  -17.117014499851204),
      c(6,    0.5,  0.47660765115135132),
      c(6,    5,    -4.5418913169595977),
      c(6,    50,   -9.0778615633833136),
      c(2.2,  0.5,  -0.87227389364327103),
      c(2.2,  2,    -1.9881152237831023),
      c(2.2,  20,   -7.7792015380530915),
      c(20,   3,    -4.5715544876314714),
      c(20,   25,   -9.2827254770097156))
    ld <- dtweediex(ref[, 2], mu = 2.1, phi = 1.5, power = ref[, 1], log = TRUE)
    expect_equal(ld, ref[, 3], tolerance = 1e-12)

    ## agrees with the tweedie package on a fine grid
    skip_if_not_installed("tweedie")
    x <- seq(0.1, 30, by = 0.1)
    for (p in c(2.5, 3.2, 6)) {
        expect_equal(dtweediex(x, mu = 2.1, phi = 1.5, power = p),
                     tweedie::dtweedie(y = x, mu = 2.1, phi = 1.5, power = p), tolerance = 1e-8)
    }
})
