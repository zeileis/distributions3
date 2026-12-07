# The zero-inflated Poisson distribution

Density, distribution function, quantile function, and random generation
for the zero-inflated Poisson distribution with parameters `lambda` and
`pi`.

## Usage

``` r
dzipois(x, pi, lambda, log = FALSE)

pzipois(q, pi, lambda, lower.tail = TRUE, log.p = FALSE)

qzipois(p, pi, lambda, lower.tail = TRUE, log.p = FALSE)

rzipois(n, pi, lambda)
```

## Arguments

- x:

  vector of (non-negative integer) quantiles.

- pi:

  vector of zero-inflation probabilities in the unit interval.

- lambda:

  vector of (non-negative) Poisson parameters.

- log, log.p:

  logical indicating whether probabilities p are given as log(p).

- q:

  vector of quantiles.

- lower.tail:

  logical indicating whether probabilities are \\P\[X \le x\]\\ (lower
  tail) or \\P\[X \> x\]\\ (upper tail).

- p:

  vector of probabilities.

- n:

  number of random values to return.

## Details

All functions follow the usual conventions of d/p/q/r functions in base
R. In particular, all four `zipois` functions for the zero-inflated
Poisson distribution call the corresponding `pois` functions for the
Poisson distribution from base R internally.

Note, however, that the precision of `qzipois` for very large
probabilities (close to 1) is limited because the probabilities are
internally handled in levels and not in logs (even if `log.p = TRUE`).

## See also

[`ZIPoisson`](https://zeileis.github.io/distributions3/dev/reference/ZIPoisson.md),
[`dpois`](https://rdrr.io/r/stats/Poisson.html)

## Examples

``` r
## theoretical probabilities for a zero-inflated Poisson distribution
x <- 0:8
p <- dzipois(x, pi = 0.25, lambda = 2.5)
plot(x, p, type = "h", lwd = 2)


## corresponding empirical frequencies from a simulated sample
set.seed(0)
y <- rzipois(500, pi = 0.25, lambda = 2.5)
hist(y, breaks = -1:max(y) + 0.5)

```
