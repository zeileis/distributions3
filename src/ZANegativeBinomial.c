#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <math.h>
#include <stdbool.h>

/* Zero-adjusted (hurdle) negative binomial distribution, gamlss ZANBI
 * parametrization:
 *
 *   P(Y = 0) = nu
 *   P(Y = y) = (1 - nu) f(y) / (1 - f(0)),  y = 1, 2, ...
 *
 * where f is the negative binomial pmf with mean mu and size 1 / sigma
 * (variance mu + sigma mu^2), f(0) = (1 + mu sigma)^(-1 / sigma).
 *
 * All entry points take equal-length vectors (recycled in R). Missing
 * values give NA, invalid parameters (mu <= 0, sigma <= 0, nu outside
 * [0, 1], non-finite mu or sigma) give NaN.
 */

/* 1 if (mu, sigma, nu) is a valid parameter set, 0 otherwise */
static inline int za_valid(double mu, double sigma, double nu) {
    return mu > 0.0 && R_FINITE(mu) && sigma > 0.0 && R_FINITE(sigma) &&
           nu >= 0.0 && nu <= 1.0;
}

/* NA if any input is NA, NaN otherwise */
static inline double za_na(double a, double b, double c, double d) {
    return (ISNA(a) || ISNA(b) || ISNA(c) || ISNA(d)) ? NA_REAL : R_NaN;
}

/* log(1 - f(0)) = log(1 - (1 + mu sigma)^(-1/sigma)), accurate for small
 * mu (f(0) close to 1) and small sigma (Poisson limit) */
static inline double za_logq0(double mu, double sigma) {
    return log(-expm1(-log1p(mu * sigma) / sigma));
}

/* log(1 - exp(l)) for l <= 0, accurate in both regimes */
static inline double za_log1_exp(double l) {
    return (l > -M_LN2) ? log(-expm1(l)) : log1p(-exp(l));
}

/* Integer test with the same fuzz as base R's d* functions */
static inline bool za_nonint(double x) {
    return fabs(x - nearbyint(x)) > 1e-7 * fmax2(1.0, fabs(x));
}

/* Log probability of a single observation (valid parameters, non-NaN x) */
static double za_logd1(double x, double mu, double sigma, double nu, bool *warn) {
    if (x < 0.0 || !R_FINITE(x)) return R_NegInf;
    if (za_nonint(x)) { *warn = true; return R_NegInf; }
    x = nearbyint(x);
    if (x == 0.0) return log(nu);
    return log1p(-nu) + dnbinom_mu(x, 1.0 / sigma, mu, 1) - za_logq0(mu, sigma);
}

/* log P(1 <= Y_NB <= k) for 1 <= k, the lower part of the zero-truncated
 * cdf without cancellation: sums the pmf downwards from k (largest term if
 * k is below the mode), with the ratio p(j-1)/p(j) = j / ((j - 1 + a) u),
 * a = 1/sigma, u = mu sigma / (1 + mu sigma). Stops once the terms are
 * decreasing and negligible. For very large k (only reached when the
 * zero-truncated median exceeds kmax) it falls back to F(k) - f(0). */
static double za_log_nb_1k(double k, double mu, double sigma) {
    const double kmax = 1e5;
    double a = 1.0 / sigma;
    if (k > kmax) {
        double F  = pnbinom_mu(k, a, mu, 1, 0);
        double f0 = dnbinom_mu(0.0, a, mu, 0);
        return log(F - f0);
    }
    double u = mu * sigma / (1.0 + mu * sigma);
    double term = 1.0, sum = 1.0;
    for (double j = k; j > 1.0; j--) {
        double ratio = j / ((j - 1.0 + a) * u);
        term *= ratio;
        sum  += term;
        if (ratio < 1.0 && term < 1e-17 * sum) break;
    }
    return dnbinom_mu(k, a, mu, 1) + log(sum);
}

/* cdf of a single observation (valid parameters, non-NaN q) */
static double za_cdf1(double q, double mu, double sigma, double nu, int lower, int logp) {
    // Outside the support / boundaries
    if (q < 0.0)       return lower ? (logp ? R_NegInf : 0.0) : (logp ? 0.0 : 1.0);
    if (!R_FINITE(q))  return lower ? (logp ? 0.0 : 1.0) : (logp ? R_NegInf : 0.0);

    double k = floor(q + 1e-7);
    double lup; // log of the upper tail P(Y > k)
    if (k == 0.0) {
        lup = log1p(-nu);
    } else {
        // P(Y > k) = (1 - nu) S(k) / (1 - f(0)), S the negative binomial survival
        lup = log1p(-nu) + pnbinom_mu(k, 1.0 / sigma, mu, 0, 1) - za_logq0(mu, sigma);
    }

    if (!lower) return logp ? lup : exp(lup);

    // Lower tail: 1 - upper if the upper tail is not small ...
    double llo;
    if (lup < -M_LN2) {
        llo = za_log1_exp(lup);
    // ... otherwise nu + (1 - nu) P(1 <= Y_NB <= k) / (1 - f(0)) directly
    } else if (k == 0.0) {
        llo = log(nu);
    } else {
        double lzt = log1p(-nu) + za_log_nb_1k(k, mu, sigma) - za_logq0(mu, sigma);
        llo = (nu > 0.0) ? logspace_add(log(nu), lzt) : lzt;
    }
    return logp ? llo : exp(llo);
}

/* Quantile of a single probability (valid parameters, p valid on its scale,
 * strictly inside the boundaries). Returns the smallest integer y with
 * F(y) >= p (lower tail) or S(y) <= p (upper tail), using za_cdf1() on the
 * same scale as the input, so that quantile(cdf(y)) == y exactly. The
 * negative binomial quantile gives the starting value, then an integer
 * bracket search and bisection make it exact. */
static inline bool za_qcond(double y, double p, double mu, double sigma, double nu, int lower, int logp) {
    if (y < 0.0) return false;
    double F = za_cdf1(y, mu, sigma, nu, lower, logp);
    return lower ? (F >= p) : (F <= p);
}

static double za_q1(double p, double mu, double sigma, double nu, int lower, int logp) {
    double a = 1.0 / sigma, lq0 = za_logq0(mu, sigma);

    // Log probabilities of the requested tail and of the other tail
    double lp    = logp ? p : log(p);
    double lp_lo = lower ? lp : za_log1_exp(lp);  // log P(Y <= y)
    double lp_up = lower ? za_log1_exp(lp) : lp;  // log P(Y > y)

    // Zero if the target probability is reached at y = 0
    if (lp_lo <= log(nu)) return 0.0;
    if (nu == 1.0) return 0.0;

    // Starting value from the negative binomial quantile in the smaller tail
    double y;
    if (lp_up < -M_LN2) {
        // S(y) <= p_up q0 / (1 - nu)
        y = qnbinom_mu(lp_up + lq0 - log1p(-nu), a, mu, 0, 1);
    } else {
        // F(y) >= f(0) + q0 (p_lo - nu) / (1 - nu)
        double t = (exp(lp_lo) - nu) / (1.0 - nu);
        y = qnbinom_mu(fmin2(1.0, -expm1(lq0) + t * exp(lq0)), a, mu, 1, 0);
    }
    if (!R_FINITE(y) || y < 1.0) y = 1.0;

    // Bracket [lo, hi] with cond(lo) false and cond(hi) true
    double lo, hi, step = 1.0;
    if (za_qcond(y, p, mu, sigma, nu, lower, logp)) {
        hi = y; lo = y - 1.0;
        while (za_qcond(lo, p, mu, sigma, nu, lower, logp)) {
            hi = lo; lo = fmax2(-1.0, hi - step); step *= 2.0;
        }
    } else {
        lo = y; hi = y + 1.0;
        while (!za_qcond(hi, p, mu, sigma, nu, lower, logp)) {
            lo = hi; hi = lo + step; step *= 2.0;
            if (hi > 1e300) return R_PosInf;
        }
    }
    // Integer bisection
    while (hi - lo > 1.0) {
        double mid = floor(lo + (hi - lo) / 2.0);
        if (za_qcond(mid, p, mu, sigma, nu, lower, logp)) hi = mid; else lo = mid;
    }
    return hi;
}

/* Probability mass function
 *
 * - x, mu, sigma, nu: double vectors of equal length
 * - give_log: logical, return log probabilities?
 */
SEXP c_dzanegbin(SEXP x, SEXP mu, SEXP sigma, SEXP nu, SEXP give_log) {
    R_xlen_t n = XLENGTH(x);
    int lg = asLogical(give_log);
    const double *px = REAL(x), *pm = REAL(mu), *ps = REAL(sigma), *pn = REAL(nu);

    SEXP rval = PROTECT(allocVector(REALSXP, n));
    double *r = REAL(rval);
    bool warn = false;

    for (R_xlen_t i = 0; i < n; i++) {
        if (ISNAN(px[i]) || ISNAN(pm[i]) || ISNAN(ps[i]) || ISNAN(pn[i])) {
            r[i] = za_na(px[i], pm[i], ps[i], pn[i]);
        } else if (!za_valid(pm[i], ps[i], pn[i])) {
            r[i] = R_NaN;
        } else {
            double ld = za_logd1(px[i], pm[i], ps[i], pn[i], &warn);
            r[i] = lg ? ld : exp(ld);
        }
    }
    if (warn) warning("non-integer x; probability set to 0");

    UNPROTECT(1);
    return rval;
}

/* Cumulative distribution function
 *
 * - q, mu, sigma, nu: double vectors of equal length
 * - lower_tail, log_p: logical flags as in base R
 */
SEXP c_pzanegbin(SEXP q, SEXP mu, SEXP sigma, SEXP nu, SEXP lower_tail, SEXP log_p) {
    R_xlen_t n = XLENGTH(q);
    int lower = asLogical(lower_tail), logp = asLogical(log_p);
    const double *pq = REAL(q), *pm = REAL(mu), *ps = REAL(sigma), *pn = REAL(nu);

    SEXP rval = PROTECT(allocVector(REALSXP, n));
    double *r = REAL(rval);

    for (R_xlen_t i = 0; i < n; i++) {
        if (ISNAN(pq[i]) || ISNAN(pm[i]) || ISNAN(ps[i]) || ISNAN(pn[i])) {
            r[i] = za_na(pq[i], pm[i], ps[i], pn[i]);
        } else if (!za_valid(pm[i], ps[i], pn[i])) {
            r[i] = R_NaN;
        } else {
            r[i] = za_cdf1(pq[i], pm[i], ps[i], pn[i], lower, logp);
        }
    }

    UNPROTECT(1);
    return rval;
}

/* Quantile function
 *
 * - p, mu, sigma, nu: double vectors of equal length
 * - lower_tail, log_p: logical flags as in base R
 *
 * Probabilities outside [0, 1] (or (-Inf, 0] for log_p) give NaN.
 */
SEXP c_qzanegbin(SEXP p, SEXP mu, SEXP sigma, SEXP nu, SEXP lower_tail, SEXP log_p) {
    R_xlen_t n = XLENGTH(p);
    int lower = asLogical(lower_tail), logp = asLogical(log_p);
    const double *pp = REAL(p), *pm = REAL(mu), *ps = REAL(sigma), *pn = REAL(nu);

    SEXP rval = PROTECT(allocVector(REALSXP, n));
    double *r = REAL(rval);

    for (R_xlen_t i = 0; i < n; i++) {
        double pr = pp[i];
        if (ISNAN(pr) || ISNAN(pm[i]) || ISNAN(ps[i]) || ISNAN(pn[i])) {
            r[i] = za_na(pr, pm[i], ps[i], pn[i]);
            continue;
        }
        if (!za_valid(pm[i], ps[i], pn[i]) ||
            (logp ? pr > 0.0 : (pr < 0.0 || pr > 1.0))) {
            r[i] = R_NaN;
            continue;
        }
        // Boundaries: probability 0 or 1 on the lower-tail scale
        bool plo0 = logp ? (lower ? pr == R_NegInf : pr == 0.0) : (lower ? pr == 0.0 : pr == 1.0);
        bool plo1 = logp ? (lower ? pr == 0.0 : pr == R_NegInf) : (lower ? pr == 1.0 : pr == 0.0);
        if (plo0) { r[i] = 0.0; continue; }
        if (plo1) { r[i] = (pn[i] == 1.0) ? 0.0 : R_PosInf; continue; }

        r[i] = za_q1(pr, pm[i], ps[i], pn[i], lower, logp);
    }

    UNPROTECT(1);
    return rval;
}
