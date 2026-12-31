/* Density, distribution, quantile, and random functions of the Tweedie
 * distribution. Called from R/TweedieX.R via .Call() (dtweediex, ptweediex,
 * qtweediex, rtweediex); the kernels are shared with deriv_TweedieX.c.
 *
 * Parametrization: mean mu > 0 (any real for power = 0), dispersion phi > 0,
 * power index p = power with p = 0 or p >= 1. Exponential dispersion form
 *   log f(y) = (y theta - kappa) / phi + log a(y, phi).
 *
 * Cases:
 *   p = 0          Normal(mu, sqrt(phi))
 *   p = 1          phi * Poisson(mu / phi)        (lattice phi * N_0)
 *   p = 2          Gamma(shape = 1 / phi, scale = phi * mu)
 *   p = 3          Inverse Gaussian(mean mu, shape 1 / phi)
 *   1 < p < 2      compound Poisson-Gamma: N ~ Poisson(lambda), Y | N = n ~
 *                  Gamma(n alpha, tau), point mass exp(-lambda) at 0. The
 *                  density is a series with positive terms, summed around its
 *                  largest term (located by a local search), not around the
 *                  Poisson mean.
 *   p > 2, p != 3  exponentially tilted positive stable law with index
 *                  a = (p - 2) / (p - 1). Its density is evaluated with
 *                  Zolotarev's integral representation, a finite integral
 *                  over (0, pi) with a positive integrand (no alternating
 *                  series, no oscillatory Fourier inversion). The cdf
 *                  integrates the density.
 *
 * All inputs of the entry points are recycled to a common length in R.
 */

#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <math.h>
#include <float.h>
#include "tweedie.h"

/* Define pi if not yet defined by Rmath.h */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Terms smaller than exp(-TW_LOGTOL) times the largest term are dropped */
#define TW_LOGTOL 40.0

/* ------------------------------------------------------------------------
 * Vector-valued globally adaptive Gauss-Kronrod 7/15 quadrature.
 * Integrates up to TW_NF functions at once (same nodes); the error
 * estimate and the subdivision are driven by the first component.
 * Nodes never hit the interval end points.
 * ------------------------------------------------------------------------ */

#define TW_NF      3
#define TW_MAXINT  500

static const double tw_xgk[8] = {
    0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
    0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
    0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
    0.207784955007898467600689403773245, 0.000000000000000000000000000000000
};
static const double tw_wgk[8] = {
    0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
    0.104790010322250183839876322541518, 0.140653259715525918745189590510237,
    0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
    0.204432940075298892414161999234649, 0.209482141084727828012999174891714
};
static const double tw_wg[4] = {
    0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
    0.381830050505118944950369775488975, 0.417959183673469387755102040816327
};

typedef void (*tw_vfun)(double x, void *ctx, double *out);

static void tw_gk15(tw_vfun f, void *ctx, int nf, double a, double b, double *res, double *err)
{
    double c = 0.5 * (a + b), h = 0.5 * (b - a);
    double fc[TW_NF], f1[TW_NF], f2[TW_NF], resg[TW_NF], resk[TW_NF];
    int i, j;

    f(c, ctx, fc);
    for (i = 0; i < nf; i++) { 
        resk[i] = tw_wgk[7] * fc[i]; resg[i] = tw_wg[3] * fc[i];
    }
    for (j = 0; j < 7; j++) {
        double x = h * tw_xgk[j];
        f(c - x, ctx, f1);
        f(c + x, ctx, f2);
        for (i = 0; i < nf; i++) {
            resk[i] += tw_wgk[j] * (f1[i] + f2[i]);
            if (j % 2 == 1) resg[i] += tw_wg[j / 2] * (f1[i] + f2[i]);
        }
    }
    for (i = 0; i < nf; i++) res[i] = resk[i] * h;
    *err = fabs((resk[0] - resg[0]) * h);
}

/* Integral of f over (a, b); res[0..nf-1] are the integrals */
static void tw_integrate(tw_vfun f, void *ctx, int nf, double a, double b, double reltol, double *res)
{
    double ia[TW_MAXINT], ib[TW_MAXINT], ie[TW_MAXINT], ir[TW_MAXINT][TW_NF];
    int n = 1, i, k;

    ia[0] = a; ib[0] = b;
    tw_gk15(f, ctx, nf, a, b, ir[0], &ie[0]);

    while (n < TW_MAXINT) {
        double tot = 0.0, etot = 0.0;
        int imax = 0;
        for (i = 0; i < n; i++) {
            tot += ir[i][0]; etot += ie[i];
            if (ie[i] > ie[imax]) imax = i;
        }
        if (etot <= reltol * fabs(tot) || etot < 1e-300) break;

        /* bisect the interval with the largest error */
        double m = 0.5 * (ia[imax] + ib[imax]);
        if (m <= ia[imax] || m >= ib[imax]) break;     /* no further resolution */
        ia[n] = m; ib[n] = ib[imax]; ib[imax] = m;
        tw_gk15(f, ctx, nf, ia[imax], ib[imax], ir[imax], &ie[imax]);
        tw_gk15(f, ctx, nf, ia[n], ib[n], ir[n], &ie[n]);
        n++;
    }

    for (k = 0; k < nf; k++) {
        res[k] = 0.0;
        for (i = 0; i < n; i++) res[k] += ir[i][k];
    }
}

/* ------------------------------------------------------------------------
 * Brent root finder on [ax, bx] with f(ax), f(bx) of opposite sign
 * (same algorithm as local_zeroin() in c_SinhArcsinh.c)
 * ------------------------------------------------------------------------ */

static double tw_zeroin(double ax, double bx, double fa, double fb,
                        double (*f)(double x, void *info), void *info, double tol)
{
    double a = ax, b = bx, c = a, fc = fa, d = 0.0, e = 0.0;
    int iter;

    if (fa == 0.0) return a;
    if (fb == 0.0) return b;

    for (iter = 0; iter < 1000; iter++) {
        if ((fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0)) { c = a; fc = fa; d = b - a; e = d; }
        if (fabs(fc) < fabs(fb)) { a = b; b = c; c = a; fa = fb; fb = fc; fc = fa; }

        double tol1 = 2.0 * DBL_EPSILON * fabs(b) + 0.5 * tol;
        double xm = 0.5 * (c - b);
        if (fabs(xm) <= tol1 || fb == 0.0) return b;

        if (fabs(e) >= tol1 && fabs(fa) > fabs(fb)) {
            double s = fb / fa, p, q;
            if (a == c) {
                p = 2.0 * xm * s; q = 1.0 - s;
            } else {
                double r = fb / fc;
                q = fa / fc;
                p = s * (2.0 * xm * q * (q - r) - (b - a) * (r - 1.0));
                q = (q - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if (p > 0.0) q = -q;
            p = fabs(p);
            double min1 = 3.0 * xm * q - fabs(tol1 * q), min2 = fabs(e * q);
            if (2.0 * p < (min1 < min2 ? min1 : min2)) { e = d; d = p / q; } else { d = xm; e = d; }
        } else {
            d = xm; e = d;
        }
        a = b; fa = fb;
        b += (fabs(d) > tol1) ? d : ((xm > 0.0) ? tol1 : -tol1);
        fb = f(b, info);
    }
    return b;
}

/* ------------------------------------------------------------------------
 * Parameters and EDM pieces
 * ------------------------------------------------------------------------ */

int tw_valid(double mu, double phi, double power)
{
    if (!R_FINITE(mu) || !R_FINITE(phi) || !R_FINITE(power)) return 0;
    if (phi <= 0.0) return 0;
    if (power != 0.0 && power < 1.0) return 0;
    if (power != 0.0 && mu <= 0.0) return 0;
    return 1;
}

void tw_theta_kappa(double mu, double power, double *theta, double *kappa)
{
    if (power == 0.0) {
        *theta = mu;        *kappa = 0.5 * mu * mu;
    } else if (power == 1.0) {
        *theta = log(mu);   *kappa = mu;
    } else if (power == 2.0) {
        *theta = -1.0 / mu; *kappa = log(mu);
    } else {
        *theta = pow(mu, 1.0 - power) / (1.0 - power);
        *kappa = pow(mu, 2.0 - power) / (2.0 - power);
    }
}

/* ------------------------------------------------------------------------
 * 1 < p < 2: compound Poisson-Gamma
 *   lambda = mu^(2-p) / (phi (2-p)), alpha = (2-p) / (p-1), tau = phi (p-1) mu^(p-1)
 * For y > 0:
 *   log f(y) = -lambda - y / tau - log(y) + log sum_n exp(t_n),
 *   t_n = n L - lgamma(n + 1) - lgamma(n alpha),  L = log(lambda) + alpha log(y / tau).
 * t_n is concave in n; the sum is taken around its maximum.
 * ------------------------------------------------------------------------ */

static void tw_cp_params(double mu, double phi, double power,
                         double *lambda, double *alpha, double *tau)
{
    *lambda = pow(mu, 2.0 - power) / (phi * (2.0 - power));
    *alpha  = (2.0 - power) / (power - 1.0);
    *tau    = phi * (power - 1.0) * pow(mu, power - 1.0);
}

static double tw_cp_term(double n, double L, double alpha)
{
    return n * L - lgammafn(n + 1.0) - lgammafn(n * alpha);
}

/* log sum_n exp(t_n); optionally the weighted mean and variance of n
 * (weights proportional to exp(t_n)), used for the phi derivatives. */
static double tw_cp_logsum(double L, double alpha, double *mean_n, double *var_n)
{
    /* Stirling: maximum of t_n near n with L = log(n) + alpha log(n alpha) */
    double n0 = exp((L - alpha * log(alpha)) / (1.0 + alpha));
    double n  = fmax(1.0, floor(n0));
    if (!R_FINITE(n) || n > 1e15) n = fmax(1.0, fmin(n0, 1e15));

    /* local search for the largest term (t_n concave in n) */
    double tn = tw_cp_term(n, L, alpha);
    while (tw_cp_term(n + 1.0, L, alpha) > tn) { n += 1.0; tn = tw_cp_term(n, L, alpha); }
    while (n > 1.0 && tw_cp_term(n - 1.0, L, alpha) > tn) { n -= 1.0; tn = tw_cp_term(n, L, alpha); }

    /* sum outward from the maximum */
    double s0 = 1.0, s1 = n, s2 = n * n, j, w;
    for (j = n + 1.0; ; j += 1.0) {
        double d = tw_cp_term(j, L, alpha) - tn;
        if (!(d >= -TW_LOGTOL)) break;   /* also stops on NaN */
        w = exp(d); s0 += w; s1 += w * j; s2 += w * j * j;
    }
    for (j = n - 1.0; j >= 1.0; j -= 1.0) {
        double d = tw_cp_term(j, L, alpha) - tn;
        if (!(d >= -TW_LOGTOL)) break;   /* also stops on NaN */
        w = exp(d); s0 += w; s1 += w * j; s2 += w * j * j;
    }

    if (mean_n) {
        double m = s1 / s0;
        *mean_n = m;
        *var_n  = fmax(s2 / s0 - m * m, 0.0);
    }
    return tn + log(s0);
}

static double tw_cp_logd(double y, double mu, double phi, double power)
{
    double lambda, alpha, tau;
    tw_cp_params(mu, phi, power, &lambda, &alpha, &tau);
    if (y == 0.0) return -lambda;
    double L = log(lambda) + alpha * log(y / tau);
    return -lambda - y / tau - log(y) + tw_cp_logsum(L, alpha, NULL, NULL);
}

/* log of the n-th cdf term: log dpois(n, lambda) + log P(Y_n <= y) (lower) or
 * + log P(Y_n > y) (upper), Y_n ~ Gamma(n alpha, tau) */
static double tw_cp_cdfterm(double n, double y, double lambda, double alpha, double tau, int lower)
{
    return dpois(n, lambda, 1) + pgamma(y, n * alpha, tau, lower, 1);
}

/* P(Y <= y) (lower = 1) or P(Y > y) (lower = 0) for y > 0. The terms are
 * unimodal in n: the maximum is found by an integer ternary search, then the
 * terms are summed outward. */
static double tw_cp_cdf(double y, double mu, double phi, double power, int lower)
{
    double lambda, alpha, tau;
    tw_cp_params(mu, phi, power, &lambda, &alpha, &tau);

    double nstar = fmax(1.0, y / (alpha * tau));            /* E[Y_n] = y */
    double lo = 1.0, hi = floor(fmax(lambda + 40.0 * sqrt(lambda), 4.0 * nstar) + 50.0);
    while (hi - lo > 2.0) {
        double m1 = lo + floor((hi - lo) / 3.0), m2 = hi - floor((hi - lo) / 3.0);
        if (tw_cp_cdfterm(m1, y, lambda, alpha, tau, lower) <
            tw_cp_cdfterm(m2, y, lambda, alpha, tau, lower)) lo = m1; else hi = m2;
    }
    double n = lo, tn = tw_cp_cdfterm(lo, y, lambda, alpha, tau, lower), j;
    for (j = lo + 1.0; j <= hi; j += 1.0) {
        double t = tw_cp_cdfterm(j, y, lambda, alpha, tau, lower);
        if (t > tn) { tn = t; n = j; }
    }

    /* point mass at zero belongs to the lower tail */
    double s = lower ? exp(-lambda - tn) : 0.0;
    s += 1.0;
    for (j = n + 1.0; ; j += 1.0) {
        double d = tw_cp_cdfterm(j, y, lambda, alpha, tau, lower) - tn;
        if (!(d >= -TW_LOGTOL)) break;   /* also stops on NaN */
        s += exp(d);
    }
    for (j = n - 1.0; j >= 1.0; j -= 1.0) {
        double d = tw_cp_cdfterm(j, y, lambda, alpha, tau, lower) - tn;
        if (!(d >= -TW_LOGTOL)) break;   /* also stops on NaN */
        s += exp(d);
    }
    return fmin(exp(tn + log(s)), 1.0);
}

/* ------------------------------------------------------------------------
 * p > 2: exponentially tilted positive stable law.
 *
 * Let X be positive a-stable with E exp(-s X) = exp(-s^a), a = (p-2)/(p-1).
 * Then Y = b X tilted by exp(-y / tau), i.e.
 *   log f(y) = (y theta - kappa) / phi - log(b) + log f_X(y / b),
 *   log b = log(p-1) - (p-1)/(p-2) log(p-2) - log(phi) / (p-2)   (free of mu).
 *
 * Zolotarev (Kanter): with g = a / (1-a), u = x^(-g),
 *   f_X(x) = a / ((1-a) pi) x^(-1/(1-a)) int_0^pi A(t) exp(-A(t) u) dt,
 *   A(t) = (sin(a t) / sin(t))^(1/(1-a)) sin((1-a) t) / sin(a t),
 * A increasing from A(0+) = (1-a) a^g to infinity. The integrand is scaled
 * by exp(-M), M = its maximum, and the integral is split at the maximum.
 * J_k = int (A u)^k A exp(-A u - M) dt (k = 0, 1, 2) give the phi derivatives.
 * Everything is on the log scale (b over- or underflows for p close to 2).
 * ------------------------------------------------------------------------ */

static double tw_logA(double t, double a)
{
    double s1 = sin(a * t);
    double s0 = (t > 0.5 * M_PI) ? sin(M_PI - t) : sin(t);
    double s2 = sin((1.0 - a) * t);
    return (log(s1) - log(s0)) / (1.0 - a) + log(s2) - log(s1);
}

typedef struct { double a, lu, M; } tw_zctx;

static void tw_zolo_integrand(double t, void *ctx, double *out)
{
    const tw_zctx *z = (const tw_zctx *) ctx;
    double la = tw_logA(t, z->a);
    double Au = exp(la + z->lu);
    double v  = exp(la - Au - z->M);
    if (!R_FINITE(v) || !R_FINITE(Au)) { out[0] = out[1] = out[2] = 0.0; return; }
    out[0] = v; out[1] = Au * v; out[2] = Au * Au * v;
}

/* log of the scaled integrand plus TW_LOGTOL (0 where the integrand has
 * dropped to exp(-TW_LOGTOL) of its maximum); finite for root finding */
static double tw_zolo_drop(double t, void *ctx)
{
    const tw_zctx *z = (const tw_zctx *) ctx;
    double la = tw_logA(t, z->a);
    double v  = la - exp(la + z->lu) - z->M + TW_LOGTOL;
    return R_FINITE(v) ? v : (v > 0 ? 1e300 : -1e300);
}

typedef struct { double a, lu; } tw_rootctx;

static double tw_zolo_root(double t, void *ctx)
{
    const tw_rootctx *r = (const tw_rootctx *) ctx;
    return tw_logA(t, r->a) + r->lu;
}

/* log f_X(x) by the Feller (Dunn-Smyth) series, given lx = log(x):
 *
 *   f_X(x) = 1 / (pi x) sum_{k >= 1} (-1)^(k+1) Gamma(k a + 1) / k! sin(pi k a) x^(-k a)
 *
 * which converges for all x > 0 (0 < a < 1), fast for large x. The terms are
 * not strictly alternating, so the result is accepted only if it is certified:
 *  - tail bound: once the magnitudes m_k = Gamma(k a + 1) / k! x^(-k a) decrease,
 *    the remaining sum is below m_k r / (1 - r), r = m_k / m_(k-1) (the ratio
 *    keeps decreasing), and this must be below 1e-17 |S|;
 *  - cancellation: the largest term must not exceed 100 |S| (rounding error
 *    then below ~1e-13 relative), and S > 0.
 * Returns 1 and sets *ld on success, 0 if the integral must be used instead
 * (small x, where the terms cancel, or more than TW_SERIES_KMAX terms).
 * Pre-screen: the series is never accepted for x^(-a) > 3.5 (it is for
 * x^(-a) <= 3 at most, less for a close to 0 or 1), so these cases go to the
 * integral without summing (e.g. all of p close to 2, where b is extreme).
 */
#define TW_SERIES_KMAX 100

static int tw_stable_logd_series(double lx, double a, double *ld)
{
    double lmax = R_NegInf, S = 0.0, prev = R_NegInf, lfact = 0.0;
    int k, converged = 0;

    if (-a * lx > log(3.5)) return 0;

    for (k = 1; k <= TW_SERIES_KMAX; k++) {
        lfact += log((double) k);                                   /* log k! */
        double lm = lgammafn(k * a + 1.0) - lfact - k * a * lx;    /* log m_k */
        double sn = sin(M_PI * fmod(k * a, 2.0));
        if (k % 2 == 0) sn = -sn;                                   /* (-1)^(k+1) */

        /* S is scaled by exp(-lmax), lmax the largest log magnitude so far */
        if (lm > lmax) { S *= exp(lmax - lm); lmax = lm; }
        S += sn * exp(lm - lmax);

        if (lm < prev) {
            double r = exp(lm - prev);
            if (exp(lm - lmax) * r / (1.0 - r) < 1e-17 * fabs(S)) { converged = 1; break; }
        }
        prev = lm;
    }

    if (!converged || !(S >= 1e-2)) return 0;
    *ld = -log(M_PI) - lx + lmax + log(S);
    return 1;
}

/* log f_X(x) given lx = log(x); if r1/r2 are not NULL also J1/J0 and J2/J0.
 * The density alone (r1 == NULL) uses the series where it is certified. */
static double tw_stable_logd(double lx, double a, double *r1, double *r2)
{
    double ld;
    if (r1 == NULL && tw_stable_logd_series(lx, a, &ld)) return ld;

    double g   = a / (1.0 - a);
    double lu  = -g * lx;
    double lA0 = g * log(a) + log1p(-a);
    double ts  = 0.0, M;

    if (-lu > lA0) {
        /* maximum of log A - A u at A = 1/u, inside (0, pi) */
        tw_rootctx rc = { a, lu };
        double ax = 1e-10, bx = M_PI * (1.0 - 1e-15);
        double fa = tw_zolo_root(ax, &rc), fb = tw_zolo_root(bx, &rc);
        if (fa >= 0.0) {
            ts = 0.0;
            M  = lA0 - exp(lA0 + lu);
        } else if (fb <= 0.0) {
            /* maximum not resolvable below pi: scale with the value at bx */
            ts = M_PI;
            double lb = tw_logA(bx, a);
            M  = lb - exp(lb + lu);
        } else {
            ts = tw_zeroin(ax, bx, fa, fb, tw_zolo_root, &rc, 1e-14);
            M  = -lu - 1.0;
        }
    } else {
        /* maximum at t = 0 */
        M = lA0 - exp(lA0 + lu);
    }

    /* density underflows (A(0) u overflows): log f is -Inf in double precision */
    if (!R_FINITE(M)) {
        if (r1) { *r1 = R_NaN; *r2 = R_NaN; }
        return R_NegInf;
    }

    /* Integration window: the log integrand log A - A u - M is unimodal in t
     * (A is increasing), so find the points left and right of the maximum ts
     * where it has dropped to -TW_LOGTOL. Integrating over this window, split
     * at ts, works for arbitrarily narrow peaks (small or large x). */
    tw_zctx z = { a, lu, M };
    double ax = 1e-300, bx = M_PI * (1.0 - 1e-15);
    double tlo = 0.0, thi = M_PI;
    if (ts > 0.0) {
        double fa = tw_zolo_drop(ax, &z);
        if (fa < 0.0) tlo = tw_zeroin(ax, ts, fa, tw_zolo_drop(ts, &z), tw_zolo_drop, &z, 1e-15 * ts);
    }
    if (ts < M_PI) {
        double fb = tw_zolo_drop(bx, &z);
        if (fb < 0.0) thi = tw_zeroin(fmax(ts, ax), bx, tw_zolo_drop(fmax(ts, ax), &z), fb, tw_zolo_drop, &z, 1e-15);
    }

    double J[TW_NF] = { 0.0, 0.0, 0.0 }, Jp[TW_NF];
    int nf = r1 ? 3 : 1, k;
    if (ts > tlo) {
        tw_integrate(tw_zolo_integrand, &z, nf, tlo, ts, 1e-12, Jp);
        for (k = 0; k < nf; k++) J[k] += Jp[k];
    }
    if (thi > ts) {
        tw_integrate(tw_zolo_integrand, &z, nf, ts, thi, 1e-12, Jp);
        for (k = 0; k < nf; k++) J[k] += Jp[k];
    }
    if (r1) { *r1 = J[1] / J[0]; *r2 = J[2] / J[0]; }

    return log(a / ((1.0 - a) * M_PI)) - lx / (1.0 - a) + M + log(J[0]);
}

static double tw_logb(double phi, double power)
{
    return log(power - 1.0) - (power - 1.0) / (power - 2.0) * log(power - 2.0) - log(phi) / (power - 2.0);
}

static double tw_bigp_logd(double y, double mu, double phi, double power)
{
    double a = (power - 2.0) / (power - 1.0), theta, kappa;
    tw_theta_kappa(mu, power, &theta, &kappa);
    double logb = tw_logb(phi, power);
    return (y * theta - kappa) / phi - logb + tw_stable_logd(log(y) - logb, a, NULL, NULL);
}

/* cdf by integrating the density: P(Y <= y) or P(Y > y) */
typedef struct { double mu, phi, power, y; int upper; } tw_dctx;

static void tw_bigp_dens(double t, void *ctx, double *out)
{
    const tw_dctx *s = (const tw_dctx *) ctx;
    /* upper tail: t = y / v, v in (0, 1), dt = y / v^2 dv */
    double yy = s->upper ? s->y / t : t;
    double jac = s->upper ? s->y / (t * t) : 1.0;
    double v = exp(tw_bigp_logd(yy, s->mu, s->phi, s->power)) * jac;
    out[0] = R_FINITE(v) ? v : 0.0;
}

static double tw_bigp_cdf(double y, double mu, double phi, double power, int lower)
{
    /* integrate over the smaller tail, the other one by complement */
    int upper = (y > mu);
    tw_dctx s = { mu, phi, power, y, upper };
    double res[TW_NF];
    tw_integrate(tw_bigp_dens, &s, 1, 0.0, upper ? 1.0 : y, 1e-10, res);
    double v = fmin(fmax(res[0], 0.0), 1.0);
    return (upper == !lower) ? v : 1.0 - v;
}

/* ------------------------------------------------------------------------
 * p = 3: inverse Gaussian with mean m and shape s = 1 / phi
 * ------------------------------------------------------------------------ */

static double tw_ig_logd(double y, double m, double s)
{
    return 0.5 * (log(s) - log(2.0 * M_PI) - 3.0 * log(y)) - s * (y - m) * (y - m) / (2.0 * m * m * y);
}

static double tw_ig_cdf(double y, double m, double s, int lower)
{
    double sq = sqrt(s / y);
    double t2 = exp(2.0 * s / m + pnorm(-sq * (y / m + 1.0), 0.0, 1.0, 1, 1));
    if (lower) return fmin(pnorm(sq * (y / m - 1.0), 0.0, 1.0, 1, 0) + t2, 1.0);
    return fmax(pnorm(sq * (y / m - 1.0), 0.0, 1.0, 0, 0) - t2, 0.0);
}

/* ------------------------------------------------------------------------
 * Scalar kernels
 * ------------------------------------------------------------------------ */

static int tw_lattice_warn = 0;   /* set if p = 1 and y / phi is not an integer */

double tw_logd1(double y, double mu, double phi, double power)
{
    if (power == 0.0) return dnorm(y, mu, sqrt(phi), 1);
    if (y < 0.0 || !R_FINITE(y)) return R_NegInf;

    if (power == 1.0) {
        double k = y / phi;
        if (fabs(k - nearbyint(k)) > 1e-8 * fmax(1.0, k)) { tw_lattice_warn = 1; return R_NegInf; }
        return dpois(nearbyint(k), mu / phi, 1);
    }
    if (power == 2.0) return dgamma(y, 1.0 / phi, phi * mu, 1);
    if (power < 2.0)  return tw_cp_logd(y, mu, phi, power);
    if (y == 0.0)     return R_NegInf;
    if (power == 3.0) return tw_ig_logd(y, mu, 1.0 / phi);
    return tw_bigp_logd(y, mu, phi, power);
}

static double tw_cdf1(double y, double mu, double phi, double power, int lower)
{
    if (power == 0.0) return pnorm(y, mu, sqrt(phi), lower, 0);
    if (y < 0.0) return lower ? 0.0 : 1.0;
    if (y == R_PosInf) return lower ? 1.0 : 0.0;

    if (power == 1.0) return ppois(floor(y / phi * (1.0 + 1e-12)), mu / phi, lower, 0);
    if (power == 2.0) return pgamma(y, 1.0 / phi, phi * mu, lower, 0);
    if (power < 2.0) {
        if (y == 0.0) {
            double lambda, alpha, tau;
            tw_cp_params(mu, phi, power, &lambda, &alpha, &tau);
            return lower ? exp(-lambda) : -expm1(-lambda);
        }
        return tw_cp_cdf(y, mu, phi, power, lower);
    }
    if (y == 0.0) return lower ? 0.0 : 1.0;
    if (power == 3.0) return tw_ig_cdf(y, mu, 1.0 / phi, lower);
    return tw_bigp_cdf(y, mu, phi, power, lower);
}

/* Quantile by root finding on the cdf (lower tail for prob < 0.5, upper
 * tail otherwise, for accuracy in both tails) */
typedef struct { double mu, phi, power, target; int lower; } tw_qctx;

static double tw_qroot(double y, void *ctx)
{
    const tw_qctx *q = (const tw_qctx *) ctx;
    double v = tw_cdf1(y, q->mu, q->phi, q->power, q->lower) - q->target;
    return q->lower ? v : -v;
}

static double tw_q1(double prob, double mu, double phi, double power)
{
    if (ISNAN(prob) || prob < 0.0 || prob > 1.0) return R_NaN;
    if (power == 0.0) return qnorm(prob, mu, sqrt(phi), 1, 0);
    if (prob == 0.0) return 0.0;
    if (prob == 1.0) return R_PosInf;
    if (power == 1.0) return phi * qpois(prob, mu / phi, 1, 0);
    if (power == 2.0) return qgamma(prob, 1.0 / phi, phi * mu, 1, 0);

    if (power < 2.0) {
        double lambda, alpha, tau;
        tw_cp_params(mu, phi, power, &lambda, &alpha, &tau);
        if (prob <= exp(-lambda)) return 0.0;
    }

    tw_qctx q = { mu, phi, power, prob < 0.5 ? prob : 1.0 - prob, prob < 0.5 };
    double lo = 0.0, hi = mu + 10.0 * sqrt(phi * pow(mu, power));
    double flo = tw_qroot(lo, &q), fhi = tw_qroot(hi, &q);
    int it = 0;
    while (fhi < 0.0 && it++ < 100) { lo = hi; flo = fhi; hi *= 2.0; fhi = tw_qroot(hi, &q); }
    if (fhi < 0.0) return R_PosInf;
    if (flo >= 0.0) return lo;

    return tw_zeroin(lo, hi, flo, fhi, tw_qroot, &q, 1e-13 * fmax(1.0, hi));
}

/* Michael, Schucany & Haas (1976) sampler for the inverse Gaussian */
static double tw_rig1(double m, double s)
{
    double nu = norm_rand();
    nu = nu * nu;
    double x = m + m * m * nu / (2.0 * s) - m / (2.0 * s) * sqrt(4.0 * m * s * nu + m * m * nu * nu);
    return (unif_rand() <= m / (m + x)) ? x : m * m / x;
}

/* One draw of the tilted stable law with log Laplace transform
 * c (1 - (1 + tau s)^a), c <= TW_RMAXC: Y is the sum of m = ceil(c) draws
 * with c / m each, each drawn by rejection from b X (X positive stable,
 * Kanter's representation) with acceptance probability exp(-b X / tau). */
#define TW_RMAXC 1000.0

static double tw_rbigp1(double c, double tau, double a)
{
    double m = fmax(1.0, ceil(c)), cm = c / m, sum = 0.0;
    double logb = log(tau) + log(cm) / a, ltau = log(tau);
    int i;
    for (i = 0; i < (int) m; i++) {
        for (;;) {
            double t  = M_PI * unif_rand();
            double e  = exp_rand();
            double lz = logb + (1.0 - a) / a * (tw_logA(t, a) - log(e));   /* log(b X) */
            if (log(unif_rand()) <= -exp(lz - ltau)) { sum += exp(lz); break; }
        }
    }
    return sum;
}

static double tw_r1(double mu, double phi, double power)
{
    if (power == 0.0) return rnorm(mu, sqrt(phi));
    if (power == 1.0) return phi * rpois(mu / phi);
    if (power == 2.0) return rgamma(1.0 / phi, phi * mu);
    if (power == 3.0) return tw_rig1(mu, 1.0 / phi);
    if (power < 2.0) {
        double lambda, alpha, tau;
        tw_cp_params(mu, phi, power, &lambda, &alpha, &tau);
        double N = rpois(lambda);
        return (N == 0.0) ? 0.0 : rgamma(N * alpha, tau);
    }
    double a = (power - 2.0) / (power - 1.0);
    double c = pow(mu, 2.0 - power) / (phi * (power - 2.0));
    double tau = phi * (power - 1.0) * pow(mu, power - 1.0);
    if (c <= TW_RMAXC) return tw_rbigp1(c, tau, a);
    /* very concentrated distributions: inversion of the cdf */
    return tw_q1(unif_rand(), mu, phi, power);
}

/* ------------------------------------------------------------------------
 * Derivatives of log a(y, phi) with respect to phi (see tweedie.h)
 * ------------------------------------------------------------------------ */

int tw_dloga_dphi(double y, double mu, double phi, double power, double *d1, double *d2)
{
    if (power == 1.0) return 0;

    if (power == 0.0) {
        *d1 = y * y / (2.0 * phi * phi) - 1.0 / (2.0 * phi);
        *d2 = -y * y / (phi * phi * phi) + 1.0 / (2.0 * phi * phi);
    } else if (power == 2.0) {
        /* log a = (1/phi - 1) log(y) - lgamma(1/phi) - log(phi) / phi */
        double N = digamma(1.0 / phi) + log(phi) - log(y) - 1.0;
        *d1 = N / (phi * phi);
        *d2 = -trigamma(1.0 / phi) / pow(phi, 4.0) + 1.0 / pow(phi, 3.0) - 2.0 * N / pow(phi, 3.0);
    } else if (power == 3.0) {
        /* log a = -log(2 pi phi y^3) / 2 - 1 / (2 phi y) */
        *d1 = -1.0 / (2.0 * phi) + 1.0 / (2.0 * phi * phi * y);
        *d2 = 1.0 / (2.0 * phi * phi) - 1.0 / (phi * phi * phi * y);
    } else if (power < 2.0) {
        if (y == 0.0) { *d1 = 0.0; *d2 = 0.0; return 1; }
        /* phi enters t_n as -n log(phi) / (p - 1) */
        double lambda, alpha, tau, mn, vn;
        tw_cp_params(mu, phi, power, &lambda, &alpha, &tau);
        tw_cp_logsum(log(lambda) + alpha * log(y / tau), alpha, &mn, &vn);
        *d1 = -mn / (phi * (power - 1.0));
        *d2 = (mn + vn / (power - 1.0)) / (phi * phi * (power - 1.0));
    } else {
        /* log a = -log b + G(log x), log x = log y - log b, d log x / d phi = k / phi */
        double a = (power - 2.0) / (power - 1.0), g = a / (1.0 - a), k = 1.0 / (power - 2.0);
        double r1, r2;
        tw_stable_logd(log(y) - tw_logb(phi, power), a, &r1, &r2);
        double G1 = -1.0 / (1.0 - a) + g * r1;
        double G2 = g * g * (r2 - r1 * r1 - r1);
        *d1 = (k / phi) * (1.0 + G1);
        *d2 = -(k / (phi * phi)) * (1.0 + G1) + (k / phi) * (k / phi) * G2;
    }
    return 1;
}

/* ------------------------------------------------------------------------
 * .Call() entry points; all vectors have the same length (recycled in R).
 * Invalid parameters give NaN, missing values NA.
 * ------------------------------------------------------------------------ */

#define TW_NA_ANY(a, b, c, d) (ISNA(a) || ISNA(b) || ISNA(c) || ISNA(d))
#define TW_NAN_ANY(a, b, c, d) (ISNAN(a) || ISNAN(b) || ISNAN(c) || ISNAN(d))

SEXP c_dtweediex(SEXP x, SEXP mu, SEXP phi, SEXP power, SEXP give_log)
{
    R_xlen_t n = XLENGTH(x), i;
    int lg = asLogical(give_log);
    double *px = REAL(x), *pm = REAL(mu), *pp = REAL(phi), *pw = REAL(power);
    SEXP ans = PROTECT(allocVector(REALSXP, n));
    double *out = REAL(ans);

    tw_lattice_warn = 0;
    for (i = 0; i < n; i++) {
        if (TW_NAN_ANY(px[i], pm[i], pp[i], pw[i])) {
            out[i] = TW_NA_ANY(px[i], pm[i], pp[i], pw[i]) ? NA_REAL : R_NaN; continue;
        }
        if (!tw_valid(pm[i], pp[i], pw[i])) { out[i] = R_NaN; continue; }
        double ld = tw_logd1(px[i], pm[i], pp[i], pw[i]);
        out[i] = lg ? ld : exp(ld);
    }
    if (tw_lattice_warn) warning("x / phi is not an integer for power = 1; density set to 0");
    UNPROTECT(1);
    return ans;
}

SEXP c_ptweediex(SEXP q, SEXP mu, SEXP phi, SEXP power, SEXP lower_tail, SEXP log_p)
{
    R_xlen_t n = XLENGTH(q), i;
    int lower = asLogical(lower_tail), lg = asLogical(log_p);
    double *px = REAL(q), *pm = REAL(mu), *pp = REAL(phi), *pw = REAL(power);
    SEXP ans = PROTECT(allocVector(REALSXP, n));
    double *out = REAL(ans);

    for (i = 0; i < n; i++) {
        if (TW_NAN_ANY(px[i], pm[i], pp[i], pw[i])) {
            out[i] = TW_NA_ANY(px[i], pm[i], pp[i], pw[i]) ? NA_REAL : R_NaN; continue;
        }
        if (!tw_valid(pm[i], pp[i], pw[i])) { out[i] = R_NaN; continue; }
        double v = tw_cdf1(px[i], pm[i], pp[i], pw[i], lower);
        out[i] = lg ? log(v) : v;
    }
    UNPROTECT(1);
    return ans;
}

SEXP c_qtweediex(SEXP p, SEXP mu, SEXP phi, SEXP power, SEXP lower_tail, SEXP log_p)
{
    R_xlen_t n = XLENGTH(p), i;
    int lower = asLogical(lower_tail), lg = asLogical(log_p);
    double *px = REAL(p), *pm = REAL(mu), *pp = REAL(phi), *pw = REAL(power);
    SEXP ans = PROTECT(allocVector(REALSXP, n));
    double *out = REAL(ans);

    for (i = 0; i < n; i++) {
        if (TW_NAN_ANY(px[i], pm[i], pp[i], pw[i])) {
            out[i] = TW_NA_ANY(px[i], pm[i], pp[i], pw[i]) ? NA_REAL : R_NaN; continue;
        }
        if (!tw_valid(pm[i], pp[i], pw[i])) { out[i] = R_NaN; continue; }
        double pr = lg ? exp(px[i]) : px[i];
        if (!lower) pr = 1.0 - pr;
        out[i] = tw_q1(pr, pm[i], pp[i], pw[i]);
    }
    UNPROTECT(1);
    return ans;
}

SEXP c_rtweediex(SEXP mu, SEXP phi, SEXP power)
{
    R_xlen_t n = XLENGTH(mu), i;
    double *pm = REAL(mu), *pp = REAL(phi), *pw = REAL(power);
    SEXP ans = PROTECT(allocVector(REALSXP, n));
    double *out = REAL(ans);

    GetRNGstate();
    for (i = 0; i < n; i++) {
        if (ISNAN(pm[i]) || ISNAN(pp[i]) || ISNAN(pw[i])) {
            out[i] = (ISNA(pm[i]) || ISNA(pp[i]) || ISNA(pw[i])) ? NA_REAL : R_NaN; continue;
        }
        out[i] = tw_valid(pm[i], pp[i], pw[i]) ? tw_r1(pm[i], pp[i], pw[i]) : R_NaN;
    }
    PutRNGstate();
    UNPROTECT(1);
    return ans;
}
