#ifdef _OPENMP // needs to precede R.h
#include <omp.h>
#endif

#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <math.h>

/* Density, distribution, and quantile function of the sinh-arcsinh
 * distribution of Jones and Pewsey (2009) in the SHASHo parametrization
 * (SinhArcsinhR; SinhArcsinhR2 calls these with sigma * tau):
 *
 *   z = (x - mu) / sigma,  a = tau asinh(z) - nu,
 *   f(x) = tau cosh(a) / (sigma sqrt(1 + z^2)) phi(sinh(a)),
 *   F(x) = Phi(sinh(a)),
 *   Q(p) = mu + sigma sinh((asinh(Phi^-1(p)) + nu) / tau).
 *
 * All inputs are double vectors recycled as in base R (the result has the
 * maximum length, or length 0 if any input has length 0). NaN/NA inputs
 * propagate; invalid parameters (sigma or tau not in (0, Inf)) and
 * probabilities outside [0, 1] give NaN and a single warning
 * "NaNs produced", as in base R. 'ncores' is the number of OpenMP threads.
 */

/* Result length as in base R: maximum length, 0 if any length is 0 */
static R_xlen_t shr_length(SEXP a, SEXP b, SEXP c, SEXP d, SEXP e) {
    R_xlen_t len[5] = {XLENGTH(a), XLENGTH(b), XLENGTH(c), XLENGTH(d), XLENGTH(e)};
    R_xlen_t n = 0;
    for (int k = 0; k < 5; k++) {
        if (len[k] == 0) return 0;
        if (len[k] > n) n = len[k];
    }
    return n;
}

/* Parameters valid (non-NaN parameters that are out of range return 0) */
static inline int shr_valid(double sigma, double tau) {
    return sigma > 0. && tau > 0. && R_FINITE(sigma) && R_FINITE(tau);
}

static inline int shr_isnan4(double mu, double sigma, double nu, double tau) {
    return ISNAN(mu) || ISNAN(sigma) || ISNAN(nu) || ISNAN(tau);
}

#define SHR_SETUP(X)                                                            \
    R_xlen_t n = shr_length(X, mu, sigma, nu, tau);                             \
    SEXP rval = PROTECT(Rf_allocVector(REALSXP, n));                            \
    double *r = REAL(rval);                                                     \
    const double *xp = REAL(X), *mup = REAL(mu), *sp = REAL(sigma),             \
                 *nup = REAL(nu), *tp = REAL(tau);                              \
    const R_xlen_t lx = XLENGTH(X), lmu = XLENGTH(mu), ls = XLENGTH(sigma),     \
                   lnu = XLENGTH(nu), lt = XLENGTH(tau);                        \
    int nthreads = Rf_asInteger(ncores);                                        \
    if (nthreads == NA_INTEGER || nthreads < 1) nthreads = 1;                   \
    R_xlen_t nbad = 0;

#define SHR_FINISH                                                              \
    if (nbad > 0) Rf_warning("NaNs produced");                                  \
    UNPROTECT(1);                                                               \
    return rval;


SEXP c_dsinharcsinhr(SEXP x, SEXP mu, SEXP sigma, SEXP nu, SEXP tau, SEXP ret_log, SEXP ncores) {
    const int give_log = Rf_asLogical(ret_log);
    SHR_SETUP(x)
    (void) nthreads;

    #ifdef _OPENMP
    #pragma omp parallel for num_threads(nthreads) reduction(+:nbad)
    #endif
    for (R_xlen_t i = 0; i < n; i++) {
        double xi = xp[i % lx], m = mup[i % lmu], s = sp[i % ls], v = nup[i % lnu], t = tp[i % lt];
        double ld;
        if (ISNAN(xi) || shr_isnan4(m, s, v, t)) {
            ld = xi + m + s + v + t; // NA or NaN
        } else if (!shr_valid(s, t)) {
            ld = R_NaN; nbad++;
        } else if (!R_FINITE(xi) || !R_FINITE(m)) {
            // infinite x: density 0; infinite mu (finite x): also 0
            ld = (R_FINITE(xi) || R_FINITE(m)) ? R_NegInf : R_NaN;
            if (ISNAN(ld)) nbad++;
        } else {
            double z  = (xi - m) / s;
            double az = fabs(z);
            // log(sqrt(1 + z^2)) and log(cosh(a)) without overflow
            double lq = (az < 1e150) ? 0.5 * log1p(z * z) : log(az);
            double a  = t * asinh(z) - v;
            double aa = fabs(a);
            double sa = sinh(a);
            ld = log(t) - log(s) - M_LN_SQRT_2PI - lq + aa + log1p(exp(-2. * aa)) - M_LN2 - 0.5 * sa * sa;
        }
        r[i] = give_log ? ld : exp(ld);
    }
    SHR_FINISH
}


SEXP c_psinharcsinhr(SEXP q, SEXP mu, SEXP sigma, SEXP nu, SEXP tau, SEXP lower_tail, SEXP log_p, SEXP ncores) {
    const int lower = Rf_asLogical(lower_tail), logp = Rf_asLogical(log_p);
    SHR_SETUP(q)
    (void) nthreads;

    #ifdef _OPENMP
    #pragma omp parallel for num_threads(nthreads) reduction(+:nbad)
    #endif
    for (R_xlen_t i = 0; i < n; i++) {
        double qi = xp[i % lx], m = mup[i % lmu], s = sp[i % ls], v = nup[i % lnu], t = tp[i % lt];
        if (ISNAN(qi) || shr_isnan4(m, s, v, t)) {
            r[i] = qi + m + s + v + t;
        } else if (!shr_valid(s, t) || (!R_FINITE(qi) && !R_FINITE(m) && (qi > 0) == (m > 0))) {
            r[i] = R_NaN; nbad++;
        } else {
            // sinh(a) is +-Inf for infinite z, and pnorm handles that
            double z = (qi - m) / s;
            r[i] = Rf_pnorm5(sinh(t * asinh(z) - v), 0., 1., lower, logp);
        }
    }
    SHR_FINISH
}


SEXP c_qsinharcsinhr(SEXP p, SEXP mu, SEXP sigma, SEXP nu, SEXP tau, SEXP lower_tail, SEXP log_p, SEXP ncores) {
    const int lower = Rf_asLogical(lower_tail), logp = Rf_asLogical(log_p);
    SHR_SETUP(p)
    (void) nthreads;

    #ifdef _OPENMP
    #pragma omp parallel for num_threads(nthreads) reduction(+:nbad)
    #endif
    for (R_xlen_t i = 0; i < n; i++) {
        double pr = xp[i % lx], m = mup[i % lmu], s = sp[i % ls], v = nup[i % lnu], t = tp[i % lt];
        if (ISNAN(pr) || shr_isnan4(m, s, v, t)) {
            r[i] = pr + m + s + v + t;
        } else if (!shr_valid(s, t) || (logp ? pr > 0. : (pr < 0. || pr > 1.))) {
            r[i] = R_NaN; nbad++;
        } else {
            double zq = Rf_qnorm5(pr, 0., 1., lower, logp);
            r[i] = m + s * sinh((asinh(zq) + v) / t);
        }
    }
    SHR_FINISH
}
