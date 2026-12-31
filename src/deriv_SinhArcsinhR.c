#ifdef _OPENMP // needs to precede R.h
#include <omp.h>
#endif

#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <math.h>
#include <stdbool.h>
#include <string.h>
#include "deriv.h"

/* Bitwise Flags for Required Parameters
 *
 * SinhArcsinhR (gamlss.dist::SHASHo) and SinhArcsinhR2 (gamlss.dist::SHASHo2)
 * have four parameters (mu, sigma, nu, tau), i.e., four scores and ten unique
 * elements of the (symmetric) hessian. The same flags are used for the
 * requested outputs and (internally) for the derivatives in the SHASHo
 * parametrization the kernel works with.
 */
typedef enum {
    PARAM_NONE  = 0,

    // First derivative/main parameters (used for score)
    PARAM_MU    = 1U << 0,
    PARAM_SIGMA = 1U << 1,
    PARAM_NU    = 1U << 2,
    PARAM_TAU   = 1U << 3,

    // Second derivatives/cross-derivatives (used for hessian)
    PARAM_MU_MU       = 1U << 4,
    PARAM_MU_SIGMA    = 1U << 5,
    PARAM_MU_NU       = 1U << 6,
    PARAM_MU_TAU      = 1U << 7,
    PARAM_SIGMA_SIGMA = 1U << 8,
    PARAM_SIGMA_NU    = 1U << 9,
    PARAM_SIGMA_TAU   = 1U << 10,
    PARAM_NU_NU       = 1U << 11,
    PARAM_NU_TAU      = 1U << 12,
    PARAM_TAU_TAU     = 1U << 13,
} ParameterFlags;

/* Setting Required Parameter Flags
 *
 * @param x a named list where the names define which score or hessian
 *        is required.
 * @param hessian set false for score, and true for hessian.
 *
 * Returns an enum object used to check which derivatives are needed.
 * The names of the hessian elements are the ones created by
 * get_deriv_names() (diagonal: parameter name; else upper triangle).
 */
static inline ParameterFlags get_flags(SEXP x, bool hessian) {
    ParameterFlags req = PARAM_NONE;

    // Score
    if (!hessian) {
        if (getListElementSEXP(x, "mu")    != R_NilValue) req |= PARAM_MU;
        if (getListElementSEXP(x, "sigma") != R_NilValue) req |= PARAM_SIGMA;
        if (getListElementSEXP(x, "nu")    != R_NilValue) req |= PARAM_NU;
        if (getListElementSEXP(x, "tau")   != R_NilValue) req |= PARAM_TAU;
    // Hessian
    } else {
        if (getListElementSEXP(x, "mu")        != R_NilValue) req |= PARAM_MU_MU;
        if (getListElementSEXP(x, "mu:sigma")  != R_NilValue) req |= PARAM_MU_SIGMA;
        if (getListElementSEXP(x, "mu:nu")     != R_NilValue) req |= PARAM_MU_NU;
        if (getListElementSEXP(x, "mu:tau")    != R_NilValue) req |= PARAM_MU_TAU;
        if (getListElementSEXP(x, "sigma")     != R_NilValue) req |= PARAM_SIGMA_SIGMA;
        if (getListElementSEXP(x, "sigma:nu")  != R_NilValue) req |= PARAM_SIGMA_NU;
        if (getListElementSEXP(x, "sigma:tau") != R_NilValue) req |= PARAM_SIGMA_TAU;
        if (getListElementSEXP(x, "nu")        != R_NilValue) req |= PARAM_NU_NU;
        if (getListElementSEXP(x, "nu:tau")    != R_NilValue) req |= PARAM_NU_TAU;
        if (getListElementSEXP(x, "tau")       != R_NilValue) req |= PARAM_TAU_TAU;
    }

    return req;
}

/* Derivatives of the log-density in the SHASHo parametrization
 *
 * With scale S, z = (x - mu) / S, w = asinh(z), q = cosh(w) = sqrt(1 + z^2),
 * and a = tau w - nu the log-density is
 *
 *   l = -log(S) + log(tau) - log(2 pi) / 2 - log(q) + A(a),
 *   A(a) = log(cosh(a)) - sinh(a)^2 / 2,
 *
 * with A'(a) = g = tanh(a) - sinh(a) cosh(a) and A''(a) = g' = 1/cosh(a)^2 - cosh(2a).
 * Everything is written in terms of v = tanh(w) = z/q, u = 1/q^2, and 1/q so
 * that no term overflows for large |z|:
 *
 *   l_z  = (tau g - v) / q,                    z l_z  = v (tau g - v),
 *   l_zz = u B,  B = v^2 - u + tau^2 g' - tau g v,  z l_zz = v B / q,  z^2 l_zz = v^2 B.
 *
 * Only the elements flagged in 'req_s' (scores) and 'req_h' (hessian) are
 * written to 'ds' and 'dh' (order as in ParameterFlags). If 'o2' is true,
 * ds[3] is the tau score in the SHASHo2 parametrization (S = sigma tau),
 * l_tau + sigma l_S = g (w - v) + v^2 / tau, where the 1/tau terms cancel
 * analytically (no cancellation near z = 0).
 */
static inline void shasho_point(double q, double v, double w, double a, double S, double tau,
                                ParameterFlags req_s, ParameterFlags req_h, bool o2,
                                double *ds, double *dh) {

    double g = tanh(a) - 0.5 * sinh(2. * a);
    double iq = 1. / q;

    // Scores
    if (req_s & PARAM_MU)    ds[0] = -(tau * g - v) * iq / S;
    if (req_s & PARAM_SIGMA) ds[1] = -(1. + v * (tau * g - v)) / S;
    if (req_s & PARAM_NU)    ds[2] = -g;
    if (req_s & PARAM_TAU)   ds[3] = o2 ? g * (w - v) + v * v / tau : 1. / tau + g * w;

    if (req_h == PARAM_NONE) return;

    double ca = cosh(a);
    double gp = 1. / (ca * ca) - cosh(2. * a);
    double S2 = S * S;

    // Second derivative in z (required for the mu/sigma block only)
    double B = 0.;
    if (req_h & (PARAM_MU_MU | PARAM_MU_SIGMA | PARAM_SIGMA_SIGMA)) {
        B = v * v - iq * iq + tau * tau * gp - tau * g * v;
    }

    // d/dtau of l_z times q
    double G = 0.;
    if (req_h & (PARAM_MU_TAU | PARAM_SIGMA_TAU)) {
        G = g + tau * w * gp;
    }

    if (req_h & PARAM_MU_MU)       dh[0] = iq * iq * B / S2;
    if (req_h & PARAM_MU_SIGMA)    dh[1] = ((tau * g - v) + v * B) * iq / S2;
    if (req_h & PARAM_MU_NU)       dh[2] = tau * gp * iq / S;
    if (req_h & PARAM_MU_TAU)      dh[3] = -G * iq / S;
    if (req_h & PARAM_SIGMA_SIGMA) dh[4] = (1. + 2. * v * (tau * g - v) + v * v * B) / S2;
    if (req_h & PARAM_SIGMA_NU)    dh[5] = v * tau * gp / S;
    if (req_h & PARAM_SIGMA_TAU)   dh[6] = -v * G / S;
    if (req_h & PARAM_NU_NU)       dh[7] = gp;
    if (req_h & PARAM_NU_TAU)      dh[8] = -gp * w;
    if (req_h & PARAM_TAU_TAU)     dh[9] = -1. / (tau * tau) + gp * w * w;
}

/* Score and (observed or expected) Hessian, SinhArcsinhR and SinhArcsinhR2
 *
 * The kernel works in the SHASHo parametrization (S = sigma for
 * SinhArcsinhR). For SinhArcsinhR2 (SHASHo2) S = sigma tau, and the
 * derivatives are transformed with the chain rule
 *
 *   l_sigma = tau l_S,  l_tau = l_tau^o + sigma l_S (computed directly, see shasho_point),
 *   H_sigma,sigma = tau^2 l_SS,  H_sigma,tau = l_S + tau (l_S,tau + sigma l_SS),
 *   H_tau,tau = l_tau,tau + 2 sigma l_S,tau + sigma^2 l_SS,
 *   H_mu,sigma = tau l_mu,S,  H_mu,tau = l_mu,tau + sigma l_mu,S,
 *   H_sigma,nu = tau l_S,nu,  H_nu,tau = l_nu,tau + sigma l_S,nu.
 *
 * Expected Hessian: with Z ~ N(0, 1) and a = asinh(Z), X = mu + S sinh((a + nu)/tau)
 * and a = tau asinh((X - mu)/S) - nu, i.e. E[H] is the integral of H(a) phi(sinh(a)) cosh(a)
 * over a, independent of x. Computed by the trapezoid rule on [-SHASH_AMAX, SHASH_AMAX]
 * with step min(SHASH_H0, SHASH_H1 * tau). The integrand is analytic in a strip around
 * the real axis whose half-width is limited by the poles of 1/cosh(w) at distance
 * tau pi / 2 (small tau) and by the growth of phi(sinh(a)) (large tau); the error
 * decays like exp(-2 pi d / h). With these constants the error is at the level of
 * rounding (< 1e-14 relative) for tau in [0.05, 5] and |nu| <= 5; a range of 3.5
 * (|Z| <= 16.5) is needed for small tau (heavy tails). The score terms in
 * H_sigma,tau have expectation zero and are dropped.
 */
#define SHASH_AMAX 3.5
#define SHASH_H0   0.1
#define SHASH_H1   0.2

static void shash_kernel(SEXP x_sexp, SEXP params_sexp, SEXP score_sexp, SEXP hessian_sexp,
                         SEXP expected_sexp, SEXP ncores, bool o2) {

    #if _OPENMP
    int nthreads = asInteger(ncores); // Number of threads
    #endif

    // Validate vector lengths, returns maximum length
    int N = validate_lengths(x_sexp, params_sexp);

    // Requested outputs
    ParameterFlags req_scores  = get_flags(score_sexp, false);
    ParameterFlags req_hessian = get_flags(hessian_sexp, true);
    bool expected = LOGICAL(expected_sexp)[0];

    // Internal (SHASHo) derivatives required for the requested outputs.
    // For SinhArcsinhR these are identical; for SinhArcsinhR2 (S = sigma tau)
    // see the chain rule above.
    ParameterFlags int_scores  = req_scores;
    ParameterFlags int_hessian = req_hessian;
    if (o2) {
        if (req_hessian & PARAM_MU_TAU)    int_hessian |= PARAM_MU_SIGMA;
        if (req_hessian & PARAM_NU_TAU)    int_hessian |= PARAM_SIGMA_NU;
        if (req_hessian & PARAM_SIGMA_TAU) int_hessian |= PARAM_SIGMA_SIGMA;
        if (req_hessian & PARAM_TAU_TAU)   int_hessian |= PARAM_SIGMA_TAU | PARAM_SIGMA_SIGMA;
    }
    // l_S required at the observation for H_sigma,tau (observed hessian only)
    ParameterFlags int_scores_h = PARAM_NONE;
    if (o2 && !expected && (req_hessian & PARAM_SIGMA_TAU)) int_scores_h = PARAM_SIGMA;

    // Setup Input Parameters (pointers + strides) for all parameters of the distribution.
    InputVector x_vec     = make_input_var(x_sexp, NULL, N);
    InputVector mu_vec    = make_input_var(params_sexp, "mu",    N);
    InputVector sigma_vec = make_input_var(params_sexp, "sigma", N);
    InputVector nu_vec    = make_input_var(params_sexp, "nu",    N);
    InputVector tau_vec   = make_input_var(params_sexp, "tau",   N);

    // Output pointers (NULL if not requested)
    double* s_out[4] = {NULL, NULL, NULL, NULL};
    if (req_scores & PARAM_MU)    s_out[0] = getListElement(score_sexp, "mu");
    if (req_scores & PARAM_SIGMA) s_out[1] = getListElement(score_sexp, "sigma");
    if (req_scores & PARAM_NU)    s_out[2] = getListElement(score_sexp, "nu");
    if (req_scores & PARAM_TAU)   s_out[3] = getListElement(score_sexp, "tau");

    double* h_out[10] = {NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL};
    if (req_hessian & PARAM_MU_MU)       h_out[0] = getListElement(hessian_sexp, "mu");
    if (req_hessian & PARAM_MU_SIGMA)    h_out[1] = getListElement(hessian_sexp, "mu:sigma");
    if (req_hessian & PARAM_MU_NU)       h_out[2] = getListElement(hessian_sexp, "mu:nu");
    if (req_hessian & PARAM_MU_TAU)      h_out[3] = getListElement(hessian_sexp, "mu:tau");
    if (req_hessian & PARAM_SIGMA_SIGMA) h_out[4] = getListElement(hessian_sexp, "sigma");
    if (req_hessian & PARAM_SIGMA_NU)    h_out[5] = getListElement(hessian_sexp, "sigma:nu");
    if (req_hessian & PARAM_SIGMA_TAU)   h_out[6] = getListElement(hessian_sexp, "sigma:tau");
    if (req_hessian & PARAM_NU_NU)       h_out[7] = getListElement(hessian_sexp, "nu");
    if (req_hessian & PARAM_NU_TAU)      h_out[8] = getListElement(hessian_sexp, "nu:tau");
    if (req_hessian & PARAM_TAU_TAU)     h_out[9] = getListElement(hessian_sexp, "tau");

    // Main loop
    #if _OPENMP
    #pragma omp parallel for num_threads(nthreads) if (N > 20000)
    #endif
    for (int i = 0; i < N; i++) {
        double x     = get_val(&x_vec, i);
        double mu    = get_val(&mu_vec, i);
        double sigma = get_val(&sigma_vec, i);
        double nu    = get_val(&nu_vec, i);
        double tau   = get_val(&tau_vec, i);

        // Missing parameters or parameters outside the parameter space: NaN
        bool bad_par = !R_FINITE(mu) || !R_FINITE(nu) || ISNAN(sigma) || ISNAN(tau) ||
                       !(sigma > 0) || !(tau > 0) || !R_FINITE(sigma) || !R_FINITE(tau);
        // Non-finite x: NaN for scores and observed hessian
        bool bad_x = bad_par || !R_FINITE(x);

        double S = o2 ? sigma * tau : sigma;

        // Internal (SHASHo) derivatives
        double ds[4]  = {0., 0., 0., 0.};
        double dh[10] = {0., 0., 0., 0., 0., 0., 0., 0., 0., 0.};

        // ----------------------------------------------------------
        // Scores (and observed hessian) at x
        // ----------------------------------------------------------
        if (!bad_x && ((int_scores | int_scores_h) || (!expected && int_hessian))) {
            double z = (x - mu) / S;
            double w = asinh(z);
            double q = hypot(1., z);
            double v = z / q;
            double a = tau * w - nu;
            shasho_point(q, v, w, a, S, tau, int_scores | int_scores_h,
                         expected ? PARAM_NONE : int_hessian, o2, ds, dh);
        }

        // Scores
        if (req_scores) {
            if (bad_x) {
                for (int k = 0; k < 4; k++) if (s_out[k]) s_out[k][i] = R_NaN;
            } else {
                if (req_scores & PARAM_MU)    s_out[0][i] = ds[0];
                if (req_scores & PARAM_SIGMA) s_out[1][i] = o2 ? tau * ds[1] : ds[1];
                if (req_scores & PARAM_NU)    s_out[2][i] = ds[2];
                if (req_scores & PARAM_TAU)   s_out[3][i] = ds[3];
            }
        }

        // Nothing else to do if no hessian is requested
        if (req_hessian == PARAM_NONE) continue;

        if (expected ? bad_par : bad_x) {
            for (int k = 0; k < 10; k++) if (h_out[k]) h_out[k][i] = R_NaN;
            continue;
        }

        // ----------------------------------------------------------
        // Expected hessian: trapezoid rule over a = asinh(Z)
        // ----------------------------------------------------------
        double lS = 0.; // l_S at x for H_sigma,tau (zero in expectation)
        if (expected) {
            double h  = SHASH_H1 * tau < SHASH_H0 ? SHASH_H1 * tau : SHASH_H0;
            int    K  = (int)ceil(SHASH_AMAX / h);
            double dk[10];
            double dummy[4];
            for (int k = 0; k < 10; k++) dh[k] = 0.;
            for (int j = -K; j <= K; j++) {
                double a  = j * h;
                double Z  = sinh(a);
                double wt = h * dnorm(Z, 0., 1., 0) * cosh(a);
                double w  = (a + nu) / tau;
                double q  = cosh(w);
                double v  = tanh(w);
                shasho_point(q, v, w, a, S, tau, PARAM_NONE, int_hessian, o2, dummy, dk);
                if (int_hessian & PARAM_MU_MU)       dh[0] += wt * dk[0];
                if (int_hessian & PARAM_MU_SIGMA)    dh[1] += wt * dk[1];
                if (int_hessian & PARAM_MU_NU)       dh[2] += wt * dk[2];
                if (int_hessian & PARAM_MU_TAU)      dh[3] += wt * dk[3];
                if (int_hessian & PARAM_SIGMA_SIGMA) dh[4] += wt * dk[4];
                if (int_hessian & PARAM_SIGMA_NU)    dh[5] += wt * dk[5];
                if (int_hessian & PARAM_SIGMA_TAU)   dh[6] += wt * dk[6];
                if (int_hessian & PARAM_NU_NU)       dh[7] += wt * dk[7];
                if (int_hessian & PARAM_NU_TAU)      dh[8] += wt * dk[8];
                if (int_hessian & PARAM_TAU_TAU)     dh[9] += wt * dk[9];
            }
        } else {
            lS = ds[1];
        }

        // ----------------------------------------------------------
        // Hessian output (chain rule for SinhArcsinhR2)
        // ----------------------------------------------------------
        if (!o2) {
            for (int k = 0; k < 10; k++) if (h_out[k]) h_out[k][i] = dh[k];
        } else {
            if (req_hessian & PARAM_MU_MU)       h_out[0][i] = dh[0];
            if (req_hessian & PARAM_MU_SIGMA)    h_out[1][i] = tau * dh[1];
            if (req_hessian & PARAM_MU_NU)       h_out[2][i] = dh[2];
            if (req_hessian & PARAM_MU_TAU)      h_out[3][i] = dh[3] + sigma * dh[1];
            if (req_hessian & PARAM_SIGMA_SIGMA) h_out[4][i] = tau * tau * dh[4];
            if (req_hessian & PARAM_SIGMA_NU)    h_out[5][i] = tau * dh[5];
            if (req_hessian & PARAM_SIGMA_TAU)   h_out[6][i] = lS + tau * (dh[6] + sigma * dh[4]);
            if (req_hessian & PARAM_NU_NU)       h_out[7][i] = dh[7];
            if (req_hessian & PARAM_NU_TAU)      h_out[8][i] = dh[8] + sigma * dh[5];
            if (req_hessian & PARAM_TAU_TAU)     h_out[9][i] = dh[9] + 2. * sigma * dh[6] + sigma * sigma * dh[4];
        }
    }
}

/* .Call entry points (found by deriv2.distribution() via the class name) */
SEXP c_deriv_SinhArcsinhR(SEXP x_sexp, SEXP params_sexp, SEXP score_sexp, SEXP hessian_sexp, SEXP expected_sexp, SEXP ncores) {
    shash_kernel(x_sexp, params_sexp, score_sexp, hessian_sexp, expected_sexp, ncores, false);
    return R_NilValue;
}

SEXP c_deriv_SinhArcsinhR2(SEXP x_sexp, SEXP params_sexp, SEXP score_sexp, SEXP hessian_sexp, SEXP expected_sexp, SEXP ncores) {
    shash_kernel(x_sexp, params_sexp, score_sexp, hessian_sexp, expected_sexp, ncores, true);
    return R_NilValue;
}
