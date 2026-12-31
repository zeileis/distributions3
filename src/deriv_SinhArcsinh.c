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
 * SinhArcsinh (gamlss.dist::SHASH parametrization) has four parameters
 * (mu, sigma, nu, tau), i.e., four scores and ten unique elements of
 * the (symmetric) hessian.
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

/* Score and (observed) Hessian of the SinhArcsinh distribution at one point
 *
 * With z = (x - mu) / sigma, w = asinh(z), and s = sqrt(1 + z^2) the
 * log-density is
 *
 *   l = -log(sigma) - log(2 pi) / 2 + L(z),
 *   L(z) = -log(1 + z^2) / 2 + A(w),   A(w) = log(c) - r^2 / 2,
 *
 * with r = (e^(tau w) - e^(-nu w)) / 2 and its w-derivatives c = r',
 * h = c', k = h'. Derivatives with respect to mu and sigma follow from
 * L'(z) and L''(z) (chain rule via z), derivatives with respect to nu
 * and tau from the explicit nu-/tau-derivatives of r and c (at fixed w).
 *
 * L'(z), L''(z) are written in terms of u = 1/s = 1/cosh(w) and v = z/s = tanh(w)
 * so that nothing overflows for large |z| (z/s^2 = v u, 1/s^2 = u^2, z^2/s^2 = v^2):
 *
 *   L'  = u (A' - v),               z L'  = v (A' - v),
 *   L'' = u^2 B,  B = v^2 - u^2 + A'' - A' v,   z L'' = v u B,   z^2 L'' = v^2 B.
 *
 * Inputs: w, u, v, et = e^(tau w), en = e^(-nu w), and the parameters.
 * Only the elements flagged in 'req_scores' and 'req_hessian' are written
 * to 'ds' (mu, sigma, nu, tau) and 'dh' (order as in ParameterFlags).
 */
static inline void shash_point(double w, double u, double v, double et, double en,
                               double sigma, double nu, double tau,
                               ParameterFlags req_scores, ParameterFlags req_hessian,
                               double *ds, double *dh) {

    // r and its first w-derivative c = r_w
    double r = 0.5 * (et - en);
    double c = 0.5 * (tau * et + nu * en);

    // --------------------------------------------------------------
    // Quantities only required for some scores and hessian elements.
    // Each block is only evaluated if one of the requested scores or
    // hessian elements depends on it.
    // --------------------------------------------------------------
    double h = 0., A1 = 0., L1 = 0., zL1 = 0.;
    double r_n = 0., c_n = 0., r_t = 0., c_t = 0.;

    // Anything involving mu or sigma: h = c_w
    if ((req_scores  & (PARAM_MU | PARAM_SIGMA)) ||
        (req_hessian & (PARAM_MU_MU | PARAM_MU_SIGMA | PARAM_MU_NU | PARAM_MU_TAU |
                        PARAM_SIGMA_SIGMA | PARAM_SIGMA_NU | PARAM_SIGMA_TAU))) {
        h = 0.5 * (tau * tau * et - nu * nu * en);
    }

    // A'(w) = h / c - r c; required for L'(z) and L''(z)
    if ((req_scores  & (PARAM_MU | PARAM_SIGMA)) ||
        (req_hessian & (PARAM_MU_MU | PARAM_MU_SIGMA | PARAM_SIGMA_SIGMA))) {
        A1 = h / c - r * c;
    }

    // L'(z) and z L'(z)
    if ((req_scores  & (PARAM_MU | PARAM_SIGMA)) ||
        (req_hessian & (PARAM_MU_SIGMA | PARAM_SIGMA_SIGMA))) {
        L1  = u * (A1 - v);
        zL1 = v * (A1 - v);
    }

    // Derivatives of r and c with respect to nu (at fixed w)
    if ((req_scores  & PARAM_NU) ||
        (req_hessian & (PARAM_MU_NU | PARAM_SIGMA_NU | PARAM_NU_NU | PARAM_NU_TAU))) {
        r_n = 0.5 * w * en;
        c_n = 0.5 * (1. - nu * w) * en;
    }

    // Derivatives of r and c with respect to tau (at fixed w)
    if ((req_scores  & PARAM_TAU) ||
        (req_hessian & (PARAM_MU_TAU | PARAM_SIGMA_TAU | PARAM_TAU_TAU | PARAM_NU_TAU))) {
        r_t = 0.5 * w * et;
        c_t = 0.5 * (1. + tau * w) * et;
    }

    // --------------------------------------------------------------
    // Scores
    // --------------------------------------------------------------
    if (req_scores & PARAM_MU)    ds[0] = -L1 / sigma;
    if (req_scores & PARAM_SIGMA) ds[1] = -(1. + zL1) / sigma;
    if (req_scores & PARAM_NU)    ds[2] = c_n / c - r * r_n;
    if (req_scores & PARAM_TAU)   ds[3] = c_t / c - r * r_t;

    // Nothing else to do if no hessian is requested
    if (req_hessian == PARAM_NONE) return;

    // --------------------------------------------------------------
    // Hessian
    // --------------------------------------------------------------
    double B = 0., A_nw = 0., A_tw = 0.;

    // B = L''(z) / u^2, via A''(w) with h_w = k
    if (req_hessian & (PARAM_MU_MU | PARAM_MU_SIGMA | PARAM_SIGMA_SIGMA)) {
        double k  = 0.5 * (tau * tau * tau * et + nu * nu * nu * en);
        double A2 = k / c - (h / c) * (h / c) - c * c - r * h;
        B = v * v - u * u + A2 - A1 * v;
    }

    // d/dw of dA/dnu (using r_nw = c_n)
    if (req_hessian & (PARAM_MU_NU | PARAM_SIGMA_NU)) {
        double c_nw = 0.5 * nu * (nu * w - 2.) * en;
        A_nw = c_nw / c - c_n * h / (c * c) - c * r_n - r * c_n;
    }

    // d/dw of dA/dtau (using r_tw = c_t)
    if (req_hessian & (PARAM_MU_TAU | PARAM_SIGMA_TAU)) {
        double c_tw = 0.5 * tau * (2. + tau * w) * et;
        A_tw = c_tw / c - c_t * h / (c * c) - c * r_t - r * c_t;
    }

    double s2inv = 1. / (sigma * sigma);
    if (req_hessian & PARAM_MU_MU)       dh[0] = u * u * B * s2inv;
    if (req_hessian & PARAM_MU_SIGMA)    dh[1] = (L1 + v * u * B) * s2inv;
    if (req_hessian & PARAM_MU_NU)       dh[2] = -A_nw * u / sigma;
    if (req_hessian & PARAM_MU_TAU)      dh[3] = -A_tw * u / sigma;
    if (req_hessian & PARAM_SIGMA_SIGMA) dh[4] = (1. + 2. * zL1 + v * v * B) * s2inv;
    if (req_hessian & PARAM_SIGMA_NU)    dh[5] = -v * A_nw / sigma;
    if (req_hessian & PARAM_SIGMA_TAU)   dh[6] = -v * A_tw / sigma;
    if (req_hessian & PARAM_NU_TAU)      dh[8] = -c_n * c_t / (c * c) - r_n * r_t;

    // Second derivatives of r and c with respect to nu
    if (req_hessian & PARAM_NU_NU) {
        double r_nn = -0.5 * w * w * en;
        double c_nn =  0.5 * w * (nu * w - 2.) * en;
        dh[7] = c_nn / c - (c_n / c) * (c_n / c) - r_n * r_n - r * r_nn;
    }

    // Second derivatives of r and c with respect to tau
    if (req_hessian & PARAM_TAU_TAU) {
        double r_tt = 0.5 * w * w * et;
        double c_tt = 0.5 * w * (2. + tau * w) * et;
        dh[9] = c_tt / c - (c_t / c) * (c_t / c) - r_t * r_t - r * r_tt;
    }
}

/* Score and (observed or expected) Hessian of the SinhArcsinh distribution
 *
 * Expected Hessian: R = r(w) = (e^(tau w) - e^(-nu w)) / 2 is standard normal
 * and increasing in w (dr/dw = c > 0), so E[H] is the integral of
 * H(w) phi(r(w)) c(w) over w, independent of x and mu (H depends on x
 * only through w; sigma enters as a factor). It is computed by the
 * trapezoid rule on the grid w_j = j h, from r(w) = -SHASH_RMAX to
 * r(w) = SHASH_RMAX (|w| <= log(2 SHASH_RMAX + 1) / nu or / tau).
 * The integrand is analytic in a strip around the real axis; its half-width
 * d is limited by the poles of 1/(1 + z^2) at w = +-i pi / 2 and by the
 * growth of phi(r(w)), which loses its decay at Im(w) = pi / (4 max(nu, tau)).
 * The error decays like exp(-2 pi d / h); with h = d / SHASH_KAPPA it is
 * below 1.1e-14 (relative to sqrt(|E_ii E_jj|)) for nu, tau in [0.02, 100]
 * (checked against a reference with h = d / 16 and range 30). The number of
 * nodes is about 26 (1 + max(nu, tau) / min(nu, tau)), i.e. 53 for nu = tau,
 * growing with the ratio; more than SHASH_MAXNODES nodes give NaN with a warning.
 */
#define SHASH_RMAX     8.5
#define SHASH_KAPPA    7.0
#define SHASH_MAXNODES 1e6

SEXP c_deriv_SinhArcsinh(SEXP x_sexp, SEXP params_sexp, SEXP score_sexp, SEXP hessian_sexp, SEXP expected_sexp, SEXP ncores) {

    #if _OPENMP
    int nthreads = asInteger(ncores); // Number of threads
    #endif

    // Validate vector lengths, returns maximum length
    int N = validate_lengths(x_sexp, params_sexp);

    // Setting up flags for score and hessian; used for fast bitwise operations
    // to see what needs to be calculated.
    ParameterFlags req_scores  = get_flags(score_sexp, false);
    ParameterFlags req_hessian = get_flags(hessian_sexp, true);
    bool expected = LOGICAL(expected_sexp)[0];

    // Setup Input Parameters (pointers + strides) for all parameters of the distribution.
    InputVector x_vec     = make_input_var(x_sexp, NULL, N);
    InputVector mu_vec    = make_input_var(params_sexp, "mu",    N);
    InputVector sigma_vec = make_input_var(params_sexp, "sigma", N);
    InputVector nu_vec    = make_input_var(params_sexp, "nu",    N);
    InputVector tau_vec   = make_input_var(params_sexp, "tau",   N);

    // Output pointers for the corresponding `score_sexp` and `hessian_sexp`
    // list elements (NULL if not requested), order as in ParameterFlags.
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

    // Number of expected hessians not computed (too many nodes)
    int n_toomany = 0;

    // Main loop (the expected hessian is much more work per element)
    #if _OPENMP
    #pragma omp parallel for num_threads(nthreads) schedule(dynamic, 64) reduction(+:n_toomany) if (expected ? N > 64 : N > 20000)
    #endif
    for (int i = 0; i < N; i++) {
        // Extracting numeric elements
        double x     = get_val(&x_vec, i);
        double mu    = get_val(&mu_vec, i);
        double sigma = get_val(&sigma_vec, i);
        double nu    = get_val(&nu_vec, i);
        double tau   = get_val(&tau_vec, i);

        // Missing parameters or parameters outside the parameter space;
        // non-finite x only matters for scores and the observed hessian.
        bool bad_par = ISNAN(mu) || ISNAN(sigma) || ISNAN(nu) || ISNAN(tau) ||
                       sigma <= 0 || nu <= 0 || tau <= 0;
        bool bad_x   = bad_par || !R_FINITE(x);

        double ds[4]  = {0., 0., 0., 0.};
        double dh[10] = {0., 0., 0., 0., 0., 0., 0., 0., 0., 0.};

        // ----------------------------------------------------------
        // Scores (and observed hessian) at x
        // ----------------------------------------------------------
        if (!bad_x && (req_scores || (!expected && req_hessian))) {
            double z  = (x - mu) / sigma;
            double w  = asinh(z);
            double s  = hypot(1., z);
            shash_point(w, 1. / s, z / s, exp(tau * w), exp(-nu * w), sigma, nu, tau,
                        req_scores, expected ? PARAM_NONE : req_hessian, ds, dh);
        }

        if (req_scores) {
            for (int k = 0; k < 4; k++) if (s_out[k]) s_out[k][i] = bad_x ? R_NaN : ds[k];
        }

        // Nothing else to do if no hessian is requested
        if (req_hessian == PARAM_NONE) continue;

        // ----------------------------------------------------------
        // Expected hessian: trapezoid rule over w (see above)
        // ----------------------------------------------------------
        bool bad = expected ? (bad_par || !R_FINITE(mu) || !R_FINITE(sigma) || !R_FINITE(nu) || !R_FINITE(tau))
                            : bad_x;
        if (!bad && expected) {
            double d    = fmin(M_PI_2, M_PI / (4. * fmax(nu, tau)));
            double hw   = d / SHASH_KAPPA;
            double W    = log(2. * SHASH_RMAX + 1.);
            double Klo  = ceil(W / nu / hw);
            double Khi  = ceil(W / tau / hw);
            if (Klo + Khi + 1. > SHASH_MAXNODES) {
                n_toomany++;
                bad = true;
            } else {
                double dk[10];
                double dummy[4];
                for (long j = -(long)Klo; j <= (long)Khi; j++) {
                    double w  = j * hw;
                    double et = exp(tau * w);
                    double en = exp(-nu * w);
                    double r  = 0.5 * (et - en);
                    double wt = hw * dnorm(r, 0., 1., 0) * 0.5 * (tau * et + nu * en);
                    if (wt == 0.) continue;
                    shash_point(w, 1. / cosh(w), tanh(w), et, en, sigma, nu, tau,
                                PARAM_NONE, req_hessian, dummy, dk);
                    for (int k = 0; k < 10; k++) if (h_out[k]) dh[k] += wt * dk[k];
                }
            }
        }

        for (int k = 0; k < 10; k++) if (h_out[k]) h_out[k][i] = bad ? R_NaN : dh[k];
    }

    if (n_toomany > 0) {
        Rf_warning("expected hessian of SinhArcsinh not computed for %d element(s) (NaN): "
                   "nu and tau too extreme (more than %.0f integration nodes)", n_toomany, SHASH_MAXNODES);
    }

    return R_NilValue;
}
