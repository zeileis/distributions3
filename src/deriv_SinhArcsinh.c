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

/* Score and (observed) Hessian of the SinhArcsinh distribution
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
 * The expected Hessian has no closed form; it is computed in R via
 * numerical integration of the observed Hessian (hessian.distribution),
 * thus 'expected = TRUE' is not supported here.
 */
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

    // Expected hessian? Not available in closed form (see above)
    bool expected = LOGICAL(expected_sexp)[0];
    if (expected && req_hessian != PARAM_NONE) {
        Rf_error("[C] expected hessian not available for SinhArcsinh in C, use hessian(..., expected = TRUE)");
    }

    // Setup Input Parameters (pointers + strides) for all parameters of the distribution.
    InputVector x_vec     = make_input_var(x_sexp, NULL, N);
    InputVector mu_vec    = make_input_var(params_sexp, "mu",    N);
    InputVector sigma_vec = make_input_var(params_sexp, "sigma", N);
    InputVector nu_vec    = make_input_var(params_sexp, "nu",    N);
    InputVector tau_vec   = make_input_var(params_sexp, "tau",   N);

    // Initialize double pointer for the corresponding `score_sexp` list
    // element to be modified and returned to R (NULL if not requested).
    double* s_mu    = NULL;
    double* s_sigma = NULL;
    double* s_nu    = NULL;
    double* s_tau   = NULL;
    if (req_scores & PARAM_MU)    s_mu    = getListElement(score_sexp, "mu");
    if (req_scores & PARAM_SIGMA) s_sigma = getListElement(score_sexp, "sigma");
    if (req_scores & PARAM_NU)    s_nu    = getListElement(score_sexp, "nu");
    if (req_scores & PARAM_TAU)   s_tau   = getListElement(score_sexp, "tau");

    // As for score: Initialize double pointer for required hessian elements
    double* h_mu_mu       = NULL;
    double* h_mu_sigma    = NULL;
    double* h_mu_nu       = NULL;
    double* h_mu_tau      = NULL;
    double* h_sigma_sigma = NULL;
    double* h_sigma_nu    = NULL;
    double* h_sigma_tau   = NULL;
    double* h_nu_nu       = NULL;
    double* h_nu_tau      = NULL;
    double* h_tau_tau     = NULL;
    if (req_hessian & PARAM_MU_MU)       h_mu_mu       = getListElement(hessian_sexp, "mu");
    if (req_hessian & PARAM_MU_SIGMA)    h_mu_sigma    = getListElement(hessian_sexp, "mu:sigma");
    if (req_hessian & PARAM_MU_NU)       h_mu_nu       = getListElement(hessian_sexp, "mu:nu");
    if (req_hessian & PARAM_MU_TAU)      h_mu_tau      = getListElement(hessian_sexp, "mu:tau");
    if (req_hessian & PARAM_SIGMA_SIGMA) h_sigma_sigma = getListElement(hessian_sexp, "sigma");
    if (req_hessian & PARAM_SIGMA_NU)    h_sigma_nu    = getListElement(hessian_sexp, "sigma:nu");
    if (req_hessian & PARAM_SIGMA_TAU)   h_sigma_tau   = getListElement(hessian_sexp, "sigma:tau");
    if (req_hessian & PARAM_NU_NU)       h_nu_nu       = getListElement(hessian_sexp, "nu");
    if (req_hessian & PARAM_NU_TAU)      h_nu_tau      = getListElement(hessian_sexp, "nu:tau");
    if (req_hessian & PARAM_TAU_TAU)     h_tau_tau     = getListElement(hessian_sexp, "tau");

    // Main loop
    #if _OPENMP
    #pragma omp parallel for num_threads(nthreads) if (N > 20000)
    #endif
    for (int i = 0; i < N; i++) {
        // Extracting numeric elements
        double x     = get_val(&x_vec, i);
        double mu    = get_val(&mu_vec, i);
        double sigma = get_val(&sigma_vec, i);
        double nu    = get_val(&nu_vec, i);
        double tau   = get_val(&tau_vec, i);

        // Missing or non-finite x, missing parameters, or parameters outside
        // the parameter space: store NaN and continue
        if (!R_FINITE(x) || ISNAN(mu) || ISNAN(sigma) || ISNAN(nu) || ISNAN(tau) ||
            sigma <= 0 || nu <= 0 || tau <= 0) {
            if (req_scores & PARAM_MU)           s_mu[i]          = R_NaN;
            if (req_scores & PARAM_SIGMA)        s_sigma[i]       = R_NaN;
            if (req_scores & PARAM_NU)           s_nu[i]          = R_NaN;
            if (req_scores & PARAM_TAU)          s_tau[i]         = R_NaN;
            if (req_hessian & PARAM_MU_MU)       h_mu_mu[i]       = R_NaN;
            if (req_hessian & PARAM_MU_SIGMA)    h_mu_sigma[i]    = R_NaN;
            if (req_hessian & PARAM_MU_NU)       h_mu_nu[i]       = R_NaN;
            if (req_hessian & PARAM_MU_TAU)      h_mu_tau[i]      = R_NaN;
            if (req_hessian & PARAM_SIGMA_SIGMA) h_sigma_sigma[i] = R_NaN;
            if (req_hessian & PARAM_SIGMA_NU)    h_sigma_nu[i]    = R_NaN;
            if (req_hessian & PARAM_SIGMA_TAU)   h_sigma_tau[i]   = R_NaN;
            if (req_hessian & PARAM_NU_NU)       h_nu_nu[i]       = R_NaN;
            if (req_hessian & PARAM_NU_TAU)      h_nu_tau[i]      = R_NaN;
            if (req_hessian & PARAM_TAU_TAU)     h_tau_tau[i]     = R_NaN;
            continue;
        }

        // --------------------------------------------------------------
        // Quantities required for all scores and hessian elements
        // --------------------------------------------------------------
        double z  = (x - mu) / sigma;
        double w  = asinh(z);
        double et = exp(tau * w);
        double en = exp(-nu * w);

        // r and its first w-derivative c = r_w
        double r = 0.5 * (et - en);
        double c = 0.5 * (tau * et + nu * en);

        // --------------------------------------------------------------
        // Quantities only required for some scores and hessian elements.
        // Each block is only evaluated if one of the requested scores or
        // hessian elements depends on it.
        // --------------------------------------------------------------
        double s2 = 0., s = 0., h = 0., A1 = 0., L1 = 0.;
        double r_n = 0., c_n = 0., r_t = 0., c_t = 0.;

        // Anything involving mu or sigma: s = sqrt(1 + z^2) and h = c_w
        if ((req_scores  & (PARAM_MU | PARAM_SIGMA)) ||
            (req_hessian & (PARAM_MU_MU | PARAM_MU_SIGMA | PARAM_MU_NU | PARAM_MU_TAU |
                            PARAM_SIGMA_SIGMA | PARAM_SIGMA_NU | PARAM_SIGMA_TAU))) {
            s2 = 1. + z * z;
            s  = sqrt(s2);
            h  = 0.5 * (tau * tau * et - nu * nu * en);
        }

        // First derivative of A(w); required for L'(z) and L''(z)
        if ((req_scores  & (PARAM_MU | PARAM_SIGMA)) ||
            (req_hessian & (PARAM_MU_MU | PARAM_MU_SIGMA | PARAM_SIGMA_SIGMA))) {
            A1 = h / c - r * c;
        }

        // First derivative of L(z)
        if ((req_scores  & (PARAM_MU | PARAM_SIGMA)) ||
            (req_hessian & (PARAM_MU_SIGMA | PARAM_SIGMA_SIGMA))) {
            L1 = -z / s2 + A1 / s;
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
        if (req_scores & PARAM_MU)    s_mu[i]    = -L1 / sigma;
        if (req_scores & PARAM_SIGMA) s_sigma[i] = -(1. + z * L1) / sigma;
        if (req_scores & PARAM_NU)    s_nu[i]    = c_n / c - r * r_n;
        if (req_scores & PARAM_TAU)   s_tau[i]   = c_t / c - r * r_t;

        // Nothing else to do if no hessian is requested
        if (req_hessian == PARAM_NONE) continue;

        // --------------------------------------------------------------
        // Hessian
        // --------------------------------------------------------------
        double L2 = 0., A_nw = 0., A_tw = 0.;

        // Second derivative of L(z), via A''(w) with h_w = k
        if (req_hessian & (PARAM_MU_MU | PARAM_MU_SIGMA | PARAM_SIGMA_SIGMA)) {
            double k  = 0.5 * (tau * tau * tau * et + nu * nu * nu * en);
            double A2 = k / c - (h / c) * (h / c) - c * c - r * h;
            L2 = -(1. - z * z) / (s2 * s2) + A2 / s2 - A1 * z / (s2 * s);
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

        if (req_hessian & PARAM_MU_MU)       h_mu_mu[i]       = L2 / (sigma * sigma);
        if (req_hessian & PARAM_MU_SIGMA)    h_mu_sigma[i]    = (L1 + z * L2) / (sigma * sigma);
        if (req_hessian & PARAM_MU_NU)       h_mu_nu[i]       = -A_nw / (s * sigma);
        if (req_hessian & PARAM_MU_TAU)      h_mu_tau[i]      = -A_tw / (s * sigma);
        if (req_hessian & PARAM_SIGMA_SIGMA) h_sigma_sigma[i] = (1. + 2. * z * L1 + z * z * L2) / (sigma * sigma);
        if (req_hessian & PARAM_SIGMA_NU)    h_sigma_nu[i]    = -z * A_nw / (s * sigma);
        if (req_hessian & PARAM_SIGMA_TAU)   h_sigma_tau[i]   = -z * A_tw / (s * sigma);
        if (req_hessian & PARAM_NU_TAU)      h_nu_tau[i]      = -c_n * c_t / (c * c) - r_n * r_t;

        // Second derivatives of r and c with respect to nu
        if (req_hessian & PARAM_NU_NU) {
            double r_nn = -0.5 * w * w * en;
            double c_nn =  0.5 * w * (nu * w - 2.) * en;
            h_nu_nu[i]  = c_nn / c - (c_n / c) * (c_n / c) - r_n * r_n - r * r_nn;
        }

        // Second derivatives of r and c with respect to tau
        if (req_hessian & PARAM_TAU_TAU) {
            double r_tt = 0.5 * w * w * et;
            double c_tt = 0.5 * w * (2. + tau * w) * et;
            h_tau_tau[i] = c_tt / c - (c_t / c) * (c_t / c) - r_t * r_t - r * r_tt;
        }
    }

    return R_NilValue;
}
