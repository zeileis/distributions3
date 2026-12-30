#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <math.h>
#include <stdbool.h>
#include <string.h>
#include "deriv.h"
#include "tweedie.h"

/* Bitwise Flags for Required Parameters
 *
 * Analytic derivatives with respect to mu and phi. Derivatives involving
 * the power index are computed in R (deriv2.TweedieX); their list elements
 * are ignored here.
 */
typedef enum {
    PARAM_NONE   = 0,

    // First derivative/main parameters (used for score)
    PARAM_MU     = 1U << 0,
    PARAM_PHI    = 1U << 1,

    // Second derivatives/cross-derivatives (used for hessian)
    PARAM_MU_MU   = 1U << 2,
    PARAM_MU_PHI  = 1U << 3,
    PARAM_PHI_PHI = 1U << 4,
} ParameterFlags;

/* Setting Required Parameter Flags
 *
 * @param x a named list where the names define which score or hessian
 *        is required.
 * @param hessian set false for score, and true for hessian.
 *
 * Returns an enum object used to check which derivatives are needed.
 */
static inline ParameterFlags get_flags(SEXP x, bool hessian) {
    ParameterFlags req = PARAM_NONE;

    // Score
    if (!hessian) {
        if (getListElementSEXP(x, "mu")  != R_NilValue) req |= PARAM_MU;
        if (getListElementSEXP(x, "phi") != R_NilValue) req |= PARAM_PHI;
    // Hessian
    } else {
        if (getListElementSEXP(x, "mu")     != R_NilValue) req |= PARAM_MU_MU;
        if (getListElementSEXP(x, "mu:phi") != R_NilValue) req |= PARAM_MU_PHI;
        if (getListElementSEXP(x, "phi")    != R_NilValue) req |= PARAM_PHI_PHI;
    }

    return req;
}

/* Score and (observed) Hessian of the Tweedie distribution for mu and phi
 *
 * With log f = (y theta - kappa) / phi + log a(y, phi) and
 * d theta / d mu = mu^(-p), d kappa / d mu = mu^(1-p):
 *
 *   d/dmu      = (y - mu) / (phi mu^p)
 *   d2/dmu2    = -(mu^(-p) + p (y - mu) mu^(-p-1)) / phi
 *   d2/dmu dphi = -(y - mu) / (phi^2 mu^p)
 *   d/dphi     = -(y theta - kappa) / phi^2 + d log a / d phi
 *   d2/dphi2   = 2 (y theta - kappa) / phi^3 + d2 log a / d phi2
 *
 * The phi derivatives of log a come from tw_dloga_dphi() (closed forms for
 * p in {0, 2, 3}, series moments for 1 < p < 2, Zolotarev moments for
 * p > 2); they do not exist for p = 1 (NaN). Outside the support the
 * derivatives are 0. The expected Hessian is computed in R.
 */
SEXP c_deriv_TweedieX(SEXP x_sexp, SEXP params_sexp, SEXP score_sexp, SEXP hessian_sexp, SEXP expected_sexp, SEXP ncores) {

    (void) ncores; // not parallelized

    // Validate vector lengths, returns maximum length
    int N = validate_lengths(x_sexp, params_sexp);

    // Setting up flags for score and hessian
    ParameterFlags req_scores  = get_flags(score_sexp, false);
    ParameterFlags req_hessian = get_flags(hessian_sexp, true);

    // The expected Hessian is computed in R (deriv2.TweedieX)
    bool expected = LOGICAL(expected_sexp)[0];
    if (expected && req_hessian != PARAM_NONE) {
        Rf_error("[C] expected hessian for Tweedie is computed in R, use hessian(..., expected = TRUE)");
    }

    // Setup Input Parameters (pointers + strides)
    InputVector x_vec     = make_input_var(x_sexp, NULL, N);
    InputVector mu_vec    = make_input_var(params_sexp, "mu",    N);
    InputVector phi_vec   = make_input_var(params_sexp, "phi",   N);
    InputVector power_vec = make_input_var(params_sexp, "power", N);

    // Output pointers (NULL if not requested)
    double* s_mu  = NULL;
    double* s_phi = NULL;
    if (req_scores & PARAM_MU)  s_mu  = getListElement(score_sexp, "mu");
    if (req_scores & PARAM_PHI) s_phi = getListElement(score_sexp, "phi");

    double* h_mu_mu   = NULL;
    double* h_mu_phi  = NULL;
    double* h_phi_phi = NULL;
    if (req_hessian & PARAM_MU_MU)   h_mu_mu   = getListElement(hessian_sexp, "mu");
    if (req_hessian & PARAM_MU_PHI)  h_mu_phi  = getListElement(hessian_sexp, "mu:phi");
    if (req_hessian & PARAM_PHI_PHI) h_phi_phi = getListElement(hessian_sexp, "phi");

    // Main loop (not parallelized: the series/integrals have varying cost)
    for (int i = 0; i < N; i++) {
        double y     = get_val(&x_vec, i);
        double mu    = get_val(&mu_vec, i);
        double phi   = get_val(&phi_vec, i);
        double power = get_val(&power_vec, i);

        // Missing values or invalid parameters: NA/NaN and continue
        if (ISNAN(y) || ISNAN(mu) || ISNAN(phi) || ISNAN(power) || !tw_valid(mu, phi, power)) {
            double v = (ISNA(y) || ISNA(mu) || ISNA(phi) || ISNA(power)) ? NA_REAL : R_NaN;
            if (req_scores & PARAM_MU)       s_mu[i]      = v;
            if (req_scores & PARAM_PHI)      s_phi[i]     = v;
            if (req_hessian & PARAM_MU_MU)   h_mu_mu[i]   = v;
            if (req_hessian & PARAM_MU_PHI)  h_mu_phi[i]  = v;
            if (req_hessian & PARAM_PHI_PHI) h_phi_phi[i] = v;
            continue;
        }

        // Outside the support: all derivatives are 0 (output initialized with 0)
        if (power != 0.0 && (y < 0.0 || !R_FINITE(y) || (y == 0.0 && power >= 2.0))) continue;
        if (power == 0.0 && !R_FINITE(y)) continue;

        // --------------------------------------------------------------
        // Quantities required for some scores and hessian elements
        // --------------------------------------------------------------
        double mup = 0., theta = 0., kappa = 0., dla1 = 0., dla2 = 0.;
        bool   ok_phi = true;

        // mu^p (1 for p = 0, also for negative mu)
        if ((req_scores  & (PARAM_MU | PARAM_PHI)) ||
            (req_hessian & (PARAM_MU_MU | PARAM_MU_PHI))) {
            mup = (power == 0.0) ? 1.0 : pow(mu, power);
        }

        // theta, kappa and the phi derivatives of log a
        if ((req_scores & PARAM_PHI) || (req_hessian & PARAM_PHI_PHI)) {
            tw_theta_kappa(mu, power, &theta, &kappa);
            ok_phi = tw_dloga_dphi(y, mu, phi, power, &dla1, &dla2);
        }

        // --------------------------------------------------------------
        // Scores
        // --------------------------------------------------------------
        if (req_scores & PARAM_MU)  s_mu[i]  = (y - mu) / (phi * mup);
        if (req_scores & PARAM_PHI) s_phi[i] = ok_phi ? -(y * theta - kappa) / (phi * phi) + dla1 : R_NaN;

        // Nothing else to do if no hessian is requested
        if (req_hessian == PARAM_NONE) continue;

        // --------------------------------------------------------------
        // Hessian
        // --------------------------------------------------------------
        if (req_hessian & PARAM_MU_MU) {
            h_mu_mu[i] = (power == 0.0) ? -1.0 / phi
                                        : -(1.0 / mup + power * (y - mu) / (mup * mu)) / phi;
        }
        if (req_hessian & PARAM_MU_PHI)  h_mu_phi[i]  = -(y - mu) / (phi * phi * mup);
        if (req_hessian & PARAM_PHI_PHI) h_phi_phi[i] = ok_phi ? 2.0 * (y * theta - kappa) / (phi * phi * phi) + dla2 : R_NaN;
    }

    return R_NilValue;
}
