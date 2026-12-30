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
 * ZANegativeBinomial has three parameters: mu (mean of the untruncated
 * negative binomial), sigma (dispersion, size = 1/sigma) and nu (P(Y = 0)).
 * The cross-derivatives with nu are always 0, but have their own flags so
 * that missing values can be set.
 */
typedef enum {
    PARAM_NONE  = 0,

    // First derivative/main parameters (used for score)
    PARAM_MU    = 1U << 0,
    PARAM_SIGMA = 1U << 1,
    PARAM_NU    = 1U << 2,

    // Second derivatives/cross-derivatives (used for hessian)
    PARAM_MU_MU       = 1U << 3,
    PARAM_MU_SIGMA    = 1U << 4,
    PARAM_MU_NU       = 1U << 5,
    PARAM_SIGMA_SIGMA = 1U << 6,
    PARAM_SIGMA_NU    = 1U << 7,
    PARAM_NU_NU       = 1U << 8,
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
        if (getListElementSEXP(x, "mu")    != R_NilValue) req |= PARAM_MU;
        if (getListElementSEXP(x, "sigma") != R_NilValue) req |= PARAM_SIGMA;
        if (getListElementSEXP(x, "nu")    != R_NilValue) req |= PARAM_NU;
    // Hessian
    } else {
        if (getListElementSEXP(x, "mu")       != R_NilValue) req |= PARAM_MU_MU;
        if (getListElementSEXP(x, "mu:sigma") != R_NilValue) req |= PARAM_MU_SIGMA;
        if (getListElementSEXP(x, "mu:nu")    != R_NilValue) req |= PARAM_MU_NU;
        if (getListElementSEXP(x, "sigma")    != R_NilValue) req |= PARAM_SIGMA_SIGMA;
        if (getListElementSEXP(x, "sigma:nu") != R_NilValue) req |= PARAM_SIGMA_NU;
        if (getListElementSEXP(x, "nu")       != R_NilValue) req |= PARAM_NU_NU;
    }

    return req;
}

/* m3(u) = log(1 - u) + u + u^2 / 2 for 0 < u < 1 without cancellation.
 *
 * With z = -u, r = z / (2 + z): log(1 + z) = 2 atanh(r), and
 *   log(1 + z) - z + z^2/2 = z^3 / (2 (2 + z)) + 2 r^3 sum_k r^(2k) / (3 + 2k),
 * where both terms have the sign of z (no cancellation). The sum converges
 * fast for u <= 1/2 (r^2 <= 1/9); above, the direct formula is accurate.
 */
static inline double za_m3(double u) {
    if (u > 0.5) return log1p(-u) + u + 0.5 * u * u;
    double z = -u, r = z / (2.0 + z), y = r * r;
    double sum = 0.0, yk = 1.0;
    for (int k = 0; k < 200; k++) {
        double t = yk / (3.0 + 2.0 * k);
        sum += t;
        if (t < 1e-17 * sum) break;
        yk *= y;
    }
    return z * z * z / (2.0 * (2.0 + z)) + 2.0 * r * r * r * sum;
}

/* Derivatives of K(z) = log(z / (exp(z) - 1)), z > 0, without cancellation.
 *
 * With w = z/2 and the Langevin function L(w) = coth(w) - 1/w:
 *   K'(z) = -1/2 - L(w)/2,   K''(z) = -L'(w)/4,   L'(w) = 1 - 2c - w^2 c^2,
 * where c = L(w)/w = 1 / (3 + w^2 / (5 + w^2 / (7 + ...))) is Lambert's
 * continued fraction for coth (converges for all w, fast for small w).
 * For w >= 2 the direct formulas do not cancel.
 */
static inline void za_dK(double z, double *K1, double *K2) {
    double w = 0.5 * z, L, dL;
    if (w < 2.0) {
        double w2 = w * w, c = 0.0;
        for (int k = 40; k >= 2; k--) c = w2 / (2.0 * k + 1.0 + c);
        c = 1.0 / (3.0 + c);
        L  = w * c;
        dL = 1.0 - 2.0 * c - L * L;
    } else {
        double sh = sinh(w);
        L  = 1.0 / tanh(w) - 1.0 / w;
        dL = 1.0 / (w * w) - 1.0 / (sh * sh);
    }
    *K1 = -0.5 - 0.5 * L;
    *K2 = -0.25 * dL;
}

/* J(y) = sum_{j=0}^{y-1} j^2 / (1 + j s)^2 for integer y >= 1.
 * Direct sum where the trigamma form cancels (y s small), else
 *   J = -(dtri / s^4 + 2 dpsi / s^3 - y / s^2),
 * dpsi = psi(y + 1/s) - psi(1/s), dtri = psi'(y + 1/s) - psi'(1/s)
 * (relative error about eps / (y s)^2, i.e. <= 100 eps for y s >= 0.1). */
static inline bool za_use_sum(double y, double s) {
    return (y * s < 0.1 || y <= 64.0) && y <= 1e7;
}

static double za_J(double y, double s) {
    if (za_use_sum(y, s)) {
        double J = 0.0;
        for (double j = 1.0; j < y; j++) {
            double t = j / (1.0 + j * s);
            J += t * t;
        }
        return J;
    }
    double a = 1.0 / s;
    double dpsi = digamma(y + a) - digamma(a);
    double dtri = trigamma(y + a) - trigamma(a);
    return -((dtri / (s * s) + 2.0 * dpsi / s - y) / (s * s));
}

/* D_s(y) = -sum_{j=0}^{y-1} (mu - j) / ((1 + j s)(1 + mu s)), the sigma
 * derivative of log f(y) - log f(0), integer y >= 1. Same switch as za_J(). */
static double za_Ds(double y, double mu, double s) {
    double opx = 1.0 + mu * s;
    if (za_use_sum(y, s)) {
        double S = 0.0;
        for (double j = 0.0; j < y; j++) S += (mu - j) / (1.0 + j * s);
        return -S / opx;
    }
    double a = 1.0 / s;
    double dpsi = digamma(y + a) - digamma(a);
    return -dpsi / (s * s) + y / (s * opx);
}

/* E[J(Y)] for Y zero-truncated negative binomial: sums the pmf weights
 * (relative to the mode, self-normalized) times J(y) outwards from the mode
 * until the terms are negligible. J is updated incrementally. */
static double za_EJ(double mu, double s) {
    double a = 1.0 / s, u = mu * s / (1.0 + mu * s);
    double m = (s < 1.0) ? floor(mu * (1.0 - s)) : 0.0;
    if (m < 1.0) m = 1.0;

    double Jm = za_J(m, s);
    double sw = 1.0, sJ = Jm;

    // Upwards: p(y+1) / p(y) = (y + a) u / (y + 1), J(y+1) = J(y) + y^2/(1+ys)^2
    double w = 1.0, J = Jm;
    for (double y = m; ; y++) {
        double t = y / (1.0 + y * s);
        J += t * t;
        w *= (y + a) * u / (y + 1.0);
        sw += w;
        sJ += w * J;
        if (w < 1e-17 * sw && w * J < 1e-17 * sJ) break;
        if (!(w > 0.0)) break;
    }
    // Downwards to y = 1: p(y-1) / p(y) = y / ((y - 1 + a) u)
    w = 1.0; J = Jm;
    for (double y = m; y > 1.0; y--) {
        double t = (y - 1.0) / (1.0 + (y - 1.0) * s);
        J -= t * t;
        w *= y / ((y - 1.0 + a) * u);
        sw += w;
        sJ += w * J;
        if (w < 1e-17 * sw) break;
    }
    return sJ / sw;
}

/* Score and Hessian of the zero-adjusted negative binomial distribution
 *
 * For y >= 1, with x = mu s (s = sigma), u = x / (1 + x), l0 = log f(0) =
 * -log(1 + x) / s, q0 = 1 - f(0), and the decomposition
 *
 *   log L = log(1 - nu) + T(l0) + D(y),  T(l0) = l0 - log(1 - exp(l0)),
 *   D(y)  = log f(y) - log f(0),
 *
 * the derivatives are, with T' = 1 / q0, T'' = f(0) / q0^2,
 *
 *   d/dv      = T' l0_v + D_v
 *   d2/dv dw  = T'' l0_v l0_w + T' l0_vw + D_vw
 *
 *   l0_mu = -1 / (1 + x),         l0_mumu = s / (1 + x)^2,
 *   l0_s  = h(u) / s^2,           l0_mus  = mu / (1 + x)^2,
 *   l0_ss = 2 m3(u) / s^3,        h(u) = -log(1 - u) - u, m3 see za_m3(),
 *
 *   D_mu  = y / (mu (1 + x)),     D_mumu = -y (1 + 2x) / (mu^2 (1 + x)^2),
 *   D_mus = -y / (1 + x)^2,       D_s    = see za_Ds(),
 *   D_ss  = -J(y) + y mu^2 / (1 + x)^2, J see za_J().
 *
 * The mu derivatives are computed in a second form, because T'' l0_mu^2 +
 * T' l0_mumu + D_mumu cancels for small mu (two O(1/mu^2) terms). With
 * z = -l0 = log(1 + x) / s, t = log(1 + x) and K(z) = log(z / (exp(z) - 1))
 * (za_dK()), the mu-dependent part of log L is
 *   (y - 1) log(mu) - y s z + K(z) - K(t),
 * so that, with all terms in brackets O(1),
 *   d/dmu    = (y - 1) / mu + [K'(z) - s K'(t) - y s] / (1 + x)
 *   d2/dmu2  = -(y - 1) / mu^2 +
 *              [K''(z) - s K'(z) - s^2 K''(t) + s^2 K'(t) + y s^2] / (1 + x)^2.
 * The expected version uses E[Y] - 1 = expm1(log1p(-z K'(z)) - K(t)) with
 * K(t) = log1p(log1pmx(x) / x).
 *
 * For y = 0 only the nu derivatives are non-zero: 1/nu and -1/nu^2; for
 * y >= 1 they are -1/(1-nu) and -1/(1-nu)^2. Outside the support (negative,
 * non-integer, non-finite y) all derivatives are 0.
 *
 * Expected Hessian: -1/(nu (1 - nu)) for nu, 0 for the cross terms with nu,
 * and (1 - nu) times the zero-truncated expectation for (mu, sigma), with
 * E[Y] = mu / q0 and E[J(Y)] by summation over the support (za_EJ()).
 */
SEXP c_deriv_ZANegativeBinomial(SEXP x_sexp, SEXP params_sexp, SEXP score_sexp, SEXP hessian_sexp, SEXP expected_sexp, SEXP ncores) {

    #if _OPENMP
    int nthreads = asInteger(ncores); // Number of threads
    #else
    (void) ncores;
    #endif

    // Validate vector lengths, returns maximum length
    int N = validate_lengths(x_sexp, params_sexp);

    // Expected hessian?
    bool expected = LOGICAL(expected_sexp)[0];

    // Setup Input Parameters (pointers + strides)
    InputVector x_vec     = make_input_var(x_sexp, NULL, N);
    InputVector mu_vec    = make_input_var(params_sexp, "mu",    N);
    InputVector sigma_vec = make_input_var(params_sexp, "sigma", N);
    InputVector nu_vec    = make_input_var(params_sexp, "nu",    N);

    // Required flags for score and hessian
    ParameterFlags req_scores  = get_flags(score_sexp, false);
    ParameterFlags req_hessian = get_flags(hessian_sexp, true);

    // Output pointers (NULL if not requested)
    double* s_mu    = NULL;
    double* s_sigma = NULL;
    double* s_nu    = NULL;
    if (req_scores & PARAM_MU)    s_mu    = getListElement(score_sexp, "mu");
    if (req_scores & PARAM_SIGMA) s_sigma = getListElement(score_sexp, "sigma");
    if (req_scores & PARAM_NU)    s_nu    = getListElement(score_sexp, "nu");

    double* h_mu_mu       = NULL;
    double* h_mu_sigma    = NULL;
    double* h_mu_nu       = NULL;
    double* h_sigma_sigma = NULL;
    double* h_sigma_nu    = NULL;
    double* h_nu_nu       = NULL;
    if (req_hessian & PARAM_MU_MU)       h_mu_mu       = getListElement(hessian_sexp, "mu");
    if (req_hessian & PARAM_MU_SIGMA)    h_mu_sigma    = getListElement(hessian_sexp, "mu:sigma");
    if (req_hessian & PARAM_MU_NU)       h_mu_nu       = getListElement(hessian_sexp, "mu:nu");
    if (req_hessian & PARAM_SIGMA_SIGMA) h_sigma_sigma = getListElement(hessian_sexp, "sigma");
    if (req_hessian & PARAM_SIGMA_NU)    h_sigma_nu    = getListElement(hessian_sexp, "sigma:nu");
    if (req_hessian & PARAM_NU_NU)       h_nu_nu       = getListElement(hessian_sexp, "nu");

    // Main loop (the expected sigma:sigma element sums over the support,
    // hence the dynamic schedule)
    #if _OPENMP
    #pragma omp parallel for num_threads(nthreads) schedule(dynamic, 64) if (N > 2000)
    #endif
    for (int i = 0; i < N; i++) {
        double y     = get_val(&x_vec, i);
        double mu    = get_val(&mu_vec, i);
        double sigma = get_val(&sigma_vec, i);
        double nu    = get_val(&nu_vec, i);

        // Missing values (y is not used for the expected hessian) or invalid
        // parameters: NA/NaN and continue
        bool nan_y = !expected && ISNAN(y);
        if (nan_y || ISNAN(mu) || ISNAN(sigma) || ISNAN(nu) ||
            !(mu > 0.0 && R_FINITE(mu) && sigma > 0.0 && R_FINITE(sigma) && nu >= 0.0 && nu <= 1.0)) {
            double v = ((!expected && ISNA(y)) || ISNA(mu) || ISNA(sigma) || ISNA(nu)) ? NA_REAL : R_NaN;
            if (req_scores & PARAM_MU)           s_mu[i]          = v;
            if (req_scores & PARAM_SIGMA)        s_sigma[i]       = v;
            if (req_scores & PARAM_NU)           s_nu[i]          = v;
            if (req_hessian & PARAM_MU_MU)       h_mu_mu[i]       = v;
            if (req_hessian & PARAM_MU_SIGMA)    h_mu_sigma[i]    = v;
            if (req_hessian & PARAM_MU_NU)       h_mu_nu[i]       = v;
            if (req_hessian & PARAM_SIGMA_SIGMA) h_sigma_sigma[i] = v;
            if (req_hessian & PARAM_SIGMA_NU)    h_sigma_nu[i]    = v;
            if (req_hessian & PARAM_NU_NU)       h_nu_nu[i]       = v;
            continue;
        }

        // Support: non-negative integers (outputs are initialized with 0)
        bool inside = R_FINITE(y) && y >= 0.0 && fabs(y - nearbyint(y)) <= 1e-7 * fmax2(1.0, y);
        y = nearbyint(y);
        bool pos = inside && y >= 1.0;

        // --------------------------------------------------------------
        // Quantities required for some scores and hessian elements
        // --------------------------------------------------------------
        double x = 0., opx = 0., u = 0., f0 = 0., q0 = 0., T1 = 0., T2 = 0.;
        double l0_mu = 0., l0_s = 0., l0_mus = 0., l0_ss = 0.;
        double z = 0., t = 0., Kz1 = 0., Kz2 = 0., Kt1 = 0., Kt2 = 0.;

        // Basic terms, only needed for y >= 1 or the expected hessian
        if ((pos && ((req_scores & (PARAM_MU | PARAM_SIGMA)) || (req_hessian & (PARAM_MU_MU | PARAM_MU_SIGMA | PARAM_SIGMA_SIGMA)))) ||
            (expected && (req_hessian & (PARAM_MU_MU | PARAM_MU_SIGMA | PARAM_SIGMA_SIGMA)))) {
            x   = mu * sigma;
            opx = 1.0 + x;
            u   = x / opx;
        }
        // Truncation part (sigma derivatives and mu:sigma)
        if ((pos && ((req_scores & PARAM_SIGMA) || (req_hessian & (PARAM_MU_SIGMA | PARAM_SIGMA_SIGMA)))) ||
            (expected && (req_hessian & (PARAM_MU_SIGMA | PARAM_SIGMA_SIGMA)))) {
            f0  = exp(-log1p(x) / sigma);
            q0  = -expm1(-log1p(x) / sigma);
            T1  = 1.0 / q0;
            T2  = f0 / (q0 * q0);
        }
        // K'(z), K''(z), K'(t), K''(t) for the mu score and mu:mu
        if ((pos && ((req_scores & PARAM_MU) || (req_hessian & PARAM_MU_MU))) ||
            (expected && (req_hessian & PARAM_MU_MU))) {
            t = log1p(x);
            z = t / sigma;
            za_dK(z, &Kz1, &Kz2);
            za_dK(t, &Kt1, &Kt2);
        }
        if ((pos || expected) && (req_hessian & PARAM_MU_SIGMA)) {
            l0_mu = -1.0 / opx;
        }
        if ((pos && ((req_scores & PARAM_SIGMA) || (req_hessian & (PARAM_MU_SIGMA | PARAM_SIGMA_SIGMA)))) ||
            (expected && (req_hessian & (PARAM_MU_SIGMA | PARAM_SIGMA_SIGMA)))) {
            l0_s = -log1pmx(-u) / (sigma * sigma);
        }
        if ((pos || expected) && (req_hessian & PARAM_MU_SIGMA))    l0_mus  = mu / (opx * opx);
        if ((pos || expected) && (req_hessian & PARAM_SIGMA_SIGMA)) l0_ss   = 2.0 * za_m3(u) / (sigma * sigma * sigma);

        // --------------------------------------------------------------
        // Scores
        // --------------------------------------------------------------
        if (pos) {
            if (req_scores & PARAM_MU)    s_mu[i]    = (y - 1.0) / mu + (Kz1 - sigma * Kt1 - y * sigma) / opx;
            if (req_scores & PARAM_SIGMA) s_sigma[i] = T1 * l0_s + za_Ds(y, mu, sigma);
            if (req_scores & PARAM_NU)    s_nu[i]    = -1.0 / (1.0 - nu);
        } else if (inside) {
            if (req_scores & PARAM_NU)    s_nu[i]    = 1.0 / nu;
        }

        // Nothing else to do if no hessian is requested
        if (req_hessian == PARAM_NONE) continue;

        // --------------------------------------------------------------
        // Hessian
        // --------------------------------------------------------------
        // Cross-derivatives with nu are 0 (outputs initialized with 0)
        if (expected) {
            double EY = mu * T1;  // zero-truncated mean (mu:sigma, sigma:sigma)
            if (req_hessian & PARAM_MU_MU) {
                double EYm1 = expm1(log1p(-z * Kz1) - log1p(log1pmx(x) / x));  // E[Y] - 1
                h_mu_mu[i] = (1.0 - nu) * (-EYm1 / (mu * mu) +
                    (Kz2 - sigma * Kz1 - sigma * sigma * (Kt2 - Kt1) + (1.0 + EYm1) * sigma * sigma) / (opx * opx));
            }
            if (req_hessian & PARAM_MU_SIGMA)
                h_mu_sigma[i] = (1.0 - nu) * (T2 * l0_mu * l0_s + T1 * l0_mus - EY / (opx * opx));
            if (req_hessian & PARAM_SIGMA_SIGMA)
                h_sigma_sigma[i] = (1.0 - nu) * (T2 * l0_s * l0_s + T1 * l0_ss - za_EJ(mu, sigma) + EY * mu * mu / (opx * opx));
            if (req_hessian & PARAM_NU_NU)
                h_nu_nu[i] = -1.0 / (nu * (1.0 - nu));
        } else if (pos) {
            if (req_hessian & PARAM_MU_MU)
                h_mu_mu[i] = -(y - 1.0) / (mu * mu) +
                    (Kz2 - sigma * Kz1 - sigma * sigma * (Kt2 - Kt1) + y * sigma * sigma) / (opx * opx);
            if (req_hessian & PARAM_MU_SIGMA)
                h_mu_sigma[i] = T2 * l0_mu * l0_s + T1 * l0_mus - y / (opx * opx);
            if (req_hessian & PARAM_SIGMA_SIGMA)
                h_sigma_sigma[i] = T2 * l0_s * l0_s + T1 * l0_ss - za_J(y, sigma) + y * mu * mu / (opx * opx);
            if (req_hessian & PARAM_NU_NU)
                h_nu_nu[i] = -1.0 / ((1.0 - nu) * (1.0 - nu));
        } else if (inside) {
            if (req_hessian & PARAM_NU_NU)
                h_nu_nu[i] = -1.0 / (nu * nu);
        }
    }

    return R_NilValue;
}
