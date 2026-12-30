// Ensure the header file is only included once during compilation
#pragma once

/* Shared Tweedie kernels (implemented in c_TweedieX.c), used by the
 * d/p/q/r entry points (c_TweedieX.c) and by score/hessian (deriv_TweedieX.c).
 *
 * Parametrization: mean mu, dispersion phi > 0, power index p (p = 0 or
 * p >= 1), and mu > 0 unless p = 0.
 */

/* 1 if (mu, phi, power) is a valid parameter set, 0 otherwise */
int tw_valid(double mu, double phi, double power);

/* Log density of a single observation (valid parameters, non-NaN y) */
double tw_logd1(double y, double mu, double phi, double power);

/* First and second derivative of log a(y, phi) with respect to phi, where
 * log f = (y theta - kappa) / phi + log a(y, phi). Valid parameters and y
 * inside the support (y > 0, or y = 0 for 1 < power < 2). Returns 0 if not
 * available (power = 1: the support depends on phi), 1 otherwise. */
int tw_dloga_dphi(double y, double mu, double phi, double power, double *d1, double *d2);

/* Canonical parameter theta(mu) and cumulant function kappa(theta(mu)) */
void tw_theta_kappa(double mu, double power, double *theta, double *kappa);
