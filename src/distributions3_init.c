#define USE_FC_LEN_T
#include <R.h>
#include <Rinternals.h>
#include <stdlib.h> // for NULL
#include <stdbool.h> // for boolean values (true/false)
#include <R_ext/Rdynload.h>

#include "distributions3.h"

SEXP c_CRPS_numeric(SEXP, SEXP, SEXP, SEXP, SEXP);

/* Helper functions used for 2d interpolation and numeric integration */
double interpolate_linear(double xlo, double xhi, double ylo, double yhi, double x);
double integrate_2d(double xlo, double xhi, double ylo, double yhi, double x);

/* Functions calculating numeric moments */
SEXP c_moments_numeric(SEXP p, SEXP q, SEXP dim, SEXP discrete, SEXP whatint);
double c_moments_calculate_trapezoidal(int i, double* p, double* q, int* dim, int what);
double c_moments_calculate_discrete(int i,    double* p, double* q, int* dim, int what);

/* dpq functions for the SinhArcsinh distribution */
SEXP c_psinharcsinh(SEXP N, SEXP q, SEXP mu, SEXP sigma, SEXP nu, SEXP tau, SEXP lower_tail, SEXP log_p, SEXP ncores);
SEXP c_dsinharcsinh(SEXP N, SEXP x, SEXP mu, SEXP sigma, SEXP nu, SEXP tau, SEXP ret_log, SEXP ncores);
SEXP c_qsinharcsinh(SEXP N, SEXP p, SEXP mu, SEXP sigma, SEXP nu, SEXP tau, SEXP lower_tail, SEXP log_p, SEXP cores);
double local_zeroin(double ax, double bx, double (*f)(double x, void *info), void *info, double tol);

/* functions for ZIPoisson, ZTPoisson, and HurdlePoisson */
SEXP c_deriv_ZIPoisson(SEXP x_sexp, SEXP params_sexp, SEXP score_sexp, SEXP hessian_sexp, SEXP expected_sexp, SEXP ncores);
SEXP c_deriv_ZTPoisson(SEXP x_sexp, SEXP params_sexp, SEXP score_sexp, SEXP hessian_sexp, SEXP expected_sexp, SEXP ncores);
SEXP c_deriv_HurdlePoisson(SEXP x_sexp, SEXP params_sexp, SEXP score_sexp, SEXP hessian_sexp, SEXP expected_sexp, SEXP ncores);

/* score and hessian for SinhArcsinh */
SEXP c_deriv_SinhArcsinh(SEXP x_sexp, SEXP params_sexp, SEXP score_sexp, SEXP hessian_sexp, SEXP expected_sexp, SEXP ncores);

/* d/p/q for SinhArcsinhR and SinhArcsinhR2 (SHASHo parametrization) */
SEXP c_dsinharcsinhr(SEXP x, SEXP mu, SEXP sigma, SEXP nu, SEXP tau, SEXP ret_log, SEXP ncores);
SEXP c_psinharcsinhr(SEXP q, SEXP mu, SEXP sigma, SEXP nu, SEXP tau, SEXP lower_tail, SEXP log_p, SEXP ncores);
SEXP c_qsinharcsinhr(SEXP p, SEXP mu, SEXP sigma, SEXP nu, SEXP tau, SEXP lower_tail, SEXP log_p, SEXP ncores);

/* score and hessian for SinhArcsinhR (SHASHo) and SinhArcsinhR2 (SHASHo2) */
SEXP c_deriv_SinhArcsinhR(SEXP x_sexp, SEXP params_sexp, SEXP score_sexp, SEXP hessian_sexp, SEXP expected_sexp, SEXP ncores);
SEXP c_deriv_SinhArcsinhR2(SEXP x_sexp, SEXP params_sexp, SEXP score_sexp, SEXP hessian_sexp, SEXP expected_sexp, SEXP ncores);

/* d/p/q/r functions and score/hessian for the Tweedie distribution */
SEXP c_dtweediex(SEXP x, SEXP mu, SEXP phi, SEXP power, SEXP give_log);
SEXP c_ptweediex(SEXP q, SEXP mu, SEXP phi, SEXP power, SEXP lower_tail, SEXP log_p);
SEXP c_qtweediex(SEXP p, SEXP mu, SEXP phi, SEXP power, SEXP lower_tail, SEXP log_p);
SEXP c_rtweediex(SEXP mu, SEXP phi, SEXP power);
SEXP c_deriv_TweedieX(SEXP x_sexp, SEXP params_sexp, SEXP score_sexp, SEXP hessian_sexp, SEXP expected_sexp, SEXP ncores);

/* d/p/q functions and score/hessian for the zero-adjusted negative binomial distribution */
SEXP c_dzanegbin(SEXP x, SEXP mu, SEXP sigma, SEXP nu, SEXP give_log);
SEXP c_pzanegbin(SEXP q, SEXP mu, SEXP sigma, SEXP nu, SEXP lower_tail, SEXP log_p);
SEXP c_qzanegbin(SEXP p, SEXP mu, SEXP sigma, SEXP nu, SEXP lower_tail, SEXP log_p);
SEXP c_deriv_ZANegativeBinomial(SEXP x_sexp, SEXP params_sexp, SEXP score_sexp, SEXP hessian_sexp, SEXP expected_sexp, SEXP ncores);

static R_CallMethodDef CallEntries[] = {
  {"c_CRPS_numeric", (DL_FUNC) &c_CRPS_numeric, 5},
  {"c_moments_numeric", (DL_FUNC) &c_moments_numeric, 5},
  {"c_psinharcsinh", (DL_FUNC) &c_psinharcsinh, 9},
  {"c_dsinharcsinh", (DL_FUNC) &c_dsinharcsinh, 8},
  {"c_qsinharcsinh", (DL_FUNC) &c_qsinharcsinh, 9},

  {"c_deriv_ZIPoisson", (DL_FUNC) &c_deriv_ZIPoisson, 6},
  {"c_deriv_ZTPoisson", (DL_FUNC) &c_deriv_ZTPoisson, 6},
  {"c_deriv_HurdlePoisson", (DL_FUNC) &c_deriv_HurdlePoisson, 6},
  {"c_deriv_SinhArcsinh", (DL_FUNC) &c_deriv_SinhArcsinh, 6},
  {"c_dsinharcsinhr", (DL_FUNC) &c_dsinharcsinhr, 7},
  {"c_psinharcsinhr", (DL_FUNC) &c_psinharcsinhr, 8},
  {"c_qsinharcsinhr", (DL_FUNC) &c_qsinharcsinhr, 8},
  {"c_deriv_SinhArcsinhR", (DL_FUNC) &c_deriv_SinhArcsinhR, 6},
  {"c_deriv_SinhArcsinhR2", (DL_FUNC) &c_deriv_SinhArcsinhR2, 6},

  {"c_dtweediex", (DL_FUNC) &c_dtweediex, 5},
  {"c_ptweediex", (DL_FUNC) &c_ptweediex, 6},
  {"c_qtweediex", (DL_FUNC) &c_qtweediex, 6},
  {"c_rtweediex", (DL_FUNC) &c_rtweediex, 3},
  {"c_deriv_TweedieX", (DL_FUNC) &c_deriv_TweedieX, 6},

  {"c_dzanegbin", (DL_FUNC) &c_dzanegbin, 5},
  {"c_pzanegbin", (DL_FUNC) &c_pzanegbin, 6},
  {"c_qzanegbin", (DL_FUNC) &c_qzanegbin, 6},
  {"c_deriv_ZANegativeBinomial", (DL_FUNC) &c_deriv_ZANegativeBinomial, 6},
  {NULL, NULL, 0}
};

void R_init_distributions3(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}


