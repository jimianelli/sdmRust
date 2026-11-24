#include <R.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

extern void sdm_binomial(double*,double*,int*,int*,double*,double*,int*);
extern void sdm_spatial(double*,int*,int*,int*,int*,double*,double*,int*);
extern void sdm_spatial_sparse(double*,int*,int*,int*,int*,int*,int*,int*,double*,double*,int*);
extern void sdm_gaussian_laplace(int*,int*,double*,double*,double*,int*);
extern void sdm_tweedie(int*,int*,double*,double*,double*,int*);
extern void sdm_tweedie_ar1(int*,int*,double*,double*,double*,int*);
extern void sdm_tweedie_density(double*,double*,double*,double*,double*,int*);
extern void sdm_ar1_fast(int*,int*,double*,double*,double*,int*,int*,int*,double*,double*,double*);
static const R_CMethodDef methods[] = {
  {"sdm_ar1_fast", (DL_FUNC) &sdm_ar1_fast, 11, NULL},
  {"sdm_binomial", (DL_FUNC) &sdm_binomial, 7, NULL},
  {"sdm_spatial", (DL_FUNC) &sdm_spatial, 8, NULL},
  {"sdm_spatial_sparse", (DL_FUNC) &sdm_spatial_sparse, 11, NULL},
  {"sdm_gaussian_laplace", (DL_FUNC) &sdm_gaussian_laplace, 6, NULL},
  {"sdm_tweedie", (DL_FUNC) &sdm_tweedie, 6, NULL},
  {"sdm_tweedie_ar1", (DL_FUNC) &sdm_tweedie_ar1, 6, NULL},
  {"sdm_tweedie_density", (DL_FUNC) &sdm_tweedie_density, 6, NULL},
  {NULL, NULL, 0, NULL}
};
void attribute_visible R_init_sdmRust(DllInfo *dll) {
  R_registerRoutines(dll, methods, NULL, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
