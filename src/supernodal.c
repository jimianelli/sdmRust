#include <Matrix/stubs.c>
#include <R.h>
#include <Rinternals.h>
#include <stdlib.h>
#include <string.h>

/* The protected R list holds the compressed lower triangle and the mapping
   from its entries to Rust's filled Hessian. The numeric workspace belongs
   to this objective. Only the numeric values change between Newton steps. */
typedef struct {
  cholmod_common common;
  cholmod_sparse h;
  cholmod_factor *factor;
  int *slots;
  size_t envelope;
} workspace;

static void finish(SEXP xp) {
  workspace *w = R_ExternalPtrAddr(xp);
  if (!w)
    return;
  M_cholmod_free_factor(&w->factor, &w->common);
  M_cholmod_finish(&w->common);
  free(w->h.x);
  free(w);
  R_ClearExternalPtr(xp);
}

static void initialize(SEXP xp) {
  SEXP graph = R_ExternalPtrProtected(xp);
  if (TYPEOF(graph) != VECSXP || XLENGTH(graph) != 4)
    Rf_error("Invalid Newton graph");
  SEXP p = VECTOR_ELT(graph, 0), i = VECTOR_ELT(graph, 1),
       slots = VECTOR_ELT(graph, 2);
  int nz = Rf_asInteger(VECTOR_ELT(graph, 3));
  if (TYPEOF(p) != INTSXP || TYPEOF(i) != INTSXP || TYPEOF(slots) != INTSXP ||
      LENGTH(p) < 2 || LENGTH(i) != LENGTH(slots) || nz < LENGTH(i))
    Rf_error("Invalid Newton pattern");
  int n = LENGTH(p) - 1, nnz = LENGTH(i);
  int *cp = INTEGER(p), *ri = INTEGER(i), *map = INTEGER(slots);
  if (cp[0] != 0 || cp[n] != nnz)
    Rf_error("Invalid Newton columns");
  for (int j = 0; j < n; j++) {
    if (cp[j] >= cp[j + 1] || cp[j + 1] > nnz || ri[cp[j]] != j)
      Rf_error("Invalid Newton diagonal");
    for (int k = cp[j]; k < cp[j + 1]; k++)
      if (ri[k] >= n || (k > cp[j] && ri[k] <= ri[k - 1]) || map[k] < 0 ||
          map[k] >= nz)
        Rf_error("Invalid Newton entry");
  }
  workspace *w = calloc(1, sizeof(*w));
  if (!w)
    Rf_error("Could not allocate Newton workspace");
  if (!M_cholmod_start(&w->common)) {
    free(w);
    Rf_error("CHOLMOD start failed");
  }
  R_SetExternalPtrAddr(xp, w);
  R_RegisterCFinalizerEx(xp, finish, TRUE);
  w->common.supernodal = CHOLMOD_SUPERNODAL;
  w->common.nmethods = 1;
  w->common.method[0].ordering = CHOLMOD_NATURAL;
  w->common.postorder = 0; /* input already uses the Rust permutation */
  w->common.error_handler =
      NULL; /* communicate failure through the Rust result */
  w->common.print = 0;
  w->slots = map;
  w->envelope = nz;
  w->h = (cholmod_sparse){.nrow = n,
                          .ncol = n,
                          .nzmax = nnz,
                          .p = cp,
                          .i = ri,
                          .stype = -1,
                          .itype = CHOLMOD_INT,
                          .xtype = CHOLMOD_REAL,
                          .dtype = CHOLMOD_DOUBLE,
                          .sorted = 1,
                          .packed = 1};
  w->h.x = calloc(nnz, sizeof(double));
  if (w->h.x)
    w->factor = M_cholmod_analyze(&w->h, &w->common);
  if (!w->factor || !w->factor->is_super) {
    finish(xp);
    Rf_error("CHOLMOD supernodal symbolic analysis failed");
  }
}

SEXP sdm_super_prepare(SEXP graph) {
  SEXP xp =
      PROTECT(R_MakeExternalPtr(NULL, Rf_install("sdmRust_newton"), graph));
  initialize(xp);
  UNPROTECT(1);
  return xp;
}

static int newton_step(void *context, const double *h, double *rhs, size_t nz,
                       size_t n) {
  workspace *w = context;
  if (n != w->h.ncol || nz != w->envelope)
    return 0;
  double *x = w->h.x;
  for (size_t k = 0; k < w->h.nzmax; k++)
    x[k] = h[w->slots[k]];
  if (!M_cholmod_factorize(&w->h, w->factor, &w->common) ||
      w->common.status != CHOLMOD_OK || w->factor->minor != n)
    return 0;
  cholmod_dense b = {.nrow = n,
                     .ncol = 1,
                     .nzmax = n,
                     .d = n,
                     .x = rhs,
                     .xtype = CHOLMOD_REAL,
                     .dtype = CHOLMOD_DOUBLE};
  cholmod_dense *sol = M_cholmod_solve(CHOLMOD_A, w->factor, &b, &w->common);
  if (!sol)
    return 0;
  memcpy(rhs, sol->x, n * sizeof(double));
  M_cholmod_free_dense(&sol, &w->common);
  return 1;
}

typedef int (*step_fn)(void *, const double *, double *, size_t, size_t);
extern void sdm_ar1_step(int *, int *, double *, double *, double *, int *,
                         int *, int *, double *, double *, double *, void *,
                         step_fn);

/* Same read-only packed inputs as sdm_ar1_fast. Return fresh outputs so an
   R caller can never observe mutation of a shared vector. */
SEXP sdm_ar1_eval(SEXP xp, SEXP args) {
  workspace *w = NULL;
  if (TYPEOF(args) != VECSXP || XLENGTH(args) != 11)
    Rf_error("Invalid AR(1) arguments");
  if (xp != R_NilValue) {
    if (TYPEOF(xp) != EXTPTRSXP ||
        R_ExternalPtrTag(xp) != Rf_install("sdmRust_newton"))
      Rf_error("Invalid supernodal workspace");
    if (!R_ExternalPtrAddr(xp))
      initialize(xp); /* restored from saveRDS */
    w = R_ExternalPtrAddr(xp);
  }
  const int types[] = {INTSXP, INTSXP, REALSXP, REALSXP, REALSXP, INTSXP,
                       INTSXP, INTSXP, REALSXP, REALSXP, REALSXP};
  for (int j = 0; j < 11; j++)
    if (TYPEOF(VECTOR_ELT(args, j)) != types[j])
      Rf_error("Invalid Newton buffer type");
  if (XLENGTH(VECTOR_ELT(args, 0)) != 9 || XLENGTH(VECTOR_ELT(args, 6)) != 6)
    Rf_error("Invalid Newton dimensions");
  int *dm = INTEGER(VECTOR_ELT(args, 0)), *ctl = INTEGER(VECTOR_ELT(args, 6));
  R_xlen_t k = (R_xlen_t)dm[2] + 5 + dm[3];
  if (k <= 0 || k > 16 || dm[1] <= 0 || ctl[2] <= 0 ||
      XLENGTH(VECTOR_ELT(args, 1)) != dm[7] ||
      XLENGTH(VECTOR_ELT(args, 2)) != dm[8] ||
      XLENGTH(VECTOR_ELT(args, 3)) != k ||
      XLENGTH(VECTOR_ELT(args, 7)) != 3 * (R_xlen_t)ctl[2] + 2 ||
      XLENGTH(VECTOR_ELT(args, 8)) != 3 * (R_xlen_t)ctl[2] ||
      XLENGTH(VECTOR_ELT(args, 9)) != (ctl[3] ? dm[1] : 1))
    Rf_error("Invalid Newton buffer length");
  SEXP out = PROTECT(Rf_allocVector(REALSXP, k + 3 + dm[1]));
  SEXP prof = PROTECT(Rf_allocVector(REALSXP, 9));
  int status = 1;
  sdm_ar1_step(dm, INTEGER(VECTOR_ELT(args, 1)), REAL(VECTOR_ELT(args, 2)),
               REAL(VECTOR_ELT(args, 3)), REAL(out), &status, ctl,
               INTEGER(VECTOR_ELT(args, 7)), REAL(VECTOR_ELT(args, 8)),
               REAL(VECTOR_ELT(args, 9)), REAL(prof), w,
               w ? newton_step : NULL);
  if (status)
    Rf_error("AR(1) Laplace mode or likelihood evaluation failed");
  const char *names[] = {"out", "profile", "status", ""};
  SEXP ans = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(ans, 0, out);
  SET_VECTOR_ELT(ans, 1, prof);
  SET_VECTOR_ELT(ans, 2, Rf_ScalarInteger(status));
  UNPROTECT(3);
  return ans;
}
