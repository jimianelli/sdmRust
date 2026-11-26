#include <limits.h>
#include <Rinternals.h>

extern int sdm_index_calc(const int *, const int *, const double *, const double *,
  const double *, const int *, const int *, const double *, const int *,
  const double *, int, int, int, int, double *);

SEXP sdm_index_report(SEXP args) {
  enum { DIMS, PACKED_INDEX, DATA, THETA, MODE, ROW_PTR, COLUMN, BASIS,
         YEAR, AREA, CONTROL, NARGS };
  const int types[NARGS] = {INTSXP, INTSXP, REALSXP, REALSXP, REALSXP, INTSXP,
                            INTSXP, REALSXP, INTSXP, REALSXP, INTSXP};
  if (TYPEOF(args) != VECSXP || XLENGTH(args) != NARGS)
    Rf_error("Invalid index inputs");

  SEXP a[NARGS];
  for (int j = 0; j < NARGS; ++j) {
    a[j] = VECTOR_ELT(args, j);
    if (TYPEOF(a[j]) != types[j] || XLENGTH(a[j]) > INT_MAX)
      Rf_error("Invalid index input type or length");
  }
  if (LENGTH(a[DIMS]) != 9 || LENGTH(a[CONTROL]) != 2)
    Rf_error("Invalid index dimensions");

  const int *dm = INTEGER(a[DIMS]), *control = INTEGER(a[CONTROL]);
  const int n = LENGTH(a[YEAR]), nv = LENGTH(a[COLUMN]), ny = control[0];
  if (n < 1 || n == INT_MAX || ny < 1 || ny > n ||
      dm[1] < 1 || dm[2] != 1 || dm[3] != 0 ||
      LENGTH(a[PACKED_INDEX]) != dm[7] || LENGTH(a[DATA]) != dm[8] ||
      LENGTH(a[THETA]) != 6 || LENGTH(a[MODE]) != dm[1] ||
      LENGTH(a[ROW_PTR]) != n + 1 || LENGTH(a[BASIS]) != nv ||
      LENGTH(a[AREA]) != n || (control[1] != 0 && control[1] != 1))
    Rf_error("Invalid index array lengths");

  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, 9, ny));
  if (sdm_index_calc(dm, INTEGER(a[PACKED_INDEX]), REAL(a[DATA]), REAL(a[THETA]),
        REAL(a[MODE]), INTEGER(a[ROW_PTR]), INTEGER(a[COLUMN]), REAL(a[BASIS]),
        INTEGER(a[YEAR]), REAL(a[AREA]), n, nv, ny, control[1], REAL(out)))
    Rf_error("Invalid annual projection or nonfinite index calculation");
  UNPROTECT(1);
  return out;
}
