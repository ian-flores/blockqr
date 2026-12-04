#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

SEXP C_bqr(SEXP, SEXP, SEXP, SEXP);
SEXP C_bqr_qy(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_bqr_lmfit(SEXP, SEXP, SEXP, SEXP);
SEXP C_bcov(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_bdist(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_has_openmp(void);
SEXP C_blas_threads(void);
SEXP C_bscale(SEXP, SEXP, SEXP, SEXP);
SEXP C_colrank(SEXP, SEXP);
SEXP C_bfilter(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_dist_probe(SEXP);
SEXP C_dist_set_mode(SEXP);
SEXP C_filter_probe(SEXP, SEXP);
SEXP C_filter_set_mode(SEXP);

static const R_CallMethodDef CallEntries[] = {
    {"C_bqr", (DL_FUNC) &C_bqr, 4},
    {"C_bqr_qy", (DL_FUNC) &C_bqr_qy, 6},
    {"C_bqr_lmfit", (DL_FUNC) &C_bqr_lmfit, 4},
    {"C_bcov", (DL_FUNC) &C_bcov, 6},
    {"C_bdist", (DL_FUNC) &C_bdist, 5},
    {"C_has_openmp", (DL_FUNC) &C_has_openmp, 0},
    {"C_blas_threads", (DL_FUNC) &C_blas_threads, 0},
    {"C_bscale", (DL_FUNC) &C_bscale, 4},
    {"C_colrank", (DL_FUNC) &C_colrank, 2},
    {"C_bfilter", (DL_FUNC) &C_bfilter, 5},
    {"C_dist_probe", (DL_FUNC) &C_dist_probe, 1},
    {"C_dist_set_mode", (DL_FUNC) &C_dist_set_mode, 1},
    {"C_filter_probe", (DL_FUNC) &C_filter_probe, 2},
    {"C_filter_set_mode", (DL_FUNC) &C_filter_set_mode, 1},
    {NULL, NULL, 0}
};

void R_init_blockqr(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
