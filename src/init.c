#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

SEXP C_bqr(SEXP, SEXP, SEXP, SEXP);
SEXP C_bqr_qy(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_bqr_lmfit(SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
    {"C_bqr", (DL_FUNC) &C_bqr, 4},
    {"C_bqr_qy", (DL_FUNC) &C_bqr_qy, 6},
    {"C_bqr_lmfit", (DL_FUNC) &C_bqr_lmfit, 4},
    {NULL, NULL, 0}
};

void R_init_blockqr(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
