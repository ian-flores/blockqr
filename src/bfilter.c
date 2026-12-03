/*
 * blockqr: convolution filters with the semantics of stats::filter
 * (method = "convolution"; src/library/stats/src/filter.c, R Core Team,
 * GPL >= 2). Each output keeps base R's summation order over the filter
 * coefficients; the speed comes from computing a block of outputs at once
 * (the inner loop runs over outputs and vectorizes), from finding windows
 * that contain NA/NaN with a prefix count instead of a branch per term, and
 * from OpenMP threads where available.
 */
#include <R.h>
#include <Rinternals.h>
#include <stdlib.h>
#ifdef _OPENMP
# include <omp.h>
#endif

#define TILE 256

SEXP C_bfilter(SEXP sx, SEXP sf, SEXP ssides, SEXP scirc, SEXP sthreads)
{
    R_xlen_t n = XLENGTH(sx), nf = XLENGTH(sf);
    int sides = asInteger(ssides), circ = asLogical(scirc);
    int nthreads = asInteger(sthreads);
    if (nthreads == NA_INTEGER || nthreads < 1) nthreads = 1;
    const double *x = REAL(sx), *f = REAL(sf);
    R_xlen_t nshift = sides == 2 ? nf / 2 : 0;
    SEXP ans = PROTECT(allocVector(REALSXP, n));
    double *out = REAL(ans);
    if (n == 0 || nf == 0) {
	for (R_xlen_t i = 0; i < n; i++) out[i] = 0.;
	UNPROTECT(1);
	return ans;
    }
    /* extended series: out[i] = sum_j f[j] * xe[i + nf - 1 - j], where
     * xe[t] = x[t + nshift - (nf - 1)] (wrapped if circular); positions
     * outside the series or holding NA/NaN are "bad" and set to 0 */
    R_xlen_t ne = n + nf - 1;
    double *xe = (double *) R_alloc(ne, sizeof(double));
    int *cb = (int *) R_alloc(ne + 1, sizeof(int));   /* prefix bad count */
    cb[0] = 0;
    for (R_xlen_t t = 0; t < ne; t++) {
	R_xlen_t k = t + nshift - (nf - 1);
	int bad = 0;
	double v = 0.;
	if (circ) {
	    k %= n; if (k < 0) k += n;
	    v = x[k];
	} else if (k < 0 || k >= n) bad = 1;
	else v = x[k];
	if (!bad && ISNAN(v)) bad = 1;
	xe[t] = bad ? 0. : v;
	cb[t + 1] = cb[t] + bad;
    }
    R_xlen_t ntiles = (n + TILE - 1) / TILE;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static)
#endif
    for (R_xlen_t tt = 0; tt < ntiles; tt++) {
	R_xlen_t i0 = tt * TILE, i1 = i0 + TILE < n ? i0 + TILE : n;
	int len = (int) (i1 - i0);
	double z[TILE];
	for (int b = 0; b < len; b++) z[b] = 0.;
	for (R_xlen_t j = 0; j < nf; j++) {
	    double fj = f[j];
	    const double *xs = xe + i0 + nf - 1 - j;
	    for (int b = 0; b < len; b++) z[b] += fj * xs[b];
	}
	for (int b = 0; b < len; b++) {
	    R_xlen_t i = i0 + b;
	    out[i] = (cb[i + nf] - cb[i] > 0) ? NA_REAL : z[b];
	}
    }
    UNPROTECT(1);
    return ans;
}
