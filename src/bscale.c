/*
 * blockqr: column centering and scaling with the exact arithmetic of
 * base::scale.default (src/library/base/R/scale.R, R Core Team, GPL >= 2):
 * x - center, then sum(v^2) over non-NA entries accumulated in long double
 * (as R's sum() does), sqrt(sum / max(1, n - 1)), then x / scale. One pass
 * per column instead of sweep()/apply() temporaries.
 */
#include <R.h>
#include <Rinternals.h>
#include <math.h>

typedef long double LDOUBLE;

/* x: double matrix; center: double vector or NULL; scale: double vector
 * or NULL; doscale: compute the scale. Returns list(x, scale). */
SEXP C_bscale(SEXP x, SEXP center, SEXP scale, SEXP doscale)
{
    int n = nrows(x), nc = ncols(x), comp = asLogical(doscale);
    SEXP out = PROTECT(allocMatrix(REALSXP, n, nc));
    SEXP sc = PROTECT(allocVector(REALSXP, comp ? nc : 0));
    const double *rx = REAL(x);
    const double *cen = isNull(center) ? NULL : REAL(center);
    const double *gs = isNull(scale) ? NULL : REAL(scale);
    double *ro = REAL(out);
    for (int j = 0; j < nc; j++) {
	const double *xx = rx + (size_t) j * n;
	double *o = ro + (size_t) j * n;
	if (cen) {
	    double c = cen[j];
	    for (int i = 0; i < n; i++) o[i] = xx[i] - c;
	} else if (o != xx) {
	    for (int i = 0; i < n; i++) o[i] = xx[i];
	}
	double s;
	if (comp) {
	    LDOUBLE sum = 0.;
	    int cnt = 0;
	    for (int i = 0; i < n; i++)
		if (!ISNAN(o[i])) {
		    /* round v^2 to double before adding, as R does; the
		     * volatile stops the compiler fusing it into an FMA */
		    volatile double v2 = o[i] * o[i];
		    sum += v2; cnt++;
		}
	    double den = cnt - 1 > 1 ? (double) (cnt - 1) : 1.0;
	    s = sqrt((double) sum / den);
	    REAL(sc)[j] = s;
	} else if (gs) {
	    s = gs[j];
	} else continue;
	for (int i = 0; i < n; i++) o[i] = o[i] / s;
    }
    SEXP res = PROTECT(allocVector(VECSXP, 2));
    SET_VECTOR_ELT(res, 0, out);
    SET_VECTOR_ELT(res, 1, sc);
    UNPROTECT(3);
    return res;
}
