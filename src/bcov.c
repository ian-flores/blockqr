/*
 * blockqr: Pearson covariance / correlation with the semantics of R's
 * stats C_cov / C_cor (src/library/stats/src/cov.c, R Core Team, GPL >= 2),
 * computed with level-3 BLAS (dsyrk / dgemm) on centred copies of the data
 * instead of one dot-product loop per pair of columns.
 *
 * use = 1 "all.obs", 2 "complete.obs", 3 "pairwise.complete.obs",
 *       4 "everything", 5 "na.or.complete"   (same codes as stats)
 *
 * Means use base R's two-pass refinement in long double. Column sums of
 * squares (variances, and the scales of correlations) are accumulated in
 * long double as in base R; only the cross products go through BLAS.
 *
 * Pairwise-complete observations: every pairwise sum is assembled from a
 * few matrix products of the zero-filled data and its missingness mask,
 * after shifting each column by its own mean (cor/cov are shift-invariant,
 * which keeps the one-pass formulas well conditioned). A pair whose
 * one-pass variance still loses too many digits is recomputed exactly with
 * base R's two-pass loop.
 */
#define USE_FC_LEN_T
#include <R.h>
#include <Rinternals.h>
#include <R_ext/BLAS.h>
#include <string.h>
#include <math.h>

#ifndef FCONE
# define FCONE
#endif

typedef long double LDOUBLE;

#define CLAMP(X) ((X) >= 1. ? 1. : ((X) <= -1. ? -1. : (X)))
/* one-pass pair sums are trusted while sum(x^2) <= COND * centred SS */
#define COND 1e3

/* a := t(A) %*% B, A is n x p, B is n x q, a is p x q (sym: A == B) */
static void xprod(int n, int p, int q, const double *A, const double *B,
		  double *a, int sym)
{
    const double one = 1.0, zero = 0.0;
    if (p == 0 || q == 0) return;
    if (n == 0) { memset(a, 0, sizeof(double) * (size_t) p * q); return; }
    if (sym) {
	F77_CALL(dsyrk)("U", "T", &p, &n, &one, A, &n, &zero, a, &p
			FCONE FCONE);
	for (int j = 0; j < p; j++)
	    for (int i = j + 1; i < p; i++)
		a[i + (size_t) j * p] = a[j + (size_t) i * p];
    } else {
	F77_CALL(dgemm)("T", "N", &p, &q, &n, &one, A, &n, B, &n, &zero,
			a, &p FCONE FCONE);
    }
}

/* base R's two-pass mean over rows with ind[k] != 0 (ind NULL: all) */
static double mean2(int n, const double *x, const int *ind, int nobs)
{
    LDOUBLE sum = 0., tmp;
    for (int k = 0; k < n; k++) if (!ind || ind[k]) sum += x[k];
    tmp = sum / nobs;
    if (R_FINITE((double) tmp)) {
	sum = 0.;
	for (int k = 0; k < n; k++) if (!ind || ind[k]) sum += (x[k] - tmp);
	tmp = tmp + sum / nobs;
    }
    return (double) tmp;
}

/* Centre the selected columns (use[j]) of x on the selected rows (ind),
 * packing them into out (nobs x ncol(out)); ss[j] = long double sum of
 * squares of the centred column. Returns the number of packed columns. */
static int centre(int n, int nc, const double *x, const int *ind, int nobs,
		  const int *skip, double *out, double *ss)
{
    int c = 0;
    for (int j = 0; j < nc; j++) {
	if (skip && skip[j]) continue;
	const double *xx = x + (size_t) j * n;
	double m = mean2(n, xx, ind, nobs);
	double *o = out + (size_t) c * nobs;
	LDOUBLE s = 0.;
	int r = 0;
	for (int k = 0; k < n; k++) {
	    if (ind && !ind[k]) continue;
	    double d = xx[k] - m;
	    o[r++] = d;
	    s += (LDOUBLE) d * d;
	}
	ss[c++] = (double) s;
    }
    return c;
}

/* everything / all.obs / complete / na.or.complete (not pairwise) */
static void cov_dense(int n, int ncx, int ncy, const double *x,
		      const double *y, const int *ind, int nobs,
		      const int *nax, const int *nay, double *ans,
		      int *sd_0, int cor)
{
    int sym = (y == NULL);
    if (sym) { ncy = ncx; nay = nax; }
    if (nobs <= 1) {
	for (size_t i = 0; i < (size_t) ncx * ncy; i++) ans[i] = NA_REAL;
	return;
    }
    double *xc = (double *) R_alloc((size_t) nobs * (ncx ? ncx : 1),
				    sizeof(double));
    double *sx = (double *) R_alloc(ncx ? ncx : 1, sizeof(double));
    int px = centre(n, ncx, x, ind, nobs, nax, xc, sx), py = px;
    double *yc = xc, *sy = sx;
    if (!sym) {
	yc = (double *) R_alloc((size_t) nobs * (ncy ? ncy : 1),
				sizeof(double));
	sy = (double *) R_alloc(ncy ? ncy : 1, sizeof(double));
	py = centre(n, ncy, y, ind, nobs, nay, yc, sy);
    }
    double *c = (double *) R_alloc((size_t) (px ? px : 1) * (py ? py : 1),
				   sizeof(double));
    xprod(nobs, px, py, xc, yc, c, sym);

    double n1 = nobs - 1;
    int a = 0;
    for (int i = 0; i < ncx; i++) {
	if (nax && nax[i]) {
	    for (int j = 0; j < ncy; j++) ans[i + (size_t) j * ncx] = NA_REAL;
	    continue;
	}
	int b = 0;
	for (int j = 0; j < ncy; j++) {
	    double *r = ans + i + (size_t) j * ncx;
	    if (nay && nay[j]) { *r = NA_REAL; continue; }
	    double v = (sym && a == b) ? sx[a] : c[a + (size_t) b * px];
	    v /= n1;
	    if (cor) {
		double dx = sqrt(sx[a] / n1), dy = sqrt(sy[b] / n1);
		if (dx == 0. || dy == 0.) { *sd_0 = 1; v = NA_REAL; }
		else { v /= (dx * dy); v = CLAMP(v); }
	    }
	    *r = v;
	    b++;
	}
	a++;
    }
    if (cor && sym)	/* base sets the whole diagonal to 1 */
	for (int i = 0; i < ncx; i++) ans[i + (size_t) i * ncx] = 1.0;
}

/* exact two-pass pairwise cov/cor for one pair (base COV_PAIRWISE_BODY) */
static double pair_exact(int n, const double *xx, const double *yy,
			 int *sd_0, int cor)
{
    LDOUBLE sum = 0., xmean = 0., ymean = 0., xsd = 0., ysd = 0.;
    int nobs = 0;
    for (int k = 0; k < n; k++)
	if (!(ISNAN(xx[k]) || ISNAN(yy[k]))) {
	    nobs++; xmean += xx[k]; ymean += yy[k];
	}
    if (nobs < 2) return NA_REAL;
    xmean /= nobs; ymean /= nobs;
    int n1 = nobs - 1;
    for (int k = 0; k < n; k++)
	if (!(ISNAN(xx[k]) || ISNAN(yy[k]))) {
	    LDOUBLE xm = xx[k] - xmean, ym = yy[k] - ymean;
	    sum += xm * ym;
	    if (cor) { xsd += xm * xm; ysd += ym * ym; }
	}
    if (cor) {
	if (xsd == 0. || ysd == 0.) { *sd_0 = 1; return NA_REAL; }
	xsd /= n1; ysd /= n1; sum /= n1;
	sum /= (sqrtl(xsd) * sqrtl(ysd));
	return (double) CLAMP(sum);
    }
    return (double) (sum / n1);
}

/* shifted, zero-filled copy z, its square z2 and the 0/1 mask m */
static void pw_prep(int n, int nc, const double *x, double *z, double *z2,
		    double *m)
{
    for (int j = 0; j < nc; j++) {
	const double *xx = x + (size_t) j * n;
	size_t o = (size_t) j * n;
	LDOUBLE s = 0.;
	int cnt = 0;
	for (int k = 0; k < n; k++) if (!ISNAN(xx[k])) { s += xx[k]; cnt++; }
	double mu = cnt ? (double) (s / cnt) : 0.;
	if (!R_FINITE(mu)) mu = 0.;
	for (int k = 0; k < n; k++) {
	    if (ISNAN(xx[k])) { z[o + k] = 0.; z2[o + k] = 0.; m[o + k] = 0.; }
	    else {
		double d = xx[k] - mu;
		z[o + k] = d; z2[o + k] = d * d; m[o + k] = 1.;
	    }
	}
    }
}

static void cov_pairwise(int n, int ncx, int ncy, const double *x,
			 const double *y, double *ans, int *sd_0, int cor)
{
    int sym = (y == NULL);
    if (sym) { ncy = ncx; y = x; }
    if (ncx == 0 || ncy == 0) return;
    size_t nx = (size_t) n * ncx, ny = (size_t) n * ncy;
    double *zx = (double *) R_alloc(3 * nx, sizeof(double));
    double *z2x = zx + nx, *mx = zx + 2 * nx;
    pw_prep(n, ncx, x, zx, z2x, mx);
    double *zy = zx, *z2y = z2x, *my = mx;
    if (!sym) {
	zy = (double *) R_alloc(3 * ny, sizeof(double));
	z2y = zy + ny; my = zy + 2 * ny;
	pw_prep(n, ncy, y, zy, z2y, my);
    }
    size_t pq = (size_t) ncx * ncy;
    double *nn = (double *) R_alloc(5 * pq, sizeof(double));
    double *sxy = nn + pq;	/* sum x_i y_j          */
    double *sx = nn + 2 * pq;	/* sum x_i over pair    */
    double *sy = nn + 3 * pq;	/* sum y_j over pair    */
    double *sxx = nn + 4 * pq;	/* sum x_i^2 over pair  */
    double *syy = (double *) R_alloc(pq, sizeof(double));
    xprod(n, ncx, ncy, mx, my, nn, sym);
    xprod(n, ncx, ncy, zx, zy, sxy, sym);
    xprod(n, ncx, ncy, zx, my, sx, 0);
    xprod(n, ncx, ncy, z2x, my, sxx, 0);
    /* sy[i,j] = sum y_j over rows where x_i is observed = (t(m_x) z_y) */
    xprod(n, ncx, ncy, mx, zy, sy, 0);
    xprod(n, ncx, ncy, mx, z2y, syy, 0);

    for (int j = 0; j < ncy; j++) {
	R_CheckUserInterrupt();
	for (int i = 0; i < ncx; i++) {
	    size_t ij = i + (size_t) j * ncx;
	    if (sym && i > j) break;	/* lower triangle mirrored below */
	    double cnt = nn[ij];
	    if (cnt < 2) { ans[ij] = NA_REAL; continue; }
	    double vx = sxx[ij] - sx[ij] * sx[ij] / cnt;
	    double vy = syy[ij] - sy[ij] * sy[ij] / cnt;
	    int ok = R_FINITE(sxy[ij]) && R_FINITE(sxx[ij]) &&
		R_FINITE(syy[ij]) &&
		vx > 0. && vy > 0. &&
		sxx[ij] <= COND * vx && syy[ij] <= COND * vy;
	    if (!ok) {
		ans[ij] = pair_exact(n, x + (size_t) i * n, y + (size_t) j * n,
				     sd_0, cor);
		continue;
	    }
	    double c = sxy[ij] - sx[ij] * sy[ij] / cnt;
	    double n1 = cnt - 1;
	    if (cor) {
		double r = (c / n1) / (sqrt(vx / n1) * sqrt(vy / n1));
		ans[ij] = CLAMP(r);
	    } else
		ans[ij] = c / n1;
	}
	if (sym)
	    for (int i = 0; i < j; i++)
		ans[j + (size_t) i * ncx] = ans[i + (size_t) j * ncx];
    }
}

static void find_na(int n, int nc, const double *x, int *has)
{
    for (int j = 0; j < nc; j++) {
	const double *z = x + (size_t) j * n;
	has[j] = 0;
	for (int k = 0; k < n; k++) if (ISNAN(z[k])) { has[j] = 1; break; }
    }
}

static void complete(int n, int nc, const double *x, int *ind, int na_fail)
{
    for (int j = 0; j < nc; j++) {
	const double *z = x + (size_t) j * n;
	for (int k = 0; k < n; k++)
	    if (ISNAN(z[k])) {
		if (na_fail) error("missing observations in cov/cor");
		ind[k] = 0;
	    }
    }
}

SEXP C_bcov(SEXP x, SEXP y, SEXP na_method, SEXP scor)
{
    SEXP ans;
    int ansmat, n, ncx, ncy, nprotect = 1, cor = asLogical(scor);
    int na_fail = 0, everything = 0, empty_err = 1, pair = 0, sd_0 = 0;

    if (isNull(x)) error("'x' is NULL");
    if (isFactor(x))
	error("Calling var(x) on a factor x is defunct.\n  Use something like 'all(duplicated(x)[-1L])' to test for a constant vector.");
    x = PROTECT(coerceVector(x, REALSXP));
    if ((ansmat = isMatrix(x))) { n = nrows(x); ncx = ncols(x); }
    else { n = length(x); ncx = 1; }
    if (isNull(y)) ncy = ncx;
    else {
	if (isFactor(y))
	    error("Calling var(x) on a factor x is defunct.\n  Use something like 'all(duplicated(x)[-1L])' to test for a constant vector.");
	y = PROTECT(coerceVector(y, REALSXP)); nprotect++;
	if (isMatrix(y)) {
	    if (nrows(y) != n) error("incompatible dimensions");
	    ncy = ncols(y); ansmat = 1;
	} else {
	    if (length(y) != n) error("incompatible dimensions");
	    ncy = 1;
	}
    }
    switch (asInteger(na_method)) {
    case 1: na_fail = 1; break;
    case 2: if (!LENGTH(x)) error("no complete element pairs"); break;
    case 3: pair = 1; break;
    case 4: everything = 1; empty_err = 0; break;
    case 5: empty_err = 0; break;
    default: error("invalid 'use' (computational method)");
    }
    if (empty_err && !LENGTH(x)) error("'x' is empty");

    if (ansmat) ans = PROTECT(allocMatrix(REALSXP, ncx, ncy));
    else ans = PROTECT(allocVector(REALSXP, (R_xlen_t) ncx * ncy));
    nprotect++;
    double *rx = REAL(x), *ry = isNull(y) ? NULL : REAL(y);

    if (everything) {
	int *nax = (int *) R_alloc(ncx ? ncx : 1, sizeof(int));
	int *nay = (int *) R_alloc(ncy ? ncy : 1, sizeof(int));
	find_na(n, ncx, rx, nax);
	if (ry) find_na(n, ncy, ry, nay);
	cov_dense(n, ncx, ncy, rx, ry, NULL, n, nax, ry ? nay : NULL,
		  REAL(ans), &sd_0, cor);
    } else if (!pair) {
	int *ind = (int *) R_alloc(n ? n : 1, sizeof(int));
	for (int k = 0; k < n; k++) ind[k] = 1;
	complete(n, ncx, rx, ind, na_fail);
	if (ry) complete(n, ncy, ry, ind, na_fail);
	int nobs = 0;
	for (int k = 0; k < n; k++) nobs += ind[k];
	cov_dense(n, ncx, ncy, rx, ry, ind, nobs, NULL, NULL, REAL(ans),
		  &sd_0, cor);
	if (empty_err && nobs == 0) error("no complete element pairs");
    } else {
	cov_pairwise(n, ncx, ncy, rx, ry, REAL(ans), &sd_0, cor);
    }

    if (ansmat) {		/* dimnames exactly as base R sets them */
	if (isNull(y)) {
	    SEXP dn = getAttrib(x, R_DimNamesSymbol);
	    if (!isNull(dn) && !isNull(VECTOR_ELT(dn, 1))) {
		SEXP d = PROTECT(allocVector(VECSXP, 2));
		SET_VECTOR_ELT(d, 0, duplicate(VECTOR_ELT(dn, 1)));
		SET_VECTOR_ELT(d, 1, duplicate(VECTOR_ELT(dn, 1)));
		setAttrib(ans, R_DimNamesSymbol, d);
		UNPROTECT(1);
	    }
	} else {
	    SEXP dx = getAttrib(x, R_DimNamesSymbol);
	    SEXP dy = getAttrib(y, R_DimNamesSymbol);
	    int hx = length(dx) >= 2 && !isNull(VECTOR_ELT(dx, 1));
	    int hy = length(dy) >= 2 && !isNull(VECTOR_ELT(dy, 1));
	    if (hx || hy) {
		SEXP d = PROTECT(allocVector(VECSXP, 2));
		if (hx) SET_VECTOR_ELT(d, 0, duplicate(VECTOR_ELT(dx, 1)));
		if (hy) SET_VECTOR_ELT(d, 1, duplicate(VECTOR_ELT(dy, 1)));
		setAttrib(ans, R_DimNamesSymbol, d);
		UNPROTECT(1);
	    }
	}
    }
    if (sd_0) warning("the standard deviation is zero");
    UNPROTECT(nprotect);
    return ans;
}
