/*
 * blockqr: Pearson covariance / correlation with the semantics of R's
 * stats C_cov / C_cor (src/library/stats/src/cov.c, R Core Team, GPL >= 2),
 * computed with level-3 BLAS (dsyrk / dgemm) on centered copies of the data
 * instead of one dot-product loop per pair of columns.
 *
 * use = 1 "all.obs", 2 "complete.obs", 3 "pairwise.complete.obs",
 *       4 "everything", 5 "na.or.complete"   (same codes as stats)
 *
 * Means use base R's two-pass refinement; they and the column sums of
 * squares (variances, and the scales of correlations) are accumulated with
 * compensated (Neumaier) summation, which is at least as accurate as base
 * R's long double and stays fast where long double is a software type
 * (Linux on ARM64). Only the cross products go through BLAS.
 *
 * Pairwise-complete observations: every pairwise sum is assembled from a
 * few matrix products of the zero-filled data and its missingness mask,
 * after shifting each column by its own mean (cor/cov are shift-invariant,
 * which keeps the one-pass formulas well conditioned). A pair whose
 * one-pass variance still loses too many digits is recomputed exactly with
 * base R's two-pass loop.
 */
#define USE_FC_LEN_T
/* omp.h before the R headers: Rinternals.h defines 'match' as a macro,
   which breaks LLVM libomp's omp.h (declare variant match(...)). */
#ifdef _OPENMP
# include <omp.h>
#endif
#include <R.h>
#include <Rinternals.h>
#include <R_ext/BLAS.h>
#include <string.h>
#include <math.h>
#include "ksum.h"

#ifndef FCONE
# define FCONE
#endif

typedef long double LDOUBLE;

#define CLAMP(X) ((X) >= 1. ? 1. : ((X) <= -1. ? -1. : (X)))
/* one-pass pair sums are trusted while sum(x^2) <= COND * centered SS */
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
    ksum sum = { 0., 0. };
    for (int k = 0; k < n; k++) if (!ind || ind[k]) ksum_add(&sum, x[k]);
    double tmp = ksum_get(&sum) / nobs;
    if (R_FINITE(tmp)) {
	ksum r = { 0., 0. };
	for (int k = 0; k < n; k++) if (!ind || ind[k]) ksum_add(&r, x[k] - tmp);
	tmp = tmp + ksum_get(&r) / nobs;
    }
    return tmp;
}

/* Center the selected columns (use[j]) of x on the selected rows (ind),
 * packing them into out (nobs x ncol(out)); ss[j] = compensated sum of
 * squares of the centered column. Returns the number of packed columns. */
static int center(int n, int nc, const double *x, const int *ind, int nobs,
		  const int *skip, double *out, double *ss)
{
    int c = 0;
    for (int j = 0; j < nc; j++) {
	if (skip && skip[j]) continue;
	const double *xx = x + (size_t) j * n;
	double m = mean2(n, xx, ind, nobs);
	double *o = out + (size_t) c * nobs;
	ksum s = { 0., 0. };
	int r = 0;
	for (int k = 0; k < n; k++) {
	    if (ind && !ind[k]) continue;
	    double d = xx[k] - m;
	    o[r++] = d;
	    ksum_add(&s, d * d);
	}
	ss[c++] = ksum_get(&s);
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
    int px = center(n, ncx, x, ind, nobs, nax, xc, sx), py = px;
    double *yc = xc, *sy = sx;
    if (!sym) {
	yc = (double *) R_alloc((size_t) nobs * (ncy ? ncy : 1),
				sizeof(double));
	sy = (double *) R_alloc(ncy ? ncy : 1, sizeof(double));
	py = center(n, ncy, y, ind, nobs, nay, yc, sy);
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
		/* for x alone, whether to warn is decided below */
		if (dx == 0. || dy == 0.) {
		    if (!sym) *sd_0 = 1;
		    v = NA_REAL;
		}
		else { v /= (dx * dy); v = CLAMP(v); }
	    }
	    *r = v;
	    b++;
	}
	a++;
    }
    if (cor && sym) {
	/* base R (cov_complete1, cov_na_1) loops over i without NA and
	   j < i, NA or not, and warns when sd[i] or sd[j] is 0, where the
	   sd of a column with NA is NA. So a column without NA and with zero
	   variance warns if any column precedes it, or any column without NA
	   follows it. */
	int later_ok = 0;
	for (int i = ncx - 1, aa = px - 1; i >= 0; i--) {
	    if (nax && nax[i]) continue;
	    if (sx[aa] == 0. && (i > 0 || later_ok)) *sd_0 = 1;
	    later_ok = 1; aa--;
	}
	/* base sets the whole diagonal to 1 */
	for (int i = 0; i < ncx; i++) ans[i + (size_t) i * ncx] = 1.0;
    }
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
	ksum s = { 0., 0. };
	int cnt = 0;
	for (int k = 0; k < n; k++) if (!ISNAN(xx[k])) { ksum_add(&s, xx[k]); cnt++; }
	double mu = cnt ? ksum_get(&s) / cnt : 0.;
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

/* ---- Kendall's tau: Knight's O(n log n) algorithm ----------------------
 * Base R sums sign(x_k - x_l) * sign(y_k - y_l) over all ordered pairs
 * (k, l), which is 2 (C - D) with C / D the concordant / discordant pairs,
 * and scales correlations by the number of ordered pairs not tied in each
 * variable. Knight's algorithm gets the same exact integers by sorting:
 * C - D = n0 - n1 - n2 + n3 - 2 * swaps, where n0 = n(n-1)/2, n1 / n2 the
 * pairs tied in x / y, n3 those tied in both, and swaps the strict
 * inversions of y after sorting by (x, y). */

typedef long long ll;

typedef struct { int *idx, *itmp; double *v, *vtmp, *cx, *cy; } kwork;

static int lt_xy(const double *x, const double *y, int a, int b)
{
    return x[a] < x[b] || (x[a] == x[b] && y[a] < y[b]);
}

/* stable bottom-up merge sort of idx[0..n) by (x, y) */
static void sort_idx(int n, int *a, int *t, const double *x, const double *y)
{
    for (int w = 1; w < n; w *= 2) {
	for (int lo = 0; lo < n; lo += 2 * w) {
	    int mid = lo + w < n ? lo + w : n, hi = lo + 2 * w < n ? lo + 2 * w : n;
	    int i = lo, j = mid, k = lo;
	    while (i < mid && j < hi) t[k++] = lt_xy(x, y, a[j], a[i]) ? a[j++] : a[i++];
	    while (i < mid) t[k++] = a[i++];
	    while (j < hi) t[k++] = a[j++];
	}
	int *s = a; a = t; t = s;
	memcpy(t, a, sizeof(int) * n);	/* keep both buffers equal */
    }
}

/* sort v ascending, returning the number of strict inversions */
static ll sort_count(int n, double *v, double *t)
{
    ll swaps = 0;
    double *a = v, *b = t;
    for (int w = 1; w < n; w *= 2) {
	for (int lo = 0; lo < n; lo += 2 * w) {
	    int mid = lo + w < n ? lo + w : n, hi = lo + 2 * w < n ? lo + 2 * w : n;
	    int i = lo, j = mid, k = lo;
	    while (i < mid && j < hi) {
		if (a[j] < a[i]) { b[k++] = a[j++]; swaps += mid - i; }
		else b[k++] = a[i++];
	    }
	    while (i < mid) b[k++] = a[i++];
	    while (j < hi) b[k++] = a[j++];
	}
	double *s = a; a = b; b = s;
    }
    if (a != v) memcpy(v, a, sizeof(double) * n);
    return swaps;
}

/* S = C - D, tx / ty = pairs not tied in x / y (unordered pairs) */
static void knight(int n, const double *x, const double *y, kwork *w,
		   ll *S, ll *tx, ll *ty)
{
    ll n0 = (ll) n * (n - 1) / 2, n1 = 0, n2 = 0, n3 = 0;
    for (int k = 0; k < n; k++) w->idx[k] = k;
    memcpy(w->itmp, w->idx, sizeof(int) * n);
    /* after sort_idx the sorted order is in whichever buffer was last
     * written; both buffers are kept identical */
    sort_idx(n, w->idx, w->itmp, x, y);
    const int *o = w->idx;
    for (int k = 0; k < n;) {
	int e = k + 1;
	while (e < n && x[o[e]] == x[o[k]]) e++;
	ll t = e - k; n1 += t * (t - 1) / 2;
	for (int u = k; u < e;) {
	    int f = u + 1;
	    while (f < e && y[o[f]] == y[o[u]]) f++;
	    ll s = f - u; n3 += s * (s - 1) / 2;
	    u = f;
	}
	k = e;
    }
    for (int k = 0; k < n; k++) w->v[k] = y[o[k]];
    ll swaps = sort_count(n, w->v, w->vtmp);
    for (int k = 0; k < n;) {
	int e = k + 1;
	while (e < n && w->v[e] == w->v[k]) e++;
	ll t = e - k; n2 += t * (t - 1) / 2;
	k = e;
    }
    *S = n0 - n1 - n2 + n3 - 2 * swaps;
    *tx = n0 - n1;
    *ty = n0 - n2;
}

/* 2 * (pairs not tied in x), base R's sum of sign(x_k - x_l)^2 */
static double untied2(int n, const double *x, kwork *w)
{
    memcpy(w->v, x, sizeof(double) * n);
    sort_count(n, w->v, w->vtmp);
    ll n0 = (ll) n * (n - 1) / 2, n1 = 0;
    for (int k = 0; k < n;) {
	int e = k + 1;
	while (e < n && w->v[e] == w->v[k]) e++;
	ll t = e - k; n1 += t * (t - 1) / 2;
	k = e;
    }
    return 2.0 * (double) (n0 - n1);
}

static kwork *kwork_alloc(int nthreads, int n)
{
    kwork *w = (kwork *) R_alloc(nthreads, sizeof(kwork));
    size_t m = n > 0 ? n : 1;
    for (int t = 0; t < nthreads; t++) {
	w[t].idx = (int *) R_alloc(m, sizeof(int));
	w[t].itmp = (int *) R_alloc(m, sizeof(int));
	w[t].v = (double *) R_alloc(m, sizeof(double));
	w[t].vtmp = (double *) R_alloc(m, sizeof(double));
	w[t].cx = (double *) R_alloc(m, sizeof(double));
	w[t].cy = (double *) R_alloc(m, sizeof(double));
    }
    return w;
}

static int thread_id(void)
{
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

/* Kendall for everything / all.obs / complete / na.or.complete, with the
 * final arithmetic of base R's cov_complete1/2 and cov_na_1/2 */
static void kendall_dense(int n, int ncx, int ncy, const double *x,
			  const double *y, const int *ind, int nobs,
			  const int *nax, const int *nay, double *ans,
			  int *sd_0, int cor, int nthreads)
{
    int sym = (y == NULL);
    if (sym) { ncy = ncx; y = x; nay = nax; }
    if (nobs <= 1) {
	for (size_t i = 0; i < (size_t) ncx * ncy; i++) ans[i] = NA_REAL;
	return;
    }
    /* pack complete rows of every column */
    double *px = (double *) R_alloc((size_t) nobs * (ncx ? ncx : 1), sizeof(double));
    double *py = px;
    for (int j = 0; j < ncx; j++)
	for (int k = 0, r = 0; k < n; k++)
	    if (!ind || ind[k]) px[(size_t) j * nobs + r++] = x[(size_t) j * n + k];
    if (!sym) {
	py = (double *) R_alloc((size_t) nobs * (ncy ? ncy : 1), sizeof(double));
	for (int j = 0; j < ncy; j++)
	    for (int k = 0, r = 0; k < n; k++)
		if (!ind || ind[k]) py[(size_t) j * nobs + r++] = y[(size_t) j * n + k];
    }
    double *tx = (double *) R_alloc(ncx ? ncx : 1, sizeof(double));
    double *ty = (double *) R_alloc(ncy ? ncy : 1, sizeof(double));
    kwork *w = kwork_alloc(nthreads, nobs);
    size_t npairs = (size_t) ncx * ncy;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 1)
#endif
    for (size_t t = 0; t < npairs; t++) {
	int i = (int) (t % ncx), j = (int) (t / ncx);
	if (sym && i > j) continue;
	if ((nax && nax[i]) || (nay && nay[j])) continue;
	ll S, a, b;
	knight(nobs, px + (size_t) i * nobs, py + (size_t) j * nobs,
	       &w[thread_id()], &S, &a, &b);
	ans[i + (size_t) j * ncx] = 2.0 * (double) S;
    }
    if (!sym) {
	for (int i = 0; i < ncx; i++)
	    tx[i] = (nax && nax[i]) ? 0 : untied2(nobs, px + (size_t) i * nobs, &w[0]);
	for (int j = 0; j < ncy; j++)
	    ty[j] = (nay && nay[j]) ? 0 : untied2(nobs, py + (size_t) j * nobs, &w[0]);
    }
    for (int j = 0; j < ncy; j++)	/* NA first, then mirror */
	for (int i = 0; i < ncx; i++)
	    if ((nax && nax[i]) || (nay && nay[j])) ans[i + (size_t) j * ncx] = NA_REAL;
    if (sym)
	for (int j = 0; j < ncx; j++)
	    for (int i = j + 1; i < ncx; i++)
		ans[i + (size_t) j * ncx] = ans[j + (size_t) i * ncx];
    if (!cor) return;
    if (sym) {
	double *xm = (double *) R_alloc(ncx ? ncx : 1, sizeof(double));
	for (int i = 0; i < ncx; i++)
	    xm[i] = (nax && nax[i]) ? 0 : sqrt(ans[i + (size_t) i * ncx]);
	for (int i = 0; i < ncx; i++) {
	    if (!(nax && nax[i]))
		for (int j = 0; j < i; j++) {
		    if (nax && nax[j]) continue;
		    double v;
		    if (xm[i] == 0 || xm[j] == 0) { *sd_0 = 1; v = NA_REAL; }
		    else { v = ans[i + (size_t) j * ncx] / (xm[i] * xm[j]); v = CLAMP(v); }
		    ans[i + (size_t) j * ncx] = ans[j + (size_t) i * ncx] = v;
		}
	    ans[i + (size_t) i * ncx] = 1.0;
	}
    } else {
	double *xm = (double *) R_alloc(ncx ? ncx : 1, sizeof(double));
	double *ym = (double *) R_alloc(ncy ? ncy : 1, sizeof(double));
	for (int i = 0; i < ncx; i++) xm[i] = (double) sqrtl((long double) tx[i]);
	for (int j = 0; j < ncy; j++) ym[j] = (double) sqrtl((long double) ty[j]);
	for (int i = 0; i < ncx; i++) {
	    if (nax && nax[i]) continue;
	    for (int j = 0; j < ncy; j++) {
		if (nay && nay[j]) continue;
		double *r = ans + i + (size_t) j * ncx;
		if (xm[i] == 0. || ym[j] == 0.) { *sd_0 = 1; *r = NA_REAL; }
		else { *r /= (xm[i] * ym[j]); *r = CLAMP(*r); }
	    }
	}
    }
}

/* Kendall correlation, use = "pairwise.complete.obs": base R loops over
 * pairs in R and calls its C code on the complete rows of each pair; each
 * pair with a zero variance raises its own warning, counted in *nsd0. */
static void kendall_pairwise(int n, int ncx, int ncy, const double *x,
			     const double *y, double *ans, int *nsd0,
			     int nthreads)
{
    int sym = (y == NULL);
    if (sym) { ncy = ncx; y = x; }
    kwork *w = kwork_alloc(nthreads, n);
    size_t npairs = (size_t) ncx * ncy;
    int count = 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 1) reduction(+:count)
#endif
    for (size_t t = 0; t < npairs; t++) {
	int i = (int) (t % ncx), j = (int) (t / ncx);
	if (sym && i < j) continue;	/* base fills j <= i, then mirrors */
	kwork *wk = &w[thread_id()];
	const double *xx = x + (size_t) i * n, *yy = y + (size_t) j * n;
	int m = 0;
	for (int k = 0; k < n; k++)
	    if (!ISNAN(xx[k]) && !ISNAN(yy[k])) { wk->cx[m] = xx[k]; wk->cy[m] = yy[k]; m++; }
	double v;
	if (m <= 1) v = NA_REAL;
	else {
	    ll S, a, b;
	    knight(m, wk->cx, wk->cy, wk, &S, &a, &b);
	    double xm = (double) sqrtl((long double) (2.0 * (double) a));
	    double ym = (double) sqrtl((long double) (2.0 * (double) b));
	    if (xm == 0. || ym == 0.) { count++; v = NA_REAL; }
	    else { v = (2.0 * (double) S) / (xm * ym); v = CLAMP(v); }
	}
	ans[i + (size_t) j * ncx] = v;
    }
    *nsd0 = count;
    if (sym)
	for (int j = 0; j < ncx; j++)
	    for (int i = 0; i < j; i++)
		ans[i + (size_t) j * ncx] = ans[j + (size_t) i * ncx];
}

/* ---- Spearman, use = "pairwise.complete.obs" ----------------------------
 * Base R loops over pairs of columns in R: take the rows complete for both,
 * rank each column there (ties get average ranks), and call its C Pearson
 * code on the ranks. Same here, in C, with compensated sums. */

/* base R's cov_complete2 Pearson correlation of two complete vectors */
static double pearson2(int n, const double *x, const double *y, int *sd0)
{
    ksum sx = { 0., 0. }, sy = { 0., 0. };
    for (int k = 0; k < n; k++) { ksum_add(&sx, x[k]); ksum_add(&sy, y[k]); }
    double mx = ksum_get(&sx) / n, my = ksum_get(&sy) / n;
    ksum rx = { 0., 0. }, ry = { 0., 0. };
    for (int k = 0; k < n; k++) { ksum_add(&rx, x[k] - mx); ksum_add(&ry, y[k] - my); }
    mx += ksum_get(&rx) / n; my += ksum_get(&ry) / n;
    ksum sxy = { 0., 0. }, sxx = { 0., 0. }, syy = { 0., 0. };
    for (int k = 0; k < n; k++) {
	double a = x[k] - mx, b = y[k] - my;
	ksum_add(&sxy, a * b); ksum_add(&sxx, a * a); ksum_add(&syy, b * b);
    }
    double n1 = n - 1;
    double dx = sqrt(ksum_get(&sxx) / n1), dy = sqrt(ksum_get(&syy) / n1);
    if (dx == 0. || dy == 0.) { (*sd0)++; return NA_REAL; }
    double v = (ksum_get(&sxy) / n1) / (dx * dy);
    return CLAMP(v);
}

/* ranks of column a over the rows where column b is also present, written
 * into r[row]; ord = rows of a sorted by value (present rows only). Ties
 * among the included rows get their average rank, as rank() does. */
static void ranks_given(const int *ord, int na, const double *a,
			const double *b, double *r)
{
    int pos = 0, k = 0;
    while (k < na) {
	while (k < na && ISNAN(b[ord[k]])) k++;	/* skip excluded rows */
	if (k >= na) break;
	double v = a[ord[k]];
	int start = pos, e = k;
	/* the tie group: included rows with value v */
	for (int u = k; u < na && a[ord[u]] == v; u++)
	    if (!ISNAN(b[ord[u]])) pos++;
	double rk = (start + 1 + pos) / 2.0;
	while (e < na && a[ord[e]] == v) {
	    if (!ISNAN(b[ord[e]])) r[ord[e]] = rk;
	    e++;
	}
	k = e;
    }
}

/* each column's present rows, sorted by value: ord + col * n, count nn[col].
 * Sorts contiguous (value, row) pairs with a stable merge sort that swaps
 * buffers between passes, so comparisons do not chase pointers. */
typedef struct { double v; int i; } vi;

static void sort_vi(int n, vi *a, vi *t)
{
    vi *src = a, *dst = t;
    for (int w = 1; w < n; w *= 2) {
	for (int lo = 0; lo < n; lo += 2 * w) {
	    int mid = lo + w < n ? lo + w : n, hi = lo + 2 * w < n ? lo + 2 * w : n;
	    int i = lo, j = mid, k = lo;
	    while (i < mid && j < hi) dst[k++] = src[j].v < src[i].v ? src[j++] : src[i++];
	    while (i < mid) dst[k++] = src[i++];
	    while (j < hi) dst[k++] = src[j++];
	}
	vi *x = src; src = dst; dst = x;
    }
    if (src != a) memcpy(a, src, sizeof(vi) * n);
}

static void presort(int n, int nc, const double *x, int *ord, int *nn,
		    int *tmp, int nthreads)
{
    (void) tmp;
    int nt = nthreads;
    vi **buf = (vi **) R_alloc(nt, sizeof(vi *));
    for (int t = 0; t < nt; t++) buf[t] = (vi *) R_alloc(2 * (size_t) (n ? n : 1), sizeof(vi));
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 1)
#endif
    for (int c = 0; c < nc; c++) {
	const double *xx = x + (size_t) c * n;
	vi *p = buf[thread_id()], *q = p + n;
	int m = 0;
	for (int k = 0; k < n; k++) if (!ISNAN(xx[k])) { p[m].v = xx[k]; p[m].i = k; m++; }
	sort_vi(m, p, q);
	int *o = ord + (size_t) c * n;
	for (int k = 0; k < m; k++) o[k] = p[k].i;
	nn[c] = m;
    }
}

static void spearman_pairwise(int n, int ncx, int ncy, const double *x,
			      const double *y, double *ans, int *nsd0,
			      int nthreads)
{
    int sym = (y == NULL);
    if (sym) { ncy = ncx; y = x; }
    size_t nx = (size_t) n * (ncx ? ncx : 1), ny = (size_t) n * (ncy ? ncy : 1);
    int *ordx = (int *) R_alloc(nx, sizeof(int)), *nnx = (int *) R_alloc(ncx ? ncx : 1, sizeof(int));
    int *tmp = (int *) R_alloc(nx > ny ? nx : ny, sizeof(int));
    presort(n, ncx, x, ordx, nnx, tmp, nthreads);
    int *ordy = ordx, *nny = nnx;
    if (!sym) {
	ordy = (int *) R_alloc(ny, sizeof(int)); nny = (int *) R_alloc(ncy ? ncy : 1, sizeof(int));
	presort(n, ncy, y, ordy, nny, tmp, nthreads);
    }
    kwork *w = kwork_alloc(nthreads, n);
    size_t npairs = (size_t) ncx * ncy;
    int count = 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 1) reduction(+:count)
#endif
    for (size_t t = 0; t < npairs; t++) {
	int i = (int) (t % ncx), j = (int) (t / ncx);
	if (sym && i < j) continue;
	kwork *wk = &w[thread_id()];
	const double *xx = x + (size_t) i * n, *yy = y + (size_t) j * n;
	ranks_given(ordx + (size_t) i * n, nnx[i], xx, yy, wk->cx);
	ranks_given(ordy + (size_t) j * n, nny[j], yy, xx, wk->cy);
	int m = 0;
	for (int k = 0; k < n; k++)
	    if (!ISNAN(xx[k]) && !ISNAN(yy[k])) {
		wk->v[m] = wk->cx[k]; wk->vtmp[m] = wk->cy[k]; m++;
	    }
	double v;
	if (m <= 1) v = NA_REAL;
	else {
	    int z = 0;
	    v = pearson2(m, wk->v, wk->vtmp, &z);
	    count += z;
	}
	ans[i + (size_t) j * ncx] = v;
    }
    *nsd0 = count;
    if (sym)
	for (int j = 0; j < ncx; j++)
	    for (int i = 0; i < j; i++)
		ans[i + (size_t) j * ncx] = ans[j + (size_t) i * ncx];
}


/* rank(x[, j], na.last = "keep") for every column (average ranks for
 * ties, NA stays NA), from one sort per column, in parallel */
SEXP C_colrank(SEXP sx, SEXP sthreads)
{
    int n = nrows(sx), nc = ncols(sx), nthreads = asInteger(sthreads);
    if (nthreads == NA_INTEGER || nthreads < 1) nthreads = 1;
    SEXP x = PROTECT(coerceVector(sx, REALSXP));
    SEXP ans = PROTECT(allocMatrix(REALSXP, n, nc));
    const double *rx = REAL(x);
    double *ra = REAL(ans);
    size_t nn = (size_t) n * (nc ? nc : 1);
    int *ord = (int *) R_alloc(nn, sizeof(int)), *tmp = (int *) R_alloc(nn, sizeof(int));
    int *cnt = (int *) R_alloc(nc ? nc : 1, sizeof(int));
    presort(n, nc, rx, ord, cnt, tmp, nthreads);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 1)
#endif
    for (int c = 0; c < nc; c++) {
	const double *xx = rx + (size_t) c * n;
	double *r = ra + (size_t) c * n;
	for (int k = 0; k < n; k++) r[k] = NA_REAL;
	ranks_given(ord + (size_t) c * n, cnt[c], xx, xx, r);
    }
    UNPROTECT(2);
    return ans;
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

SEXP C_bcov(SEXP x, SEXP y, SEXP na_method, SEXP scor, SEXP skendall,
	    SEXP sthreads)
{
    /* skendall: 0 Pearson, 1 Kendall, 2 Spearman (pairwise only) */
    int kendall = asInteger(skendall), nthreads = asInteger(sthreads), nsd0 = 0;
    if (nthreads == NA_INTEGER || nthreads < 1) nthreads = 1;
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
	if (kendall)
	    kendall_dense(n, ncx, ncy, rx, ry, NULL, n, nax, ry ? nay : NULL,
			  REAL(ans), &sd_0, cor, nthreads);
	else
	cov_dense(n, ncx, ncy, rx, ry, NULL, n, nax, ry ? nay : NULL,
		  REAL(ans), &sd_0, cor);
    } else if (!pair) {
	int *ind = (int *) R_alloc(n ? n : 1, sizeof(int));
	for (int k = 0; k < n; k++) ind[k] = 1;
	complete(n, ncx, rx, ind, na_fail);
	if (ry) complete(n, ncy, ry, ind, na_fail);
	int nobs = 0;
	for (int k = 0; k < n; k++) nobs += ind[k];
	if (kendall)
	    kendall_dense(n, ncx, ncy, rx, ry, ind, nobs, NULL, NULL, REAL(ans),
			  &sd_0, cor, nthreads);
	else
	cov_dense(n, ncx, ncy, rx, ry, ind, nobs, NULL, NULL, REAL(ans),
		  &sd_0, cor);
	if (empty_err && nobs == 0) error("no complete element pairs");
    } else {
	if (kendall == 2)
	    spearman_pairwise(n, ncx, ncy, rx, ry, REAL(ans), &nsd0, nthreads);
	else if (kendall)
	    kendall_pairwise(n, ncx, ncy, rx, ry, REAL(ans), &nsd0, nthreads);
	else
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
    for (int w = 0; w < nsd0; w++) warning("the standard deviation is zero");
    UNPROTECT(nprotect);
    return ans;
}
