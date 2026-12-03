/*
 * blockqr: distance matrices with the semantics of R's stats::dist
 * (src/library/stats/src/distance.c, R Core Team, GPL >= 2).
 *
 * Base R walks the column-major data with stride nrow for every pair. Here
 * the data are transposed once so each observation is contiguous, pairs are
 * visited in cache-sized tiles (and in parallel with OpenMP when the
 * compiler supports it), and the per-pair functions are the base ones with
 * unit stride (plus unrolled versions for data without NA / Inf).
 *
 * Euclidean distances on finite data with enough columns use the identity
 * |a - b|^2 = |a|^2 + |b|^2 - 2 a.b on column-centred data, with the inner
 * products from tiled dgemm calls. Any pair whose squared distance is small
 * relative to |a|^2 + |b|^2 (where that identity cancels digits) is
 * recomputed directly.
 */
#define USE_FC_LEN_T
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/BLAS.h>
#include <float.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#ifdef _OPENMP
# include <omp.h>
#endif

#ifndef FCONE
# define FCONE
#endif

enum { EUCLIDEAN = 1, MAXIMUM, MANHATTAN, CANBERRA, BINARY, MINKOWSKI };

#define both_FINITE(a, b) (R_FINITE(a) && R_FINITE(b))
#define both_non_NA(a, b) (!ISNAN(a) && !ISNAN(b))
/* Gram path: recompute a pair directly when |a|^2 + |b|^2 > FB * d^2 */
#define FB 64.0

/* ---- per-pair kernels: base R's code with unit stride ------------------ */

static double g_euclidean(const double *a, const double *b, int nc)
{
    double dev, dist = 0;
    int count = 0;
    for (int j = 0; j < nc; j++)
	if (both_non_NA(a[j], b[j])) {
	    dev = a[j] - b[j];
	    if (!ISNAN(dev)) { dist += dev * dev; count++; }
	}
    if (count == 0) return NA_REAL;
    if (count != nc) dist /= ((double) count / nc);
    return sqrt(dist);
}

static double g_maximum(const double *a, const double *b, int nc)
{
    double dev, dist = -DBL_MAX;
    int count = 0;
    for (int j = 0; j < nc; j++)
	if (both_non_NA(a[j], b[j])) {
	    dev = fabs(a[j] - b[j]);
	    if (!ISNAN(dev)) { if (dev > dist) dist = dev; count++; }
	}
    if (count == 0) return NA_REAL;
    return dist;
}

static double g_manhattan(const double *a, const double *b, int nc)
{
    double dev, dist = 0;
    int count = 0;
    for (int j = 0; j < nc; j++)
	if (both_non_NA(a[j], b[j])) {
	    dev = fabs(a[j] - b[j]);
	    if (!ISNAN(dev)) { dist += dev; count++; }
	}
    if (count == 0) return NA_REAL;
    if (count != nc) dist /= ((double) count / nc);
    return dist;
}

static double g_canberra(const double *a, const double *b, int nc)
{
    double dev, dist = 0, sum, diff;
    int count = 0;
    for (int j = 0; j < nc; j++)
	if (both_non_NA(a[j], b[j])) {
	    sum = fabs(a[j]) + fabs(b[j]);
	    diff = fabs(a[j] - b[j]);
	    if (sum > DBL_MIN || diff > DBL_MIN) {
		dev = diff / sum;
		if (!ISNAN(dev) ||
		    (!R_FINITE(diff) && diff == sum && (dev = 1., TRUE))) {
		    dist += dev; count++;
		}
	    }
	}
    if (count == 0) return NA_REAL;
    if (count != nc) dist /= ((double) count / nc);
    return dist;
}

/* non-finite values never reach here (the R wrapper sends them to stats) */
static double g_binary(const double *a, const double *b, int nc)
{
    int total = 0, count = 0, dist = 0;
    for (int j = 0; j < nc; j++)
	if (both_non_NA(a[j], b[j])) {
	    if (a[j] != 0. || b[j] != 0.) {
		count++;
		if (!(a[j] != 0. && b[j] != 0.)) dist++;
	    }
	    total++;
	}
    if (total == 0) return NA_REAL;
    if (count == 0) return 0;
    return (double) dist / count;
}

static double g_minkowski(const double *a, const double *b, int nc, double p)
{
    double dev, dist = 0;
    int count = 0;
    for (int j = 0; j < nc; j++)
	if (both_non_NA(a[j], b[j])) {
	    dev = a[j] - b[j];
	    if (!ISNAN(dev)) { dist += R_pow(fabs(dev), p); count++; }
	}
    if (count == 0) return NA_REAL;
    if (count != nc) dist /= ((double) count / nc);
    return R_pow(dist, 1.0 / p);
}

/* ---- unrolled kernels for all-finite data ------------------------------ */

static inline double f_ss(const double *a, const double *b, int nc)
{
    double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
    int j = 0;
    for (; j + 4 <= nc; j += 4) {
	double d0 = a[j] - b[j], d1 = a[j + 1] - b[j + 1];
	double d2 = a[j + 2] - b[j + 2], d3 = a[j + 3] - b[j + 3];
	s0 += d0 * d0; s1 += d1 * d1; s2 += d2 * d2; s3 += d3 * d3;
    }
    for (; j < nc; j++) { double d = a[j] - b[j]; s0 += d * d; }
    return (s0 + s1) + (s2 + s3);
}

static double f_euclidean(const double *a, const double *b, int nc)
{
    return sqrt(f_ss(a, b, nc));
}

static double f_manhattan(const double *a, const double *b, int nc)
{
    double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
    int j = 0;
    for (; j + 4 <= nc; j += 4) {
	s0 += fabs(a[j] - b[j]); s1 += fabs(a[j + 1] - b[j + 1]);
	s2 += fabs(a[j + 2] - b[j + 2]); s3 += fabs(a[j + 3] - b[j + 3]);
    }
    for (; j < nc; j++) s0 += fabs(a[j] - b[j]);
    return (s0 + s1) + (s2 + s3);
}

static double f_maximum(const double *a, const double *b, int nc)
{
    double m0 = 0, m1 = 0, m2 = 0, m3 = 0;
    int j = 0;
    for (; j + 4 <= nc; j += 4) {
	double d0 = fabs(a[j] - b[j]), d1 = fabs(a[j + 1] - b[j + 1]);
	double d2 = fabs(a[j + 2] - b[j + 2]), d3 = fabs(a[j + 3] - b[j + 3]);
	m0 = d0 > m0 ? d0 : m0; m1 = d1 > m1 ? d1 : m1;
	m2 = d2 > m2 ? d2 : m2; m3 = d3 > m3 ? d3 : m3;
    }
    for (; j < nc; j++) { double d = fabs(a[j] - b[j]); m0 = d > m0 ? d : m0; }
    m0 = m1 > m0 ? m1 : m0; m2 = m3 > m2 ? m3 : m2;
    return m2 > m0 ? m2 : m0;
}

/* ---- drivers ------------------------------------------------------------ */

/* position of pair (i, j), i > j, in the lower-triangle "dist" vector */
static inline size_t idx(size_t n, size_t i, size_t j)
{
    return j * (2 * n - j - 1) / 2 + (i - j - 1);
}

typedef struct {
    int method, finite, nc;
    double p;
} kern;

static inline double pair(const kern *k, const double *a, const double *b)
{
    int nc = k->nc;
    switch (k->method) {
    case EUCLIDEAN: return k->finite ? f_euclidean(a, b, nc) : g_euclidean(a, b, nc);
    case MAXIMUM:   return k->finite ? f_maximum(a, b, nc) : g_maximum(a, b, nc);
    case MANHATTAN: return k->finite ? f_manhattan(a, b, nc) : g_manhattan(a, b, nc);
    case CANBERRA:  return g_canberra(a, b, nc);
    case BINARY:    return g_binary(a, b, nc);
    default:        return g_minkowski(a, b, nc, k->p);
    }
}

#define ICHUNK 64

/* every pair from the row-major copy xt (n rows of length nc) */
static void dist_direct(int n, const double *xt, const kern *k, double *d,
			int nthreads)
{
    int nc = k->nc;
    int bj = (int) (32768 / (nc > 0 ? nc : 1));
    if (bj < 8) bj = 8;
    if (bj > 512) bj = 512;
    for (int J0 = 0; J0 < n; J0 += bj) {
	R_CheckUserInterrupt();
	int J1 = J0 + bj < n ? J0 + bj : n;
	int nchunks = (n - J0 + ICHUNK - 1) / ICHUNK;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 1)
#endif
	for (int c = 0; c < nchunks; c++) {
	    int i0 = J0 + c * ICHUNK, i1 = i0 + ICHUNK < n ? i0 + ICHUNK : n;
	    for (int j = J0; j < J1; j++) {
		int is = i0 > j + 1 ? i0 : j + 1;
		if (is >= i1) continue;
		const double *b = xt + (size_t) j * nc;
		double *dj = d + idx(n, is, j);
		for (int i = is; i < i1; i++)
		    *dj++ = pair(k, xt + (size_t) i * nc, b);
	    }
	}
    }
}

#define GB 512

/* Euclidean on finite data: tiled Gram matrix with direct recomputation */
static void dist_gram(int n, const double *x, const double *xt,
		      const kern *k, double *d, int nthreads)
{
    int nc = k->nc;
    const double one = 1.0, zero = 0.0;
    double *xc = (double *) R_alloc((size_t) n * nc, sizeof(double));
    double *s = (double *) R_alloc(n, sizeof(double));
    double *G = (double *) R_alloc((size_t) GB * GB, sizeof(double));
    memset(s, 0, sizeof(double) * n);
    for (int c = 0; c < nc; c++) {
	const double *xx = x + (size_t) c * n;
	double *o = xc + (size_t) c * n;
	long double m = 0;
	for (int i = 0; i < n; i++) m += xx[i];
	double mu = (double) (m / n);
	for (int i = 0; i < n; i++) {
	    double v = xx[i] - mu;
	    o[i] = v;
	    s[i] += v * v;
	}
    }
    for (int J0 = 0; J0 < n; J0 += GB) {
	int bj = J0 + GB < n ? GB : n - J0;
	for (int I0 = J0; I0 < n; I0 += GB) {
	    R_CheckUserInterrupt();
	    int bi = I0 + GB < n ? GB : n - I0;
	    F77_CALL(dgemm)("N", "T", &bi, &bj, &nc, &one, xc + I0, &n,
			    xc + J0, &n, &zero, G, &bi FCONE FCONE);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 8)
#endif
	    for (int jj = 0; jj < bj; jj++) {
		int j = J0 + jj;
		int is = I0 > j + 1 ? I0 : j + 1;
		if (is >= I0 + bi) continue;
		const double *g = G + (size_t) jj * bi;
		double *dj = d + idx(n, is, j);
		for (int i = is; i < I0 + bi; i++) {
		    double sij = s[i] + s[j];
		    double d2 = sij - 2.0 * g[i - I0];
		    if (d2 * FB > sij)
			*dj++ = sqrt(d2);
		    else
			*dj++ = f_euclidean(xt + (size_t) i * nc,
					    xt + (size_t) j * nc, nc);
		}
	    }
	}
    }
}

/* ---- binary distance on bit-packed rows -------------------------------- */

#if defined(__GNUC__) || defined(__clang__)
# define POPCNT(w) __builtin_popcountll(w)
#else
static inline int POPCNT(uint64_t w)
{
    int c = 0;
    while (w) { w &= w - 1; c++; }
    return c;
}
#endif

/* nz: nonzero and present, ok: present; nw 64-bit words per row. Same
 * integer counts as base R's R_dist_binary, hence identical results. */
static void dist_binary_bits(int n, int nw, const uint64_t *nz,
			     const uint64_t *ok, int anyna, double *d,
			     int nthreads)
{
    int nchunks = (n + ICHUNK - 1) / ICHUNK;
    for (int J0 = 0; J0 < n; J0 += 256) {
	R_CheckUserInterrupt();
	int J1 = J0 + 256 < n ? J0 + 256 : n;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 1)
#endif
	for (int c = 0; c < nchunks; c++) {
	    int i0 = c * ICHUNK, i1 = i0 + ICHUNK < n ? i0 + ICHUNK : n;
	    for (int jj = J0; jj < J1; jj++) {
		int is = i0 > jj + 1 ? i0 : jj + 1;
		if (is >= i1) continue;
		const uint64_t *bz = nz + (size_t) jj * nw;
		const uint64_t *bo = ok + (size_t) jj * nw;
		double *dj = d + idx(n, is, jj);
		for (int i = is; i < i1; i++) {
		    const uint64_t *az = nz + (size_t) i * nw;
		    const uint64_t *ao = ok + (size_t) i * nw;
		    int total = 0, count = 0, dist = 0;
		    for (int w = 0; w < nw; w++) {
			uint64_t m = anyna ? (ao[w] & bo[w]) : ~(uint64_t) 0;
			if (anyna) total += POPCNT(m);
			count += POPCNT((az[w] | bz[w]) & m);
			dist += POPCNT((az[w] ^ bz[w]) & m);
		    }
		    if (anyna && total == 0) *dj++ = NA_REAL;
		    else if (count == 0) *dj++ = 0;
		    else *dj++ = (double) dist / count;
		}
	    }
	}
    }
}

SEXP C_has_openmp(void)
{
#ifdef _OPENMP
    return ScalarLogical(TRUE);
#else
    return ScalarLogical(FALSE);
#endif
}

SEXP C_bdist(SEXP sx, SEXP smethod, SEXP sp, SEXP sthreads, SEXP sgram)
{
    int n = nrows(sx), nc = ncols(sx), method = asInteger(smethod);
    int nthreads = asInteger(sthreads), gram = asLogical(sgram);
    double p = asReal(sp);
    if (method == MINKOWSKI && (!R_FINITE(p) || p <= 0))
	error("distance(): invalid p");
    if (method < EUCLIDEAN || method > MINKOWSKI)
	error("distance(): invalid distance");
    if (nthreads == NA_INTEGER || nthreads < 1) nthreads = 1;
    SEXP x = PROTECT(TYPEOF(sx) == REALSXP ? sx : coerceVector(sx, REALSXP));
    R_xlen_t N = (R_xlen_t) n * (n - 1) / 2;
    SEXP ans = PROTECT(allocVector(REALSXP, N));
    double *d = REAL(ans), *rx = REAL(x);
    if (N > 0) {
	if (nc == 0) {
	    for (R_xlen_t t = 0; t < N; t++) d[t] = NA_REAL;
	} else {
	    kern k = { method, 1, nc, p };
	    double *xt = (double *) R_alloc((size_t) n * nc, sizeof(double));
	    for (int c = 0; c < nc; c++) {
		const double *xx = rx + (size_t) c * n;
		for (int i = 0; i < n; i++) {
		    double v = xx[i];
		    if (!R_FINITE(v)) k.finite = 0;
		    xt[(size_t) i * nc + c] = v;
		}
	    }
	    if (method == BINARY) {
		/* non-finite input never gets here (handled in R) */
		int nw = (nc + 63) / 64, anyna = 0;
		uint64_t *nz = (uint64_t *) R_alloc((size_t) n * nw, sizeof(uint64_t));
		uint64_t *ok = (uint64_t *) R_alloc((size_t) n * nw, sizeof(uint64_t));
		memset(nz, 0, sizeof(uint64_t) * (size_t) n * nw);
		memset(ok, 0, sizeof(uint64_t) * (size_t) n * nw);
		for (int i = 0; i < n; i++) {
		    const double *row = xt + (size_t) i * nc;
		    for (int c = 0; c < nc; c++) {
			uint64_t bit = (uint64_t) 1 << (c & 63);
			size_t w = (size_t) i * nw + (c >> 6);
			if (ISNAN(row[c])) { anyna = 1; continue; }
			ok[w] |= bit;
			if (row[c] != 0.) nz[w] |= bit;
		    }
		}
		dist_binary_bits(n, nw, nz, ok, anyna, d, nthreads);
	    } else if (gram && method == EUCLIDEAN && k.finite)
		dist_gram(n, rx, xt, &k, d, nthreads);
	    else
		dist_direct(n, xt, &k, d, nthreads);
	}
    }
    UNPROTECT(2);
    return ans;
}
