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
 * |a - b|^2 = |a|^2 + |b|^2 - 2 a.b on column-centered data, with the inner
 * products from tiled dgemm calls. Any pair whose squared distance is small
 * relative to |a|^2 + |b|^2 (where that identity cancels digits) is
 * recomputed directly.
 */
#define USE_FC_LEN_T
/* omp.h before the R headers: Rinternals.h defines 'match' as a macro,
   which breaks LLVM libomp's omp.h (declare variant match(...)). */
#ifdef _OPENMP
# include <omp.h>
#endif
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/BLAS.h>
#include <float.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#include "ksum.h"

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

/* One accumulator, columns in order, the same expression as base R's
   loop: the result is base R's to the last bit (so exact ties stay ties,
   which matters for ranks and hclust()). Speed comes from computing
   several pairs at once in dist_direct(), not from reordering the sum. */
/* Euclidean sums must match base R to the last bit, and base R's
   'dist += dev * dev' is fused into one fma by some compilers (clang;
   gcc on ARM64) and not by others (gcc on x86-64). blockqr cannot know
   how R was compiled, so bdist() probes it once (C_dist_probe on a fixed
   input, compared with stats::dist) and sets ss_mode:
     1  fused:   dist = fma(dev, dev, dist)
     0  unfused: product rounded, then added
    -1  unknown: the same expression as base R, left to the compiler,
        and no four-pairs-at-once kernel (interleaving can change whether
        the compiler fuses). */
static int ss_mode = -1;

#if defined(__clang__)
# define NO_CONTRACT _Pragma("clang fp contract(off)")
#else
# define NO_CONTRACT
#endif
#if defined(__GNUC__) && !defined(__clang__)
# define NO_CONTRACT_FN __attribute__((optimize("fp-contract=off")))
#else
# define NO_CONTRACT_FN
#endif

static NO_CONTRACT_FN double ss_plain(const double *a, const double *b, int nc)
{
    NO_CONTRACT
    double dist = 0;
    for (int j = 0; j < nc; j++) {
	double dev = a[j] - b[j];
	double sq = dev * dev;
	dist = dist + sq;
    }
    return dist;
}

static double ss_fused(const double *a, const double *b, int nc)
{
    double dist = 0;
    for (int j = 0; j < nc; j++) {
	double dev = a[j] - b[j];
	dist = fma(dev, dev, dist);
    }
    return dist;
}

static double ss_compiler(const double *a, const double *b, int nc)
{
    double dev, dist = 0;
    for (int j = 0; j < nc; j++) {
	dev = a[j] - b[j];
	dist += dev * dev;
    }
    return dist;
}

static inline double f_ss(const double *a, const double *b, int nc)
{
    return ss_mode == 1 ? ss_fused(a, b, nc) :
	ss_mode == 0 ? ss_plain(a, b, nc) : ss_compiler(a, b, nc);
}

static double f_euclidean(const double *a, const double *b, int nc)
{
    return sqrt(f_ss(a, b, nc));
}

/* .Call: in the rows of x (n x nc, column-major), the first pair whose
   fused and unfused sums differ: c(i, j, sqrt fused, sqrt unfused), 1-based;
   NULL if there is none */
SEXP C_dist_probe(SEXP sx)
{
    int n = nrows(sx), nc = ncols(sx);
    const double *x = REAL(sx);
    double *a = (double *) R_alloc(nc, sizeof(double));
    double *b = (double *) R_alloc(nc, sizeof(double));
    for (int i = 1; i < n; i++)
	for (int j = 0; j < i; j++) {
	    for (int c = 0; c < nc; c++) {
		a[c] = x[i + (size_t) c * n];
		b[c] = x[j + (size_t) c * n];
	    }
	    double f = sqrt(ss_fused(a, b, nc)), u = sqrt(ss_plain(a, b, nc));
	    if (f != u) {
		SEXP ans = PROTECT(allocVector(REALSXP, 4));
		REAL(ans)[0] = i + 1; REAL(ans)[1] = j + 1;
		REAL(ans)[2] = f; REAL(ans)[3] = u;
		UNPROTECT(1);
		return ans;
	    }
	}
    return R_NilValue;
}

/* .Call: set ss_mode (1 fused, 0 unfused, -1 unknown) */
SEXP C_dist_set_mode(SEXP smode)
{
    ss_mode = asInteger(smode);
    return R_NilValue;
}

static NO_CONTRACT_FN void f4_plain(const double *a0, const double *a1,
				    const double *a2, const double *a3,
				    const double *b, int nc, double *s)
{
    NO_CONTRACT
    double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
    for (int j = 0; j < nc; j++) {
	double bj = b[j];
	double d0 = a0[j] - bj, d1 = a1[j] - bj, d2 = a2[j] - bj, d3 = a3[j] - bj;
	double q0 = d0 * d0, q1 = d1 * d1, q2 = d2 * d2, q3 = d3 * d3;
	s0 = s0 + q0; s1 = s1 + q1; s2 = s2 + q2; s3 = s3 + q3;
    }
    s[0] = s0; s[1] = s1; s[2] = s2; s[3] = s3;
}

static void f4_fused(const double *a0, const double *a1, const double *a2,
		     const double *a3, const double *b, int nc, double *s)
{
    double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
    for (int j = 0; j < nc; j++) {
	double bj = b[j];
	double d0 = a0[j] - bj, d1 = a1[j] - bj, d2 = a2[j] - bj, d3 = a3[j] - bj;
	s0 = fma(d0, d0, s0); s1 = fma(d1, d1, s1);
	s2 = fma(d2, d2, s2); s3 = fma(d3, d3, s3);
    }
    s[0] = s0; s[1] = s1; s[2] = s2; s[3] = s3;
}

static double f_manhattan(const double *a, const double *b, int nc)
{
    double dist = 0;
    for (int j = 0; j < nc; j++) {
	double dev = fabs(a[j] - b[j]);
	dist += dev;
    }
    return dist;
}

/* four pairs (a0..a3 against b) at once, each summed as above */
static void f4(int method, const double *a0, const double *a1,
	       const double *a2, const double *a3, const double *b, int nc,
	       double *out)
{
    double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
    if (method == EUCLIDEAN) {
	double q[4];
	if (ss_mode == 1) f4_fused(a0, a1, a2, a3, b, nc, q);
	else f4_plain(a0, a1, a2, a3, b, nc, q);
	out[0] = sqrt(q[0]); out[1] = sqrt(q[1]); out[2] = sqrt(q[2]); out[3] = sqrt(q[3]);
    } else {
	for (int j = 0; j < nc; j++) {
	    double bj = b[j];
	    double d0 = fabs(a0[j] - bj), d1 = fabs(a1[j] - bj);
	    double d2 = fabs(a2[j] - bj), d3 = fabs(a3[j] - bj);
	    s0 += d0; s1 += d1; s2 += d2; s3 += d3;
	}
	out[0] = s0; out[1] = s1; out[2] = s2; out[3] = s3;
    }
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
    (void) nthreads;  /* unused without OpenMP */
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
		int i = is;
		if (k->finite && (k->method == MANHATTAN ||
				  (k->method == EUCLIDEAN && ss_mode >= 0)))
		    for (; i + 4 <= i1; i += 4, dj += 4)
			f4(k->method, xt + (size_t) i * nc, xt + (size_t) (i + 1) * nc,
			   xt + (size_t) (i + 2) * nc, xt + (size_t) (i + 3) * nc,
			   b, nc, dj);
		for (; i < i1; i++)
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
    (void) nthreads;  /* unused without OpenMP */
    int nc = k->nc;
    const double one = 1.0, zero = 0.0;
    double *xc = (double *) R_alloc((size_t) n * nc, sizeof(double));
    double *s = (double *) R_alloc(n, sizeof(double));
    double *G = (double *) R_alloc((size_t) GB * GB, sizeof(double));
    memset(s, 0, sizeof(double) * n);
    for (int c = 0; c < nc; c++) {
	const double *xx = x + (size_t) c * n;
	double *o = xc + (size_t) c * n;
	ksum m = { 0., 0. };
	for (int i = 0; i < n; i++) ksum_add(&m, xx[i]);
	double mu = ksum_get(&m) / n;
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

/* Euclidean on data with NA/NaN (no Inf): per pair, only coordinates present
 * in both rows count. With z = centered data zero-filled at missing values,
 * q = z^2 and m = the 0/1 presence mask, every per-pair sum is a matrix
 * product: cross products z z', sums of squares q m' and m q', and the
 * number of shared coordinates m m'. Base R's rescaling to all nc columns
 * is then applied; pairs the identity cannot resolve are recomputed with
 * base R's own loop. */
static void dist_gram_na(int n, const double *x, const double *xt,
			 const kern *k, double *d, int nthreads)
{
    (void) nthreads;  /* unused without OpenMP */
    int nc = k->nc;
    const double one = 1.0, zero = 0.0;
    size_t nn = (size_t) n * nc;
    double *z = (double *) R_alloc(3 * nn, sizeof(double));
    double *q = z + nn, *m = z + 2 * nn;
    double *G = (double *) R_alloc((size_t) 4 * GB * GB, sizeof(double));
    double *Gz = G, *Gqm = G + (size_t) GB * GB, *Gmq = G + (size_t) 2 * GB * GB,
	*Gmm = G + (size_t) 3 * GB * GB;
    for (int c = 0; c < nc; c++) {
	const double *xx = x + (size_t) c * n;
	double s = 0;
	int cnt = 0;
	for (int i = 0; i < n; i++) if (!ISNAN(xx[i])) { s += xx[i]; cnt++; }
	double mu = cnt ? s / cnt : 0.;
	if (!R_FINITE(mu)) mu = 0.;
	size_t o = (size_t) c * n;
	for (int i = 0; i < n; i++) {
	    if (ISNAN(xx[i])) { z[o + i] = 0.; q[o + i] = 0.; m[o + i] = 0.; }
	    else {
		double v = xx[i] - mu;
		z[o + i] = v; q[o + i] = v * v; m[o + i] = 1.;
	    }
	}
    }
    for (int J0 = 0; J0 < n; J0 += GB) {
	int bj = J0 + GB < n ? GB : n - J0;
	for (int I0 = J0; I0 < n; I0 += GB) {
	    R_CheckUserInterrupt();
	    int bi = I0 + GB < n ? GB : n - I0;
	    F77_CALL(dgemm)("N", "T", &bi, &bj, &nc, &one, z + I0, &n,
			    z + J0, &n, &zero, Gz, &bi FCONE FCONE);
	    F77_CALL(dgemm)("N", "T", &bi, &bj, &nc, &one, q + I0, &n,
			    m + J0, &n, &zero, Gqm, &bi FCONE FCONE);
	    F77_CALL(dgemm)("N", "T", &bi, &bj, &nc, &one, m + I0, &n,
			    q + J0, &n, &zero, Gmq, &bi FCONE FCONE);
	    F77_CALL(dgemm)("N", "T", &bi, &bj, &nc, &one, m + I0, &n,
			    m + J0, &n, &zero, Gmm, &bi FCONE FCONE);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 8)
#endif
	    for (int jj = 0; jj < bj; jj++) {
		int j = J0 + jj;
		int is = I0 > j + 1 ? I0 : j + 1;
		if (is >= I0 + bi) continue;
		size_t col = (size_t) jj * bi;
		double *dj = d + idx(n, is, j);
		for (int i = is; i < I0 + bi; i++) {
		    size_t t = col + (i - I0);
		    double cnt = Gmm[t];
		    if (cnt < 0.5) { *dj++ = NA_REAL; continue; }
		    double sij = Gqm[t] + Gmq[t];
		    double d2 = sij - 2.0 * Gz[t];
		    if (d2 * FB > sij) {
			if (cnt != nc) d2 /= (cnt / nc);
			*dj++ = sqrt(d2);
		    } else
			*dj++ = g_euclidean(xt + (size_t) i * nc,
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
    (void) nthreads;  /* unused without OpenMP */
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
	    int hasinf = 0;
	    double *xt = (double *) R_alloc((size_t) n * nc, sizeof(double));
	    for (int c = 0; c < nc; c++) {
		const double *xx = rx + (size_t) c * n;
		for (int i = 0; i < n; i++) {
		    double v = xx[i];
		    if (!R_FINITE(v)) {
			k.finite = 0;
			if (!ISNAN(v)) hasinf = 1;
		    }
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
	    else if (gram && method == EUCLIDEAN && !hasinf)
		dist_gram_na(n, rx, xt, &k, d, nthreads);
	    else
		dist_direct(n, xt, &k, d, nthreads);
	}
    }
    UNPROTECT(2);
    return ans;
}
