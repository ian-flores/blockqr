/*
 * blockqr: convolution filters with the semantics of stats::filter
 * (method = "convolution"; src/library/stats/src/filter.c, R Core Team,
 * GPL >= 2). Each output keeps base R's summation order over the filter
 * coefficients; the speed comes from computing a block of outputs at once
 * (the inner loop runs over outputs and vectorizes), from finding windows
 * that contain NA/NaN with a prefix count instead of a branch per term, and
 * from OpenMP threads where available.
 */
/* omp.h before the R headers: Rinternals.h defines 'match' as a macro,
   which breaks LLVM libomp's omp.h (declare variant match(...)). */
#ifdef _OPENMP
# include <omp.h>
#endif
#include <R.h>
#include <Rinternals.h>
#include <stdlib.h>
#include <math.h>

#define TILE 256

/* Base R's 'z += filter[j] * tmp' is fused into one fma by some builds of
   R and not by others (it depends on the compiler and flags R was built
   with, not on the platform alone), and bfilter() must round the same way
   to give base R's exact bits. bfilter() probes it once per session
   (C_filter_probe against stats::filter) and sets fmode:
     1  fused, with fma();  0  unfused, contraction off;
    -1  unknown: the plain expression, left to the compiler. */
static int fmode = -1;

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

#define STEP_FUSED(acc, a, b) acc = fma(a, b, acc)
#define STEP_PLAIN(acc, a, b) { double t_ = (a) * (b); acc = acc + t_; }
#define STEP_DEFAULT(acc, a, b) acc += (a) * (b)

/* outputs i0 .. i0 + len - 1 of the filter into z. On macOS the loop over
   a whole tile of outputs vectorizes best; elsewhere eight outputs kept in
   registers is 1.1-1.9x faster. Either way each output adds its terms in
   base R's order. */
#ifdef __APPLE__
# define TILE_BODY(STEP)						\
    for (int b = 0; b < len; b++) z[b] = 0.;				\
    for (R_xlen_t j = 0; j < nf; j++) {					\
	double fj = f[j];						\
	const double *xs = xe + i0 + nf - 1 - j;			\
	for (int b = 0; b < len; b++) STEP(z[b], fj, xs[b]);		\
    }
#else
# define TILE_BODY(STEP)						\
    int b0 = 0;								\
    for (; b0 + 8 <= len; b0 += 8) {					\
	double a0 = 0, a1 = 0, a2 = 0, a3 = 0, a4 = 0, a5 = 0, a6 = 0, a7 = 0; \
	const double *xs = xe + i0 + b0 + nf - 1;			\
	for (R_xlen_t j = 0; j < nf; j++) {				\
	    double fj = f[j];						\
	    const double *q = xs - j;					\
	    STEP(a0, fj, q[0]); STEP(a1, fj, q[1]);			\
	    STEP(a2, fj, q[2]); STEP(a3, fj, q[3]);			\
	    STEP(a4, fj, q[4]); STEP(a5, fj, q[5]);			\
	    STEP(a6, fj, q[6]); STEP(a7, fj, q[7]);			\
	}								\
	z[b0] = a0; z[b0 + 1] = a1; z[b0 + 2] = a2; z[b0 + 3] = a3;	\
	z[b0 + 4] = a4; z[b0 + 5] = a5; z[b0 + 6] = a6; z[b0 + 7] = a7; \
    }									\
    for (int b = b0; b < len; b++) {					\
	double a = 0;							\
	const double *q = xe + i0 + b + nf - 1;				\
	for (R_xlen_t j = 0; j < nf; j++) STEP(a, f[j], q[-j]);	\
	z[b] = a;							\
    }
#endif

static void tile_fused(const double *xe, const double *f, R_xlen_t nf,
		       R_xlen_t i0, int len, double *z)
{
    TILE_BODY(STEP_FUSED)
}

static NO_CONTRACT_FN void tile_plain(const double *xe, const double *f,
				      R_xlen_t nf, R_xlen_t i0, int len,
				      double *z)
{
    NO_CONTRACT
    TILE_BODY(STEP_PLAIN)
}

static void tile_default(const double *xe, const double *f, R_xlen_t nf,
			 R_xlen_t i0, int len, double *z)
{
    TILE_BODY(STEP_DEFAULT)
}

/* .Call: for filter f (length >= 2) over x, the first full-window output
   (sides = 1) whose fused and unfused sums differ: c(i, fused, unfused),
   1-based; NULL if none */
SEXP C_filter_probe(SEXP sx, SEXP sf)
{
    R_xlen_t n = XLENGTH(sx), nf = XLENGTH(sf);
    const double *x = REAL(sx), *f = REAL(sf);
    for (R_xlen_t i = nf - 1; i < n; i++) {
	double u = 0, v = 0;
	for (R_xlen_t j = 0; j < nf; j++) {
	    STEP_FUSED(u, f[j], x[i - j]);
	    { volatile double t = f[j] * x[i - j]; v = v + t; }
	}
	if (u != v) {
	    SEXP ans = PROTECT(allocVector(REALSXP, 3));
	    REAL(ans)[0] = (double) (i + 1); REAL(ans)[1] = u; REAL(ans)[2] = v;
	    UNPROTECT(1);
	    return ans;
	}
    }
    return R_NilValue;
}

/* .Call: set fmode */
SEXP C_filter_set_mode(SEXP smode)
{
    fmode = asInteger(smode);
    return R_NilValue;
}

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
	if (fmode == 1) tile_fused(xe, f, nf, i0, len, z);
	else if (fmode == 0) tile_plain(xe, f, nf, i0, len, z);
	else tile_default(xe, f, nf, i0, len, z);
	for (int b = 0; b < len; b++) {
	    R_xlen_t i = i0 + b;
	    out[i] = (cb[i + nf] - cb[i] > 0) ? NA_REAL : z[b];
	}
    }
    UNPROTECT(1);
    return ans;
}
