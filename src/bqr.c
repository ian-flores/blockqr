/*
 * blockqr: a blocked (level-3 BLAS) Householder QR that reproduces the
 * semantics of R's LINPACK-derived dqrdc2 (limited column pivoting).
 *
 * Storage conventions are exactly those of dqrdc2/dqrsl:
 *   - x[l,l]         : diagonal of R  (= -nrmxl)
 *   - x[l+1:n-1, l]  : Householder vector below the diagonal
 *   - qraux[l]       : first element v1 of the Householder vector,
 *                      H_l = I - v v^T / v1, v = (v1, x[l+1:n-1, l])
 *   - qraux[l] for a step that produced no reflector (l == n-1, or a
 *     column whose remaining norm is exactly zero) holds the downdated
 *     column norm, as in dqrdc2.
 *
 * All indices below are 0-based.
 */
#define USE_FC_LEN_T
#include <R.h>
#include <Rinternals.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#include <string.h>
#include <math.h>

#ifndef FCONE
# define FCONE
#endif

static const int IONE = 1;

static double nrm2(int n, const double *x)
{
    if (n <= 0) return 0.0;
    return F77_CALL(dnrm2)(&n, x, &IONE);
}

static double dot(int n, const double *x, const double *y)
{
    if (n <= 0) return 0.0;
    return F77_CALL(ddot)(&n, x, &IONE, y, &IONE);
}

static void axpy(int n, double a, const double *x, double *y)
{
    if (n <= 0) return;
    F77_CALL(daxpy)(&n, &a, x, &IONE, y, &IONE);
}

/* Norm downdate of dqrdc2 for column j after reflector l was applied.
 * xlj = x[l,j] after the reflector; col = column j; rows l+1.. are
 * used if the norm has to be recomputed. */
static inline void downdate(int n, int l, double xlj, const double *col,
			    double *qj, double *w1j)
{
    if (*qj != 0.0) {
	double r = fabs(xlj) / *qj;
	double tt = 1.0 - r * r;
	if (tt < 0.0) tt = 0.0;
	if (fabs(tt) >= 1e-6) {
	    *qj = *qj * sqrt(tt);
	} else {
	    *qj = nrm2(n - l - 1, col + l + 1);
	    *w1j = *qj;
	}
    }
}

/* Apply reflector l (stored in column l of x, v1 = qraux[l]) to column
 * j, rows l..n-1, then downdate qraux[j]. dqrdc2 arithmetic. */
static inline void apply_one(double *x, int n, int l, int j,
			     double *qraux, double *w1)
{
    const double *v = x + (size_t) l * n;
    double *c = x + (size_t) j * n;
    double v1 = qraux[l];
    double s = v1 * c[l] + dot(n - l - 1, v + l + 1, c + l + 1);
    double t = -s / v1;
    c[l] += t * v1;
    axpy(n - l - 1, t, v + l + 1, c + l + 1);
    downdate(n, l, c[l], c, &qraux[j], &w1[j]);
}

/* Build explicit V ((n-j0) x b, leading dim ldv = n-j0) and upper
 * triangular T (b x b) for reflectors j0..j0+b-1 stored LINPACK-style.
 * has[i] == 0 means reflector j0+i is the identity. Q = H_1..H_b =
 * I - V T V^T. */
static void build_vt(const double *x, int n, int j0, int b,
		     const double *qraux, const char *has,
		     double *V, double *T, double *G)
{
    int m = n - j0, i, r;
    memset(V, 0, sizeof(double) * (size_t) m * b);
    memset(T, 0, sizeof(double) * (size_t) b * b);
    for (i = 0; i < b; i++) {
	if (!has[i]) continue;
	int l = j0 + i;
	double *vc = V + (size_t) i * m;
	vc[i] = qraux[l];
	if (n - l - 1 > 0)
	    memcpy(vc + i + 1, x + (size_t) l * n + l + 1,
		   sizeof(double) * (size_t) (n - l - 1));
    }
    /* G = V^T V (upper part) */
    {
	double one = 1.0, zero = 0.0;
	F77_CALL(dsyrk)("U", "T", &b, &m, &one, V, &m, &zero, G, &b
			FCONE FCONE);
    }
    for (i = 0; i < b; i++) {
	if (!has[i]) continue;
	double tau = 1.0 / qraux[j0 + i];
	T[i + (size_t) i * b] = tau;
	if (i == 0) continue;
	/* T[0:i, i] = -tau * T[0:i, 0:i] * G[0:i, i] */
	double *tc = T + (size_t) i * b;
	for (r = 0; r < i; r++) tc[r] = -tau * G[r + (size_t) i * b];
	F77_CALL(dtrmv)("U", "N", "N", &i, T, &b, tc, &IONE
			FCONE FCONE FCONE);
    }
}

/* C (m x nc, ld ldc) <- (I - V op(T) V^T) C, op(T) = T^T if trans. */
static void apply_block(int m, int nc, int b, const double *V,
			const double *T, int ldt, double *C, int ldc,
			int trans, double *W)
{
    double one = 1.0, zero = 0.0, mone = -1.0;
    if (nc <= 0 || b <= 0 || m <= 0) return;
    /* W = V^T C  (b x nc) */
    F77_CALL(dgemm)("T", "N", &b, &nc, &m, &one, V, &m, C, &ldc,
		    &zero, W, &b FCONE FCONE);
    /* W = op(T) W */
    F77_CALL(dtrmm)("L", "U", trans ? "T" : "N", "N", &b, &nc, &one,
		    T, &ldt, W, &b FCONE FCONE FCONE FCONE);
    /* C -= V W */
    F77_CALL(dgemm)("N", "N", &m, &nc, &b, &mone, V, &m, W, &b,
		    &one, C, &ldc FCONE FCONE);
}

/* Panel workspace: explicit V (m x nbb, m = n - l0, ld m) and upper
 * triangular T (nbb x nbb, ld nbb) for the reflectors generated so far
 * in the current panel; Q_panel = I - V T V^T. */
typedef struct {
    double *V, *T, *w;
    int m, l0, ldt;
} panel_t;

/* Add reflector l (already stored in x, v1 = qraux[l]) to the panel. */
static void panel_add(panel_t *P, const double *x, int n, int l,
		      const double *qraux, int hasref)
{
    int i = l - P->l0, m = P->m, ldt = P->ldt;
    double *vc = P->V + (size_t) i * m, *tc = P->T + (size_t) i * ldt;
    memset(vc, 0, sizeof(double) * m);
    memset(tc, 0, sizeof(double) * ldt);
    if (!hasref) return;
    vc[i] = qraux[l];
    if (n - l - 1 > 0)
	memcpy(vc + i + 1, x + (size_t) l * n + l + 1,
	       sizeof(double) * (size_t) (n - l - 1));
    double tau = 1.0 / qraux[l];
    tc[i] = tau;
    if (i == 0) return;
    /* tc[0:i] = -tau * T[0:i,0:i] * (V[i:m, 0:i]^T v[i:m]) */
    int mm = m - i;
    double mtau = -tau, zero = 0.0;
    F77_CALL(dgemv)("T", &mm, &i, &mtau, P->V + i, &m, vc + i, &IONE,
		    &zero, tc, &IONE FCONE);
    F77_CALL(dtrmv)("U", "N", "N", &i, P->T, &ldt, tc, &IONE
		    FCONE FCONE FCONE);
}

/* Apply panel reflectors r0..r1-1 (transposed product, i.e. H_{r1-1}
 * ... H_{r0}) to column j, then replay the dqrdc2 norm downdates. The
 * principal sub-block T[r0:r1, r0:r1] of a forward T is the T of the
 * sub-product, so no extra work is needed. */
static void panel_apply_col(panel_t *P, double *x, int n, int j,
			    int r0, int r1, const char *has,
			    double *qraux, double *w1)
{
    if (r1 <= r0) return;
    int a = r0 - P->l0, bs = r1 - r0, m = P->m, ldt = P->ldt;
    int mm = n - r0;
    double *c = x + (size_t) j * n;
    const double *Vs = P->V + a + (size_t) a * m;
    const double *Ts = P->T + a + (size_t) a * ldt;
    double one = 1.0, zero = 0.0, mone = -1.0;
    F77_CALL(dgemv)("T", &mm, &bs, &one, Vs, &m, c + r0, &IONE,
		    &zero, P->w, &IONE FCONE);
    F77_CALL(dtrmv)("U", "T", "N", &bs, Ts, &ldt, P->w, &IONE
		    FCONE FCONE FCONE);
    F77_CALL(dgemv)("N", &mm, &bs, &mone, Vs, &m, P->w, &IONE,
		    &one, c + r0, &IONE FCONE);
    for (int l = r0; l < r1; l++)
	if (has[l]) downdate(n, l, c[l], c, &qraux[j], &w1[j]);
}

/* Bring column j from state 'applied' up to reflector r1. */
static void bring(panel_t *P, double *x, int n, int j, int from, int r1,
		  const char *has, double *qraux, double *w1, int level1)
{
    if (level1) {
	for (int r = from; r < r1; r++)
	    if (has[r]) apply_one(x, n, r, j, qraux, w1);
    } else {
	panel_apply_col(P, x, n, j, from, r1, has, qraux, w1);
    }
}

/* Core factorization. x is n x p (ld n), overwritten. Returns rank.
 * level1 != 0 selects dqrdc2-style ddot/daxpy within the panel
 * (ablation); otherwise the panel is left-looking with dgemv. */
static int bqr_core(double *x, int n, int p, double tol, int nb,
		    double *qraux, int *jpvt, int level1)
{
    int j, l, l0;
    if (nb < 1) nb = 1;
    double *w1 = (double *) R_alloc(p > 0 ? p : 1, sizeof(double));
    double *w2 = (double *) R_alloc(p > 0 ? p : 1, sizeof(double));
    int *applied = (int *) R_alloc(p > 0 ? p : 1, sizeof(int));
    int lup = n < p ? n : p;
    char *has = (char *) R_alloc(lup > 0 ? lup : 1, sizeof(char));
    double *tmpcol = (double *) R_alloc(n > 0 ? n : 1, sizeof(double));
    int nbb = nb < lup ? nb : (lup > 0 ? lup : 1);
    panel_t P;
    P.V = (double *) R_alloc((size_t) (n > 0 ? n : 1) * nbb, sizeof(double));
    P.T = (double *) R_alloc((size_t) nbb * nbb, sizeof(double));
    P.w = (double *) R_alloc(nbb, sizeof(double));
    P.ldt = nbb;
    double *W = NULL;
    size_t wsize = 0;

    for (j = 0; j < p; j++) {
	jpvt[j] = j + 1;
	applied[j] = 0;
    }
    if (n > 0) {
	for (j = 0; j < p; j++) {
	    qraux[j] = nrm2(n, x + (size_t) j * n);
	    w1[j] = qraux[j];
	    w2[j] = qraux[j];
	    if (w2[j] == 0.0) w2[j] = 1.0;
	}
    } else {
	for (j = 0; j < p; j++) { w1[j] = w2[j] = qraux[j]; }
    }
    int kk = p; /* 0-based first rejected position (dqrdc2: k - 1) */

    for (l0 = 0; l0 < lup; l0 += nb) {
	/* Allow Ctrl-C between panels. All workspace comes from R_alloc and
	   x is a fresh copy owned by the caller's .Call, so a longjmp from
	   here leaks nothing and leaves the user's matrix untouched. */
	R_CheckUserInterrupt();
	int lend = l0 + nb < lup ? l0 + nb : lup;
	int b = lend - l0;
	P.l0 = l0;
	P.m = n - l0;

	for (l = l0; l < lend; l++) {
	    for (;;) {
		/* bring column l up to date (left-looking within panel) */
		bring(&P, x, n, l, applied[l], l, has, qraux, w1, level1);
		applied[l] = l;
		/* the dqrdc2 limited-pivoting test */
		if (l >= kk || qraux[l] >= w2[l] * tol) break;
		/* reject: move column l to the end, shift others left */
		{
		    double *cl = x + (size_t) l * n;
		    memcpy(tmpcol, cl, sizeof(double) * (size_t) n);
		    memmove(cl, cl + n, sizeof(double) * (size_t) n * (p - l - 1));
		    memcpy(x + (size_t) (p - 1) * n, tmpcol,
			   sizeof(double) * (size_t) n);
		    int ip = jpvt[l], ap = applied[l];
		    double t = qraux[l], tt = w1[l], ttt = w2[l];
		    for (j = l + 1; j < p; j++) {
			jpvt[j - 1] = jpvt[j];
			qraux[j - 1] = qraux[j];
			w1[j - 1] = w1[j];
			w2[j - 1] = w2[j];
			applied[j - 1] = applied[j];
		    }
		    jpvt[p - 1] = ip; qraux[p - 1] = t;
		    w1[p - 1] = tt; w2[p - 1] = ttt; applied[p - 1] = ap;
		    kk--;
		}
	    }
	    /* generate reflector for column l (dqrdc2 formulas) */
	    has[l] = 0;
	    if (l != n - 1) {
		double *cl = x + (size_t) l * n;
		double nrmxl = nrm2(n - l, cl + l);
		if (nrmxl != 0.0) {
		    if (cl[l] != 0.0) nrmxl = (cl[l] < 0) ? -fabs(nrmxl) : fabs(nrmxl);
		    int len = n - l;
		    double sc = 1.0 / nrmxl;
		    F77_CALL(dscal)(&len, &sc, cl + l, &IONE);
		    cl[l] = 1.0 + cl[l];
		    qraux[l] = cl[l];
		    cl[l] = -nrmxl;
		    has[l] = 1;
		}
	    }
	    panel_add(&P, x, n, l, qraux, has[l]);
	    applied[l] = l + 1;
	}

	/* trailing update of columns lend..p-1 */
	int anyref = 0;
	for (l = l0; l < lend; l++) anyref |= has[l];
	if (!anyref) {
	    for (j = lend; j < p; j++) applied[j] = lend;
	    continue;
	}
	j = lend;
	while (j < p) {
	    if (applied[j] != l0) {
		/* partially updated (rejected within this panel) */
		bring(&P, x, n, j, applied[j], lend, has, qraux, w1, level1);
		applied[j] = lend;
		j++;
		continue;
	    }
	    int j1 = j;
	    while (j1 < p && applied[j1] == l0) j1++;
	    int nc = j1 - j;
	    if (wsize < (size_t) b * nc) {
		wsize = (size_t) b * nc;
		W = (double *) R_alloc(wsize, sizeof(double));
	    }
	    apply_block(P.m, nc, b, P.V, P.T, P.ldt,
			x + (size_t) j * n + l0, n, 1, W);
	    /* replay the dqrdc2 norm downdates: row l of a column is final
	     * once reflector l is applied, and the norm of rows l+1.. is
	     * invariant under the later (orthogonal) reflectors */
	    for (int jj = j; jj < j1; jj++) {
		double *c = x + (size_t) jj * n;
		for (l = l0; l < lend; l++)
		    if (has[l]) downdate(n, l, c[l], c, &qraux[jj], &w1[jj]);
		applied[jj] = lend;
	    }
	    j = j1;
	}
    }
    return kk < n ? kk : n;
}

/* Apply Q (trans = 0) or Q^T (trans = 1) from a LINPACK-format QR to
 * Y (n x ny), blocked. Uses reflectors 0..min(k, n-1)-1 with
 * qraux[j] != 0, exactly as dqrsl. */
static void qy_core(const double *x, int n, int k, const double *qraux,
		    double *Y, int ny, int trans, int nb)
{
    int ju = k < n - 1 ? k : n - 1;
    if (ju <= 0 || ny <= 0) return;
    if (nb < 1) nb = 1;
    int nbb = nb < ju ? nb : ju;
    double *V = (double *) R_alloc((size_t) n * nbb, sizeof(double));
    double *T = (double *) R_alloc((size_t) nbb * nbb, sizeof(double));
    double *G = (double *) R_alloc((size_t) nbb * nbb, sizeof(double));
    double *W = (double *) R_alloc((size_t) nbb * ny, sizeof(double));
    char *has = (char *) R_alloc(ju, sizeof(char));
    for (int j = 0; j < ju; j++) has[j] = qraux[j] != 0.0;
    int nblk = ju / nb + (ju % nb != 0); /* no overflow for large nb */
    for (int s = 0; s < nblk; s++) {
	R_CheckUserInterrupt();
	int bi = trans ? s : nblk - 1 - s;
	int j0 = bi * nb;
	int b = j0 + nb < ju ? nb : ju - j0;
	build_vt(x, n, j0, b, qraux, has + j0, V, T, G);
	apply_block(n - j0, ny, b, V, T, b, Y + j0, n, trans, W);
    }
}

static void check_finite(SEXP x, const char *nm)
{
    double *r = REAL(x);
    for (R_xlen_t i = 0; i < XLENGTH(x); i++)
	if (!R_FINITE(r[i])) error("NA/NaN/Inf in '%s'", nm);
}

/* .Call entry: x must be a double matrix. */
SEXP C_bqr(SEXP sx, SEXP stol, SEXP snb, SEXP slevel1)
{
    SEXP dims = getAttrib(sx, R_DimSymbol);
    if (TYPEOF(sx) != REALSXP || length(dims) != 2)
	error("'x' must be a double matrix");
    int n = INTEGER(dims)[0], p = INTEGER(dims)[1];
    check_finite(sx, "x");
    const char *nms[] = {"qr", "rank", "qraux", "pivot", ""};
    SEXP ans = PROTECT(mkNamed(VECSXP, nms));
    SEXP qr = PROTECT(duplicate(sx));
    SEXP qraux = PROTECT(allocVector(REALSXP, p));
    SEXP piv = PROTECT(allocVector(INTSXP, p));
    if (p > 0) memset(REAL(qraux), 0, sizeof(double) * p);
    int rank = bqr_core(REAL(qr), n, p, asReal(stol), asInteger(snb),
			REAL(qraux), INTEGER(piv), asLogical(slevel1));
    SET_VECTOR_ELT(ans, 0, qr);
    SET_VECTOR_ELT(ans, 1, ScalarInteger(rank));
    SET_VECTOR_ELT(ans, 2, qraux);
    SET_VECTOR_ELT(ans, 3, piv);
    UNPROTECT(4);
    return ans;
}

/* .Call entry: apply Q or Q^T. y is a double matrix (n x ny); a copy
 * is returned with attributes kept. */
SEXP C_bqr_qy(SEXP sqr, SEXP sqraux, SEXP sk, SEXP sy, SEXP strans, SEXP snb)
{
    SEXP dims = getAttrib(sqr, R_DimSymbol);
    int n = INTEGER(dims)[0];
    SEXP y = PROTECT(duplicate(sy));
    int ny = n > 0 ? (int) (XLENGTH(y) / n) : 0;
    qy_core(REAL(sqr), n, asInteger(sk), REAL(sqraux), REAL(y), ny,
	    asLogical(strans), asInteger(snb));
    UNPROTECT(1);
    return y;
}

/* .Call entry: an .lm.fit()/Cdqrls() equivalent. */
SEXP C_bqr_lmfit(SEXP sx, SEXP sy, SEXP stol, SEXP snb)
{
    SEXP dims = getAttrib(sx, R_DimSymbol);
    if (length(dims) != 2) error("'x' is not a matrix");
    int n = INTEGER(dims)[0], p = INTEGER(dims)[1], ny = 0;
    int nprot = 0, nb = asInteger(snb);
    if (n) ny = (int) (XLENGTH(sy) / n);
    if ((R_xlen_t) n * ny != XLENGTH(sy))
	error("dimensions of 'x' (%d,%d) and 'y' (%lld) do not match",
	      n, p, (long long) XLENGTH(sy));
    if (TYPEOF(sx) != REALSXP) { PROTECT(sx = coerceVector(sx, REALSXP)); nprot++; }
    if (TYPEOF(sy) != REALSXP) { PROTECT(sy = coerceVector(sy, REALSXP)); nprot++; }
    check_finite(sx, "x");
    check_finite(sy, "y");
    const char *nms[] = {"qr", "coefficients", "residuals", "effects",
			 "rank", "pivot", "qraux", "tol", "pivoted", ""};
    SEXP ans = PROTECT(mkNamed(VECSXP, nms)); nprot++;
    SEXP qr = PROTECT(duplicate(sx)); nprot++;
    SEXP coef = PROTECT(ny > 1 ? allocMatrix(REALSXP, p, ny)
			: allocVector(REALSXP, p)); nprot++;
    SEXP rsd = PROTECT(duplicate(sy)); nprot++;
    SEXP eff = PROTECT(duplicate(sy)); nprot++;
    SEXP piv = PROTECT(allocVector(INTSXP, p)); nprot++;
    SEXP qraux = PROTECT(allocVector(REALSXP, p)); nprot++;
    if (p > 0) memset(REAL(qraux), 0, sizeof(double) * p);
    double *X = REAL(qr), *B = REAL(coef), *E = REAL(eff), *Rs = REAL(rsd);
    int k = bqr_core(X, n, p, asReal(stol), nb, REAL(qraux), INTEGER(piv), 0);
    for (R_xlen_t i = 0; i < (R_xlen_t) p * ny; i++) B[i] = 0.0;
    if (k > 0) {
	/* Every column of y is processed on its own, as dqrsl does in base
	   R: then a column's results do not depend on the other columns
	   (BLAS kernels round differently for one column and for several),
	   and fitting responses together matches fitting them one by one. */
	/* effects = Q^T y */
	for (int c = 0; c < ny; c++)
	    qy_core(X, n, k, REAL(qraux), E + (size_t) c * n, 1, 1, nb);
	/* coefficients: back-substitution with R[0:k, 0:k] */
	for (int c = 0; c < ny; c++)
	    memcpy(B + (size_t) c * p, E + (size_t) c * n, sizeof(double) * k);
	{
	    int ok = 1;
	    for (int j = 0; j < k; j++) if (X[j + (size_t) j * n] == 0.0) ok = 0;
	    if (ok) {
		double one = 1.0;
		int ione = 1;
		for (int c = 0; c < ny; c++)
		    F77_CALL(dtrsm)("L", "U", "N", "N", &k, &ione, &one, X, &n,
				    B + (size_t) c * p, &p FCONE FCONE FCONE FCONE);
	    } else {
		/* An exact zero on the diagonal of R (only possible with
		   tol <= 0): follow dqrsl, which back-solves from row k
		   downwards and stops at the first zero diagonal, leaving the
		   remaining entries partially updated. */
		for (int c = 0; c < ny; c++) {
		    double *bc = B + (size_t) c * p;
		    for (int j = k - 1; j >= 0; j--) {
			double d = X[j + (size_t) j * n];
			if (d == 0.0) break;
			bc[j] /= d;
			double t = -bc[j];
			for (int i = 0; i < j; i++)
			    bc[i] += t * X[i + (size_t) j * n];
		    }
		}
	    }
	}
	/* residuals = Q [0; (Q^T y)[k:n]] */
	for (int c = 0; c < ny; c++) {
	    double *rc = Rs + (size_t) c * n, *ec = E + (size_t) c * n;
	    for (int i = 0; i < n; i++) rc[i] = i < k ? 0.0 : ec[i];
	}
	for (int c = 0; c < ny; c++)
	    qy_core(X, n, k, REAL(qraux), Rs + (size_t) c * n, 1, 0, nb);
    }
    int *ip = INTEGER(piv), pivoted = 0;
    for (int i = 0; i < p; i++) if (ip[i] != i + 1) { pivoted = 1; break; }
    SET_VECTOR_ELT(ans, 0, qr);
    SET_VECTOR_ELT(ans, 1, coef);
    SET_VECTOR_ELT(ans, 2, rsd);
    SET_VECTOR_ELT(ans, 3, eff);
    SET_VECTOR_ELT(ans, 4, ScalarInteger(k));
    SET_VECTOR_ELT(ans, 5, piv);
    SET_VECTOR_ELT(ans, 6, qraux);
    SET_VECTOR_ELT(ans, 7, stol);
    SET_VECTOR_ELT(ans, 8, ScalarLogical(pivoted));
    UNPROTECT(nprot);
    return ans;
}
