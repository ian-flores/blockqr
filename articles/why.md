# Why blockqr

## The bottleneck

For a model matrix with `n` rows and `p` columns,
[`lm()`](https://rdrr.io/r/stats/lm.html) and
[`glm()`](https://rdrr.io/r/stats/glm.html) spend almost all their time
in a QR decomposition, which costs about `n * p^2` operations. With
100,000 rows and 500 columns that is 25 billion floating-point
operations per fit, or per IRLS iteration of a
[`glm()`](https://rdrr.io/r/stats/glm.html).

R does this with `dqrdc2`, Ross Ihaka’s 1995 modification of the LINPACK
routine `dqrdc` (dated 1978 in its source header), with fixes to its
norm updates added in 1999. It is accurate and has been stable for
decades. But it is written as a loop over columns. Each step updates
every remaining column with a dot product and a vector update, the
*level-1* BLAS operations `ddot` and `daxpy`.

Level-1 operations are limited by memory bandwidth, not arithmetic.
Every step streams the whole remaining matrix through memory once. So:

- An optimized BLAS (OpenBLAS, MKL, Accelerate) gives
  [`lm()`](https://rdrr.io/r/stats/lm.html) almost nothing.
- Extra cores give almost nothing. In our benchmarks multithreaded
  OpenBLAS made [`qr()`](https://rdrr.io/r/base/qr.html) about **2x
  slower** at n = 100,000, because starting threads for each tiny vector
  operation costs more than it saves.

Modern QR codes, such as LAPACK’s `dgeqrf`, group `nb` steps together
and apply them to the rest of the matrix at once as a matrix-matrix
product (*level-3* BLAS, `dgemm`). That keeps data in cache and runs in
parallel, which is what fast BLAS libraries are tuned for.

## Why R cannot just call LAPACK

R already has a LAPACK QR (`qr(x, LAPACK = TRUE)`), but
[`lm()`](https://rdrr.io/r/stats/lm.html) cannot use it, because it
decides which columns to drop differently.

- **LAPACK (`dgeqp3`) uses full column pivoting.** At every step it
  picks the remaining column with the largest norm. Columns get
  reordered even when the design has full rank, and the routine does not
  report a rank.
- **R (`dqrdc2`) uses limited pivoting.** Columns stay in formula order.
  A column is moved to the end only if, after removing everything before
  it, less than `tol` (1e-7) of its original norm is left.

Several [`lm()`](https://rdrr.io/r/stats/lm.html) behaviors depend on
that rule:

- An aliased term gets an `NA` coefficient, and it is always the *later*
  of two collinear terms that is dropped.
- `effects` are in formula order, which is what makes the sequential
  sums of squares in [`anova()`](https://rdrr.io/r/stats/anova.html)
  correct.
- The `qr` object uses LINPACK’s storage layout, which
  [`qr.coef()`](https://rdrr.io/r/base/qr.html),
  [`qr.qty()`](https://rdrr.io/r/base/qr.html),
  [`qr.resid()`](https://rdrr.io/r/base/qr.html) and many packages read
  directly.

So a faster drop-in has to be blocked **and** make exactly the same
pivoting decisions. That is what `blockqr` does.

## Existing fast-regression packages

These packages, as far as we know, fit models faster than base R, but
none reproduces `dqrdc2`’s limited pivoting. Their rank-deficient fits
can therefore differ from [`lm()`](https://rdrr.io/r/stats/lm.html) and
[`glm()`](https://rdrr.io/r/stats/glm.html):

| package | method | difference from [`lm()`](https://rdrr.io/r/stats/lm.html) |
|----|----|----|
| RcppEigen `fastLm()` | Eigen column-pivoted QR (also LLT, LDLT, SVD) | full pivoting by norm; its documentation notes rank-deficient handling differs |
| RcppArmadillo `fastLm()` | Armadillo [`solve()`](https://rdrr.io/r/base/solve.html) | no [`lm()`](https://rdrr.io/r/stats/lm.html)-style rank detection |
| fastglm | IRLS with Eigen decompositions | full pivoting by default |
| speedglm | Cholesky or QR of `X'WX` | squares the condition number; its own rank test |
| fastQR | LAPACK-style QR and updates | LAPACK conventions, no limited pivoting |

On full-rank, well-conditioned problems they give the same answers as
[`lm()`](https://rdrr.io/r/stats/lm.html), and some are faster than
`blockqr`, especially the cross-product methods. `blockqr` is for when
you need [`lm()`](https://rdrr.io/r/stats/lm.html)’s exact results: the
same `NA`s, the same [`anova()`](https://rdrr.io/r/stats/anova.html),
and a genuine `"lm"` object.

## Not just QR

The same pattern shows up elsewhere in base R.
[`cor()`](https://rdrr.io/r/stats/cor.html) and
[`cov()`](https://rdrr.io/r/stats/cor.html) form one dot product per
pair of columns; [`dist()`](https://rdrr.io/r/stats/dist.html) walks the
data with a large stride for every pair;
[`acf()`](https://rdrr.io/r/stats/acf.html) sums each lag directly. Each
is accurate and simple, and each leaves most of a modern machine unused.
The other functions in `blockqr` apply the same idea: keep base R’s
results, change how the work is organized. The
[benchmarks](https://ian-flores.github.io/blockqr/articles/benchmarks.html)
show how much that gains.
