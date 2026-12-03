# Why blockqr

## Base R works one piece at a time

Much of base R’s numerical core was written to be simple and exact, and
it is. But a lot of it works through the data one small piece at a time:

| function | what base R does |
|----|----|
| [`qr()`](https://rdrr.io/r/base/qr.html), [`lm()`](https://rdrr.io/r/stats/lm.html), [`glm()`](https://rdrr.io/r/stats/glm.html) | one column at a time (LINPACK `dqrdc2`) |
| [`cor()`](https://rdrr.io/r/stats/cor.html), [`cov()`](https://rdrr.io/r/stats/cor.html), [`var()`](https://rdrr.io/r/stats/cor.html) | one pair of columns at a time, re-reading the data for every pair |
| [`dist()`](https://rdrr.io/r/stats/dist.html) | one pair of rows at a time, jumping through memory to reach each row |
| [`acf()`](https://rdrr.io/r/stats/acf.html) | one lag at a time, a full pass over the series per lag |
| [`filter()`](https://rdrr.io/r/stats/filter.html) | one output at a time, with a missing-value test on every term |
| [`scale()`](https://rdrr.io/r/base/scale.html) | [`sweep()`](https://rdrr.io/r/base/sweep.html), [`apply()`](https://rdrr.io/r/base/apply.html) and [`sweep()`](https://rdrr.io/r/base/sweep.html) again, each making a full copy |

Modern hardware rewards the opposite: doing a lot of arithmetic on data
that is already in cache, in wide vector instructions, on several cores.
Work organized one piece at a time is limited by how fast memory can
feed the processor, not by the arithmetic. So:

- **An optimized BLAS (OpenBLAS, MKL, Accelerate) barely helps.** Most
  of these functions do not call BLAS at all, and
  [`qr()`](https://rdrr.io/r/base/qr.html) only calls it for tiny vector
  operations.
- **Extra cores barely help.** In our benchmarks, multithreaded OpenBLAS
  made [`qr()`](https://rdrr.io/r/base/qr.html) about **2x slower** at n
  = 100,000, because starting threads for each tiny vector operation
  costs more than it saves.

## The fix: reorganize the work, not the answer

Each `blockqr` function does the same computation in a shape the
hardware likes:

| function | `blockqr` |
|----|----|
| [`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md), [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md), [`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md) | process 32 columns at a time, so most work is matrix-matrix multiplication |
| [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md), [`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md), [`bvar()`](https://ian-flores.github.io/blockqr/reference/bcor.md) | centre the data once, then every pair at once in one matrix multiplication |
| [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md) | copy each row into contiguous memory once, work in cache-sized tiles, use matrix multiplication for euclidean distances and bit operations for binary ones |
| [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md) | every lag at once with fast Fourier transforms |
| [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md) | 256 outputs at a time in vector instructions, missing values found with a running count |
| [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md) | one pass per column, no temporary copies |

The
[benchmarks](https://ian-flores.github.io/blockqr/articles/benchmarks.md)
show what that gains: typically 5-50x, and much more for binary
distances and long autocorrelations.

## Why “same results” is the hard part

Making these functions fast is well understood. Making them fast *and*
indistinguishable from base R is the actual work, and it is why other
fast implementations are not drop-ins.

### Which columns a regression drops

R already has a LAPACK QR (`qr(x, LAPACK = TRUE)`), but
[`lm()`](https://rdrr.io/r/stats/lm.html) cannot use it, because it
decides which columns to drop differently.

- **LAPACK (`dgeqp3`) uses full column pivoting.** At every step it
  picks the remaining column with the largest norm. Columns get
  reordered even when the design has full rank, and the routine does not
  report a rank.
- **R (`dqrdc2`) uses limited pivoting.** Columns stay in formula order.
  A column is moved to the end only if, after removing everything before
  it, less than `tol` (1e-7) of its original norm is left. `dqrdc2` is
  Ross Ihaka’s 1995 modification of the LINPACK routine `dqrdc` (dated
  1978 in its source header), with fixes to its norm updates added in
  1999.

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

So [`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md) is
blocked **and** makes exactly the same pivoting decisions, which takes a
left-looking panel that keeps every column’s norm up to date (see [How
it works](https://ian-flores.github.io/blockqr/articles/internals.md)).

### Missing values

Base R’s handling of `NA` is detailed, and results depend on it:

- [`cor()`](https://rdrr.io/r/stats/cor.html) has five `use =` options.
  With `"pairwise.complete.obs"` every pair of columns has its own set
  of rows, its own means and its own standard deviations.
- [`dist()`](https://rdrr.io/r/stats/dist.html) skips coordinates that
  are missing in either row and rescales the sum to the full number of
  columns.
- [`acf()`](https://rdrr.io/r/stats/acf.html) with `na.pass` divides
  each lag by the number of usable pairs at that lag plus the lag.

`blockqr` reproduces each of these, still with matrix products or
transforms, by also transforming the pattern of missing values.

### Accuracy

The fast formulas are not always as accurate as the slow ones:

- `|a - b|^2 = |a|^2 + |b|^2 - 2 a.b` makes euclidean distances a matrix
  product, but it cancels digits when two rows are close.
  [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
  recomputes every such pair directly.
- A one-pass variance formula makes pairwise-complete correlations a
  matrix product, but it cancels digits when a column’s mean is large.
  [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md)
  shifts columns by their means first, and recomputes any pair that
  would still lose more than about three digits.
- Convolution by fast Fourier transform is the fastest way to apply a
  long filter, but its error grows with the largest value in the series.
  [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
  does not use it.

Every function is tested against base R on data chosen to break these
shortcuts (see
[Compatibility](https://ian-flores.github.io/blockqr/articles/compatibility.md)).

## Existing fast packages

Several packages fit models faster than base R, but as far as we know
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
`blockqr`, especially the cross-product methods.

Fast correlation and distance functions also exist in other packages
(for example Rfast, coop, parallelDist and WGCNA). Each has its own
interface, options and conventions, and they are not designed as
replacements with base R’s exact `NA` handling, warnings and return
values. Check one against base R on your own data before swapping it in.

`blockqr` is for when you need base R’s exact results: the same `NA`s,
the same [`anova()`](https://rdrr.io/r/stats/anova.html), the same
`"dist"` and `"acf"` objects, only faster.
